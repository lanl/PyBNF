"""Fourth independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the pre-merge review of the whole change.

Written by the round-4 reviewer, not the author. Every expected value is a closed form given
in the comment above the model or the test; none comes from PyBNF or from RoadRunner.

Tolerance: ``rtol=1e-4`` for ODE runs (CVODE at RoadRunner's default tolerances differs from
these closed forms by about 1e-5 relative; the defects these tests catch are off by tens of
percent or more). The Euler check is on a quantity that is linear in time, for which any
fixed-step explicit scheme is exact, so it uses the same tolerance.

The review ended with two ``xfail`` tests of a delayed event whose trigger is already true at
t = 0 (review finding 1), which failed on 5bf36b11, and asked that they be replaced with a
test of the refusal if the case were refused at load. It is: the tests at the end of this file
check the refusal, the events it leaves alone, and the bngsim backend it points to. They were
added after the review, by the author of the change.

One Euler test ended in a segmentation fault on RoadRunner 2.7.0 and 2.10.0 at 5bf36b11
(review finding 2) and was skipped below 2.12. The fix that followed the review selects the
integrator only after a run's writes through the runner itself and keeps those writes off a
cached runner that holds another integrator, so the test now runs on every version.
"""
import os

import numpy as np
import pytest

from .context import pset

pytestmark = pytest.mark.roadrunner
roadrunner = pytest.importorskip('roadrunner')

RTOL = 1e-4
ATOL = 1e-9
T = np.arange(7.0)   # time 6, step 1

_MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'
_TIME = ('<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">'
         'time</csymbol>')


def _apply(op, *terms):
    return f'<apply><{op}/>' + ''.join(
        t if t.startswith('<') else f'<ci>{t}</ci>' for t in terms) + '</apply>'


def _cn(value):
    return f'<cn>{value}</cn>'


def _species(sid, conc, boundary=False, constant=False):
    return (f'<species id="{sid}" compartment="c" initialConcentration="{conc}" '
            'hasOnlySubstanceUnits="false" '
            f'boundaryCondition="{str(boundary).lower()}" constant="{str(constant).lower()}"/>')


def _reaction(rid, reactants, products, law):
    def refs(tag, ids):
        if not ids:
            return ''
        return f'<{tag}>' + ''.join(
            f'<speciesReference species="{i}" stoichiometry="1" constant="true"/>'
            for i in ids) + f'</{tag}>'
    return (f'<reaction id="{rid}" reversible="false" fast="false">'
            + refs('listOfReactants', reactants) + refs('listOfProducts', products)
            + f'<kineticLaw><math {_MATH}>{law}</math></kineticLaw></reaction>')


def _event(trigger, variable, law, initial='true', delay=None):
    lag = f'<delay><math {_MATH}>{delay}</math></delay>' if delay else ''
    return ('<event id="ev" useValuesFromTriggerTime="true">'
            f'<trigger initialValue="{initial}" persistent="true"><math {_MATH}>{trigger}</math>'
            f'</trigger>{lag}<listOfEventAssignments><eventAssignment variable="{variable}">'
            f'<math {_MATH}>{law}</math></eventAssignment></listOfEventAssignments></event>')


def _sbml(species, parameters, reactions, compartment='size="2" constant="true"',
          assignments=(), rate_rules=(), events=()):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    ias = ''.join(
        f'<initialAssignment symbol="{s}"><math {_MATH}>{law}</math></initialAssignment>'
        for s, law in assignments)
    rules = ''.join(f'<rateRule variable="{v}"><math {_MATH}>{law}</math></rateRule>'
                    for v, law in rate_rules)
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            f'<model id="m"><listOfCompartments><compartment id="c" {compartment}/>'
            f'</listOfCompartments><listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>'
            + (f'<listOfInitialAssignments>{ias}</listOfInitialAssignments>' if ias else '')
            + (f'<listOfRules>{rules}</listOfRules>' if rules else '')
            + (f'<listOfEvents>{"".join(events)}</listOfEvents>' if events else '')
            + f'<listOfReactions>{"".join(reactions)}</listOfReactions></model></sbml>')


def _new_worker():
    # A fresh worker process: no cached runner and no record about one.
    pset._RUNNER_CACHE.clear()
    getattr(pset, '_RUNNER_PINS', {}).clear()


@pytest.fixture(autouse=True)
def _cold_cache():
    _new_worker()
    yield
    _new_worker()


@pytest.fixture
def write_model(tmp_path):
    def write(name, text):
        path = tmp_path / f'{name}.xml'
        path.write_text(text)
        return str(path)
    return write


def _model(path, values, actions, mutants=(), cls=pset.SbmlModelNoTimeout, **keys):
    params = pset.PSet([pset.FreeParameter(name, 'uniform_var', 0.0, 1e9, value)
                        for name, value in values.items()])
    model = cls(os.path.basename(path), path, pset=params, actions=actions, **keys)
    for mutant in mutants:
        model.add_mutant(mutant)
    return model


def _time_course(suffix, time='6', step='1', **more):
    return pset.TimeCourse(dict(time=time, step=step, suffix=suffix, **more))


def _scan(param, low, high, step, suffix, time='6'):
    return pset.ParamScan({'param': param, 'min': str(low), 'max': str(high),
                           'step': str(step), 'time': time, 'suffix': suffix})


def _mutant(suffix, *mutations):
    return pset.MutationSet(tuple(pset.Mutation(*m) for m in mutations), suffix=suffix)


def _close(actual, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(actual, float), np.asarray(expected, float),
                               rtol=rtol, atol=ATOL)


# ---------------------------------------------------------------------------------------------
# A compartment whose size changes DURING the run (not at its start), and scans of the species
# in it. The scan writes each point's concentration while the compartment still has the size
# the previous point's run left it at.
#
# S -> 0 at the amount rate c*k*[S], so the AMOUNT of S is c(0)*S0*exp(-k t) whatever c does,
# and [S](t) = c(0)*S0*exp(-k t)/c(t). Bd is a boundary species with no reaction; its amount
# c(0)*Bd0 is kept when c changes, so [Bd](t) = c(0)*Bd0/c(t).  c(0) = 2, k = 0.3.
#   EVENT_SIZED: an event sets c = 4 when t > 3:   c(6) = 4,        c(t <= 3) = 2
#   RATE_SIZED:  rate rule dc/dt = g:              c(t) = 2 + g*t
_K = 0.3
_DECAY = [_reaction('decay', ['S'], [], _apply('times', 'c', 'k', 'S'))]
EVENT_SIZED = _sbml(
    [_species('S', 1), _species('Bd', 3, boundary=True)], [('k', _K, 'true')], _DECAY,
    compartment='size="2" constant="false"',
    events=[_event(_apply('gt', _TIME, _cn(3)), 'c', _cn(4))])
RATE_SIZED = _sbml(
    [_species('S', 1), _species('Bd', 3, boundary=True)],
    [('k', _K, 'true'), ('g', 0.5, 'true')], _DECAY,
    compartment='size="2" constant="false"', rate_rules=[('c', '<ci>g</ci>')])


# Fails on lanl main 6b39e0b6: the scan of the boundary species returns the file's value at
# every point ([1.5, 1.5, 1.5] for the event model), and the time course after the event has
# run starts at half its concentration, because the compartment is still 4.
@pytest.mark.parametrize('cls', [pset.SbmlModelNoTimeout, pset.SbmlModel])
def test_reviewer4_837_species_scans_in_a_compartment_an_event_resizes(
        write_model, tmp_path, cls):
    path = write_model('event_sized', EVENT_SIZED)
    actions = (_time_course('t'), _scan('S', 1, 3, 1, 's'), _scan('Bd', 1, 3, 1, 'b'),
               _time_course('u'))
    result = _model(path, {'k': _K}, actions, cls=cls).execute(str(tmp_path), 'x', 100)
    size = np.where(T <= 3, 2.0, 4.0)
    for suffix in ('t', 'u'):
        _close(result[suffix]['S'], 2 * np.exp(-_K * T) / size)
        _close(result[suffix]['Bd'], 2 * 3 / size)
    _close(result['s']['S'], [2 * s0 * np.exp(-_K * 6) / 4 for s0 in (1, 2, 3)])
    _close(result['b']['Bd'], [2 * bd0 / 4 for bd0 in (1, 2, 3)])
    # A fitted S(0) = 5 and Bd(0) = 0.5, on the runner the first evaluation left behind.
    result = _model(path, {'S': 5.0, 'Bd': 0.5}, actions, cls=cls).execute(
        str(tmp_path), 'x', 100)
    for suffix in ('t', 'u'):
        _close(result[suffix]['S'], 2 * 5 * np.exp(-_K * T) / size)
        _close(result[suffix]['Bd'], 2 * 0.5 / size)
    _close(result['b']['S'], [2 * 5 * np.exp(-_K * 6) / 4] * 3)


# Fails on lanl main 6b39e0b6: the scan of the boundary species returns [1.2, 1.2, 1.2].
def test_reviewer4_837_species_scans_in_a_compartment_a_rate_rule_grows(write_model, tmp_path):
    path = write_model('rate_sized', RATE_SIZED)
    actions = (_time_course('t'), _scan('S', 1, 3, 1, 's'), _scan('Bd', 1, 3, 1, 'b'),
               _scan('g', 0.5, 1.5, 0.5, 'g'), _time_course('u'))
    mutants = (_mutant('_g', ('g', '*', 3.0)),)
    for values, s0, bd0 in (({'k': _K}, 1.0, 3.0), ({'S': 5.0, 'Bd': 0.5}, 5.0, 0.5)):
        result = _model(path, values, actions, mutants).execute(str(tmp_path), 'x', 100)
        for suffix, g in (('t', 0.5), ('u', 0.5), ('t_g', 1.5), ('u_g', 1.5)):
            _close(result[suffix]['S'], 2 * s0 * np.exp(-_K * T) / (2 + g * T))
            _close(result[suffix]['Bd'], 2 * bd0 / (2 + g * T))
        _close(result['s']['S'], [2 * x * np.exp(-_K * 6) / 5 for x in (1, 2, 3)])
        _close(result['b']['Bd'], [2 * x / 5 for x in (1, 2, 3)])
        _close(result['g']['S'], [2 * s0 * np.exp(-_K * 6) / (2 + 6 * g) for g in (0.5, 1, 1.5)])
        _close(result['s_g']['S'], [2 * x * np.exp(-_K * 6) / 11 for x in (1, 2, 3)])


# ---------------------------------------------------------------------------------------------
# A compartment an initialAssignment sizes (c = V, V = 2 in the file) holding the two kinds of
# species the earlier rounds did not put there: a CONSTANT boundary species and a species a
# rate rule moves. Each run writes their concentrations again (ADR-0154, decision 5); a
# RoadRunner that refused either write would make every run raise.
#   Cb  constant boundary, concentration 3:               [Cb](t) = Cb0
#   X   made at the amount rate c*k0*[Cb], k0 = 0.5:      [X](t)  = X0 + k0*Cb0*t
#   R   boundary, rate rule d[R]/dt = -k*[R], k = 0.3:    [R](t)  = R0*exp(-k t)
# all as concentrations, whatever V is.
SIZED_ODD_SPECIES = _sbml(
    [_species('X', 1), _species('Cb', 3, boundary=True, constant=True),
     _species('R', 1, boundary=True)],
    [('V', 2, 'true'), ('k0', 0.5, 'true'), ('k', _K, 'true')],
    [_reaction('make', [], ['X'], _apply('times', 'c', 'k0', 'Cb'))],
    assignments=[('c', '<ci>V</ci>')],
    rate_rules=[('R', _apply('times', _cn(-1), 'k', 'R'))])


# The third case fails on lanl main 6b39e0b6 (X, Cb and R all start at the wrong value).
@pytest.mark.parametrize('values', [{'k0': 0.5}, {'V': 5.0},
                                    {'V': 5.0, 'Cb': 2.0, 'R': 4.0, 'X': 0.5}])
def test_reviewer4_837_a_constant_and_a_rate_rule_species_in_a_sized_compartment(
        write_model, tmp_path, values):
    path = write_model('sized_odd', SIZED_ODD_SPECIES)
    cb, r0, x0 = values.get('Cb', 3.0), values.get('R', 1.0), values.get('X', 1.0)
    result = _model(path, values, (_time_course('t'), _scan('V', 1, 3, 1, 's')),
                    (_mutant('_m', ('V', '*', 3.0)),)).execute(str(tmp_path), 'x', 100)
    for suffix in ('t', 't_m'):
        _close(result[suffix]['X'], x0 + 0.5 * cb * T)
        _close(result[suffix]['Cb'], cb + 0 * T)
        _close(result[suffix]['R'], r0 * np.exp(-_K * T))
    _close(result['s']['X'], [x0 + 0.5 * cb * 6] * 3)
    _close(result['s']['R'], [r0 * np.exp(-_K * 6)] * 3)


# ---------------------------------------------------------------------------------------------
# The kinds of run the earlier rounds did not put after an event: explicit output points, the
# t = 0-only observation and the Euler integrator, with a condition on an initialAssignment
# target.  c = 2, constant.
#   S -> 0 at c*kd*[S]; an event sets kd = kd2 when t > 3:
#       [S](t) = S0*exp(-kd t)                        t <= 3
#              = S0*exp(-3 kd)*exp(-kd2 (t - 3))      t > 3
#   X made at c*P*[Bd], Bd a boundary species, P = 3*kk by initialAssignment:
#       [X](t) = P*Bd0*t     (linear in t, so explicit Euler is exact at any step)
EVENT_AND_ASSIGNMENT = _sbml(
    [_species('S', 4), _species('X', 0), _species('Bd', 1.5, boundary=True)],
    [('kk', 0.5, 'true'), ('P', 0, 'true'), ('kd', _K, 'false'), ('kd2', 1.0, 'true')],
    [_reaction('decay', ['S'], [], _apply('times', 'c', 'kd', 'S')),
     _reaction('make', [], ['X'], _apply('times', 'c', 'P', 'Bd'))],
    assignments=[('P', _apply('times', _cn(3), 'kk'))],
    events=[_event(_apply('gt', _TIME, _cn(3)), 'kd', '<ci>kd2</ci>')])


def _s(t, s0, kd, kd2):
    t = np.asarray(t, float)
    return np.where(t <= 3, s0 * np.exp(-kd * t), s0 * np.exp(-3 * kd) * np.exp(-kd2 * (t - 3)))


# Fails on lanl main 6b39e0b6: X runs at the file's P = 1.5 instead of 3*kk = 6, and every
# action after the first starts with kd at the event's value.
def test_reviewer4_837_explicit_points_and_the_initial_state_after_an_event(
        write_model, tmp_path):
    path = write_model('event_assignment', EVENT_AND_ASSIGNMENT)
    points = [0, 0.5, 2.5, 4.0, 6.0]
    actions = (pset.TimeCourse(dict(time='6', suffix='p'), explicit_points=points),
               _time_course('t'),
               pset.TimeCourse(dict(time='0', suffix='z'), explicit_points=[0]),
               _time_course('u'))
    # Fitted kk = 2 (P = 6), S0 = 3, Bd0 = 0.5, kd = 0.2, kd2 = 0.7; condition kd*2, P + 1.
    result = _model(path, {'kk': 2.0, 'S': 3.0, 'Bd': 0.5, 'kd': 0.2, 'kd2': 0.7}, actions,
                    (_mutant('_m', ('kd', '*', 2.0), ('P', '+', 1.0)),)
                    ).execute(str(tmp_path), 'x', 100)
    for suffix, kd, p in (('', 0.2, 6.0), ('_m', 0.4, 7.0)):
        _close(result['p' + suffix]['S'], _s(points, 3.0, kd, 0.7))
        _close(result['p' + suffix]['X'], p * 0.5 * np.asarray(points))
        for action in ('t', 'u'):
            _close(result[action + suffix]['S'], _s(T, 3.0, kd, 0.7))
            _close(result[action + suffix]['X'], p * 0.5 * T)
        _close([result['z' + suffix][s][0] for s in ('S', 'X', 'Bd')], [3.0, 0.0, 0.5])


# Euler with nothing written through the runner itself: a fitted input of the assignment and a
# fitted boundary species, a scan and a relative condition on the input.  [X](t) = 3*kk*Bd0*t.
# Fails on lanl main 6b39e0b6 (X runs at the file's P = 1.5 and the file's Bd).
def test_reviewer4_837_the_euler_integrator_starts_from_the_written_values(
        write_model, tmp_path):
    path = write_model('event_assignment', EVENT_AND_ASSIGNMENT)
    model = _model(path, {'kk': 2.0, 'Bd': 0.5},
                   (_time_course('t', subdivisions='4'), _scan('kk', 1, 3, 1, 's'),
                    _time_course('u', subdivisions='4')),
                   (_mutant('_m', ('kk', '*', 0.5)),), integrator='euler')
    result = model.execute(str(tmp_path), 'x', 100)
    for suffix, p in (('t', 6.0), ('u', 6.0), ('t_m', 3.0), ('u_m', 3.0)):
        _close(result[suffix]['X'], p * 0.5 * T)
    _close(result['s']['X'], [3 * kk * 0.5 * 6 for kk in (1, 2, 3)])


# Euler with a scan of, and a condition on, the assignment's target P, which are written
# through the runner itself.  [X](t) = P*Bd0*t.
# Review finding 2: on RoadRunner 2.7.0 and 2.10.0 this run ended in a segmentation fault on
# 5bf36b11 (RoadRunner alone does the same: select the Euler integrator, write
# ``runner['init(P)']``, simulate); lanl main 6b39e0b6 finishes it there, with wrong values.
# On 2.12.0 it passes on 5bf36b11 and fails on main (the scan of P multiplies P up).
def test_reviewer4_837_the_euler_integrator_and_a_written_assignment_target(
        write_model, tmp_path):
    path = write_model('event_assignment', EVENT_AND_ASSIGNMENT)
    model = _model(path, {'kk': 2.0, 'Bd': 0.5},
                   (_time_course('t', subdivisions='4'), _scan('P', 1, 3, 1, 's'),
                    _time_course('u', subdivisions='4')),
                   (_mutant('_m', ('P', '=', 2.0)),), integrator='euler')
    result = model.execute(str(tmp_path), 'x', 100)
    for suffix, p in (('t', 6.0), ('u', 6.0), ('t_m', 2.0), ('u_m', 2.0)):
        _close(result[suffix]['X'], p * 0.5 * T)
    _close(result['s']['X'], [p * 0.5 * 6 for p in (1, 2, 3)])


# ---------------------------------------------------------------------------------------------
# A simulation that fails (not a preparation that fails, which the author's tests cover), then
# the next evaluations in the same worker process.
#   S made at c*kb*[S]^2:  d[S]/dt = kb*[S]^2,  [S](t) = S0/(1 - kb*S0*t), which blows up at
#   t = 1/(kb*S0): with kb = 5 the integrator cannot reach t = 6; with kb = 0.05 it can.
#   X made at c*P, P = 3*kk by initialAssignment (kk = 0.5):  [X](t) = P*t.
BLOW_UP = _sbml(
    [_species('S', 1), _species('X', 0)],
    [('kb', 0.01, 'true'), ('kk', 0.5, 'true'), ('P', 0, 'true')],
    [_reaction('grow', [], ['S'], _apply('times', 'c', 'kb', 'S', 'S')),
     _reaction('make', [], ['X'], _apply('times', 'c', 'P'))],
    assignments=[('P', _apply('times', _cn(3), 'kk'))])


# The second evaluation fails on lanl main 6b39e0b6 (X runs at the file's P = 1.5).
def test_reviewer4_837_a_failed_simulation_leaves_nothing_for_the_next_evaluation(
        write_model, tmp_path):
    path = write_model('blow_up', BLOW_UP)
    folder = str(tmp_path)
    # The failing evaluation fits P itself, a write resetToOrigin() keeps.
    with pytest.raises(pset.FailedSimulationError):
        _model(path, {'kb': 5.0, 'P': 7.0}, (_time_course('t'),)).execute(folder, 'x', 100)
    result = _model(path, {'kb': 0.05, 'kk': 2.0}, (_time_course('t'),)).execute(
        folder, 'x', 100)
    _close(result['t']['S'], 1 / (1 - 0.05 * T))
    _close(result['t']['X'], 6.0 * T)            # P = 3*kk again, not 7
    # A failing condition run, after a condition wrote P.
    with pytest.raises(pset.FailedSimulationError):
        _model(path, {'kb': 5.0}, (_time_course('t'),),
               (_mutant('_m', ('P', '=', 9.0)),)).execute(folder, 'x', 100)
    result = _model(path, {'kb': 0.05}, (_time_course('t'),),
                    (_mutant('_m', ('kb', '*', 2.0)),)).execute(folder, 'x', 100)
    _close(result['t']['X'], 1.5 * T)
    _close(result['t_m']['S'], 1 / (1 - 0.1 * T))
    _close(result['t_m']['X'], 1.5 * T)


# ---------------------------------------------------------------------------------------------
# Review finding 1: a delayed event whose trigger is already true at t = 0.
#
# S -> 0 at c*k*[S] (k = 0.3). The event's trigger kk > 0 (kk = 1) is true from the start and
# has initialValue="false", so it fires at t = 0; delay 2; useValuesFromTriggerTime="true"; it
# assigns S = S + add. So at t = 2, S becomes S(0) + add:
#   [S](t) = S0*exp(-k t)                    t < 2
#          = (S0 + add)*exp(-k (t - 2))      t >= 2
# compared at t = 0, 1, 3, 4, 5, 6 (not at the instant of the event).
#
# Measured through PyBNF: 60 evaluations in one process with fitted k, add and S, actions t then
# u, and the condition add*2 (runs t, u, t_m, u_m), four processes for each RoadRunner version:
#   lanl main 6b39e0b6:  u, t_m and u_m right in every run on 2.7.0, 2.10.0 and 2.12.0 (0 wrong
#                        of 2,160). The first action t: on 2.7.0 and 2.10.0 right in all 60
#                        evaluations in two processes and wrong in all 60 in the other two; on
#                        2.12.0 wrong in 23 to 37 of 60.
#   5bf36b11:            2.7.0 and 2.10.0: in every process at least one of u, t_m, u_m is wrong
#                        in all 60 evaluations (which ones differs between processes); 2.12.0:
#                        each of t, u, t_m, u_m wrong in 27 to 43 of 60.
# A wrong run fires the event with the file's values, or with the values before the condition.
# Which runs are wrong differs from process to process (RoadRunner alone is as erratic after
# resetToOrigin(), a write and resetAll()). RoadRunner has no call that clears a pending event,
# so the RoadRunner backend now refuses such a model at load (the tests below were the review's
# two xfail tests of the run, replaced as this file's docstring asked).
DELAYED_EVENT = _sbml(
    [_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')], _DECAY,
    events=[_event(_apply('gt', 'kk', _cn(0)), 'S', _apply('plus', 'S', 'add'),
                   initial='false', delay=_cn(2))])
_AWAY_FROM_EVENT = [0, 1, 3, 4, 5, 6]
_DELAYED_EVALUATIONS = [(0.3, 5.0, 3.0), (0.5, 2.0, 1.0), (0.2, 4.0, 2.0), (0.4, 3.0, 1.5),
                        (0.1, 6.0, 4.0), (0.6, 1.5, 2.5)] * 4      # (k, add, S0), 24 evaluations


def _delayed(s0, add, k):
    t = T[_AWAY_FROM_EVENT]
    return np.where(t < 2, s0 * np.exp(-k * t), (s0 + add) * np.exp(-k * (t - 2)))


def _delayed_runs(path, folder, cls=pset.SbmlModelNoTimeout, **keys):
    actions = (_time_course('t'), _time_course('u'))
    mutants = (_mutant('_m', ('add', '*', 2.0)),)
    for k, add, s0 in _DELAYED_EVALUATIONS:
        result = _model(path, {'k': k, 'add': add, 'S': s0}, actions, mutants, cls=cls,
                        **keys).execute(folder, 'x', 100)
        yield result, s0, add, k


@pytest.mark.parametrize('cls', [pset.SbmlModelNoTimeout, pset.SbmlModel])
def test_the_roadrunner_backend_refuses_a_delayed_event_that_can_fire_at_time_zero(
        write_model, cls):
    path = write_model('delayed_event', DELAYED_EVENT)
    with pytest.raises(pset.PybnfError, match=r'delayed_event\.xml has events with a trigger '
                       r'whose initialValue is false: ev\. It also has events with an '
                       r'execution delay: ev\.') as refused:
        _model(path, {'k': 0.3, 'add': 5.0, 'S': 3.0}, (_time_course('t'),), cls=cls)
    assert "sbml_backend = bngsim" in refused.value.message
    assert 'initialValue="true"' in refused.value.message


# The refusal names every event whose trigger has initialValue="false" (first, second, ev2)
# and every delayed event (first, second, ev3), and no other (ev4: neither). ev2 alone could
# not misfire, nor ev3 alone, but ev2 firing at t = 0 can trigger a delayed event at t = 0
# (the fifth review's finding 1), so the two kinds are refused together.
def test_the_refusal_names_each_delayed_event_that_can_fire_at_time_zero(write_model):
    events = [_event(_apply('gt', 'kk', _cn(0)), 'S', _apply('plus', 'S', 'add'),
                     initial='false', delay=_cn(2)).replace('id="ev"', f'id="{name}"')
              for name in ('first', 'second')]
    events.append(_event(_apply('gt', 'kk', _cn(0)), 'S', _cn(1), initial='false')
                  .replace('id="ev"', 'id="ev2"'))
    events.append(_event(_apply('gt', 'kk', _cn(0)), 'S', _cn(1), delay=_cn(2))
                  .replace('id="ev"', 'id="ev3"'))
    events.append(_event(_apply('gt', 'kk', _cn(0)), 'S', _cn(1))
                  .replace('id="ev"', 'id="ev4"'))
    path = write_model('several', _sbml(
        [_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')], _DECAY,
        events=events))
    with pytest.raises(pset.PybnfError, match=r'initialValue is false: first, second, ev2\. '
                       r'It also has events with an execution delay: first, second, ev3\. '):
        _model(path, {'k': 0.3}, (_time_course('t'),))


# Models the refusal leaves alone, each checked against its closed form over 24 evaluations
# with a second action and a condition, so that a cached runner is reused:
#   initialValue="true": the trigger kk > 0 is true at t = 0, but an event fires only when its
#     trigger turns true, so it never fires:      [S](t) = S0*exp(-k t)
#   no delay, initialValue="false": fires at t = 0 from the run's values, S = S0 + add at once:
#                                               [S](t) = (S0 + add)*exp(-k t),  t > 0
#   SBML Level 2 (no initialValue attribute; RoadRunner 2.7.0 and 2.12.0 run it as
#     initialValue="true"), delay 2: never fires, [S](t) = S0*exp(-k t)
_DELAYED_TRUE = _sbml(
    [_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')], _DECAY,
    events=[_event(_apply('gt', 'kk', _cn(0)), 'S', _apply('plus', 'S', 'add'),
                   initial='true', delay=_cn(2))])
_UNDELAYED_FALSE = _sbml(
    [_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')], _DECAY,
    events=[_event(_apply('gt', 'kk', _cn(0)), 'S', _apply('plus', 'S', 'add'),
                   initial='false')])
_LEVEL_2 = (_DELAYED_TRUE
            .replace('level3/version1/core" level="3" version="1"',
                     'level2/version4" level="2" version="4"')
            .replace(' initialValue="true" persistent="true"', '')
            .replace(' constant="true"/></listOf', '/></listOf'))


def _never_fires(s0, add, k):
    return s0 * np.exp(-k * T)


def _fires_at_zero(s0, add, k):
    return (s0 + add) * np.exp(-k * T)


@pytest.mark.parametrize('text, expected, compared', [
    (_DELAYED_TRUE, _never_fires, slice(None)),
    (_UNDELAYED_FALSE, _fires_at_zero, slice(1, None)),
    (_LEVEL_2, _never_fires, slice(None)),
], ids=['delayed-initialValue-true', 'undelayed-initialValue-false', 'delayed-level-2'])
def test_events_that_cannot_fire_from_a_kept_value_are_accepted_and_run_right(
        write_model, tmp_path, text, expected, compared):
    path = write_model('accepted', text)
    for result, s0, add, k in _delayed_runs(path, str(tmp_path)):
        for run, scale in (('t', 1), ('u', 1), ('t_m', 2), ('u_m', 2)):
            _close(np.asarray(result[run]['S'])[compared],
                   expected(s0, scale * add, k)[compared])


_DELAY_2 = '<delay><math {m}><cn>2</cn></math></delay>'
_FALSE = 'initialValue="false" persistent="true"'


def _delay(math):
    return '<delay><math {m}>' + math + '</math></delay>'


@pytest.mark.parametrize('trigger, delay, starter, delayed', [
    (_FALSE, _DELAY_2, True, True),
    ('initialValue="0" persistent="true"', _DELAY_2, True, True),
    (_FALSE, '<delay/>', True, False),
    (_FALSE, '', True, False),
    ('initialValue="true" persistent="true"', _DELAY_2, False, True),
    ('initialValue="true" persistent="true"', '', False, False),
    # A delay that is the number 0, in each spelling MathML allows for it, is no delay
    # (fifth commit): the value of each <cn> below is 0 by the MathML 2 definition of its
    # type (an e-notation's value is mantissa * 10^exponent, a rational's numerator /
    # denominator).
    (_FALSE, _delay('<cn>0</cn>'), True, False),
    (_FALSE, _delay('<cn type="integer"> 0 </cn>'), True, False),
    (_FALSE, _delay('<cn type="real">0.0</cn>'), True, False),
    (_FALSE, _delay('<cn>-0</cn>'), True, False),
    (_FALSE, _delay('<cn type="e-notation">0<sep/>3</cn>'), True, False),
    (_FALSE, _delay('<cn type="rational">0<sep/>7</cn>'), True, False),
    # Any other delay counts, whatever it evaluates to: 1e-9, 1 * 10^-3, a parameter, and an
    # expression that is 0 for every value of d but is not written as the number 0.
    (_FALSE, _delay('<cn>1e-9</cn>'), True, True),
    (_FALSE, _delay('<cn type="e-notation">1<sep/>-3</cn>'), True, True),
    (_FALSE, _delay('<ci>d</ci>'), True, True),
    (_FALSE, _delay('<apply><times/><cn>0</cn><ci>d</ci></apply>'), True, True),
    # The <notes> any SBML element may carry do not hide the math after them.
    (_FALSE, '<delay><notes/><math {m}><cn>2</cn></math></delay>', True, True),
    (_FALSE, '<delay><notes/></delay>', True, False),
], ids=['false', 'zero', 'delay-without-math', 'no-delay', 'true', 'true-no-delay',
        'delay-0', 'delay-integer-0', 'delay-0.0', 'delay-minus-0', 'delay-e-notation-0',
        'delay-rational-0', 'delay-1e-9', 'delay-e-notation-1e-3', 'delay-parameter',
        'delay-0-times-d', 'delay-after-notes', 'delay-notes-only'])
def test_which_events_count_as_delayed_and_able_to_fire_at_time_zero(
        trigger, delay, starter, delayed):
    # The parser alone, on SBML text RoadRunner never loads. A Level 3 Version 2 delay may
    # leave out its math, which means no delay.
    text = ('<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">'
            f'<model><listOfEvents><event id="ev"><trigger {trigger}><math {_MATH}><true/>'
            f'</math></trigger>{delay.format(m=_MATH)}</event></listOfEvents></model></sbml>')
    found = pset._events_that_can_start_a_delay_at_time_zero
    assert found(text) == (['ev'] if starter else [], ['ev'] if delayed else [])
    unnamed = found(text.replace('<event id="ev">', '<event>'))
    name = ['the event at position 1 in listOfEvents']
    assert unnamed == (name if starter else [], name if delayed else [])


# The remedy the refusal names first: bngsim fires the delayed event from each run's values,
# in the first action, the second and the condition runs alike (closed form above).
@pytest.mark.bngsim_sbml
def test_the_bngsim_backend_runs_a_delayed_event_that_fires_at_time_zero_right(
        write_model, tmp_path):
    from pybnf.bngsim_sbml_model import BngsimSbmlModelNoTimeout
    path = write_model('delayed_event', DELAYED_EVENT)
    for result, s0, add, k in _delayed_runs(path, str(tmp_path), cls=BngsimSbmlModelNoTimeout):
        _close(np.asarray(result['t']['S'])[_AWAY_FROM_EVENT], _delayed(s0, add, k))
        _close(np.asarray(result['u']['S'])[_AWAY_FROM_EVENT], _delayed(s0, add, k))
        _close(np.asarray(result['t_m']['S'])[_AWAY_FROM_EVENT], _delayed(s0, 2 * add, k))
        _close(np.asarray(result['u_m']['S'])[_AWAY_FROM_EVENT], _delayed(s0, 2 * add, k))


# Fifth commit. A model with a delayed event gets a fresh runner for every run, so none is
# ever cached; a model without one keeps the cached runner (the control). _DELAYED_TRUE and
# _UNDELAYED_FALSE are the models above, which run right under CVODE.
def test_a_model_with_a_delayed_event_never_reuses_a_runner(write_model, tmp_path):
    delayed = write_model('delayed_true', _DELAYED_TRUE)
    undelayed = write_model('undelayed_false', _UNDELAYED_FALSE)
    actions = (_time_course('t'), _time_course('u'))
    for path in (delayed, undelayed):
        _model(path, {'k': _K, 'add': 1.0, 'S': 1.0}, actions).execute(str(tmp_path), 'x', 100)
    assert delayed not in pset._RUNNER_CACHE
    assert undelayed in pset._RUNNER_CACHE


# Fifth commit. Under the Euler and Gillespie integrators RoadRunner fires a delayed event
# whose trigger is true at t = 0 on a freshly built runner even when its initialValue is
# true (round-6 finding 2), so a model with a delayed event is refused there: by the
# sbml_integrator setting, or by an action whose method is ssa, given at construction or
# added later. A delay that is the number 0 is no delay, and that model is accepted.
@pytest.mark.parametrize('how', ['euler', 'gillespie', 'ssa-action', 'ssa-added'])
def test_a_delayed_event_is_refused_off_cvode(write_model, how):
    path = write_model('delayed_true', _DELAYED_TRUE)
    values = {'k': _K, 'add': 1.0, 'S': 1.0}
    ssa = _time_course('s', method='ssa')
    with pytest.raises(pset.PybnfError, match=r'execution delay: .*, and '
                       r'(sbml_integrator = (euler|gillespie)|the .s. action.s method ssa) runs it '
                       r'with an integrator other than CVODE') as raised:
        if how in ('euler', 'gillespie'):
            _model(path, values, (_time_course('t'),), integrator=how)
        elif how == 'ssa-action':
            _model(path, values, (_time_course('t'), ssa))
        else:
            _model(path, values, (_time_course('t'),)).add_action(ssa)
    assert "Use 'sbml_integrator = cvode'" in raised.value.message
    zero = write_model('zero_delay', _DELAYED_TRUE.replace('<cn>2</cn>', '<cn>0</cn>'))
    model = _model(zero, values, (_time_course('t'),), integrator='euler')
    model.add_action(ssa)


# Fifth commit. Each point of a scan of a model with a delayed event runs on a runner built for
# it, as each action does: a scan of three points and a time course are four builds. The model
# without a delayed event builds once and reuses the runner (the control). Counting builds is
# the only check that can see this: every point runs to the same end time, so on RoadRunner
# 2.7.0 to 2.12.0 an event pending at the end of one point is due after the end of the next.
@pytest.mark.parametrize('text, builds', [(_DELAYED_TRUE, 4), (_UNDELAYED_FALSE, 1)],
                         ids=['delayed', 'undelayed'])
def test_each_scan_point_of_a_model_with_a_delayed_event_gets_its_own_runner(
        write_model, tmp_path, monkeypatch, text, builds):
    path = write_model('scanned', text)
    model = _model(path, {'k': _K, 'add': 1.0, 'S': 1.0},
                   (_scan('add', 1, 3, 1, 'sc'), _time_course('t')))
    built = []
    build = pset.SbmlModelNoTimeout._build_runner
    monkeypatch.setattr(pset.SbmlModelNoTimeout, '_build_runner',
                        lambda self: built.append(1) or build(self))
    model.execute(str(tmp_path), 'x', 100)
    assert len(built) == builds
