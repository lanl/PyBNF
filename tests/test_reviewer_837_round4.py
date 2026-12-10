"""Fourth independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the pre-merge review of the whole change.

Written by the round-4 reviewer, not the author. Every expected value is a closed form given
in the comment above the model or the test; none comes from PyBNF or from RoadRunner.

Tolerance: ``rtol=1e-4`` for ODE runs (CVODE at RoadRunner's default tolerances differs from
these closed forms by about 1e-5 relative; the defects these tests catch are off by tens of
percent or more). The Euler check is on a quantity that is linear in time, for which any
fixed-step explicit scheme is exact, so it uses the same tolerance.

The last two tests are marked ``xfail`` (not strict, because which runs the defect hits
differs from process to process): they state what the backend should do with a delayed event
whose trigger is already true at t = 0, and fail on 5bf36b11 (review finding 1). When that
case is fixed they pass and the marks must go; if the case is refused at load instead,
replace them with a test of the refusal.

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
# ADR-0154 lists this under "Not fixed here" as wrong before and after the change. Measured
# through PyBNF: 60 evaluations in one process with fitted k, add and S, actions t then u, and
# the condition add*2 (runs t, u, t_m, u_m), four processes for each RoadRunner version:
#   lanl main 6b39e0b6:  u, t_m and u_m right in every run on 2.7.0, 2.10.0 and 2.12.0 (0 wrong
#                        of 2,160). The first action t: on 2.7.0 and 2.10.0 right in all 60
#                        evaluations in two processes and wrong in all 60 in the other two; on
#                        2.12.0 wrong in 23 to 37 of 60.
#   5bf36b11:            2.7.0 and 2.10.0: in every process at least one of u, t_m, u_m is wrong
#                        in all 60 evaluations (which ones differs between processes); 2.12.0:
#                        each of t, u, t_m, u_m wrong in 27 to 43 of 60.
# A wrong run fires the event with the file's values, or with the values before the condition.
# Which runs are wrong differs from process to process (RoadRunner alone is as erratic after
# resetToOrigin(), a write and resetAll()), so neither xfail below is strict.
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


def _delayed_runs(path, folder):
    actions = (_time_course('t'), _time_course('u'))
    mutants = (_mutant('_m', ('add', '*', 2.0)),)
    for k, add, s0 in _DELAYED_EVALUATIONS:
        result = _model(path, {'k': k, 'add': add, 'S': s0}, actions, mutants).execute(
            folder, 'x', 100)
        yield result, s0, add, k


# Passes on lanl main 6b39e0b6 (RoadRunner 2.7.0, 2.10.0 and 2.12.0) and fails on 5bf36b11
# in every process the review ran (ten in all). With 24 evaluations and 72 runs checked, a
# pass by chance on 2.12.0 would need 72 runs right at a frequency of about 0.4 each.
@pytest.mark.xfail(strict=False,
                   reason='review finding 1 (regression): a delayed event whose trigger is true '
                          'at t = 0 fires with the file\'s values, or the values before the '
                          'condition, in the second action of an evaluation and in condition '
                          'runs, which lanl main 6b39e0b6 gets right')
def test_reviewer4_837_a_delayed_event_triggered_at_time_zero_in_later_actions_and_conditions(
        write_model, tmp_path):
    path = write_model('delayed_event', DELAYED_EVENT)
    for result, s0, add, k in _delayed_runs(path, str(tmp_path)):
        _close(np.asarray(result['u']['S'])[_AWAY_FROM_EVENT], _delayed(s0, add, k))
        _close(np.asarray(result['t_m']['S'])[_AWAY_FROM_EVENT], _delayed(s0, 2 * add, k))
        _close(np.asarray(result['u_m']['S'])[_AWAY_FROM_EVENT], _delayed(s0, 2 * add, k))


# The first action of an evaluation, which lanl main 6b39e0b6 gets wrong too: on RoadRunner
# 2.12.0 in about half of the evaluations (main and 5bf36b11 alike, so this test fails there),
# on 2.7.0 and 2.10.0 in all of them or none, depending on the process (so it can pass there).
@pytest.mark.xfail(strict=False,
                   reason='review finding 1: a delayed event whose trigger is true at t = 0 '
                          'fires with the file\'s values in the first action of an evaluation '
                          '(ADR-0154, "Not fixed here"); lanl main 6b39e0b6 has this too')
def test_reviewer4_837_a_delayed_event_triggered_at_time_zero_in_the_first_action(
        write_model, tmp_path):
    path = write_model('delayed_event', DELAYED_EVENT)
    for result, s0, add, k in _delayed_runs(path, str(tmp_path)):
        _close(np.asarray(result['t']['S'])[_AWAY_FROM_EVENT], _delayed(s0, add, k))
