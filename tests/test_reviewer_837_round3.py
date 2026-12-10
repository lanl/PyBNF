"""Third independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the compartment an assignment rule sizes, and the steady-state fallback's
``resetToOrigin()``.

Written by the round-3 reviewer, not the author. Every expected value is a closed form given
in the comment above the model or the test; none comes from PyBNF or from RoadRunner.

Tolerance: ``rtol=1e-4`` for ODE runs (CVODE at RoadRunner's default tolerances differs from
these closed forms by about 1e-5 relative; the defects these tests catch are off by tens of
percent or more). The one stochastic test states its own tolerance.
"""
import os

import numpy as np
import pytest
import roadrunner

from .context import pset

pytestmark = pytest.mark.roadrunner

RTOL = 1e-4
ATOL = 1e-9
T = np.arange(7.0)   # time 6, step 1

_MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'
_TIME = ('<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">'
         'time</csymbol>')


def _apply(op, *terms):
    return f'<apply><{op}/>' + ''.join(
        t if t.startswith('<') else f'<ci>{t}</ci>' for t in terms) + '</apply>'


def _species(sid, compartment='c', conc=None, amount=None, boundary=False):
    initial = (f'initialConcentration="{conc}"' if amount is None
               else f'initialAmount="{amount}"')
    return (f'<species id="{sid}" compartment="{compartment}" {initial} '
            'hasOnlySubstanceUnits="false" '
            f'boundaryCondition="{str(boundary).lower()}" constant="false"/>')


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


def _sbml(compartments, species, parameters, reactions, assignments=(), rules=(), events=''):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    ias = ''.join(
        f'<initialAssignment symbol="{s}"><math {_MATH}>{law}</math></initialAssignment>'
        for s, law in assignments)
    rls = ''.join(
        f'<assignmentRule variable="{v}"><math {_MATH}>{law}</math></assignmentRule>'
        for v, law in rules)
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            f'<model id="m"><listOfCompartments>{"".join(compartments)}</listOfCompartments>'
            f'<listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>'
            + (f'<listOfInitialAssignments>{ias}</listOfInitialAssignments>' if ias else '')
            + (f'<listOfRules>{rls}</listOfRules>' if rls else '') + events
            + f'<listOfReactions>{"".join(reactions)}</listOfReactions></model></sbml>')


def _event_that_never_fires():
    # RoadRunner refuses steadyState() for any model that has an event, which sends PyBNF to
    # its integrate-to-`time` fallback. The parameter z appears nowhere else.
    return ('<listOfEvents><event id="ev" useValuesFromTriggerTime="true">'
            f'<trigger initialValue="false" persistent="true"><math {_MATH}>'
            f'<apply><gt/>{_TIME}<cn>1e9</cn></apply></math></trigger>'
            f'<listOfEventAssignments><eventAssignment variable="z"><math {_MATH}>'
            '<cn>1</cn></math></eventAssignment></listOfEventAssignments></event>'
            '</listOfEvents>')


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


def _model(path, values, actions, mutants=(), cls=pset.SbmlModelNoTimeout):
    params = pset.PSet([pset.FreeParameter(name, 'uniform_var', 0.0, 1e9, value)
                        for name, value in values.items()])
    model = cls(os.path.basename(path), path, pset=params, actions=actions)
    for mutant in mutants:
        model.add_mutant(mutant)
    return model


def _time_course(suffix, time='6', step='1', **more):
    return pset.TimeCourse(dict(time=time, step=step, suffix=suffix, **more))


def _steady_state(suffix, **more):
    return pset.TimeCourse(dict(time='300', step='1', suffix=suffix, steady_state='1', **more))


def _scan(param, low, high, step, suffix, time='6'):
    return pset.ParamScan({'param': param, 'min': str(low), 'max': str(high),
                           'step': str(step), 'time': time, 'suffix': suffix})


def _mutant(suffix, *mutations):
    return pset.MutationSet(tuple(pset.Mutation(*m) for m in mutations), suffix=suffix)


def _close(actual, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(actual, float), np.asarray(expected, float),
                               rtol=rtol, atol=ATOL)


# ---------------------------------------------------------------------------------------------
# A compartment an assignment rule sizes, through a chain and a species.
#
# Compartment c has NO size attribute and the assignment rule c = W*(1 + 0.1*H); W = 3*V by
# initialAssignment (V = 2 in the file); H is a species in the constant compartment d (size 1,
# H(0) = 10, no reaction, so H stays). So c = 3*V*(1 + 0.1*H0) for the whole run: 12 for the file.
# In c:
#   A   initialConcentration 4, made at the constant AMOUNT rate k0 = 1:  [A](t) = A0 + k0*t/c
#   Bd  boundary, initialConcentration 3:                                 [Bd](t) = Bd0
#   D   initialAmount 8, degraded at c*kd*[D] (kd = 0.3):                 [D](t) = 8*exp(-kd*t)/c
#   AR  carries initialConcentration="1" AND the assignment rule AR = 2*A: [AR](t) = 2*[A](t)
# A concentration given in the file or written by a fit is the concentration the run starts
# from, whatever the size; an amount given in the file stays that amount (SBML).
RULE_SIZED = _sbml(
    ['<compartment id="c" constant="false"/>', '<compartment id="d" size="1" constant="true"/>'],
    [_species('A', conc=4), _species('Bd', conc=3, boundary=True), _species('D', amount=8),
     _species('AR', conc=1), _species('H', compartment='d', conc=10)],
    [('V', 2, 'true'), ('W', 0, 'true'), ('k0', 1, 'true'), ('kd', 0.3, 'true')],
    [_reaction('make', [], ['A'], '<ci>k0</ci>'),
     _reaction('degrade', ['D'], [], _apply('times', 'c', 'kd', 'D'))],
    assignments=[('W', _apply('times', '<cn>3</cn>', 'V'))],
    rules=[('c', _apply('times', 'W', _apply('plus', '<cn>1</cn>',
                                             _apply('times', '<cn>0.1</cn>', 'H')))),
           ('AR', _apply('times', '<cn>2</cn>', 'A'))])


def _check_rule_sized(result, v, h0=10.0, a0=4.0, bd0=3.0, t=T):
    c = 3 * v * (1 + 0.1 * h0)
    _close(result['A'], a0 + t / c)
    _close(result['Bd'], bd0 + 0 * t)
    _close(result['D'], 8 * np.exp(-0.3 * t) / c)
    _close(result['AR'], 2 * (a0 + t / c))
    _close(result['H'], h0 + 0 * t)


# Fails on lanl main eedf5b01 (every species in c starts at its concentration scaled by
# old size / new size once V or H is written) and on a patch that does not leave the
# rule-defined species AR out of the correction (RoadRunner's RuntimeError on every run).
@pytest.mark.parametrize('cls', [pset.SbmlModelNoTimeout, pset.SbmlModel])
def test_reviewer3_837_a_compartment_a_rule_sizes_through_a_chain_and_a_species(
        write_model, tmp_path, cls):
    path = write_model('rule_sized', RULE_SIZED)
    folder = str(tmp_path)
    # Nothing about the size written: the file's model, c = 12.
    _check_rule_sized(_model(path, {'k0': 1.0}, (_time_course('t'),), cls=cls)
                      .execute(folder, 'x', 100)['t'], 2.0)
    # Species written before the size's inputs; V = 5 and H = 20 give c = 45. A condition
    # V = 0.5 (c = 4.5), a relative one V*2 (c = 90), a second action and a scan of V.
    model = _model(path, {'A': 3.0, 'Bd': 1.5, 'V': 5.0, 'H': 20.0},
                   (_time_course('t'), _scan('V', 1, 4, 1.5, 's'), _time_course('u')),
                   (_mutant('_v', ('V', '=', 0.5)), _mutant('_w', ('V', '*', 2.0))), cls=cls)
    result = model.execute(folder, 'x', 100)
    for suffix, v in (('t', 5.0), ('u', 5.0), ('t_v', 0.5), ('u_v', 0.5), ('t_w', 10.0)):
        _check_rule_sized(result[suffix], v, h0=20.0, a0=3.0, bd0=1.5)
    for i, v in enumerate((1.0, 2.5, 4.0)):
        _check_rule_sized({s: result['s'][s][i] for s in ('A', 'Bd', 'D', 'AR', 'H')}, v,
                          h0=20.0, a0=3.0, bd0=1.5, t=6.0)
        _check_rule_sized({s: result['s_v'][s][i] for s in ('A', 'Bd', 'D', 'AR', 'H')}, v,
                          h0=20.0, a0=3.0, bd0=1.5, t=6.0)


# The saved best-fit file, loaded in a fresh RoadRunner, is the fitted model: the same closed
# forms at V = 5 (c = 30 with the file's H = 10) and A0 = 3, and at the condition V = 0.5.
def test_reviewer3_837_the_saved_file_of_a_rule_sized_compartment_is_the_fitted_model(
        write_model):
    path = write_model('rule_sized', RULE_SIZED)
    model = _model(path, {'A': 3.0, 'V': 5.0}, (_time_course('t'),),
                   (_mutant('_v', ('V', '=', 0.5)),))
    species = ('A', 'Bd', 'D', 'AR', 'H')
    for mutant, v in zip(model.mutants, (5.0, 0.5)):
        run = roadrunner.RoadRunner(model.model_text(mutant)).simulate(
            times=list(T), selections=[f'[{s}]' for s in species])
        _check_rule_sized({s: np.asarray(run)[:, j] for j, s in enumerate(species)}, v, a0=3.0)


# ---------------------------------------------------------------------------------------------
# The steady-state fallback with everything a run can have written before it.
#
# A <-> B in c at c*kf*Q*[A] and c*kr*[B]; A(0) = 4 (concentration), B(0) = 0; kf = kr = 1.
# Q = 2*k by initialAssignment (k = 0.5, so Q = 1 in the file). P = k by initialAssignment is
# listed BEFORE kf (the RoadRunner 2.7.0 trigger); nothing reads P. Y -> 0 at c*kz*[Y],
# Y(0) = 5, kz = 0.01. c = V by assignment rule (V = 2). The event never fires, so every
# steady-state action takes the fallback and integrates to time = 300.
#   B(300) = B(inf) = A0*kf*Q/(kf*Q + kr)   (relaxation rate >= 2, so exp(-600) off)
#   Y(300) = Y0*exp(-300*kz)
# both as concentrations, whatever V is.
FALLBACK = _sbml(
    ['<compartment id="c" size="2" constant="false"/>'],
    [_species('A', conc=4), _species('B', conc=0), _species('Y', conc=5)],
    [('k', 0.5, 'true'), ('P', 0, 'true'), ('V', 2, 'true'), ('kf', 1, 'true'),
     ('kr', 1, 'true'), ('kz', 0.01, 'true'), ('z', 0, 'false'), ('Q', 0, 'true')],
    [_reaction('fwd', ['A'], ['B'], _apply('times', 'c', 'kf', 'Q', 'A')),
     _reaction('rev', ['B'], ['A'], _apply('times', 'c', 'kr', 'B')),
     _reaction('decay', ['Y'], [], _apply('times', 'c', 'kz', 'Y'))],
    assignments=[('P', '<ci>k</ci>'), ('Q', _apply('times', '<cn>2</cn>', 'k'))],
    rules=[('c', '<ci>V</ci>')], events=_event_that_never_fires())


def _check_fallback(result, suffix, a0, kf_q, kr=1.0, y0=5.0, kz=0.01):
    for action in ('ss', 't', 'ss2'):
        data = result[action + suffix]
        _close(data['B'][-1], a0 * kf_q / (kf_q + kr))
        _close(data['Y'][-1], y0 * np.exp(-300 * kz))
    # The steady-state action's first row is the state the run starts from.
    _close([result['ss' + suffix][s][0] for s in ('A', 'B', 'Y')], [a0, 0.0, y0])


# Fails on lanl main eedf5b01 (the rule-sized compartment, and a fitted input of Q's
# assignment). Guards what the fallback's resetToOrigin() discards: a fitted parameter and
# species, a compartment-size input, an initialAssignment target written through the runner
# itself (absolute and relative), and the correction for the sized compartment.
def test_reviewer3_837_the_steady_state_fallback_keeps_everything_the_run_wrote(
        write_model, tmp_path):
    path = write_model('fallback', FALLBACK)
    actions = (_steady_state('ss'), _time_course('t', time='300', step='300'),
               _steady_state('ss2'))
    mutants = (_mutant('_q', ('Q', '=', 2.0)),                     # kf*Q = 6
               _mutant('_r', ('Q', '*', 3.0), ('V', '*', 4.0)),    # kf*Q = 9
               _mutant('_y', ('kz', '=', 0.02), ('Q', '+', 1.0), ('kr', '/', 2.0)))  # 6, kr 0.5
    # One worker process runs the three evaluations one after another.
    result = _model(path, {'kf': 3.0, 'V': 5.0}, actions, mutants).execute(str(tmp_path), 'x', 100)
    _check_fallback(result, '', 4.0, 3.0)
    _check_fallback(result, '_q', 4.0, 6.0)
    _check_fallback(result, '_r', 4.0, 9.0)
    _check_fallback(result, '_y', 4.0, 6.0, kr=0.5, kz=0.02)
    result = _model(path, {'A': 8.0, 'Y': 2.0, 'V': 0.5, 'kf': 3.0, 'k': 1.5},   # Q = 3
                    actions, mutants).execute(str(tmp_path), 'x', 100)
    _check_fallback(result, '', 8.0, 9.0, y0=2.0)
    _check_fallback(result, '_q', 8.0, 6.0, y0=2.0)
    _check_fallback(result, '_r', 8.0, 27.0, y0=2.0)
    result = _model(path, {'Q': 4.0, 'kf': 0.5}, actions, mutants[:1]).execute(   # Q fitted
        str(tmp_path), 'x', 100)
    _check_fallback(result, '', 4.0, 2.0)
    _check_fallback(result, '_q', 4.0, 1.0)


# A stochastic steady-state action takes the same fallback. With A(0) = 4000 as a
# concentration in c = 2 there are N = 8000 molecules; at t = 300 each is B with probability
# p = kf/(kf + kr) = 3/4, so the count of B is Binomial(8000, 3/4): mean 6000, sd
# sqrt(8000*3/16) = 38.7, and [B] = count/2 has mean 3000 and sd 19.4. A run on the Gillespie
# integrator gives a whole count; a fallback that lost the integrator would return the ODE
# value 3000.0 twelve times over.
#   Tolerance: the mean of 12 runs within 5 sd/sqrt(12) = 28 of 3000 (two-sided chance about
#   6e-7 for a correct run), and at least 6 distinct values among the 12.
# Fails on lanl main eedf5b01: the first evaluation's two runs start from the file's A(0) = 4.
def test_reviewer3_837_a_stochastic_steady_state_fallback_stays_stochastic(
        write_model, tmp_path):
    path = write_model('fallback', FALLBACK)
    actions = (_steady_state('ss', method='ssa'), _steady_state('ss2', method='ssa'))
    values = []
    for _ in range(6):
        result = _model(path, {'A': 4000.0, 'kf': 3.0, 'Y': 0.0}, actions).execute(
            str(tmp_path), 'x', 100)
        values += [result['ss']['B'][-1], result['ss2']['B'][-1]]
    counts = np.asarray(values) * 2
    _close(counts, np.round(counts), rtol=1e-9)
    assert abs(np.mean(values) - 3000.0) < 28.0
    assert len(set(np.round(counts).tolist())) >= 6


# A condition, a scan and a fit on the initialAssignment target Q, no steady state anywhere,
# in a model where another parameter an initialAssignment defines (P) is listed before the
# other parameters. c = 2, constant.  B(300) = 4*kf*Q/(kf*Q + kr), Y(300) = 5*exp(-3).
# Passes on RoadRunner 2.9.2 and later and on lanl main. On RoadRunner 2.7.0 the patched
# backend fails it (round-3 finding 1): after the write through the runner itself, the
# parameters listed after P read and run shifted values (kz reads 1.0, so Y(300) = 0).
ASSIGNED_PARAMETER_FIRST = _sbml(
    ['<compartment id="c" size="2" constant="true"/>'],
    [_species('A', conc=4), _species('B', conc=0), _species('Y', conc=5)],
    [('k', 0.5, 'true'), ('P', 0, 'true'), ('kf', 1, 'true'), ('kr', 1, 'true'),
     ('kz', 0.01, 'true'), ('Q', 0, 'true')],
    [_reaction('fwd', ['A'], ['B'], _apply('times', 'c', 'kf', 'Q', 'A')),
     _reaction('rev', ['B'], ['A'], _apply('times', 'c', 'kr', 'B')),
     _reaction('decay', ['Y'], [], _apply('times', 'c', 'kz', 'Y'))],
    assignments=[('P', '<ci>k</ci>'), ('Q', _apply('times', '<cn>2</cn>', 'k'))])


def test_reviewer3_837_a_write_to_an_assignment_target_leaves_the_other_parameters_alone(
        write_model, tmp_path):
    path = write_model('assigned_first', ASSIGNED_PARAMETER_FIRST)
    long_run = _time_course('t', time='300', step='300')
    y_end = 5 * np.exp(-3.0)
    # Nothing fitted that the model reads; condition Q = 2: kf*Q = 2.
    result = _model(path, {'unused': 1.0}, (long_run,), (_mutant('_q', ('Q', '=', 2.0)),)
                    ).execute(str(tmp_path), 'x', 100)
    _close([result['t']['B'][-1], result['t']['Y'][-1]], [4 * 1 / 2, y_end])
    _close([result['t_q']['B'][-1], result['t_q']['Y'][-1]], [4 * 2 / 3, y_end])
    # Fitted kf = 3; condition Q = 2 (kf*Q = 6) and a scan of Q over 1, 2, 3.
    result = _model(path, {'kf': 3.0}, (long_run, _scan('Q', 1, 3, 1, 's', time='300')),
                    (_mutant('_q', ('Q', '=', 2.0)),)).execute(str(tmp_path), 'x', 100)
    _close([result['t_q']['B'][-1], result['t_q']['Y'][-1]], [4 * 6 / 7, y_end])
    _close(result['s']['B'], [4 * 3 * q / (3 * q + 1) for q in (1, 2, 3)])
    _close(result['s']['Y'], [y_end] * 3)
    # Q itself fitted, in a new worker process: the first action and the saved file.
    _new_worker()
    model = _model(path, {'Q': 2.0, 'kf': 3.0}, (long_run,))
    result = model.execute(str(tmp_path), 'x', 100)
    _close([result['t']['B'][-1], result['t']['Y'][-1]], [4 * 6 / 7, y_end])
    _new_worker()
    saved = roadrunner.RoadRunner(model.model_text()).simulate(
        0, 300, steps=1, selections=['[B]', '[Y]'])
    _close(np.asarray(saved)[-1], [4 * 6 / 7, y_end])
