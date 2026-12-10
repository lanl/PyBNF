"""Fifth independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the review of the two commits after 5bf36b11 (the integrator is selected after a
run's writes; a delayed event that can fire at t = 0 is refused).

Written by the round-5 reviewer, not the author. Every expected value is a closed form given in
the comment above the model or the test, or (for which trigger spellings RoadRunner reads as
false) a fresh RoadRunner run of the file compared with two closed forms; none comes from PyBNF.

Tolerance: ``rtol=1e-4`` for ODE runs, as in the earlier review files. The integrator tests use
a quantity that is linear in time, for which every fixed-step explicit scheme is exact.

Two tests were marked ``xfail`` (not strict) because they fail at the reviewed commit f4813ca2:

* ``test_reviewer5_837_a_delayed_event_another_event_triggers_at_time_zero`` (review finding 1):
  the refusal read only the delayed event's own ``initialValue``, so it missed a delayed event
  with ``initialValue="true"`` that an undelayed ``initialValue="false"`` event triggers at
  t = 0. RoadRunner fires it from the file's or an earlier run's values, as it does the refused
  kind. The test accepts either remedy: a refusal at load, or right results. The fix that
  followed the review refuses a model with any event whose trigger has
  ``initialValue="false"`` and any delayed event, so the mark was removed (by the author).
* ``test_reviewer5_837_a_steady_state_with_a_parameter_listed_after_an_assignment_target``
  (review finding 2), below RoadRunner 2.12 only: on 2.9.2 and 2.10.0 ``steadyState()`` puts a
  written parameter that is listed after an initialAssignment target back to the file's value.
  Lanl main 6b39e0b6 has this too; it is left for an issue of its own (ADR-0154, "Not fixed
  here"), and the mark stays.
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
RR_VERSION = tuple(int(part) for part in roadrunner.__version__.split('.')[:2])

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


def _event(eid, trigger, variable, law, trigger_attributes, delay=None):
    lag = f'<delay><math {_MATH}>{delay}</math></delay>' if delay else ''
    return (f'<event id="{eid}" useValuesFromTriggerTime="true">'
            f'<trigger {trigger_attributes}><math {_MATH}>{trigger}</math>'
            f'</trigger>{lag}<listOfEventAssignments><eventAssignment variable="{variable}">'
            f'<math {_MATH}>{law}</math></eventAssignment></listOfEventAssignments></event>')


_TRUE = 'initialValue="true" persistent="true"'
_FALSE = 'initialValue="false" persistent="true"'


def _body(species, parameters, reactions, assignments=(), events=()):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    ias = ''.join(
        f'<initialAssignment symbol="{s}"><math {_MATH}>{law}</math></initialAssignment>'
        for s, law in assignments)
    return ('<listOfCompartments><compartment id="c" size="2" constant="true"/>'
            f'</listOfCompartments><listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>'
            + (f'<listOfInitialAssignments>{ias}</listOfInitialAssignments>' if ias else '')
            + (f'<listOfEvents>{"".join(events)}</listOfEvents>' if events else '')
            + f'<listOfReactions>{"".join(reactions)}</listOfReactions>')


def _sbml(*args, **kwargs):
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            f'<model id="m">{_body(*args, **kwargs)}</model></sbml>')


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


def _model(path, values, actions, mutants=(), **keys):
    params = pset.PSet([pset.FreeParameter(name, 'uniform_var', 0.0, 1e9, value)
                        for name, value in values.items()])
    model = pset.SbmlModelNoTimeout(os.path.basename(path), path, pset=params, actions=actions,
                                    **keys)
    for mutant in mutants:
        model.add_mutant(mutant)
    return model


def _time_course(suffix, time='6', step='1', **more):
    return pset.TimeCourse(dict(time=time, step=step, suffix=suffix, **more))


def _scan(param, low, high, step, suffix, time='6', **more):
    return pset.ParamScan(dict(param=param, min=str(low), max=str(high), step=str(step),
                               time=time, suffix=suffix, **more))


def _mutant(suffix, *mutations):
    return pset.MutationSet(tuple(pset.Mutation(*m) for m in mutations), suffix=suffix)


def _close(actual, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(actual, dtype=float), expected, rtol=rtol, atol=ATOL)


# --------------------------------------------------------------------------------------------
# Finding 1. A delayed event that another event triggers at t = 0.
#
# Compartment c = 2; S -> 0 at c*k*[S], so [S](t) = S0 exp(-k t) between events.
#   event A: trigger kk > 0 (kk = 1), initialValue="false", no delay:      flag = 1
#   event B: trigger flag > 0.5 (flag = 0 in the file), initialValue="true", delay 2,
#            useValuesFromTriggerTime="true":                              S = S + add
# A's trigger is true at t = 0 and its initial value is false, so A fires at t = 0. That turns
# B's trigger from false to true at t = 0, so B is triggered at t = 0 and executes at t = 2
# with the values of t = 0:
#   [S](t) = S0 exp(-k t)                 t < 2
#          = (S0 + add) exp(-k (t - 2))   t > 2
# (t = 2 itself is left out). A fresh RoadRunner load of a file that carries the values gives
# this on 2.7.0, 2.9.2, 2.10.0 and 2.12.0 (30 of 30 each), and so does the bngsim backend.
# B has a delay and can fire at t = 0, but its own trigger has initialValue="true", so the
# refusal does not name it. At f4813ca2 through PyBNF, wrong runs of 40 evaluations (two
# processes each): 2.12.0 t 20/22, u 19/17, t_m 31/26, u_m 28/20; 2.10.0 t 0/40, u 1/1,
# t_m 40/40, u_m 40/39; 2.7.0 t 0/39, u 39/0, t_m 39/40, u_m 40/39. A wrong run fires B with the
# file's S0 + add = 2, or with the values before the condition.
_K = 0.3
_DECAY = [_reaction('r', ['S'], [], _apply('times', 'c', 'k', 'S'))]
_CHAIN_PARAMETERS = [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true'),
                     ('flag', 0, 'false')]
CHAINED_EVENTS = _sbml(
    [_species('S', 1)], _CHAIN_PARAMETERS, _DECAY,
    events=[_event('A', _apply('gt', 'kk', _cn(0)), 'flag', _cn(1), _FALSE),
            _event('B', _apply('gt', 'flag', _cn(0.5)), 'S', _apply('plus', 'S', 'add'), _TRUE,
                   delay=_cn(2))])
_AWAY_FROM_2 = [0, 1, 3, 4, 5, 6]
_EVALUATIONS = [(0.3, 5.0, 3.0), (0.5, 2.0, 1.0), (0.2, 4.0, 2.0), (0.4, 3.0, 1.5),
                (0.1, 6.0, 4.0), (0.6, 1.5, 2.5)] * 4      # (k, add, S0), 24 evaluations


def _fires_at_2(s0, add, k):
    t = T[_AWAY_FROM_2]
    return np.where(t < 2, s0 * np.exp(-k * t), (s0 + add) * np.exp(-k * (t - 2)))


def test_reviewer5_837_a_delayed_event_another_event_triggers_at_time_zero(
        write_model, tmp_path):
    path = write_model('chained', CHAINED_EVENTS)
    actions = (_time_course('t'), _time_course('u'))
    mutants = (_mutant('_m', ('add', '*', 2.0)),)
    try:
        _model(path, {'k': 0.3, 'add': 5.0, 'S': 3.0}, actions, mutants)
    except pset.PybnfError as refused:
        # Refusing the model at load is a remedy too, if the message names the delayed event.
        assert 'B' in refused.message
        return
    for k, add, s0 in _EVALUATIONS:
        result = _model(path, {'k': k, 'add': add, 'S': s0}, actions, mutants).execute(
            str(tmp_path), 'x', 100)
        for run, scale in (('t', 1), ('u', 1), ('t_m', 2), ('u_m', 2)):
            _close(np.asarray(result[run]['S'])[_AWAY_FROM_2], _fires_at_2(s0, scale * add, k))


# --------------------------------------------------------------------------------------------
# The refusal against RoadRunner's own reading of the file.
#
# Same decay, one event: trigger kk > 0, delay 2, S = S + add, with S0 = 1, add = 1, k = 0.3.
# Loaded fresh in RoadRunner with the file's values, at t = 3:
#   the event fires at t = 0 (trigger read as initially false):  [S] = 2 exp(-0.3) = 1.48164
#   it never fires (trigger read as initially true):             [S] = exp(-0.9)   = 0.40657
# So RoadRunner alone says how it read each spelling, and PyBNF must refuse exactly the files
# whose event fires. Spellings libSBML reads as false: surrounding whitespace, "0", an entity;
# spellings it does not accept (and so reads as the default, true): FALSE, 0.0, a missing
# attribute. Also a document whose core elements carry a namespace prefix.
def _one_delayed_event(trigger_attributes):
    return _sbml([_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')],
                 _DECAY, events=[_event('ev', _apply('gt', 'kk', _cn(0)), 'S',
                                        _apply('plus', 'S', 'add'), trigger_attributes,
                                        delay=_cn(2))])


def _prefixed(text):
    # Put every SBML core element under the prefix "s"; MathML keeps its own default namespace.
    import re
    mathml = 'math|apply|ci|cn|gt|plus|times|csymbol'
    text = re.sub(rf'<(/?)(?!\?|(?:{mathml})\b)(\w)', r'<\1s:\2', text)
    return text.replace('<s:sbml xmlns=', '<s:sbml xmlns:s=')


_SPELLINGS = {
    'false': _one_delayed_event(_FALSE),
    'padded-false': _one_delayed_event('initialValue=" false " persistent="true"'),
    'false-newline': _one_delayed_event('initialValue="false\n" persistent="true"'),
    'zero': _one_delayed_event('initialValue="0" persistent="true"'),
    'padded-zero': _one_delayed_event('initialValue=" 0" persistent="true"'),
    'entity': _one_delayed_event('initialValue="&#102;alse" persistent="true"'),
    'single-quotes': _one_delayed_event("initialValue='false' persistent='true'"),
    'prefixed-namespace': _prefixed(_one_delayed_event(_FALSE)),
    'level-3-version-2': _one_delayed_event(_FALSE).replace(
        'level3/version1/core" level="3" version="1"',
        'level3/version2/core" level="3" version="2"'),
    'upper-case': _one_delayed_event('initialValue="FALSE" persistent="true"'),
    'zero-point-zero': _one_delayed_event('initialValue="0.0" persistent="true"'),
    'missing': _one_delayed_event('persistent="true"'),
    'true': _one_delayed_event(_TRUE),
}


@pytest.mark.parametrize('spelling', sorted(_SPELLINGS))
def test_reviewer5_837_the_refusal_follows_what_roadrunner_reads_as_false(
        write_model, tmp_path, spelling):
    path = write_model('spelled', _SPELLINGS[spelling])
    at_3 = float(np.asarray(roadrunner.RoadRunner(path).simulate(
        0, 3, steps=3, selections=['[S]']))[-1, 0])
    fired, never = 2 * np.exp(-0.3), np.exp(-0.9)
    assert min(abs(at_3 - fired), abs(at_3 - never)) < 1e-3 * never
    fires = abs(at_3 - fired) < abs(at_3 - never)
    if fires:
        with pytest.raises(pset.PybnfError, match=r'initialValue is false: ev\.'):
            _model(path, {'k': 0.3}, (_time_course('t'),))
    else:
        # RoadRunner runs the event as initialValue="true": it never fires, [S] = S0 exp(-k t).
        result = _model(path, {'k': 0.5, 'S': 3.0}, (_time_course('t'),)).execute(
            str(tmp_path), 'x', 100)
        _close(result['t']['S'], 3.0 * np.exp(-0.5 * T))


# A hierarchical model (SBML comp package): the delayed initialValue="false" event sits in a
# submodel, where a parser that reads only model/listOfEvents of the file would not see it.
# RoadRunner flattens the model (the event becomes sub__ev), and a fresh load fires it:
# [sub__S](3) = 2 exp(-0.3), as above. So PyBNF must refuse it, naming sub__ev.
def test_reviewer5_837_a_delayed_event_in_a_submodel_is_refused(write_model):
    inner = _body([_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')],
                  _DECAY, events=[_event('ev', _apply('gt', 'kk', _cn(0)), 'S',
                                         _apply('plus', 'S', 'add'), _FALSE, delay=_cn(2))])
    comp = 'http://www.sbml.org/sbml/level3/version1/comp/version1'
    path = write_model('hierarchical', (
        '<?xml version="1.0" encoding="UTF-8"?>'
        f'<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:comp="{comp}" '
        'level="3" version="1" comp:required="true"><model id="top"><comp:listOfSubmodels>'
        '<comp:submodel comp:id="sub" comp:modelRef="inner"/></comp:listOfSubmodels></model>'
        f'<comp:listOfModelDefinitions><comp:modelDefinition id="inner">{inner}'
        '</comp:modelDefinition></comp:listOfModelDefinitions></sbml>'))
    at_3 = float(np.asarray(roadrunner.RoadRunner(path).simulate(
        0, 3, steps=3, selections=['[sub__S]']))[-1, 0])
    assert abs(at_3 - 2 * np.exp(-0.3)) < 1e-3
    with pytest.raises(pset.PybnfError, match=r'initialValue is false: sub__ev\.'):
        _model(path, {'sub__k': 0.3}, (_time_course('t'),))


# --------------------------------------------------------------------------------------------
# Events the refusal leaves alone, with a trigger that depends on the fitted values.
#
# S -> 0 at c*k*[S]; Y takes part in no reaction (Y0 = 1). Event: trigger S < thr, Y = Y + add.
# S only falls, so S < thr first holds at t* = ln(S0/thr)/k when S0 > thr, and holds from t = 0
# when S0 < thr. With initialValue="true" an event whose trigger is true from the start never
# fires, so
#   S0 < thr:  [Y](t) = 1
#   S0 > thr:  [Y](t) = 1 for t < t* + delay, 1 + add after
# and [S](t) = S0 exp(-k t) throughout. The file has S0 = 1 < thr = 2 (true at t = 0 in the
# file); the evaluations and the condition thr*4 move S0 to either side of thr, so the trigger's
# state at t = 0 differs between the file, the run and the condition. The values of k keep
# t* + delay at least 0.03 from every output time.
def _threshold_event(delay):
    return _sbml([_species('S', 1), _species('Y', 1)],
                 [('k', _K, 'true'), ('add', 1, 'true'), ('thr', 2, 'true')], _DECAY,
                 events=[_event('ev', _apply('lt', 'S', 'thr'), 'Y', _apply('plus', 'Y', 'add'),
                                _TRUE, delay=_cn(delay) if delay else None)])


@pytest.mark.parametrize('delay', [0.0, 1.0], ids=['undelayed', 'delayed'])
def test_reviewer5_837_a_trigger_whose_start_state_the_fitted_values_decide(
        write_model, tmp_path, delay):
    path = write_model('threshold', _threshold_event(delay))
    actions = (_time_course('t'), _time_course('u'))
    mutants = (_mutant('_m', ('thr', '*', 4.0)),)
    evaluations = [(0.37, 2.0, 5.0, 2.0), (0.53, 3.0, 1.0, 2.0), (0.71, 5.0, 7.0, 3.0),
                   (0.37, 3.0, 1.0, 3.0), (0.53, 2.0, 7.0, 2.0), (0.71, 5.0, 5.0, 3.0)] * 3
    for k, add, s0, thr in evaluations:                       # (k, add, S0, thr)
        result = _model(path, {'k': k, 'add': add, 'S': s0, 'thr': thr}, actions,
                        mutants).execute(str(tmp_path), 'x', 100)
        for run, scale in (('t', 1), ('u', 1), ('t_m', 4), ('u_m', 4)):
            _close(result[run]['S'], s0 * np.exp(-k * T))
            if s0 < scale * thr:
                _close(result[run]['Y'], np.ones(7))
            else:
                fires = np.log(s0 / (scale * thr)) / k + delay
                assert np.min(np.abs(T - fires)) > 0.03
                _close(result[run]['Y'], np.where(T < fires, 1.0, 1.0 + add))


# A delayed event still pending when a run ends must not reach the next run.
# Trigger time >= 1 (initialValue="true"), delay 4, useValuesFromTriggerTime: at t = 5,
# S = S(1) + add. Action a ends at t = 3, with the event pending; action b ends at t = 8:
#   a: [S](t) = S0 exp(-k t)
#   b: [S](t) = S0 exp(-k t) for t < 5, (S0 exp(-k) + add) exp(-k (t - 5)) for t > 5
# (t = 5 is left out). A pending event carried over from a would fire in b before t = 5, or
# with another evaluation's values.
def test_reviewer5_837_an_event_pending_at_the_end_of_a_run_does_not_reach_the_next(
        write_model, tmp_path):
    path = write_model('pending', _sbml(
        [_species('S', 1)], [('k', _K, 'true'), ('add', 1, 'true')], _DECAY,
        events=[_event('ev', _apply('geq', _TIME, _cn(1)), 'S', _apply('plus', 'S', 'add'),
                       _TRUE, delay=_cn(4))]))
    actions = (_time_course('a', time='3'), _time_course('b', time='8'),
               _time_course('a2', time='3'), _time_course('b2', time='8'))
    mutants = (_mutant('_m', ('add', '*', 2.0)),)
    t3, t8 = np.arange(4.0), np.arange(9.0)
    keep = t8 != 5
    for k, add, s0 in _EVALUATIONS[:12]:
        result = _model(path, {'k': k, 'add': add, 'S': s0}, actions, mutants).execute(
            str(tmp_path), 'x', 100)
        for suffix, scale in (('', 1), ('_m', 2)):
            late = np.where(t8 < 5, s0 * np.exp(-k * t8),
                            (s0 * np.exp(-k) + scale * add) * np.exp(-k * (t8 - 5)))
            for run in ('a', 'a2'):
                _close(result[run + suffix]['S'], s0 * np.exp(-k * t3))
            for run in ('b', 'b2'):
                _close(np.asarray(result[run + suffix]['S'])[keep], late[keep])


# --------------------------------------------------------------------------------------------
# The integrator is selected after a run's writes; models of one file meet one cached runner
# holding CVODE, Euler, RK4 and Gillespie in turn.
#
# Compartment c = 2; -> X at c*(P*Bd + Q); Bd is a boundary species; P = 3*kk and Q = 2*kk by
# initialAssignment. So [X](t) = (P*Bd + Q) t, linear in t and exact for Euler and RK4 too.
# What each write means (ADR-0154): a written kk or Bd feeds the assignments; a written P or Q
# replaces its assignment for the run, and a later write to kk leaves it alone; a relative
# condition acts on the value the run would otherwise start from; a scan value replaces the
# value for that point. A stochastic run counts molecules: 2*[X](t) is Poisson with mean
# 2 (P Bd + Q) t, and is accepted within 6 standard deviations.
# At 5bf36b11 this sequence ended in a segmentation fault on RoadRunner 2.7.0 and 2.10.0 (a
# write through the runner itself once the runner held an Euler integrator).
INTEGRATORS = _sbml(
    [_species('X', 0), _species('Bd', 1.5, boundary=True, constant=True)],
    [('kk', 1, 'true'), ('P', 0, 'true'), ('Q', 0, 'true')],
    [_reaction('r', [], ['X'], _apply('times', 'c', _apply('plus', _apply('times', 'P', 'Bd'),
                                                           'Q')))],
    assignments=[('P', _apply('times', _cn(3), 'kk')), ('Q', _apply('times', _cn(2), 'kk'))])


def _slope(free, mutations=(), scan=None):
    """P*Bd + Q for a run with the free values, then the mutations, then the scan point."""
    inputs = {'kk': 1.0, 'Bd': 1.5}
    inputs.update({n: v for n, v in free.items() if n in inputs})
    fixed = {n: v for n, v in free.items() if n in ('P', 'Q')}

    def current(name):
        if name in fixed:
            return fixed[name]
        return {'P': 3 * inputs['kk'], 'Q': 2 * inputs['kk']}.get(name, inputs.get(name))

    def write(name, value):
        (fixed if name in ('P', 'Q') else inputs)[name] = value

    for name, op, value in mutations:
        # Applied in order: a relative operator reads the state the earlier writes left.
        write(name, value if op == '=' else current(name) * value)
    if scan:
        write(*scan)
    return current('P') * inputs['Bd'] + current('Q')


_GRID = (1.0, 2.0, 3.0)
_INTEGRATOR_STEPS = [
    # integrator, free values, condition, actions as (kind, method, scanned parameter)
    ('euler', {'kk': 2.0}, [('P', '=', 2.0)], [('tc', 'ode', None), ('scan', 'ode', 'P')]),
    ('euler', {'P': 4.0, 'Bd': 0.5}, [('Q', '*', 3.0)], [('scan', 'ode', 'Q'), ('tc', 'ode', None)]),
    ('cvode', {'kk': 1.5}, [], [('tc', 'ssa', None), ('scan', 'ode', 'P'), ('scan', 'ode', 'kk')]),
    ('rk4', {'Q': 2.0, 'kk': 0.5}, [('kk', '=', 3.0)], [('scan', 'ode', 'P'), ('tc', 'ode', None)]),
    ('gillespie', {'kk': 2.0}, [], [('scan', 'ode', 'P'), ('tc', 'ode', None)]),
    ('euler', {'kk': 4.0}, [('P', '*', 2.0), ('Bd', '=', 3.0)],
     [('tc', 'ode', None), ('scan', 'ode', 'Q'), ('scan', 'ssa', 'Bd')]),
    ('cvode', {'P': 2.0, 'Q': 0.5}, [('kk', '*', 2.0)], [('scan', 'ode', 'kk'), ('tc', 'ode', None)]),
    ('euler', {'P': 2.0, 'Q': 0.5}, [], [('tc', 'ode', None), ('tc', 'ode', None)]),
    # A condition on a target the kept runner still defines, after Euler runs on that runner.
    ('euler', {'P': 4.0}, [('Q', '=', 3.0)], [('tc', 'ode', None), ('tc', 'ode', None)]),
]


def test_reviewer5_837_one_cached_runner_under_every_integrator_in_turn(write_model, tmp_path):
    path = write_model('integrators', INTEGRATORS)
    for integrator, free, mutations, kinds in _INTEGRATOR_STEPS * 2:
        actions = tuple(
            _time_course(f'a{j}', method=method) if kind == 'tc'
            else _scan(param, 1, 3, 1, f'a{j}', method=method)
            for j, (kind, method, param) in enumerate(kinds))
        mutants = (_mutant('_m', *mutations),) if mutations else ()
        result = _model(path, free, actions, mutants, integrator=integrator).execute(
            str(tmp_path), 'x', 100)
        for j, (kind, method, param) in enumerate(kinds):
            for suffix, applied in [('', [])] + ([('_m', mutations)] if mutations else []):
                if kind == 'tc':
                    expected = _slope(free, applied) * T
                else:
                    expected = np.array([_slope(free, applied, (param, x)) * 6 for x in _GRID])
                actual = np.asarray(result[f'a{j}{suffix}']['X'], dtype=float)
                if integrator == 'gillespie' or method == 'ssa':
                    assert actual.shape == expected.shape
                    assert np.all(np.abs(2 * actual - 2 * expected)
                                  <= 6 * np.sqrt(2 * expected) + ATOL)
                else:
                    _close(actual, expected)


# The reuse rule itself (ADR-0154, "Integrators"): a cached runner that holds another
# integrator is kept when every initialAssignment target the model may write is already removed
# from it, and rebuilt when one is not; a runner that holds only CVODE is kept in both cases.
# Values as above: free P and Q, so [X](t) = (P*Bd + Q) t with Bd = 1.5; a scan of Q over 1, 2,
# 3 gives (P*Bd + x) 6 at t = 6.
@pytest.mark.parametrize('integrator, rebuilt', [('euler', True), ('gillespie', True),
                                                 ('cvode', False)])
def test_reviewer5_837_a_runner_holding_another_integrator_is_rebuilt_only_when_needed(
        write_model, tmp_path, integrator, rebuilt):
    path = write_model('reuse', INTEGRATORS)
    stochastic = integrator == 'gillespie'

    def check(actual, expected):
        if stochastic:
            assert np.all(np.abs(2 * np.asarray(actual) - 2 * expected)
                          <= 6 * np.sqrt(2 * expected) + ATOL)
        else:
            _close(actual, expected)

    first = _model(path, {'P': 2.0}, (_time_course('t'),), integrator=integrator)
    check(first.execute(str(tmp_path), 'x', 100)['t']['X'], (2.0 * 1.5 + 2.0) * T)
    runner = pset._RUNNER_CACHE[path]
    # P is the only target this model writes and it is already removed: the runner is kept.
    again = _model(path, {'P': 4.0}, (_time_course('t'),), integrator=integrator)
    check(again.execute(str(tmp_path), 'x', 100)['t']['X'], (4.0 * 1.5 + 2.0) * T)
    assert pset._RUNNER_CACHE[path] is runner
    # A scan of Q would write Q through the runner itself: rebuilt if it holds another integrator.
    scanned = _model(path, {'P': 4.0}, (_scan('Q', 1, 3, 1, 's'),), integrator=integrator)
    check(scanned.execute(str(tmp_path), 'x', 100)['s']['X'],
          np.array([(4.0 * 1.5 + x) * 6 for x in _GRID]))
    assert (pset._RUNNER_CACHE[path] is not runner) == rebuilt


# --------------------------------------------------------------------------------------------
# Finding 2. A steady state RoadRunner's solver reaches, in a model that has an
# initialAssignment, with a fitted parameter listed after the assignment's target.
#
# -> X at c*P*Bd, X -> 0 at c*kd*[X]; P = 3*kk by initialAssignment (kk = 1, Bd = 1.5, neither
# written), parameters listed kk, P, kd. At the steady state P*Bd = kd*[X], so
#   [X] = 3 kk Bd / kd = 4.5 / kd.
# On RoadRunner 2.9.2 and 2.10.0, steadyState() sets kd back to the file's 0.5 and returns 9.0
# for every kd (RoadRunner alone does the same after model['init(kd)'] = x and resetAll(); with
# kd listed before P it is right). 2.7.0 and 2.12.0 are right. Lanl main at 6b39e0b6 is wrong on
# 2.10.0 too, in the steady state and in the time course after it.
@pytest.mark.xfail(RR_VERSION < (2, 12), strict=False,
                   reason='review 5, finding 2: RoadRunner 2.9.2 and 2.10.0 steadyState() puts '
                          'a written parameter listed after an initialAssignment target back to '
                          "the file's value")
def test_reviewer5_837_a_steady_state_with_a_parameter_listed_after_an_assignment_target(
        write_model, tmp_path):
    path = write_model('steady', _sbml(
        [_species('X', 0), _species('Bd', 1.5, boundary=True, constant=True)],
        [('kk', 1, 'true'), ('P', 0, 'true'), ('kd', 0.5, 'true')],
        [_reaction('r', [], ['X'], _apply('times', 'c', 'P', 'Bd')),
         _reaction('d', ['X'], [], _apply('times', 'c', 'kd', 'X'))],
        assignments=[('P', _apply('times', _cn(3), 'kk'))]))
    actions = (_time_course('s', time='200', steady_state='1'),
               _time_course('t', time='200', step='200'))
    for kd in (0.25, 1.0, 0.5, 2.0, 0.125, 0.75):
        result = _model(path, {'kd': kd}, actions).execute(str(tmp_path), 'x', 100)
        # [X](200) = (4.5/kd)(1 - exp(-200 kd)), which is 4.5/kd to 1e-10 for kd >= 0.125.
        _close(np.asarray(result['t']['X'])[-1], 4.5 / kd)
        _close(np.asarray(result['s']['X'])[-1], 4.5 / kd)
