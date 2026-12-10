"""Sixth independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the review of commit 1ed35a9d, which refuses a model that has an event whose trigger
has ``initialValue="false"`` and an event with a delay.

Written by the round-6 reviewer, not the author. Every expected value is a closed form given in
the comment above the test; none comes from PyBNF. Models: compartment c = 2; S decays by
``S -> 0`` at rate c*k*S, so [S](t) = S0 exp(-k t) between events; Y has no reaction, so it
changes only when an event assigns it and every integrator is exact for it.

Tolerance: ``rtol=1e-4`` for the CVODE runs, as in the earlier review files.

At the reviewed commit 1ed35a9d these tests failed (they were marked ``xfail``, not strict):

* the three ``pending`` tests (review finding 1): a delayed event that is still pending when a
  run ends stays in the cached RoadRunner (no reset clears it) and fires in a later run, of the
  same or the next evaluation, with the earlier run's values. ADR-0154 said it "does not reach
  the next run"; the round-5 test that checks this runs the short action before the long one
  with the same values, where the carried event and the run's own coincide. Each test accepts
  either remedy: a refusal at load, or right results.
* ``test_reviewer6_837_a_delayed_event_true_from_the_start_never_fires[euler|gillespie]``
  (review finding 2): with ``sbml_integrator`` euler or gillespie, the first run on a freshly
  built runner fires a delayed event whose trigger has ``initialValue="true"`` and is true at
  t = 0. The commit's reason for the rule ("nothing else fires at t = 0") holds for CVODE only.

Changed by the author for the fifth commit, which builds a fresh runner for every run of a
model with a delayed event: the ``xfail`` marks are removed from the three ``pending`` tests,
which now give right results. A fresh runner for every run makes finding 2 happen in every run
under euler and gillespie, so the fifth commit refuses a model with a delayed event under those
integrators, and their two cases now expect that refusal. A delay that is the number 0 no
longer counts as a delay, so the zero-delay model is accepted, and its test also checks that.
"""
import os

import numpy as np
import pytest

from .context import pset

pytestmark = pytest.mark.roadrunner
roadrunner = pytest.importorskip('roadrunner')

RTOL = 1e-4
ATOL = 1e-9

_MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'
_TIME = ('<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">'
         'time</csymbol>')
_TRUE = 'initialValue="true" persistent="true"'
_FALSE = 'initialValue="false" persistent="true"'


def _apply(op, *terms):
    return f'<apply><{op}/>' + ''.join(
        t if t.startswith('<') else f'<ci>{t}</ci>' for t in terms) + '</apply>'


def _cn(value):
    return f'<cn>{value}</cn>'


def _species(sid, conc):
    return (f'<species id="{sid}" compartment="c" initialConcentration="{conc}" '
            'hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>')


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
    ident = f' id="{eid}"' if eid else ''
    return (f'<event{ident} useValuesFromTriggerTime="true">'
            f'<trigger {trigger_attributes}><math {_MATH}>{trigger}</math>'
            f'</trigger>{lag}<listOfEventAssignments><eventAssignment variable="{variable}">'
            f'<math {_MATH}>{law}</math></eventAssignment></listOfEventAssignments></event>')


def _sbml(species, parameters, reactions, events=()):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            '<model id="m"><listOfCompartments><compartment id="c" size="2" constant="true"/>'
            f'</listOfCompartments><listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>'
            + (f'<listOfEvents>{"".join(events)}</listOfEvents>' if events else '')
            + f'<listOfReactions>{"".join(reactions)}</listOfReactions></model></sbml>')


_DECAY = [_reaction('r', ['S'], [], _apply('times', 'c', 'k', 'S'))]
# (k, add, S0) of successive evaluations; no two neighbours share a value.
_EVALUATIONS = [(0.2, 5.0, 3.0), (0.5, 2.0, 1.5), (0.1, 6.0, 4.0), (0.3, 3.0, 2.0)]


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


def _close(got, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(got, float), np.asarray(expected, float),
                               rtol=rtol, atol=ATOL)


def _refused(path, values, actions):
    """Whether the model is refused at load, which is an accepted remedy for a model
    RoadRunner cannot run right."""
    try:
        _model(path, values, actions)
    except pset.PybnfError:
        return True
    return False


# --------------------------------------------------------------------------------------------
# Finding 1: a delayed event pending at the end of a run.
#
# Event: trigger time >= ton (initialValue="true"), delay 4, useValuesFromTriggerTime: at
# t = ton + 4, S = S(ton) + add = S0 exp(-k ton) + add. ton is fitted (0.5 to 2.5), like k, add
# and S0. The long action b (to t = 8) comes first and the short action a (to t = 3) last, so
# each evaluation ends with the event pending (triggered at ton < 3, due at ton + 4 > 3). In
# every evaluation, with due = ton + 4:
#   b: [S](t) = S0 exp(-k t) for t < due;  (S0 exp(-k ton) + add) exp(-k (t - due)) for t > due
#   a: [S](t) = S0 exp(-k t)
# An output time equal to due is left out. At 1ed35a9d the event left pending by evaluation
# i's action a fires in evaluation i+1's action b, at evaluation i's ton + 4 and with
# evaluation i's S(ton) + add.
def test_reviewer6_837_an_event_pending_after_the_last_action_does_not_reach_the_next_evaluation(
        write_model, tmp_path):
    path = write_model('pending_last', _sbml(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('ton', 1, 'true')],
        _DECAY,
        events=[_event('ev', _apply('geq', _TIME, 'ton'), 'S', _apply('plus', 'S', 'add'),
                       _TRUE, delay=_cn(4))]))
    actions = (_time_course('b', time='8'), _time_course('a', time='3'))
    if _refused(path, {'k': 0.3}, actions):
        return
    t3, t8 = np.arange(4.0), np.arange(9.0)
    for (k, add, s0), ton in zip(_EVALUATIONS, (1.0, 1.5, 0.5, 2.5)):
        result = _model(path, {'k': k, 'add': add, 'S': s0, 'ton': ton}, actions).execute(
            str(tmp_path), 'x', 100)
        due = ton + 4
        keep = t8 != due
        late = np.where(t8 < due, s0 * np.exp(-k * t8),
                        (s0 * np.exp(-k * ton) + add) * np.exp(-k * (t8 - due)))
        _close(result['a']['S'], s0 * np.exp(-k * t3))
        _close(np.asarray(result['b']['S'])[keep], late[keep])


# The same, with a trigger the fitted value `on` switches: time >= 1 and on > 0.5, delay 4.
# Evaluation A has on = 1 and one time course to t = 3 (the event is pending when it ends).
# Evaluation B has on = 0: the trigger is never true, so [S](t) = S0 exp(-k t) to t = 8, with
# nothing left out. At 1ed35a9d evaluation B jumps at t = 5 to evaluation A's S(1) + add.
def test_reviewer6_837_a_pending_event_does_not_fire_in_an_evaluation_that_never_triggers_it(
        write_model, tmp_path):
    trigger = _apply('and', _apply('geq', _TIME, _cn(1)), _apply('gt', 'on', _cn(0.5)))
    path = write_model('pending_switch', _sbml(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('on', 1, 'true')], _DECAY,
        events=[_event('ev', trigger, 'S', _apply('plus', 'S', 'add'), _TRUE, delay=_cn(4))]))
    short, long_ = (_time_course('a', time='3'),), (_time_course('b', time='8'),)
    if _refused(path, {'k': 0.3}, short):
        return
    t8 = np.arange(9.0)
    for k, add, s0 in _EVALUATIONS:
        _model(path, {'k': k, 'add': add, 'S': s0, 'on': 1.0}, short).execute(
            str(tmp_path), 'x', 100)
        result = _model(path, {'k': k, 'add': add, 'S': s0, 'on': 0.0}, long_).execute(
            str(tmp_path), 'x', 100)
        _close(result['b']['S'], s0 * np.exp(-k * t8))


# The same inside one evaluation: a scan of `off` over {0, 1} with time 3, then a time course
# to t = 8. Trigger: time >= 1 and off < 0.5, delay 4. The evaluation's own value is off = 1.
# The scan point off = 0 triggers the event at t = 1 and ends at t = 3 with it pending; the
# point off = 1 and the time course never trigger it. So both scan rows are [S](3) =
# S0 exp(-3 k), and the time course is [S](t) = S0 exp(-k t) to t = 8. At 1ed35a9d the time
# course jumps at t = 5 to S(1) + add.
def test_reviewer6_837_an_event_pending_after_a_scan_point_does_not_reach_the_next_action(
        write_model, tmp_path):
    trigger = _apply('and', _apply('geq', _TIME, _cn(1)), _apply('lt', 'off', _cn(0.5)))
    path = write_model('pending_scan', _sbml(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('off', 1, 'true')], _DECAY,
        events=[_event('ev', trigger, 'S', _apply('plus', 'S', 'add'), _TRUE, delay=_cn(4))]))
    actions = (pset.ParamScan(dict(param='off', min='0', max='1', step='1', time='3',
                                   suffix='sc')),
               _time_course('b', time='8'))
    if _refused(path, {'k': 0.3}, actions):
        return
    t8 = np.arange(9.0)
    for k, add, s0 in _EVALUATIONS:
        result = _model(path, {'k': k, 'add': add, 'S': s0, 'off': 1.0}, actions).execute(
            str(tmp_path), 'x', 100)
        _close(result['sc']['S'], [s0 * np.exp(-3 * k)] * 2)
        _close(result['b']['S'], s0 * np.exp(-k * t8))


# --------------------------------------------------------------------------------------------
# Finding 2, and the rule's reason under CVODE: "a trigger with initialValue="true" fires only
# when it turns true".
#
# -> X at c*5 (so the stochastic integrator has a reaction to step through); Y has none.
# Event: trigger kk > 0.2 (initialValue="true"), delay 2, Y := Y + add. The file has kk = 0
# (trigger false in the file) and every evaluation writes kk >= 0.5, so the trigger is true
# from t = 0 on and never turns true: the event never fires and [Y](t) = Y0 at every t. With
# euler or gillespie, at 1ed35a9d, the first run after the runner is built has Y = Y0 + add
# from t = 3 on. From the fifth commit on (author's change) those two integrators refuse the
# model at load, naming the delayed event.
@pytest.mark.parametrize('integrator', ['cvode', 'euler', 'gillespie'])
def test_reviewer6_837_a_delayed_event_true_from_the_start_never_fires(
        write_model, tmp_path, integrator):
    path = write_model('true_at_zero', _sbml(
        [_species('Y', 1), _species('X', 0)], [('add', 1, 'true'), ('kk', 0, 'true')],
        [_reaction('r', [], ['X'], _apply('times', 'c', _cn(5)))],
        events=[_event('B', _apply('gt', 'kk', _cn(0.2)), 'Y', _apply('plus', 'Y', 'add'),
                       _TRUE, delay=_cn(2))]))
    actions = (_time_course('t', subdivisions='20'), _time_course('u', subdivisions='20'))
    if integrator != 'cvode':
        with pytest.raises(pset.PybnfError, match=r'execution delay: B, and sbml_integrator = '
                                                  + integrator):
            _model(path, {'add': 1.0, 'Y': 1.0, 'kk': 1.0}, actions, integrator=integrator)
        return
    for (_, add, y0), kk in zip(_EVALUATIONS, (1.0, 0.5, 2.0, 0.7)):
        result = _model(path, {'add': add, 'Y': y0, 'kk': kk}, actions,
                        integrator=integrator).execute(str(tmp_path), 'x', 100)
        for run in ('t', 'u'):
            _close(result[run]['Y'], np.full(7, y0))


# A delayed event that turns true just after t = 0 is not "triggered at t = 0" and the rule
# accepts it. Trigger time > 0 (initialValue="true"; false at t = 0, true at every t > 0),
# delay 2, useValuesFromTriggerTime, S := S + add. It triggers at t -> 0+, where S = S0, and
# executes at t = 2:
#   [S](t) = S0 exp(-k t) for t < 2;  (S0 + add) exp(-k (t - 2)) for t > 2   (t = 2 left out)
# with the run's S0, add and k, and twice add under the condition add*2. The same file with
# the event behind an undelayed event that sets a flag at t -> 0+ has the same closed form.
@pytest.mark.parametrize('chained', [False, True])
def test_reviewer6_837_a_delayed_event_triggered_just_after_time_zero_uses_the_runs_values(
        write_model, tmp_path, chained):
    def add_event(trigger):
        return _event('B', trigger, 'S', _apply('plus', 'S', 'add'), _TRUE, delay=_cn(2))
    if chained:
        events = [_event('A', _apply('gt', _TIME, _cn(0)), 'flag', _cn(1), _TRUE),
                  add_event(_apply('gt', 'flag', _cn(0.5)))]
    else:
        events = [add_event(_apply('gt', _TIME, _cn(0)))]
    path = write_model('just_after_zero', _sbml(
        [_species('S', 1)],
        [('k', 0.3, 'true'), ('add', 1, 'true'), ('flag', 0, 'false')], _DECAY, events=events))
    actions = (_time_course('t'), _time_course('u'))
    mutants = (pset.MutationSet((pset.Mutation('add', '*', 2.0),), suffix='_m'),)
    t = np.arange(7.0)
    keep = t != 2
    for k, add, s0 in _EVALUATIONS * 3:
        result = _model(path, {'k': k, 'add': add, 'S': s0}, actions, mutants).execute(
            str(tmp_path), 'x', 100)
        for suffix, scale in (('', 1), ('_m', 2)):
            expected = np.where(t < 2, s0 * np.exp(-k * t),
                                (s0 + scale * add) * np.exp(-k * (t - 2)))
            for run in ('t', 'u'):
                _close(np.asarray(result[run + suffix]['S'])[keep], expected[keep])


# --------------------------------------------------------------------------------------------
# The refusal's message and its second remedy.
#
# Three events, the first and third without an id: an undelayed one with initialValue="false",
# a delayed one named D, and a delayed one with initialValue="false". The message must name
# the first and third as triggers whose initialValue is false, and D and the third as delayed,
# by position (1 and 3) where there is no id.
def test_reviewer6_837_the_refusal_names_each_event_by_id_or_position(write_model):
    later = _apply('geq', _TIME, _cn(1))
    path = write_model('named', _sbml(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true')], _DECAY,
        events=[_event(None, later, 'S', _cn(1), _FALSE),
                _event('D', later, 'S', _cn(1), _TRUE, delay=_cn(2)),
                _event(None, later, 'S', _cn(1), _FALSE, delay=_cn(2))]))
    starters, delayed = pset._events_that_can_start_a_delay_at_time_zero(open(path).read())
    assert starters == ['the event at position 1 in listOfEvents',
                        'the event at position 3 in listOfEvents']
    assert delayed == ['D', 'the event at position 3 in listOfEvents']
    with pytest.raises(pset.PybnfError) as info:
        _model(path, {'k': 0.3}, (_time_course('t'),))
    message = str(info.value)
    for name in starters + delayed:
        assert name in message


# The message's second remedy: where the trigger cannot be true at t = 0, set
# initialValue="true". Trigger time >= 1, delay 2, useValuesFromTriggerTime, S := S + add:
# triggered at t = 1, executed at t = 3 with S(1) + add, whatever initialValue is:
#   [S](t) = S0 exp(-k t) for t < 3;  (S0 exp(-k) + add) exp(-k (t - 3)) for t > 3
# (t = 3 left out). With initialValue="false" the model is refused; with "true" it must load
# and give the closed form.
def test_reviewer6_837_the_second_remedy_loads_and_runs_the_same_model(write_model, tmp_path):
    def text(attributes):
        return _sbml([_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true')], _DECAY,
                     events=[_event('ev', _apply('geq', _TIME, _cn(1)), 'S',
                                    _apply('plus', 'S', 'add'), attributes, delay=_cn(2))])
    actions = (_time_course('t'), _time_course('u'))
    with pytest.raises(pset.PybnfError, match='initialValue'):
        _model(write_model('remedy_false', text(_FALSE)), {'k': 0.3}, actions)
    path = write_model('remedy_true', text(_TRUE))
    t = np.arange(7.0)
    keep = t != 3
    for k, add, s0 in _EVALUATIONS * 3:
        result = _model(path, {'k': k, 'add': add, 'S': s0}, actions).execute(
            str(tmp_path), 'x', 100)
        expected = np.where(t < 3, s0 * np.exp(-k * t),
                            (s0 * np.exp(-k) + add) * np.exp(-k * (t - 3)))
        for run in ('t', 'u'):
            _close(np.asarray(result[run]['S'])[keep], expected[keep])


# --------------------------------------------------------------------------------------------
# Finding 3: the rule counts a delay whose math is the literal 0, which COPASI writes on every
# event (examples/yeast_cell_cycle has five). Event: initialValue="false", trigger kk > 0 (true
# at t = 0), delay 0, S := S + add. It fires at t = 0 with the run's values:
#   [S](t) = (S0 + add) exp(-k t) for t >= 1   (t = 0 left out)
# The model is refused at 1ed35a9d; with the check switched off RoadRunner gives the closed
# form in every run, so the refusal is wider than the defect it guards against. The second
# half of this test documents that; it is not a request to keep the refusal. From the fifth
# commit on a delay that is the number 0 is no delay, and the model is accepted (author's
# addition: the first load below, with the check on).
def test_reviewer6_837_a_refused_model_whose_only_delay_is_zero_runs_right_in_roadrunner(
        write_model, tmp_path):
    path = write_model('zero_delay', _sbml(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('kk', 1, 'true')], _DECAY,
        events=[_event('ev', _apply('gt', 'kk', _cn(0)), 'S', _apply('plus', 'S', 'add'),
                       _FALSE, delay=_cn(0))]))
    actions = (_time_course('t'), _time_course('u'))
    mutants = (pset.MutationSet((pset.Mutation('add', '*', 2.0),), suffix='_m'),)
    assert not _refused(path, {'k': 0.3}, actions)
    check = pset._events_that_can_start_a_delay_at_time_zero
    pset._events_that_can_start_a_delay_at_time_zero = lambda text: ([], [])
    try:
        t = np.arange(7.0)
        for k, add, s0 in _EVALUATIONS * 6:
            result = _model(path, {'k': k, 'add': add, 'S': s0}, actions, mutants).execute(
                str(tmp_path), 'x', 100)
            for suffix, scale in (('', 1), ('_m', 2)):
                expected = (s0 + scale * add) * np.exp(-k * t)
                for run in ('t', 'u'):
                    _close(np.asarray(result[run + suffix]['S'])[1:], expected[1:])
    finally:
        pset._events_that_can_start_a_delay_at_time_zero = check
