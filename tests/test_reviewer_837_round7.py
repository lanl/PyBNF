"""Seventh independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the review of commit 6feda4c4, which builds a fresh runner for every run of a model
with a delayed event, refuses such a model off CVODE, and reads a delay that is the number 0 as
no delay.

Written by the round-7 reviewer, not the author. Every expected value is a closed form given in
the comment above the test, or (two tests, named there) a fresh RoadRunner run of a file written
with the intended values; none comes from PyBNF. Models: compartment c = 2; S decays by
``S -> 0`` at rate c*k*S, so [S](t) = S0 exp(-k t) between events; Y has no reaction, so it
changes only when an event assigns it.

Tolerance: ``rtol=1e-4`` for the CVODE runs, as in the earlier review files.

At the reviewed commit 6feda4c4 two tests fail and are marked ``xfail`` (not strict):

* ``test_reviewer7_837_a_model_pickled_before_the_change_still_runs`` (review finding 1):
  ``_load_runner`` reads ``self._fresh_runner_each_run`` directly, so a model object pickled
  before the attribute existed (the models inside a fit's ``alg_backup.bp`` /
  ``alg_finished.bp``, which ``pybnf -r`` unpickles and runs) raises ``AttributeError`` in its
  first run. At 1ed35a9d the same object ran: the other attributes this pull request adds are
  read with a fallback. Every RoadRunner SBML model is affected, with or without an event.

* ``test_reviewer7_837_an_undelayed_event_true_from_the_start_never_fires_off_cvode``
  (review finding 2, on lanl main too): the RoadRunner defect the commit refuses delayed
  events for under Euler and Gillespie is not about the delay. On a freshly built runner those
  integrators fire any event whose trigger has ``initialValue="true"`` and is true at t = 0,
  with no delay and with a zero delay too. PyBNF accepts those models there, and the first run
  on each built runner is wrong: the first run of a worker process, and with ``SbmlModel``
  (``wall_time_sim`` set) the first action of every evaluation. The commit's texts state the
  defect for delayed events only, and "Not fixed here" does not list the rest.

Changed by the author for the sixth commit: ``_load_runner`` reads the delayed events through
``_delayed_event_names``, which, for a model pickled before they were recorded, reads them from
a fresh build and checks the model then as a load does. The pickle test's ``xfail`` mark is
removed, and a test of that check is added at the end of its section. Finding 2 is on lanl
main too and is listed in ADR-0154 under "Not fixed here"; its test stays an expected failure.

How it runs: with pytest on libroadrunner 2.12.0 (copy the file into ``tests/``); on 2.10.0 and
2.7.0, which have no pytest, with the stand-in ``review6/standin7.py`` after copying the file
into ``review6/shim7/tests/``
(``MOD=tests.test_reviewer_837_round7 sh run.sh 27 br standin7.py``). No test starts a
subprocess. The comp test returns early where RoadRunner cannot load a comp model.
"""
import copy
import os
import pickle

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
_CORE = 'http://www.sbml.org/sbml/level3/version1/core'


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


def _event(eid, trigger, variable, law, delay_xml=''):
    """An event with initialValue="true"; ``delay_xml`` is the whole <delay> element."""
    return (f'<event id="{eid}" useValuesFromTriggerTime="true">'
            f'<trigger {_TRUE}><math {_MATH}>{trigger}</math>'
            f'</trigger>{delay_xml}<listOfEventAssignments><eventAssignment variable="{variable}">'
            f'<math {_MATH}>{law}</math></eventAssignment></listOfEventAssignments></event>')


def _delay(math):
    return f'<delay><math {_MATH}>{math}</math></delay>'


def _model_body(species, parameters, reactions, events=(), assignments=()):
    params = ''.join(f'<parameter id="{p}" value="{v}" constant="{c}"/>'
                     for p, v, c in parameters)
    ias = ''.join(f'<initialAssignment symbol="{s}"><math {_MATH}>{law}</math>'
                  '</initialAssignment>' for s, law in assignments)
    return ('<listOfCompartments><compartment id="c" size="2" constant="true"/>'
            f'</listOfCompartments><listOfSpecies>{"".join(species)}</listOfSpecies>'
            f'<listOfParameters>{params}</listOfParameters>'
            + (f'<listOfInitialAssignments>{ias}</listOfInitialAssignments>' if ias else '')
            + (f'<listOfEvents>{"".join(events)}</listOfEvents>' if events else '')
            + f'<listOfReactions>{"".join(reactions)}</listOfReactions>')


def _sbml(species, parameters, reactions, events=(), assignments=()):
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            f'<sbml xmlns="{_CORE}" level="3" version="1"><model id="m">'
            + _model_body(species, parameters, reactions, events, assignments)
            + '</model></sbml>')


_DECAY = [_reaction('r', ['S'], [], _apply('times', 'c', 'k', 'S'))]
# (k, add, S0) of successive evaluations; no two neighbours share a value.
_EVALUATIONS = [(0.2, 5.0, 3.0), (0.5, 2.0, 1.5), (0.1, 6.0, 4.0), (0.3, 3.0, 2.0)]
# The switched model: trigger time >= 1 and on > 0.5 (initialValue="true"), delay 4,
# useValuesFromTriggerTime, S := S + add. With on = 1 it triggers at t = 1 and executes at
# t = 5 with S(1) + add; with on = 0 it never triggers.
_SWITCH = _apply('and', _apply('geq', _TIME, _cn(1)), _apply('gt', 'on', _cn(0.5)))
_SWITCHED = _sbml(
    [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('on', 1, 'true')], _DECAY,
    events=[_event('ev', _SWITCH, 'S', _apply('plus', 'S', 'add'), _delay(_cn(4)))])
_T8 = np.arange(9.0)


def _no_event(k, s0, t=_T8):
    return s0 * np.exp(-k * np.asarray(t, float))


def _fired_at_5(k, add, s0):
    # [S](t) = S0 exp(-k t) for t < 5;  (S0 exp(-k) + add) exp(-k (t - 5)) for t > 5.
    return np.where(_T8 < 5, s0 * np.exp(-k * _T8),
                    (s0 * np.exp(-k) + add) * np.exp(-k * (_T8 - 5)))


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


def _pset(values):
    return pset.PSet([pset.FreeParameter(name, 'uniform_var', 0.0, 1e9, value)
                      for name, value in values.items()])


def _model(path, values, actions, mutants=(), **keys):
    model = pset.SbmlModelNoTimeout(os.path.basename(path), path, pset=_pset(values),
                                    actions=actions, **keys)
    for mutant in mutants:
        model.add_mutant(mutant)
    return model


def _time_course(suffix, time='6', step='1', **more):
    return pset.TimeCourse(dict(time=time, step=step, suffix=suffix, **more))


def _close(got, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(got, float), np.asarray(expected, float),
                               rtol=rtol, atol=ATOL)


# --------------------------------------------------------------------------------------------
# Finding 1: a model object pickled before this commit.
#
# A fit's backup file holds the pickled algorithm with its model objects, and `pybnf -r`
# unpickles and runs them. A model pickled by an earlier PyBNF has none of the attributes this
# pull request sets in __init__. The earlier commits read theirs with a fallback
# (_initial_assignment_targets, _species_sized_by_assignment, getattr(self, '_run_pins', None)),
# and ADR-0154 says "a model pickled before these attributes existed reads the assignment
# targets from a fresh build". The object below is such a model: built, then stripped of every
# attribute lanl main does not set, then pickled and loaded.
#   plain:   no event.            [S](t) = S0 exp(-k t)
#   delayed: the switched model.  Evaluation A (on = 1, to t = 3) leaves the event pending;
#            evaluation B (on = 0, to t = 8) never triggers it: [S](t) = S0 exp(-k t).
# At 6feda4c4 both raise AttributeError: no attribute '_fresh_runner_each_run'. At 1ed35a9d
# the plain model runs right.
_NEW_ATTRIBUTES = ('_fresh_runner_each_run', '_delayed_events', '_initial_assignment_ids',
                   '_sized_species', '_run_pins', '_run_values')


def _as_pickled_before_the_change(model):
    for name in _NEW_ATTRIBUTES:
        model.__dict__.pop(name, None)
    return pickle.loads(pickle.dumps(model))


@pytest.mark.parametrize('kind', ['plain', 'delayed'])
def test_reviewer7_837_a_model_pickled_before_the_change_still_runs(write_model, tmp_path, kind):
    if kind == 'plain':
        path = write_model('plain', _sbml([_species('S', 1)], [('k', 0.3, 'true')], _DECAY))
        for k, _, s0 in _EVALUATIONS:
            old = _as_pickled_before_the_change(
                _model(path, {'k': k, 'S': s0}, (_time_course('b', time='8'),)))
            _close(old.execute(str(tmp_path), 'x', 100)['b']['S'], _no_event(k, s0))
        return
    path = write_model('switched', _SWITCHED)
    for k, add, s0 in _EVALUATIONS:
        values = {'k': k, 'add': add, 'S': s0}
        _as_pickled_before_the_change(_model(
            path, dict(values, on=1.0), (_time_course('a', time='3'),))).execute(
                str(tmp_path), 'x', 100)
        old = _as_pickled_before_the_change(
            _model(path, dict(values, on=0.0), (_time_course('b', time='8'),)))
        _close(old.execute(str(tmp_path), 'x', 100)['b']['S'], _no_event(k, s0))


# Author's addition (sixth commit). A model pickled before the delayed events were recorded is
# checked as a load checks it when it first reads them: the switched model, pickled as above
# with the Euler integrator it was started with, raises the off-CVODE refusal before its first
# run, naming the delayed event; the same object under CVODE runs to its closed form.
def test_reviewer7_837_a_model_pickled_before_the_change_is_checked_before_its_first_run(
        write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    k, add, s0 = _EVALUATIONS[0]
    values = {'k': k, 'add': add, 'S': s0, 'on': 0.0}
    model = _model(path, values, (_time_course('b', time='8'),))
    model.integrator = 'euler'
    old = _as_pickled_before_the_change(model)
    with pytest.raises(pset.PybnfError, match='execution delay: ev, and sbml_integrator = euler'):
        old.execute(str(tmp_path), 'x', 100)
    model = _model(path, values, (_time_course('b', time='8'),))
    old = _as_pickled_before_the_change(model)
    _close(old.execute(str(tmp_path), 'x', 100)['b']['S'], _no_event(k, s0))


# --------------------------------------------------------------------------------------------
# A pending delayed event and conditions.
#
# The switched model with the evaluation's own value on = 0 and a condition `_m` that sets
# on = 1. Actions: b (to t = 8), then a (to t = 3). The runs of one evaluation are, in order,
# base b, base a, _m b, _m a; `_m a` ends with the event pending (triggered at 1, due at 5),
# and the next evaluation's first run is base b, which never triggers it.
#   base b: S0 exp(-k t)                    base a: S0 exp(-k t), t <= 3
#   _m b:   S0 exp(-k t) for t < 5, (S0 exp(-k) + add) exp(-k (t - 5)) for t > 5 (t = 5 left out)
#   _m a:   S0 exp(-k t), t <= 3
def test_reviewer7_837_an_event_pending_after_a_condition_does_not_reach_the_next_evaluation(
        write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    actions = (_time_course('b', time='8'), _time_course('a', time='3'))
    mutants = (pset.MutationSet((pset.Mutation('on', '=', 1.0),), suffix='_m'),)
    keep = _T8 != 5
    for k, add, s0 in _EVALUATIONS * 2:
        result = _model(path, {'k': k, 'add': add, 'S': s0, 'on': 0.0}, actions,
                        mutants).execute(str(tmp_path), 'x', 100)
        _close(result['b']['S'], _no_event(k, s0))
        _close(result['a']['S'], _no_event(k, s0, _T8[:4]))
        _close(np.asarray(result['b_m']['S'])[keep], _fired_at_5(k, add, s0)[keep])
        _close(result['a_m']['S'], _no_event(k, s0, _T8[:4]))
    assert path not in pset._RUNNER_CACHE


# --------------------------------------------------------------------------------------------
# A pending delayed event and the steady-state fallback.
#
# RoadRunner's steadyState() refuses every model with an event, so a steady-state action of the
# switched model integrates to its `time` (3) on the runner prepared for it and scores the last
# row: [S](3) = S0 exp(-3 k), with the event pending when on = 1. The time course after it runs
# to t = 8. With on = 1 it has its own event at t = 5; with on = 0 (the next evaluation) none.
#   ss, second row: S0 exp(-3 k), either way
#   b, on = 1: S0 exp(-k t) for t < 5, (S0 exp(-k) + add) exp(-k (t - 5)) for t > 5
#   b, on = 0: S0 exp(-k t)
def test_reviewer7_837_an_event_pending_after_a_steady_state_fallback_does_not_reach_the_next_run(
        write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    actions = (_time_course('ss', time='3', steady_state='1'), _time_course('b', time='8'))
    keep = _T8 != 5
    for k, add, s0 in _EVALUATIONS:
        values = {'k': k, 'add': add, 'S': s0}
        on = _model(path, dict(values, on=1.0), actions).execute(str(tmp_path), 'x', 100)
        off = _model(path, dict(values, on=0.0), actions).execute(str(tmp_path), 'x', 100)
        for result in (on, off):
            _close(np.asarray(result['ss']['S'])[-1], s0 * np.exp(-3 * k))
        _close(np.asarray(on['b']['S'])[keep], _fired_at_5(k, add, s0)[keep])
        _close(off['b']['S'], _no_event(k, s0))


# --------------------------------------------------------------------------------------------
# A fresh runner per run, a write through the runner itself, and a trigger whose state at
# t = 0 the run's values decide.
#
# Parameters: thr = 2*base by an initialAssignment (base = 1 in the file, so thr = 2), k, add.
# Species S (decays) and Y (no reaction). Event: trigger S < thr (initialValue="true"),
# delay d = 1.5, useValuesFromTriggerTime, Y := Y + add.
# In the file S = 1 < thr = 2: the trigger is true at t = 0, and the event never fires.
# The fit writes S0 and thr (an initialAssignment target, so the write goes through the runner
# itself and compiles the model again on RoadRunner 2.9.2 and later):
#   S0 > thr: the trigger turns true at t* = ln(S0 / thr) / k and the event executes at
#             t* + 1.5:  [Y](t) = Y0 for t < t* + 1.5,  Y0 + add for t > t* + 1.5
#   S0 < thr: true from the start, never fires: [Y](t) = Y0
# Each evaluation has a time course and a scan of thr over two values (also through the runner
# itself, on a runner built for each point), read at t = 6:
#   scan row: Y0 + add where the point's thr < S0 and ln(S0 / thr) / k + 1.5 < 6, else Y0.
# The same under the condition `_m` (add*2), where add is 2 add in every line above; the scan's
# second point is prepared on its own runner and must carry the condition too.
# The values below keep every switch time at least 0.15 from an output time.
_THRESHOLD = _sbml(
    [_species('S', 1), _species('Y', 1)],
    [('base', 1, 'true'), ('thr', 0, 'true'), ('k', 0.3, 'true'), ('add', 1, 'true')], _DECAY,
    events=[_event('ev', _apply('lt', 'S', 'thr'), 'Y', _apply('plus', 'Y', 'add'),
                   _delay(_cn(1.5)))],
    assignments=[('thr', _apply('times', _cn(2), 'base'))])


def test_reviewer7_837_a_delayed_event_follows_a_written_assignment_target_in_every_run(
        write_model, tmp_path):
    path = write_model('threshold', _THRESHOLD)
    t = np.arange(7.0)
    scanned = (0.5, 3.5)
    actions = (_time_course('t'),
               pset.ParamScan(dict(param='thr', min=str(scanned[0]), max=str(scanned[1]),
                                   step=str(scanned[1] - scanned[0]), time='6', suffix='sc')),
               _time_course('u'))
    mutants = (pset.MutationSet((pset.Mutation('add', '*', 2.0),), suffix='_m'),)

    def y_at(time, s0, thr, k, add, y0):
        if s0 < thr:
            return np.full(np.shape(time), y0)
        return np.where(np.asarray(time, float) < np.log(s0 / thr) / k + 1.5, y0, y0 + add)

    # (S0, thr, k, add, Y0): switch at ln(3)/0.5 + 1.5 = 3.70; never (S0 < thr);
    # ln(4)/0.6 + 1.5 = 3.81; ln(1.5)/0.3 + 1.5 = 2.85; never.
    for s0, thr, k, add, y0 in [(3.0, 1.0, 0.5, 5.0, 2.0), (1.0, 2.5, 0.5, 2.0, 1.5),
                                (4.0, 1.0, 0.6, 6.0, 4.0), (3.0, 2.0, 0.3, 3.0, 1.0),
                                (2.0, 3.0, 0.2, 4.0, 0.5)] * 2:
        result = _model(path, {'S': s0, 'thr': thr, 'k': k, 'add': add, 'Y': y0},
                        actions, mutants).execute(str(tmp_path), 'x', 100)
        for suffix, scale in (('', 1), ('_m', 2)):
            for run in ('t', 'u'):
                _close(result[run + suffix]['Y'], y_at(t, s0, thr, k, scale * add, y0))
                _close(result[run + suffix]['S'], s0 * np.exp(-k * t))
            _close(result['sc' + suffix]['Y'],
                   [float(y_at(6.0, s0, x, k, scale * add, y0)) for x in scanned])


# --------------------------------------------------------------------------------------------
# The best-fit file of a model with a delayed event.
#
# save() writes the switched model with the fitted values as initial values. Oracle: the
# closed form, applied to a fresh RoadRunner run of the saved file (not to PyBNF's output):
#   [S](t) = S0 exp(-k t) for t < 5;  (S0 exp(-k) + add) exp(-k (t - 5)) for t > 5
# The save comes after a run that left the event pending, and must not carry it into the file
# or into the run after the save (on = 0: S0 exp(-k t)).
def test_reviewer7_837_the_saved_file_of_a_delayed_model_runs_the_fitted_model(
        write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    keep = _T8 != 5
    for k, add, s0 in _EVALUATIONS:
        model = _model(path, {'k': k, 'add': add, 'S': s0, 'on': 1.0},
                       (_time_course('a', time='3'),))
        model.execute(str(tmp_path), 'x', 100)
        model.save(str(tmp_path / 'best'))
        saved = roadrunner.RoadRunner(str(tmp_path / 'best.xml'))
        got = np.asarray(saved.simulate(0, 8, steps=8, selections=['time', '[S]']))[:, 1]
        _close(got[keep], _fired_at_5(k, add, s0)[keep])
        for other in (copy.deepcopy(model), pickle.loads(pickle.dumps(model))):
            other.param_set = _pset({'k': k, 'add': add, 'S': s0, 'on': 0.0})
            other.actions = [_time_course('b', time='8')]
            _close(other.execute(str(tmp_path), 'x', 100)['b']['S'], _no_event(k, s0))


# --------------------------------------------------------------------------------------------
# A delayed event inside a comp submodel.
#
# The switched model as the model definition `inner`, instantiated once as submodel A of an
# otherwise empty model. RoadRunner flattens it on load: the species is A__S, the parameters
# A__k, A__add, A__on, and the event is in the flattened model's listOfEvents, where the
# delay check (which reads only model/listOfEvents) must find it. Evaluation A (on = 1, to
# t = 3) leaves the event pending; evaluation B (on = 0, to t = 8): [A__S](t) = S0 exp(-k t).
def test_reviewer7_837_a_delayed_event_in_a_comp_submodel_is_counted(write_model, tmp_path):
    comp = 'http://www.sbml.org/sbml/level3/version1/comp/version1'
    inner = _model_body(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('on', 1, 'true')], _DECAY,
        events=[_event('ev', _SWITCH, 'S', _apply('plus', 'S', 'add'), _delay(_cn(4)))])
    path = write_model('comp', (
        '<?xml version="1.0" encoding="UTF-8"?>'
        f'<sbml xmlns="{_CORE}" xmlns:comp="{comp}" level="3" version="1" comp:required="true">'
        '<model id="outer"><comp:listOfSubmodels><comp:submodel comp:id="A" '
        'comp:modelRef="inner"/></comp:listOfSubmodels></model>'
        f'<comp:listOfModelDefinitions><comp:modelDefinition id="inner">{inner}'
        '</comp:modelDefinition></comp:listOfModelDefinitions></sbml>'))
    try:
        flat = roadrunner.RoadRunner(path)   # kept in a name: its model dies with it
    except RuntimeError:
        return  # this RoadRunner cannot load a comp model
    ids = flat.model.getFloatingSpeciesIds()
    assert list(ids) == ['A__S']
    for k, add, s0 in _EVALUATIONS:
        values = {'A__k': k, 'A__add': add, 'A__S': s0}
        first = _model(path, dict(values, A__on=1.0), (_time_course('a', time='3'),))
        assert first._delayed_event_names() == ('A__ev',)  # author: the sixth commit's name
        first.execute(str(tmp_path), 'x', 100)
        result = _model(path, dict(values, A__on=0.0), (_time_course('b', time='8'),)).execute(
            str(tmp_path), 'x', 100)
        _close(result['b']['A__S'], _no_event(k, s0))


# --------------------------------------------------------------------------------------------
# The zero-delay parser against RoadRunner's own reading of each spelling.
#
# Y has no reaction. Event: trigger time >= 1 (initialValue="true"), the <delay> under test,
# Y := Y + 1. Oracle: a fresh RoadRunner run of that file under CVODE with output every 0.5 to
# t = 4. Y first reads 2 at t = 1 + delay, so RoadRunner runs the delay as none exactly when Y
# is 2 at t = 1. The parser reads the text RoadRunner gives back (getSBML), as __init__ does.
# Required (the direction that gives wrong results): where RoadRunner delays the event, or
# never fires it by t = 4, the parser counts it as delayed. `sure_zero` marks the spellings
# that are the number 0 by the MathML definition; for those the parser must also say "not
# delayed", so that a COPASI file is not rebuilt or refused.
_M = 'http://www.w3.org/1998/Math/MathML'
_SPELLINGS = [
    ('cn-0', _delay('<cn>0</cn>'), True),
    ('cn-2', _delay('<cn>2</cn>'), False),
    ('cn-0-with-units', (f'<delay><math {_MATH} xmlns:sbml="{_CORE}"><cn sbml:units="second">0</cn>'
                         '</math></delay>'), True),
    ('prefixed-0', f'<delay><m:math xmlns:m="{_M}"><m:cn>0</m:cn></m:math></delay>', True),
    ('prefixed-2', f'<delay><m:math xmlns:m="{_M}"><m:cn>2</m:cn></m:math></delay>', False),
    ('e-notation-2e0', _delay('<cn type="e-notation">2<sep/>0</cn>'), False),
    ('e-notation-0e3', _delay('<cn type="e-notation">0<sep/>3</cn>'), True),
    ('rational-0-over-0', _delay('<cn type="rational">0<sep/>0</cn>'), False),
    ('comment-inside-cn', _delay('<cn>0<!-- x -->2</cn>'), False),
    ('semantics-2', _delay('<semantics><cn>2</cn></semantics>'), False),
    ('piecewise-2', _delay('<piecewise><piece><cn>2</cn><true/></piece></piecewise>'), False),
    ('parameter-d', _delay('<ci>d</ci>'), False),
    ('infinity', _delay('<infinity/>'), False),
    ('notes-then-2', ('<delay><notes><p xmlns="http://www.w3.org/1999/xhtml">n</p></notes>'
                      f'<math {_MATH}><cn>2</cn></math></delay>'), False),
    ('annotation-holds-0-math-2', (f'<delay><annotation><math {_MATH}><cn>0</cn></math>'
                                   f'</annotation><math {_MATH}><cn>2</cn></math></delay>'), False),
    ('annotation-holds-2-math-0', (f'<delay><annotation><math {_MATH}><cn>2</cn></math>'
                                   f'</annotation><math {_MATH}><cn>0</cn></math></delay>'), True),
]


@pytest.mark.parametrize('name, delay_xml, sure_zero', _SPELLINGS,
                         ids=[spelling[0] for spelling in _SPELLINGS])
def test_reviewer7_837_the_parser_counts_every_delay_roadrunner_runs_as_one(
        write_model, name, delay_xml, sure_zero):
    path = write_model('spelled', _sbml(
        [_species('Y', 1)], [('d', 2, 'true')], [],
        events=[_event('ev', _apply('geq', _TIME, _cn(1)), 'Y', _apply('plus', 'Y', _cn(1)),
                       delay_xml)]))
    runner = roadrunner.RoadRunner(path)
    y = np.asarray(runner.simulate(0, 4, steps=8, selections=['time', '[Y]']))[:, 1]
    roadrunner_runs_no_delay = y[2] > 1.5   # the row at t = 1
    _, delayed = pset._events_that_can_start_a_delay_at_time_zero(runner.getSBML())
    if not roadrunner_runs_no_delay:
        assert delayed == ['ev']
    if sure_zero:
        assert roadrunner_runs_no_delay
        assert delayed == []


# --------------------------------------------------------------------------------------------
# Finding 2: under Euler and Gillespie, an event WITHOUT a delay that is true from the start.
#
# -> X at c*5 (so the stochastic integrator has a reaction to step through); Y has none.
# Event: trigger kk > 0.2 (initialValue="true"), Y := Y + add, with no <delay> or with a delay
# that is the number 0. The file has kk = 0 and every evaluation writes kk >= 0.5, so the
# trigger is true from t = 0 on and never turns true: the event never fires, and
#   [Y](t) = Y0 at every t, in every run.
# This is round 6's test of its finding 2 with the delay taken away. A refusal at load is an
# accepted remedy, as it was there. At 6feda4c4 and on lanl main the model loads under euler
# and gillespie, and the first run after the runner is built has Y = Y0 + add (the worker's
# first evaluation, action t), on RoadRunner 2.7.0 and 2.12.0. CVODE is the control.
def _true_from_the_start(write_model, tmp_path, integrator, delay):
    path = write_model('true_at_zero', _sbml(
        [_species('Y', 1), _species('X', 0)], [('add', 1, 'true'), ('kk', 0, 'true')],
        [_reaction('r', [], ['X'], _apply('times', 'c', _cn(5)))],
        events=[_event('B', _apply('gt', 'kk', _cn(0.2)), 'Y', _apply('plus', 'Y', 'add'),
                       _delay(_cn(0)) if delay == 'zero' else '')]))
    actions = (_time_course('t', subdivisions='20'), _time_course('u', subdivisions='20'))
    try:
        _model(path, {'kk': 1.0}, actions, integrator=integrator)
    except pset.PybnfError:
        return  # refused at load
    for (_, add, y0), kk in zip(_EVALUATIONS, (1.0, 0.5, 2.0, 0.7)):
        result = _model(path, {'add': add, 'Y': y0, 'kk': kk}, actions,
                        integrator=integrator).execute(str(tmp_path), 'x', 100)
        for run in ('t', 'u'):
            _close(result[run]['Y'], np.full(7, y0))


_OFF_CVODE = [(integrator, delay) for delay in ('none', 'zero')
              for integrator in ('euler', 'gillespie')]


@pytest.mark.xfail(strict=False, reason=(
    'round-7 finding 2, on main too and listed under "Not fixed here" in ADR-0154: under '
    'euler and gillespie a freshly built RoadRunner '
    'fires any event whose trigger has initialValue="true" and is true at t = 0, delayed or '
    'not; the commit refuses only the delayed ones, so the first run on each built runner of '
    'an accepted model is wrong'))
@pytest.mark.parametrize('integrator, delay', _OFF_CVODE,
                         ids=[f'{i}-delay-{d}' for i, d in _OFF_CVODE])
def test_reviewer7_837_an_undelayed_event_true_from_the_start_never_fires_off_cvode(
        write_model, tmp_path, integrator, delay):
    _true_from_the_start(write_model, tmp_path, integrator, delay)


@pytest.mark.parametrize('delay', ['none', 'zero'])
def test_reviewer7_837_an_undelayed_event_true_from_the_start_never_fires_under_cvode(
        write_model, tmp_path, delay):
    _true_from_the_start(write_model, tmp_path, 'cvode', delay)


# --------------------------------------------------------------------------------------------
# RK4 with a delayed event: accepted, and no run reaches the next.
#
# ADR-0154 lists "with the RK4 integrator, no event fires" under "Not fixed here" and does not
# refuse a delayed event under rk4. Oracle: for each run, a fresh RoadRunner under rk4 on a
# file written with the run's values (the switched model, S0, k, add and on in the file). So
# the test holds whether or not a RoadRunner release fires the event under rk4: PyBNF's run
# must equal the fresh run of the model with those values, and the on = 0 run after an on = 1
# run must show no event. Tolerance 1e-9 relative: the same integrator on the same model.
def test_reviewer7_837_rk4_runs_a_delayed_model_as_a_fresh_roadrunner_does(write_model, tmp_path):
    path = write_model('switched', _SWITCHED)

    def fresh(k, add, s0, on, end, steps=None):
        text = _sbml([_species('S', s0)],
                     [('k', k, 'true'), ('add', add, 'true'), ('on', on, 'true')], _DECAY,
                     events=[_event('ev', _SWITCH, 'S', _apply('plus', 'S', 'add'),
                                    _delay(_cn(4)))])
        runner = roadrunner.RoadRunner(write_model(f'fresh_{k}_{add}_{on}_{end}', text))
        runner.setIntegrator('rk4')
        return np.asarray(runner.simulate(0, end, steps=steps or end,
                                          selections=['time', '[S]']))[:, 1]

    for k, add, s0 in _EVALUATIONS:
        values = {'k': k, 'add': add, 'S': s0}
        short = _model(path, dict(values, on=1.0), (_time_course('a', time='3'),),
                       integrator='rk4').execute(str(tmp_path), 'x', 100)
        _close(short['a']['S'], fresh(k, add, s0, 1.0, 3), rtol=1e-9)
        long_ = _model(path, dict(values, on=0.0), (_time_course('b', time='8'),),
                       integrator='rk4').execute(str(tmp_path), 'x', 100)
        _close(long_['b']['S'], fresh(k, add, s0, 0.0, 8), rtol=1e-9)
        # A scan under rk4: each point's own runner must run rk4 too. Rows: [S](8) at
        # add = 1 and add = 2 with on = 1, from a fresh rk4 run of a file with those values.
        scan = pset.ParamScan(dict(param='add', min='1', max='2', step='1', time='8',
                                   suffix='sc'))
        rows = _model(path, dict(values, on=1.0), (scan,), integrator='rk4').execute(
            str(tmp_path), 'x', 100)
        # One step from 0 to 8, as the scan takes: simulate(0, time, steps=1).
        _close(rows['sc']['S'], [fresh(k, x, s0, 1.0, 8, steps=1)[-1] for x in (1.0, 2.0)],
               rtol=1e-9)
        # rk4 with a fixed step of 1 and k <= 0.5: local error (k h)^5 / 120 <= 2.6e-4 a step.
        _close(long_['b']['S'], _no_event(k, s0), rtol=5e-3)


# --------------------------------------------------------------------------------------------
# The refusal off CVODE: a scan with method ssa, at construction and through add_action, names
# the delayed events (by position where one has no id) and the action; rk4 and an ode scan are
# accepted. Two delayed events: `ev`, and one without an id at position 2 in listOfEvents.
def test_reviewer7_837_an_ssa_scan_of_a_delayed_model_is_refused_and_names_the_events(
        write_model):
    second = _event('x', _SWITCH, 'S', _cn(1), _delay(_cn(2))).replace(' id="x"', '')
    path = write_model('two_delays', _sbml(
        [_species('S', 1)], [('k', 0.3, 'true'), ('add', 1, 'true'), ('on', 1, 'true')], _DECAY,
        events=[_event('ev', _SWITCH, 'S', _apply('plus', 'S', 'add'), _delay(_cn(4))), second]))

    def scan(method):
        return pset.ParamScan(dict(param='add', min='1', max='2', step='1', time='3',
                                   suffix='sc', method=method))
    values = {'k': 0.3}
    named = (r"execution delay: ev, the event at position 2 in listOfEvents, and the 'sc' "
             r"action's method ssa")
    with pytest.raises(pset.PybnfError, match=named):
        _model(path, values, (_time_course('t'), scan('ssa')))
    model = _model(path, values, (_time_course('t'), scan('ode')), integrator='rk4')
    with pytest.raises(pset.PybnfError, match=named):
        model.add_action(scan('ssa'))
    # The refused action was not added, and the model still counts as deterministic.
    assert [a.suffix for a in model.actions] == ['t', 'sc']
    assert not model.stochastic
