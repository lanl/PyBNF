"""Eighth independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the review of commit 35ead38d, which reads the delayed events of a model pickled
before they were recorded (``_delayed_event_names``) and checks such a model then as a load
checks it (``_refuse_events``).

Written by the round-8 reviewer, not the author. Every expected value is a closed form given in
the comment above the test, a fresh RoadRunner run of a file PyBNF saved (one test, named
there), or the rule ADR-0154 states (decisions 6 and 7: which models are refused); none comes
from PyBNF's simulation output. Models: compartment c = 2; S decays by ``S -> 0`` at rate
c*k*S, so [S](t) = S0 exp(-k t) between events.

"A model pickled before the change" is a model object stripped of every attribute lanl main
(6b39e0b6) does not set and then pickled and loaded, as in the round-7 file. The review also
resumed real backups written by main and by 1ed35a9d with ``python -m pybnf -r`` (see the
report); these tests are the in-process form of what it found there.

Tolerance: ``rtol=1e-4`` for the CVODE runs, as in the earlier review files.

At the reviewed commit 35ead38d two tests fail and are marked ``xfail`` (not strict):

* ``test_reviewer8_837_a_refused_backup_model_stops_the_fit_with_wall_time_sim`` (finding 1):
  with ``wall_time_sim`` set the model is an ``SbmlModel``, whose ``execute`` runs in a
  subprocess. The lazy check raises its ``PybnfError`` there, the subprocess exits non-zero,
  and ``execute`` raises ``CalledProcessError``, which ``Job.run_simulation`` scores as one
  failed simulation. So a resumed fit does not stop "before its first run": every remaining
  simulation fails, and the refusal is printed only when the fit ends and the main process
  saves the best-fit model. Without ``wall_time_sim`` the ``PybnfError`` stops the fit at the
  first job.

* ``test_reviewer8_837_a_backup_model_reads_its_events_once_not_in_every_evaluation``
  (finding 2): the record ``_delayed_event_names`` makes goes onto the per-evaluation copy
  (``copy_with_param_set``), not onto the unpickled model, so the fresh build and the check
  run again in every evaluation of the resumed fit: three builds per evaluation of a model
  with no event (two at 1ed35a9d, none for a model loaded now or on main).

Changed by the author for the seventh commit, which gives a model pickled before the records
existed a ``__setstate__``: unpickling it reads the records from one fresh build and checks it
as a load does. So a refused backup model is refused while the backup loads, in the main
process, before any simulation, with or without ``wall_time_sim``, and with a hint that a
saved fit keeps its settings (finding 3); and the copies each evaluation makes inherit the
records. The two ``xfail`` marks are removed. The tests that expected the refusal from
``execute`` now expect it from the unpickling (``_backup_model``); their oracle, the rule and
its message, is unchanged.

How it runs: with pytest on libroadrunner 2.12.0 (copy the file into ``tests/``); on 2.10.0 and
2.7.0, which have no pytest, with the stand-in ``review6/standin7.py`` after copying the file
into ``review6/shim7/tests/``
(``MOD=tests.test_reviewer_837_round8 SKIP_SUBPROCESS=1 sh run.sh 27 <checkout> standin7.py``).
The tests that take ``cls`` start a subprocess when it is ``SbmlModel``.
"""
import os
import pickle
import subprocess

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
_CORE = 'http://www.sbml.org/sbml/level3/version1/core'


def _apply(op, *terms):
    return f'<apply><{op}/>' + ''.join(
        t if t.startswith('<') else f'<ci>{t}</ci>' for t in terms) + '</apply>'


def _cn(value):
    return f'<cn>{value}</cn>'


def _event(eid, trigger, delay=None, initial='true'):
    """An event that sets S := S + add, with useValuesFromTriggerTime."""
    lag = f'<delay><math {_MATH}>{delay}</math></delay>' if delay else ''
    return (f'<event id="{eid}" useValuesFromTriggerTime="true">'
            f'<trigger initialValue="{initial}" persistent="true"><math {_MATH}>{trigger}</math>'
            f'</trigger>{lag}<listOfEventAssignments><eventAssignment variable="S">'
            f'<math {_MATH}>{_apply("plus", "S", "add")}</math></eventAssignment>'
            '</listOfEventAssignments></event>')


def _sbml(events=()):
    """S decays at rate c*k*S; parameters k, add and off; the events given."""
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            f'<sbml xmlns="{_CORE}" level="3" version="1"><model id="m">'
            '<listOfCompartments><compartment id="c" size="2" constant="true"/>'
            '</listOfCompartments><listOfSpecies><species id="S" compartment="c" '
            'initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" '
            'constant="false"/></listOfSpecies><listOfParameters>'
            '<parameter id="k" value="0.3" constant="true"/>'
            '<parameter id="add" value="1" constant="true"/>'
            '<parameter id="off" value="0" constant="true"/></listOfParameters>'
            + (f'<listOfEvents>{"".join(events)}</listOfEvents>' if events else '')
            + '<listOfReactions><reaction id="r" reversible="false" fast="false">'
            '<listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/>'
            f'</listOfReactants><kineticLaw><math {_MATH}>{_apply("times", "c", "k", "S")}</math>'
            '</kineticLaw></reaction></listOfReactions></model></sbml>')


_AFTER_1 = _apply('geq', _TIME, _cn(1))
# The switched model: trigger time >= 1 and off < 0.5 (initialValue="true"), delay 4,
# S := S(trigger time) + add. With off = 0 it triggers at t = 1 and executes at t = 5; with
# off = 1 it never triggers. A run with off = 0 that ends before t = 5 leaves it pending.
_SWITCH = _apply('and', _AFTER_1, _apply('lt', 'off', _cn(0.5)))
_SWITCHED = _sbml([_event('ev', _SWITCH, delay=_cn(4))])
_PLAIN = _sbml()
# (k, add, S0) of successive evaluations; no two neighbours share a value.
_EVALUATIONS = [(0.2, 5.0, 3.0), (0.5, 2.0, 1.5), (0.1, 6.0, 4.0), (0.3, 3.0, 2.0)]
_T8 = np.arange(9.0)


def _no_event(k, s0, t=_T8):
    return s0 * np.exp(-k * np.asarray(t, float))


def _fired_at_5(k, add, s0):
    # [S](t) = S0 exp(-k t) for t < 5;  (S0 exp(-k) + add) exp(-k (t - 5)) for t >= 5.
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


def _time_course(suffix, time='8', step='1', **more):
    return pset.TimeCourse(dict(time=time, step=step, suffix=suffix, **more))


def _scan(param, low, high, step, suffix, time, **more):
    return pset.ParamScan(dict(param=param, min=str(low), max=str(high), step=str(step),
                               time=str(time), suffix=suffix, **more))


def _close(got, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(got, float), np.asarray(expected, float),
                               rtol=rtol, atol=ATOL)


# The attributes this pull request sets on a model that lanl main 6b39e0b6 does not. The review
# read them off real pickles: a model in a backup written by main has none of them, one written
# by 1ed35a9d has all but the first two.
_NEW_ATTRIBUTES = ('_fresh_runner_each_run', '_delayed_events', '_initial_assignment_ids',
                   '_sized_species', '_run_pins', '_run_values')


def _backup_model(path, values, actions, cls=None, integrator='cvode', initial_file=None):
    """The model as a backup written before the change holds it: loaded as lanl main loads it
    (no check; ``initial_file`` is a file this commit accepts, standing in while the object is
    built for a ``path`` it refuses), stripped of the new attributes, pickled and loaded."""
    cls = cls or pset.SbmlModelNoTimeout
    model = cls(os.path.basename(path), initial_file or path, pset=_pset(values),
                actions=(), integrator='cvode')
    model.abs_file_path = path
    # As main's __init__ and add_action leave them, without this commit's refusals.
    model.integrator = integrator
    model.stochastic = integrator == 'gillespie'
    for action in actions:
        model.actions.append(action)
        model.suffixes.append((action.bng_codeword, action.suffix))
        if action.method == 'ssa':
            model.stochastic = True
    for name in _NEW_ATTRIBUTES:
        model.__dict__.pop(name, None)
    return pickle.loads(pickle.dumps(model))


# --------------------------------------------------------------------------------------------
# The lazy check refuses what a load refuses, by every rule, and keeps refusing.
#
# Expected: ADR-0154 decisions 6 and 7. A model with a delayed event is refused under
# sbml_integrator = euler or gillespie, with a time course or a scan whose method is ssa, and
# when an event's trigger has initialValue="false". Each message names the event and the
# setting. The author's test covers Euler; these are the other four ways, each on an object
# that main built and ran. The refusal is raised again by a second run of the same object and
# by a copy, and the object is left ready for a run (no record of a run in progress), so the
# second call does not fail on "called before the previous runner was released" instead.
_FALSE_START = _sbml([_event('ev', _AFTER_1, delay=_cn(4), initial='false')])
_REFUSED = [
    ('gillespie', 'switched', 'execution delay: ev, and sbml_integrator = gillespie'),
    ('ssa', 'switched', "execution delay: ev, and the 'b' action's method ssa"),
    ('scan_ssa', 'switched', "execution delay: ev, and the 'sc' action's method ssa"),
    ('false_start', 'false_start',
     'initialValue is false: ev. It also has events with an execution delay: ev'),
]


@pytest.mark.parametrize('how, model_name, message', _REFUSED, ids=[r[0] for r in _REFUSED])
def test_reviewer8_837_a_backup_model_is_refused_by_every_rule_a_load_applies(
        write_model, tmp_path, how, model_name, message):
    accepted = write_model('plain', _PLAIN)
    path = write_model(model_name, _SWITCHED if model_name == 'switched' else _FALSE_START)
    actions = {'gillespie': (_time_course('b'),),
               'ssa': (_time_course('a'), _time_course('b', method='ssa')),
               'scan_ssa': (_time_course('a'), _scan('add', 1, 2, 1, 'sc', 3, method='ssa')),
               'false_start': (_time_course('b'),)}[how]
    # Author's change (seventh commit): the backup's model is refused while it is unpickled,
    # with a hint that a saved fit keeps the settings it started with.
    with pytest.raises(pset.PybnfError, match=message) as refused:
        _backup_model(path, {'k': 0.2}, actions, initial_file=accepted,
                      integrator='gillespie' if how == 'gillespie' else 'cvode')
    assert 'needs a new fit' in refused.value.message  # eighth commit's wording
    # A load of the same file with the same settings is refused with the same message.
    with pytest.raises(pset.PybnfError, match=message):
        pset.SbmlModelNoTimeout(os.path.basename(path), path, pset=_pset({'k': 0.2}),
                                actions=actions,
                                integrator='gillespie' if how == 'gillespie' else 'cvode')


# --------------------------------------------------------------------------------------------
# The lazy check refuses nothing a load accepts.
#
# Expected: decision 7 refuses only an event with a delay other than the number 0, and not
# under RK4. So a backup model whose event has no delay, or a delay of 0, runs under Euler,
# and one with a delayed event runs under RK4 and CVODE, without raising.
#   CVODE, the switched model, off = 0, to t = 8: _fired_at_5.
#   RK4 (RoadRunner fires no event under it, ADR-0154 "Not fixed here"): S0 exp(-k t), which
#     RK4 at RoadRunner's step meets to 1e-3 here.
# Euler's values are not checked (Euler is not exact, and "Not fixed here" lists its events).
_ACCEPTED = [('undelayed', None, 'euler'), ('zero', _cn(0), 'euler'), ('zero', _cn(0), 'gillespie'),
             ('delayed', _cn(4), 'rk4'), ('delayed', _cn(4), 'cvode')]


@pytest.mark.parametrize('name, delay, integrator', _ACCEPTED,
                         ids=[f'{a[0]}-{a[2]}' for a in _ACCEPTED])
def test_reviewer8_837_a_backup_model_a_load_accepts_is_not_refused(
        write_model, tmp_path, name, delay, integrator):
    path = write_model(name, _sbml([_event('ev', _SWITCH, delay=delay)]))
    k, add, s0 = _EVALUATIONS[0]
    old = _backup_model(path, {'k': k, 'add': add, 'S': s0}, (_time_course('b'),),
                        integrator=integrator)
    result = old.execute(str(tmp_path), 'x', 100)['b']['S']
    if integrator == 'cvode':
        _close(result, _fired_at_5(k, add, s0))
    elif integrator == 'rk4':
        _close(result, _no_event(k, s0), rtol=1e-3)
    # The same file and settings load.
    pset.SbmlModelNoTimeout(os.path.basename(path), path, pset=_pset({'k': k}),
                            actions=(_time_course('b'),), integrator=integrator)


# --------------------------------------------------------------------------------------------
# A scan of a backup model with a delayed event: every point on its own runner.
#
# The switched model. The scan `sc` sweeps off over 0, 1 and runs each point to t = 3: at
# off = 0 the event triggers at t = 1 and is still pending at t = 3 (due at 5); at off = 1 it
# never triggers. Then the time course `b` runs to t = 8 with the evaluation's own off = 1.
#   sc, both points:  [S](3) = S0 exp(-3 k)   (the event has not executed by t = 3)
#   b:                [S](t) = S0 exp(-k t)   (never triggered)
# The scan `sa` sweeps add over 1, 2, 3 to t = 8 in an evaluation with off = 0:
#   sa: [S](8) = (S0 exp(-k) + add) exp(-3 k)
# On a reused runner the event left pending by the off = 0 point fires in a later run.
def test_reviewer8_837_a_scan_of_a_backup_model_starts_every_point_fresh(write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    for k, add, s0 in _EVALUATIONS:
        old = _backup_model(path, {'k': k, 'add': add, 'S': s0, 'off': 1.0},
                            (_scan('off', 0, 1, 1, 'sc', 3), _time_course('b')))
        result = old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)
        _close(result['sc']['S'], [s0 * np.exp(-3 * k)] * 2)
        _close(result['b']['S'], _no_event(k, s0))
        old = _backup_model(path, {'k': k, 'S': s0, 'off': 0.0}, (_scan('add', 1, 3, 1, 'sa', 8),))
        result = old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)
        _close(result['sa']['S'], [(s0 * np.exp(-k) + a) * np.exp(-3 * k) for a in (1, 2, 3)])


# --------------------------------------------------------------------------------------------
# The best-fit file of a backup model with a delayed event.
#
# A fit ends by saving its best model (`save`). For a backup model the first thing `save` does
# is the lazy read. The saved file, run by a fresh RoadRunner with no PyBNF involved, must be
# the fitted model: with k, add and S0 written and off = 0, [S](t) = _fired_at_5(k, add, S0).
def test_reviewer8_837_a_backup_model_saves_the_fitted_model(write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    k, add, s0 = _EVALUATIONS[1]
    old = _backup_model(path, {'k': k, 'add': add, 'S': s0}, (_time_course('b'),))
    old.save(str(tmp_path / 'best'))
    fresh = roadrunner.RoadRunner(str(tmp_path / 'best.xml'))
    _close(fresh.simulate(0, 8, steps=8, selections=['time', '[S]'])[:, 1],
           _fired_at_5(k, add, s0))


# --------------------------------------------------------------------------------------------
# A backup model through a fit's evaluations, with and without wall_time_sim.
#
# As Job._run_models runs it: the unpickled model is kept, and every evaluation runs a
# copy_with_param_set of it. Evaluation A (off = 0, to t = 3) leaves the event pending;
# evaluation B (off = 1, to t = 8) never triggers it: [S](t) = S0 exp(-k t); evaluation C
# (off = 0, to t = 8) fires it at 5 with its own values: _fired_at_5(k, add, S0).
@pytest.mark.parametrize('cls', [pset.SbmlModelNoTimeout, pset.SbmlModel],
                         ids=['in_process', 'subprocess'])
def test_reviewer8_837_a_backup_model_runs_a_fits_evaluations_right(write_model, tmp_path, cls):
    path = write_model('switched', _SWITCHED)
    kept_a = _backup_model(path, {'k': 0.3}, (_time_course('a', time='3'),), cls=cls)
    kept_b = _backup_model(path, {'k': 0.3}, (_time_course('b'),), cls=cls)
    for k, add, s0 in _EVALUATIONS[:2 if cls is pset.SbmlModel else 4]:
        values = {'k': k, 'add': add, 'S': s0}
        kept_a.copy_with_param_set(_pset(dict(values, off=0.0))).execute(str(tmp_path), 'x', 100)
        got = kept_b.copy_with_param_set(_pset(dict(values, off=1.0))).execute(
            str(tmp_path), 'x', 100)
        _close(got['b']['S'], _no_event(k, s0))
        got = kept_b.copy_with_param_set(_pset(dict(values, off=0.0))).execute(
            str(tmp_path), 'x', 100)
        _close(got['b']['S'], _fired_at_5(k, add, s0))


# --------------------------------------------------------------------------------------------
# Finding 1: with wall_time_sim, the refusal of a backup model does not stop the fit.
#
# Expected (the commit message, ADR-0154 and the PR text): "a model this backend now refuses
# raises a PybnfError before its first run, which stops the fit with that message".
# Job.run_simulation stops a fit on a PybnfError from execute and scores a CalledProcessError
# as one failed simulation. So execute must raise PybnfError. In process it does. As an
# SbmlModel (wall_time_sim set) the check runs in the subprocess, whose traceback goes to the
# simulation's log file, and execute raises CalledProcessError: the review's resumed fit ran
# all 16 remaining simulations as failures (objective inf) and printed the refusal only when
# the finished fit saved its best model.
# Author's change (seventh commit): the refusal is raised while the backup's model is
# unpickled, in the main process, so it is reached before the subprocess is.
@pytest.mark.parametrize('cls', [pset.SbmlModel], ids=['subprocess'])
def test_reviewer8_837_a_refused_backup_model_stops_the_fit_with_wall_time_sim(
        write_model, tmp_path, cls):
    path = write_model('switched', _SWITCHED)
    try:
        old = _backup_model(path, {'k': 0.2}, (_time_course('b'),), cls=cls,
                            integrator='euler')
        old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)
    except pset.PybnfError as refusal:
        assert 'execution delay: ev, and sbml_integrator = euler' in str(refusal)
    except subprocess.CalledProcessError:
        raise AssertionError('execute raised CalledProcessError, which a fit scores as one '
                             'failed simulation and runs on; the PybnfError stayed in the '
                             'subprocess')
    else:
        raise AssertionError('a refused model ran')


# The same object without wall_time_sim: the PybnfError reaches the caller (passes).
def test_reviewer8_837_a_refused_backup_model_stops_the_fit_in_process(write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    with pytest.raises(pset.PybnfError, match='execution delay: ev, and sbml_integrator = euler'):
        old = _backup_model(path, {'k': 0.2}, (_time_course('b'),), integrator='euler')
        old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)


# --------------------------------------------------------------------------------------------
# Finding 2: a backup model reads its events again in every evaluation.
#
# Expected (ADR-0154 decision 7): "a model pickled before they were [recorded] reads them from
# a fresh build when it first needs them", and "A model without a delayed event keeps the
# cached runner". So after its first evaluation a model with no event builds no runner: the
# count of builds in evaluations 2 to 5 is 0, as it is for the same model loaded now (the
# control below, which passes) and on lanl main.
# At 35ead38d the count is 3 per evaluation (the delayed events, the assignment targets and the
# sized species, each from its own build), because each record is made on the evaluation's
# copy and the unpickled model never gets it; at 1ed35a9d it was 2. Measured cost, process CPU
# on 2.12.0, median of 20 evaluations of one time course: raf.xml 7.0 ms against 0.3 ms for
# the model loaded now, Romano2014.xml 16 ms against 0.3 ms, yeast.xml 48 ms against 0.4 ms.
def _builds_in_later_evaluations(model, tmp_path, monkeypatch):
    builds = []
    build = pset.SbmlModelNoTimeout._build_runner

    def counted(self):
        builds.append(1)
        return build(self)
    monkeypatch.setattr(pset.SbmlModelNoTimeout, '_build_runner', counted)
    for number in range(5):
        if number == 1:
            del builds[:]
        k = 0.1 * (number + 1)
        got = model.copy_with_param_set(_pset({'k': k, 'S': 2.0})).execute(
            str(tmp_path), 'x', 100)
        _close(got['b']['S'], _no_event(k, 2.0))
    return len(builds)


def test_reviewer8_837_a_model_loaded_now_builds_no_runner_after_its_first_evaluation(
        write_model, tmp_path, monkeypatch):
    path = write_model('plain', _PLAIN)
    model = pset.SbmlModelNoTimeout('plain.xml', path, pset=_pset({'k': 0.3}),
                                    actions=(_time_course('b'),))
    if not hasattr(roadrunner.RoadRunner, 'resetToOrigin'):
        return  # such a RoadRunner is never cached
    assert _builds_in_later_evaluations(model, tmp_path, monkeypatch) == 0


def test_reviewer8_837_a_backup_model_reads_its_events_once_not_in_every_evaluation(
        write_model, tmp_path, monkeypatch):
    path = write_model('plain', _PLAIN)
    old = _backup_model(path, {'k': 0.3}, (_time_course('b'),))
    if not hasattr(roadrunner.RoadRunner, 'resetToOrigin'):
        return
    assert _builds_in_later_evaluations(old, tmp_path, monkeypatch) == 0


# --------------------------------------------------------------------------------------------
# __init__ after the refactor: the order of the checks.
#
# Expected: the order at 6feda4c4 (read from its __init__, and compared over 432 combinations
# of model, integrator, actions and class in the review): the initialValue="false" refusal
# first, then the integrator's, then the first ssa action's in the order the actions were
# given.
def test_reviewer8_837_init_keeps_the_order_of_its_refusals(write_model):
    path = write_model('false_start', _FALSE_START)
    ssa = (_time_course('x', method='ssa'), _time_course('y', method='ssa'))
    with pytest.raises(pset.PybnfError, match='initialValue is false: ev'):
        pset.SbmlModelNoTimeout('false_start.xml', path, actions=ssa, integrator='euler')
    path = write_model('switched', _SWITCHED)
    with pytest.raises(pset.PybnfError, match='and sbml_integrator = euler runs it'):
        pset.SbmlModelNoTimeout('switched.xml', path, actions=ssa, integrator='euler')
    with pytest.raises(pset.PybnfError, match="and the 'x' action's method ssa runs it"):
        pset.SbmlModelNoTimeout('switched.xml', path, actions=ssa, integrator='cvode')
    model = pset.SbmlModelNoTimeout('switched.xml', path, actions=(), integrator='rk4')
    with pytest.raises(pset.PybnfError, match="and the 'y' action's method ssa runs it"):
        model.add_action(ssa[1])
    assert model.actions == []
