"""Ninth independent-review tests for the RoadRunner initial-value change (#829, #837, #924;
ADR-0154): the review of commit 945c40a6, which adds ``SbmlModelNoTimeout.__setstate__``. A model
pickled before the records a load makes existed (``_delayed_events``,
``_initial_assignment_ids``, ``_sized_species``) gets them from one fresh build while it is
unpickled and is checked then as a load checks it (``_refuse_events``).

Written by the round-9 reviewer, not the author. Every expected value is a closed form given in
the comment above the test, a count the commit's own statement fixes ("one fresh build", "the
copies inherit them"), something read off the SBML text the test itself writes (which ids have
an initialAssignment, which event has a delay), or the rule ADR-0154 states; none comes from
PyBNF's simulation output.

Models: compartment c = 2 (in ``_ASSIGNED`` an initialAssignment sets c := vol); S decays by
``S -> 0`` at rate c*k*S, so [S](t) = S0 exp(-k t) between events whatever c is. The switched
event: trigger ``time >= 1 and off < 0.5`` (initialValue="true"), delay 4,
S := S(trigger time) + add. With off = 0 it triggers at t = 1 and executes at t = 5; a run with
off = 0 that ends before t = 5 leaves it pending; with off = 1 it never triggers.

"A model pickled before the change" is a model object stripped of the attributes lanl main
(6b39e0b6) does not set and then pickled, as in the round-7 and round-8 files. The review also
resumed real backups written by main with ``python -m pybnf -r`` (finished and interrupted
fits, refine and bootstrap, edited and moved model files; see the report).

Tolerance: ``rtol=1e-4`` for the CVODE runs, as in the earlier review files.

At the reviewed commit 945c40a6 one test fails and is marked ``xfail`` (not strict):

* ``test_reviewer9_837_a_model_pickled_now_follows_its_file_when_the_file_gains_a_delayed_event``
  (low severity, not introduced by this commit, wrong on main too): a model pickled WITH its
  records trusts them over its file. If the file gains a delayed event between the pickle and
  the unpickle (a model file edited before ``pybnf -r``), the unpickled model still records "no
  delayed event", keeps one cached runner, and a delayed event left pending by one run fires in
  the next with the earlier run's values, which decision 7 says cannot happen. A model pickled
  before the change reads the records from the file as it is when it is unpickled, so it is
  right in the same situation (the test before it).

Changed by the author for the eighth commit: the saved-fit hint no longer ends "so start a
new fit" (finding 1: the model-file remedy works on resume without one); it says a remedy that
changes a setting needs a new fit and an edit to the model file takes effect when the fit
resumes, and the assertion on its ending in the last test follows it. The ``xfail`` stays: the
case is listed under "Not fixed here" in ADR-0154.

How it runs: with pytest on libroadrunner 2.12.0 (copy the file into ``tests/``); on 2.10.0 and
2.7.0, which have no pytest, with the stand-in ``review6/standin7.py`` after copying the file
into ``review6/shim7/tests/``
(``MOD=tests.test_reviewer_837_round9 SKIP_SUBPROCESS=1 sh run.sh 27 <checkout> standin7.py``).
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


def _sbml(events=(), assigned=False):
    """S decays at rate c*k*S; parameters k, add, off, vol and q; the events given. With
    ``assigned``, initialAssignments set the compartment's size c := vol and q := 2 k."""
    assignments = (
        f'<listOfInitialAssignments><initialAssignment symbol="c"><math {_MATH}><ci>vol</ci>'
        f'</math></initialAssignment><initialAssignment symbol="q"><math {_MATH}>'
        f'{_apply("times", _cn(2), "k")}</math></initialAssignment></listOfInitialAssignments>'
    ) if assigned else ''
    return ('<?xml version="1.0" encoding="UTF-8"?>'
            f'<sbml xmlns="{_CORE}" level="3" version="1"><model id="m">'
            '<listOfCompartments><compartment id="c" size="2" constant="true"/>'
            '</listOfCompartments><listOfSpecies><species id="S" compartment="c" '
            'initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" '
            'constant="false"/></listOfSpecies><listOfParameters>'
            '<parameter id="k" value="0.3" constant="true"/>'
            '<parameter id="add" value="1" constant="true"/>'
            '<parameter id="off" value="0" constant="true"/>'
            '<parameter id="vol" value="2" constant="true"/>'
            '<parameter id="q" value="0" constant="true"/></listOfParameters>'
            + assignments
            + (f'<listOfEvents>{"".join(events)}</listOfEvents>' if events else '')
            + '<listOfReactions><reaction id="r" reversible="false" fast="false">'
            '<listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/>'
            f'</listOfReactants><kineticLaw><math {_MATH}>{_apply("times", "c", "k", "S")}</math>'
            '</kineticLaw></reaction></listOfReactions></model></sbml>')


_AFTER_1 = _apply('geq', _TIME, _cn(1))
_SWITCH = _apply('and', _AFTER_1, _apply('lt', 'off', _cn(0.5)))
_PLAIN = _sbml()
_SWITCHED = _sbml([_event('ev', _SWITCH, delay=_cn(4))])
_ASSIGNED = _sbml(assigned=True)
_ASSIGNED_SWITCHED = _sbml([_event('ev', _SWITCH, delay=_cn(4))], assigned=True)
_FALSE_START = _sbml([_event('ev', _AFTER_1, delay=_cn(4), initial='false')])
_TRUE_START = _sbml([_event('ev', _AFTER_1, delay=_cn(4), initial='true')])
_T8 = np.arange(9.0)
_T3 = np.arange(4.0)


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


def _close(got, expected, rtol=RTOL):
    np.testing.assert_allclose(np.asarray(got, float), np.asarray(expected, float),
                               rtol=rtol, atol=ATOL)


_RECORDS = ('_delayed_events', '_initial_assignment_ids', '_sized_species')
# What this pull request sets on a model that lanl main 6b39e0b6 does not (read off real
# pickles in round 8, and again in this review: a model in a backup written by main has none).
_NEW_ATTRIBUTES = ('_fresh_runner_each_run',) + _RECORDS + ('_run_pins', '_run_values')


def _as_main_built_it(path, values, actions, cls=None, integrator='cvode', initial_file=None):
    """The model object as lanl main leaves it: loaded (``initial_file`` stands in while the
    object is built for a ``path`` this commit refuses), with main's integrator and actions and
    none of the new attributes. Not yet pickled."""
    cls = cls or pset.SbmlModelNoTimeout
    model = cls(os.path.basename(path), initial_file or path, pset=_pset(values),
                actions=(), integrator='cvode')
    model.abs_file_path = path
    model.integrator = integrator
    model.stochastic = integrator == 'gillespie'
    for action in actions:
        model.actions.append(action)
        model.suffixes.append((action.bng_codeword, action.suffix))
        if action.method == 'ssa':
            model.stochastic = True
    for name in _NEW_ATTRIBUTES:
        model.__dict__.pop(name, None)
    return model


def _backup_model(path, values, actions, **how):
    return pickle.loads(pickle.dumps(_as_main_built_it(path, values, actions, **how)))


_BUILD = pset.SbmlModelNoTimeout._build_runner


def _count_builds(monkeypatch):
    """Every runner PyBNF builds after a model's ``__init__`` comes from ``_build_runner``.
    Returns the list the builds from now on are appended to."""
    builds = []

    def counted(self):
        builds.append(self.abs_file_path)
        return _BUILD(self)
    monkeypatch.setattr(pset.SbmlModelNoTimeout, '_build_runner', counted)
    return builds


# --------------------------------------------------------------------------------------------
# 1. __setstate__ runs on every unpickle and every copy (pickle, copy.copy, copy.deepcopy,
#    copy_with_param_set, and the pickle SbmlModel.execute sends to its subprocess).
#
# Expected: a model that has its three records needs nothing from its file, so none of these
# builds a runner (0 builds), for a model without an event and for one with a delayed event,
# and for both classes. The count is the commit's statement, not a measurement.
_TEXTS = {'plain': _PLAIN, 'delayed': _SWITCHED, 'assigned_delayed': _ASSIGNED_SWITCHED}
# The class by name: no test in this file starts SbmlModel's subprocess; its pickles and copies
# are what is checked.
_CLASSES = {'no_timeout': pset.SbmlModelNoTimeout, 'timeout': pset.SbmlModel}


@pytest.mark.parametrize('text, kind', [(t, c) for t in _TEXTS for c in _CLASSES])
def test_reviewer9_837_copying_a_model_loaded_now_builds_nothing(
        write_model, monkeypatch, text, kind):
    cls = _CLASSES[kind]
    path = write_model('m', _TEXTS[text])
    model = cls('m.xml', path, pset=_pset({'k': 0.3}), actions=(_time_course('b'),))
    builds = _count_builds(monkeypatch)
    copies = [pickle.loads(pickle.dumps(model)), copy.copy(model), copy.deepcopy(model),
              model.copy_with_param_set(_pset({'k': 0.2}))]
    copies.append(pickle.loads(pickle.dumps(copies[0].copy_with_param_set(_pset({'k': 0.1})))))
    assert builds == []
    for made in copies:
        for name in _RECORDS:
            assert getattr(made, name) == getattr(model, name)


# --------------------------------------------------------------------------------------------
# 2. A backup model: one build when it is unpickled, none by any copy of it afterwards, and
#    the records are the file's.
#
# Expected records, read off the SBML this file writes: _ASSIGNED_SWITCHED has
# initialAssignments for c and q and no other, one species S in the compartment c that an
# initialAssignment sizes, given by initialConcentration="1", and one event with a delay, ev.
# _PLAIN has none of the three.
@pytest.mark.parametrize('kind', list(_CLASSES))
def test_reviewer9_837_a_backup_model_is_built_once_and_its_copies_never(
        write_model, monkeypatch, kind):
    cls = _CLASSES[kind]
    for name, text, delayed, targets, sized in (
            ('plain', _PLAIN, (), frozenset(), {}),
            ('assigned', _ASSIGNED_SWITCHED, ('ev',), frozenset({'c', 'q'}), {'S': 1.0})):
        path = write_model(name, text)
        unpickled = pickle.dumps(_as_main_built_it(path, {'k': 0.3}, (_time_course('b'),),
                                                   cls=cls))
        builds = _count_builds(monkeypatch)
        old = pickle.loads(unpickled)
        assert len(builds) == 1
        assert old._delayed_events == delayed
        assert old._initial_assignment_ids == targets
        assert old._sized_species == sized
        again = [pickle.loads(pickle.dumps(old)), copy.deepcopy(old), copy.copy(old),
                 old.copy_with_param_set(_pset({'k': 0.2}))]
        assert len(builds) == 1
        for made in again:
            assert type(made) is cls
            for record in _RECORDS:
                assert getattr(made, record) == getattr(old, record)


# --------------------------------------------------------------------------------------------
# 3. A pickle with some of the three records (a backup written by an earlier commit of this
#    pull request: 5bf36b11 to 1ed35a9d set the assignment targets and the sized species but
#    not the delayed events).
#
# Expected: the records the pickle has are kept as they are (sentinel values no file gives),
# the missing ones are the file's (as in test 2), from one build; and a model that lacks the
# delayed events is checked: under Euler it is refused, naming ev.
_SENTINELS = {'_delayed_events': ('kept',), '_initial_assignment_ids': frozenset({'kept'}),
              '_sized_species': {'kept': None}}
_FROM_FILE = {'_delayed_events': ('ev',), '_initial_assignment_ids': frozenset({'c', 'q'}),
              '_sized_species': {'S': 1.0}}
_SUBSETS = ['_delayed_events', '_initial_assignment_ids', '_sized_species',
            '_delayed_events+_initial_assignment_ids', '_delayed_events+_sized_species',
            '_initial_assignment_ids+_sized_species']


@pytest.mark.parametrize('missing', _SUBSETS)
def test_reviewer9_837_a_pickle_with_some_records_keeps_them_and_reads_the_rest(
        write_model, monkeypatch, missing):
    path = write_model('assigned', _ASSIGNED_SWITCHED)
    missing = missing.split('+')
    for integrator in ('cvode', 'euler'):
        model = _as_main_built_it(path, {'k': 0.3}, (_time_course('b'),), integrator=integrator)
        for name in _RECORDS:
            if name not in missing:
                setattr(model, name, _SENTINELS[name])
        pickled = pickle.dumps(model)
        builds = _count_builds(monkeypatch)
        if integrator == 'euler' and '_delayed_events' in missing:
            with pytest.raises(pset.PybnfError,
                               match='execution delay: ev, and sbml_integrator = euler'):
                pickle.loads(pickled)
        else:
            old = pickle.loads(pickled)
            for name in _RECORDS:
                expected = _FROM_FILE[name] if name in missing else _SENTINELS[name]
                assert getattr(old, name) == expected, name
        assert len(builds) == 1


# --------------------------------------------------------------------------------------------
# 4. The records a backup model gets when it is unpickled are the ones its runs need: a model
#    whose compartment an initialAssignment sizes and that has a delayed event, evaluated as a
#    fit does (a copy per evaluation), with a run that leaves the event pending between two
#    full runs.
#
# Closed forms: d[S]/dt = -k [S] whatever vol is (the rate c k [S] is an amount per time, and
# [S] = amount / c), so with the written concentration S0: a run to t = 3 gives
# S0 exp(-k t) (the event, triggered at t = 1, is still pending when it ends); a run to t = 8
# gives _fired_at_5 with that run's own k, add and S0; a run with off = 1 gives S0 exp(-k t).
# Builds: a model with a delayed event is built once per run (decision 7), so 1 per
# evaluation after the one at unpickling, not 3 or 4.
def test_reviewer9_837_a_backup_model_with_assignments_and_a_delay_runs_right(
        write_model, tmp_path, monkeypatch):
    path = write_model('assigned', _ASSIGNED_SWITCHED)
    pickled = pickle.dumps(_as_main_built_it(
        path, {'k': 0.3}, (_time_course('b'), _time_course('short', time='3'))))
    builds = _count_builds(monkeypatch)
    old = pickle.loads(pickled)
    assert len(builds) == 1
    evaluations = [(0.2, 5.0, 3.0, 4.0, 0.0), (0.5, 2.0, 1.5, 1.0, 1.0),
                   (0.1, 6.0, 4.0, 3.0, 0.0), (0.3, 3.0, 2.0, 0.5, 0.0)]
    for k, add, s0, vol, off in evaluations:
        del builds[:]
        got = old.copy_with_param_set(
            _pset({'k': k, 'add': add, 'S': s0, 'vol': vol, 'off': off})).execute(
                str(tmp_path), 'x', 100)
        _close(got['short']['S'], _no_event(k, s0, _T3))
        _close(got['b']['S'], _fired_at_5(k, add, s0) if off == 0 else _no_event(k, s0))
        assert len(builds) == 2  # two actions, one fresh runner each


# --------------------------------------------------------------------------------------------
# 5. The model file is gone when the backup is unpickled (moved since the fit started).
#
# Expected, from the commit's docstring: unpickling does not raise and leaves the records to
# the readers; the first run raises RoadRunner's RuntimeError (not a PybnfError), as on main,
# where the run's own load of the file raises it. With the file back in place the same
# object runs to its closed form, and a model the backend refuses is then refused at its
# first run (the lazy check of the sixth commit is still behind the new one).
def test_reviewer9_837_a_backup_model_whose_file_is_gone_fails_at_its_first_run(
        write_model, tmp_path):
    path = write_model('switched', _SWITCHED)
    for integrator in ('cvode', 'euler'):
        with open(path, 'w') as out:
            out.write(_SWITCHED)
        pickled = pickle.dumps(_as_main_built_it(path, {'k': 0.3, 'add': 2.0, 'S': 1.5},
                                                 (_time_course('b'),), integrator=integrator))
        os.remove(path)
        old = pickle.loads(pickled)
        assert all(name not in old.__dict__ for name in _RECORDS)
        with pytest.raises(RuntimeError) as failure:
            old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)
        assert not isinstance(failure.value, pset.PybnfError)
        with open(path, 'w') as out:
            out.write(_SWITCHED)
        if integrator == 'euler':
            with pytest.raises(pset.PybnfError,
                               match='execution delay: ev, and sbml_integrator = euler'):
                old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)
        else:
            got = old.copy_with_param_set(old.param_set).execute(str(tmp_path), 'x', 100)
            _close(got['b']['S'], _fired_at_5(0.3, 2.0, 1.5))


# --------------------------------------------------------------------------------------------
# 6. The model file is edited between the pickle and the unpickle: it gains the switched
#    delayed event.
#
# Closed forms: run 1 (off = 0, to t = 3) leaves the event pending: S0 exp(-k t). Run 2
# (off = 1, to t = 8) triggers nothing, so S0' exp(-k' t) with its own values; if run 1's
# pending event fired in it, S would jump by run 1's add at t = 5.
#
# (a) A model pickled before the change reads its records from the file as it is now, so it
#     knows about the event and builds a fresh runner per run.
def test_reviewer9_837_a_backup_model_follows_its_file_when_the_file_gains_a_delayed_event(
        write_model, tmp_path):
    path = write_model('m', _PLAIN)
    pickled = pickle.dumps(_as_main_built_it(
        path, {'k': 0.3}, (_time_course('short', time='3'),)))
    with open(path, 'w') as out:
        out.write(_SWITCHED)
    old = pickle.loads(pickled)
    assert old._delayed_events == ('ev',)
    _pending_then_clean(old, tmp_path)


def _pending_then_clean(model, tmp_path):
    first = model.copy_with_param_set(_pset({'k': 0.2, 'add': 5.0, 'S': 3.0, 'off': 0.0}))
    _close(first.execute(str(tmp_path), 'x', 100)['short']['S'], _no_event(0.2, 3.0, _T3))
    second = model.copy_with_param_set(_pset({'k': 0.5, 'add': 2.0, 'S': 1.5, 'off': 1.0}))
    second.actions = [_time_course('b')]
    second.suffixes = [('time_course', 'b')]
    _close(second.execute(str(tmp_path), 'x', 100)['b']['S'], _no_event(0.5, 1.5))


# (b) A model pickled now, with its records, keeps "no delayed event" although its file has
#     one when it is unpickled. Not introduced by this commit and wrong on main too (main
#     keeps one runner for every model).
@pytest.mark.xfail(strict=False, reason=(
    'Round 9, low severity, not from this commit (main too): a model pickled with its records '
    'keeps them when its file changes before it is unpickled, so a file that gains a delayed '
    'event before pybnf -r runs on one cached runner and a pending delayed event fires in the '
    "next run with the earlier run's values. Listed under 'Not fixed here' in ADR-0154."))
def test_reviewer9_837_a_model_pickled_now_follows_its_file_when_the_file_gains_a_delayed_event(
        write_model, tmp_path):
    path = write_model('m', _PLAIN)
    model = pset.SbmlModelNoTimeout('m.xml', path, pset=_pset({'k': 0.3}),
                                    actions=(_time_course('short', time='3'),))
    pickled = pickle.dumps(model)
    with open(path, 'w') as out:
        out.write(_SWITCHED)
    _pending_then_clean(pickle.loads(pickled), tmp_path)


#     The same edit under Euler: a backup model is refused when it is unpickled, by the rule
#     for the file as it is now (decision 7), with the saved-fit hint last.
def test_reviewer9_837_a_backup_model_is_checked_against_its_file_as_it_is_now(write_model):
    path = write_model('m', _PLAIN)
    pickled = pickle.dumps(_as_main_built_it(path, {'k': 0.3}, (_time_course('b'),),
                                             integrator='euler'))
    assert pickle.loads(pickled)._delayed_events == ()
    with open(path, 'w') as out:
        out.write(_SWITCHED)
    with pytest.raises(pset.PybnfError,
                       match='execution delay: ev, and sbml_integrator = euler') as refusal:
        pickle.loads(pickled)
    assert 'saved fit' in refusal.value.hints[-1]
    assert refusal.value.hints[:-1] == ["Use 'sbml_integrator = cvode' and method ode for this "
                                        "model's actions."]


# --------------------------------------------------------------------------------------------
# 7. The refusal's hints, read together, for a backup model with an initialValue="false"
#    trigger and a delay.
#
# The refusal lists the two remedies of a load and then the saved-fit hint, which ends "so
# start a new fit". The second remedy (set initialValue="true" in the model file) needs no
# new fit: the backup model is built from its file when it is unpickled, so after that edit
# the same pickle loads and runs. Expected run, closed form: the trigger time >= 1 is false at
# t = 0, so with initialValue="true" the event triggers at t = 1 and executes at t = 5:
# _fired_at_5 with the run's values. (Recorded as a wording finding in the report; the test
# passes.)
def test_reviewer9_837_the_model_file_remedy_resumes_a_refused_backup_without_a_new_fit(
        write_model, tmp_path):
    path = write_model('start', _FALSE_START)
    accepted = write_model('accepted', _PLAIN)
    pickled = pickle.dumps(_as_main_built_it(path, {'k': 0.3}, (_time_course('b'),),
                                             initial_file=accepted))
    with pytest.raises(pset.PybnfError, match='initialValue is false: ev') as refusal:
        pickle.loads(pickled)
    hints = refusal.value.hints
    assert len(hints) == 3 and 'initialValue="true"' in hints[1] and 'new fit' in hints[2]
    with open(path, 'w') as out:
        out.write(_TRUE_START)
    old = pickle.loads(pickled)
    for k, add, s0 in ((0.2, 5.0, 3.0), (0.5, 2.0, 1.5)):
        got = old.copy_with_param_set(_pset({'k': k, 'add': add, 'S': s0})).execute(
            str(tmp_path), 'x', 100)
        _close(got['b']['S'], _fired_at_5(k, add, s0))


# --------------------------------------------------------------------------------------------
# 8. A refusal raised while a container of models is unpickled (a backup is one pickle of the
#    algorithm, which holds each model twice) leaves through pickle.load as the PybnfError
#    itself, whatever comes before or after the refused model in the pickle.
#
# Expected: the rule. pybnf.main catches PybnfError and prints its message and hints; any
# other exception type would print "an unknown error occurred".
def test_reviewer9_837_a_refusal_inside_a_larger_pickle_leaves_as_the_refusal(
        write_model, tmp_path):
    plain = write_model('plain', _PLAIN)
    switched = write_model('switched', _SWITCHED)
    good = _as_main_built_it(plain, {'k': 0.3}, (_time_course('b'),))
    bad = _as_main_built_it(switched, {'k': 0.3}, (_time_course('b'),), integrator='gillespie')
    backup = tmp_path / 'alg_backup.bp'
    for holder in ({'models': {'a': good, 'b': bad}, 'list': [good, bad]},
                   ([bad, good], {'again': bad}), [good, [good, {'deep': (bad,)}]]):
        with open(backup, 'wb') as out:
            pickle.dump((holder, None), out)
        with open(backup, 'rb') as saved:
            with pytest.raises(pset.PybnfError,
                               match='execution delay: ev, and sbml_integrator = gillespie'
                               ) as refusal:
                pickle.load(saved)
        assert type(refusal.value) is pset.PybnfError
        assert 'saved fit' in refusal.value.hints[-1]
        # Author's change (eighth commit): the hint's new ending.
        assert refusal.value.message.endswith('model file does take effect when the fit resumes.')
