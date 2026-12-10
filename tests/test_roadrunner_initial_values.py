"""The RoadRunner SBML backend starts every run from the fitted, condition and scan values
(#829, #837, #924).

Each model below is small enough to integrate by hand, so every expected trajectory is a
closed form written next to the test, never PyBNF's or RoadRunner's own output.

Every model sits in a compartment of size 2 and every kinetic law carries the compartment
factor, so a species' concentration obeys the textbook ODE while a write of an amount where a
concentration is meant (or the reverse) is off by a factor of two.

Tolerance: ``rtol=1e-4`` throughout. RoadRunner integrates with CVODE at its default
tolerances (relative 1e-6), and on these models the integrated value differs from the closed
form by at most about 1.5e-5 relative. The defects these tests catch are off by factors of
two or more.
"""
import os

import numpy as np
import pytest

from .context import pset

pytestmark = pytest.mark.roadrunner

RTOL = 1e-4
ATOL = 1e-9
T = np.arange(7.0)   # every time course below: time 6, step 1


def _ci(x):
    return f'<ci>{x}</ci>'


def _times(*args):
    return '<apply><times/>' + ''.join(args) + '</apply>'


def _math(x):
    return f'<math xmlns="http://www.w3.org/1998/Math/MathML">{x}</math>'


def _species(sid, value, boundary=False):
    return (f'<species id="{sid}" compartment="c" initialConcentration="{value}" '
            f'hasOnlySubstanceUnits="false" boundaryCondition="{str(boundary).lower()}" '
            'constant="false"/>')


def _parameter(pid, value, constant=True):
    return f'<parameter id="{pid}" value="{value}" constant="{str(constant).lower()}"/>'


def _reaction(rid, reactants, products, law):
    def refs(ids):
        return ''.join(f'<speciesReference species="{s}" stoichiometry="1" constant="true"/>'
                       for s in ids)
    text = f'<reaction id="{rid}" reversible="false">'
    if reactants:
        text += f'<listOfReactants>{refs(reactants)}</listOfReactants>'
    if products:
        text += f'<listOfProducts>{refs(products)}</listOfProducts>'
    # Rate in amount per time = (rate per volume) * c, so d[x]/dt follows the law as written.
    return text + f'<kineticLaw>{_math(_times(law, _ci("c")))}</kineticLaw></reaction>'


def _sbml(species, parameters, reactions, extra=''):
    return ('<?xml version="1.0" encoding="UTF-8"?>\n'
            '<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">'
            '<model id="m"><listOfCompartments><compartment id="c" size="2" constant="true"/>'
            f'</listOfCompartments><listOfSpecies>{species}</listOfSpecies>'
            f'<listOfParameters>{parameters}</listOfParameters>{extra}'
            f'<listOfReactions>{reactions}</listOfReactions></model></sbml>\n')


def _initial_assignment(symbol, law):
    return (f'<listOfInitialAssignments><initialAssignment symbol="{symbol}">{_math(law)}'
            '</initialAssignment></listOfInitialAssignments>')


# X decays at rate P*X, and P has the initialAssignment P = 3*k (#829).
# X(t) = 10*exp(-3*k*t).
DERIVED = _sbml(_species('X', 10), _parameter('k', 1) + _parameter('P', 0),
                _reaction('deg', ['X'], [], _times(_ci('P'), _ci('X'))),
                _initial_assignment('P', _times('<cn>3</cn>', _ci('k'))))

# X decays at rate q*X, and q follows the rate rule dq/dt = -q (#829).
# q(t) = q0*exp(-t), so X(t) = 10*exp(-q0*(1 - exp(-t))).
RATE_RULE = _sbml(_species('X', 10), _parameter('q', 1, constant=False),
                  _reaction('deg', ['X'], [], _times(_ci('q'), _ci('X'))),
                  f'<listOfRules><rateRule variable="q">{_math("<apply><minus/>" + _ci("q") + "</apply>")}'
                  '</rateRule></listOfRules>')

# X decays at rate kdeg*X, and an event sets kdeg = 1 once time > 5 (#837). With kdeg = k
# before the event: X(t) = 10*exp(-k*t) up to t = 5, then 10*exp(-5k)*exp(-(t - 5)).
# 'dummy' is read by nothing, so scanning it must leave X unchanged.
EVENT = _sbml(_species('X', 10), _parameter('kdeg', 0.1, constant=False) + _parameter('dummy', 0),
              _reaction('deg', ['X'], [], _times(_ci('kdeg'), _ci('X'))),
              '<listOfEvents><event id="switch" useValuesFromTriggerTime="true">'
              '<trigger initialValue="false" persistent="true">'
              + _math('<apply><gt/><csymbol encoding="text" '
                      'definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
                      '<cn>5</cn></apply>')
              + '</trigger><listOfEventAssignments><eventAssignment variable="kdeg">'
              + _math('<cn>1</cn>') + '</eventAssignment></listOfEventAssignments></event>'
              '</listOfEvents>')

# S is a boundary species (3 in the file); S -> A at rate k*S, A decays at kd*A (#924).
# With S held at s: A(t) = (k*s/kd)*(1 - exp(-kd*t)).
BOUNDARY = _sbml(_species('S', 3, boundary=True) + _species('A', 0),
                 _parameter('k', 1) + _parameter('kd', 0.5),
                 _reaction('make', ['S'], ['A'], _times(_ci('k'), _ci('S')))
                 + _reaction('deg', ['A'], [], _times(_ci('kd'), _ci('A'))))

# A starts at its initialAssignment A = 2*Ltot and decays at kd*A.
# A(t) = A0*exp(-0.5*t).
SPECIES_IA = _sbml(_species('A', 0), _parameter('Ltot', 5) + _parameter('kd', 0.5),
                   _reaction('deg', ['A'], [], _times(_ci('kd'), _ci('A'))),
                   _initial_assignment('A', _times('<cn>2</cn>', _ci('Ltot'))))


# The compartment's size is the parameter V (initialAssignment c = V; 2 in the file). A is
# given by initialConcentration (4) and made at k0 = 1 per unit volume, B by initialAmount
# (6), and C by its own initialAssignment C = 2*L (L = 1.5). SBML fixes each species' amount
# from the size the assignment gives, so [A](t) = A0 + t, [B] = 6/V and [C] = 3 for any V.
SIZED = _sbml(_species('A', 4) + '<species id="B" compartment="c" initialAmount="6" '
              'hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>'
              + _species('C', 0),
              _parameter('V', 2) + _parameter('k0', 1) + _parameter('L', 1.5),
              _reaction('make', [], ['A'], _ci('k0')),
              '<listOfInitialAssignments><initialAssignment symbol="c">' + _math(_ci('V'))
              + '</initialAssignment><initialAssignment symbol="C">'
              + _math(_times('<cn>2</cn>', _ci('L'))) + '</initialAssignment>'
              '</listOfInitialAssignments>')

def _derived(k, t=T):
    return 10 * np.exp(-3 * k * t)


def _rate_rule(q0, t=T):
    return 10 * np.exp(-q0 * (1 - np.exp(-t)))


def _event(k, t=T):
    return np.where(t <= 5, 10 * np.exp(-k * t), 10 * np.exp(-5 * k) * np.exp(-(t - 5)))


def _boundary(s, t=T):
    return (1.0 * s / 0.5) * (1 - np.exp(-0.5 * t))


@pytest.fixture(autouse=True)
def _cold_cache():
    pset._RUNNER_CACHE.clear()
    yield
    pset._RUNNER_CACHE.clear()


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


def _time_course(suffix):
    return pset.TimeCourse({'time': '6', 'step': '1', 'suffix': suffix})


def _scan(param, values, suffix, time='6'):
    return pset.ParamScan({'param': param, 'min': str(min(values)), 'max': str(max(values)),
                           'step': str(values[1] - values[0]), 'time': time, 'suffix': suffix})


def _mutant(suffix, *mutations):
    return pset.MutationSet(tuple(pset.Mutation(*m) for m in mutations), suffix=suffix)


def _close(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=RTOL, atol=ATOL)


@pytest.mark.parametrize('k', [0.1, 1.0, 4.0])
def test_a_fitted_input_of_a_parameter_initial_assignment_reaches_the_derived_parameter(
        write_model, k, tmp_path):
    # #829: before the fix every k simulated as the file's k = 1 (P = 3). k = 1 is that
    # value, so it passes either way and checks the closed form and tolerance alone.
    path = write_model('derived', DERIVED)
    result = _model(path, {'k': k}, (_time_course('tc'),)).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['X'], _derived(k))


@pytest.mark.parametrize('q0', [0.1, 5.0])
def test_a_fitted_rate_rule_parameter_starts_from_the_fitted_value(write_model, q0, tmp_path):
    # #829: before the fix every q0 simulated as the file's q0 = 1.
    path = write_model('rate_rule', RATE_RULE)
    result = _model(path, {'q': q0}, (_time_course('tc'),)).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['X'], _rate_rule(q0))


def test_a_condition_and_a_scan_on_an_initial_assignment_input(write_model, tmp_path):
    # #829, the condition and scan paths: k is fitted at 0.5, the condition doubles it, and
    # the scan sets it to 0.1, 0.2, 0.3. P = 3k follows each.
    path = write_model('derived', DERIVED)
    result = _model(path, {'k': 0.5}, (_time_course('tc'), _scan('k', [0.1, 0.2, 0.3], 'sc')),
                    mutants=(_mutant('_x2', ('k', '*', 2.0)),)).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['X'], _derived(0.5))
    _close(result['tc_x2']['X'], _derived(1.0))
    for suffix in ('sc', 'sc_x2'):
        _close(result[suffix]['X'], _derived(np.array([0.1, 0.2, 0.3]), t=6.0))


def test_an_event_changed_parameter_is_restored_for_every_later_run(write_model, tmp_path):
    # #837: the event sets kdeg = 1 at t = 5. Before the fix every run after the first
    # started with kdeg = 1: the second time course, every scan point after the first, and
    # the condition, whose relative operator also read the event's value as its base.
    path = write_model('event', EVENT)
    actions = (_time_course('tc1'), _time_course('tc2'), _scan('dummy', [0.0, 1.0, 2.0], 'sc'))
    result = _model(path, {'kdeg': 0.2}, actions,
                    mutants=(_mutant('_x2', ('kdeg', '*', 2.0)),)).execute(str(tmp_path), 'x', 100)
    for suffix in ('tc1', 'tc2'):
        _close(result[suffix]['X'], _event(0.2))
    for suffix in ('tc1_x2', 'tc2_x2'):
        _close(result[suffix]['X'], _event(0.4))           # 0.2 * 2, not 1 * 2
    _close(result['sc']['X'], np.full(3, _event(0.2, t=6.0)))
    _close(result['sc_x2']['X'], np.full(3, _event(0.4, t=6.0)))


def test_a_boundary_species_is_fitted_conditioned_and_scanned(write_model, tmp_path):
    # #924: before the fix every run held S at the file's 3.
    path = write_model('boundary', BOUNDARY)
    actions = (_time_course('tc'), _scan('S', [1.0, 2.0, 3.0], 'sc'))
    result = _model(path, {'S': 6.0}, actions,
                    mutants=(_mutant('_s1', ('S', '=', 1.0)),)).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['A'], _boundary(6.0))
    _close(result['tc_s1']['A'], _boundary(1.0))
    for suffix in ('sc', 'sc_s1'):
        _close(result[suffix]['A'], _boundary(np.array([1.0, 2.0, 3.0]), t=6.0))


def test_a_condition_on_an_initial_assignment_target_replaces_the_assignment(
        write_model, tmp_path, monkeypatch):
    # A condition that sets P, which the initialAssignment P = 3k defines, replaces the
    # assignment, as a PEtab v2 condition does (#865). RoadRunner keeps that write through
    # resetToOrigin(), so the next mutant and the next evaluation must not inherit it: the
    # mutant after it scales k and must see P = 3 * (2k), and a later evaluation with another
    # k must see P = 3k again.
    builds = {'n': 0}
    original = pset.SbmlModelNoTimeout._build_runner

    def counting_build(self):
        builds['n'] += 1
        return original(self)

    monkeypatch.setattr(pset.SbmlModelNoTimeout, '_build_runner', counting_build)
    path = write_model('derived', DERIVED)
    mutants = (_mutant('_pin', ('P', '=', 0.5)), _mutant('_kx2', ('k', '*', 2.0)),
               _mutant('_px2', ('P', '*', 2.0)))
    first = _model(path, {'k': 4.0}, (_time_course('tc'),), mutants).execute(str(tmp_path), 'x', 100)
    _close(first['tc']['X'], _derived(4.0))
    _close(first['tc_pin']['X'], 10 * np.exp(-0.5 * T))
    _close(first['tc_kx2']['X'], _derived(8.0))
    _close(first['tc_px2']['X'], _derived(8.0))             # P = 2 * (3 * 4)
    second = _model(path, {'k': 1.0}, (_time_course('tc'),)).execute(str(tmp_path), 'x', 100)
    _close(second['tc']['X'], _derived(1.0))
    # The two runs that wrote P each dropped their runner; the others reused the cache.
    assert builds['n'] == 3


def test_a_fitted_initial_assignment_target_reuses_the_runner_without_leaking_its_value(
        write_model, tmp_path, monkeypatch):
    # Fitting P itself replaces its assignment in every run: P is the fitted value, and a
    # condition that changes k leaves it alone. Every run of such a model writes P again
    # before anything reads it, so the cached runner is reused across runs and evaluations
    # (one build); a model of the same file that fits k instead must not start from the
    # last fitted P, so it gets a fresh runner (a second build) and P = 3k.
    builds = {'n': 0}
    original = pset.SbmlModelNoTimeout._build_runner

    def counting_build(self):
        builds['n'] += 1
        return original(self)

    monkeypatch.setattr(pset.SbmlModelNoTimeout, '_build_runner', counting_build)
    path = write_model('derived', DERIVED)
    mutants = (_mutant('_x2', ('P', '*', 2.0)), _mutant('_k5', ('k', '=', 5.0)))
    actions = (_time_course('tc1'), _time_course('tc2'))
    first = _model(path, {'P': 2.0}, actions, mutants).execute(str(tmp_path), 'x', 100)
    for suffix in ('tc1', 'tc2', 'tc1_k5', 'tc2_k5'):
        _close(first[suffix]['X'], 10 * np.exp(-2.0 * T))
    for suffix in ('tc1_x2', 'tc2_x2'):
        _close(first[suffix]['X'], 10 * np.exp(-4.0 * T))
    second = _model(path, {'P': 0.7}, actions).execute(str(tmp_path), 'x', 100)
    _close(second['tc2']['X'], 10 * np.exp(-0.7 * T))
    assert builds['n'] == 1
    other = _model(path, {'k': 0.5}, (_time_course('tc'),)).execute(str(tmp_path), 'x', 100)
    _close(other['tc']['X'], _derived(0.5))
    assert builds['n'] == 2


def test_an_evaluation_that_fails_after_writing_an_assignment_target_leaves_no_trace(
        write_model, tmp_path):
    # The mutant writes P = 0.5 (a write resetToOrigin() keeps), then fails on its second
    # mutation, whose parameter reference names no free parameter. The next evaluation in
    # the same process, like the next one a dask worker runs, gets a fresh model object and
    # the cached runner, and must see P = 3k again.
    path = write_model('derived', DERIVED)
    bad = pset.MutationSet((pset.Mutation('P', '=', 0.5),
                            pset.Mutation('k', '=', 'not_free', is_param_ref=True)), suffix='_bad')
    with pytest.raises(pset.PybnfError, match='not a free parameter'):
        _model(path, {'k': 2.0}, (_time_course('tc'),), (bad,)).execute(str(tmp_path), 'x', 100)
    result = _model(path, {'k': 2.0}, (_time_course('tc'),)).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['X'], _derived(2.0))


def test_a_species_initial_assignment_follows_its_input_and_yields_to_a_condition(
        write_model, tmp_path):
    # A = 2*Ltot at the start: fitted Ltot = 7 gives A0 = 14; a condition A = 5 replaces the
    # assignment; the mutant after it doubles Ltot and must see A0 = 28 again.
    path = write_model('species_ia', SPECIES_IA)
    mutants = (_mutant('_a5', ('A', '=', 5.0)), _mutant('_lx2', ('Ltot', '*', 2.0)))
    result = _model(path, {'Ltot': 7.0}, (_time_course('tc'),), mutants).execute(str(tmp_path), 'x', 100)
    _close(result['tc']['A'], 14 * np.exp(-0.5 * T))
    _close(result['tc_a5']['A'], 5 * np.exp(-0.5 * T))
    _close(result['tc_lx2']['A'], 28 * np.exp(-0.5 * T))



def test_a_compartment_an_initial_assignment_sizes_holds_each_species_at_its_concentration(
        write_model, tmp_path):
    # V fitted at 5, conditioned to 10 (V * 2), and scanned; A also fitted at 3 under a
    # second condition. Before the fix V never reached the compartment (#829); written as an
    # initial value without the correction, A kept the amount it had at V = 2 (4 * 2 / 5).
    path = write_model('sized', SIZED)
    mutants = (_mutant('_v2', ('V', '*', 2.0)), _mutant('_a3', ('A', '=', 3.0)))
    actions = (_time_course('tc'), _scan('V', [1.0, 2.5, 4.0], 'sc'))
    result = _model(path, {'V': 5.0}, actions, mutants).execute(str(tmp_path), 'x', 100)
    for suffix, a0, volume in (('tc', 4.0, 5.0), ('tc_v2', 4.0, 10.0), ('tc_a3', 3.0, 5.0)):
        _close(result[suffix]['A'], a0 + T)
        _close(result[suffix]['B'], np.full(len(T), 6 / volume))
        _close(result[suffix]['C'], np.full(len(T), 3.0))
    volumes = np.array([1.0, 2.5, 4.0])
    _close(result['sc']['A'], np.full(3, 4.0 + 6.0))
    _close(result['sc']['B'], 6 / volumes)
    import roadrunner
    saved = roadrunner.RoadRunner(_model(path, {'V': 5.0}, (_time_course('tc'),)).model_text())
    _close(saved.simulate(times=list(T), selections=['[A]', '[B]'])[:, 0], 4.0 + T)

@pytest.mark.parametrize('name, text, values, observable, expected', [
    ('derived', DERIVED, {'k': 4.0}, 'X', _derived(4.0)),
    ('rate_rule', RATE_RULE, {'q': 5.0}, 'X', _rate_rule(5.0)),
    ('event', EVENT, {'kdeg': 0.2}, 'X', _event(0.2)),
    ('boundary', BOUNDARY, {'S': 6.0}, 'A', _boundary(6.0)),
])
def test_the_saved_best_fit_model_carries_the_fitted_values(
        write_model, name, text, values, observable, expected):
    # model_text() writes the best-fit SBML file. Reloaded in a fresh RoadRunner, it must
    # simulate the fitted model: before the fix the boundary species kept the file's value
    # in the saved file (#924) and the derived and rate-rule parameters were saved stale.
    import roadrunner
    path = write_model(name, text)
    saved = _model(path, values, (_time_course('tc'),)).model_text()
    runner = roadrunner.RoadRunner(saved)
    _close(runner.simulate(times=list(T), selections=[f'[{observable}]'])[:, 0], expected)


def test_the_subprocess_backend_restores_the_event_changed_parameter(write_model, tmp_path):
    # SbmlModel (the timeout variant a config builds) pickles the model into a subprocess
    # and runs the same execute there.
    path = write_model('event', EVENT)
    result = _model(path, {'kdeg': 0.2}, (_time_course('tc1'), _time_course('tc2')),
                    cls=pset.SbmlModel).execute(str(tmp_path), 'x', 100)
    for suffix in ('tc1', 'tc2'):
        _close(result[suffix]['X'], _event(0.2))


# A <-> B at kf*A and kr*B (kf = kr = 1, A(0) = 4 in the file), with an event that never
# fires: RoadRunner's steadyState() refuses a model with events, so a steady-state action takes
# the integrate-to-`time` fallback. P = k by initialAssignment is listed before kf and read by
# nothing. With B(0) = 0:
# B(t) = A0*kf/(kf + kr)*(1 - exp(-(kf + kr)*t)), and B(inf) = A0*kf/(kf + kr).
NEVER_FIRES = _sbml(_species('A', 4) + _species('B', 0),
                    _parameter('k', 1) + _parameter('P', 0) + _parameter('kf', 1)
                    + _parameter('kr', 1) + _parameter('z', 0, constant=False),
                    _reaction('fwd', ['A'], ['B'], _times(_ci('kf'), _ci('A')))
                    + _reaction('rev', ['B'], ['A'], _times(_ci('kr'), _ci('B'))),
                    _initial_assignment('P', _ci('k'))
                    + '<listOfEvents><event id="never" useValuesFromTriggerTime="true">'
                    '<trigger initialValue="false" persistent="true">'
                    + _math('<apply><gt/><csymbol encoding="text" '
                            'definitionURL="http://www.sbml.org/sbml/symbols/time">time</csymbol>'
                            '<cn>1e9</cn></apply>')
                    + '</trigger><listOfEventAssignments><eventAssignment variable="z">'
                    + _math('<cn>1</cn>') + '</eventAssignment></listOfEventAssignments></event>'
                    '</listOfEvents>')


def test_the_steady_state_fallback_runs_the_written_values_on_a_reused_runner(
        write_model, tmp_path):
    # A failed steadyState() can switch on conserved-moiety analysis, which compiles the
    # model again. On RoadRunner 2.7.0, a kf written into that model read back 3 but was
    # integrated at the file's 1 when P, which an initialAssignment defines, is listed before
    # it. Two evaluations run on one cached runner; each must match the closed form.
    path = write_model('never_fires', NEVER_FIRES)
    steady = pset.TimeCourse({'time': '300', 'step': '1', 'suffix': 'ss', 'steady_state': '1'})
    for kf, a0 in ((3.0, 8.0), (0.5, 6.0)):
        result = _model(path, {'kf': kf, 'A': a0}, (steady, _time_course('tc'))).execute(
            str(tmp_path), 'x', 100)
        _close(result['ss']['B'][-1], a0 * kf / (kf + 1.0))
        _close(result['tc']['B'], a0 * kf / (kf + 1.0) * (1 - np.exp(-(kf + 1.0) * T)))
