"""Eleventh independent review of the multiple-shooting batch (``fix/ms-batch`` at 370ac2d6).

Written by a reviewer that did not write the branch. Every number a test compares against is a
closed form evaluated with numpy, or scipy's ``least_squares`` on that closed form; none is
PyBNF's own earlier output. The model throughout is ``A -> 0`` at a rate ``k`` from ``A0``,
whose state is ``A0 exp(-k (t - t0))``; a segment restarted at a knot holding ``z`` at ``t_j``
reads ``z exp(-k (t - t_j))``, so the segmented objective, its gradient, every continuity
defect and the defect Jacobian are all one line each.

What this file pins, and how each test stands at 370ac2d6:

Controls (pass)
---------------
* ``test_every_segment_of_models_sharing_a_suffix_matches_the_closed_form`` -- three models,
  five experiments (two models share ``tc`` and a mutant's ``tcko``, a third has a suffix of
  its own; two rate constants, one shared by two models; two horizons): at the seed and at two
  points off it, the four-segment rung's objective, gradient, continuity defects, defect
  Jacobian and single-shoot certificate are the closed form's, under each knot placement and
  with parallel lanes. A knot, a route or a datum read under the wrong model would show here.
* ``test_models_sharing_a_suffix_and_a_mutant_fit_scipys_answer`` -- the same job, fitted.
* ``test_models_sharing_a_suffix_keep_their_own_start_times`` -- one of the two ``tc`` actions
  starts at ``t_start = 2``: each experiment's knots are on its own span and the fit is scipy's.
* ``test_an_ms_refine_of_models_sharing_a_suffix_reaches_scipys_fit`` -- ``refine_method = ms``.
* ``test_a_lane_reused_across_knotted_and_unknotted_starts`` -- the merged reset placement, on
  both segment backends: one lane used for the model's own start, knots (one holding 0), the
  own start again; a second lane interleaved. End state, ``d/dk``, ``d/d(start state)`` and
  the fitted initial condition's column against the closed form each time.
* ``test_a_scored_stochastic_output_is_refused_before_a_gradient_refine`` (``.exp`` half).

Findings (fail)
---------------
* ``test_a_knot_name_refusal_is_made_before_the_search_an_ms_refine_follows`` (both cases) --
  the two refusals 4f4d436e added (a model-qualified knot name carrying ``@``; two experiments
  whose knot names read the same) are made in ``_build_specs``, when the run starts. Under
  ``refine = 1, refine_method = ms`` that is after the whole search, which is what the branch's
  own load-time gates (``_check_experiments_at_load``) exist to prevent.
* ``test_a_scored_stochastic_output_is_refused_before_a_gradient_refine`` (``.prop`` half) --
  merge interaction. Main (#1057) made a suffix a constraint reads a *scored* suffix of the
  gradient path (``_scored_suffixes_for_model``); the branch's before-the-search check
  (``_unsupported_scored_output``) reads ``exp_data`` alone. A stochastic action that only a
  constraint reads is therefore refused only at the refiner's first evaluation, after the
  search; the same action read by an ``.exp`` file is refused before it.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.shooting import seed_stage
from pybnf.shooting.backend import trace_from_data
from pybnf.shooting.problem import KNOT_OFFSET, _fold_route

from . import recovery_harness as H

needs_sensitivities = [
    pytest.mark.bngsim,
    pytest.mark.skipif(not BNGSIM_HAS_OUTPUT_SENS,
                       reason='needs a bngsim build with the output_sensitivities feature'),
]


def _end_to_end(fn):
    for mark in needs_sensitivities:
        fn = mark(fn)
    return fn


def _load(tmp_path, *lines):
    """A Configuration loaded through the parser, as ``pybnf -c`` loads one."""
    lines = list(lines)
    for key, value in (('population_size', 1), ('max_iterations', 30)):
        if not any(line.startswith(key + ' ') for line in lines):
            lines.append('%s = %s' % (key, value))
    text = '\n'.join(lines + [
        'output_dir = %s' % (Path(tmp_path) / 'out'), 'verbosity = 0', 'delete_old_files = 1',
        'wall_time_sim = 0', 'parallel_count = 1']) + '\n'
    return config.Configuration(ploop(text.splitlines(keepends=True)))


def _exp_file(path, times, values, column='A_tot'):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text('#\ttime\t%s\n' % column + ''.join(
        '%.15g\t%.15g\n' % (t, y) for t, y in zip(times, values)))
    return str(path)


def _decay(path, a0, rate='k1', suffix='tc', t_start=0, t_end=4, n_steps=8, before=''):
    """``A() -> 0`` at ``rate`` from ``A0 = a0``, scored by one ``simulate`` of ``suffix``."""
    Path(path).write_text(
        'begin model\nbegin parameters\n  A0  %r\n  %s  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  %s\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n%s'
        '  simulate({method=>"ode",t_start=>%r,t_end=>%r,n_steps=>%d,suffix=>"%s"})\n'
        'end actions\n' % (a0, rate, rate, before, t_start, t_end, n_steps, suffix))
    return str(path)


def _fit(conf, monkeypatch, fit_type='ms'):
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, fit_type)
    H.drive(alg)
    return alg


# ---------------------------------------------------------------------------
# Three models, five experiments, two of the models sharing 'tc' and 'tcko'
# ---------------------------------------------------------------------------

_T_SHORT = np.linspace(0.0, 4.0, 9)
_T_LONG = np.linspace(0.0, 10.0, 21)
#: (model, suffix) -> (A0 under that experiment's condition, index of its rate, its times)
_FIVE = {
    ('m1', 'tc'): (1.0, 0, _T_SHORT), ('m1', 'tcko'): (3.0, 0, _T_SHORT),
    ('m2', 'tc'): (50.0, 1, _T_LONG), ('m2', 'tcko'): (5.0, 1, _T_LONG),
    ('m3', 'other'): (2.0, 0, _T_SHORT),
}


def _five_data():
    rng = np.random.default_rng(11)
    return {key: a0 * np.exp(-(0.7, 0.3)[rate] * t) + 0.02 * a0 * rng.standard_normal(len(t))
            for key, (a0, rate, t) in _FIVE.items()}


def _five_conf(tmp_path, *lines):
    """m1 and m2 each score ``tc`` and, under a mutant ``ko``, ``tcko``; m3 scores ``other``.
    m1 and m3 decay at ``k1``, m2 at ``k2``."""
    tmp_path = Path(tmp_path)
    data = _five_data()
    files = {key: _exp_file(tmp_path / key[0] / ('%s.exp' % key[1]), _FIVE[key][2], data[key])
             for key in _FIVE}
    m1 = _decay(tmp_path / 'm1.bngl', 1.0)
    m2 = _decay(tmp_path / 'm2.bngl', 50.0, rate='k2', t_end=10, n_steps=20)
    m3 = _decay(tmp_path / 'm3.bngl', 2.0, suffix='other')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (m1, files[('m1', 'tc')]),
                 'model = %s : %s' % (m2, files[('m2', 'tc')]),
                 'model = %s : %s' % (m3, files[('m3', 'other')]),
                 'mutant = m1 ko A0=3 : %s' % files[('m1', 'tcko')],
                 'mutant = m2 ko A0=5 : %s' % files[('m2', 'tcko')],
                 'objective = sos', 'uniform_var = k1 0.1 10', 'uniform_var = k2 0.01 5', *lines)
    return conf, data


def _five_residual(data):
    def residual(k):
        return np.concatenate([a0 * np.exp(-k[rate] * t) - data[key]
                               for key, (a0, rate, t) in _FIVE.items()])
    return residual


def _segmented_closed_form(stage, u, data):
    """The rung's objective, gradient, continuity residual and its Jacobian at ``u``, by hand.

    A knot coordinate ``c`` holds the state ``10**c - KNOT_OFFSET * scale`` (the documented
    encoding), so ``d state / d c = ln(10) 10**c``. Segment ``j`` of an experiment reads
    ``z_j exp(-k (t - t_j))`` with ``z_0 = A0``; the defect at its end knot is
    ``z_j exp(-k (t_{j+1} - t_j)) - z_{j+1}``. ``sos`` is half the sum of squares.
    """
    layout = stage.layout
    value, gradient = 0.0, np.zeros(layout.size)
    residual, jacobian = [], []
    order = [v.name for v in stage.variables]
    for experiment in stage.experiments:
        a0, rate, times = _FIVE[experiment.key]
        column = order.index(('k1', 'k2')[rate])
        k = u[column]
        grid = experiment.grid
        offset = KNOT_OFFSET * stage._scales[experiment.key][0]
        where = [None] + [layout.slice_of(name).start for name in grid.block_names]
        z = [a0] + [10.0 ** u[i] - offset for i in where[1:]]
        chain = [None] + [np.log(10.0) * 10.0 ** u[i] for i in where[1:]]
        for j in range(grid.n_segments):
            rows = grid.rows_in(j)
            dt = times[rows] - grid.starts[j]
            predicted = z[j] * np.exp(-k * dt)
            r = predicted - data[experiment.key][rows]
            value += 0.5 * np.sum(r ** 2)
            gradient[column] += np.sum(r * -dt * predicted)
            if j:
                gradient[where[j]] += np.sum(r * np.exp(-k * dt)) * chain[j]
        for j in range(grid.n_knots):
            span = grid.ends[j] - grid.starts[j]
            residual.append(z[j] * np.exp(-k * span) - z[j + 1])
            row = np.zeros(layout.size)
            row[column] = -span * z[j] * np.exp(-k * span)
            if j:
                row[where[j]] = np.exp(-k * span) * chain[j]
            row[where[j + 1]] = -chain[j + 1]
            jacobian.append(row)
    return value, gradient, np.array(residual), np.array(jacobian)


@_end_to_end
@pytest.mark.parametrize('lines', [
    (), ('ms_knot_placement = equal_observations',), ('ms_knots = 0.7 1.5 3.1',),
    ('ms_parallel_segments = 3',)], ids=['equal_time', 'equal_observations', 'explicit', 'lanes'])
def test_every_segment_of_models_sharing_a_suffix_matches_the_closed_form(tmp_path, lines):
    """Each of the five experiments' knots is named for its own model where the suffix is
    shared, holds its own state, and is read by its own segments alone: the rung's objective,
    gradient, defects, defect Jacobian and certificate are the closed form's at the seed and at
    two points away from it (knots moved by 5% of a decade, rates by 0.03)."""
    H.require_bng2pl()
    conf, data = _five_conf(tmp_path, 'job_type = ms', *lines)
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    assert {spec.key: spec.label for spec in specs} == {
        ('m1', 'tc'): 'm1.tc', ('m2', 'tc'): 'm2.tc', ('m1', 'tcko'): 'm1.tcko',
        ('m2', 'tcko'): 'm2.tcko', ('m3', 'other'): 'other'}
    order = [v.name for v in alg.variables]
    rates = np.array([{'k1': 0.5, 'k2': 0.4}[name] for name in order])
    try:
        stage = seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u, rates,
                           pool=alg.pool)
        seed = stage.layout.initial_point(rates)
        assert stage.layout.size == 2 + 15
        rng = np.random.default_rng(5)
        for trial in range(3):
            u = seed.copy()
            if trial:
                u[2:] += 0.05 * rng.standard_normal(len(u) - 2)
                u[:2] += 0.03 * rng.standard_normal(2)
            value, gradient, residual, jacobian = _segmented_closed_form(stage, u, data)
            objective, equality = stage.objective_at(u), stage.equality_at(u)
            assert objective.value == pytest.approx(value, rel=1e-5)
            assert np.max(np.abs(objective.gradient - gradient)) < 1e-5 * np.max(np.abs(gradient))
            # 50 is the largest state: a defect is the integrator's error at the seed.
            assert np.max(np.abs(equality.residual - residual)) < 1e-5 * 50.0
            if trial:
                assert np.max(np.abs(equality.residual - residual)) \
                    < 1e-5 * np.max(np.abs(residual))
            dense = equality.jacobian.to_dense()
            assert np.max(np.abs(dense - jacobian)) < 1e-5 * np.max(np.abs(jacobian))
            # The certificate is the unsegmented fit at the same rates.
            k = stage.layout.reported_of(u)
            by_hand = 0.5 * np.sum(_five_residual(data)(
                [k[order.index('k1')], k[order.index('k2')]]) ** 2)
            assert stage.certify(k).objective == pytest.approx(by_hand, rel=1e-5)
    finally:
        alg.pool.close()


@_end_to_end
@pytest.mark.parametrize('fit', ['ms', 'gntr'])
def test_models_sharing_a_suffix_and_a_mutant_fit_scipys_answer(tmp_path, monkeypatch, fit):
    """The five-experiment job, fitted: both rates and the objective are scipy's on the closed
    form, by ``ms`` as by ``gntr``."""
    conf, data = _five_conf(tmp_path, 'job_type = %s' % fit)
    residual = _five_residual(data)
    best = min((least_squares(residual, start, xtol=1e-14, ftol=1e-14, gtol=1e-14)
                for start in ([0.3, 0.3], [1.0, 1.0], [3.0, 0.1])), key=lambda r: r.cost)
    alg = _fit(conf, monkeypatch, fit)
    found = alg.trajectory.best_fit()
    assert found['k1'] == pytest.approx(best.x[0], rel=1e-5)
    assert found['k2'] == pytest.approx(best.x[1], rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-5)


def _two_starts(tmp_path, *lines):
    """m1 scores ``tc`` over [0, 4]; m2 scores ``tc`` from ``t_start = 2`` over [2, 6]."""
    tmp_path = Path(tmp_path)
    late = np.linspace(2.0, 6.0, 9)
    rng = np.random.default_rng(2)
    one = np.exp(-0.7 * _T_SHORT) + 0.01 * rng.standard_normal(9)
    two = 30.0 * np.exp(-0.7 * (late - 2.0)) + 0.3 * rng.standard_normal(9)
    conf = _load(
        tmp_path, 'edition = 2', 'bngl_backend = bngsim',
        'model = %s : %s' % (_decay(tmp_path / 'm1.bngl', 1.0, rate='k_deg'),
                             _exp_file(tmp_path / 'a' / 'tc.exp', _T_SHORT, one)),
        'model = %s : %s' % (_decay(tmp_path / 'm2.bngl', 30.0, rate='k_deg', t_start=2, t_end=6),
                             _exp_file(tmp_path / 'b' / 'tc.exp', late, two)),
        'objective = sos', 'uniform_var = k_deg 0.1 10', *lines)

    def residual(k):
        return np.concatenate([np.exp(-k[0] * _T_SHORT) - one,
                               30.0 * np.exp(-k[0] * (late - 2.0)) - two])
    return conf, least_squares(residual, [1.0], xtol=1e-14, ftol=1e-14, gtol=1e-14)


@_end_to_end
def test_models_sharing_a_suffix_keep_their_own_start_times(tmp_path, monkeypatch):
    """Two ``tc`` actions, one starting at 0 and one at ``t_start = 2``: each experiment's
    two-segment knot is the middle of its own span (2 and 4), and the fit is scipy's on
    ``exp(-k t)`` and ``30 exp(-k (t - 2))``."""
    conf, best = _two_starts(tmp_path, 'job_type = ms')
    alg = _fit(conf, monkeypatch)
    knots = {spec.key[0]: (spec.label, spec.start, spec.grid(2).knot_times)
             for spec in alg._build_specs()}
    assert knots == {'m1': ('m1.tc', 0.0, (2.0,)), 'm2': ('m2.tc', 2.0, (4.0,))}
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-5)


@_end_to_end
def test_an_ms_refine_of_models_sharing_a_suffix_reaches_scipys_fit(tmp_path, monkeypatch):
    """A short ``de`` search polished by ``refine_method = ms`` over the same two models."""
    conf, best = _two_starts(tmp_path, 'job_type = de', 'refine = 1', 'refine_method = ms',
                             'population_size = 6', 'max_iterations = 3')
    alg = _fit(conf, monkeypatch, 'de')
    refined = H.refine(alg, conf)
    assert refined.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-5)
    assert refined.trajectory.best_score() == pytest.approx(best.cost, rel=1e-5)


# ---------------------------------------------------------------------------
# The merged reset: one lane across knotted and unknotted starts, both backends
# ---------------------------------------------------------------------------

_SBML_DECAY = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="dec">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.7" constant="true"/>
      <parameter id="S0" value="2" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="S"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>S0</ci></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="deg" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>S</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""

#: (lane, start state or None for the model's own, t0, t1), all at one parameter point
_LANE_SEQUENCE = [
    (0, None, 0.0, 4.0), (0, 0.9, 1.0, 2.0), (0, 0.3, 2.0, 3.0), (0, None, 0.0, 1.0),
    (0, 5.0, 3.0, 4.0), (0, None, 0.0, 4.0), (1, 0.2, 1.0, 3.0), (1, None, 0.0, 2.0),
    (0, 0.0, 1.0, 2.0), (0, None, 0.0, 3.0), (1, 1e-9, 2.0, 4.0)]


@_end_to_end
@pytest.mark.parametrize('path', ['net', pytest.param('sbml', marks=pytest.mark.bngsim_sbml)])
def test_a_lane_reused_across_knotted_and_unknotted_starts(tmp_path, path):
    """A decay with a fitted rate and a fitted initial amount (1.7 here, 2 as declared), at one
    parameter point, through one backend in the order above. From the model's own start the
    end state is ``A0 e^(-k T)`` and moves with ``A0`` by ``e^(-k T)``; from a knot holding
    ``z`` it is ``z e^(-k dt)``, moves with ``z`` by ``e^(-k dt)`` and with ``A0`` not at all;
    with ``k`` it moves by ``-dt`` times itself either way. A reset in the wrong place leaves
    a later start on an earlier one's state, or a knot carrying the model's own seeding."""
    tmp_path = Path(tmp_path)
    times = np.linspace(0.0, 4.0, 9)
    if path == 'net':
        H.require_bng2pl()
        conf = _load(
            tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'job_type = ms', 'objective = sos',
            'model = %s : %s' % (_decay(tmp_path / 'm.bngl', 2.0, rate='k'),
                                 _exp_file(tmp_path / 'tc.exp', times, 2 * np.exp(-0.7 * times))),
            'uniform_var = k 0.1 10', 'uniform_var = A0 0.5 5')
        amount, state = 'A0', 'A()'
    else:
        xml = tmp_path / 'dec.xml'
        xml.write_text(_SBML_DECAY)
        conf = _load(
            tmp_path, 'edition = 2', 'sbml_backend = bngsim', 'model: %s' % xml, 'job_type = ms',
            'objective = sos', 'uniform_var = k 0.1 10', 'uniform_var = S0 0.5 5',
            'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                   2 * np.exp(-0.7 * times), column='S'))
        amount, state = 'S0', 'S'
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    spec, = alg._build_specs()
    backend, routes = spec.backend, spec.routing.routes
    assert tuple(backend.state_names) == (state,)
    k, a0 = 0.6, 1.7
    pset = alg._pset_from_u(np.array([{'k': k}.get(v.name, a0) for v in alg.variables]))
    for step, (lane, held, t0, t1) in enumerate(_LANE_SEQUENCE):
        data = backend.simulate(pset, np.linspace(t0, t1, 5),
                                None if held is None else {state: held}, lane=lane)
        trace = trace_from_data(data, backend.state_names, end_time=t1)
        decay = np.exp(-k * (t1 - t0))
        end = (a0 if held is None else held) * decay
        note = 'step %i %r' % (step, (lane, held, t0, t1))
        assert trace.end_state[0] == pytest.approx(end, rel=1e-5, abs=1e-14), note
        assert _fold_route(routes['k'], trace)[0] == pytest.approx(
            -(t1 - t0) * end, rel=1e-5, abs=1e-14), note
        assert trace.d_end_ic[0, trace.ic_axis.index(state)] == pytest.approx(decay, rel=1e-5), note
        by_amount = _fold_route(routes[amount], trace)[0]
        if held is None:
            assert by_amount == pytest.approx(decay, rel=1e-5), note
        else:
            # A knot is a literal start: nothing about it moves with the fitted amount.
            if trace.d_end_param is not None and amount in trace.param_axis:
                assert trace.d_end_param[0, trace.param_axis.index(amount)] == 0.0, note


# ---------------------------------------------------------------------------
# FINDING: the knot-name refusals come after the search an ms refine follows
# ---------------------------------------------------------------------------

@_end_to_end
@pytest.mark.parametrize('case, message', [
    ('at-sign', "already contains '@'"), ('clash', "all read as 'm1.tc'")])
def test_a_knot_name_refusal_is_made_before_the_search_an_ms_refine_follows(tmp_path, case,
                                                                            message):
    """``refine = 1, refine_method = ms`` over models whose knot names ms refuses: a model
    named ``m@1`` sharing ``tc`` with another (the qualified name carries the separator), and a
    third model whose experiment is literally ``m1.tc`` beside m1 and m2 sharing ``tc``. Both
    refusals are 4f4d436e's, made in ``_build_specs`` as the ms run starts -- which, for a
    refiner, is once the whole search has finished. Everything else ms refuses about an
    experiment is asked as the configuration loads (``_check_experiments_at_load``) for exactly
    that reason. Expected: refused as the configuration loads, or at the latest as the search
    is set up. At 370ac2d6 both load and build, and the search runs first."""
    H.require_bng2pl()
    tmp_path = Path(tmp_path)
    data = np.exp(-0.7 * _T_SHORT)
    first = 'm@1' if case == 'at-sign' else 'm1'
    lines = ['model = %s : %s' % (_decay(tmp_path / ('%s.bngl' % first), 1.0, rate='k_deg'),
                                  _exp_file(tmp_path / 'a' / 'tc.exp', _T_SHORT, data)),
             'model = %s : %s' % (_decay(tmp_path / 'm2.bngl', 3.0, rate='k_deg'),
                                  _exp_file(tmp_path / 'b' / 'tc.exp', _T_SHORT, 3 * data))]
    if case == 'clash':
        lines.append('model = %s : %s' % (
            _decay(tmp_path / 'x.bngl', 2.0, rate='k_deg', suffix='m1.tc'),
            _exp_file(tmp_path / 'c' / 'm1.tc.exp', _T_SHORT, 2 * data)))
    with pytest.raises(PybnfError, match=message):
        conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', *lines, 'objective = sos',
                     'uniform_var = k_deg 0.1 10', 'job_type = de', 'refine = 1',
                     'refine_method = ms', 'population_size = 4', 'max_iterations = 2')
        H.build(conf, 'de')           # the search's own set-up; nothing has been simulated yet


# ---------------------------------------------------------------------------
# FINDING (merge): a stochastic output only a constraint reads, under a gradient refine
# ---------------------------------------------------------------------------

@_end_to_end
@pytest.mark.parametrize('read_by', ['exp', 'prop'])
def test_a_scored_stochastic_output_is_refused_before_a_gradient_refine(tmp_path, read_by):
    """A model with an ``ssa`` action of suffix ``q`` before its scored ODE ``tc``, searched by
    ``de`` and refined by ``gntr``. A gradient fit cannot differentiate ``q``. Read by ``q.exp``
    it is refused as the search is set up (the branch's ``check_models``). Read by ``q.prop`` it
    is a scored suffix of the gradient path all the same since #1057
    (``_scored_suffixes_for_model``), and the backend refuses it at the refiner's first
    evaluation -- after the search, because ``_unsupported_scored_output`` reads ``exp_data``
    alone. Expected for both: refused before the search. At 370ac2d6 the ``prop`` half loads
    and builds."""
    H.require_bng2pl()
    tmp_path = Path(tmp_path)
    before = ('  simulate({method=>"ssa",t_start=>0,t_end=>4,n_steps=>4,suffix=>"q"})\n'
              '  resetConcentrations()\n')
    model = _decay(tmp_path / 'm.bngl', 100.0, rate='k_deg', before=before)
    tc = _exp_file(tmp_path / 'tc.exp', _T_SHORT, 100 * np.exp(-0.7 * _T_SHORT))
    if read_by == 'exp':
        coarse = np.linspace(0.0, 4.0, 5)
        q = _exp_file(tmp_path / 'q.exp', coarse, 100 * np.exp(-0.7 * coarse))
    else:
        q = str(tmp_path / 'q.prop')
        Path(q).write_text('A_tot < 50 at time=2 weight 1\n')
    with pytest.raises(PybnfError, match='ssa'):
        conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s, %s' % (model, tc, q), 'objective = sos',
                     'uniform_var = k_deg 0.1 10', 'job_type = de', 'refine = 1',
                     'refine_method = gntr', 'population_size = 4', 'max_iterations = 2')
        H.build(conf, 'de')
