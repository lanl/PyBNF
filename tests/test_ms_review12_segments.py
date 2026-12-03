"""Twelfth independent review of the multiple-shooting batch (``fix/ms-batch`` at 5ea9c592).

Written by a reviewer that did not write the branch. Every number a test compares against is a
closed form evaluated with numpy, scipy's ``least_squares`` on that closed form, scipy's
``solve_ivp`` on a right-hand side written out here, or exact rational arithmetic; none is
PyBNF's own earlier output. For a refusal the oracle is the configuration's own content: which
action is stochastic, and which output a constraint names.

What this file pins, and how each test stands at 5ea9c592:

Findings (fail)
---------------
* ``test_a_default_ms_fit_on_a_decimal_time_grid_reaches_scipys_fit`` (all four cases) and
  ``test_a_run_whose_segmented_rungs_all_failed_does_not_report_its_start_as_the_fit`` --
  measurements every 0.1 from t = 0 to 1.2, ``job_type = ms`` with nothing else set. The
  equal-time knot at 3/4 of the horizon is computed as ``0.75 * 1.2 = 0.8999999999999999``,
  one unit in the last place below the measurement at 0.9. The segment that starts at that
  knot is asked for output at its own start and again 1e-16 later, CVODE refuses
  ("tout too close to t0"), every evaluation of the rung fails, the ladder stops before its
  unsegmented rung, and the run ends "Fitting complete", exit status 0, reporting its start
  point (the box centre, k = 5.05, objective 0.0866) as the best fit. The optimum is k = 3.0015
  at 0.000602, which ``job_type = gntr`` finds on the same file. Same on the SBML path, with
  several starts, and as ``refine_method = ms`` (the refine returns the search's point
  unpolished). Predates the branch (main at 38e0ef5b gives the same numbers).
* ``test_an_equal_time_knot_beside_a_measurement_is_that_measurement`` (three of its cases) --
  the grid-level cause of the above, with no simulator: the knot at an exact fraction of a
  decimal horizon is not the measurement time exact arithmetic puts it at, and a segment's
  output grid then holds two times one unit in the last place apart.

Controls (pass)
---------------
* ``test_ms_fits_scipys_answer_where_no_knot_is_beside_a_measurement`` -- the same job on
  grids whose knots are exact, a knot one unit *above* a measurement (which integrates), and
  ``equal_observations`` placement (knots are measurement times by construction).
* ``test_an_equal_time_knot_beside_a_measurement_is_that_measurement`` (its exact case).
* ``test_a_rung_of_an_unusual_network_matches_scipys_integration`` -- one segmented rung of a
  model with a clamped (``$``) species, and of a reversible binding whose fitted initial amount
  is written ``2*A0`` with one log-scaled parameter: objective, gradient, continuity defects,
  defect Jacobian and certificate against ``solve_ivp`` at the seed and at two points off it.
* ``test_a_constraint_on_an_ode_output_beside_an_unscored_stochastic_one_is_fitted`` -- the
  case 5ea9c592 must *not* refuse: an ``ssa`` action nothing reads, a constraint on the ODE
  output. ``refine_method = gntr`` sets up, and ``job_type = gntr`` fits scipy's answer.
* ``test_a_stochastic_output_a_constraint_reads_under_a_mutant_is_refused_before_the_search``
  and ``test_a_declared_stochastic_experiment_a_constraint_reads_is_refused_before_the_search``
  -- 5ea9c592's check through a mutant's output key and through an edition-2 ``experiment:``
  line, each with a control that sets up.
* ``test_a_gradient_search_refined_by_ms_reaches_scipys_fit``.
"""

from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.shooting import seed_stage
from pybnf.shooting.grid import SegmentGrid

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


def _decay(path, a0, rate='k_deg', suffix='tc', t_end=4, n_steps=8, before=''):
    """``A() -> 0`` at ``rate`` from ``A0 = a0``, scored by one ODE ``simulate`` of ``suffix``."""
    Path(path).write_text(
        'begin model\nbegin parameters\n  A0  %r\n  %s  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  %s\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n%s'
        '  simulate({method=>"ode",t_start=>0,t_end=>%r,n_steps=>%d,suffix=>"%s"})\n'
        'end actions\n' % (a0, rate, rate, before, t_end, n_steps, suffix))
    return str(path)


def _fit(conf, monkeypatch, fit_type='ms'):
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, fit_type)
    H.drive(alg)
    return alg


# ---------------------------------------------------------------------------
# FINDING: an equal-time knot one unit in the last place from a measurement
# ---------------------------------------------------------------------------

def _decimal_grid(step, intervals):
    """Measurement times ``0, step, 2 step, ...`` as a data file's decimal text reads them."""
    return np.array([float('%.10g' % (i * step)) for i in range(intervals + 1)])


def _decimal_data(times, rate=3.0):
    """``exp(-rate t)`` with a little noise, and scipy's fit of ``exp(-k t)`` to it."""
    data = np.exp(-rate * times) + 0.01 * np.random.default_rng(4).standard_normal(len(times))
    best = least_squares(lambda k: np.exp(-k[0] * times) - data, [rate], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    return data, best


_SBML_DECAY = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="dec">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A_tot" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k_deg" value="0.7" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="deg" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A_tot" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k_deg</ci><ci>A_tot</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _decimal_conf(tmp_path, path, times, data, *lines):
    """A unit decay scored at ``times``, on the ``.net`` or the SBML path."""
    tmp_path = Path(tmp_path)
    exp = _exp_file(tmp_path / 'tc.exp', times, data)
    if path == 'sbml':
        (tmp_path / 'dec.xml').write_text(_SBML_DECAY)
        model = ['sbml_backend = bngsim', 'model: %s' % (tmp_path / 'dec.xml'),
                 'experiment: tc, data: %s' % exp]
    else:
        model = ['bngl_backend = bngsim', 'model = %s : %s' % (
            _decay(tmp_path / 'm.bngl', 1.0, t_end=float(times[-1]), n_steps=len(times) - 1),
            exp)]
    return _load(tmp_path, 'edition = 2', *model, 'objective = sos',
                 'uniform_var = k_deg 0.1 10', *lines)


@_end_to_end
@pytest.mark.parametrize('path, step, intervals, lines', [
    ('net', 0.1, 12, ()),
    ('net', 0.2, 12, ()),
    pytest.param('sbml', 0.1, 12, (), marks=pytest.mark.bngsim_sbml),
    ('net', 0.1, 12, ('population_size = 3',)),
], ids=['net-0.1x12', 'net-0.2x12', 'sbml-0.1x12', 'net-0.1x12-three-starts'])
def test_a_default_ms_fit_on_a_decimal_time_grid_reaches_scipys_fit(tmp_path, monkeypatch, path,
                                                                    step, intervals, lines):
    """Thirteen measurements of ``exp(-3 t)``, every 0.1 (or 0.2), fitted by ``job_type = ms``
    at its defaults (ladder 4-2-1, equal-time knots). ``job_type = gntr`` finds scipy's fit on
    the same file. ms computes the knot at 3/4 of the horizon as ``0.75 * 1.2`` =
    0.8999999999999999, one unit in the last place below the measurement at 0.9, so the segment
    starting there is asked for output 1e-16 after its start and CVODE refuses it at every
    point. Expected: scipy's fit. At 5ea9c592: the run completes and reports its start point,
    k = 5.05 (objective 0.0866 against 0.000602)."""
    times = _decimal_grid(step, intervals)
    data, best = _decimal_data(times)
    alg = _fit(_decimal_conf(tmp_path, path, times, data, 'job_type = ms', *lines), monkeypatch)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-4)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-4)


@_end_to_end
@pytest.mark.parametrize('how', ['job', 'refine'])
def test_a_run_whose_segmented_rungs_all_failed_does_not_report_its_start_as_the_fit(
        tmp_path, monkeypatch, how):
    """The same file. Whatever makes every evaluation of a segmented rung fail, the ladder ends
    there (``inner_failed``) without running its unsegmented rung, and the one certificate it
    holds is its own start point's. That start is then the run's best fit: ``job_type = ms``
    ends "Fitting complete" on the box centre, and ``refine_method = ms`` hands back the
    search's point unpolished. The branch's refusal of a run that certified no fit
    (``_refuse_no_certified_fit``) does not see this one, because the start's certificate
    counts. Expected: either the fit (scipy's), or the run ended with an error naming the
    failure. At 5ea9c592: neither."""
    times = _decimal_grid(0.1, 12)
    data, best = _decimal_data(times)
    try:
        if how == 'job':
            alg = _fit(_decimal_conf(tmp_path, 'net', times, data, 'job_type = ms'), monkeypatch)
        else:
            conf = _decimal_conf(tmp_path, 'net', times, data, 'job_type = de', 'refine = 1',
                                 'refine_method = ms', 'population_size = 4',
                                 'max_iterations = 2', 'random_seed = 3')
            alg = H.refine(_fit(conf, monkeypatch, 'de'), conf)
    except PybnfError:
        return                                   # refused, naming the cause: acceptable
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-4), (
        'the run completed and reported k_deg = %r at %r; the optimum is %r at %r'
        % (alg.trajectory.best_fit()['k_deg'], alg.trajectory.best_score(), best.x[0],
           best.cost))


@pytest.mark.parametrize('step, intervals, segments, exact', [
    ('0.1', 10, 4, True), ('0.1', 12, 4, False), ('0.2', 12, 4, False), ('0.1', 3, 3, False),
], ids=['0.1x10-m4', '0.1x12-m4', '0.2x12-m4', '0.1x3-m3'])
def test_an_equal_time_knot_beside_a_measurement_is_that_measurement(step, intervals, segments,
                                                                     exact):
    """Measurements every ``step`` from 0, cut into ``segments`` equal spans. In exact
    arithmetic knot ``j`` is at ``j/m`` of the horizon, which is one of the measurement times
    (``3/4 * 1.2 = 0.9``); the grid should place it there, and no segment's output grid should
    hold two times that differ by rounding alone, which no integrator can step between. At
    5ea9c592 the knot is ``0.75 * 1.2`` in floating point, 0.8999999999999999 (and
    ``1/3 * 0.3`` = 0.09999999999999999), and the segment starting there outputs at its start
    and one unit in the last place later. ``exact`` marks the control, whose knots (0.25, 0.5,
    0.75) are computed exactly."""
    horizon = Fraction(step) * intervals
    times = np.array([float(Fraction(step) * i) for i in range(intervals + 1)])
    grid = SegmentGrid(times, segments, start=0.0)
    by_hand = tuple(float(horizon * Fraction(j, segments)) for j in range(1, segments))
    if exact:
        assert grid.knot_times == by_hand
    closest = min(float(np.min(np.diff(grid.sample_times(j)[0]))) for j in range(segments))
    assert closest > 1e-9 * float(horizon), (
        'a segment is asked for two outputs %.3g apart (knots %r, by hand %r)'
        % (closest, grid.knot_times, by_hand))
    assert grid.knot_times == by_hand


@_end_to_end
@pytest.mark.parametrize('step, intervals, lines', [
    (0.1, 10, ()), (0.1, 4, ()), (0.1, 12, ('ms_knot_placement = equal_observations',)),
], ids=['exact-knots', 'knot-just-above-a-measurement', 'equal-observations'])
def test_ms_fits_scipys_answer_where_no_knot_is_beside_a_measurement(tmp_path, monkeypatch, step,
                                                                     intervals, lines):
    """Controls for the finding above. Knots at 0.25, 0.5, 0.75 of [0, 1] are exact; the knot at
    3/4 of [0, 0.4] is 0.30000000000000004, one unit *above* the measurement at 0.3, and the
    segment that ends there integrates; ``equal_observations`` puts every knot on a measurement
    time by construction. Each fits scipy's answer."""
    times = _decimal_grid(step, intervals)
    data, best = _decimal_data(times)
    alg = _fit(_decimal_conf(tmp_path, 'net', times, data, 'job_type = ms', *lines), monkeypatch)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-4)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-4)


# ---------------------------------------------------------------------------
# CONTROL: one segmented rung of two unusual networks, against scipy's integrator
# ---------------------------------------------------------------------------

def _actions():
    return ('begin actions\n  generate_network({overwrite=>1})\n'
            '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})\n'
            'end actions\n')


#: A clamped source S feeding P, which decays. S is consumed by a rule and stays put.
_CLAMPED = """begin model
begin parameters
  S0 5
  P0 1
  k1 0.4
  k2 0.9
end parameters
begin molecule types
  S()
  P()
end molecule types
begin seed species
  $S() S0
  P() P0
end seed species
begin observables
  Molecules P_tot P()
end observables
begin reaction rules
  S() -> S() + P() k1
  S() -> 0 0.3
  P() -> 0 k2
end reaction rules
end model
"""

#: A + B <-> C, with A seeded at twice a fitted amount and kr fitted on a log scale.
_BINDING = """begin model
begin parameters
  A0 2
  B0 3
  kf 0.5
  kr 0.2
end parameters
begin molecule types
  A(b)
  B(a)
end molecule types
begin seed species
  A(b) 2*A0
  B(a) B0
end seed species
begin observables
  Molecules C_tot A(b!1).B(a!1)
end observables
begin reaction rules
  A(b) + B(a) <-> A(b!1).B(a!1) kf, kr
end reaction rules
end model
"""


def _clamped_case():
    def rhs(_t, y, p):
        return [0.0, p['k1'] * y[0] - p['k2'] * y[1]]
    return dict(text=_CLAMPED, column='P_tot', rhs=rhs, start=lambda p: [5.0, 1.0],
                observed=1, index=lambda name: 0 if name.startswith(('S', '$')) else 1,
                priors=['uniform_var = k1 0.05 5', 'uniform_var = k2 0.05 5'],
                truth=dict(k1=0.7, k2=0.5), first=dict(k1=0.4, k2=0.9), log=())


def _binding_case():
    def rhs(_t, y, p):
        v = p['kf'] * y[0] * y[1] - p['kr'] * y[2]
        return [-v, -v, v]
    return dict(text=_BINDING, column='C_tot', rhs=rhs, start=lambda p: [2 * p['A0'], 3.0, 0.0],
                observed=2,
                index=lambda name: 2 if '!' in name else (0 if name.startswith('A') else 1),
                priors=['uniform_var = kf 0.05 5', 'loguniform_var = kr 0.01 10',
                        'uniform_var = A0 0.5 4'],
                truth=dict(kf=0.3, kr=0.4, A0=1.5), first=dict(kf=0.5, kr=0.2, A0=2.0),
                log=('kr',))


def _integrate(rhs, y0, t0, times, p):
    """The state at each of ``times``, integrated from ``y0`` at ``t0`` by scipy."""
    times = np.asarray(times, dtype=float)
    grid = np.unique(np.concatenate([[t0], times]))
    if len(grid) == 1:
        return np.tile(np.asarray(y0, dtype=float), (len(times), 1))
    sol = solve_ivp(lambda t, y: rhs(t, y, p), (t0, grid[-1]), np.asarray(y0, dtype=float),
                    t_eval=grid, rtol=1e-11, atol=1e-13, method='LSODA')
    assert sol.success
    return sol.y[:, np.searchsorted(grid, times)].T


def _rung_by_hand(stage, u, case, names, times, data):
    """``(sos, continuity residual)`` of the rung at ``u``: segment ``j`` integrated by scipy
    from the state its knot holds (``10**coordinate``; the documented offset is 1e-12 of the
    state's scale), the model's own start for segment 0."""
    layout = stage.layout
    experiment, = stage.experiments
    p = dict(zip(names, layout.reported_of(u)))
    for name in case['log']:
        p[name] = 10.0 ** p[name]
    order = [case['index'](name) for name in experiment.state_names]
    held = [np.asarray(case['start'](p), dtype=float)]
    for block in experiment.grid.block_names:
        state = np.zeros(len(order))
        state[order] = 10.0 ** np.asarray(layout.internal_of(u, block))
        held.append(state)
    grid = experiment.grid
    value, residual = 0.0, []
    for j in range(grid.n_segments):
        rows = grid.rows_in(j)
        if len(rows):
            y = _integrate(case['rhs'], held[j], grid.starts[j], times[rows], p)
            value += 0.5 * np.sum((y[:, case['observed']] - data[rows]) ** 2)
        if j < grid.n_knots:
            end = _integrate(case['rhs'], held[j], grid.starts[j], [grid.ends[j]], p)[0]
            residual.extend((end - held[j + 1])[order])
    return value, np.array(residual)


def _central(function, u, h=1e-6):
    base = np.atleast_1d(function(u))
    out = np.zeros((len(base), len(u)))
    for i in range(len(u)):
        up, down = u.copy(), u.copy()
        up[i] += h
        down[i] -= h
        out[:, i] = (np.atleast_1d(function(up)) - np.atleast_1d(function(down))) / (2 * h)
    return out


@_end_to_end
@pytest.mark.parametrize('make', [_clamped_case, _binding_case], ids=['clamped', 'binding'])
def test_a_rung_of_an_unusual_network_matches_scipys_integration(tmp_path, make):
    """The four-segment rung of (a) a model whose source species is clamped (``$S()``), so a
    knot carries a state no reaction moves, and (b) a reversible binding with a conserved
    total, a fitted initial amount written ``2*A0`` and one log-scaled rate constant. At the
    seed and at two points off it (knots moved by 5% of a decade, parameters by 0.03), the
    rung's objective, gradient, continuity defects and defect Jacobian are scipy's on the
    right-hand side written above, and the certificate is the unsegmented sum of squares."""
    H.require_bng2pl()
    case = make()
    tmp_path = Path(tmp_path)
    (tmp_path / 'm.bngl').write_text(case['text'] + _actions())
    times = np.linspace(0.0, 4.0, 9)
    truth = _integrate(case['rhs'], case['start'](case['truth']), 0.0, times, case['truth'])
    data = truth[:, case['observed']] + 0.01 * np.random.default_rng(2).standard_normal(9)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'job_type = ms',
                 'objective = sos', 'model = %s : %s' % (
                     tmp_path / 'm.bngl', _exp_file(tmp_path / 'tc.exp', times, data,
                                                    case['column'])), *case['priors'])
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    names = [v.name for v in alg.variables]
    first = np.array([np.log10(case['first'][n]) if n in case['log'] else case['first'][n]
                      for n in names])
    try:
        stage = seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u, first,
                           pool=alg.pool)
        seed = stage.layout.initial_point(first)
        n = stage.layout.n_reported
        assert stage.layout.size == n + 3 * len(specs[0].backend.state_names)
        rng = np.random.default_rng(3)
        for trial in range(3):
            u = seed.copy()
            if trial:
                u[n:] += 0.05 * rng.standard_normal(len(u) - n)
                u[:n] += 0.03 * rng.standard_normal(n)
            value, residual = _rung_by_hand(stage, u, case, names, times, data)
            gradient = _central(
                lambda x: _rung_by_hand(stage, x, case, names, times, data)[0], u)[0]
            jacobian = _central(
                lambda x: _rung_by_hand(stage, x, case, names, times, data)[1], u)
            objective, equality = stage.objective_at(u), stage.equality_at(u)
            largest = np.max(10.0 ** u[n:])
            assert objective.value == pytest.approx(value, rel=1e-5)
            assert np.max(np.abs(objective.gradient - gradient)) \
                < 1e-5 * np.max(np.abs(gradient))
            assert np.max(np.abs(equality.residual - residual)) < 1e-4 * largest
            assert np.max(np.abs(equality.jacobian.to_dense() - jacobian)) \
                < 1e-5 * np.max(np.abs(jacobian))
            reported = stage.layout.reported_of(u)
            p = dict(zip(names, reported))
            for name in case['log']:
                p[name] = 10.0 ** p[name]
            whole = _integrate(case['rhs'], case['start'](p), 0.0, times, p)
            assert stage.certify(reported).objective == pytest.approx(
                0.5 * np.sum((whole[:, case['observed']] - data) ** 2), rel=1e-5)
    finally:
        alg.pool.close()


# ---------------------------------------------------------------------------
# CONTROLS for 5ea9c592: what a constraint reads, judged before the search
# ---------------------------------------------------------------------------

_T = np.linspace(0.0, 4.0, 9)
_SSA_FIRST = ('  simulate({method=>"ssa",t_start=>0,t_end=>4,n_steps=>4,suffix=>"q"})\n'
              '  resetConcentrations()\n')
_REFINE = ('job_type = de', 'refine = 1', 'refine_method = gntr', 'population_size = 4',
           'max_iterations = 2')


@_end_to_end
def test_a_constraint_on_an_ode_output_beside_an_unscored_stochastic_one_is_fitted(tmp_path,
                                                                                    monkeypatch):
    """An ``ssa`` action ``q`` that nothing reads, an ODE action ``tc`` scored by ``tc.exp``,
    and a constraint on ``tc`` alone (``A_tot < 200 at time=2``, which every point in the box
    satisfies, since A starts at 100 and decays, so it adds nothing to the objective). ``q`` is
    not a scored output: a gradient refine must set up, and ``job_type = gntr`` must fit
    scipy's answer on ``100 exp(-k t)``."""
    H.require_bng2pl()
    tmp_path = Path(tmp_path)
    data = 100.0 * np.exp(-0.7 * _T) + 0.5 * np.random.default_rng(8).standard_normal(9)
    best = least_squares(lambda k: 100.0 * np.exp(-k[0] * _T) - data, [1.0], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    prop = tmp_path / 'tc.prop'
    prop.write_text('A_tot < 200 at time=2 weight 1\n')
    lines = ['edition = 2', 'bngl_backend = bngsim', 'objective = sos',
             'model = %s : %s, %s' % (_decay(tmp_path / 'm.bngl', 100.0, before=_SSA_FIRST),
                                      _exp_file(tmp_path / 'tc.exp', _T, data), prop),
             'uniform_var = k_deg 0.1 10']
    H.build(_load(tmp_path, *lines, *_REFINE), 'de')          # the search's set-up: not refused
    alg = _fit(_load(tmp_path, *lines, 'job_type = gntr'), monkeypatch, 'gntr')
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-5)


@_end_to_end
@pytest.mark.parametrize('prop_name, text, refused', [
    ('qko.prop', 'A_tot < 50 at time=2 weight 1\n', True),
    ('tcko.prop', 'qko.A_tot < 50 at qko.time=2 weight 1\n', True),
    ('tcko.prop', 'A_tot < 500 at qko.A_tot=20 weight 1\n', True),
    ('tcko.prop', 'A_tot < 500 at time=2 weight 1\n', False),
], ids=['bound-to-qko', 'names-qko', 'enforced-at-qko', 'reads-tcko-only'])
def test_a_stochastic_output_a_constraint_reads_under_a_mutant_is_refused_before_the_search(
        tmp_path, prop_name, text, refused):
    """The model's ``ssa`` action ``q`` runs under the mutant ``ko`` as ``qko``. A constraint
    file bound to ``qko``, one bound to the ODE output ``tcko`` that names ``qko.A_tot``, and
    one that is only *enforced at* a value of ``qko.A_tot`` each make ``qko`` an output a
    gradient refine would have to differentiate: refused, naming ``qko`` and ``ssa``, as the
    search is set up. A constraint on ``tcko`` that reads nothing else is the control."""
    H.require_bng2pl()
    tmp_path = Path(tmp_path)
    prop = tmp_path / prop_name
    prop.write_text(text)
    lines = ['edition = 2', 'bngl_backend = bngsim', 'objective = sos',
             'model = %s : %s' % (_decay(tmp_path / 'm.bngl', 100.0, before=_SSA_FIRST),
                                  _exp_file(tmp_path / 'tc.exp', _T, 100 * np.exp(-0.7 * _T))),
             'mutant = m ko A0=3 : %s' % prop, 'uniform_var = k_deg 0.1 10', *_REFINE]
    if refused:
        with pytest.raises(PybnfError, match=r"scored output 'qko'.*'ssa'"):
            H.build(_load(tmp_path, *lines), 'de')
    else:
        H.build(_load(tmp_path, *lines), 'de')


_BARE_DECAY = """begin model
begin parameters
  A0  100
  k_deg  0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A()  A0
end seed species
begin observables
  Molecules A_tot A()
end observables
begin reaction rules
  A() -> 0  k_deg
end reaction rules
end model
"""


@_end_to_end
@pytest.mark.parametrize('method, refused', [('ssa', True), ('ode', False)])
def test_a_declared_stochastic_experiment_a_constraint_reads_is_refused_before_the_search(
        tmp_path, method, refused):
    """An edition-2 ``experiment:`` with constraint data only, run by ``method: ssa``, beside a
    measured ODE experiment, searched by ``de`` and refined by ``gntr``. The experiment's own
    line says it is stochastic, so the refine cannot differentiate it: refused, naming it, as
    the search is set up. The same experiment by ``method: ode`` is the control."""
    H.require_bng2pl()
    tmp_path = Path(tmp_path)
    (tmp_path / 'm.bngl').write_text(_BARE_DECAY)
    (tmp_path / 'q.prop').write_text('A_tot < 50 at time=2 weight 1\n')
    lines = ['edition = 2', 'bngl_backend = bngsim', 'objective = sos',
             'model: %s' % (tmp_path / 'm.bngl'),
             'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', _T,
                                                    100 * np.exp(-0.7 * _T)),
             'experiment: q, method: %s, data: %s, t_end: 4' % (method, tmp_path / 'q.prop'),
             'uniform_var = k_deg 0.1 10', *_REFINE]
    if refused:
        with pytest.raises(PybnfError, match=r"scored output 'q'.*'ssa'"):
            H.build(_load(tmp_path, *lines), 'de')
    else:
        H.build(_load(tmp_path, *lines), 'de')


@_end_to_end
@pytest.mark.parametrize('search', ['gntr', 'lbfgs'])
def test_a_gradient_search_refined_by_ms_reaches_scipys_fit(tmp_path, monkeypatch, search):
    """A gradient search stopped after two iterations, then ``refine_method = ms`` on the
    models it leaves behind (their sensitivity request and scored outputs already set by the
    search): the refined fit is scipy's on ``exp(-k t)``."""
    data = np.exp(-0.7 * _T) + 0.01 * np.random.default_rng(6).standard_normal(9)
    best = least_squares(lambda k: np.exp(-k[0] * _T) - data, [0.5], xtol=1e-14, ftol=1e-14,
                         gtol=1e-14)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'objective = sos',
                 'model = %s : %s' % (_decay(Path(tmp_path) / 'm.bngl', 1.0),
                                      _exp_file(Path(tmp_path) / 'tc.exp', _T, data)),
                 'uniform_var = k_deg 0.1 10', 'job_type = %s' % search, 'refine = 1',
                 'refine_method = ms', 'max_iterations = 2')
    refined = H.refine(_fit(conf, monkeypatch, search), conf)
    assert refined.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-5)
    assert refined.trajectory.best_score() == pytest.approx(best.cost, rel=1e-5)
