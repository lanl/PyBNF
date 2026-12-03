"""Thirteenth independent review of the multiple-shooting batch (``fix/ms-batch`` at ac8e30bc).

Written by a reviewer that did not write the branch. Every number a test compares against is a
closed form evaluated with numpy, scipy's ``least_squares`` on that closed form, or exact
rational arithmetic (``fractions.Fraction``); none is PyBNF's own earlier output.

What this file pins, and how each test stands at ac8e30bc:

Findings (fail)
---------------
* ``test_a_start_that_meets_min_objective_is_not_refused_as_no_fit`` (its ``min_objective``
  case; the case without one is a control and passes) and
  ``test_a_start_that_meets_min_objective_is_not_refused_as_no_fit_closed_form`` -- a
  regression from ac8e30bc. A start whose first rung cannot be evaluated holds one certified
  score, its start point's. With ``min_objective`` above that score the run's stop check fires
  before the next rung is built (the ladder ends ``stopped``, not ``inner_failed``), and the
  widened ``_refuse_no_certified_fit`` then ends the run with "certified no fit: no start
  reached a point whose ordinary single-shoot simulation could be scored", in a message that
  itself prints the certified objective. The point met the stop the user configured; every
  other fit type reports it and says "Minimum objective value achieved", and so did this one
  one commit earlier. The unevaluable rung is produced here by setting ``KNOT_SNAP`` to 0 (the
  round-12 decimal grid), standing in for any other cause of a rung that cannot be evaluated.
* ``test_the_objective_scores_each_datum_against_its_own_row_on_a_late_time_base`` and
  ``test_a_fit_on_a_late_time_base_reaches_scipys_fit`` -- **predate the branch and are not
  specific to ms** (``gntr`` and ``de`` give the same numbers). With the default
  ``ind_var_rounding = 0`` the objective matches a datum to the *first* simulated row whose
  time is within ``numpy.isclose``'s default relative tolerance of 1e-5 of the datum's. Once
  the time base is 1e5 sampling intervals from zero (a decay measured every 0.1 from
  ``t_start = 10000``), the row before a datum's own is "close", and each datum is scored
  against its predecessor. The run completes and reports k = 4.11 where the data's optimum is
  3.00. Multiple shooting cannot route around it: it refuses ``ind_var_rounding = 1``.

Controls (pass)
---------------
* ``test_a_snapped_knot_is_the_measurement_exact_arithmetic_puts_it_on`` -- decimal grids from
  starts 0, 2, 100 and 1000, in file order, shuffled, and with replicates: every knot whose
  exact rational position is a measurement time is that measurement's float, and every datum is
  owned by the segment exact arithmetic gives it (half-open, the last segment closed).
* ``test_rungs_that_share_a_fraction_place_that_knot_at_one_time`` -- equal-time and explicit
  ladders: a knot name two rungs share is the same time on both, so a carried knot is the same
  state.
* ``test_a_rung_with_a_datum_on_a_snapped_knot_matches_the_closed_form`` -- the four-segment
  rung of a unit decay measured every 0.1 to 1.2 (the knot at 0.9 is the snapped one): its
  objective, gradient, continuity defects and defect Jacobian are the closed form's at the seed
  and at two points off it, with each datum in the segment exact arithmetic puts it in.
* ``test_ms_on_a_decimal_grid_that_starts_late_reaches_scipys_fit`` -- ``t_start = 2`` with a
  decimal grid from 2 to 3.2, and data whose first measurement is later than ``t_start``.
* ``test_the_ladder_restarts_from_what_the_failed_rung_started_from`` -- closed-form ladder
  4-2-1 whose middle rung cannot be evaluated: the last rung is seeded afresh from the reported
  parameters the first rung ended at, carries no knot, and reaches scipy's optimum; the result
  says ``completed`` and names the failed rung.
* ``test_a_run_stopped_at_its_first_evaluated_iterate_is_a_fit`` -- ``min_objective`` met by the
  first iterate of an evaluable rung: not refused, and the reported score is the closed form's
  at the reported parameters.
"""

import types
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.data import Data
from pybnf.objective import SumOfSquaresObjective
from pybnf.parse import ploop
from pybnf.shooting import grid as grid_module
from pybnf.shooting import seed_stage
from pybnf.shooting.grid import SegmentGrid
from pybnf.transcription import InnerOutcome, ObjectiveModel, run_homotopy

from . import recovery_harness as H
from .test_transcription import (ShootingProblem, least_squares_inner_solver, shooting_data,
                                 single_shoot_optimum)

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


def _decay(path, t_start, t_end, n_steps):
    """``A() -> 0`` at ``k_deg`` from ``A = 1`` at ``t_start``: ``exp(-k (t - t_start))``."""
    Path(path).write_text(
        'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>%r,t_end=>%r,n_steps=>%d,suffix=>"tc"})\n'
        'end actions\n' % (t_start, t_end, n_steps))
    return str(path)


def _decay_data(times, t_start, rate=3.0):
    """``exp(-rate (t - t_start))`` with a little noise, and scipy's fit of the closed form."""
    since = np.asarray(times, dtype=float) - t_start
    data = np.exp(-rate * since) + 0.01 * np.random.default_rng(4).standard_normal(len(since))
    best = least_squares(lambda k: np.exp(-k[0] * since) - data, [rate], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    return data, best


def _decay_conf(tmp_path, times, data, t_start, *lines):
    tmp_path = Path(tmp_path)
    model = _decay(tmp_path / 'm.bngl', t_start, float(np.max(times)), 12)
    return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', times, data)),
                 'objective = sos', 'uniform_var = k_deg 0.1 10', *lines)


def _fit(conf, monkeypatch, fit_type='ms'):
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, fit_type)
    H.drive(alg)
    return alg


# ---------------------------------------------------------------------------
# CONTROL: where the snap puts a knot, and who owns each datum, in exact arithmetic
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('order', ['file', 'shuffled', 'replicated'])
@pytest.mark.parametrize('start', ['0', '2', '100', '1000'])
def test_a_snapped_knot_is_the_measurement_exact_arithmetic_puts_it_on(start, order):
    """Measurements every ``step`` from ``start`` (decimal text, as a data file spells them),
    cut into 2 to 6 equal spans. In exact arithmetic knot ``j`` of ``m`` is at
    ``start + (j/m) * span``. Where that is one of the measurement times the grid's knot must be
    that measurement's float exactly (so the datum is read at the later segment's start, not a
    rounding error after it), and every datum must be owned by the segment exact arithmetic
    gives it: the number of knots at or before it, the last segment owning the horizon."""
    for step in ('0.1', '0.2', '0.3', '0.05', '0.7'):
        for intervals in (12, 24):
            exact = [Fraction(start) + Fraction(step) * i for i in range(intervals + 1)]
            if order == 'replicated':
                exact = exact + exact[3:9]
            elif order == 'shuffled':
                exact = [exact[i] for i in np.random.default_rng(1).permutation(len(exact))]
            times = np.array([float(t) for t in exact])
            span = max(exact) - min(exact)
            for m in range(2, 7):
                grid = SegmentGrid(times, m, start=float(Fraction(start)))
                knots = [Fraction(start) + span * Fraction(j, m) for j in range(1, m)]
                for knot, placed in zip(knots, grid.knot_times):
                    if knot in exact:
                        assert placed == float(knot), (start, step, intervals, m, placed)
                    else:
                        assert abs(placed - float(knot)) < 1e-9 * float(span)
                owner = [min(sum(1 for knot in knots if knot <= t), m - 1) for t in exact]
                assert list(grid.segment_of) == owner, (start, step, intervals, m)
                assert sorted(np.concatenate([grid.rows_in(j) for j in range(m)])) \
                    == list(range(len(exact)))            # each datum in exactly one segment
                for j in range(m):
                    pts, _rows = grid.sample_times(j)
                    assert np.min(np.diff(pts)) > 1e-9 * float(span)


@pytest.mark.parametrize('ladder, explicit', [
    ((4, 2), False), ((6, 3), False), ((8, 4, 2), False), ((6, 2), False),
    ((4, 2), True), ((6, 3), True), ((8, 4, 2), True),
])
def test_rungs_that_share_a_fraction_place_that_knot_at_one_time(ladder, explicit):
    """A knot is carried down the ladder by its name, ``<label>@<fraction>``. Two rungs that
    declare the same name must put that knot at the same time, or the carried state is the state
    at another time. Equal-time knots on decimal grids (some snapped, some not), and explicit
    knots written as decimals beside measurements computed as products."""
    for step in ('0.1', '0.3', '0.7', '0.05'):
        for intervals in (24, 48):
            times = np.array([float(Fraction(step) * i) for i in range(intervals + 1)])
            span = Fraction(step) * intervals
            finest = ladder[0]
            knots = None
            if explicit:
                knots = [float('%.12g' % float(span * Fraction(j, finest)))
                         for j in range(1, finest)]
            placed = {}
            for m in ladder:
                grid = SegmentGrid(times, m, label='tc', knots=knots)
                for name, time in zip(grid.block_names, grid.knot_times):
                    placed.setdefault(name, set()).add(time)
            assert all(len(found) == 1 for found in placed.values()), placed
            for name, (time,) in ((n, tuple(f)) for n, f in placed.items()):
                fraction = Fraction(name.split('@')[1])
                assert time == pytest.approx(float(span * fraction), rel=1e-9)


# ---------------------------------------------------------------------------
# CONTROL: a rung with a datum on a snapped knot, against the closed form
# ---------------------------------------------------------------------------

def _decay_rung_by_hand(k, held, data):
    """The four-segment rung of ``A' = -k A``, ``A(0) = 1``, measured at ``i/10`` for
    ``i = 0..12``, with knots at 0.3, 0.6, 0.9 holding ``held``. In exact arithmetic datum ``i``
    is in segment ``min(i // 3, 3)`` (a datum on a knot belongs to the later segment).

    Returns ``(sos, d sos/d k, d sos/d held, defects, d defects/d k, d defects/d held)``."""
    starts = np.array([0.0, 0.3, 0.6, 0.9])
    state = np.concatenate([[1.0], held])
    times = np.array([float(Fraction(i, 10)) for i in range(13)])
    owner = np.minimum(np.arange(13) // 3, 3)
    since = times - starts[owner]
    decay = np.exp(-k * since)
    residual = state[owner] * decay - data
    value = 0.5 * np.sum(residual ** 2)
    d_k = np.sum(residual * (-since) * state[owner] * decay)
    d_held = np.array([np.sum((residual * decay)[owner == j]) for j in (1, 2, 3)])
    span = 0.3
    defects = state[:3] * np.exp(-k * span) - state[1:]
    d_defects_k = -span * state[:3] * np.exp(-k * span)
    d_defects_held = np.zeros((3, 3))
    for j in range(3):
        d_defects_held[j, j] = -1.0                 # -z_{j+1}
        if j > 0:
            d_defects_held[j, j - 1] = np.exp(-k * span)
    return value, d_k, d_held, defects, d_defects_k, d_defects_held


@_end_to_end
def test_a_rung_with_a_datum_on_a_snapped_knot_matches_the_closed_form(tmp_path):
    """Unit decay measured every 0.1 from 0 to 1.2, four segments: the knot at 3/4 of the
    horizon is computed as 0.8999999999999999 and placed on the datum at 0.9 (ac8e30bc), so that
    datum is the fourth segment's, read at its start from the knot's own state. The rung's
    objective, its gradient over (k, three knots), its continuity defects and their Jacobian are
    the closed form's, at the seed and at two points off it. A datum counted in two segments, in
    none, or in the wrong one changes the sum by a whole residual."""
    H.require_bng2pl()
    times = np.array([float(Fraction(i, 10)) for i in range(13)])
    data, _best = _decay_data(times, 0.0)
    conf = _decay_conf(tmp_path, times, data, 0, 'job_type = ms')
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    try:
        stage = seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u,
                           np.array([2.0]), pool=alg.pool)
        experiment, = stage.experiments
        # Adapted after the seventeenth review: ms reads each datum at the time of the row the
        # objective scores it against (multiple_shooting._at_matched_rows), here the row grid's
        # 0.8999999999999999 for the datum typed 0.9. The knot is on that datum's own time, so
        # the datum is still the fourth segment's, read at its start.
        assert experiment.grid.knot_times == tuple(float(experiment.grid.times[i])
                                                   for i in (3, 6, 9))
        assert np.allclose(experiment.grid.knot_times, (0.3, 0.6, 0.9), rtol=0, atol=2e-16)
        layout = stage.layout
        seed = layout.initial_point(np.array([2.0]))
        slices = [layout.slice_of(name) for name in experiment.grid.block_names]
        columns = [s.start for s in slices]
        rng = np.random.default_rng(5)
        for trial in range(3):
            u = seed.copy()
            if trial:
                u[1:] += 0.05 * rng.standard_normal(3)
                u[0] += 0.2 * rng.standard_normal()
            # The documented coordinate: 10**u less 1e-12 of the state's scale, which is 1 here.
            held = np.array([10.0 ** u[c] - 1e-12 for c in columns])
            value, d_k, d_held, defects, d_defects_k, d_defects_held = _decay_rung_by_hand(
                u[0], held, data)
            chain = np.log(10.0) * np.array([10.0 ** u[c] for c in columns])
            objective, equality = stage.objective_at(u), stage.equality_at(u)
            assert objective.value == pytest.approx(value, rel=1e-5, abs=1e-9)
            gradient = np.zeros(layout.size)
            gradient[0] = d_k
            gradient[columns] = d_held * chain
            assert np.max(np.abs(objective.gradient - gradient)) \
                < 1e-4 * max(np.max(np.abs(gradient)), 1e-3)
            assert np.max(np.abs(equality.residual - defects)) < 1e-6
            jacobian = np.zeros((3, layout.size))
            jacobian[:, 0] = d_defects_k
            jacobian[:, columns] = d_defects_held * chain[np.newaxis, :]
            assert np.max(np.abs(equality.jacobian.to_dense() - jacobian)) \
                < 1e-4 * np.max(np.abs(jacobian))
            assert stage.certify(u[:1]).objective == pytest.approx(
                0.5 * np.sum((np.exp(-u[0] * times) - data) ** 2), rel=1e-5)
    finally:
        alg.pool.close()


@_end_to_end
@pytest.mark.parametrize('first', [0, 5], ids=['measured-from-t_start', 'first-datum-late'])
def test_ms_on_a_decimal_grid_that_starts_late_reaches_scipys_fit(tmp_path, monkeypatch, first):
    """``t_start = 2``, measurements every 0.1 to 3.2 (and the same with the first five
    withheld, so the horizon starts before the data): default ``job_type = ms``. The
    four-segment rung's knots are 2.3, 2.6, 2.9 in exact arithmetic. Expected: scipy's fit of
    ``exp(-k (t - 2))``."""
    times = np.array([float(2 + Fraction(i, 10)) for i in range(13)])[first:]
    data, best = _decay_data(times, 2.0)
    alg = _fit(_decay_conf(tmp_path, times, data, 2, 'job_type = ms'), monkeypatch)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-4)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-4)


# ---------------------------------------------------------------------------
# CONTROL: the ladder past a rung that cannot be evaluated
# ---------------------------------------------------------------------------

class _Unevaluable(ShootingProblem):
    """A stage whose augmented model is non-finite everywhere while its certificate (the
    closed-form single shoot) is fine."""

    def objective_at(self, u):
        return ObjectiveModel(np.nan, np.full(self._layout.size, np.nan))


def _guarded_solver(subproblem, u0, tolerance):
    """The least-squares inner solver, returning its start where nothing can be evaluated, as
    the simulator-backed Gauss-Newton solver does."""
    if not subproblem.at(np.asarray(u0, dtype=float)).is_finite():
        return InnerOutcome(np.asarray(u0, dtype=float), converged=False, n_evaluations=1,
                            message='not evaluable')
    return least_squares_inner_solver(subproblem, u0, tolerance)


def test_the_ladder_restarts_from_what_the_failed_rung_started_from():
    """Closed-form ladder 4-2-1 whose *middle* rung cannot be evaluated. The first rung moves
    the parameter; the middle rung is carried there, fails, and certifies the point it started
    from; the last rung must be built afresh from that same parameter (not from the ladder's
    start, and not from anything the failed rung held), and reach the single-shoot optimum scipy
    finds. The ladder says ``completed``, and its stages name the rung that failed."""
    times, observations = shooting_data(n=21)
    seen = []

    def stage(m, cls):
        def build(reported):
            seen.append((m, float(reported[0])))
            return cls(m, times, observations, theta_seed=float(reported[0]))
        return build

    result = run_homotopy([stage(4, ShootingProblem), stage(2, _Unevaluable),
                           stage(1, ShootingProblem)], _guarded_solver, [0.4], max_outer=20)
    assert [(s.name, s.outer.stop_reason == 'inner_failed') for s in result.stages] \
        == [('m=4', False), ('m=2', True), ('m=1', False)]
    ended_at = float(result.stages[0].layout.reported_of(result.stages[0].final_point)[0])
    assert seen[0] == (4, 0.4)
    assert seen[1][1] == pytest.approx(ended_at, rel=1e-12)
    assert seen[2][1] == pytest.approx(ended_at, rel=1e-12)
    assert result.stop_reason == 'completed'
    assert result.reported[0] == pytest.approx(single_shoot_optimum(times, observations),
                                               rel=1e-6)


# ---------------------------------------------------------------------------
# FINDING: a start that meets min_objective, behind a rung that cannot be evaluated
# ---------------------------------------------------------------------------

def _refuse(*results, min_objective=-np.inf):
    # The configuration a real run applies min_objective from (its stop check reads it).
    from pybnf.algorithms.optimizers.multiple_shooting import MultipleShootingAlgorithm as MS
    alg = types.SimpleNamespace(homotopies=list(results), _budget_spent=lambda: False,
                                config=types.SimpleNamespace(config={
                                    'fit_type': 'ms', 'min_objective': min_objective}))
    return MS._refuse_no_certified_fit(alg, [])


def _stopping_ladder(first, threshold):
    """The closed-form ladder 4-2-1 under a stop check that fires once a certified score is
    below ``threshold``, which is how ``job_type = ms`` applies ``min_objective``."""
    times, observations = shooting_data(n=21)
    scores = []

    def build(m, cls):
        return lambda r: cls(m, times, observations, theta_seed=float(r[0]))

    result = run_homotopy(
        [build(4, first), build(2, ShootingProblem), build(1, ShootingProblem)],
        _guarded_solver, [0.4], max_outer=20,
        stop_check=lambda: bool(scores) and min(scores) < threshold,
        on_iterate=lambda record: scores.append(record.score)
        if record.certificate.accepted else None)
    return result, times, observations


def _single_shoot_score(theta, times, observations, sigma=0.1):
    """The closed-form single-shoot objective of ``y' = theta y``, ``y(0) = 1``, the model
    :class:`tests.test_transcription.ShootingProblem` transcribes."""
    return 0.5 * float(np.sum(((np.exp(theta * times) - observations) / sigma) ** 2))


def test_a_run_stopped_at_its_first_evaluated_iterate_is_a_fit():
    """Control. ``min_objective`` above every score: the first rung's first iterate meets it and
    the ladder stops there. That iterate was evaluated, so the run is not refused, and its
    score is the closed form's at the parameters it reports."""
    result, times, observations = _stopping_ladder(ShootingProblem, 1e9)
    assert result.stop_reason == 'stopped' and len(result.stages) == 1
    assert _refuse(result) is None
    assert result.best_score == pytest.approx(
        _single_shoot_score(result.reported[0], times, observations), rel=1e-9)


def test_a_start_that_meets_min_objective_is_not_refused_as_no_fit_closed_form():
    """The same ladder with a first rung that cannot be evaluated. The rung certifies the point
    it started from, whose closed-form score is below ``min_objective``; the stop check fires
    before the next rung is built. The run holds a certified score that meets the stop the user
    asked for. Expected: not refused (or the ladder goes on to a rung it can evaluate). At
    ac8e30bc: "certified no fit: no start reached a point whose ordinary single-shoot simulation
    could be scored", in a message that prints that score."""
    result, times, observations = _stopping_ladder(_Unevaluable, 1e9)
    start_score = _single_shoot_score(0.4, times, observations)
    assert result.best_score == pytest.approx(start_score, rel=1e-9)
    assert result.best_score < 1e9                       # the stop the user configured is met
    assert _refuse(result, min_objective=1e9) is None


@_end_to_end
@pytest.mark.parametrize('lines, refused', [
    ((), False),
    (('min_objective = 1',), False),
], ids=['control-no-min-objective', 'min-objective-met-by-the-start'])
def test_a_start_that_meets_min_objective_is_not_refused_as_no_fit(tmp_path, monkeypatch, lines,
                                                                   refused):
    """End to end, on round 12's decimal grid with the snap switched off so the four-segment
    rung cannot be evaluated (CVODE: "tout too close to t0"), standing in for any rung that
    cannot be. The start point, the box centre k = 5.05, scores 0.0866 by the closed form.

    Control: with no ``min_objective`` the ladder goes on and reaches scipy's fit. With
    ``min_objective = 1`` the start already meets the stop; ``job_type = de`` would report the
    point and say so. Expected: the run completes with a best score below 1 that is the closed
    form's at the reported k. At ac8e30bc: PybnfError "job_type = ms certified no fit: no start
    reached a point whose ordinary single-shoot simulation could be scored ... best certified
    objective 0.0865713"."""
    monkeypatch.setattr(grid_module, 'KNOT_SNAP', 0.0)
    times = np.array([float('%.10g' % (i * 0.1)) for i in range(13)])
    data, best = _decay_data(times, 0.0)
    assert 0.5 * np.sum((np.exp(-5.05 * times) - data) ** 2) < 1.0   # the start meets the stop
    alg = _fit(_decay_conf(tmp_path, times, data, 0, 'job_type = ms', *lines), monkeypatch)
    k = alg.trajectory.best_fit()['k_deg']
    assert alg.trajectory.best_score() == pytest.approx(
        0.5 * np.sum((np.exp(-k * times) - data) ** 2), rel=1e-5)
    if lines:
        assert alg.trajectory.best_score() < 1.0
    else:
        assert k == pytest.approx(best.x[0], rel=1e-4)


# ---------------------------------------------------------------------------
# FINDING (predates the branch, every fit type): row matching on a late time base
# ---------------------------------------------------------------------------

def _series(times, values):
    out = Data(arr=np.column_stack([times, values]))
    out.cols = {'time': 0, 'A': 1}
    out.headers = {0: 'time', 1: 'A'}
    out.indvar = 'time'
    return out


@pytest.mark.parametrize('start', [0.0, 1000.0, 10000.0, 100000.0])
def test_the_objective_scores_each_datum_against_its_own_row_on_a_late_time_base(start):
    """Thirteen points every 0.1 from ``start``; the "simulation" and the "data" are the same
    array, ``exp(-3 (t - start))``, at the same times. The sum of squares is 0 by construction
    and each datum's row is its own. At ac8e30bc (and on main) from ``start = 10000`` the
    default matching takes the first row within a *relative* 1e-5 of the datum's time, which
    is the row before: rows 0, 0, 1, 2, ..., and a score of 0.149 (6.55 from 100000)."""
    times = start + 0.1 * np.arange(13)
    values = np.exp(-3.0 * (times - start))
    objective = SumOfSquaresObjective()
    sim, exp = _series(times, values), _series(times, values)
    assert [int(objective._sim_row_for(sim, exp, 'time', row)) for row in range(13)] \
        == list(range(13))
    assert objective.evaluate(sim, exp) == pytest.approx(0.0, abs=1e-12)


@_end_to_end
@pytest.mark.parametrize('job, start', [('ms', 100), ('gntr', 10000), ('ms', 10000)],
                         ids=['ms-from-100-control', 'gntr-from-10000', 'ms-from-10000'])
def test_a_fit_on_a_late_time_base_reaches_scipys_fit(tmp_path, monkeypatch, job, start):
    """Unit decay from ``t_start``, measured every 0.1 for 1.2 time units, fitted at the
    defaults. scipy's fit of ``exp(-k (t - t_start))`` is k = 3.0015 whatever ``t_start`` is,
    and from ``t_start = 100`` PyBNF finds it. From ``t_start = 10000`` each datum is scored
    against the row before its own, and both ``gntr`` and ``ms`` complete and report k = 4.109
    at 0.0428 (``de`` reports the same). Predates the branch."""
    times = np.array([float('%.12g' % (start + i * 0.1)) for i in range(13)])
    data, best = _decay_data(times, float(start))
    alg = _fit(_decay_conf(tmp_path, times, data, start, 'job_type = %s' % job), monkeypatch,
               job)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-3)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-3)
