"""Fourteenth independent review of the multiple-shooting batch (``fix/ms-batch`` at cb131fe1).

Written by a reviewer that did not write the branch. Every number a test compares against is
index arithmetic, a closed form evaluated with numpy, or scipy's ``least_squares`` on that
closed form; none is PyBNF's own earlier output.

What this file pins, and how each test stands at cb131fe1:

Finding (fails)
---------------
One defect, **predating the branch** in the shared objective, which the newest commit narrows
but does not close, and which the branch now shows as two fit types disagreeing.

With the default ``ind_var_rounding = 0`` a datum is scored against a simulated row whose
independent variable is within ``numpy.isclose``'s *relative* tolerance (1e-5) of its own.
cb131fe1 made the objective take the nearest such row, which is right when the datum has a
row of its own. When it has none, the tolerance alone decides whether the datum is refused,
and the tolerance grows with the time: from ``t`` about ``1e5 * (row spacing)`` a datum that
lies *between* two simulated rows is "close" to one and is scored against it. The same
configuration is refused as it loads at an early time base ("the data for "tc" has t = ...,
where the action writes no row").

* ``test_a_datum_between_two_simulated_rows_is_refused_at_any_time_base`` -- the row match
  alone. Rows every 1.0, data every 0.25: refused from a time base of 0, 100 and 1e4; from
  1e5 and 1e6 the nine data are matched to rows [0, 0, 0, 1, 1, 1, 1, 2, 2]. Rows every 0.1,
  data 0.04 after each: refused from 0 and 100; matched from 1e4.
* ``test_data_finer_than_the_models_output_grid_is_refused_on_a_late_time_base`` -- end to
  end: a model that writes a row every 1.0 (``n_steps`` too small for its data, every 0.25).
  From ``t_start = 100`` the configuration is refused as it loads (passes). From
  ``t_start = 100000`` ``job_type = gntr`` completes and reports k = 1.0686 at 0.1164, the
  optimum of the data scored against the nearest whole-number row; the data's own optimum is
  k = 1.0063 at 0.00045. ``de`` reports the same 1.068.
* ``test_ms_and_gntr_report_one_fit_for_one_configuration_on_a_late_time_base`` -- the same
  configuration under ``job_type = ms`` completes and reports k = 1.0063 at 0.00045, because
  multiple shooting simulates at the data's own times and never reads the action's rows. Its
  "certified" score is therefore not the score the ordinary objective gives those parameters
  (which is 0.1176, by the closed form on the nearest rows), and two fit types report two best
  fits for one configuration, neither with a message.

After the review: a4641f09 closed the finding with a cap of a thousandth of the row spacing on
the match. The fifteenth review found that the cap refused valid data written to six digits on
a fine grid, and it was reverted. The finding is filed as #1062, and its tests are strict
xfails for the cases that fail. After the seventeenth review ms reads each datum at the row the
objective scores it against, so ms and gntr report one fit on a late time base (the nearest
row's), and that test passes; that the nearest row is not the datum's own is still #1062.

Controls (pass)
---------------
* ``test_each_dose_is_scored_against_its_own_row`` -- a dose axis with 0 and negative values,
  descending, on a late base, with replicates: datum i reads the row index arithmetic gives.
* ``test_zero_is_matched_only_exactly_and_a_steady_state_reads_the_last_row``,
  ``test_ind_var_rounding_1_still_takes_the_nearest_row``.
* ``test_chi_square_reads_each_datums_own_row_on_a_late_time_base`` -- a likelihood objective
  through the same match, against numpy.
* ``test_a_constraint_at_a_time_reads_the_row_the_objective_reads`` -- ``_crossing_indices``
  (the constraints' own time match) picks the same row as the objective on a late time base.
* ``test_a_fit_far_from_the_time_origin_reaches_scipys_fit`` -- ``ms`` and ``gntr`` from
  ``t_start`` 1e5 and 2e7 (25 points; at 2e7 the equal-time knots of the 4-segment rung are no
  longer put on the measurements they coincide with, since ``KNOT_SNAP`` is relative to the
  span and a float's rounding to the time; the rung is evaluated all the same and the fit is
  scipy's).
* ``test_a_multistart_that_meets_min_objective_reports_a_closed_form_score`` and
  ``test_a_refine_after_a_search_that_met_min_objective_reports_the_searchs_point`` -- the
  ``min_objective`` exemption of ``_refuse_no_certified_fit`` on a multistart and on a refine
  that shares the search's trajectory.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf.constraint import _crossing_indices
from pybnf.data import Data
from pybnf.objective import ChiSquareObjective, SumOfSquaresObjective
from pybnf.printing import PybnfError
from pybnf.shooting import grid as grid_module

from . import recovery_harness as H
from .test_ms_review13_segments import _decay, _end_to_end, _exp_file, _load


def _series(x, y, name='time', extra=None):
    columns, headers = [x, y], [name, 'A']
    for header, values in (extra or {}).items():
        columns.append(values)
        headers.append(header)
    return Data.from_columns(np.column_stack(columns), headers, indvar=name)


def _rows(objective, sim, exp, name='time'):
    return [int(objective._sim_row_for(sim, exp, name, i)) for i in range(exp.data.shape[0])]


#: The between-rows cases that still fail. A thousandth-of-a-step cap on the row match closed
#: them for a while on fix/ms-batch, but it also refused valid data written to six digits (the
#: fifteenth review), and it was reverted. Kept as strict xfails until #1062 decides the rule.
_ISSUE_1062 = ('#1062: a datum between two rows is matched to one of them once the relative '
               'tolerance (1e-5 of the time) reaches it')


def _known_1062(request, condition=True):
    if condition:
        request.applymarker(pytest.mark.xfail(strict=True, reason=_ISSUE_1062))


# ---------------------------------------------------------------------------
# FINDING (predates the branch): a datum between two rows is scored on a late time base
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('step, offsets', [
    (1.0, (0.25, 0.5, 0.75)),
    (0.1, (0.04,)),
], ids=['rows-every-1-data-every-0.25', 'rows-every-0.1-data-0.04-after'])
@pytest.mark.parametrize('t0', [0.0, 100.0, 1e4, 1e5, 1e6])
def test_a_datum_between_two_simulated_rows_is_refused_at_any_time_base(t0, step, offsets,
                                                                      request):
    """Simulated rows every ``step`` from ``t0``. A datum on a row reads that row (index
    arithmetic); a datum strictly between two rows, a quarter of a step or more from both, has
    no row and is refused, as ``ind_var_rounding = 0`` is documented to do and as it does from
    ``t0 = 0``. At cb131fe1 the refusal depends on ``t0``: once ``1e-5 * t0`` reaches the
    offset the datum is matched to a neighbouring row and scored."""
    _known_1062(request, 1e-5 * t0 >= min(min(o, step - o) for o in offsets))
    objective = SumOfSquaresObjective()
    grid = t0 + step * np.arange(4)
    sim = _series(grid, np.arange(4.0))
    assert _rows(objective, sim, _series(grid, np.zeros(4))) == [0, 1, 2, 3]      # control
    for offset in offsets:
        for i in range(3):
            datum = _series(np.array([grid[i] + offset]), np.zeros(1))
            with pytest.raises(PybnfError, match='not in the simulation output'):
                row = objective._sim_row_for(sim, datum, 'time', 0)
                pytest.fail('t = %r has no simulated row (rows at %r) but was matched to row %i'
                            % (float(datum.data[0, 0]), list(grid), row))


def _coarse_grid_job(tmp_path, job, start, *lines):
    """Unit decay from ``t_start``; the model writes rows at ``t_start``, +1 and +2
    (``n_steps=>2``) and the data are every 0.25. Returns the configuration's loader, the data's
    own optimum and the optimum of the data scored against the nearest written row."""
    since = 0.25 * np.arange(9)
    data = np.exp(-1.0 * since) + 0.01 * np.random.default_rng(4).standard_normal(9)

    def fit_of(at):
        return least_squares(lambda k: np.exp(-k[0] * at) - data, [1.0], xtol=1e-14,
                             ftol=1e-14, gtol=1e-14)
    own = fit_of(since)
    nearest_row = fit_of(np.maximum(np.ceil(since - 0.5), 0.0))    # ties to the earlier row
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    model = _decay(tmp_path / 'm.bngl', start, start + 2, 2)

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', start + since,
                                                           data)),
                     'objective = sos', 'uniform_var = k_deg 0.1 10', 'job_type = %s' % job,
                     *lines)
    return load, own, nearest_row


def _run(load, monkeypatch, job):
    conf = load()
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, job)
    H.drive(alg)
    return alg


@_end_to_end
@pytest.mark.parametrize('job', ['gntr', 'ms'])
@pytest.mark.parametrize('start', [100, 100000])
def test_data_finer_than_the_models_output_grid_is_refused_on_a_late_time_base(
        tmp_path, monkeypatch, job, start, request):
    """Six of the nine data are at times the model writes no row at. From ``t_start = 100`` the
    configuration is refused as it loads, naming them. From ``t_start = 100000`` it must be
    refused too: nothing about the model or the data changed but the origin of the clock. At
    cb131fe1 it loads and the fit completes (gntr: k = 1.0686, the nearest-row optimum; ms:
    k = 1.0063)."""
    _known_1062(request, start >= 100000)
    load, own, nearest_row = _coarse_grid_job(tmp_path, job, start)
    with pytest.raises(PybnfError, match='writes no row|not in the simulation output'):
        alg = _run(load, monkeypatch, job)
        pytest.fail('job_type = %s from t_start = %i completed with k = %.6g at %.6g; the '
                    "data's own optimum is k = %.6g at %.6g, the nearest-row optimum k = %.6g "
                    'at %.6g' % (job, start, alg.trajectory.best_fit()['k_deg'],
                                 alg.trajectory.best_score(), own.x[0], own.cost,
                                 nearest_row.x[0], nearest_row.cost))


@_end_to_end
def test_ms_and_gntr_report_one_fit_for_one_configuration_on_a_late_time_base(tmp_path,
                                                                              monkeypatch):
    """The same configuration under two fit types. Either both refuse it, or both report the
    same best fit. At cb131fe1 gntr reports the nearest-row optimum (k = 1.0686 at 0.1164) and
    ms the data's own (k = 1.0063 at 0.00045), because ms simulates at the data's times and
    gntr reads the action's rows. (After the seventeenth review ms reads each datum at the row
    the objective scores it against, so both report the nearest-row fit; that the nearest row
    is not the datum's own is #1062.)"""
    outcomes = {}
    for job in ('gntr', 'ms'):
        load, own, nearest_row = _coarse_grid_job(tmp_path / job, job, 100000)
        try:
            alg = _run(load, monkeypatch, job)
        except PybnfError:
            outcomes[job] = None
        else:
            outcomes[job] = (alg.trajectory.best_fit()['k_deg'], alg.trajectory.best_score())
    assert own.x[0] == pytest.approx(1.00625, rel=1e-4)                  # the oracles differ
    assert nearest_row.x[0] == pytest.approx(1.06858, rel=1e-4)
    if outcomes['gntr'] is None or outcomes['ms'] is None:
        assert outcomes['gntr'] is None and outcomes['ms'] is None, outcomes
    else:
        assert outcomes['ms'] == pytest.approx(outcomes['gntr'], rel=1e-3), (
            'ms %r, gntr %r; own-time optimum %.6g at %.6g, nearest-row optimum %.6g at %.6g'
            % (outcomes['ms'], outcomes['gntr'], own.x[0], own.cost, nearest_row.x[0],
               nearest_row.cost))


# ---------------------------------------------------------------------------
# CONTROLS: the row match where the datum has a row
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('doses', [
    [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0],                      # a log-dose axis through 0
    [100.0, 10.0, 1.0, 0.1, 0.0],                           # descending, ending at 0
    [0.0, 1e-12, 1e-9, 1.0],                                # tiny doses beside 0
    list(-1e5 - 0.1 * np.arange(6)),                        # negative and far from 0
    list(1e5 + 0.5 * np.arange(6)),                         # distinct doses within 1e-5
    list(2e7 + 0.1 * np.arange(6)),
], ids=['through-0', 'descending', 'beside-0', 'negative-late', 'late', 'very-late'])
def test_each_dose_is_scored_against_its_own_row(doses):
    """A scan's independent variable is a dose, which can be 0 or negative, and the simulated
    rows need not be ascending. The data are the doses in a shuffled order, each twice
    (replicates). The oracle is the index: the datum at dose d reads the row holding d, and the
    sum of squares is numpy's over those pairs."""
    doses = np.asarray(doses, dtype=float)
    simulated = np.cos(np.arange(len(doses))) + 2.0
    order = np.repeat(np.random.default_rng(2).permutation(len(doses)), 2)
    measured = simulated[order] + 0.1 * np.sin(np.arange(len(order)))
    sim = _series(doses, simulated, name='dose')
    exp = _series(doses[order], measured, name='dose')
    objective = SumOfSquaresObjective()
    assert _rows(objective, sim, exp, 'dose') == list(order)
    assert objective.evaluate(sim, exp) == pytest.approx(
        np.sum((simulated[order] - measured) ** 2), rel=1e-12)


def test_zero_is_matched_only_exactly_and_a_steady_state_reads_the_last_row():
    """A relative tolerance is 0 at 0: a datum at 0 matches a row at exactly 0 and nothing
    else, and a datum beside 0 does not match the row at 0. ``t = inf`` is the last row."""
    objective = SumOfSquaresObjective()
    sim = _series(np.array([0.0, 1e-9, 1.0, 2.0]), np.arange(4.0))
    assert _rows(objective, sim, _series(np.array([0.0, 1e-9, np.inf]), np.zeros(3))) == [0, 1, 3]
    for sim_x, datum in (([1e-300, 1.0], 0.0), ([0.0, 1.0], 1e-300), ([0.0, 1.0], np.nan)):
        with pytest.raises(PybnfError, match='not in the simulation output'):
            objective._sim_row_for(_series(np.array(sim_x), np.zeros(2)),
                                   _series(np.array([datum]), np.zeros(1)), 'time', 0)


@pytest.mark.parametrize('t0', [0.0, 1e5])
def test_ind_var_rounding_1_still_takes_the_nearest_row(t0):
    """``ind_var_rounding = 1`` is the nearest row with no tolerance, on any time base: data
    0.03 after each row read that row, and data 0.07 after read the next."""
    objective = SumOfSquaresObjective(ind_var_rounding=1)
    grid = t0 + 0.1 * np.arange(6)
    sim = _series(grid, np.arange(6.0))
    assert _rows(objective, sim, _series(grid[:5] + 0.03, np.zeros(5))) == [0, 1, 2, 3, 4]
    assert _rows(objective, sim, _series(grid[:5] + 0.07, np.zeros(5))) == [1, 2, 3, 4, 5]


@pytest.mark.parametrize('t0', [0.0, 1e4, 1e5, 2e7])
def test_chi_square_reads_each_datums_own_row_on_a_late_time_base(t0):
    """The likelihood family goes through the same row match. Chi-square with a per-point
    standard deviation is ``sum(((sim - data) / sd)^2) / 2`` over each datum and its own row."""
    n = 13
    times = t0 + 0.1 * np.arange(n)
    simulated = np.exp(-3.0 * (times - t0))
    measured = simulated + 0.01 * np.cos(np.arange(n))
    sd = 0.02 + 0.01 * np.arange(n)
    sim = _series(times, simulated)
    exp = _series(times, measured, extra={'A_SD': sd})
    assert ChiSquareObjective().evaluate(sim, exp) == pytest.approx(
        0.5 * np.sum(((simulated - measured) / sd) ** 2), rel=1e-12)


@pytest.mark.parametrize('t0', [0.0, 1e4, 1e5, 2e7])
def test_a_constraint_at_a_time_reads_the_row_the_objective_reads(t0):
    """A constraint ``at time=T`` finds its row with ``_crossing_indices``, not the objective's
    match. On a late time base several rows are within the tolerance of ``T``; both must take
    the row at ``T`` (index arithmetic), or a constraint and a datum at one time read two
    different rows of one simulation."""
    times = t0 + 0.1 * np.arange(13)
    objective = SumOfSquaresObjective()
    sim = _series(times, np.arange(13.0))
    for i in range(13):
        assert list(_crossing_indices(times, times[i])) == [i]
        assert int(objective._sim_row_for(sim, _series(times[i:i + 1], np.zeros(1)),
                                          'time', 0)) == i


# ---------------------------------------------------------------------------
# CONTROLS: end to end
# ---------------------------------------------------------------------------

def _decay_job(tmp_path, start, intervals, *lines):
    times = np.array([float('%.16g' % (start + i * 0.1)) for i in range(intervals + 1)])
    since = 0.1 * np.arange(intervals + 1)
    data = np.exp(-3.0 * since) + 0.01 * np.random.default_rng(4).standard_normal(len(since))
    best = least_squares(lambda k: np.exp(-k[0] * since) - data, [3.0], xtol=1e-14, ftol=1e-14,
                         gtol=1e-14)
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    model = _decay(tmp_path / 'm.bngl', start, float(np.max(times)), intervals)

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', times, data)),
                     'objective = sos', 'uniform_var = k_deg 0.1 10', *lines)
    return load, since, data, best


@_end_to_end
@pytest.mark.parametrize('job', ['ms', 'gntr'])
@pytest.mark.parametrize('start', [100000, 20000000])
def test_a_fit_far_from_the_time_origin_reaches_scipys_fit(tmp_path, monkeypatch, job, start):
    """Unit decay measured every 0.1 for 2.4 time units from ``t_start``: scipy's fit of the
    closed form does not depend on ``t_start``. A gradient that read another row than the value
    would stop somewhere else. For ``ms`` every rung must have been evaluated."""
    load, _since, _data, best = _decay_job(tmp_path, start, 24, 'job_type = %s' % job)
    alg = _run(load, monkeypatch, job)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-4)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-4)
    if job == 'ms':
        (result,) = alg.homotopies
        assert [stage.name for stage in result.stages] == ['m=4', 'm=2', 'm=1']
        assert all(stage.outer.stop_reason != 'inner_failed' for stage in result.stages)


@_end_to_end
def test_a_multistart_that_meets_min_objective_reports_a_closed_form_score(tmp_path,
                                                                          monkeypatch):
    """Three starts, the snap switched off so the first rung of a decimal grid cannot be
    evaluated (round 12's stand-in for any rung that cannot be), and ``min_objective = 0.05``.
    Whatever point the run reports must score below 0.05 by the closed form at the reported k,
    and the reported score must be that number; the starts after the one that met the stop do
    not run."""
    monkeypatch.setattr(grid_module, 'KNOT_SNAP', 0.0)
    load, since, data, _best = _decay_job(tmp_path, 0, 12, 'job_type = ms',
                                          'population_size = 3', 'min_objective = 0.05')
    alg = _run(load, monkeypatch, 'ms')
    k = alg.trajectory.best_fit()['k_deg']
    closed_form = 0.5 * np.sum((np.exp(-k * since) - data) ** 2)
    assert alg.trajectory.best_score() == pytest.approx(closed_form, rel=1e-5)
    assert closed_form < 0.05
    assert len(alg.homotopies) < 3


@_end_to_end
def test_a_refine_after_a_search_that_met_min_objective_reports_the_searchs_point(tmp_path,
                                                                                 monkeypatch):
    """``job_type = de`` stops at ``min_objective = 1``; ``refine_method = ms`` then shares the
    search's trajectory, whose best already meets the stop. It runs no ladder, refuses nothing,
    and the reported point is the search's, scored by the closed form."""
    load, since, data, _best = _decay_job(
        tmp_path, 0, 12, 'job_type = de', 'population_size = 6', 'max_iterations = 5',
        'random_seed = 11', 'refine = 1', 'refine_method = ms', 'min_objective = 1')
    conf = load()
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, 'de')
    H.drive(alg)
    searched = (alg.trajectory.best_fit()['k_deg'], alg.trajectory.best_score())
    assert searched[1] < 1.0
    refiner = H.refine(alg, conf)
    k = refiner.trajectory.best_fit()['k_deg']
    assert refiner.homotopies == []
    assert (k, refiner.trajectory.best_score()) == searched
    assert refiner.trajectory.best_score() == pytest.approx(
        0.5 * np.sum((np.exp(-k * since) - data) ** 2), rel=1e-5)
