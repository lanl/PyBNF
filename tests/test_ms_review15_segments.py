"""Fifteenth independent review of the multiple-shooting batch (``fix/ms-batch`` at a4641f09).

Written by a reviewer that did not write the branch. Every number a test compares against is
index arithmetic, exact rational arithmetic (``fractions.Fraction``), a closed form evaluated
with numpy, or scipy's ``least_squares`` on that closed form; none is PyBNF's own earlier output.

The newest commit (a4641f09) added ``objective.matching_row``: a simulated row names a datum
when it is within numpy's relative tolerance (1e-5 of the datum) **and** within
``ROW_MATCH_SPACING`` (1e-3) of the gap between that row and the nearest distinct row. What this
file pins, and how each test stands at a4641f09:

Finding 1 (fails) -- a regression from a4641f09: a valid job is refused
-----------------------------------------------------------------------
Data whose times are printed to six significant digits (C / Python / numpy ``'%g'``), against a
model that writes a row at each of those times on a fine grid. A 24-hour course in hours with a
row every minute (``t_end=>24, n_steps=>1440``) and a measurement every 10 minutes: the datum
taken at 10 h 10 min is written ``10.1667`` and its row is ``10.166666...``, 0.2 % of a step
away and 99.8 % of a step from any other row. Before a4641f09 every one of the 145 data was
scored against its own row and the fit was scipy's to nine digits. At a4641f09 the first 61
data (to 10 h) are still accepted and 56 of the 84 after them are refused: 3.3e-5 is more than
a thousandth of the 1/60 step. Nothing was wrong before; the cap, meant for a datum *between*
two rows (a quarter, a half or 4 % of a step off), also refuses one that is unambiguously on a
row to the precision its file was written with.

* ``test_data_printed_to_six_digits_name_their_own_rows`` -- the row match alone, three grids.
  **Fails** (56 of 145, 97 of 141 and 588 of 6001 data are refused).
* ``test_a_per_minute_course_with_times_printed_by_g_is_fitted`` -- end to end, ``gntr``.
  **Fails**: refused as the configuration loads ("the data for "tc" has t = 10.1667, ... where
  the action writes no row"; the rows that message lists are printed with the same six digits).
  On the parent commit cb131fe1 it loads and reports k = 0.2014750748 at 0.00566507; scipy's
  fit of the closed form is k = 0.2014750744 at 0.00566507.
* ``test_a_per_minute_course_whose_rows_are_known_only_at_run_time_is_fitted`` -- the same job
  with ``t_end=>12*2``, which the load-time check does not judge. **Fails**: the first
  evaluation raises ("time=10.1667 ... is not in the simulation output"). Under ``job_type =
  de`` (run by hand, not in this file) every job is reported "failed" and the run ends "Your
  simulations are failing to run"; the cause is only in the log file.

Finding 2 (fails) -- predates the branch: the constraints' time match depends on the time base
--------------------------------------------------------------------------------------------
``constraint._crossing_indices`` (which row an ``at time = T`` constraint reads) still uses the
bare relative tolerance that a4641f09 took out of the objective. Its documented convention for
a ``T`` strictly between two rows is the earlier row. For ``T`` three quarters of the way from
one row to the next it returns the earlier row from a time base of 0, 100 and 1e4, and the
*later* row from 1e5 on (rows every 1; from 1e4 with rows every 0.1). ``constraint.py`` is not
touched by the branch; this is the sibling the objective's fix did not reach.

* ``test_a_constraint_between_two_rows_reads_the_earlier_row_at_any_time_base``. **Fails** from
  1e5 (step 1) and from 1e4 (step 0.1); passes below.
* ``test_an_at_constraints_penalty_does_not_depend_on_the_time_base`` -- the penalty of
  ``A < 0 at time = T`` on a trajectory whose value is ten times its row number: 20 (row 1) from
  0, 100 and 1e4; 30 (row 2) from 1e5 and 1e6. **Fails** at 1e5 and 1e6.

Finding 3 (fails) -- predates the branch (main does the same): one configuration, two verdicts
---------------------------------------------------------------------------------------------
A model that writes rows at 0, 1 and 2 with data every 0.25. With ``t_end=>2`` it is refused as
it loads, for every fit type. With ``t_end=>1+1`` the rows are known only at run time: ``gntr``
ends with "time=0.25 ... is not in the simulation output" and ``ms`` completes, "Fitting
complete", with a certified fit, because it simulates at the data's own times and never reads
the action's rows. The number ms reports is the data's own optimum (it matches scipy); what is
wrong is that whether a datum without a row is an error depends on the fit type and on how
``t_end`` is spelled. This is what remains of round 14's finding where the load-time check
cannot see the rows.

* ``test_ms_and_gntr_give_one_verdict_when_the_rows_are_known_only_at_run_time``. **Fails**.

After the review: the cap was reverted, so finding 1's tests pass. Findings 2 and 3 predate
the branch and are filed, with round 14's between-rows case, as #1062; finding 2's tests are
strict xfails for the cases that fail. After the seventeenth review ms reads each datum at the
row the objective scores it against, evaluating ``t_end=>1+1`` as the bridge does, so it
refuses finding 3's data as it loads, and finding 3's test passes.

Controls (pass)
---------------
* ``test_data_printed_at_the_precision_of_a_gdat_file_name_their_own_rows`` -- the same grids
  with the data written ``%.12e`` (BNG2.pl's .gdat), ``%.15g`` and ``%.7g``; rows read back at
  ``%.12e``; a log-spaced dose axis written ``%g``.
* ``test_a_datum_off_its_row_by_a_real_fraction_of_a_step_is_refused`` -- on the per-minute
  grid, a datum 4 %, 25 % or 50 % of a step from its row names none.
* ``test_zero_beside_a_tiny_first_step_and_replicated_rows`` -- ``t = 0`` beside a first step
  of 1e-9; exactly repeated simulated rows name the first.
* ``test_a_per_minute_course_with_times_printed_to_seven_digits_is_fitted`` -- the finding's
  job with ``%.7g`` times loads and ``gntr`` reaches scipy's fit.
* ``test_a_constraint_on_a_row_reads_that_row_at_any_time_base``.
* ``test_a_snapped_knot_is_the_measurement_on_negative_and_binade_straddling_bases`` -- every
  equal-time knot that exact arithmetic puts on a measurement is that measurement's float, and
  every datum is owned by the segment exact arithmetic gives it, for horizons below 0 and
  across a power of two (where the ulp changes inside the horizon).
"""

from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf.constraint import AtConstraint, _crossing_indices
from pybnf.data import Data
from pybnf.objective import matching_row
from pybnf.printing import PybnfError
from pybnf.shooting.grid import SegmentGrid

from . import recovery_harness as H
from .test_ms_review13_segments import _end_to_end, _load


#: Finding 2 is filed as #1062 (with round 14's between-rows case) and kept as strict xfails for
#: the cases that fail.
_ISSUE_1062 = ('#1062: a time between two rows is matched to one of them once the relative '
               'tolerance (1e-5 of the time) reaches it')


def _known_1062(request, condition=True):
    if condition:
        request.applymarker(pytest.mark.xfail(strict=True, reason=_ISSUE_1062))


# ---------------------------------------------------------------------------
# The grids, in exact arithmetic
# ---------------------------------------------------------------------------

def _step_rows(t_end, n_steps):
    """The rows ``simulate({t_end=>..., n_steps=>...})`` writes from 0, as
    ``bngsim_model.grid.literal_step_rows`` and the backends compute them."""
    return np.array([0.0 + k * (t_end - 0.0) / n_steps for k in range(n_steps + 1)])


def _exact_step_rows(t_end, n_steps):
    return [Fraction(t_end) * k / n_steps for k in range(n_steps + 1)]


def _is_unambiguously_on(exact_rows, index, typed):
    """In exact arithmetic: ``typed`` is nearer row ``index`` than any other row, by at least a
    factor of a hundred."""
    typed = Fraction(typed)
    own = abs(typed - exact_rows[index])
    others = min(abs(typed - row) for i, row in enumerate(exact_rows) if i != index)
    return 100 * own < others


#: (name, t_end, n_steps, the row indices that are measured)
_FINE_GRIDS = [
    ('24h-a-row-per-minute-a-datum-per-10-min', 24, 1440, range(0, 1441, 10)),
    ('1000-in-7000-steps', 1000, 7000, range(0, 7001, 50)),
]


# ---------------------------------------------------------------------------
# FINDING 1 (regression from a4641f09): six-digit times on a fine grid are refused
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('name, t_end, n_steps, measured', _FINE_GRIDS,
                         ids=[grid[0] for grid in _FINE_GRIDS])
def test_data_printed_to_six_digits_name_their_own_rows(name, t_end, n_steps, measured):
    """Each measured time is the row's own time written with ``'%g'``. Exact arithmetic says
    the typed time is at least a hundred times nearer its own row than any other, and numpy's
    relative tolerance (what ``ind_var_rounding = 0`` documents, and what matched before
    a4641f09) accepts it, so the datum names row ``i``. At a4641f09 the later ones name none."""
    rows = _step_rows(t_end, n_steps)
    exact = _exact_step_rows(t_end, n_steps)
    refused = []
    for i in measured:
        typed = float('%g' % rows[i])
        assert _is_unambiguously_on(exact, i, typed)
        assert abs(typed - rows[i]) <= 1e-5 * abs(typed)
        found = matching_row(rows, typed)
        assert found is None or found == i          # never a wrong row
        if found is None:
            refused.append('%g' % typed)
    assert not refused, (
        '%d of %d data printed with %%g are refused although each is on its own row to within '
        '%.2g of a step: %s ...' % (len(refused), len(list(measured)),
                                    max(abs(float('%g' % rows[i]) - rows[i])
                                        for i in measured) / (t_end / n_steps),
                                    ', '.join(refused[:6])))


def test_a_log_dose_axis_printed_to_six_digits_names_its_own_rows_when_dense():
    """A log-spaced axis of 1000 points per decade (a dense scan, or a log time grid), each
    value written ``'%g'``. Neighbouring rows differ by 0.23 %, the six-digit rounding by at
    most 5e-6 of the value: every datum is at least a hundred times nearer its own row than the
    next. At a4641f09 588 of 6001 are refused."""
    rows = np.logspace(-3, 3, 6001)
    refused = 0
    for i, row in enumerate(rows):
        typed = float('%g' % row)
        others = np.delete(rows, i)
        assert 100 * abs(typed - row) < np.min(np.abs(others - typed))
        found = matching_row(rows, typed)
        assert found is None or found == i
        refused += found is None
    assert refused == 0, '%d of %d doses printed with %%g are refused' % (refused, len(rows))


def _per_minute_job(tmp_path, time_format, t_end_text='24', job='gntr'):
    """``A' = -k A`` from ``A = 1`` over 24 hours with a row every minute, measured every 10
    minutes at k = 0.2 with a little noise; the time column is written with ``time_format``.
    Returns the configuration's loader and scipy's fit of ``exp(-k t)`` at the *typed* times."""
    rows = _step_rows(24, 1440)
    measured = list(range(0, 1441, 10))
    typed = np.array([float(time_format % rows[i]) for i in measured])
    data = (np.exp(-0.2 * rows[measured])
            + 0.01 * np.random.default_rng(7).standard_normal(len(measured)))
    best = least_squares(lambda k: np.exp(-k[0] * typed) - data, [0.3], xtol=1e-15,
                         ftol=1e-15, gtol=1e-15)
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / 'tc.exp').write_text('#\ttime\tA_tot\n' + ''.join(
        (time_format + '\t%.15g\n') % (rows[i], y) for i, y in zip(measured, data)))
    (tmp_path / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>%s,n_steps=>1440,suffix=>"tc"})\n'
        'end actions\n' % t_end_text)

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (tmp_path / 'm.bngl', tmp_path / 'tc.exp'),
                     'objective = sos', 'uniform_var = k_deg 0.01 10', 'job_type = %s' % job)
    return load, best


def _run(load, monkeypatch, job):
    conf = load()
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, job)
    H.drive(alg)
    return alg


def _assert_scipys_fit(alg, best):
    # 0.5 * sum of squares is PyBNF's sos; scipy's cost is the same half sum.
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-4)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-4)


@_end_to_end
def test_a_per_minute_course_with_times_printed_by_g_is_fitted(tmp_path, monkeypatch):
    """The model writes a row at every measured time; the data file spells those times with six
    significant digits. scipy's fit of the closed form at the typed times is k = 0.20147507 at
    0.00566512; at the rows' own times it is the same to nine digits, so there is one right
    answer and the parent commit reports it. At a4641f09 the configuration is refused as it
    loads."""
    load, best = _per_minute_job(tmp_path, '%g')
    assert best.x[0] == pytest.approx(0.2014750730, rel=1e-8)
    _assert_scipys_fit(_run(load, monkeypatch, 'gntr'), best)


@_end_to_end
def test_a_per_minute_course_whose_rows_are_known_only_at_run_time_is_fitted(tmp_path,
                                                                            monkeypatch):
    """The same job with ``t_end=>12*2``: an expression, so the load-time check does not judge
    it. The parent commit fits it (the same k); at a4641f09 the first evaluation raises."""
    load, best = _per_minute_job(tmp_path, '%g', t_end_text='12*2')
    _assert_scipys_fit(_run(load, monkeypatch, 'gntr'), best)


# ---------------------------------------------------------------------------
# CONTROLS for finding 1
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('data_format', ['%.12e', '%.15g', '%.7g'])
@pytest.mark.parametrize('rows_format', [None, '%.12e'], ids=['rows-computed', 'rows-from-gdat'])
@pytest.mark.parametrize('name, t_end, n_steps, measured', _FINE_GRIDS,
                         ids=[grid[0] for grid in _FINE_GRIDS])
def test_data_printed_at_the_precision_of_a_gdat_file_name_their_own_rows(
        name, t_end, n_steps, measured, rows_format, data_format):
    """The same grids with the data written at the precision BNG2.pl writes a .gdat with
    (``%.12e``), at full precision, and at seven digits; the simulated rows as computed, or as
    read back from a .gdat. Datum ``i`` names row ``i``."""
    computed = _step_rows(t_end, n_steps)
    rows = (computed if rows_format is None
            else np.array([float(rows_format % t) for t in computed]))
    for i in measured:
        assert matching_row(rows, float(data_format % computed[i])) == i


def test_a_sparse_log_dose_axis_printed_to_six_digits_names_its_own_rows():
    """Ten points per decade over six decades, ascending and descending, with a dose of 0 in
    front: each dose written ``'%g'`` names its own row."""
    doses = np.concatenate([[0.0], np.logspace(-3, 3, 61)])
    for rows in (doses, doses[::-1]):
        for i, dose in enumerate(rows):
            assert matching_row(rows, float('%g' % dose)) == i


@pytest.mark.parametrize('fraction', [0.04, 0.25, 0.5, -0.04, -0.25])
def test_a_datum_off_its_row_by_a_real_fraction_of_a_step_is_refused(fraction):
    """On the per-minute grid a datum 4 %, 25 % or 50 % of a step from a row (before or after
    it) is not on a row, wherever on the grid it is: index arithmetic says no row."""
    rows = _step_rows(24, 1440)
    step = 24 / 1440
    for i in (1, 10, 600, 610, 1000, 1439):
        assert matching_row(rows, rows[i] + fraction * step) is None
        assert matching_row(rows, rows[i]) == i


def test_zero_beside_a_tiny_first_step_and_replicated_rows():
    """``t = 0`` beside a first output step of 1e-9 (``sample_times=>[1e-9, 1, 2]``): 0 names
    row 0 and 1e-9 row 1, and half that step names none. Simulated rows repeated exactly (a
    listed sample time written twice) name the first of the pair, and do not make the gap to
    'the nearest distinct row' zero."""
    rows = np.array([0.0, 1e-9, 1.0, 2.0])
    assert [matching_row(rows, t) for t in (0.0, 1e-9, 1.0, 2.0)] == [0, 1, 2, 3]
    assert matching_row(rows, 5e-10) is None
    assert matching_row(rows, float('%.12e' % 1e-9)) == 1
    repeated = np.array([0.0, 1.0, 1.0, 2.0, 2.0, 3.0])
    assert [matching_row(repeated, t) for t in (0.0, 1.0, 2.0, 3.0)] == [0, 1, 3, 5]
    assert matching_row(repeated, float('%.12e' % (1.0 + 1e-13))) == 1
    assert matching_row(np.array([5.0]), 5.0 * (1 + 1e-9)) == 0          # a single row
    assert matching_row(np.array([5.0]), 5.5) is None


@_end_to_end
def test_a_per_minute_course_with_times_printed_to_seven_digits_is_fitted(tmp_path,
                                                                         monkeypatch):
    """The finding's job with one more digit in the time column loads, and ``gntr`` reaches
    scipy's fit of the closed form."""
    load, best = _per_minute_job(tmp_path, '%.7g')
    _assert_scipys_fit(_run(load, monkeypatch, 'gntr'), best)


# ---------------------------------------------------------------------------
# FINDING 2 (predates the branch): which row a constraint at a time reads
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('step', [1.0, 0.1])
@pytest.mark.parametrize('t0', [0.0, 100.0, 1e4, 1e5, 1e6])
def test_a_constraint_between_two_rows_reads_the_earlier_row_at_any_time_base(t0, step,
                                                                              request):
    """``_crossing_indices`` documents that a time strictly between two rows contributes the
    earlier row. Rows every ``step`` from ``t0``; a time a quarter, a half and three quarters of
    the way from row ``i`` to row ``i + 1`` must read row ``i``, whatever ``t0`` is. At a4641f09
    (and on main) the three-quarters case reads row ``i + 1`` once ``1e-5 * t0`` reaches a
    quarter of the step."""
    _known_1062(request, 1e-5 * t0 >= 0.25 * step)
    rows = t0 + step * np.arange(8)
    for i in (1, 3, 5):
        for fraction in (0.25, 0.5, 0.75):
            at = rows[i] + fraction * step
            assert rows[i] < at < rows[i + 1]
            assert list(_crossing_indices(rows, at)) == [i], (
                'at time = %r (rows %r and %r) reads row %s'
                % (at, rows[i], rows[i + 1], list(_crossing_indices(rows, at))))


@pytest.mark.parametrize('t0', [0.0, 100.0, 1e4, 1e5, 1e6])
def test_an_at_constraints_penalty_does_not_depend_on_the_time_base(t0, request):
    """``A < 0 at time = T`` with weight 1 on rows every 1 from ``t0`` where ``A`` is ten times
    (row number + 1): the static penalty is ``A`` at the row the constraint reads, so it *is*
    the row. ``T`` a quarter and three quarters of the way from row 1 to row 2 reads the earlier
    row, 1, by the documented convention: a penalty of 20, whatever ``t0`` is. At a4641f09 (and
    on main) the three-quarters case gives 30 from ``t0 = 1e5``."""
    _known_1062(request, 1e-5 * t0 >= 0.25)
    rows = t0 + np.arange(6.0)
    values = 10.0 * (np.arange(6) + 1)
    sim = {'m': {'tc': Data.from_columns(np.column_stack([rows, values]), ['time', 'A'],
                                         indvar='time')}}
    for fraction in (0.25, 0.75):
        at = AtConstraint('A', '<', 0.0, 'm', 'tc', 1.0, None, rows[1] + fraction)
        assert float(at.penalty(sim)) == pytest.approx(20.0), (
            'at time = %r the constraint reads the row holding %r'
            % (rows[1] + fraction, float(at.penalty(sim))))
    on_a_row = AtConstraint('A', '<', 0.0, 'm', 'tc', 1.0, None, rows[3])        # control
    assert float(on_a_row.penalty(sim)) == pytest.approx(40.0)


@pytest.mark.parametrize('step', [1.0, 0.1])
@pytest.mark.parametrize('t0', [0.0, 100.0, 1e4, 1e5, 1e6])
def test_a_constraint_on_a_row_reads_that_row_at_any_time_base(t0, step):
    """Control: a time that is a row's own reads that row."""
    rows = t0 + step * np.arange(8)
    for i in range(8):
        assert list(_crossing_indices(rows, rows[i])) == [i]


# ---------------------------------------------------------------------------
# FINDING 3 (predates the branch): ms fits what gntr refuses when the rows are not known at load
# ---------------------------------------------------------------------------

def _coarse_job(tmp_path, job, t_end_text):
    """Unit decay; the model writes rows at 0, 1 and 2 (``n_steps=>2``); the data are every
    0.25. Six of the nine data have no row."""
    since = 0.25 * np.arange(9)
    data = np.exp(-1.0 * since) + 0.01 * np.random.default_rng(4).standard_normal(9)
    own = least_squares(lambda k: np.exp(-k[0] * since) - data, [1.0], xtol=1e-14, ftol=1e-14,
                        gtol=1e-14)
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / 'tc.exp').write_text('#\ttime\tA_tot\n' + ''.join(
        '%.15g\t%.15g\n' % (t, y) for t, y in zip(since, data)))
    (tmp_path / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>%s,n_steps=>2,suffix=>"tc"})\n'
        'end actions\n' % t_end_text)

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (tmp_path / 'm.bngl', tmp_path / 'tc.exp'),
                     'objective = sos', 'uniform_var = k_deg 0.1 10', 'job_type = %s' % job)
    return load, own


def _verdict(load, monkeypatch, job):
    try:
        alg = _run(load, monkeypatch, job)
    except PybnfError:
        return None
    return alg.trajectory.best_fit()['k_deg'], alg.trajectory.best_score()


@_end_to_end
def test_both_fit_types_refuse_data_without_rows_when_the_rows_are_known_at_load(tmp_path,
                                                                                monkeypatch):
    """Control: with ``t_end=>2`` the configuration is refused as it loads under either fit
    type."""
    for job in ('gntr', 'ms'):
        load, _own = _coarse_job(tmp_path / job, job, '2')
        with pytest.raises(PybnfError, match='writes no row'):
            load()


@_end_to_end
def test_ms_and_gntr_give_one_verdict_when_the_rows_are_known_only_at_run_time(tmp_path,
                                                                               monkeypatch):
    """With ``t_end=>1+1`` the same model and data load. Either both fit types refuse the
    data that have no row, or both report one fit. At a4641f09 (and on main) gntr ends with
    "time=0.25 ... is not in the simulation output" and ms completes with the data's own
    optimum (k = 1.00625 at 0.00045, scipy's), having never read the action's rows. (After the
    seventeenth review ms reads each datum at its matched row, evaluating ``t_end=>1+1`` as
    the bridge does, so it refuses the data with no row as it loads.)"""
    verdicts = {}
    for job in ('gntr', 'ms'):
        load, own = _coarse_job(tmp_path / job, job, '1+1')
        verdicts[job] = _verdict(load, monkeypatch, job)
    assert own.x[0] == pytest.approx(1.00625, rel=1e-4)
    if verdicts['gntr'] is None or verdicts['ms'] is None:
        assert verdicts['gntr'] is None and verdicts['ms'] is None, (
            'gntr %r, ms %r (None = refused); scipy on the data\'s own times: k = %.6g at %.6g'
            % (verdicts['gntr'], verdicts['ms'], own.x[0], own.cost))
    else:
        assert verdicts['ms'] == pytest.approx(verdicts['gntr'], rel=1e-3)


# ---------------------------------------------------------------------------
# CONTROL: the snap's ulp floor below 0 and across a power of two
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('start', ['-33554433.2', '-1000000000', '-2.4', '-1.2',
                                   '33554430.8', '67108863.1', '4294967295.3',
                                   '123456789.123'])
def test_a_snapped_knot_is_the_measurement_on_negative_and_binade_straddling_bases(start):
    """Measurements every ``step`` from ``start`` (decimal text, as a data file spells them),
    cut into 2 to 8 equal spans. Horizons below 0 (where the ulp floor has to read the larger
    magnitude, not the larger value) and horizons that cross a power of two (33554432,
    67108864, 4294967296: the ulp doubles inside them). In exact arithmetic knot ``j`` of ``m``
    is ``start + (j/m) span``; where that is a measurement time the grid's knot is that
    measurement's float, and every datum is owned by the segment exact arithmetic gives it."""
    checked = 0
    for step in ('0.1', '0.2', '0.3', '0.05', '0.7', '13'):
        for intervals in (12, 24, 30):
            exact = [Fraction(start) + Fraction(step) * i for i in range(intervals + 1)]
            times = np.array([float(t) for t in exact])
            assert len(set(times)) == len(times)
            span = exact[-1] - exact[0]
            for m in range(2, 9):
                grid = SegmentGrid(times, m, start=float(times[0]))
                knots = [exact[0] + span * Fraction(j, m) for j in range(1, m)]
                if not all(knot in exact for knot in knots):
                    continue           # a knot off the measurements may sit a rounding away
                assert list(grid.knot_times) == [float(knot) for knot in knots]
                owner = [min(sum(1 for knot in knots if knot <= t), m - 1) for t in exact]
                assert list(grid.segment_of) == owner
                checked += 1
    assert checked >= 20
