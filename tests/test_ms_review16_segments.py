"""Sixteenth independent review of the multiple-shooting batch (``fix/ms-batch`` at fb078433).

Written by a reviewer that did not write the branch. Every number a test compares against is
index arithmetic, exact decimal or rational arithmetic, a closed form evaluated with numpy, or
scipy's ``least_squares`` on that closed form; none is PyBNF's own earlier output.

The newest commit (fb078433) reverts a4641f09's row-spacing cap: ``objective.matching_row`` is
again the nearest simulated row within numpy's relative tolerance. What this file pins, and how
each test stands at fb078433:

Finding (fails) -- predates the branch, in the class the branch set out to close (#912)
---------------------------------------------------------------------------------------
A time course with a steady-state datum (``time = inf``) is a valid fit for every other fit
type: the objective scores that datum against the last simulated row (``_sim_row_for``,
ADR-0086), and ``gntr`` reaches scipy's fit of the closed form (control below). Multiple
shooting cannot run it: the horizon it cuts is the largest measurement time, which is ``inf``.
It does refuse, so no wrong number is reported, but

* only once the run starts, so under ``refine = 1, refine_method = ms`` the whole search runs
  first and the refiner then ends the run (the cost ``check_loaded_config`` exists to avoid);
* with a message that does not name the cause: "Multiple shooting cannot cut experiment 'tc'
  into 4 segments by equal time: the knots it places are not strictly increasing inside its
  (0, inf) horizon", with the hint to lower ``ms_segments`` -- and with ``ms_segments = 1`` it
  is "certified no fit ... UsageError: sample_times must all be finite, got inf";
* after a numpy ``RuntimeWarning: invalid value encountered in subtract`` from the knot snap.

* ``test_ms_refuses_a_steady_state_datum_as_the_configuration_loads`` -- ``job_type = ms`` and
  ``job_type = de`` with ``refine_method = ms``. **Fails**: both configurations load.
* ``test_a_refine_by_ms_does_not_run_the_search_before_refusing_a_steady_state_datum`` -- the
  ``de`` search runs to its end before the refusal. **Fails**.

The same gap, second case: an experiment whose only measurement is at the run's start (a
baseline that pins a fitted initial amount), beside an ordinary time course. ``gntr`` fits it.
ms drops its ladder to the one-segment rung, the ordinary unsegmented problem, and then
refuses that: "A multiple-shooting segment grid needs a positive horizon; experiment 'base'
spans [0, 0]". The message names the cause; the refusal again comes only when the run (or the
refiner, after the search) builds its grid.

* ``test_ms_refuses_an_experiment_measured_only_at_its_start_as_the_configuration_loads`` --
  ``job_type = ms`` and ``refine_method = ms``. **Fails**: both configurations load.

Controls (pass)
---------------
* ``test_gntr_fits_an_experiment_measured_only_at_its_start`` and
  ``test_ms_never_reports_a_fit_for_an_experiment_measured_only_at_its_start``.
* ``test_gntr_scores_a_steady_state_datum_against_the_last_row`` -- the same job under
  ``gntr`` reaches scipy's fit with the ``inf`` datum read at ``t_end``.
* ``test_ms_never_reports_a_fit_for_a_steady_state_datum`` -- whatever the segment count or
  placement, ms ends with an error and no trajectory entry: nothing wrong is reported.
* ``test_the_row_match_accepts_exactly_what_the_first_close_row_rule_accepted`` -- 40,000
  random row sets and targets (ascending, descending, negative, repeated rows, NaN rows, 0,
  infinite targets): a datum is refused exactly when main's rule (the first row within
  ``np.isclose(..., atol=0)``) refused it, and an accepted datum names the row exact rational
  arithmetic says is nearest (the first of equally near ones).
* ``test_the_load_time_check_refuses_exactly_what_the_tolerance_refuses`` -- end to end on a
  per-minute grid: a time 5e-6 of itself off its row loads, one 2e-5 off is refused, and the
  refusal prints the time with all its digits.
* ``test_pointwise_likelihoods_read_each_datums_own_row_on_a_late_time_base`` --
  ``evaluate_pointwise`` (LOO/WAIC) through the same match, against numpy's normal density.
* ``test_a_narrow_dose_scan_scores_each_dose_at_its_own_row`` -- end to end, a dose axis whose
  11 points are all within 1e-5 of one another (1000 to 1000.01, the same descending, and
  -1000.01 to -1000), on bngsim and on BNG2.pl, whose .scan file prints the dose with nine
  digits. The score reported at the best fit is the closed form's at those parameters with
  each dose on its own row; scored against the first close row (main) it is 300 times larger.
* ``test_ms_fits_a_per_minute_course_with_times_printed_by_g`` -- round 15's six-digit job
  under ``ms`` (round 15 ran it under ``gntr``): scipy's fit at the typed times.
"""

from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf.data import Data
from pybnf.objective import ChiSquareObjective, matching_row
from pybnf import config
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.pset import PSet

from . import recovery_harness as H
from .test_ms_review13_segments import _end_to_end, _load
from .test_ms_review15_segments import _assert_scipys_fit, _per_minute_job, _run


# ---------------------------------------------------------------------------
# FINDING: a steady-state datum under multiple shooting
# ---------------------------------------------------------------------------

def _plateau(k, t):
    """``A' = 1 - k A`` from ``A = 0``: ``(1 - exp(-k t)) / k``."""
    return (1.0 - np.exp(-k * np.asarray(t, dtype=float))) / k


def _steady_state_job(tmp_path, *lines):
    """Synthesis at 1 and decay at ``k_deg`` over [0, 4] with a row every 0.5, measured at each
    row at k = 0.7 with a little noise, and one more datum at ``time = inf`` that is 0.3 above
    the curve at ``t_end`` (so the row it is scored against shows in the fit). Returns the
    loader and scipy's fit of the closed form with the ``inf`` datum read at ``t_end = 4``."""
    finite = 0.5 * np.arange(9)
    data = _plateau(0.7, finite) + 0.01 * np.random.default_rng(3).standard_normal(9)
    at_infinity = float(_plateau(0.7, 4.0)) + 0.3
    times, values = np.append(finite, 4.0), np.append(data, at_infinity)
    best = least_squares(lambda k: _plateau(k[0], times) - values, [0.5], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / 'tc.exp').write_text(
        '#\ttime\tA_tot\n' + ''.join('%.15g\t%.15g\n' % (t, y) for t, y in zip(finite, data))
        + 'inf\t%.15g\n' % at_infinity)
    (tmp_path / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  k_syn  1.0\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  0 -> A()  k_syn\n  A() -> 0  k_deg\nend reaction rules\n'
        'end model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})\n'
        'end actions\n')

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (tmp_path / 'm.bngl', tmp_path / 'tc.exp'),
                     'objective = sos', 'uniform_var = k_deg 0.1 10', *lines)
    return load, best


_REFINE_BY_MS = ('job_type = de', 'population_size = 6', 'max_iterations = 3',
                 'random_seed = 1', 'refine = 1', 'refine_method = ms')


@_end_to_end
def test_gntr_scores_a_steady_state_datum_against_the_last_row(tmp_path, monkeypatch):
    """Control: the job is a valid fit. ``gntr`` reads the ``inf`` datum at the last row
    (t = 4) and reaches scipy's fit of the closed form, k = 0.66235 at a half sum of squares
    of 0.037689."""
    load, best = _steady_state_job(tmp_path, 'job_type = gntr')
    assert best.x[0] == pytest.approx(0.66235, rel=1e-4)
    _assert_scipys_fit(_run(load, monkeypatch, 'gntr'), best)


@_end_to_end
@pytest.mark.parametrize('lines', [('job_type = ms',), _REFINE_BY_MS],
                         ids=['job_type-ms', 'refine_method-ms'])
def test_ms_refuses_a_steady_state_datum_as_the_configuration_loads(tmp_path, lines):
    """Multiple shooting cannot cut a horizon that ends at ``inf``, and it knows that from the
    data's time column alone. The refusal belongs with the others ``check_loaded_config``
    makes as the configuration loads, and should name the datum. At fb078433 both
    configurations load; the refusal comes when the run (or, after the whole search, the
    refiner) builds its segment grid, and reads "cannot cut experiment 'tc' into 4 segments by
    equal time: the knots it places are not strictly increasing inside its (0, inf) horizon"."""
    load, _best = _steady_state_job(tmp_path, *lines)
    with pytest.raises(PybnfError, match='(?i)inf|steady'):
        load()


@_end_to_end
def test_a_refine_by_ms_does_not_run_the_search_before_refusing_a_steady_state_datum(
        tmp_path, monkeypatch):
    """``refine_method = ms`` after a ``de`` search. The refiner cannot run this fit, so the
    search must not be spent before the user hears it. At fb078433 the configuration loads,
    the algorithm is built, ``de`` runs every generation and enters its results in the
    trajectory, and only then does the refiner raise."""
    load, _best = _steady_state_job(tmp_path, *_REFINE_BY_MS)
    searched = []
    try:
        conf = load()
        H.require_bng2pl()
        H.install(monkeypatch)
        alg = H.build(conf, 'de')
        H.drive(alg)
        searched.append(float(alg.trajectory.best_score()))
        H.refine(alg, conf)
    except PybnfError:
        pass
    else:
        pytest.fail('the refiner ran a fit with a datum at time = inf')
    assert not searched, (
        'the de search ran to its end (best score %.6g) before refine_method = ms refused the '
        'datum at time = inf' % searched[0])


@_end_to_end
@pytest.mark.parametrize('lines', [(), ('ms_segments = 1',), ('ms_segments = 2',),
                                   ('ms_knot_placement = equal_observations',),
                                   ('ms_knots = 1.25 2.75',)],
                         ids=['default', 'one-segment', 'two-segments', 'equal-observations',
                              'explicit-knots'])
def test_ms_never_reports_a_fit_for_a_steady_state_datum(tmp_path, monkeypatch, lines):
    """Control: whatever the ladder, ms ends with an error for this job; it never completes
    with a number."""
    load, _best = _steady_state_job(tmp_path, 'job_type = ms', *lines)
    with pytest.raises(PybnfError):
        with np.errstate(invalid='ignore'):
            _run(load, monkeypatch, 'ms')


# ---------------------------------------------------------------------------
# FINDING, second case: an experiment measured only at its start time
# ---------------------------------------------------------------------------

def _baseline_job(tmp_path, *lines):
    """``A' = -k_deg A`` from ``A0``, both fitted. One experiment is the decay measured every
    0.5 to t = 4; a second, of the same model from the same start, is one measurement of ``A``
    at t = 0 (a baseline). The data are exact at A0 = 2, k_deg = 0.7, so that point scores 0."""
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / 'tc.exp').write_text('#\ttime\tA_tot\n' + ''.join(
        '%.15g\t%.15g\n' % (t, 2.0 * np.exp(-0.7 * t)) for t in 0.5 * np.arange(9)))
    (tmp_path / 'base.exp').write_text('#\ttime\tA_tot\n0\t2.0\n')
    (tmp_path / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})\n'
        '  resetConcentrations()\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"base"})\n'
        'end actions\n')

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s, %s' % (tmp_path / 'm.bngl', tmp_path / 'tc.exp',
                                              tmp_path / 'base.exp'),
                     'objective = sos', 'uniform_var = k_deg 0.1 10', 'uniform_var = A0 0.5 5',
                     *lines)
    return load


@_end_to_end
def test_gntr_fits_an_experiment_measured_only_at_its_start(tmp_path, monkeypatch):
    """Control: the job is a valid fit, and ``gntr`` reaches the point the data were made at."""
    alg = _run(_baseline_job(tmp_path, 'job_type = gntr'), monkeypatch, 'gntr')
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(0.7, rel=1e-5)
    assert alg.trajectory.best_fit()['A0'] == pytest.approx(2.0, rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.0, abs=1e-10)


@_end_to_end
@pytest.mark.parametrize('lines', [('job_type = ms',), _REFINE_BY_MS],
                         ids=['job_type-ms', 'refine_method-ms'])
def test_ms_refuses_an_experiment_measured_only_at_its_start_as_the_configuration_loads(
        tmp_path, lines):
    """Multiple shooting has no horizon to cut for the baseline experiment (its one datum is at
    the run's start), which the data's time column and the action's ``t_start`` say as the
    configuration loads. At fb078433 both configurations load. The run then drops the ladder
    to its last rung ("Segment count(s) 4, 2 exceed the shortest experiment's measurement
    count"), which is the ordinary unsegmented problem, and refuses that too: "A
    multiple-shooting segment grid needs a positive horizon; experiment 'base' spans [0, 0]".
    Under ``refine_method = ms`` that is after the search."""
    load = _baseline_job(tmp_path, *lines)
    with pytest.raises(PybnfError, match='base'):
        load()


@_end_to_end
def test_ms_never_reports_a_fit_for_an_experiment_measured_only_at_its_start(tmp_path,
                                                                            monkeypatch):
    """Control: the run ends with an error naming the experiment, not with a number."""
    with pytest.raises(PybnfError, match="positive horizon; experiment 'base'"):
        _run(_baseline_job(tmp_path, 'job_type = ms'), monkeypatch, 'ms')


# ---------------------------------------------------------------------------
# CONTROL: the revert restores main's acceptance, and takes the nearest row
# ---------------------------------------------------------------------------

def _first_close_row(values, target):
    """Main's rule (objective.py before the branch), written out: the first row within numpy's
    relative tolerance, ``None`` when there is none."""
    close = np.isclose(values, target, atol=0.)
    row = int(np.argmax(close))
    if row == 0 and not close[0]:
        return None
    return row


def _nearest_rows_exactly(values, target, candidates):
    """Of ``candidates``, the rows nearest ``target`` in exact rational arithmetic."""
    distance = {i: abs(Fraction(float(values[i])) - Fraction(float(target))) for i in candidates}
    least = min(distance.values())
    return [i for i in candidates if distance[i] == least]


def test_the_row_match_accepts_exactly_what_the_first_close_row_rule_accepted():
    """A datum is refused by ``matching_row`` exactly when main's first-close-row rule refused
    it, so the revert leaves which data are accepted as main has it. An accepted datum names a
    row within the tolerance that no row is nearer than, and of equally near rows the first."""
    rng = np.random.default_rng(16)
    accepted = differs = 0
    for _ in range(40000):
        base = 10.0 ** rng.uniform(-3, 7) * rng.choice([-1.0, 1.0])
        step = abs(base) * 10.0 ** rng.uniform(-9, -1)
        rows = base + step * np.arange(rng.integers(1, 12)) * rng.choice([-1.0, 1.0])
        kind = rng.integers(0, 6)
        if kind == 0:
            rows = np.repeat(rows, 2)                          # each row written twice
        elif kind == 1:
            rows = np.concatenate([[0.0], rows])               # a 0 in front
        elif kind == 2:
            rows = np.concatenate([[np.nan], rows, [np.nan]])  # rows with no time
        own = int(rng.integers(0, len(rows)))
        target = rows[own]
        how = rng.integers(0, 5)
        if how == 0 and np.isfinite(target):
            target = float('%g' % target)                      # written to six digits
        elif how == 1 and np.isfinite(target):
            target = target * (1.0 + rng.uniform(-3e-5, 3e-5))  # around the tolerance's edge
        elif how == 2 and np.isfinite(target):
            target = target + step * rng.uniform(-1.5, 1.5)     # anywhere between rows
        elif how == 3:
            target = float(rng.choice([0.0, np.inf, -np.inf, np.nan]))
        found = matching_row(rows, target)
        first = _first_close_row(rows, target)
        assert (found is None) == (first is None), (rows, target, found, first)
        if found is None:
            continue
        accepted += 1
        assert isinstance(found, int)
        if not np.isfinite(target):
            continue
        assert abs(rows[found] - target) <= 1e-5 * abs(target) * (1 + 1e-12)
        close = [i for i in range(len(rows))
                 if np.isfinite(rows[i]) and abs(rows[i] - target) <= 1e-5 * abs(target)]
        nearest = _nearest_rows_exactly(rows, target, close)
        assert found == nearest[0], (rows, target, found, nearest)
        differs += found != first
    assert accepted > 10000 and differs > 500      # the generator reaches both branches


@_end_to_end
@pytest.mark.parametrize('relative_offset, loads', [(0.0, True), (5e-6, True), (-5e-6, True),
                                                     (2e-5, False), (-2e-5, False)])
def test_the_load_time_check_refuses_exactly_what_the_tolerance_refuses(tmp_path,
                                                                       relative_offset, loads):
    """A per-minute grid over 24 hours (rows every 1/60). The datum taken at 10 h 10 min is
    written ``relative_offset`` of its own time away from its row, the other 144 on their rows.
    Half the tolerance off, the configuration loads; twice the tolerance off (2e-4 h, 1.2 % of
    a step, with no other row within 98 % of a step) it is refused, and the message prints the
    time with every digit it was read with. The tolerance is main's: 1e-5 of the datum."""
    rows = [Fraction(24 * i, 1440) for i in range(1441)]
    typed = float(rows[610]) * (1.0 + relative_offset)
    off = abs(Fraction(typed) - rows[610])
    assert (off <= Fraction(1, 100000) * abs(Fraction(typed))) == loads      # exact arithmetic
    assert all(abs(Fraction(typed) - row) > Fraction(1, 100) for i, row in enumerate(rows)
               if i != 610)
    tmp_path = Path(tmp_path)
    measured = list(range(0, 1441, 10))
    (tmp_path / 'tc.exp').write_text('#\ttime\tA_tot\n' + ''.join(
        '%.17g\t%.15g\n' % (typed if i == 610 else float(rows[i]), np.exp(-0.2 * float(rows[i])))
        for i in measured))
    (tmp_path / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>24,n_steps=>1440,suffix=>"tc"})\n'
        'end actions\n')

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (tmp_path / 'm.bngl', tmp_path / 'tc.exp'),
                     'objective = sos', 'uniform_var = k_deg 0.01 10', 'job_type = de')
    if loads:
        load()
        return
    with pytest.raises(PybnfError, match='writes no row') as refusal:
        load()
    assert '%.15g' % typed in refusal.value.args[0]


@pytest.mark.parametrize('t0', [0.0, 1e4, 1e5, 2e7])
def test_pointwise_likelihoods_read_each_datums_own_row_on_a_late_time_base(t0):
    """``evaluate_pointwise`` (what LOO/WAIC consume) goes through the same row match. With a
    per-point standard deviation each value is the normal log-density of the datum about the
    simulation at its own row: ``-((y - s)/sd)^2 / 2 - log(sd) - log(2 pi)/2``. Scored against
    the row before (main, from 1e4 on a 0.1 grid) every value is that of a different row."""
    n = 13
    times = t0 + 0.1 * np.arange(n)
    simulated = np.exp(-3.0 * (times - t0))
    measured = simulated + 0.01 * np.cos(np.arange(n))
    sd = 0.02 + 0.01 * np.arange(n)
    sim = Data.from_columns(np.column_stack([times, simulated]), ['time', 'A'], indvar='time')
    exp = Data.from_columns(np.column_stack([times, measured, sd]), ['time', 'A', 'A_SD'],
                            indvar='time')
    result = ChiSquareObjective().evaluate_pointwise({'m': {'tc': sim}}, {'m': {'tc': exp}},
                                                     PSet([]))
    assert result is not None
    ids, values = result
    assert len(ids) == n
    expected = (-0.5 * ((measured - simulated) / sd) ** 2 - np.log(sd)
                - 0.5 * np.log(2.0 * np.pi))
    assert np.asarray(values, dtype=float) == pytest.approx(expected, rel=1e-12, abs=1e-12)


# ---------------------------------------------------------------------------
# CONTROL: a narrow dose scan, end to end, on both backends
# ---------------------------------------------------------------------------

#: (name, first dose, last dose, the dose the rate vanishes at): ``A' = -k (dose - zero) A``.
_NARROW_SCANS = [('ascending', '1000', '1000.01', '999.99'),
                 ('descending', '1000.01', '1000', '999.99'),
                 ('negative', '-1000.01', '-1000', '-1000.02')]


@_end_to_end
@pytest.mark.parametrize('backend', ['bngsim', 'bionetgen'])
@pytest.mark.parametrize('name, first, last, zero', _NARROW_SCANS,
                         ids=[scan[0] for scan in _NARROW_SCANS])
def test_a_narrow_dose_scan_scores_each_dose_at_its_own_row(tmp_path, monkeypatch, backend,
                                                            name, first, last, zero):
    """``A' = -k_deg (dose - zero) A`` from ``A = 1`` to t = 1, scanned over 11 doses a
    thousandth apart at a magnitude of 1000, so every dose is within numpy's relative tolerance
    of every other: ``A(1) = exp(-k_deg (dose - zero))``, from ``exp(-1)`` to ``exp(-2)`` at
    k_deg = 100. BNG2.pl writes the dose axis with nine significant digits (``%16.8e``), which
    resolves the doses. Whatever point the short ``de`` search ends at, the score it reports
    there is the closed form's sum of squares with each datum on its own dose (to the
    integrator's tolerance); with every datum on the first close row it is hundreds of times
    larger."""
    first, last, zero = Decimal(first), Decimal(last), Decimal(zero)
    doses = [first + (last - first) * i / 10 for i in range(11)]
    assert len(set(doses)) == 11
    assert all(abs(a - b) <= Decimal('1e-5') * abs(b) for a in doses for b in doses)
    exponent = np.array([float(dose - zero) for dose in doses])
    data = np.exp(-100.0 * exponent) + 0.01 * np.random.default_rng(5).standard_normal(11)
    (tmp_path / 'scan.exp').write_text('#\tdose\tA_tot\n' + ''.join(
        '%s\t%.15g\n' % (dose, y) for dose, y in zip(doses, data)))
    (tmp_path / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  dose  %s\n  k_deg  50\n'
        '  keff  k_deg*(dose-(%s))\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  1\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  keff\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  parameter_scan({parameter=>"dose",par_min=>%s,par_max=>%s,n_scan_pts=>11,'
        'method=>"ode",t_end=>1,n_steps=>1,suffix=>"scan"})\n'
        'end actions\n' % (first, zero, first, last))
    # Not _load: BNG2.pl's runs are real jobs in folders, which need a wall time above 0.
    lines = ['edition = 2', 'bngl_backend = %s' % backend,
             'model = %s : %s' % (tmp_path / 'm.bngl', tmp_path / 'scan.exp'),
             'objective = sos', 'uniform_var = k_deg 50 200', 'job_type = de',
             'population_size = 6', 'max_iterations = 4', 'random_seed = 3',
             'output_dir = %s' % (tmp_path / 'out'), 'verbosity = 0', 'delete_old_files = 1',
             'wall_time_sim = %d' % (120 if backend == 'bionetgen' else 0),
             'parallel_count = 1']
    conf = config.Configuration(ploop([line + '\n' for line in lines]))
    H.require_bng2pl()
    H.install(monkeypatch, real_run_job=(backend == 'bionetgen'))
    alg = H.build(conf, 'de')
    H.drive(alg)
    k = alg.trajectory.best_fit()['k_deg']
    own_rows = 0.5 * float(np.sum((np.exp(-k * exponent) - data) ** 2))
    first_row = 0.5 * float(np.sum((np.exp(-k * exponent[0]) - data) ** 2))
    assert first_row > 50 * own_rows                 # the two readings are far apart here
    assert alg.trajectory.best_score() == pytest.approx(own_rows, rel=1e-3)


# ---------------------------------------------------------------------------
# CONTROL: round 15's six-digit job under ms
# ---------------------------------------------------------------------------

@_end_to_end
def test_ms_fits_a_per_minute_course_with_times_printed_by_g(tmp_path, monkeypatch):
    """Round 15 ran this job under ``gntr``. Under ``ms`` each segment is simulated at the
    typed times and its trace also holds the knots, some a few millionths from a datum
    (24 * 1/4 = 6 is a datum; with the default ladder the knots are data, so the six-digit
    data beside them are matched within each segment's own rows). The fit is scipy's fit of
    ``exp(-k t)`` at the typed times."""
    load, best = _per_minute_job(tmp_path, '%g', job='ms')
    _assert_scipys_fit(_run(load, monkeypatch, 'ms'), best)
