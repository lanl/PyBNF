"""Seventeenth independent review of the multiple-shooting batch (``fix/ms-batch`` at 74be99fd).

Written by a reviewer that did not write the branch. Every number a test compares against is
exact rational arithmetic, a plain comparison of the typed numbers, a closed form evaluated
with numpy, or scipy's ``least_squares`` on that closed form; none is PyBNF's own earlier output.

The newest commit (74be99fd) builds the one-segment grid of every experiment as the
configuration loads, from the data's times and the run's start. No job it refuses at load was
one a rung could have run (the controls below), so the commit itself is clean. What the review
found is in the start it is handed, which the branch introduced when it fixed #911 (a ``.net``
action's ``t_start`` is where segment 0 starts; on main it was 0 whatever the action said, and
ms silently fitted a different model).

Finding 1 (fails) -- from the branch (#911's fix); 74be99fd moves it from the run to the load
---------------------------------------------------------------------------------------------
A time course whose first measurement is at the run's start, typed to fewer digits than
``t_start`` evaluates to, so the typed time is a rounding error *below* the start:
``t_start=>1/3`` with a file that says ``0.333333``; ``t_start=>0.1*3`` (0.30000000000000004)
with ``0.3``; ``t_start=>1234.5612`` with ``1234.56`` (a file written with ``%g``). Every other
fit type scores the datum against the first simulated row (``objective.matching_row``, which
fb078433 restored for exactly such files), and ``gntr`` reaches scipy's fit (controls). ms
refuses the configuration: "Experiment 'tc' has measurement times outside its own [0.3, 4.3]
horizon" -- printed with ``%g``, so the message shows the datum inside the horizon it is said
to be outside.

* ``test_a_first_datum_a_rounding_error_from_the_start_is_cut_like_one_on_it[*-below-*]`` -- the
  grid alone, no simulator. **Fails**.
* ``test_ms_fits_a_course_whose_first_datum_is_typed_at_t_start[third|product|digits]`` -- end
  to end. **Fails**: refused as the configuration loads.

Finding 2 (fails) -- from the branch (#911's fix); not changed by 74be99fd
--------------------------------------------------------------------------
The same datum a rounding error *above* the start: ``t_start=>0.3`` with a time column that
says ``0.30000000000000004`` (``repr(0.1 * 3)``, as Python or pandas writes a computed time).
The configuration loads. Segment 0 of every rung then has to integrate from 0.3 to a first
output one unit in the last place later, which CVODE refuses ("tout too close to t0",
CV_TOO_CLOSE) at every point: no rung can be evaluated, and the run ends "certified no fit".
Under ``refine = 1, refine_method = ms`` the whole search runs first. This is the defect
``KNOT_SNAP`` closed for a knot beside a measurement (ac8e30bc), left open for the start.

* ``test_a_first_datum_a_rounding_error_from_the_start_is_cut_like_one_on_it[*-above-one-ulp]`` -- the
  grid alone: segment 0's output grid holds two times 5.6e-17 apart. **Fails**.
* ``test_ms_fits_a_course_whose_first_datum_is_typed_at_t_start[ulp-above]`` -- **Fails**:
  "certified no fit".
* ``test_a_refine_by_ms_is_not_lost_to_a_first_datum_a_rounding_error_after_the_start`` --
  **Fails**: the ``de`` search runs to its end, then the refiner refuses.

After the review: ms now reads each datum at the row the objective scores it against
(``multiple_shooting._at_matched_rows``), so a first datum the objective reads at the start is
at the start exactly, and both findings' tests pass. The grid-only test now goes through that
matching (it says so), and the console test's steady-state case, which ms now fits, was
replaced by a datum with no row.

Controls (pass)
---------------
* ``test_a_first_datum_a_rounding_error_from_the_start_is_cut_like_one_on_it[*-on-it|*-apart]``.
* ``test_gntr_fits_a_course_whose_first_datum_is_typed_at_t_start`` -- all four spellings.
* ``test_ms_fits_a_course_whose_first_datum_is_typed_at_t_start[full-digits]`` -- the time
  typed with 17 digits is the start exactly, and ms reaches scipy's fit.
* ``test_the_load_time_grid_refuses_exactly_a_course_with_no_finite_span_after_its_start`` --
  4,000 random time columns and starts on an exact binary lattice: the load-time check
  refuses exactly when a time is not finite, a time is before the start, or the last time is
  not after it, and whenever it refuses, every segment count refuses too.
* ``test_ms_under_a_condition_reaches_scipys_fit`` -- two edition-2 experiments, one under a
  ``condition:``, pass the load-time grid and reach scipy's joint fit.
* ``test_ms_fits_a_course_whose_rows_after_the_start_hold_no_value`` -- a course whose rows
  after t = 0 are all NaN is not "measured only at its start" to the grid; ms loads it and
  reports the one datum as the fitted initial amount.
* ``test_ms_on_sbml_with_a_late_first_datum_reaches_scipys_fit`` -- the SBML start is 0.
* ``test_the_load_time_refusals_reach_the_console_with_their_hints`` -- ``pybnf -c`` on a
  steady-state datum, under ``job_type = ms`` and ``refine_method = ms``, and on an
  experiment measured only at its start: exit status 1, the message and its hint on stdout.
"""

import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

import pybnf
from pybnf.algorithms.optimizers.multiple_shooting import _at_matched_rows, _check_grid
from pybnf.data import Data
from pybnf.printing import PybnfError
from pybnf.shooting.grid import SegmentGrid

from . import recovery_harness as H
from .test_ms_review13_segments import _end_to_end, _load
from .test_ms_review15_segments import _assert_scipys_fit, _run

_DECAY = (
    'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
    'begin molecule types\n  A()\nend molecule types\n'
    'begin seed species\n  A()  A0\nend seed species\n'
    'begin observables\n  Molecules A_tot A()\nend observables\n'
    'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n')


def _exp(path, typed, values, column='A_tot'):
    """A data file whose time column is exactly the text in ``typed``."""
    Path(path).write_text('#\ttime\t%s\n' % column + ''.join(
        '%s\t%s\n' % (t, y if isinstance(y, str) else '%.15g' % y)
        for t, y in zip(typed, values)))
    return str(path)


# ---------------------------------------------------------------------------
# CONTROL: what the load-time grid refuses, on an exact lattice
# ---------------------------------------------------------------------------

def test_the_load_time_grid_refuses_exactly_a_course_with_no_finite_span_after_its_start():
    """Times and starts are multiples of 1/8, so every comparison below is exact. The check
    74be99fd runs as the configuration loads must refuse exactly the courses with a time that
    is not finite, a time before the start, or a last time not after the start; and a course
    it refuses must be one no segment count can cut, so nothing that could have run is lost."""
    rng = np.random.default_rng(17)
    refused = 0
    for _case in range(4000):
        n = int(rng.integers(1, 7))
        times = rng.integers(-8, 41, size=n) / 8.0
        start = float(rng.integers(-8, 41)) / 8.0
        roll = rng.random()
        if roll < 0.1:
            times[int(rng.integers(n))] = rng.choice([np.inf, -np.inf, np.nan])
        elif roll < 0.4:
            start = float(np.min(times))                     # measured from the start
        elif roll < 0.5:
            times[:] = start                                 # measured only at the start
        expected = bool(not np.all(np.isfinite(times)) or np.min(times) < start
                        or not np.max(times) > start)
        data = Data.from_columns(np.column_stack([times, np.ones(n)]), ['time', 'A_tot'])
        try:
            _check_grid(data, 'tc', start, ())
            got = False
        except PybnfError:
            got = True
        assert got == expected, (times, start)
        if got:
            refused += 1
            for m in (1, 2, 4):
                for placement in ('equal_time', 'equal_observations'):
                    with pytest.raises(PybnfError):
                        with np.errstate(invalid='ignore'):
                            SegmentGrid(times, m, label='tc', start=start, placement=placement)
    assert 1000 < refused < 3500


# ---------------------------------------------------------------------------
# FINDINGS 1 and 2, on the grid alone
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('start, first', [
    (0.1 * 3, 0.3), (1 / 3, float('0.333333')), (1234.5612, float('1234.56')),
    (0.3, 0.1 * 3),
    (0.3, 0.3), (0.3, 0.8)],
    ids=['below-one-ulp', 'below-six-digits', 'below-percent-g', 'above-one-ulp', 'on-it',
         'apart'])
@pytest.mark.parametrize('m', [1, 2, 4])
def test_a_first_datum_a_rounding_error_from_the_start_is_cut_like_one_on_it(start, first, m):
    """A first measurement that names the run's start time. The objective reads it at the
    first simulated row when it is within numpy's relative tolerance of that row
    (``matching_row``); in exact arithmetic each pair here is (or, for ``apart``, is clearly
    not). The grid must take such a datum as segment 0's, and segment 0's output grid must
    not hold two times a rounding error apart, which no integrator can step between -- the
    author's own criterion for a knot beside a measurement
    (``test_no_segment_starts_a_rounding_error_before_its_first_output``).

    At 74be99fd a datum below the start is refused as "outside its own horizon", and one a
    unit in the last place above it leaves segment 0 an output 5.6e-17 after its start."""
    gap = abs(Fraction(first) - Fraction(start))
    names_the_start = gap <= Fraction(1, 100000) * abs(Fraction(start))    # numpy's rtol
    assert names_the_start == (first != 0.8)
    typed = np.array([first] + [start + 0.5 * i for i in range(1, 9)])
    # Adapted after the review: the fit now puts each datum at the row the objective scores it
    # against before it builds a grid (multiple_shooting._at_matched_rows), so the grid is
    # handed that time, not the typed one. The rows are t_start and its steps of 0.5.
    rows = np.array([start + 0.5 * i for i in range(9)])
    matched = _at_matched_rows(Data.from_columns(np.column_stack([typed, np.ones(9)]),
                                                 ['time', 'A_tot']), rows, None, 'tc')
    times = np.asarray(matched.data, dtype=float)[:, 0]
    assert (times[0] == start) == names_the_start
    span = float(times[-1]) - start
    grid = SegmentGrid(times, m, label='tc', start=start)
    assert grid.segment_of[0] == 0
    pts, rows = grid.sample_times(0)
    assert 0 in rows
    assert np.min(np.diff(pts)) > 1e-6 * span, (
        "segment 0's output grid %r holds two times %.3g apart" % (pts, np.min(np.diff(pts))))


# ---------------------------------------------------------------------------
# FINDINGS 1 and 2, end to end
# ---------------------------------------------------------------------------

#: name -> (t_start as the action spells it, t_end, the start it evaluates to, how the first
#: time is typed in the data file)
_STARTS = {
    'third': ('1/3', '1/3+4', 1 / 3, '0.333333'),
    'product': ('0.1*3', '0.1*3+4', 0.1 * 3, '0.3'),
    'digits': ('1234.5612', '1238.5612', 1234.5612, '1234.56'),
    'ulp-above': ('0.3', '4.3', 0.3, repr(0.1 * 3)),
    'full-digits': ('1/3', '1/3+4', 1 / 3, '%.17g' % (1 / 3)),
}


def _start_job(tmp_path, name, *lines):
    """``A' = -k A`` from ``A = 1`` at ``t_start``, a row every 0.5 for 4 time units, measured
    at every row at k = 0.7 with a little noise. The first time is typed as ``_STARTS`` says,
    the rest with 15 digits. Returns the loader and scipy's fit of ``exp(-k (t - t_start))`` at
    the rows' own times, where the objective's row match reads every datum."""
    t_start, t_end, start, first = _STARTS[name]
    rows = start + 0.5 * np.arange(9)
    assert np.isclose(float(first), start, atol=0.)            # it names the first row
    data = np.exp(-0.7 * (rows - start)) + 0.01 * np.random.default_rng(5).standard_normal(9)
    best = least_squares(lambda k: np.exp(-k[0] * (rows - start)) - data, [0.5], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    tmp_path = Path(tmp_path)
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / 'm.bngl').write_text(
        _DECAY + 'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>%s,t_end=>%s,n_steps=>8,suffix=>"tc"})\n'
        'end actions\n' % (t_start, t_end))
    _exp(tmp_path / 'tc.exp', [first] + ['%.15g' % t for t in rows[1:]], data)

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (tmp_path / 'm.bngl', tmp_path / 'tc.exp'),
                     'objective = sos', 'uniform_var = k_deg 0.1 10', *lines)
    return load, best


@_end_to_end
@pytest.mark.parametrize('name', sorted(_STARTS))
def test_gntr_fits_a_course_whose_first_datum_is_typed_at_t_start(tmp_path, monkeypatch, name):
    """Control: each job is a valid fit. ``gntr`` reads the first datum at the first row and
    reaches scipy's fit, k = 0.70014 at a half sum of squares of 0.00027099."""
    load, best = _start_job(tmp_path, name, 'job_type = gntr')
    assert best.x[0] == pytest.approx(0.7001417, rel=1e-6)
    _assert_scipys_fit(_run(load, monkeypatch, 'gntr'), best)


@_end_to_end
@pytest.mark.parametrize('name', sorted(_STARTS))
def test_ms_fits_a_course_whose_first_datum_is_typed_at_t_start(tmp_path, monkeypatch, name):
    """The same jobs under ``job_type = ms``. At 74be99fd only ``full-digits`` is fitted.
    ``third``, ``product`` and ``digits`` are refused as the configuration loads ("measurement
    times outside its own [0.3, 4.3] horizon"; at fb078433, when the run built its grids).
    ``ulp-above`` loads, and every rung then fails in CVODE (CV_TOO_CLOSE at t = 0.3), so the
    run ends "certified no fit". On main ms ran all five from t = 0 and reported a wrong fit
    (#911), so the refusals are the branch's, not a regression of something that worked."""
    load, best = _start_job(tmp_path, name, 'job_type = ms')
    _assert_scipys_fit(_run(load, monkeypatch, 'ms'), best)


@_end_to_end
def test_a_refine_by_ms_is_not_lost_to_a_first_datum_a_rounding_error_after_the_start(
        tmp_path, monkeypatch):
    """``refine_method = ms`` after a ``de`` search, on the ``ulp-above`` job. Whatever ms does
    with the job, the search must not be spent before the user hears it cannot be refined: a
    refusal belongs at load (#912), and otherwise the refiner should polish the fit. At
    74be99fd the configuration loads, ``de`` runs every generation, and the refiner then ends
    the run with "refine_method = ms certified no fit"."""
    load, best = _start_job(tmp_path, 'ulp-above', 'job_type = de', 'population_size = 6',
                            'max_iterations = 3', 'random_seed = 1', 'refine = 1',
                            'refine_method = ms')
    try:
        conf = load()
    except PybnfError:
        return                                   # refused before anything ran: acceptable
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, 'de')
    H.drive(alg)
    searched = float(alg.trajectory.best_score())
    try:
        H.refine(alg, conf)
    except PybnfError as exc:
        pytest.fail('the de search ran to its end (best score %.6g) before refine_method = ms '
                    'ended the run: %s' % (searched, exc.message[:160]))
    _assert_scipys_fit(alg, best)


# ---------------------------------------------------------------------------
# CONTROLS: jobs the load-time grid must let through
# ---------------------------------------------------------------------------

def _model_only(tmp_path):
    path = Path(tmp_path) / 'm.bngl'
    path.write_text(_DECAY)
    return path


@_end_to_end
def test_ms_under_a_condition_reaches_scipys_fit(tmp_path, monkeypatch):
    """Two edition-2 experiments of one model, ``hi`` under a condition that doubles the
    initial amount: ``exp(-k t)`` and ``2 exp(-k t)``. Both pass the load-time grid under
    their own names, and ms reaches scipy's joint fit of the two closed forms."""
    times = 0.5 * np.arange(9)
    noise = 0.01 * np.random.default_rng(11).standard_normal(9)
    one, two = np.exp(-0.7 * times) + noise, 2.0 * np.exp(-0.7 * times) - noise
    best = least_squares(
        lambda k: np.concatenate([np.exp(-k[0] * times) - one,
                                  2.0 * np.exp(-k[0] * times) - two]),
        [0.5], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    typed = ['%.15g' % t for t in times]

    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model: %s' % _model_only(tmp_path), 'objective = sos',
                     'uniform_var = k_deg 0.1 10', 'job_type = ms',
                     'condition: hiA, perturbations: A0 = 2',
                     'experiment: tc, data: %s' % _exp(Path(tmp_path) / 'tc.exp', typed, one),
                     'experiment: hi, condition: hiA, data: %s'
                     % _exp(Path(tmp_path) / 'hi.exp', typed, two))
    _assert_scipys_fit(_run(load, monkeypatch, 'ms'), best)


@_end_to_end
def test_ms_fits_a_course_whose_rows_after_the_start_hold_no_value(tmp_path, monkeypatch):
    """Rows at t = 0, 1 and 2, with a value only at t = 0. The time column spans [0, 2], so
    the grid is not empty and the job must load; the one datum pins the fitted initial amount,
    whose best value is the datum itself, 1.7, at a sum of squares of 0."""
    def load():
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model: %s' % _model_only(tmp_path), 'objective = sos',
                     'uniform_var = A0 0.1 10', 'job_type = ms',
                     'experiment: tc, data: %s' % _exp(
                         Path(tmp_path) / 'tc.exp', ['0', '1', '2'], ['1.7', 'nan', 'nan']))
    alg = _run(load, monkeypatch, 'ms')
    assert alg.trajectory.best_fit()['A0'] == pytest.approx(1.7, rel=1e-6)
    assert alg.trajectory.best_score() < 1e-12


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


@_end_to_end
@pytest.mark.bngsim_sbml
def test_ms_on_sbml_with_a_late_first_datum_reaches_scipys_fit(tmp_path, monkeypatch):
    """An SBML course first measured at t = 1. The load-time grid starts it at 0, as the run
    does, so the unmeasured [0, 1] is part of the horizon and nothing is refused; ms reaches
    scipy's fit of ``exp(-k t)`` at the measured times."""
    times = 0.5 * np.arange(2, 9)
    data = np.exp(-0.7 * times) + 0.01 * np.random.default_rng(11).standard_normal(7)
    best = least_squares(lambda k: np.exp(-k[0] * times) - data, [0.5], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    (Path(tmp_path) / 'dec.xml').write_text(_SBML_DECAY)

    def load():
        return _load(tmp_path, 'edition = 2', 'sbml_backend = bngsim',
                     'model: %s' % (Path(tmp_path) / 'dec.xml'), 'objective = sos',
                     'uniform_var = k_deg 0.1 10', 'job_type = ms',
                     'experiment: tc, data: %s' % _exp(
                         Path(tmp_path) / 'tc.exp', ['%.15g' % t for t in times], data))
    _assert_scipys_fit(_run(load, monkeypatch, 'ms'), best)


# ---------------------------------------------------------------------------
# CONTROL: the load-time refusals on the console
# ---------------------------------------------------------------------------

_SYNTHESIS = (
    'begin model\nbegin parameters\n  k_syn  1.0\n  k_deg  0.5\nend parameters\n'
    'begin molecule types\n  A()\nend molecule types\n'
    'begin seed species\n  A()  0\nend seed species\n'
    'begin observables\n  Molecules A_tot A()\nend observables\n'
    'begin reaction rules\n  0 -> A()  k_syn\n  A() -> 0  k_deg\nend reaction rules\n'
    'end model\n'
    'begin actions\n  generate_network({overwrite=>1})\n'
    '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})\n'
    '  resetConcentrations()\n'
    '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"base"})\n'
    'end actions\n')
_COURSE = '#\ttime\tA_tot\n0\t0\n0.5\t0.42\n1\t0.72\n2\t1.07\n4\t1.34\n'


@_end_to_end
@pytest.mark.parametrize('job', [('job_type = ms',),
                                 ('job_type = de', 'refine = 1', 'refine_method = ms')],
                         ids=['job_type-ms', 'refine_method-ms'])
@pytest.mark.parametrize('case', ['no-row', 'start-only'])
def test_the_load_time_refusals_reach_the_console_with_their_hints(tmp_path, job, case):
    """``pybnf -c`` on jobs ms refuses as they load. The run must end with exit status 1 before
    anything is simulated, and the console (not only the log) must carry the message, which
    names the experiment and what is wrong with its times, and the hint.

    Adapted after the review: ms now reads a steady-state datum at the last row, as every fit
    type does, so the steady-state case is no longer refused. In its place, a datum no row of
    the action matches, with the action's ``t_end`` an expression so that only ms's own
    load-time check, which reads it, can see the rows."""
    H.require_bng2pl()
    tmp_path = Path(tmp_path)
    (tmp_path / 'm.bngl').write_text(_SYNTHESIS)
    if case == 'no-row':
        (tmp_path / 'm.bngl').write_text(_SYNTHESIS.replace(
            't_end=>4,n_steps=>8,suffix=>"tc"', 't_end=>2+2,n_steps=>8,suffix=>"tc"'))
        (tmp_path / 'tc.exp').write_text(_COURSE + '0.25\t0.2\n')
        data, named, hinted = ('tc.exp', r'Its data has time = 0\.25, which no row matches',
                               'Give the action an output time there')
    else:
        (tmp_path / 'tc.exp').write_text(_COURSE)
        (tmp_path / 'base.exp').write_text('#\ttime\tA_tot\n0\t0.1\n')
        data, named, hinted = ('tc.exp, base.exp', r"experiment 'base' spans \[0, 0\]",
                               'measured only at its start time')
    (tmp_path / 'j.conf').write_text('\n'.join([
        'edition = 2', 'bngl_backend = bngsim', 'model = m.bngl : %s' % data, 'objective = sos',
        'uniform_var = k_deg 0.1 10', 'population_size = 4', 'max_iterations = 3',
        'output_dir = out', 'verbosity = 1', 'parallel_count = 1', *job]) + '\n')
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join(
        [str(Path(pybnf.__file__).resolve().parent.parent)]
        + [p for p in env.get('PYTHONPATH', '').split(os.pathsep) if p])
    done = subprocess.run([sys.executable, '-m', 'pybnf', '-c', 'j.conf', '-o'], cwd=tmp_path,
                          env=env, capture_output=True, text=True, timeout=300)
    assert done.returncode == 1, done.stdout[-2000:]
    import re
    assert re.search(named, done.stdout), done.stdout[-2000:]
    assert hinted in done.stdout, done.stdout[-2000:]
    assert 'Fitting complete' not in done.stdout
    assert not (tmp_path / 'out' / 'Simulations').exists() or not any(
        (tmp_path / 'out' / 'Simulations').iterdir())
