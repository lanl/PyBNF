"""Eighteenth independent review of the multiple-shooting batch (``fix/ms-batch`` at cf358872).

Written by a reviewer that did not write the branch. Every number a test compares against is
exact decimal or rational arithmetic, index arithmetic on a row grid, the time column of a real
simulation on the ordinary bngsim path (a different code path from the one under test), a
closed form evaluated with numpy, or scipy's ``least_squares`` on that closed form; none is
PyBNF's own earlier output.

The newest commit (cf358872) puts each datum at the time of the row the objective scores it
against (``multiple_shooting._at_matched_rows``) before any grid is built, so that how a data
file writes a time no longer decides whether ms can fit a job ``gntr`` fits. On a step grid
(``n_steps`` / ``n_output_steps``) that holds, and so does the steady-state datum it now fits
(the controls below). It does not hold on a ``sample_times`` grid.

Finding 1 (fails) -- from the branch (#911's fix); cf358872's fix does not reach it
-----------------------------------------------------------------------------------
A scored ``.net`` action whose grid is its ``sample_times`` and whose ``t_start`` does not
survive 15 significant digits: ``t_start=>1/3``, ``t_start=>0.1*3``, a literal
``t_start=>0.30000000000000004``, ``t_start=>8/9``. The ordinary bridge starts such a run at
``t_start`` as BNG2.pl hands it to run_network, with 15 significant digits
(``grid.sample_time_rows``: ``bng2pl_time``), and that is the first row every other fit type
reads. ms starts segment 0 at ``_net_start_time``, the unrounded value. The two differ by a
rounding error, which is round 17's pair of findings again, on the one grid form the fix's
own row test (``t_start=>0`` with ``sample_times``) does not exercise:

* the first row *below* ms's start (1/3, 0.1*3, the literal): a datum at the start, however it
  is typed, is matched to that row and then refused as the configuration loads --
  "Experiment 'tc' has measurement times outside its own [0.333333333333333,
  4.33333333333333] horizon" (``%.15g`` prints the start as the row it is said to exclude);
* the first row *above* it (8/9, by 1.1e-16): the configuration loads, segment 0 has an output
  a unit in the last place after its start, CVODE refuses it at every point (CV_TOO_CLOSE) and
  the run ends "certified no fit"; under ``refine_method = ms`` the whole search runs first.

``gntr`` reaches scipy's fit on all of them (controls).

Adapted by the author when fixing it: segment 0 now starts at the action's first row, which
ms takes from ``_net_start_and_rows`` (the start and the rows together) in the run and at load.
The two unit tests below ask that function for the start in place of ``_net_start_time``,
which is still the action's ``t_start`` as read. Nothing else in this file was changed.

Which commit: the start is #911's fix. The first face was refused at 74be99fd too (round 17's
finding 1, which cf358872 set out to close). The second is new with cf358872 when the datum
is typed short: at 74be99fd ms read ``0.888889`` at the typed time, 1.1e-7 after its start,
and reported a fit (k = 0.716392, run from that commit's tree); it now reads it at the first
row, 1.1e-16 after its start, and reports none.

* ``test_segment_0_starts_on_the_first_row_of_a_sample_times_grid[third|product|literal|
  eight-ninths|two-thirds]`` -- no simulator: the rows, the start, and the grid the load-time
  check builds. **Fail** (5). ``two-thirds`` has the rounding error too (segment 0's first
  output is 3.3e-16 after its start); end to end it is fitted, because that gap happens to be
  above the two units in the last place CVODE refuses.
* ``test_ms_fits_a_sample_times_course_measured_at_its_start[third|product|literal|
  eight-ninths]`` -- end to end. **Fail** (4): three refused at load, one "certified no fit".
* ``test_a_refine_by_ms_is_not_lost_to_a_sample_times_start_a_rounding_error_early`` --
  **Fails**: the ``de`` search runs to its end, then the refiner ends the run.

Finding 2 (fails; a refusal that names the wrong cause, not a wrong fit) -- from cf358872
-----------------------------------------------------------------------------------------
An action naming an option the bridge does not read (``max_sim_steps``) gets no row mapping
at load, so that "the 'requires bngsim' refusal is still the one the user sees" (the commit
message). It is, unless the data need the mapping: with a steady-state datum the user is told
"it has a measurement at time = inf, and every segment ends at a finite time" (the hint that
said what a steady state is was removed by the same commit, since ms now fits one), and with
a first datum typed short of ``t_start=>1/3``, "measurement times outside its own
[0.333333333333333, 4.33333] horizon". Neither is why the job cannot run: the same job with
its data on the rows is refused for the backend, and ``gntr`` is refused for the backend with
either data file.

* ``test_an_unread_grid_option_is_refused_for_the_backend_whatever_the_data[*-steady-state|
  *-typed-short]`` -- **Fail** (4: under ``bngl_backend`` ``auto`` and ``bngsim``).
  ``[*-on-the-rows]`` pass (control).

Controls (pass)
---------------
* ``test_ms_reads_its_rows_where_the_bridge_writes_them_bit_for_bit`` -- sixteen action forms
  (``sample_times`` with and without ``t_end``, a ``t_end`` below and on a listed time, a
  ``t_start`` among, between and before the listed times, unsorted and repeated times,
  ``n_output_steps`` beside ``sample_times``, no step count, expressions, a late base, a
  negative start): ``_net_rows`` is the time column of a real ordinary simulation, bit for
  bit, with the row count index arithmetic gives.
* ``test_segment_0_starts_on_the_first_row_of_a_sample_times_grid[short|digits]``,
  ``test_segment_0_starts_on_the_first_row_of_a_step_grid`` (the same starts on ``n_steps``)
  and ``test_ms_fits_a_sample_times_course_measured_at_its_start[short|digits|two-thirds]``.
* ``test_gntr_fits_a_sample_times_course_measured_at_its_start`` -- all seven spellings.
* ``test_ms_fits_a_sample_times_course_not_measured_at_its_start`` -- the 8/9 job without the
  datum at the start reaches scipy's fit.
* ``test_ms_reads_a_steady_state_datum_at_the_last_row`` -- seven jobs (with and without a
  datum at ``t_end``, the steady state first in the file, replicate steady states, explicit
  ``ms_knots`` past the last finite datum, ``equal_observations``, a ``sample_times`` grid
  whose ``t_end`` is below its last listed time, a late ``t_start``): ms and ``gntr`` both
  reach scipy's fit of the closed form with the steady-state datum read at the last row.
* ``test_ms_fits_data_typed_onto_one_row_and_out_of_order`` -- two typed times that name one
  row, and a file whose rows are not in time order.
* ``test_ms_scores_the_last_of_two_actions_that_write_one_suffix`` -- the kept output's rows.
* ``test_ms_and_gntr_give_one_verdict_at_the_edge_of_the_row_tolerance`` -- exact rational
  arithmetic says which typed times name the row at t = 4; both fit types load exactly those.
* ``test_ms_on_an_sbml_step_grid_reaches_scipys_fit`` -- a legacy SBML ``time_course`` whose
  ``step`` does not divide its span (rows at 0, 10/3, 20/3, 10), data typed with six digits,
  and one with a steady-state datum.
"""

import os
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf.algorithms.optimizers.multiple_shooting import (
    MultipleShootingAlgorithm as MS, _at_matched_rows, _check_grid, _net_rows,
    _net_start_and_rows, _net_start_time)
from pybnf.bngsim_model.parsing import _parse_simulate_action
from pybnf.data import Data
from pybnf.printing import PybnfError
from pybnf.shooting.grid import SegmentGrid

from . import recovery_harness as H
from .test_ms_review13_segments import _end_to_end, _load
from .test_ms_review15_segments import _assert_scipys_fit

_DECAY = (
    'begin model\nbegin parameters\n  A0  1.0\n  k_deg  0.5\nend parameters\n'
    'begin molecule types\n  A()\nend molecule types\n'
    'begin seed species\n  A()  A0\nend seed species\n'
    'begin observables\n  Molecules A_tot A()\nend observables\n'
    'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n')

_SYNTHESIS = (
    'begin model\nbegin parameters\n  k_syn  1.0\n  k_deg  0.5\nend parameters\n'
    'begin molecule types\n  A()\nend molecule types\n'
    'begin seed species\n  A()  0\nend seed species\n'
    'begin observables\n  Molecules A_tot A()\nend observables\n'
    'begin reaction rules\n  0 -> A()  k_syn\n  A() -> 0  k_deg\nend reaction rules\n'
    'end model\n')

_SIMULATE = '  simulate({method=>"ode",%s,suffix=>"tc"})\n'


def _model(tmp_path, actions, body=_DECAY):
    """``body`` with an actions block: ``actions`` is the options of one scored ``simulate``,
    or whole action lines."""
    if 'simulate(' not in actions:
        actions = _SIMULATE % actions
    path = Path(tmp_path) / 'm.bngl'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body + 'begin actions\n  generate_network({overwrite=>1})\n' + actions
                    + 'end actions\n')
    return path


def _exp(path, typed, values, column='A_tot'):
    """A data file whose time column is exactly the text in ``typed``."""
    Path(path).write_text('#\ttime\t%s\n' % column + ''.join(
        '%s\t%.15g\n' % (t, y) for t, y in zip(typed, values)))
    return str(path)


def _job(tmp_path, actions, typed, read_at, closed_form, *lines, body=_DECAY, rate=0.7):
    """A fit of ``k_deg`` to data typed at ``typed`` and generated, with a little noise, from
    ``closed_form(t, k)`` at ``read_at``: the times the objective's row match reads each datum
    at. Returns the loader and scipy's fit of the closed form at those times."""
    read_at = np.asarray(read_at, dtype=float)
    data = closed_form(read_at, rate) + 0.01 * np.random.default_rng(3).standard_normal(
        read_at.size)
    best = least_squares(lambda k: closed_form(read_at, k[0]) - data, [0.5], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    model = _model(tmp_path, actions, body)
    exp = _exp(Path(tmp_path) / 'tc.exp', typed, data)

    def load(*more):
        return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, exp), 'objective = sos',
                     'uniform_var = k_deg 0.1 10', *lines, *more)
    return load, best


def _fit(load, monkeypatch, job, *more):
    """The finished fit, or a failure that says where the job was refused."""
    try:
        conf = load('job_type = %s' % job, *more)
    except PybnfError as exc:
        pytest.fail('refused as the configuration loads: %s' % exc.message[:240])
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, job)
    try:
        H.drive(alg)
    except PybnfError as exc:
        pytest.fail('the run ended without a fit: %s' % exc.message[:400])
    return alg


# ---------------------------------------------------------------------------
# CONTROL: the rows ms reads are the rows the ordinary path writes, bit for bit
# ---------------------------------------------------------------------------

#: (the scored action's options, the number of rows index arithmetic gives)
_ACTIONS = [
    ('t_end=>4', 2),                                            # one step by default
    ('t_start=>1,t_end=>4', 2),
    ('t_end=>10,n_steps=>3', 4),
    ('t_start=>0.1,t_end=>0.7,n_steps=>6', 7),
    ('t_start=>1e4,t_end=>1e4+10,n_steps=>100', 101),
    ('t_start=>-1,t_end=>3,n_steps=>4', 5),
    ('t_end=>4,n_steps=>2*4', 9),
    ('t_end=>4,n_output_steps=>8,sample_times=>[1,2,3]', 9),    # the step count wins
    ('t_end=>4,sample_times=>[0.5,1,2.25,3]', 6),               # 0, the four, t_end
    ('sample_times=>[0.5,1,2.25,3]', 5),                        # 0, then the four
    ('t_start=>0.7,sample_times=>[0.5,1,2.25,3]', 4),           # 0.5 is before the start
    ('t_start=>1,sample_times=>[0.5,1,2.25,3]', 3),             # 1 is the start
    ('t_end=>2,sample_times=>[0.5,1,2.25,3]', 4),               # 0, 0.5, 1, t_end
    ('t_end=>2.25,sample_times=>[0.5,1,2.25,3]', 4),
    ('sample_times=>[3,1,2.25,0.5]', 5),                        # sorted
    ('t_start=>1/3,sample_times=>[1/3,2/3,1,4/3]', 4),
]


@pytest.mark.bngsim
@pytest.mark.parametrize('action, count', _ACTIONS, ids=[a for a, _n in _ACTIONS])
def test_ms_reads_its_rows_where_the_bridge_writes_them_bit_for_bit(tmp_path, action, count):
    """``_net_rows`` against the time column of a real simulation of the same action on the
    ordinary bngsim ``.net`` path, which is what every other fit type scores. The matching is
    by relative tolerance, so a row count that differed, or a row off by more than rounding,
    would send a datum to a different row under ms than under ``gntr``."""
    H.require_bng2pl()
    model_path = _model(tmp_path, action)
    exp = _exp(Path(tmp_path) / 'tc.exp', ['inf'], [0.1])
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'objective = sos',
                 'uniform_var = k_deg 0.1 10', 'job_type = de', 'population_size = 4',
                 'model = %s : %s' % (model_path, exp))
    alg = H.build(conf, 'de')
    model = alg.model_list[0]
    sim_params, _mutant = MS._resolve_net_action(None, model, 'tc')
    rows = _net_rows(model, sim_params, _net_start_time(model, sim_params, 'tc'))
    folder = Path(tmp_path) / 'sim'
    folder.mkdir()
    home = os.getcwd()
    try:
        written = model.copy_with_param_set(alg.random_pset()).execute(str(folder), 'x', 0)['tc']
    finally:
        os.chdir(home)
    times = np.asarray(written['time'], dtype=float)
    assert len(times) == count
    assert rows.tolist() == times.tolist()


# ---------------------------------------------------------------------------
# FINDING 1, without a simulator
# ---------------------------------------------------------------------------

#: name -> (t_start as the action spells it, the value it evaluates to, how the first datum is
#: typed, whether the value survives 15 significant digits)
_STARTS = {
    'third': ('1/3', 1 / 3, '0.333333', False),
    'product': ('0.1*3', 0.1 * 3, '0.3', False),
    'literal': ('0.30000000000000004', 0.1 * 3, '0.3', False),
    'eight-ninths': ('8/9', 8 / 9, '0.888889', False),
    'two-thirds': ('2/3', 2 / 3, '0.666667', False),
    'short': ('0.3', 0.3, '0.3', True),
    'digits': ('1234.5612', 1234.5612, '1234.56', True),
}
_OFFSETS = (0.5, 1.0, 2.0, 4.0)


def _to_15_digits(value):
    """``value`` rounded to 15 significant digits in exact decimal arithmetic: the time BNG2.pl
    hands run_network, where a ``sample_times`` run starts and writes its first row."""
    getcontext().prec = 15
    return float(+Decimal(value))


def _sample_times_action(name):
    spelled, _value, _typed, _exact = _STARTS[name]
    return 't_start=>%s,sample_times=>[%s]' % (
        spelled, ','.join('%s+%r' % (spelled, d) for d in _OFFSETS))


@pytest.mark.parametrize('name', sorted(_STARTS))
def test_segment_0_starts_on_the_first_row_of_a_sample_times_grid(name):
    """The rows of a ``sample_times`` action start at ``t_start`` to 15 significant digits
    (exact decimal arithmetic below; the bit-for-bit control above checks it against a real
    run for ``t_start=>1/3``). A datum at that row must be segment 0's, read at its start,
    and segment 0's output grid must not hold two times a rounding error apart, which no
    integrator steps between -- the criterion round 17 applied to a step grid.

    At cf358872 the start ms uses is the unrounded ``t_start``. Where that is above the first
    row (1/3, 0.1*3, the 17-digit literal) the datum is refused as outside the horizon; where
    it is below (8/9, 2/3) segment 0 has an output a rounding error after its start."""
    spelled, value, typed, exact = _STARTS[name]
    first_row = _to_15_digits(value)
    assert (first_row == value) == exact
    assert np.isclose(first_row, float(typed), atol=0.)             # the datum names that row
    sim_params = _parse_simulate_action(
        'simulate({method=>"ode",%s,suffix=>"tc"})' % _sample_times_action(name))
    start, rows = _net_start_and_rows(None, sim_params, 'tc')
    assert rows[0] == first_row
    assert start == first_row
    typed_times = np.array([float(typed)] + [float('%.6g' % (value + d)) for d in _OFFSETS])
    data = Data.from_columns(np.column_stack([typed_times, np.ones(5)]), ['time', 'A_tot'])
    try:
        _check_grid(data, 'tc', start, (), rows=rows, model=None, suffix='tc')
    except PybnfError as exc:
        pytest.fail('a datum on the first row is refused: %s' % exc.message)
    times = np.asarray(_at_matched_rows(data, rows, None, 'tc').data, dtype=float)[:, 0]
    pts, _rows = SegmentGrid(times, 1, label='tc', start=start).sample_times(0)
    span = float(times[-1]) - start
    assert np.min(np.diff(pts)) > 1e-6 * span, (
        "segment 0's output grid %r holds two times %.3g apart" % (pts, np.min(np.diff(pts))))


@pytest.mark.parametrize('t_start, t_end', [('1/3', '1/3+4'), ('0.1*3', '4.3'), ('8/9', '8/9+4')],
                         ids=['step-grid-third', 'step-grid-product', 'step-grid-eight-ninths'])
def test_segment_0_starts_on_the_first_row_of_a_step_grid(t_start, t_end):
    """Control: on a step grid the first row is ``t_start`` unrounded, on the bridge and in
    ``_net_rows`` alike, so the same starts are cut cleanly."""
    sim_params = _parse_simulate_action(
        'simulate({method=>"ode",t_start=>%s,t_end=>%s,n_steps=>8,suffix=>"tc"})'
        % (t_start, t_end))
    start, rows = _net_start_and_rows(None, sim_params, 'tc')
    assert rows[0] == start == float(Fraction(*map(int, t_start.split('/')))
                                     if '/' in t_start else 0.1 * 3)
    data = Data.from_columns(np.column_stack([[float('%.6g' % t) for t in rows], np.ones(9)]),
                             ['time', 'A_tot'])
    _check_grid(data, 'tc', start, (), rows=rows, model=None, suffix='tc')
    times = np.asarray(_at_matched_rows(data, rows, None, 'tc').data, dtype=float)[:, 0]
    assert times.tolist() == rows.tolist()


# ---------------------------------------------------------------------------
# FINDING 1, end to end
# ---------------------------------------------------------------------------

def _start_job(tmp_path, name, with_start=True):
    """``A' = -k A`` from ``A = 1`` at ``t_start``, written at ``t_start`` and 0.5, 1, 2 and 4
    after it by ``sample_times``, measured at every row (or every row after the first), each
    time typed with six significant digits."""
    _spelled, value, typed, _exact = _STARTS[name]
    first_row = _to_15_digits(value)
    rows = np.array([first_row] + [_to_15_digits(value + d) for d in _OFFSETS])
    typed_times = [typed] + ['%.6g' % t for t in rows[1:]]
    if not with_start:
        rows, typed_times = rows[1:], typed_times[1:]
    return _job(tmp_path, _sample_times_action(name), typed_times, rows,
                lambda t, k: np.exp(-k * (t - first_row)))


@_end_to_end
@pytest.mark.parametrize('name', sorted(_STARTS))
def test_gntr_fits_a_sample_times_course_measured_at_its_start(tmp_path, monkeypatch, name):
    """Control: each job is a valid fit, which ``gntr`` reads at the action's rows."""
    load, best = _start_job(tmp_path, name)
    _assert_scipys_fit(_fit(load, monkeypatch, 'gntr'), best)


@_end_to_end
@pytest.mark.parametrize('name', sorted(_STARTS))
def test_ms_fits_a_sample_times_course_measured_at_its_start(tmp_path, monkeypatch, name):
    """The same jobs under ``job_type = ms``. At cf358872 ``third``, ``product`` and
    ``literal`` are refused as the configuration loads ("measurement times outside its own
    [0.3, 4.3] horizon"), and ``eight-ninths`` ends "certified no fit" (CV_TOO_CLOSE at
    t = 0.888889). ``two-thirds`` has the same rounding error after its start, 3.3e-16, which
    happens to be above CVODE's two units in the last place; ``short`` and ``digits`` have
    none."""
    load, best = _start_job(tmp_path, name)
    _assert_scipys_fit(_fit(load, monkeypatch, 'ms'), best)


@_end_to_end
def test_ms_fits_a_sample_times_course_not_measured_at_its_start(tmp_path, monkeypatch):
    """Control: the ``eight-ninths`` job without the datum at the start. Segment 0 then starts
    1.1e-16 before the ordinary run does and has no output there, and ms reaches scipy's
    fit."""
    load, best = _start_job(tmp_path, 'eight-ninths', with_start=False)
    _assert_scipys_fit(_fit(load, monkeypatch, 'ms'), best)


@_end_to_end
def test_a_refine_by_ms_is_not_lost_to_a_sample_times_start_a_rounding_error_early(
        tmp_path, monkeypatch):
    """``refine_method = ms`` after a ``de`` search, on the ``eight-ninths`` job. Whatever ms
    does with the job, the search must not be spent before the user hears it cannot be
    refined. At cf358872 the configuration loads, ``de`` runs every generation, and the
    refiner then ends the run with "refine_method = ms certified no fit"."""
    load, best = _start_job(tmp_path, 'eight-ninths')
    try:
        conf = load('job_type = de', 'population_size = 6', 'max_iterations = 3',
                    'random_seed = 1', 'refine = 1', 'refine_method = ms')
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
# FINDING 2: the refusal of an action the bridge does not run
# ---------------------------------------------------------------------------

@pytest.mark.bngsim
@pytest.mark.parametrize('action, typed', [
    ('t_end=>4,n_steps=>8,max_sim_steps=>100000', ['0.5', '1', '4']),
    ('t_end=>4,n_steps=>8,max_sim_steps=>100000', ['0.5', '1', 'inf']),
    ('t_start=>1/3,t_end=>1/3+4,n_steps=>4,max_sim_steps=>100000',
     ['0.333333', '1.33333', '4.33333']),
], ids=['on-the-rows', 'steady-state', 'typed-short'])
@pytest.mark.parametrize('backend', [(), ('bngl_backend = bngsim',)], ids=['auto', 'bngsim'])
def test_an_unread_grid_option_is_refused_for_the_backend_whatever_the_data(
        tmp_path, action, typed, backend):
    """``max_sim_steps`` is an option the bngsim bridge does not read, so the action is not run
    on it and no gradient fit can score it: ``gntr`` is refused for the backend with every data
    file here (checked first), and so is ms when its data are on the rows. The data do not
    change why the job cannot run, so they must not change the reason given. At cf358872 a
    steady-state datum is refused as "a measurement at time = inf, and every segment ends at a
    finite time", and a first datum typed with six digits as "outside its own
    [0.333333333333333, 4.33333] horizon": both are things ms fits when the option is
    removed."""
    H.require_bng2pl()
    model = _model(tmp_path, action)
    exp = _exp(Path(tmp_path) / 'tc.exp', typed, [0.5] * len(typed))
    common = ('edition = 2', *backend, 'objective = sos', 'uniform_var = k_deg 0.1 10',
              'model = %s : %s' % (model, exp))

    def refusal(job):
        try:
            conf = _load(tmp_path, *common, 'job_type = %s' % job)
            H.build(conf, job)
        except PybnfError as exc:
            return exc.message
        pytest.fail('job_type = %s accepted an action the bridge does not run' % job)

    assert 'bngsim' in refusal('gntr')
    said = refusal('ms')
    assert 'bngsim' in said, said


# ---------------------------------------------------------------------------
# CONTROLS: a steady-state datum under ms
# ---------------------------------------------------------------------------

def _synthesis(t, k):
    return (1.0 - np.exp(-k * t)) / k


#: name -> (action options, the time column as typed, the row each datum is read at, the
#: start, extra configuration lines for ms)
_STEADY = {
    'beside-t_end': ('t_end=>4,n_steps=>8', ['0.5', '1', '2', '4', 'inf'], [0.5, 1, 2, 4, 4],
                     0.0, ()),
    'alone-at-the-end': ('t_end=>4,n_steps=>8', ['0.5', '1', '2', 'inf'], [0.5, 1, 2, 4], 0.0, ()),
    'first-in-the-file': ('t_end=>4,n_steps=>8', ['inf', '0.5', '1', '2'], [4, 0.5, 1, 2],
                          0.0, ()),
    'replicates': ('t_end=>4,n_steps=>8', ['1', 'inf', 'inf', 'inf'], [1, 4, 4, 4], 0.0, ()),
    'knots-past-the-data': ('t_end=>4,n_steps=>8', ['0.5', '1', '2', 'inf'], [0.5, 1, 2, 4],
                            0.0, ('ms_knots = 1.5 3',)),
    'equal-observations': ('t_end=>4,n_steps=>8', ['0.5', '1', '2', '3', 'inf'],
                           [0.5, 1, 2, 3, 4], 0.0,
                           ('ms_knot_placement = equal_observations',)),
    't_end-below-a-sample': ('t_end=>2.5,sample_times=>[0.5,1,2,3]', ['0.5', '1', '2', 'inf'],
                             [0.5, 1, 2, 2.5], 0.0, ()),
    'late-start': ('t_start=>1,t_end=>5,n_steps=>8', ['1.5', '2', '3', 'inf'], [1.5, 2, 3, 5],
                   1.0, ()),
}


@_end_to_end
@pytest.mark.parametrize('job', ['gntr', 'ms'])
@pytest.mark.parametrize('name', sorted(_STEADY))
def test_ms_reads_a_steady_state_datum_at_the_last_row(tmp_path, monkeypatch, name, job):
    """``A' = 1 - k A`` from 0: ``(1 - exp(-k (t - t_start))) / k``. A datum at ``time = inf``
    is scored against the last simulated row (ADR-0086), which index arithmetic puts at the
    action's ``t_end`` (or, on a ``sample_times`` grid with a ``t_end`` below its last listed
    time, at that ``t_end``). scipy fits the closed form with that datum at that time; ms,
    which cf358872 lets fit such a job, and ``gntr`` must both report it."""
    action, typed, read_at, start, ms_lines = _STEADY[name]
    load, best = _job(tmp_path, action, typed, read_at,
                      lambda t, k: _synthesis(t - start, k), body=_SYNTHESIS)
    alg = _fit(load, monkeypatch, job, *(ms_lines if job == 'ms' else ()))
    _assert_scipys_fit(alg, best)


# ---------------------------------------------------------------------------
# CONTROLS: what else the matching touches
# ---------------------------------------------------------------------------

@_end_to_end
@pytest.mark.parametrize('typed, read_at', [
    (['0.5', '1', '1.000001', '2', '4'], [0.5, 1, 1, 2, 4]),
    (['2', '0.5', '4', '1', '3'], [2, 0.5, 4, 1, 3]),
], ids=['two-typed-times-one-row', 'out-of-order'])
def test_ms_fits_data_typed_onto_one_row_and_out_of_order(tmp_path, monkeypatch, typed, read_at):
    """Two typed times within the tolerance of one row become two measurements at that row,
    and a file whose rows are not in time order keeps each value with its own time."""
    load, best = _job(tmp_path, 't_end=>4,n_steps=>8', typed, read_at,
                      lambda t, k: np.exp(-k * t))
    _assert_scipys_fit(_fit(load, monkeypatch, 'ms'), best)


@_end_to_end
@pytest.mark.parametrize('job', ['gntr', 'ms'])
def test_ms_scores_the_last_of_two_actions_that_write_one_suffix(tmp_path, monkeypatch, job):
    """Two ``simulate`` lines write ``tc``, with a reset between them; the output kept is the
    second's, whose rows are 0, 2, 4, 6, 8. Data at 6 and 8 have a row only there."""
    actions = (_SIMULATE % 't_end=>4,n_steps=>8' + '  resetConcentrations()\n'
               + _SIMULATE % 't_end=>8,n_steps=>4')
    load, best = _job(tmp_path, actions, ['2', '4', '6', '8'], [2, 4, 6, 8],
                      lambda t, k: np.exp(-k * t), rate=0.3)
    _assert_scipys_fit(_fit(load, monkeypatch, job), best)


@pytest.mark.parametrize('typed', ['4.00003999', '4.00004', '4.0000400001', '4.00005',
                                   '3.99996', '3.99995', '4'])
def test_ms_and_gntr_give_one_verdict_at_the_edge_of_the_row_tolerance(tmp_path, typed):
    """Rows every 0.5 to t = 4. A typed time names the row at 4 when it is within 1e-5 of it,
    relative to the typed time (numpy's ``isclose``), which exact rational arithmetic decides
    for each text here (none is within a rounding error of the edge). ms and ``gntr`` must
    both load exactly the ones that do."""
    gap = abs(Fraction(typed) - 4)
    named = gap <= Fraction(1, 100000) * Fraction(typed)
    assert named == (typed in ('4.00003999', '4.00004', '4.0000400001', '4'))
    model = _model(tmp_path, 't_end=>4,n_steps=>8')
    exp = _exp(Path(tmp_path) / 'tc.exp', ['0.5', '1', '2', typed], [0.7, 0.5, 0.25, 0.06])
    for job in ('gntr', 'ms'):
        try:
            _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'objective = sos',
                  'uniform_var = k_deg 0.1 10', 'model = %s : %s' % (model, exp),
                  'job_type = %s' % job)
            loaded = True
        except PybnfError as exc:
            assert 'time = %s' % typed in exc.message or 't = %s' % typed in exc.message
            loaded = False
        assert loaded == named, job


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
@pytest.mark.parametrize('job', ['gntr', 'ms'])
@pytest.mark.parametrize('course, typed, read_at', [
    ('time:10, step:3, suffix:tc', ['3.33333', '6.66667', '10'], [10 / 3, 20 / 3, 10]),
    ('time:4, step:0.5, suffix:tc', ['0.5', '1', '2', 'inf'], [0.5, 1, 2, 4]),
], ids=['step-does-not-divide', 'steady-state'])
def test_ms_on_an_sbml_step_grid_reaches_scipys_fit(tmp_path, monkeypatch, course, typed,
                                                    read_at, job):
    """A legacy SBML ``time_course``. ``time:10, step:3`` is round(10/3) = 3 equal steps, so
    its rows are 0, 10/3, 20/3 and 10, not multiples of 3; the data name them with six digits.
    ``time:4, step:0.5`` with a steady-state datum is read at the last row, t = 4. ms and
    ``gntr`` both reach scipy's fit of ``exp(-k t)`` at those rows."""
    read_at = np.asarray(read_at, dtype=float)
    data = np.exp(-0.7 * read_at) + 0.01 * np.random.default_rng(3).standard_normal(read_at.size)
    best = least_squares(lambda k: np.exp(-k[0] * read_at) - data, [0.5], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    (Path(tmp_path) / 'dec.xml').write_text(_SBML_DECAY)
    exp = _exp(Path(tmp_path) / 'tc.exp', typed, data)

    def load(*more):
        return _load(tmp_path, 'edition = 2', 'sbml_backend = bngsim',
                     'model = %s : %s' % (Path(tmp_path) / 'dec.xml', exp),
                     'time_course = %s' % course, 'objective = sos',
                     'uniform_var = k_deg 0.1 10', *more)
    _assert_scipys_fit(_fit(load, monkeypatch, job), best)
