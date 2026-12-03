"""Independent review, round 4, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the reviews of rounds 1-3 (AGENTS.md,
"The author does not verify their own work"). The oracles do not go through the code under test:

* a run is a real ``pybnf`` / ``pybnf -r N`` through ``pybnf.main``; what it should leave is
  counted by hand from the window (which iterations lie after burn_in, or after
  burn_in + adaptive, and are multiples of sample_every) and read from the files on disk;
* what a budget-stopped run records is taken from a control: the same sampler, stopped by the
  same budget a few iterations later, after its first draw, a path this branch does not touch;
* the shape of a file is the number of free parameters the configuration declares;
* the shipped confs are read as text and held to the rule as docs/config_keys.rst states it.

The wall-time budget is a countdown of budget checks instead of seconds, so where a run stops
does not depend on the machine.

The tests marked ``xfail(strict=True)`` each reproduce a finding of this review. ``strict`` makes
each fail the suite as soon as the behaviour changes, so the marker is removed with the fix (or
the test dropped, if the maintainers decide the behaviour is intended). The ones marked
"adjacent" are not caused by this branch: unmodified main behaves the same. They are here because
they sit beside what the branch claims (every record of the draws gets one; a run that ends
without its posterior output does not report success), and are for the maintainers to file.

Author edits after review round 4, each marked "Author edit" where it is made: the xfail markers
of findings 1 and 2 are removed with their fixes, and finding 2's test reads the end-of-run error
from ``empty_result_error`` because pybnf.main, not the driven run, now raises it. The adjacent
findings (also on main) keep their xfails until they are filed and fixed.
"""

import json
import re
from pathlib import Path

import numpy as np
import pytest

from . import integration_harness as H
from .context import config, parse, printing
from pybnf.budget import FitBudget

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']
N_PARAMS = 2

# (job_type, extra lines, chains whose draws reach samples.txt)
_SAMPLERS = [
    ('mh', ['population_size = 3', 'step_size = 0.5'], 3),
    ('pt', ['population_size = 4', 'beta_range = 0.25 1', 'exchange_every = 3'], 1),
    ('dream', ['population_size = 4'], 4),
    ('am', ['population_size = 3', 'adaptive = 6', 'step_size = 0.5'], 3),
]
_IDS = [s[0] for s in _SAMPLERS]


class CountdownBudget(FitBudget):
    """A wall-time budget that is spent after ``checks`` looks at it. Module level, so the
    backups a run makes of its algorithm (which carries the budget) can be pickled."""

    def __init__(self, checks):
        super().__init__(1000.0)
        self.checks = checks

    def expired(self):
        self.checks -= 1
        return self.checks < 0

    def remaining(self):
        return 0.0 if self.checks < 0 else 1000.0


def _configuration(tmp_path, monkeypatch, lines):
    monkeypatch.chdir(tmp_path)
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


def _sample_rows(tmp_path):
    return [line.rstrip('\n').split('\t')
            for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


def _combined_rows(tmp_path):
    path = tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs' / 'combined_params.txt'
    return [line.split() for line in path.read_text().splitlines()[1:]] if path.exists() else None


def _recorded(max_iterations, after, sample_every):
    """The iterations that record a draw, by enumeration."""
    return [i for i in range(1, max_iterations + 1) if i > after and i % sample_every == 0]


def _main(monkeypatch, tmp_path, *flags, overwrite=False, budget_checks=None):
    """``pybnf -c x.conf`` through main(); with ``budget_checks``, under a wall-time budget
    that is spent after that many checks of it."""
    from pybnf import pybnf as pybnf_main
    from . import lwf_harness as L
    with monkeypatch.context() as m:
        if budget_checks is not None:
            m.setattr(pybnf_main.FitBudget, 'from_config',
                      classmethod(lambda cls, conf, started_at=None, **kw:
                                  CountdownBudget(budget_checks)))
        return L.run_main(m, tmp_path, tmp_path / 'x.conf', *flags, overwrite=overwrite)


# =============================================================================================
# The new end-of-run error ("the run ended with no recorded draw"), through pybnf.main. Rounds
# 1-3 reached it only by driving the algorithm object with a budget spent before the run began.
# Here the run is a real one that the budget stops part-way through its burn-in, and the test
# then does what the run's own files allow: continue it with -r N.
# =============================================================================================

@pytest.mark.parametrize('job_type, extra, sampled', _SAMPLERS, ids=_IDS)
def test_a_run_stopped_in_its_burn_in_ends_with_an_error_and_resumes_to_the_counted_draws(
        tmp_path, monkeypatch, capsys, job_type, extra, sampled):
    """burn_in 20, max_iterations 40, sample_every 3. The budget is spent after 30 checks,
    about 7 iterations in, so no draw has been recorded: the run must not report success.

    Resumed with -r 2 and no budget it is a 42-iteration run. Its samples.txt takes the
    iterations 21, 24, ..., 42 (eight of them) from each sampled chain, and am's
    combined_params.txt the six after burn_in + adaptive = 26. Nothing was recorded before the
    stop, so the iterations a resume replays (#933) cannot add a row here."""
    lines = _HEAD + ['job_type = %s' % job_type, 'max_iterations = 40', 'burn_in = 20',
                     'sample_every = 3', 'backup_every = 1'] + extra
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True, budget_checks=30) == 1
    said = capsys.readouterr().out
    assert 'Fitting complete' not in said
    assert 'burn_in (20)' in said and 'samples.txt' in said           # it names the cause
    assert _sample_rows(tmp_path) == []
    assert (tmp_path / 'out' / 'Results' / 'stop_reason.txt').exists()

    assert _main(monkeypatch, tmp_path, '-r', '2') == 0
    assert 'Fitting complete' in capsys.readouterr().out
    expected = _recorded(42, 20, 3)
    assert expected == [21, 24, 27, 30, 33, 36, 39, 42]
    rows = _sample_rows(tmp_path)
    assert len(rows) == sampled * len(expected)
    assert all(len(row) == 2 + N_PARAMS for row in rows)
    if job_type == 'am':
        combined = _combined_rows(tmp_path)
        assert len(combined) == sampled * len(_recorded(42, 26, 3))   # 27, 30, ..., 42
        assert all(len(row) == N_PARAMS for row in combined)


# =============================================================================================
# Finding 1 (missing sibling of the new error): the error is raised from inside alg.run, after
# the run's files are written but before pybnf.main records the fit phase, so the run that ends
# this way leaves no Results/method_chain.json. Every other budget-stopped run leaves one, and
# it is the file that says the search was cut short by the budget (#564).
# =============================================================================================

# Author edit (review round 4): xfail removed with the fix.
def test_a_run_that_ends_with_no_draw_still_leaves_its_method_chain_record(tmp_path,
                                                                          monkeypatch):
    """The control is the same dream run stopped by the same budget with burn_in = 2, after
    its first draws: it writes method_chain.json with the fit phase marked wall_time_expired.
    With burn_in = 20 the search was cut short in exactly the same way."""
    def phases(burn_in):
        lines = _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 40',
                         'burn_in = %d' % burn_in, 'sample_every = 1']
        (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
        code = _main(monkeypatch, tmp_path, overwrite=True, budget_checks=30)
        path = tmp_path / 'out' / 'Results' / 'method_chain.json'
        record = json.loads(path.read_text())['phases'] if path.exists() else None
        return code, len(_sample_rows(tmp_path)), record

    code, draws, record = phases(burn_in=2)                           # the control
    assert code == 0 and draws > 0
    assert [(p['phase'], p['status']) for p in record] == [('fit', 'wall_time_expired')]

    code, draws, record = phases(burn_in=20)
    assert code == 1 and draws == 0
    assert record is not None, 'no method_chain.json'
    assert [(p['phase'], p['status']) for p in record] == [('fit', 'wall_time_expired')]


# =============================================================================================
# Finding 2 (message): for am the new error says a draw goes into samples.txt "after burn_in
# (N), burn_in + adaptive (M)". samples.txt opens after burn_in alone; the second window is
# combined_params.txt's. Round 2 corrected the same mix-up in the start refusal.
# =============================================================================================

# Author edit (review round 4): xfail removed with the fix.
def test_the_no_draw_error_does_not_move_where_am_opens_samples_txt(tmp_path, monkeypatch):
    """Where am's samples.txt opens is read from a complete run of the same configuration:
    its first draws are at iteration burn_in + 1 = 6, inside the adaptive window (6..11)."""
    from pybnf.pybnf import _create_algorithm
    lines = _HEAD + ['job_type = am', 'population_size = 3', 'adaptive = 6', 'step_size = 0.5',
                     'max_iterations = 20', 'burn_in = 5', 'sample_every = 1']
    H.install(monkeypatch)
    H.drive(_create_algorithm(_configuration(tmp_path, monkeypatch, lines)))
    assert len(_sample_rows(tmp_path)) == 3 * len(_recorded(20, 5, 1))        # opens after 5
    assert len(_combined_rows(tmp_path)) == 3 * len(_recorded(20, 11, 1))     # opens after 11

    alg = _create_algorithm(_configuration(tmp_path, monkeypatch, lines))
    alg.budget = CountdownBudget(0)                                   # spent before the run
    # Author edit (review round 4, finding 1): pybnf.main now raises the error after recording
    # the fit phase, so a driven run does not raise; read the error it would raise.
    H.drive(alg)
    error = alg.empty_result_error()
    assert error is not None
    about_samples = error.message.split('samples.txt', 1)[1].split('.')[0]
    assert 'burn_in (5)' in about_samples
    assert 'burn_in + adaptive' not in about_samples


# =============================================================================================
# Adjacent (same on unmodified main): the sibling of the new end-of-run error. A sampler run
# the budget stops AFTER its first draw still ends "Fitting complete", exit 0, with samples.txt
# but none of the final posterior output a run that reaches max_iterations writes: no
# credible*_final.txt, no *_final histograms, and for am no combined_params.txt and nothing in
# adaptive_files/ for a later continue_run. #921 is about a run that reports success without
# its posterior output; this is that end state with a non-empty samples.txt.
# =============================================================================================

@pytest.mark.xfail(strict=True, reason='review 4, adjacent (also on main): a budget-stopped '
                                       'sampler run with draws writes no final credible '
                                       'intervals or histograms and still reports success')
@pytest.mark.parametrize('job_type, extra, sampled', _SAMPLERS, ids=_IDS)
def test_a_budget_stopped_run_with_draws_writes_its_final_posterior_output(tmp_path, monkeypatch,
                                                                           job_type, extra,
                                                                           sampled):
    """The control is the same configuration run to max_iterations in the same test: the files
    it leaves in Results/ whose names end _final are what a finished sampler run reports. The
    budget-stopped run has draws too (burn_in = 5, stopped near iteration 15), so it either
    writes the same kinds of file or does not end as a success."""
    from pybnf.pybnf import _create_algorithm
    lines = _HEAD + ['job_type = %s' % job_type, 'max_iterations = 40', 'burn_in = 5',
                     'sample_every = 1'] + extra

    def final_files(budget):
        for old in (tmp_path / 'out').rglob('*'):                    # start each run clean
            if old.is_file():
                old.unlink()
        alg = _create_algorithm(_configuration(tmp_path, monkeypatch, lines))
        alg.budget = budget
        with monkeypatch.context() as m:
            H.install(m)
            try:
                H.drive(alg)
                ended_ok = True
            except printing.PybnfError:
                ended_ok = False
        names = {re.sub(r'^g\d', 'g', p.name) for p in (tmp_path / 'out' / 'Results').rglob('*')
                 if p.is_file() and ('_final' in p.name or p.name == 'combined_params.txt')}
        return ended_ok, len(_sample_rows(tmp_path)), names

    ok, draws, complete = final_files(None)
    assert ok and draws == sampled * len(_recorded(40, 5, 1))
    assert {'credible68.0_final.txt', 'credible95.0_final.txt', 'g_final.txt'} <= complete

    ok, draws, stopped = final_files(CountdownBudget(60))
    assert 0 < draws < sampled * len(_recorded(40, 5, 1))             # stopped with draws
    assert not ok or complete <= stopped, sorted(complete - stopped)


# =============================================================================================
# Adjacent (same on unmodified main): am at the edge of what check_run_budget now states and
# accepts ("adaptive must be 0 or more"). Round 3's random windows drew adaptive from 2..12, and
# rounds 1-3 counted the LINES of combined_params.txt, so neither edge was seen:
#   adaptive = 0 with exactly one recorded iteration: the one draw of each chain is written
#     down the file, one value per line, so the record "has a draw" that no reader can use;
#   adaptive = 1: the run stops with ValueError (reported as "an unknown error") when the
#     adapted covariance is seeded from its one-row history.
# =============================================================================================

@pytest.mark.xfail(strict=True, reason='review 4, adjacent (also on main): am with adaptive = 0 '
                                       'and one recorded iteration writes combined_params.txt '
                                       'one value per line; adaptive = 1 dies with ValueError')
@pytest.mark.parametrize('adaptive, max_iterations, sample_every', [(0, 2, 2), (1, 4, 2)])
def test_an_accepted_am_run_writes_whole_draws_into_combined_params(tmp_path, monkeypatch,
                                                                   adaptive, max_iterations,
                                                                   sample_every):
    """A draw is one value per free parameter: every row of combined_params.txt has two
    columns, and there are chains x (iterations after burn_in + adaptive that are multiples of
    sample_every) of them."""
    from pybnf.pybnf import _create_algorithm
    lines = _HEAD + ['job_type = am', 'population_size = 3', 'step_size = 0.5', 'burn_in = 0',
                     'adaptive = %d' % adaptive, 'max_iterations = %d' % max_iterations,
                     'sample_every = %d' % sample_every]
    conf = _configuration(tmp_path, monkeypatch, lines)
    conf.check_sampler_run_settings()                                 # the branch accepts it
    H.install(monkeypatch)
    H.drive(_create_algorithm(conf))
    rows = _combined_rows(tmp_path)
    assert len(rows) == 3 * len(_recorded(max_iterations, adaptive, sample_every))
    assert all(len(row) == N_PARAMS for row in rows)


# =============================================================================================
# Not a finding: the smallest adaptive values that do work fill both records with whole draws.
# =============================================================================================

@pytest.mark.parametrize('adaptive, max_iterations, sample_every',
                         [(0, 2, 1), (0, 6, 2), (2, 4, 4), (2, 7, 3)])
def test_am_with_a_small_adaptive_window_fills_both_records_with_whole_draws(
        tmp_path, monkeypatch, adaptive, max_iterations, sample_every):
    from pybnf.pybnf import _create_algorithm
    lines = _HEAD + ['job_type = am', 'population_size = 3', 'step_size = 0.5', 'burn_in = 0',
                     'adaptive = %d' % adaptive, 'max_iterations = %d' % max_iterations,
                     'sample_every = %d' % sample_every]
    conf = _configuration(tmp_path, monkeypatch, lines)
    conf.check_sampler_run_settings()
    H.install(monkeypatch)
    H.drive(_create_algorithm(conf))
    samples, combined = _sample_rows(tmp_path), _combined_rows(tmp_path)
    assert len(samples) == 3 * len(_recorded(max_iterations, 0, sample_every))
    assert len(combined) == 3 * len(_recorded(max_iterations, adaptive, sample_every))
    assert all(len(row) == N_PARAMS for row in combined)
    # Every draw lies in the box of its uniform prior, outside which the posterior is zero.
    assert np.all(np.abs(np.array(combined, dtype=float)) <= 10.0)


# =============================================================================================
# #1013 and the shipped confs. Commit 15266777 deleted starting_params from the 334 confs that
# also set continue_run = 1; round 1's scan of the tree applies the continue_run, bootstrap,
# beta and window rules but not the new count and box checks, and it does not read tests/. Most
# of these confs cannot be loaded here (they name a BNG2.pl path), so they are read as text.
# =============================================================================================

_REPO = Path(__file__).resolve().parent.parent
_SAMPLER_JOBS = {'mh', 'pt', 'am', 'dream', 'p_dream', 'hmc', 'bmc'}


def _read_conf(path):
    keys, declared = {}, []
    for line in path.read_text(encoding='utf-8', errors='replace').splitlines():
        match = re.match(r'\s*([A-Za-z_]\w*)\s*=\s*(.*?)\s*$', line.split('#')[0])
        if not match:
            continue
        key, value = match.groups()
        if key.endswith('_var') or key in ('var', 'logvar', 'lnvar'):
            declared.append((key, value.split()))
        else:
            keys[key] = value
    return keys, declared


def test_every_shipped_starting_params_line_is_one_the_new_check_accepts():
    """One value per declared parameter, in declaration order; inside the box of a uniform or
    loguniform parameter; positive for a parameter on a log scale; never beside
    continue_run = 1 (docs/config_keys.rst, ``starting_params``)."""
    confs = sorted(p for sub in ('examples', 'benchmarks', 'tests')
                   for p in (_REPO / sub).rglob('*.conf'))
    assert len(confs) > 600                                           # the scan found the tree
    seen, bad = [], []
    for path in confs:
        keys, declared = _read_conf(path)
        job = keys.get('job_type', keys.get('fit_type'))
        if job not in _SAMPLER_JOBS or 'starting_params' not in keys:
            continue
        where = str(path.relative_to(_REPO))
        seen.append(where)
        values = [float(v) for v in keys['starting_params'].split()]
        if keys.get('continue_run') == '1':
            bad.append((where, 'beside continue_run = 1'))
        if len(values) != len(declared):
            bad.append((where, '%d values for %d parameters' % (len(values), len(declared))))
            continue
        for (kind, spec), value in zip(declared, values):
            if not np.isfinite(value):
                bad.append((where, '%s is not finite' % spec[0]))
            if kind.startswith(('log', 'ln')) and value <= 0:
                bad.append((where, '%s = %g on a log scale' % (spec[0], value)))
            if kind in ('uniform_var', 'loguniform_var') and not (
                    float(spec[1]) <= value <= float(spec[2])):
                bad.append((where, '%s = %g outside [%s, %s]' % (spec[0], value, *spec[1:3])))
    assert len(seen) >= 4                                             # the scan found the lines
    assert not bad, bad
