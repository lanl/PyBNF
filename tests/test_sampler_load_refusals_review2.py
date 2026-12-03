"""Independent review, round 2, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the round-1 review (AGENTS.md, "The
author does not verify their own work"). The oracles do not go through the code under test:

* which iterations record a draw is worked out by ENUMERATING ``1 .. max_iterations``; for am
  there are two enumerations, one per file it writes (samples.txt opens after ``burn_in``,
  Runs/combined_params.txt after ``burn_in + adaptive``), and each file's row count is compared
  with its own;
* whether a refused configuration "records no sample" is decided by RUNNING the sampler on it
  with the refusal bypassed and counting the rows of samples.txt;
* a resumed run is a real ``pybnf -r`` through ``pybnf.main`` on a backup the test pickles.

The tests marked ``xfail(strict=True)`` each reproduce a finding of this review: something the
branch gets wrong or leaves open at the time of writing. ``strict`` makes each fail the suite
as soon as the behaviour changes, so the marker is removed with the fix (or the test dropped,
if the maintainers decide the behaviour is intended).

Author edits after review round 2, each marked "Author edit" where it is made: the run-budget
rule moved into the sampler classes and is also applied by ``start_run``, so an unchecked run
here bypasses that hook too; the xfail markers of findings 1-3 are removed with their fixes;
and a resumed run is now refused for a beta it ignores (the rest of the run would be wrong),
so the resume test uses a run that is still valid when resumed.
"""

import os
import pickle

import pytest

from . import integration_harness as H
from .context import config, parse, printing

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'population_size = 4', 'random_seed = 1', 'verbosity = 0', 'output_dir = out',
         'output_hist_every = 1000000']
CHAINS = 4


def _configuration(tmp_path, monkeypatch, lines):
    """Load only: what a release before the refusals accepted, and what ``-r`` reloads."""
    monkeypatch.chdir(tmp_path)
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


def _refusal(conf):
    """The PybnfError a fresh run of ``conf`` stops with, or None."""
    try:
        conf.check_sampler_run_settings()
    except printing.PybnfError as error:
        return error
    return None


def _algorithm(tmp_path, monkeypatch, lines, checked=True):
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    conf = _configuration(tmp_path, monkeypatch, lines)
    if checked:
        conf.check_sampler_run_settings()
    alg = _create_algorithm(conf)
    if not checked:
        # Author edit (review round 2): start_run applies the class's run-budget check too, so
        # an unchecked run bypasses it there as well, to count what the sampler really writes.
        monkeypatch.setattr(type(alg), 'check_run_budget',
                            classmethod(lambda cls, conf, max_iterations=None: None))
    return alg


def _recorded(max_iterations, after, sample_every):
    """The iterations that record a draw into a file whose window opens after ``after``."""
    return [i for i in range(1, max_iterations + 1) if i > after and i % sample_every == 0]


def _sample_rows(tmp_path):
    return [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


def _combined_rows(tmp_path):
    path = tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs' / 'combined_params.txt'
    return path.read_text().splitlines()[1:]                       # without the header


def _window(max_iterations, burn_in, sample_every, adaptive=None):
    lines = ['max_iterations = %d' % max_iterations, 'burn_in = %d' % burn_in,
             'sample_every = %d' % sample_every]
    return lines + (['adaptive = %d' % adaptive] if adaptive is not None else [])


# =============================================================================================
# am writes its draws to two files with two windows. Each is counted against its own
# enumeration; round 1 has one such case, with burn_in a multiple of sample_every.
# =============================================================================================

# (max_iterations, burn_in, adaptive, sample_every), all accepted
@pytest.mark.parametrize('window', [(40, 10, 10, 20), (60, 7, 13, 6), (30, 0, 5, 4),
                                    (50, 3, 20, 7), (23, 10, 10, 1)])
def test_am_fills_samples_after_burn_in_and_combined_params_after_adaptive(tmp_path,
                                                                          monkeypatch, window):
    max_iterations, burn_in, adaptive, sample_every = window
    in_samples = _recorded(max_iterations, burn_in, sample_every)
    in_combined = _recorded(max_iterations, burn_in + adaptive, sample_every)
    assert in_combined and len(in_samples) >= len(in_combined)      # the case is what it says
    alg = _algorithm(tmp_path, monkeypatch, _HEAD + ['job_type = am'] + _window(
        max_iterations, burn_in, sample_every, adaptive))
    H.drive(alg)
    assert len(_sample_rows(tmp_path)) == CHAINS * len(in_samples)
    assert len(_combined_rows(tmp_path)) == CHAINS * len(in_combined)


# =============================================================================================
# A refusal's stated cause. Decided by running the refused configuration.
# =============================================================================================

# (job_type, extra lines, (max_iterations, burn_in, sample_every)): each refused by the window
# rule. Run with the refusal bypassed, the sampler either refuses it itself or writes no row.
_EMPTY = [('dream', [], (9, 10, 1)), ('dream', [], (29, 25, 10)), ('dream', [], (5, -1, 10)),
          ('dream', ['n_try = 3'], (29, 25, 10)), ('p_dream', [], (29, 25, 10)),
          ('mh', [], (29, 25, 10)), ('mh', [], (9, 10, 1)),
          ('pt', ['beta_range = 0.5 1'], (29, 25, 10))]


@pytest.mark.parametrize('job_type, extra, window', _EMPTY,
                         ids=['%s %s %s' % (j, ' '.join(e), w) for j, e, w in _EMPTY])
def test_a_window_refusal_is_of_a_run_that_really_records_nothing(tmp_path, monkeypatch,
                                                                  job_type, extra, window):
    """Not a wrong refusal: the run each one stops would have had an empty samples.txt."""
    lines = _HEAD + ['job_type = %s' % job_type] + _window(*window) + extra
    assert not _recorded(*window)
    assert _refusal(_configuration(tmp_path, monkeypatch, lines)) is not None
    try:
        H.drive(_algorithm(tmp_path, monkeypatch, lines, checked=False))
    except printing.PybnfError:
        return                                       # mh and pt check max_iterations themselves
    assert _sample_rows(tmp_path) == []


# Author edit (review round 2): xfail removed with the fix.
def test_the_am_refusal_does_not_claim_an_empty_samples_file_that_is_not_empty(tmp_path,
                                                                               monkeypatch):
    lines = _HEAD + ['job_type = am'] + _window(25, 10, 20, adaptive=10)
    error = _refusal(_configuration(tmp_path, monkeypatch, lines))
    assert error is not None                          # refused: combined_params.txt has no row
    H.drive(_algorithm(tmp_path, monkeypatch, lines, checked=False))
    results = tmp_path / 'out' / 'Results'
    # The oracle: iteration 20 is after burn_in = 10 and a multiple of 20.
    assert len(_sample_rows(tmp_path)) == CHAINS * len(_recorded(25, 10, 20)) == CHAINS
    assert (results / 'credible95.0_final.txt').exists()
    assert _combined_rows(tmp_path) == []
    # So the message may say what is missing (combined_params.txt), but not this:
    assert 'no samples' not in error.message


# Author edit (review round 2): xfail removed with the fix.
def test_what_the_start_check_accepts_for_am_the_constructor_accepts_too(tmp_path, monkeypatch):
    from pybnf.pybnf import _create_algorithm
    disagreements = []
    for max_iterations, burn_in, adaptive in [(21, 10, 10), (12, 10, 1), (6, 0, 5)]:
        conf = _configuration(tmp_path, monkeypatch, _HEAD + ['job_type = am'] + _window(
            max_iterations, burn_in, 1, adaptive))
        if _refusal(conf) is not None:
            continue
        try:
            _create_algorithm(conf)
        except printing.PybnfError as error:
            disagreements.append((max_iterations, burn_in, adaptive, error.message))
    assert not disagreements, disagreements


# =============================================================================================
# The R-hat stop (round-1 F6) on the stop paths round 1 did not drive, and against am's
# second window (F4 and F6 together).
# =============================================================================================

_RHAT = [('pt', ['beta_range = 0.5 1'], 1), ('p_dream', [], CHAINS),
         ('dream', ['n_try = 3'], CHAINS), ('dream', ['snooker_prob = 1'], CHAINS)]


@pytest.mark.parametrize('job_type, extra, sampled_chains', _RHAT,
                         ids=['%s %s' % (j, ' '.join(e)) for j, e, _ in _RHAT])
def test_an_rhat_stop_waits_for_the_first_recorded_draw(tmp_path, monkeypatch, job_type, extra,
                                                        sampled_chains):
    """A threshold of 1000 is met at the first diagnostics check after burn_in (iteration 30).
    The first draw is recorded at iteration 150, so that is the earliest the run may stop, and
    a stop there leaves exactly one draw per sampled chain."""
    first = _recorded(600, 20, 150)[0]
    assert first == 150
    alg = _algorithm(tmp_path, monkeypatch, _HEAD + [
        'job_type = %s' % job_type, 'rhat_threshold = 1000', 'diagnostics_every = 10']
        + _window(600, 20, 150) + extra)
    H.drive(alg)
    assert len(_sample_rows(tmp_path)) == sampled_chains
    assert min(alg.iteration) == first


def test_an_rhat_stop_of_am_waits_for_a_row_in_combined_params(tmp_path, monkeypatch):
    """samples.txt has rows from iteration 30 on, but combined_params.txt only after
    burn_in + adaptive = 120, first at 150. A stop before that leaves the second file empty."""
    in_samples = _recorded(150, 20, 30)
    in_combined = _recorded(150, 120, 30)
    assert in_samples == [30, 60, 90, 120, 150] and in_combined == [150]
    alg = _algorithm(tmp_path, monkeypatch, _HEAD + [
        'job_type = am', 'rhat_threshold = 1000', 'diagnostics_every = 10']
        + _window(600, 20, 30, adaptive=100))
    H.drive(alg)
    assert min(alg.iteration) == 150
    assert len(_sample_rows(tmp_path)) == CHAINS * len(in_samples)
    assert len(_combined_rows(tmp_path)) == CHAINS * len(in_combined)


# =============================================================================================
# -r resume. The refusals moved off configuration load so that a run made before them can be
# resumed (round-1 F2). This resumes one for real.
# =============================================================================================

def _resume_a_backup_made_before_the_refusals(tmp_path, monkeypatch, lines):
    """Pickle a just-started run of ``lines`` as an earlier PyBNF would have (no start check),
    then ``pybnf -c x.conf -r``. Returns main()'s exit code."""
    from pybnf.pybnf import _create_algorithm
    from . import lwf_harness as L
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    alg = _create_algorithm(_configuration(tmp_path, monkeypatch, lines))
    os.makedirs(alg.res_dir)
    os.makedirs(alg.sim_dir)
    pending = alg.start_run()
    with open(tmp_path / 'out' / 'alg_backup.bp', 'wb') as f:
        pickle.dump((alg, pending), f)
    return L.run_main(monkeypatch, tmp_path, tmp_path / 'x.conf', '-r', overwrite=False)


def test_a_run_made_before_the_refusals_resumes_and_records_its_draws(tmp_path, monkeypatch):
    """starting_params beside continue_run = 1 (the pattern of the 334 shipped confs) is
    refused for a fresh run; the backup of an older one resumes.

    Author edit (review round 2): the reviewer's case was beta = 0.25, which a resume now
    refuses too, because the rest of that run would be the untempered posterior. See
    test_a_resumed_run_that_ignores_its_beta_is_refused below."""
    import numpy as np
    adaptive = tmp_path / 'out' / 'adaptive_files'
    adaptive.mkdir(parents=True)
    np.savetxt(adaptive / 'MLE_params.txt', [0.5, -0.5])
    lines = _HEAD + ['job_type = dream', 'continue_run = 1',
                     'starting_params = 1 2'] + _window(30, 10, 5)
    assert _refusal(_configuration(tmp_path, monkeypatch, lines)) is not None
    assert _resume_a_backup_made_before_the_refusals(tmp_path, monkeypatch, lines) == 0
    assert len(_sample_rows(tmp_path)) == CHAINS * len(_recorded(30, 10, 5))


def test_a_resumed_run_that_ignores_its_beta_is_refused(tmp_path, monkeypatch):
    """Author edit (review round 2): the reviewer's original resume case, with the decision
    reversed. The rest of the run would sample the beta = 1 posterior, so it stops."""
    lines = _HEAD + ['job_type = dream', 'beta = 0.25'] + _window(30, 10, 5)
    assert _resume_a_backup_made_before_the_refusals(tmp_path, monkeypatch, lines) == 1


# Author edit (review round 2): xfail removed with the fix.
def test_a_resumed_dream_run_with_bootstrap_keeps_its_posterior_sample(tmp_path, monkeypatch):
    lines = _HEAD + ['job_type = dream', 'bootstrap = 1'] + _window(30, 10, 5)
    code = _resume_a_backup_made_before_the_refusals(tmp_path, monkeypatch, lines)
    # Author edit (review round 2): the fit finishes and the bootstrap phase is refused, so the
    # exit is 1 AND the posterior sample is intact (no early return on a nonzero exit).
    assert code == 1
    assert len(_sample_rows(tmp_path)) == CHAINS * len(_recorded(30, 10, 5))
