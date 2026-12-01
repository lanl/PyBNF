"""Independent review, round 3, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the reviews of rounds 1 and 2
(AGENTS.md, "The author does not verify their own work"). The oracles do not go through the
code under test:

* whether a run "records a draw" is decided by RUNNING the sampler with every budget check
  bypassed and counting the rows of the files it wrote (samples.txt, and for am
  Runs/combined_params.txt), over sampler variants and windows drawn at random with a fixed seed;
* a resumed run is a real ``pybnf -r`` through ``pybnf.main``; what it should do is read from
  what is on disk (the earlier run's own files, the text of the .conf the message talks about);
* where a chain may be is the declared box of its uniform prior, outside which the posterior is
  zero, and where a refine should end is the mean of the analytical Gaussian target.

The tests marked ``xfail(strict=True)`` each reproduce a finding of this review. ``strict``
makes each fail the suite as soon as the behaviour changes, so the marker is removed with the
fix (or the test dropped, if the maintainers decide the behaviour is intended).

Author edits after review round 3, each marked "Author edit" where it is made: the xfail markers
of findings 1, 2, 3 and 5 are removed with their fixes; finding 4 (continue_run and
MLE_params.txt) is left to lanl/PyBNF#1044, so its two xfails stay and now name that issue; and
a sampler run that ends with no recorded draw now raises at its end (after writing its files),
so the random-window oracle counts the files of such a run after that error.
"""

import hashlib
import os
import pickle
import random

import numpy as np
import pytest

from . import integration_harness as H
from .context import config, parse, printing

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']
BOX = (-10.0, 10.0)


def _configuration(tmp_path, monkeypatch, lines):
    monkeypatch.chdir(tmp_path)
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


def _refusal(conf):
    try:
        conf.check_sampler_run_settings()
    except printing.PybnfError as error:
        return error
    return None


def _unchecked(monkeypatch, alg):
    """Take the run-budget hook off ``alg``'s class, to see what the sampler writes without it."""
    monkeypatch.setattr(type(alg), 'check_run_budget',
                        classmethod(lambda cls, conf, max_iterations=None: None))


def _sample_rows(tmp_path):
    return [line.rstrip('\n').split('\t')
            for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


def _combined_rows(tmp_path):
    path = tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs' / 'combined_params.txt'
    return path.read_text().splitlines()[1:] if path.exists() else []


def _main(monkeypatch, tmp_path, *flags, overwrite=False):
    from . import lwf_harness as L
    return L.run_main(monkeypatch, tmp_path, tmp_path / 'x.conf', *flags, overwrite=overwrite)


def _tree(folder):
    """{relative path: digest} of every file under ``folder``."""
    found = {}
    for root, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(root, name)
            with open(path, 'rb') as f:
                found[os.path.relpath(path, folder)] = hashlib.sha256(f.read()).hexdigest()
    return found


# =============================================================================================
# #921: the start check against what each sampler really writes. Rounds 1 and 2 drove a handful
# of fixed windows on the default variant of each sampler. Here the variant (pt ladders with
# reps_per_beta and exchange barriers on and off the sampling stride, dream's multi-try and
# snooker engines, p_dream), the window and whether an R-hat stop is armed are drawn at random.
# =============================================================================================

# (job_type, extra lines); 'ADAPT' is replaced by am's adaptive = N.
_VARIANTS = [
    ('mh', ['population_size = 3', 'step_size = 0.5']),
    ('pt', ['population_size = 4', 'beta_range = 0.25 1', 'exchange_every = 3']),
    ('pt', ['population_size = 6', 'beta_range = 0.25 1', 'reps_per_beta = 2',
            'exchange_every = 5']),
    ('pt', ['population_size = 4', 'beta = 0.3 1', 'reps_per_beta = 2', 'exchange_every = 1']),
    ('am', ['population_size = 3', 'ADAPT']),
    ('dream', ['population_size = 4']),
    ('dream', ['population_size = 4', 'n_try = 3']),
    ('dream', ['population_size = 4', 'snooker_prob = 1']),
    ('dream', ['population_size = 4', 'snooker_prob = 0.5', 'n_try = 2']),
    ('p_dream', ['population_size = 4']),
]
_PER_VARIANT = 8


def _random_cases(index):
    draw = random.Random(1000 + index)
    cases = []
    for _ in range(_PER_VARIANT):
        window = ['max_iterations = %d' % draw.randint(1, 30), 'burn_in = %d' % draw.randint(0, 20),
                  'sample_every = %d' % draw.randint(1, 12)]
        adaptive = 'adaptive = %d' % draw.randint(2, 12)
        rhat = (['rhat_threshold = 1000', 'diagnostics_every = %d' % draw.randint(1, 7)]
                if draw.random() < 0.4 else [])
        cases.append((window, adaptive, rhat))
    return cases


@pytest.mark.parametrize('index', range(len(_VARIANTS)),
                         ids=['%s %s' % (j, ' '.join(e[1:])) for j, e in _VARIANTS])
def test_the_start_check_accepts_exactly_the_runs_that_fill_every_record(tmp_path, monkeypatch,
                                                                         index):
    """Accepted exactly when the sampler, run without any budget check, leaves a draw in
    samples.txt and (am) in combined_params.txt -- also when an R-hat threshold that is met at
    once is armed, which may stop an accepted run early but must not stop it empty."""
    from pybnf.pybnf import _create_algorithm
    job_type, extra = _VARIANTS[index]
    H.install(monkeypatch)
    wrong, accepted, refused = [], 0, 0
    for n, (window, adaptive, rhat) in enumerate(_random_cases(index)):
        folder = tmp_path / str(n)
        folder.mkdir()
        lines = (_HEAD + ['job_type = %s' % job_type] + window + rhat
                 + [adaptive if line == 'ADAPT' else line for line in extra])
        conf = _configuration(folder, monkeypatch, lines)
        ok = _refusal(conf) is None
        accepted, refused = accepted + ok, refused + (not ok)
        try:
            alg = _create_algorithm(conf)
        except printing.PybnfError:
            # am's constructor keeps its own rule; the start check must have applied it first
            if ok:
                wrong.append((lines[8:], 'accepted, but the constructor refuses it'))
            continue
        with monkeypatch.context() as m:
            _unchecked(m, alg)
            try:
                H.drive(alg)
            except printing.PybnfError as error:
                # Author edit (review round 3): a run that ends with no recorded draw raises at
                # its end, after its files are written; count them all the same.
                assert error.log_message == 'the run ended with no recorded draw', error.message
        filled = bool(_sample_rows(folder)) and (job_type != 'am' or bool(_combined_rows(folder)))
        if ok != filled:
            wrong.append((lines[8:], 'accepted' if ok else 'refused',
                          'samples.txt rows: %d' % len(_sample_rows(folder)),
                          'combined_params.txt rows: %d' % len(_combined_rows(folder))))
    assert not wrong, wrong
    assert accepted and refused, 'the draw must hold both kinds of window'


# =============================================================================================
# Finding 1 (wrong refusal): -r of a sampler run that was interrupted in its REFINE phase.
# The backup then holds the refiner, whose max_iterations is simplex_max_iterations, and
# pybnf.main checks the SAMPLER's run budget with it.
# =============================================================================================

# Author edit (review round 3): xfail removed with the fix.
def test_a_sampler_run_interrupted_in_its_refine_resumes(tmp_path, monkeypatch):
    """dream (60 iterations, burn_in 50: draws at 55 and 60) then a 40-iteration simplex refine.

    The state an interruption during the refine leaves is rebuilt from a complete run: the
    sampler's alg_finished.bp, and the refiner's last backup under its in-progress name. All the
    sampling is done and on disk; what is left is the refine, which records no draw by design.
    The refine of a Gaussian ends at its mean, (0, 0)."""
    lines = _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 60',
                     'burn_in = 50', 'sample_every = 5', 'refine = 1',
                     'simplex_max_iterations = 40', 'simplex_step = 2', 'backup_every = 1']
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    out = tmp_path / 'out'
    draws = _sample_rows(tmp_path)
    assert len(draws) == 4 * 2                                        # iterations 55 and 60
    assert (out / 'alg_finished.bp').exists()
    os.replace(out / 'alg_refine_finished.bp', out / 'alg_backup.bp')
    os.replace(out / 'Results' / 'sorted_params_refine_final.txt',
               out / 'Results' / 'first_refine.txt')
    with open(out / 'alg_backup.bp', 'rb') as f:
        assert pickle.load(f)[0].refine                               # the refiner, not dream

    assert _main(monkeypatch, tmp_path, '-r') == 0
    assert _sample_rows(tmp_path) == draws                            # the refine adds no draw
    best = open(out / 'Results' / 'sorted_params_refine_final.txt').read().splitlines()[1]
    assert np.allclose([float(x) for x in best.split('\t')[-2:]], [0.0, 0.0], atol=0.05)


# =============================================================================================
# Findings 2 and 3: what a refused -r says, and what it leaves behind. The configuration that
# is checked on resume is the pickled one; the .conf on disk is not read for it.
# =============================================================================================

def _backup_with_an_ignored_beta(tmp_path, monkeypatch):
    """The backup of a dream run a release before #860 accepted with beta = 0.25, after 20 of
    its 30 iterations (draws at 15 and 20)."""
    from pybnf.pybnf import _create_algorithm
    lines = _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 20',
                     'burn_in = 10', 'sample_every = 5']
    alg = _create_algorithm(_configuration(tmp_path, monkeypatch, lines + ['beta = 0.25']))
    with monkeypatch.context() as m:
        H.install(m)
        H.drive(alg)
    alg.max_iterations = alg.config.config['max_iterations'] = 30
    pending = []
    for chain in range(alg.num_parallel):
        pset = alg.current_pset[chain]
        pset.name = 'iter%irun%i' % (alg.iteration[chain], chain)
        pending.append(pset)
    with open(tmp_path / 'out' / 'alg_backup.bp', 'wb') as f:
        pickle.dump((alg, pending), f)
    return lines


# Author edit (review round 3): xfail removed with the fix.
def test_a_refused_resume_does_not_blame_a_config_line_that_is_not_there(tmp_path, monkeypatch,
                                                                        capsys):
    """The refusal says "This config file sets 'beta = 0.25'" and "Remove the 'beta' line".
    Here the user has done that: x.conf has no beta line. The resume is refused again, with the
    same two sentences, because the beta it checks is the one in the backup."""
    lines = _backup_with_an_ignored_beta(tmp_path, monkeypatch)
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    assert not any(line.startswith('beta') for line in (tmp_path / 'x.conf').read_text().splitlines())
    capsys.readouterr()
    code = _main(monkeypatch, tmp_path, '-r')
    said = capsys.readouterr().out
    if code == 0:
        return                                    # resumed with the file's settings: also fine
    assert 'beta' in said                                             # it names the cause
    assert 'This config file sets' not in said                        # the file does not
    assert "Remove the 'beta' line" not in said                       # there is none to remove


# Author edit (review round 3): xfail removed with the fix.
def test_a_refused_resume_leaves_the_earlier_run_as_it_was(tmp_path, monkeypatch):
    """A fresh run is refused before its output directory is touched. A resume is refused
    after the algorithm is loaded, and main's error exit then runs its cleanup, which writes
    results (sorted_params_end.txt, credible intervals and histograms named _end)."""
    lines = _backup_with_an_ignored_beta(tmp_path, monkeypatch)
    (tmp_path / 'x.conf').write_text('\n'.join(lines + ['beta = 0.25']) + '\n')
    before = _tree(tmp_path / 'out')
    assert _main(monkeypatch, tmp_path, '-r') == 1
    after = _tree(tmp_path / 'out')
    assert sorted(set(after) - set(before)) == []
    assert after == before


# =============================================================================================
# Finding 4 (missing sibling of #1013): continue_run copies adaptive_files/MLE_params.txt into
# every chain by position, exactly as starting_params is copied, and none of its values is
# checked. 47 of the 334 shipped confs this branch edits ship such a file with a value outside
# its declared box.
# =============================================================================================

def _continue_run(tmp_path, monkeypatch, job_type, values, extra=()):
    from pybnf.pybnf import _create_algorithm
    files = tmp_path / 'out' / 'adaptive_files'
    files.mkdir(parents=True)
    np.savetxt(files / 'MLE_params.txt', values)
    np.savetxt(files / 'diff.txt', [1.0])
    np.savetxt(files / 'diffMatrix.txt', np.eye(2))
    H.install(monkeypatch)
    conf = _configuration(tmp_path, monkeypatch, _HEAD + [
        'job_type = %s' % job_type, 'population_size = 4', 'continue_run = 1',
        'max_iterations = 40', 'burn_in = 10', 'sample_every = 5', *extra])
    conf.check_sampler_run_settings()
    H.drive(_create_algorithm(conf))


# Author edit (review round 3): left to lanl/PyBNF#1044, which the maintainers chose; remove the
# marker when that issue is fixed.
@pytest.mark.xfail(strict=True, reason='review 3, finding 4: continue_run starts every chain '
                                       'at an unchecked MLE_params.txt value (lanl/PyBNF#1044)')
@pytest.mark.parametrize('job_type, extra', [('am', ['adaptive = 10', 'step_size = 0.5']),
                                             ('dream', [])])
def test_continue_run_does_not_record_draws_outside_the_box(tmp_path, monkeypatch, job_type,
                                                            extra):
    """g1 and g2 are uniform on [-10, 10]; the posterior is zero outside. Either the run is
    refused, naming the cause, or no recorded draw lies outside the box. Today am records
    (50, 50) for the whole run and reports it as the credible interval."""
    try:
        _continue_run(tmp_path, monkeypatch, job_type, [50.0, 50.0], extra)
    except printing.PybnfError as error:
        assert 'MLE_params' in error.message or 'continue_run' in error.message
        return
    draws = np.array([[float(x) for x in row[2:]] for row in _sample_rows(tmp_path)])
    assert len(draws)
    outside = draws[((draws < BOX[0]) | (draws > BOX[1])).any(axis=1)]
    assert len(outside) == 0, '%d of %d recorded draws lie outside the box' % (len(outside),
                                                                             len(draws))


# Author edit (review round 3): left to lanl/PyBNF#1044; remove the marker when it is fixed.
@pytest.mark.xfail(strict=True, raises=IndexError,
                   reason='review 3, finding 4: a short MLE_params.txt is an IndexError '
                          '(lanl/PyBNF#1044)')
def test_continue_run_with_too_few_values_is_refused_by_name(tmp_path, monkeypatch):
    with pytest.raises(printing.PybnfError, match='MLE_params|continue_run'):
        _continue_run(tmp_path, monkeypatch, 'dream', [1.0])


# =============================================================================================
# Finding 5 (accepted, record empty): the window rule allows a negative burn_in, and with one
# am's combined_params.txt loses its first draws.
# =============================================================================================

# Author edit (review round 3): xfail removed with the fix.
def test_an_accepted_am_run_with_a_negative_burn_in_fills_combined_params(tmp_path, monkeypatch):
    """burn_in = -1, adaptive = 5: iteration 9 is after burn_in + adaptive = 4 and a multiple
    of sample_every = 9, so the rule accepts the run. Refusing a negative burn_in would do."""
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    conf = _configuration(tmp_path, monkeypatch, _HEAD + [
        'job_type = am', 'population_size = 4', 'step_size = 0.5', 'max_iterations = 16',
        'burn_in = -1', 'adaptive = 5', 'sample_every = 9'])
    if _refusal(conf) is not None:
        return
    H.drive(_create_algorithm(conf))
    assert len(_sample_rows(tmp_path)) == 4                           # iteration 9, four chains
    assert len(_combined_rows(tmp_path)) == 4
