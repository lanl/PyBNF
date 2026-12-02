"""Independent review, round 6, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the reviews of rounds 1-5 (AGENTS.md,
"The author does not verify their own work"). Every run here is a real ``pybnf`` / ``pybnf -r N``
through ``pybnf.main``, and the oracles do not go through the code under test:

* whether a refused fresh run touched an earlier run's output is decided by the SHA-256 of
  every file under the output directory, taken before and after (the earlier rounds checked
  that a refused run makes no directory; none started one with ``-o`` over an existing run);
* where a ``continue_run`` chain should start is the ``adaptive_files/MLE_params.txt`` that a
  first, real am run left on disk, read against the order the conf declares its parameters in
  and cross-checked against that first run's own trajectory file; where the second run's
  chains did start is its trajectory file (the ``iter0run*`` rows of sorted_params_final.txt),
  which the start-point code does not write;
* how many draws an hmc run should leave is ``population_size * num_samples``, from the conf;
* whether advice an error gives can be followed is decided by following it.

The wall-time budget is a countdown of budget checks instead of seconds, so where a run stops
does not depend on the machine.

The test marked ``xfail(strict=True)`` reproduces a finding of this review. ``strict`` makes it
fail the suite as soon as the behaviour changes, so the marker is removed with the fix (or the
test dropped, if the maintainers decide the behaviour is intended).

Author edits after review round 6, each marked "Author edit" where it is made: the xfail markers
of findings 1 and 2 are removed with their fixes, and finding 1's test follows the advice as the
error now gives it (a fresh run with a lower burn_in) instead of resuming after editing the file.
"""

import hashlib
import os

import numpy as np
import pytest

from pybnf.budget import FitBudget

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']
# A window every burn-in sampler accepts: draws at iterations 11..40 (am: both records).
_WINDOW = ['max_iterations = 40', 'burn_in = 10', 'adaptive = 5', 'sample_every = 1',
           'population_size = 4']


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


def _main(monkeypatch, tmp_path, *flags, overwrite=False, budget_checks=None):
    """``pybnf -c x.conf`` through main(); with ``budget_checks``, under a wall-time budget
    that is spent after that many checks of it. Returns the exit code."""
    from pybnf import pybnf as pybnf_main
    from . import lwf_harness as L
    with monkeypatch.context() as m:
        if budget_checks is not None:
            m.setattr(pybnf_main.FitBudget, 'from_config',
                      classmethod(lambda cls, conf, started_at=None, **kw:
                                  CountdownBudget(budget_checks)))
        return L.run_main(m, tmp_path, tmp_path / 'x.conf', *flags, overwrite=overwrite)


def _write(tmp_path, lines):
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')


def _tree(folder):
    """{relative path: digest} of every file under ``folder``."""
    found = {}
    for root, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(root, name)
            with open(path, 'rb') as f:
                found[os.path.relpath(path, folder)] = hashlib.sha256(f.read()).hexdigest()
    return found


def _sample_rows(tmp_path):
    return [line.rstrip('\n').split('\t')
            for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


def _recorded(max_iterations, after, sample_every):
    """The iterations that record a draw, by enumeration."""
    return [i for i in range(1, max_iterations + 1) if i > after and i % sample_every == 0]


# =============================================================================================
# A refused fresh run started with -o (overwrite) over an EARLIER run's output. main deletes
# Results/, Simulations/ and the alg_*.bp pickles of the earlier run before it builds the
# algorithm, so a refusal that came after that point would cost the user the earlier run and
# give nothing back. Every refusal this branch adds for a fresh run is tried, on the sampler(s)
# it is documented for (docs/config_keys.rst: bootstrap, beta, beta_range, burn_in,
# starting_params, continue_run; changelog.d/921, 935, 860, 1013).
# =============================================================================================

def _earlier_run(tmp_path):
    """The files of an earlier run, as main would find them: results, a posterior sample, the
    pickles -r reloads, a Simulations folder and am's adaptive_files."""
    out = tmp_path / 'out'
    (out / 'Results' / 'Histograms').mkdir(parents=True)
    (out / 'Simulations').mkdir()
    (out / 'adaptive_files').mkdir()
    (out / 'Results' / 'samples.txt').write_text(
        '# Name\tLn_probability\tg1\tg2\niter11run0\t-1.5\t0.25\t-0.5\n')
    (out / 'Results' / 'sorted_params_final.txt').write_text(
        '# Name\tObjective\tg1\tg2\niter11run0\t1.5\t0.25\t-0.5\n')
    (out / 'Results' / 'Histograms' / 'earlier_g1.txt').write_text('0 1 1\n')
    (out / 'Simulations' / 'marker').write_text('earlier\n')
    (out / 'alg_finished.bp').write_bytes(b'not a pickle: a refused fresh run never opens it')
    np.savetxt(out / 'adaptive_files' / 'MLE_params.txt', [0.25, -0.5])
    np.savetxt(out / 'adaptive_files' / 'diff.txt', [1.0])
    np.savetxt(out / 'adaptive_files' / 'diffMatrix.txt', np.eye(2))
    return out


def _conf(job_type, *extra, window=_WINDOW):
    return _HEAD + ['job_type = %s' % job_type] + list(window) + list(extra)


_HMC = ['max_iterations = 5', 'population_size = 2', 'num_warmup = 5']
# (id, conf lines, a word the console must use to name the cause)
_REFUSED = [
    ('bootstrap-dream', _conf('dream', 'bootstrap = 2'), 'bootstrap'),
    ('bootstrap-mh', _conf('mh', 'bootstrap = 1', 'step_size = 0.5'), 'bootstrap'),
    ('bootstrap-pt', _conf('pt', 'bootstrap = 1', 'beta_range = 0.25 1', 'exchange_every = 3'),
     'bootstrap'),
    ('bootstrap-am', _conf('am', 'bootstrap = 3'), 'bootstrap'),
    ('bootstrap-hmc', _conf('hmc', 'bootstrap = 1', 'num_samples = 5', window=_HMC),
     'bootstrap'),
    ('beta-am', _conf('am', 'beta = 0.25'), 'beta'),
    ('beta-ones-dream', _conf('dream', 'beta = 1 1 1 1'), 'beta'),
    ('beta_range-p_dream', _conf('p_dream', 'beta_range = 0.5 1'), 'beta_range'),
    ('beta-hmc', _conf('hmc', 'beta = 0.5', 'num_samples = 5', window=_HMC), 'beta'),
    # #921's own scenario: max_iterations = 400 and no burn_in line (so 10000).
    ('default-burn_in-dream', _conf('dream', window=['max_iterations = 400',
                                                    'population_size = 4']), 'burn_in'),
    ('default-burn_in-p_dream', _conf('p_dream', window=['max_iterations = 400',
                                                        'population_size = 4']), 'burn_in'),
    # Iterations 26..29 hold no multiple of 20.
    ('misaligned-mh', _conf('mh', 'step_size = 0.5',
                            window=['max_iterations = 29', 'burn_in = 25', 'sample_every = 20',
                                    'population_size = 3']), 'sample_every'),
    ('misaligned-pt', _conf('pt', 'beta_range = 0.25 1', 'exchange_every = 3',
                            window=['max_iterations = 29', 'burn_in = 25', 'sample_every = 20',
                                    'population_size = 4']), 'sample_every'),
    # samples.txt would take iteration 15, combined_params.txt (after 10 + 10) nothing.
    ('second-record-am', _conf('am', window=['max_iterations = 29', 'burn_in = 10',
                                             'adaptive = 10', 'sample_every = 15',
                                             'population_size = 3']), 'combined_params.txt'),
    ('negative-burn_in-p_dream', _conf('p_dream', window=['max_iterations = 40', 'burn_in = -1',
                                                         'sample_every = 1',
                                                         'population_size = 4']), 'burn_in'),
    ('no-draws-hmc', _conf('hmc', 'num_samples = 0', window=_HMC), 'num_samples'),
    ('starting_params-count-dream', _conf('dream', 'starting_params = 1 2 3'), 'starting_params'),
    ('starting_params-box-am', _conf('am', 'starting_params = 1 10.5'), 'starting_params'),
    ('starting_params-box-hmc', _conf('hmc', 'starting_params = -11 1', 'num_samples = 5',
                                      window=_HMC), 'starting_params'),
    ('starting_params-continue_run-am', _conf('am', 'starting_params = 1 2', 'continue_run = 1'),
     'continue_run'),
    ('start_point-continue_run-mh', _conf('mh', 'step_size = 0.5', 'start_point = g1 1',
                                          'continue_run = 1'), 'continue_run'),
]


@pytest.mark.parametrize('lines, cause', [case[1:] for case in _REFUSED],
                         ids=[case[0] for case in _REFUSED])
def test_a_refused_fresh_run_leaves_the_run_it_was_told_to_overwrite(tmp_path, monkeypatch,
                                                                    capsys, lines, cause):
    """``pybnf -c x.conf -o`` over an earlier run. The conf is one the docs say is refused when
    the run starts, so it must end with an error that names the cause, and every file of the
    earlier run must still be there, byte for byte."""
    out = _earlier_run(tmp_path)
    before = _tree(out)
    assert len(before) == 8                                            # the premise
    _write(tmp_path, lines)
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True) == 1
    said = capsys.readouterr().out
    assert 'Error:' in said and cause in said[said.index('Error:'):], said
    assert 'unknown error' not in said
    assert _tree(out) == before


def test_an_accepted_fresh_run_does_overwrite_the_earlier_run(tmp_path, monkeypatch):
    """The control for the test above: the same earlier run, the same flag, a conf the docs say
    is accepted. The earlier run's results are gone and the new run's are in their place, so
    an unchanged tree above is the refusal's doing and not something -o leaves alone anyway.
    adaptive_files/ is not one of the folders a fresh run clears."""
    out = _earlier_run(tmp_path)
    before = _tree(out)
    _write(tmp_path, _conf('dream'))
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    after = _tree(out)
    assert os.path.join('Simulations', 'marker') not in after
    assert os.path.join('Results', 'Histograms', 'earlier_g1.txt') not in after
    assert after[os.path.join('Results', 'samples.txt')] != before[os.path.join('Results',
                                                                               'samples.txt')]
    assert after['alg_finished.bp'] != before['alg_finished.bp']
    rows = _sample_rows(tmp_path)
    assert len(rows) == 4 * len(_recorded(40, 10, 1))                  # iterations 11..40
    for name in ('MLE_params.txt', 'diff.txt', 'diffMatrix.txt'):
        key = os.path.join('adaptive_files', name)
        assert after[key] == before[key]


# =============================================================================================
# hmc through pybnf.main. Rounds 1-5 drove the five burn-in samplers through main and checked
# hmc at the configuration only. hmc overrides run(), so main's new end-of-run check
# (empty_result_error) meets a sampler that never touched burn_in, sample_every, the trajectory
# or the iteration counters that check reads.
# =============================================================================================

def test_an_hmc_run_ends_normally_with_the_draws_its_conf_asks_for(tmp_path, monkeypatch,
                                                                  capsys):
    """burn_in is left at its default of 10000 against max_iterations = 5, which every other
    sampler refuses; hmc does not read it (docs/config_keys.rst, burn_in). The run must be
    accepted, end with "Fitting complete", and leave population_size * num_samples draws, each
    inside the box of its uniform prior."""
    pytest.importorskip('blackjax')
    _write(tmp_path, _HEAD + ['job_type = hmc', 'max_iterations = 5', 'population_size = 3',
                              'num_warmup = 30', 'num_samples = 17'])
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    said = capsys.readouterr().out
    assert 'Fitting complete' in said and 'Error' not in said
    rows = _sample_rows(tmp_path)
    assert len(rows) == 3 * 17
    draws = np.array([[float(x) for x in row[2:]] for row in rows])
    assert draws.shape == (51, 2) and np.all(np.abs(draws) <= 10.0)
    assert (tmp_path / 'out' / 'Results' / 'credible68.0_final.txt').exists()


# =============================================================================================
# continue_run through two real runs (#1013, #1014). Earlier rounds wrote MLE_params.txt by
# hand and drove the algorithm object. Here a first am run writes it, and a second run of the
# same conf plus "continue_run = 1" reads it; the parameters are of three prior families and
# declared out of name order, so a value matched by sorted name instead of declaration order
# lands on the wrong parameter.
# =============================================================================================

_ORDER = ['edition = 2', 'objective = gaussian, mean = 0 0 0, variance = 1 1 1',
          'uniform_var = z3 -10 10', 'loguniform_var = m2 0.01 100', 'normal_var = a1 0 5',
          'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000',
          'job_type = am', 'population_size = 3', 'max_iterations = 30', 'burn_in = 5',
          'adaptive = 5', 'sample_every = 1', 'step_size = 0.3']
_DECLARED = ['z3', 'm2', 'a1']


def _trajectory(tmp_path):
    """{row name: {parameter: value}} of sorted_params_final.txt, by the file's own header."""
    lines = (tmp_path / 'out' / 'Results' / 'sorted_params_final.txt').read_text().splitlines()
    names = lines[0].lstrip('#').split()[2:]
    return {row[0]: dict(zip(names, map(float, row[2:])))
            for row in (line.split() for line in lines[1:])}


def test_continue_run_starts_a_second_run_where_the_first_one_says_it_ended(tmp_path,
                                                                           monkeypatch, capsys):
    _write(tmp_path, _ORDER)
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    mle = np.loadtxt(tmp_path / 'out' / 'adaptive_files' / 'MLE_params.txt')
    assert mle.shape == (3,)
    # Which parameter each of the three values belongs to is not taken on trust: read in
    # declaration order they must be a point the first run evaluated, and read in sorted
    # order (a1, m2, z3) they must not.
    first = _trajectory(tmp_path)
    by_declaration = dict(zip(_DECLARED, mle))

    def evaluated(point):
        return any(all(np.isclose(row[name], value, rtol=1e-9, atol=0)
                       for name, value in point.items()) for row in first.values())
    assert evaluated(by_declaration)
    assert not evaluated(dict(zip(sorted(_DECLARED), mle)))            # the oracle can tell

    _write(tmp_path, _ORDER + ['continue_run = 1'])
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    second = _trajectory(tmp_path)
    starts = {name: row for name, row in second.items() if name.startswith('iter0run')}
    assert sorted(starts) == ['iter0run0', 'iter0run1', 'iter0run2']
    for row in starts.values():
        for name in _DECLARED:
            assert row[name] == pytest.approx(by_declaration[name], rel=1e-9)

    # #1014: the record of where the fit began names the key, on every row.
    text = (tmp_path / 'out' / 'Results' / 'start_point.txt').read_text().splitlines()
    rows = {row[0]: row for row in (line.split('\t') for line in text
                                    if line and not line.startswith('#'))}
    for name in _DECLARED:
        assert rows[name][2] == 'continue_run', rows[name]
        assert float(rows[name][1]) == pytest.approx(by_declaration[name], rel=1e-9)
    assert rows['starts_pinned'][1] == '1'

    # #1013: a starting_params line put back beside continue_run = 1 is refused, and the two
    # runs' files (adaptive_files included) are as the second run left them.
    before = _tree(tmp_path / 'out')
    _write(tmp_path, _ORDER + ['continue_run = 1', 'starting_params = 1 1 1'])
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True) == 1
    said = capsys.readouterr().out
    assert 'starting_params' in said and 'continue_run' in said
    assert _tree(tmp_path / 'out') == before


# =============================================================================================
# Finding 1 (message; sibling of round 3's "word a refused resume for -r"): the end-of-run
# error of a RESUMED run gives the fresh run's advice. Round 3 made the refusal of a resume say
# "A resumed run keeps the settings it was started with; the config file is not read for them"
# and drop "lower burn_in", because a resumed run cannot follow it. The error a resumed run
# ends with when it again records no draw still says "Give the run more time (wall_time_fit),
# or lower burn_in or sample_every", right under "Resume it with -r N to continue sampling".
# Doing both, which is how the two lines read together, changes nothing: the resumed run keeps
# the burn_in (and the wall_time_fit) it was pickled with.
# =============================================================================================

# Author edit (review round 6): xfail removed with the fix.
def test_the_no_draw_error_of_a_resumed_run_gives_advice_a_resumed_run_can_follow(
        tmp_path, monkeypatch, capsys):
    """burn_in 60, max_iterations 100, sample_every 3. The run is stopped in its burn-in, and
    resumed with -r 2 under the same budget, so it is stopped in its burn-in again; the error
    it ends with is the one read here.

    If that error advises lowering burn_in, the advice is followed: burn_in = 2 in x.conf, and
    the resume the same error offers, with no budget. Had the advice been followed by the run,
    it would record every third iteration from where it resumed (about iteration 10) to 104,
    some 30 per chain. It records the iterations after 60 only: 63, 66, ..., 102, fourteen."""
    lines = _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 100',
                     'burn_in = 60', 'sample_every = 3', 'backup_every = 1']
    _write(tmp_path, lines)
    assert _main(monkeypatch, tmp_path, overwrite=True, budget_checks=30) == 1
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, '-r', '2', budget_checks=30) == 1
    said = capsys.readouterr().out
    assert _sample_rows(tmp_path) == []                               # the premise: still none
    error = said[said.index('Error:'):]
    assert '-r N' in error                                            # it does offer a resume
    # Author edit (review round 6): the advice to change burn_in is now given for a fresh run,
    # the only kind that reads it, so check that and follow it as given: a fresh run with
    # burn_in = 2 and no budget records iterations 3, 6, ..., 99 on each of its four chains.
    advice = [line for line in error.splitlines() if '->' in line and 'burn_in' in line]
    assert advice and all('fresh run' in line for line in advice), advice
    _write(tmp_path, [line.replace('burn_in = 60', 'burn_in = 2') for line in lines])
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    assert len(_sample_rows(tmp_path)) == 4 * len(_recorded(100, 2, 3)) == 4 * 33


# =============================================================================================
# Finding 2 (message; the same sibling): the bootstrap refusal a resumed run meets after its
# fit (#935) is worded for a fresh run. A run started with "bootstrap = N" before this change
# and resumed after it finishes its fit and is then told "This config file sets
# 'bootstrap = 1'" and "Remove the 'bootstrap' line", whatever the config file says: the
# setting is the pickled run's. Round 3 corrected exactly this for beta ("The run being resumed
# was started with ..."); the bootstrap refusal has one wording for both.
# =============================================================================================

def _backup_at_the_start(tmp_path, monkeypatch, lines):
    """Pickle a just-started run of ``lines`` into out/alg_backup.bp, as the run would have."""
    import pickle
    from pybnf import config, parse
    from pybnf.pybnf import _create_algorithm
    monkeypatch.chdir(tmp_path)
    conf = config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))
    alg = _create_algorithm(conf)
    os.makedirs(alg.res_dir)
    os.makedirs(alg.sim_dir)
    pending = alg.start_run()
    with open(tmp_path / 'out' / 'alg_backup.bp', 'wb') as f:
        pickle.dump((alg, pending), f)


# Author edit (review round 6): xfail removed with the fix.
def test_the_bootstrap_refusal_of_a_resumed_run_does_not_blame_the_config_file(
        tmp_path, monkeypatch, capsys):
    """The backup holds a dream run started with bootstrap = 1. The user has since done what
    the refusal says: x.conf has no bootstrap line. Resumed, the fit runs to its end (iterations
    11..40 from each of 4 chains) and stops before the first replicate, as documented; what it
    says then must not be about a line of a file that does not have it."""
    lines = _conf('dream')
    _backup_at_the_start(tmp_path, monkeypatch, lines + ['bootstrap = 1'])
    _write(tmp_path, lines)
    assert 'bootstrap' not in (tmp_path / 'x.conf').read_text()
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, '-r') == 1
    said = capsys.readouterr().out
    assert len(_sample_rows(tmp_path)) == 4 * len(_recorded(40, 10, 1))   # the fit finished
    assert not (tmp_path / 'out' / 'Results-boot0').exists()              # no replicate ran
    error = said[said.index('Error:'):]
    assert 'bootstrap' in error                                           # it names the cause
    assert 'This config file sets' not in error                           # the file does not
    assert "Remove the 'bootstrap' line" not in error                     # there is none
