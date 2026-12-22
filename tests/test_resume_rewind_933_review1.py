"""Independent review of the #933 resume rewind: cases the author's tests do not reach.

The author's interrupted-run test makes its "interruption" by renaming a finished backup. Here
the run is stopped part-way through a generation, as a Ctrl-C or a killed job stops it, and
resumed with -r 0. The oracle is stronger than a row count: each chain's proposals and accept
draws come from its own pickled Generator, so a resumed run must end with exactly the rows of
an uninterrupted run with the same seed, row for row (compared as multisets, because chains
complete in dask's order).

The row-aligned sidecars (constraint_samples.txt, log_likelihood.txt) need a model with
constraints or a per-point likelihood, which objective = expression does not have, so the
test makes the run write them the way such a run does (sample_pset writes them from the
per-chain caches the accept step fills), with rows that carry the draw's own x and y, so that
alignment can be checked row by row.

The last test reproduced a review finding, as a strict xfail: a resume of a finished run that
stopped before it started (Ctrl-C while the cluster starts) had already cut the finished run's
samples.txt back to its last checkpoint. Author edit: the cut now waits until just before the
run starts, so the xfail marker is removed, and the test also covers a cluster that fails to
start with an error.
"""

import numpy as np
import pytest

from . import lwf_harness as L

# Every test here runs objective = expression, which compiles its math with the optional petab
# extra; the dependency-floors CI leg has no petab.
pytestmark = pytest.mark.petab

_EXTRA = {'mh': ['step_size = 0.5'], 'pt': ['beta_range = 0.5 1', 'exchange_every = 3'],
          'dream': [], 'p_dream': [], 'am': ['adaptive = 10']}


def _conf(job_type, max_iterations, backup_every):
    return ['edition = 2', 'objective = expression',
            'expression = 0.5*((x - 1)/0.5)^2 + 0.5*((y - 3)/0.5)^2',
            'job_type = %s' % job_type, 'uniform_var = x -5 5', 'uniform_var = y -5 10',
            'max_iterations = %d' % max_iterations, 'burn_in = 30', 'sample_every = 2',
            'population_size = 4', 'random_seed = 1', 'output_dir = out',
            'backup_every = %d' % backup_every, 'verbosity = 0'] + _EXTRA[job_type]


def _run(monkeypatch, folder, lines, *flags, overwrite=True):
    folder.mkdir(exist_ok=True)
    (folder / 'fit.conf').write_text('\n'.join(lines) + '\n')
    return L.run_main(monkeypatch, folder, folder / 'fit.conf', *flags, overwrite=overwrite)


def _data(path):
    with open(path) as f:
        return [line for line in f if line.strip() and not line.startswith('#')]


def _rows(folder):
    """Each appended file's data rows, sorted, by name."""
    results = folder / 'out' / 'Results'
    files = [results / name for name in ('samples.txt', 'constraint_samples.txt',
                                         'log_likelihood.txt')]
    files += sorted((results / 'A_MCMC' / 'Runs').glob('*.txt'))
    return {p.name: sorted(_data(p)) for p in files if p.is_file()}


def _interrupt_on(monkeypatch, k):
    """Raise KeyboardInterrupt out of the run loop as it takes its k-th result."""
    from pybnf.algorithms import base
    record = base.Algorithm._record_result_and_decide
    seen = [0]

    def interrupted(self, res):
        seen[0] += 1
        if seen[0] == k:
            raise KeyboardInterrupt
        return record(self, res)
    monkeypatch.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
    return lambda: monkeypatch.setattr(base.Algorithm, '_record_result_and_decide', record)


@pytest.mark.parametrize('backup_every', [1, 7])
@pytest.mark.parametrize('job_type', sorted(_EXTRA))
def test_a_run_interrupted_mid_generation_resumes_to_the_rows_of_an_uninterrupted_run(
        tmp_path, monkeypatch, job_type, backup_every):
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    assert _run(monkeypatch, straight, _conf(job_type, 100, backup_every)) == 0
    # Past the first draw (iteration 32) and mid-generation; dream skips the simulation of a
    # proposal that leaves the box, so it reaches fewer results in 100 iterations.
    undo = _interrupt_on(monkeypatch, 4 * (45 if 'dream' in job_type else 63) + 3)
    assert _run(monkeypatch, resumed, _conf(job_type, 100, backup_every)) == 1
    undo()
    cut = _rows(resumed)
    assert 0 < len(cut['samples.txt']) < len(_rows(straight)['samples.txt'])
    assert _run(monkeypatch, resumed, _conf(job_type, 100, backup_every), '-r', '0',
                overwrite=False) == 0
    assert _rows(resumed) == _rows(straight)


@pytest.mark.parametrize('job_type', sorted(_EXTRA))
def test_a_resumed_run_resumed_again_has_the_rows_of_one_run(tmp_path, monkeypatch, job_type):
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    assert _run(monkeypatch, resumed, _conf(job_type, 100, 20)) == 0
    assert _run(monkeypatch, resumed, _conf(job_type, 100, 20), '-r', '40', overwrite=False) == 0
    assert _run(monkeypatch, resumed, _conf(job_type, 100, 20), '-r', '30', overwrite=False) == 0
    assert _run(monkeypatch, straight, _conf(job_type, 170, 20)) == 0
    assert _rows(resumed) == _rows(straight)


class _Constraint:
    source_line = 'x > 1'

    def penalty(self, simdata):
        return 0


def _write_sidecars(monkeypatch):
    """Make the run keep constraint_samples.txt and log_likelihood.txt as a run with a
    constraint and a per-point likelihood does, through the real sample_pset and
    _write_pointwise_loglik, from caches filled when a chain accepts a move. Each row carries
    the accepted draw's x and y."""
    from pybnf.algorithms.samplers import base
    start_run = base.BayesianAlgorithm.start_run

    def start(self, setup_samples=True):
        self.all_constraints = [_Constraint()]
        self._record_loglik = True
        return start_run(self, setup_samples)

    def constraints(self, simdata, chain):
        p = self.current_pset[chain]
        self.current_constraint_satisfied[chain] = [int(p['x'] > 1), p['x'], p['y']]

    def loglik(self, res, chain):
        self._loglik_ids = self._loglik_ids or ['x', 'y']
        self.current_pointwise_loglik[chain] = [res.pset['x'], res.pset['y']]

    monkeypatch.setattr(base.BayesianAlgorithm, 'start_run', start)
    monkeypatch.setattr(base.BayesianAlgorithm, 'evaluate_constraints', constraints)
    monkeypatch.setattr(base.BayesianAlgorithm, 'record_pointwise_loglik', loglik)


def _aligned(folder):
    results = folder / 'out' / 'Results'
    samples = [line.split('\t') for line in _data(results / 'samples.txt')]
    satisfied = [line.split('\t') for line in _data(results / 'constraint_samples.txt')]
    loglik = [line.split('\t') for line in _data(results / 'log_likelihood.txt')]
    headers = [line for line in open(results / 'log_likelihood.txt') if line.startswith('#')]
    assert len(headers) == 1
    assert len(samples) == len(satisfied) == len(loglik)
    for s, c, g in zip(samples, satisfied, loglik):
        x, y = float(s[2]), float(s[3])
        assert np.allclose([float(c[1]), float(c[2]), float(g[0]), float(g[1])], [x, y, x, y])
    return len(samples)


@pytest.mark.parametrize('job_type', ['mh', 'dream'])
def test_the_sidecars_stay_row_aligned_with_samples_after_an_interrupted_run_resumes(
        tmp_path, monkeypatch, job_type):
    _write_sidecars(monkeypatch)
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    assert _run(monkeypatch, straight, _conf(job_type, 100, 7)) == 0
    undo = _interrupt_on(monkeypatch, 4 * 45 + 3)
    assert _run(monkeypatch, resumed, _conf(job_type, 100, 7)) == 1
    undo()
    assert _run(monkeypatch, resumed, _conf(job_type, 100, 7), '-r', '0', overwrite=False) == 0
    assert _aligned(resumed) == _aligned(straight) > 0
    assert _rows(resumed) == _rows(straight)


def test_a_relative_output_dir_resumed_from_another_directory_is_refused_untouched(
        tmp_path, monkeypatch, capsys):
    """The backup's paths are relative to where the run started. Resumed from elsewhere (its
    conf now naming the folder absolutely), nothing it recorded is found: refused, and the
    run's files are left as they were."""
    first, elsewhere = tmp_path / 'first', tmp_path / 'elsewhere'
    assert _run(monkeypatch, first, _conf('mh', 100, 20)) == 0
    before = _rows(first)
    lines = ['output_dir = %s' % (first / 'out') if line.startswith('output_dir') else line
             for line in _conf('mh', 100, 20)]
    capsys.readouterr()
    assert _run(monkeypatch, elsewhere, lines, '-r', '40', overwrite=False) == 1
    assert 'Results' in capsys.readouterr().out
    assert _rows(first) == before
    assert not (elsewhere / 'out').exists()


@pytest.mark.parametrize('stop', [KeyboardInterrupt, OSError])
@pytest.mark.parametrize('job_type', ['mh', 'am'])
def test_a_resume_that_never_starts_leaves_a_finished_run_whole(tmp_path, monkeypatch, job_type,
                                                                 stop):
    """A finished run of 100 iterations, backup_every 20. The user asks for -r 40 and the
    resume stops before its first simulation (Ctrl-C while the cluster starts; a cluster that
    fails to start is the same). The finished run's samples.txt, and am's combined_params.txt,
    must still be what the run's credible intervals and histograms were made from."""
    from pybnf import pybnf as pybnf_main
    folder = tmp_path / 'run'
    assert _run(monkeypatch, folder, _conf(job_type, 100, 20)) == 0
    before = _rows(folder)

    class Interrupted:
        def __init__(self, *args, **kwargs):
            raise stop
    with monkeypatch.context() as m:
        m.setattr(pybnf_main, 'Cluster', Interrupted)
        assert _run(m, folder, _conf(job_type, 100, 20), '-r', '40', overwrite=False) == 1
    assert _rows(folder) == before
