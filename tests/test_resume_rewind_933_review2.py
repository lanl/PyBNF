"""Independent review (second) of #933 after fa367cce: cases the author's and the first
reviewer's tests do not reach.

* A resume that is stopped before it runs (the cluster fails to start), and then resumed
  successfully, ends with the rows of one uninterrupted run of the same length. The earlier
  test only showed that the failed attempt leaves the files whole.
* An optimizer bootstrap with bootstrap_max_obj, interrupted in a retry of a rejected
  replicate, ends with the rows of an uninterrupted run, and with one header.
* A bootstrap whose finished run is resumed again (#845's first case) keeps one row per
  replicate.
* A run interrupted during its refine (#843, open): strict xfail, to show that the bootstrap
  duplicate fa367cce fixes is not fixed on this path, and that its result is wrong.

The oracle throughout is an uninterrupted run with the same seed, compared row for row; it
does not go through the rewind.

Author edit: adopted unchanged into tests/. The reviewer's other finding, that an older
bootstrap backup was refused although no row was past its replicate, is tested in
tests/test_resume_rewind_933.py.
"""
import pickle

import pytest

from . import lwf_harness as L

# Every test here runs objective = expression, which compiles its math with the optional petab
# extra; the dependency-floors CI leg has no petab.
pytestmark = pytest.mark.petab

_EXTRA = {'mh': ['step_size = 0.5'], 'pt': ['beta_range = 0.5 1', 'exchange_every = 3'],
          'am': ['adaptive = 10']}


def _conf(job_type, max_iterations, backup_every=20):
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
    """Each appended file's data rows, sorted. diagnostics.txt without its total_evaluations
    column, which depends on the order the chains' results come back in, not on the draws."""
    results = folder / 'out' / 'Results'
    files = [results / 'samples.txt']
    files += sorted((results / 'A_MCMC' / 'Runs').glob('*.txt'))
    rows = {p.name: sorted(_data(p)) for p in files if p.is_file()}
    diagnostics = results / 'diagnostics.txt'
    if diagnostics.is_file():
        rows['diagnostics.txt'] = sorted(
            '\t'.join(r.split('\t')[:1] + r.split('\t')[2:]) for r in _data(diagnostics))
    return rows


@pytest.mark.parametrize('job_type', sorted(_EXTRA))
def test_a_resume_that_failed_to_start_then_resumes_to_the_rows_of_one_run(
        tmp_path, monkeypatch, job_type):
    from pybnf import pybnf as pybnf_main
    folder, straight = tmp_path / 'run', tmp_path / 'straight'
    assert _run(monkeypatch, folder, _conf(job_type, 100)) == 0

    class NoCluster:
        def __init__(self, *args, **kwargs):
            raise OSError('the scheduler did not start')
    with monkeypatch.context() as m:
        m.setattr(pybnf_main, 'Cluster', NoCluster)
        assert _run(m, folder, _conf(job_type, 100), '-r', '40', overwrite=False) == 1
    assert _run(monkeypatch, folder, _conf(job_type, 100), '-r', '40', overwrite=False) == 0
    assert _run(monkeypatch, straight, _conf(job_type, 140)) == 0
    expected = _rows(straight)
    assert expected['samples.txt']
    assert _rows(folder) == expected


# Optimizer bootstraps ------------------------------------------------------------------------

_LINE = [(0, 1), (1, 3), (2, 5), (3, 7)]


def _bootstrap_conf(folder, *extra):
    data = folder / 'line.exp'
    data.write_text('# x\ty\n' + ''.join('%d\t%d\n' % row for row in _LINE))
    return ['edition = 2', 'objective = expression', 'expression = 0.5*(y - (m*x + b))^2',
            'data = %s' % data, 'job_type = de', 'uniform_var = m -5 5', 'uniform_var = b -5 5',
            'population_size = 5', 'max_iterations = 3', 'bootstrap = 3', 'backup_every = 1',
            'output_dir = out', 'random_seed = 1', 'verbosity = 0'] + list(extra)


def _bootstrap_rows(folder):
    return (folder / 'out' / 'Results' / 'bootstrapped_parameter_sets.txt').read_text().splitlines()


def test_a_bootstrap_interrupted_in_a_retried_replicate_resumes_to_the_rows_of_one_run(
        tmp_path, monkeypatch):
    """bootstrap_max_obj = 2 rejects replicate 2's first fit (objective 7.9 with this seed), so
    it is fitted again. The run is stopped in that second fit, after a checkpoint."""
    from pybnf.algorithms import base
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    straight.mkdir(), resumed.mkdir()
    extra = ('bootstrap_max_obj = 2',)
    assert _run(monkeypatch, straight, _bootstrap_conf(straight, *extra)) == 0
    expected = _bootstrap_rows(straight)
    assert [r.split()[0] for r in expected[1:]] == ['bootstrap_run_%d' % i for i in range(3)]

    record = base.Algorithm._record_result_and_decide
    seen = [0]

    def interrupted(self, res):
        if self.bootstrap_number == 2 and self.bootstrap_attempt >= 1 and not self.refine:
            seen[0] += 1
            if seen[0] == 8:
                raise KeyboardInterrupt
        return record(self, res)
    with monkeypatch.context() as m:
        m.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
        assert _run(m, resumed, _bootstrap_conf(resumed, *extra)) == 1
    assert seen[0] == 8          # stopped where intended: in the retry of replicate 2
    with open(resumed / 'out' / 'alg_backup.bp', 'rb') as f:
        alg, _ = pickle.load(f)
    assert (alg.bootstrap_number, alg.bootstrap_attempt) == (2, 1)
    assert _run(monkeypatch, resumed, _bootstrap_conf(resumed, *extra), '-r', '0',
                overwrite=False) == 0
    assert _bootstrap_rows(resumed) == expected


def test_a_finished_bootstrap_resumed_again_keeps_one_row_per_replicate(tmp_path, monkeypatch):
    """#845's first case: a finished bootstrap leaves its last replicate's alg_backup.bp, and
    the next -r 0 finishes that replicate again. Its row must not be written a second time."""
    folder = tmp_path / 'run'
    folder.mkdir()
    assert _run(monkeypatch, folder, _bootstrap_conf(folder)) == 0
    first = _bootstrap_rows(folder)
    assert (folder / 'out' / 'alg_backup.bp').exists()
    for _ in range(2):
        assert _run(monkeypatch, folder, _bootstrap_conf(folder), '-r', '0',
                    overwrite=False) == 0
        assert _bootstrap_rows(folder) == first


@pytest.mark.xfail(strict=True, reason='#843: a run resumed from a refiner backup runs every '
                                       'bootstrap replicate with the refiner from replicate 0, '
                                       'and writes them below the rows already there')
def test_a_bootstrap_interrupted_in_a_replicate_refine_resumes_to_the_rows_of_one_run(
        tmp_path, monkeypatch):
    from pybnf import pybnf as P
    from pybnf.algorithms import base
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    straight.mkdir(), resumed.mkdir()
    assert _run(monkeypatch, straight, _bootstrap_conf(straight, 'refine = 1')) == 0
    expected = _bootstrap_rows(straight)

    refine, record = P._refine_best_fit, base.Algorithm._record_result_and_decide
    state = {'calls': 0, 'armed': False, 'seen': 0}

    def counted(config, alg, cluster, debug):
        state['calls'] += 1
        state['armed'] = state['calls'] == 3          # replicate 1's refine
        try:
            return refine(config, alg, cluster, debug)
        finally:
            state['armed'] = False

    def interrupted(self, res):
        if state['armed'] and self.refine:
            state['seen'] += 1
            if state['seen'] == 6:                    # after the refiner's first checkpoint
                raise KeyboardInterrupt
        return record(self, res)
    with monkeypatch.context() as m:
        m.setattr(P, '_refine_best_fit', counted)
        m.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
        assert _run(m, resumed, _bootstrap_conf(resumed, 'refine = 1')) == 1
    assert _run(monkeypatch, resumed, _bootstrap_conf(resumed, 'refine = 1'), '-r', '0',
                overwrite=False) == 0
    assert _bootstrap_rows(resumed) == expected
