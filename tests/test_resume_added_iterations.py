"""The iterations ``-r N`` adds to a run are not lost when it ends early or is resumed again.

Two ways they were:

* a run extended with ``-r N`` that ended, or was stopped, before its next checkpoint left the
  checkpoint it was loaded from, with the old ``max_iterations``. Another ``-r N`` then counted
  from there, and a bare ``-r`` finished the run without the N iterations;
* an ``sa`` chain restarted by ``-r N`` was never run if the first result of the resumed run
  ended the only other chain still running.

The runs go through ``main()``. The jobs are scored in this process and handed back in a fixed
order, so nothing depends on timing. The oracles are iteration numbers and job names worked out
by hand, and the same run made in one piece.
"""
import errno
import pickle
import re

import pytest

from pybnf.algorithms import Result, core
from pybnf.algorithms.base import Algorithm

from . import lwf_harness as L
from .integration_harness import FakeAsCompleted, FakeClient

# The scores come from the test (see _run); this only gives the run an objective to load.
NLL = 'def nll(params, data):\n    return 0.0\n'

SAMPLER = ['burn_in = 4', 'sample_every = 1']
OWN = {
    'mh': SAMPLER + ['step_size = 0.5'],
    'pt': SAMPLER + ['beta_range = 0.5 1', 'exchange_every = 5'],
    'am': SAMPLER + ['adaptive = 4'],
    'dream': SAMPLER,
    'p_dream': SAMPLER,
    'sa': ['step_size = 0.5'],
    'de': ['stop_tolerance = 0'],
    'ade': ['stop_tolerance = 0'],
    'pso': [],
    'ss': [],
    'cmaes': [],
    'sim': ['n_starts = 2'],
    'powell': ['n_starts = 2'],
}

# So that a run of 12 iterations writes a checkpoint and an extension of 2 or 4 does not. powell
# runs about 35 simulations an iteration for each start, ss 12 and its local searches, and the
# dream samplers fewer than one a chain.
BACKUP_EVERY = {'powell': 90, 'ss': 20, 'dream': 4, 'p_dream': 5}


class _Cluster:
    def __init__(self, *args, **kwargs):
        self.client = FakeClient()

    def teardown(self):
        pass


def _numbers(name):
    return [int(n) for n in re.findall(r'\d+', name)]


def _by_chain(name):
    """Every result of run 0 before any of run 1."""
    return _numbers(name)[::-1]


def _rosenbrock(pset):
    x, y = pset['x'], pset['y']
    return (1 - x) ** 2 + 100 * (y - x ** 2) ** 2


def _run(monkeypatch, folder, lines, *flags, score=_rosenbrock, order=_numbers, interrupt=None):
    """main() on ``lines``: its exit code, the names of the jobs it ran, and how many checkpoints
    it wrote as it went. Of the results that are ready, the one ``order`` puts first is handed
    back next. ``interrupt`` is the name of a job at which the user presses Ctrl-C."""
    from pybnf import pybnf as pybnf_main
    ran, checkpoints = [], []

    class Ordered(FakeAsCompleted):
        def __next__(self):
            self._queue.sort(key=lambda f: order(f.result().pset.name))
            future, result = super().__next__()
            if result.pset.name == interrupt:
                raise KeyboardInterrupt
            return future, result

    def run_job(job, *args, **kwargs):
        ran.append(job.params.name)
        result = Result(job.params, {}, job.job_id)
        result.score = score(job.params)
        return result

    def backup(self, *args):
        checkpoints.append(1)
        return original(self, *args)

    original = Algorithm.backup
    folder.mkdir(exist_ok=True)
    (folder / 'nll.py').write_text(NLL)
    (folder / 'fit.conf').write_text('\n'.join(lines) + '\n')
    with monkeypatch.context() as m:
        m.setattr(pybnf_main, 'Cluster', _Cluster)
        m.setattr(core, 'as_completed', Ordered)
        m.setattr(core, 'run_job', run_job)
        m.setattr(Algorithm, 'backup', backup)
        code = L.run_main(m, folder, folder / 'fit.conf', *flags, overwrite='-r' not in flags)
    return code, ran, len(checkpoints)


def _conf(job_type, max_iterations, *extra, backup_every=None, population_size=4):
    backup_every = backup_every or BACKUP_EVERY.get(job_type, 10)
    return ['edition = 2', 'objective = callable', 'callable = nll.py:nll',
            'job_type = %s' % job_type, 'uniform_var = x -5 5', 'uniform_var = y -5 10',
            'max_iterations = %d' % max_iterations, 'population_size = %d' % population_size,
            'random_seed = 1', 'output_dir = out', 'backup_every = %d' % backup_every,
            'verbosity = 0', *OWN[job_type], *extra]


def _last_iteration(folder, ran):
    """The highest iteration among the names of the jobs a run made, leaving out the local
    searches of ``ss``, which count their own. powell's names have none, so for it the iterations
    in multistart_summary.txt."""
    if ran[0].startswith('powell'):
        with open(folder / 'out' / 'Results' / 'multistart_summary.txt') as f:
            # rank, start, objective, iterations, evaluations, reason
            return max(int(line.split('\t')[3]) for line in f if line[0].isdigit())
    numbered = [re.search(r'(?:iter|gen)(\d+)', name) for name in ran if not name.startswith('ls')]
    return max(int(found.group(1)) for found in numbered if found)


def _sampled_iterations(folder):
    with open(folder / 'out' / 'Results' / 'samples.txt') as f:
        return sorted(_numbers(line.split('\t')[0])[:2] for line in f if not line.startswith('#'))


@pytest.mark.parametrize('job_type', sorted(OWN))
def test_a_run_extended_twice_makes_both_extensions(tmp_path, monkeypatch, job_type):
    """12 iterations, then ``-r 2`` twice, with too few results in either extension for a
    checkpoint. It is to reach the last iteration of a run of 16. It ended at that of a run of
    14. (powell: 6, 8 and 10. It has solved this problem by iteration 13.)"""
    first = 6 if job_type == 'powell' else 12
    extended, straight = tmp_path / 'extended', tmp_path / 'straight'
    code, ran, checkpoints = _run(monkeypatch, extended, _conf(job_type, first))
    assert code == 0 and checkpoints > 0
    reached = [_last_iteration(extended, ran)]
    for _ in range(2):
        code, ran, checkpoints = _run(monkeypatch, extended, _conf(job_type, first), '-r', '2')
        assert code == 0 and checkpoints == 0
        reached.append(_last_iteration(extended, ran))
    assert reached == [reached[0], reached[0] + 2, reached[0] + 4]
    code, ran, _ = _run(monkeypatch, straight, _conf(job_type, first + 4))
    assert code == 0 and _last_iteration(straight, ran) == reached[-1]
    if job_type in ('mh', 'am', 'dream', 'p_dream'):
        assert _sampled_iterations(extended) == [
            [n, chain] for n in range(5, 17) for chain in range(4)]
    if job_type in ('mh', 'pt', 'am', 'dream', 'p_dream'):
        assert _sampled_iterations(extended) == _sampled_iterations(straight)


@pytest.mark.parametrize('job_type', ['mh', 'de', 'sim'])
def test_an_extension_stopped_before_its_first_checkpoint_is_finished_by_a_bare_resume(
        tmp_path, monkeypatch, job_type):
    """A run of 12 iterations is extended by 2, then by 2 more, which Ctrl-C stops at the first
    result. ``-r`` alone is then to finish the run of 16. It refused, saying that the run had
    already finished."""
    code, ran, _ = _run(monkeypatch, tmp_path, _conf(job_type, 12))
    assert code == 0
    end = _last_iteration(tmp_path, ran)
    first = _run(monkeypatch, tmp_path, _conf(job_type, 12), '-r', '2')
    assert first[0] == 0 and _last_iteration(tmp_path, first[1]) == end + 2
    stopped = _run(monkeypatch, tmp_path, _conf(job_type, 12), '-r', '2',
                   interrupt=min(first[1][:4], key=_numbers))
    assert stopped[0] == 1 and stopped[2] == 0
    code, ran, _ = _run(monkeypatch, tmp_path, _conf(job_type, 12), '-r')
    assert code == 0 and _last_iteration(tmp_path, ran) == end + 4


def _files(folder):
    return {path: path.read_bytes() for path in folder.rglob('*') if path.is_file()}


def _full_disk(obj, file):
    file.write(b'part of a backup')
    raise OSError(errno.ENOSPC, 'No space left on device')


@pytest.mark.parametrize('cause', ['the file cannot be opened', 'the disk fills up'])
def test_an_extension_that_cannot_be_saved_is_refused_and_changes_nothing(
        tmp_path, monkeypatch, capsys, cause):
    lines = _conf('mh', 12)
    assert _run(monkeypatch, tmp_path, lines)[0] == 0
    in_the_way = tmp_path / 'out' / 'alg_backup_temp.bp'
    before = _files(tmp_path / 'out')
    capsys.readouterr()
    with monkeypatch.context() as m:
        if cause == 'the disk fills up':
            m.setattr(pickle, 'dump', _full_disk)
        else:
            in_the_way.mkdir()
        code, ran, _ = _run(monkeypatch, tmp_path, lines, '-r', '2')
    assert code == 1 and ran == [] and _files(tmp_path / 'out') == before
    said = ' '.join(capsys.readouterr().out.split())
    assert 'could not save the run with the iterations you added to it' in said
    if in_the_way.exists():
        in_the_way.rmdir()
    code, ran, _ = _run(monkeypatch, tmp_path, lines, '-r', '2')
    assert code == 0 and _last_iteration(tmp_path, ran) == 13          # iterations 0 to 13 are 14
    assert _sampled_iterations(tmp_path) == [[n, c] for n in range(5, 15) for c in range(4)]


def test_a_backup_with_nothing_to_submit_is_refused(tmp_path, monkeypatch, capsys):
    """A run that stopped with nothing left to try can have a checkpoint like this. ``-r 2`` took
    it for a new run, and started again from generation 0."""
    lines = _conf('de', 12)
    assert _run(monkeypatch, tmp_path, lines)[0] == 0
    finished = tmp_path / 'out' / 'alg_finished.bp'
    with open(finished, 'rb') as f:
        alg, pending = pickle.load(f)
    assert len(pending) == 4
    with open(finished, 'wb') as f:
        pickle.dump((alg, []), f)
    before = _files(tmp_path / 'out')
    capsys.readouterr()
    code, ran, _ = _run(monkeypatch, tmp_path, lines, '-r', '2')
    assert code == 1 and ran == [] and _files(tmp_path / 'out') == before
    said = ' '.join(capsys.readouterr().out.split())
    assert 'no parameter set was waiting to be evaluated' in said


# Two sa chains. Chain 0 only goes downhill, so it never cools and ends at max_iterations. Each
# result of chain 1 is uphill by so little that it is accepted, which cools it by 1, from 1 to
# past beta_max = 3.5 at its fourth result.
def _sa(max_iterations, backup_every):
    return _conf('sa', max_iterations, 'beta = 1', 'cooling = 1', 'beta_max = 3.5',
                 backup_every=backup_every, population_size=2)


def _down_and_up(pset):
    iteration, chain = _numbers(pset.name)
    return iteration * 1e-12 if chain else -iteration


def test_a_restarted_sa_chain_runs_when_the_other_chain_ends_first(tmp_path, monkeypatch):
    """The checkpoint, after 8 of the 9 results, has chain 0 finished and the last result of
    chain 1 still to come. ``-r 3`` is to run that one and iterations 5 to 7 of chain 0. It ran
    that one and ended, with exit code 0. ``-r 2`` after that adds iterations 8 and 9."""
    def run(folder, lines, *flags):
        code, ran, _ = _run(monkeypatch, tmp_path / folder, lines, *flags, score=_down_and_up,
                            order=_by_chain)
        assert code == 0
        return ran
    chain_0, chain_1 = ['iter%drun0' % n for n in range(10)], ['iter%drun1' % n for n in range(4)]
    assert sorted(run('run', _sa(5, 4))) == sorted(chain_0[:5] + chain_1)
    assert run('run', _sa(5, 4), '-r', '3') == chain_1[3:] + chain_0[5:8]
    assert run('run', _sa(5, 4), '-r', '2') == chain_1[3:] + chain_0[5:10]
    assert sorted(run('straight', _sa(10, 4))) == sorted(chain_0 + chain_1)


def test_a_bare_resume_does_not_restart_a_finished_sa_chain(tmp_path, monkeypatch):
    """Ctrl-C while chain 1 was still running and chain 0 had finished. ``-r`` alone gave chain 0
    another iteration, past max_iterations."""
    code, _, _ = _run(monkeypatch, tmp_path, _sa(5, 1), score=_down_and_up, order=_by_chain,
                      interrupt='iter2run1')
    assert code == 1
    code, ran, _ = _run(monkeypatch, tmp_path, _sa(5, 1), '-r', score=_down_and_up,
                        order=_by_chain)
    assert code == 0 and ran == ['iter1run1', 'iter2run1', 'iter3run1']
