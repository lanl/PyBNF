"""The draws of an mh or pt run, their diagnostics, and what ``-r`` adds to them do not depend on
which chain's simulations finish first.

Each chain draws from its own generator, and a replica exchange happens only when every chain
has reached it, so the draws of a seeded mh or pt run are the same in any completion order. Two
things were not:

* the diagnostics.txt row of iteration N under pt, which described the draws the max-beta
  replica had when the *last* replica reached N, one or more past N if it was ahead;
* a run extended with ``-r N`` after some chains had finished: each of those recorded its last
  point a second time and, under pt, passed the exchange due there.

What still depends on the order is which draws of the chains that are ahead are already in
samples.txt when a run stops on ``rhat_threshold`` or writes its histograms part way through.

The runs go through ``main()``, with the jobs run in this process and handed back in an order the
test chooses, which is what happens when some chains' simulations are slower. The oracles are
the split-R-hat worked out here from samples.txt, a list of row names written out by hand, and
the same run made in one piece.
"""
import pickle
import re

import numpy as np
import pytest
from scipy import stats

from pybnf import algorithms
from pybnf.algorithms import Result, core
from pybnf.printing import PybnfError

from . import lwf_harness as L
from .integration_harness import FakeAsCompleted, FakeClient

# objective = expression compiles its math with the optional petab extra; the dependency-floors
# CI leg has no petab.
pytestmark = pytest.mark.petab

CHAINS = 4
GAUSSIAN = '0.5*((x - 1)/0.5)^2 + 0.5*((y - 3)/0.5)^2'


class _Cluster:
    def __init__(self, *args, **kwargs):
        self.client = FakeClient()

    def teardown(self):
        pass


def _iteration_and_chain(name):
    return tuple(int(n) for n in re.match(r'iter(\d+)run(\d+)', name).groups())


def _in_step(name):
    return _iteration_and_chain(name)


def _first(chain):
    """Hand back everything ``chain`` can do before any other chain's results."""
    def key(name):
        iteration, index = _iteration_and_chain(name)
        return index != chain, iteration, index
    return key


def _last(chain):
    def key(name):
        iteration, index = _iteration_and_chain(name)
        return index == chain, iteration, index
    return key


def _run(monkeypatch, folder, lines, order, *flags, flat=False, overwrite=True):
    """main() on ``lines``. Of the results that are ready, the one ``order`` puts first is always
    handed back next. The score is the expression's closed form, or 0 with ``flat``."""
    from pybnf import pybnf as pybnf_main

    class Ordered(FakeAsCompleted):
        def __next__(self):
            if not self._queue:
                raise StopIteration
            future = min(self._queue, key=lambda f: order(f.result().pset.name))
            self._queue.remove(future)
            return future, future.result()

    def score(job, *args, **kwargs):
        res = Result(job.params, {}, job.job_id)
        x, y = job.params['x'], job.params['y']
        res.score = 0. if flat else 0.5 * ((x - 1) / 0.5) ** 2 + 0.5 * ((y - 3) / 0.5) ** 2
        return res

    folder.mkdir(exist_ok=True)
    (folder / 'fit.conf').write_text('\n'.join(lines) + '\n')
    with monkeypatch.context() as m:
        m.setattr(pybnf_main, 'Cluster', _Cluster)
        m.setattr(core, 'as_completed', Ordered)
        m.setattr(core, 'run_job', score)
        return L.run_main(m, folder, folder / 'fit.conf', *flags, overwrite=overwrite)


def _conf(job_type, max_iterations, *extra, burn_in=30, sample_every=2):
    own = {'mh': ['step_size = 0.5'], 'pt': ['beta_range = 0.5 1']}[job_type]
    return ['edition = 2', 'objective = expression', 'expression = %s' % GAUSSIAN,
            'job_type = %s' % job_type, 'uniform_var = x -5 5', 'uniform_var = y -5 10',
            'max_iterations = %d' % max_iterations, 'burn_in = %d' % burn_in,
            'sample_every = %d' % sample_every, 'population_size = %d' % CHAINS,
            'random_seed = 1', 'output_dir = out', 'verbosity = 0', *own, *extra]


def _table(path):
    return [line.rstrip('\n').split('\t') for line in open(path)
            if line.strip() and not line.startswith('#')]


def _written(folder):
    """The rows of samples.txt and diagnostics.txt and the final credible intervals. Not the
    total_evaluations column of diagnostics.txt: it counts the results in so far."""
    results = folder / 'out' / 'Results'
    written = {p.name: _table(p) for p in results.glob('credible*_final.txt')}
    assert written
    written['samples.txt'] = sorted(_table(results / 'samples.txt'))
    written['diagnostics.txt'] = [row[:1] + row[2:] for row in _table(results / 'diagnostics.txt')]
    return written


@pytest.mark.parametrize('job_type, extra', [
    ('pt', ['exchange_every = 3']),                          # one replica at the largest beta
    ('pt', ['exchange_every = 7', 'reps_per_beta = 2']),     # two
    ('mh', []),
])
def test_a_seeded_run_writes_the_same_in_any_completion_order(
        tmp_path, monkeypatch, job_type, extra):
    lines = _conf(job_type, 100, *extra)
    written = []
    for i, order in enumerate([_in_step, _first(3), _last(3), _first(0)]):
        assert _run(monkeypatch, tmp_path / str(i), lines, order) == 0
        written.append(_written(tmp_path / str(i)))
    assert [row[0] for row in written[0]['diagnostics.txt']] == [
        str(n) for n in range(20, 101, 10)]
    for other in written[1:]:
        assert other == written[0]


def _split_rhat(draws):
    """Rank-normalized split-R-hat (Vehtari et al. 2021) of ``(chains, draws)``, no ties."""
    n = draws.shape[1] // 2
    halves = np.concatenate([draws[:, :n], draws[:, n:2 * n]])
    z = stats.norm.ppf((stats.rankdata(halves).reshape(halves.shape) - 0.375)
                       / (halves.size + 0.25))

    def rhat(v):
        within = v.var(axis=1, ddof=1).mean()
        return np.sqrt((n - 1) / n + v.mean(axis=1).var(ddof=1) / within)
    return max(rhat(z), rhat(np.abs(z - np.median(z))))


@pytest.mark.parametrize('reps_per_beta, sampled', [(1, [3]), (2, [1, 3])])
def test_the_pt_diagnostics_row_of_iteration_n_describes_the_first_n_draws(
        tmp_path, monkeypatch, reps_per_beta, sampled):
    """The R-hat of row N is the one worked out here from the draws samples.txt holds for
    iterations N/2 + 1 to N, with the max-beta replicas as far ahead of the others as the
    exchanges let them be. The target is flat, so every proposal is accepted, no draw repeats
    another, and the ranks have no ties."""
    lines = _conf('pt', 100, 'exchange_every = 7', 'reps_per_beta = %d' % reps_per_beta,
                  burn_in=0, sample_every=1)

    def sampled_first(name):
        iteration, index = _iteration_and_chain(name)
        return index not in sampled, iteration, index
    assert _run(monkeypatch, tmp_path / 'run', lines, sampled_first, flat=True) == 0
    results = tmp_path / 'run' / 'out' / 'Results'
    draws = {_iteration_and_chain(name): (float(x), float(y))
             for name, _, x, y in _table(results / 'samples.txt')}
    assert sorted(draws) == [(n, c) for n in range(1, 101) for c in sampled]
    assert len(set(draws.values())) == len(draws)
    rows = _table(results / 'diagnostics.txt')
    assert [row[0] for row in rows] == [str(n) for n in range(20, 101, 10)]
    for row in rows:
        n = int(row[0])
        for column, parameter in ((2, 0), (5, 1)):
            window = np.array([[draws[i, c][parameter] for i in range(n // 2 + 1, n + 1)]
                               for c in sampled])
            assert float(row[column]) == pytest.approx(_split_rhat(window), abs=1e-6)


def _checkpointed_iterations(folder, name):
    with open(folder / 'out' / name, 'rb') as f:
        alg, _ = pickle.load(f)
    return alg.iteration


@pytest.mark.parametrize('job_type, extra, ahead, sampled', [
    ('pt', ['exchange_every = 20'], 0, [3]),     # an exchange is due where the chain finished
    ('pt', ['exchange_every = 20'], 3, [3]),
    ('pt', ['exchange_every = 30'], 3, [3]),     # none is
    ('pt', ['exchange_every = 20', 'reps_per_beta = 2'], 1, [1, 3]),
    ('mh', [], 0, [0, 1, 2, 3]),
])
def test_a_run_extended_after_a_chain_had_finished_is_the_longer_run(
        tmp_path, monkeypatch, job_type, extra, ahead, sampled):
    """``-r 40`` on a finished 60-iteration run, from a checkpoint at which chain ``ahead`` had
    done all 60 and others had not. It used to end 20 iterations short under pt when an exchange
    was due at 60, with exit code 0, and otherwise to shift that chain's draws by one."""
    extended, straight = tmp_path / 'extended', tmp_path / 'straight'
    order = _first(ahead)
    assert _run(monkeypatch, extended, _conf(job_type, 60, *extra), order) == 0
    done = _checkpointed_iterations(extended, 'alg_finished.bp')
    assert done[ahead] == 60 and min(done) < 60
    assert _run(monkeypatch, extended, _conf(job_type, 60, *extra), order, '-r', '40',
                overwrite=False) == 0
    written = _written(extended)
    assert [row[0] for row in written['samples.txt']] == sorted(
        'iter%drun%d' % (n, c) for n in range(32, 101, 2) for c in sampled)
    assert _run(monkeypatch, straight, _conf(job_type, 100, *extra), order) == 0
    assert written == _written(straight)


@pytest.mark.parametrize('iterations, waiting, in_step', [
    ([80, 80, 80, 80], [], True),            # just exchanged
    ([80, 75, 80, 79], [0, 2], True),        # two chains wait for the exchange at 80
    ([100, 81, 90, 99], [], True),           # one chain has finished, where an exchange is due
    ([0, 0, 3, 20], [3], True),
    ([79, 79, 79, 100], [], False),          # the chain at 100 made the exchange at 80 alone
    ([60, 60, 60, 80], [], False),           # just exchanged, 20 iterations apart
    ([80, 80, 80, 100], [0, 1, 2], False),   # nothing is left to run
    ([99, 98, 99, 101], [], False),          # restarted past the exchange due at 100
])
def test_a_pt_backup_with_chains_out_of_step_is_refused(iterations, waiting, in_step):
    """Whether every chain has made the same exchanges, judged by hand for exchange_every = 20 and
    max_iterations = 100."""
    alg = object.__new__(algorithms.BasicBayesMCMCAlgorithm)
    alg.iteration, alg.exchange_every, alg.max_iterations = iterations, 20, 100
    alg.wait_for_sync = [i in waiting for i in range(CHAINS)]
    if in_step:
        alg._check_chains_in_step()
        return
    with pytest.raises(PybnfError, match='out of step') as refused:
        alg._check_chains_in_step()
    assert ', '.join(str(n) for n in iterations) in str(refused.value.message)


@pytest.mark.parametrize('value', ['0', '-20'])
def test_an_exchange_interval_below_one_is_refused(tmp_path, monkeypatch, capsys, value):
    lines = _conf('pt', 60, 'exchange_every = %s' % value)
    assert _run(monkeypatch, tmp_path / 'run', lines, _in_step) == 1
    said = ' '.join(capsys.readouterr().out.split())
    assert "'exchange_every' must be a positive whole number, not %s" % value in said


@pytest.mark.parametrize('job_type', ['mh', 'pt'])
def test_a_backup_from_a_release_is_not_sent_back_to_that_release(
        tmp_path, monkeypatch, capsys, job_type):
    """No release recorded the file lengths of #933, so its backup is refused. For mh and pt the
    advice is not to resume it with that release, whose ``-r`` has the defect tested above."""
    from pybnf.algorithms import base
    lines, folder = _conf(job_type, 60), tmp_path / 'run'
    with monkeypatch.context() as m:
        m.setattr(base.Algorithm, '_appended_file_sizes_now', lambda self: None)
        assert _run(m, folder, lines, _in_step) == 0
    capsys.readouterr()
    assert _run(monkeypatch, folder, lines, _in_step, '-r', '40', overwrite=False) == 1
    said = ' '.join(capsys.readouterr().out.split())
    assert 'did not record the length of' in said and 'Start the run again.' in said
    assert 'with the PyBNF that saved it' not in said


def test_resuming_an_interrupted_run_records_nothing_more_for_a_finished_chain(
        tmp_path, monkeypatch):
    """``-r 0`` after an interruption when chain 0 had finished and chain 3 had not. It wrote a
    row iter61run0 for a run of 60 iterations, a second copy of that chain's last point."""
    from pybnf.algorithms.samplers.basic_mcmc import BasicBayesMCMCAlgorithm as Sampler
    folder, straight = tmp_path / 'run', tmp_path / 'straight'
    lines = _conf('mh', 60, sample_every=1)
    got_result = Sampler.got_result

    def interrupted(self, res):
        if _iteration_and_chain(res.pset.name) == (50, 3):
            raise KeyboardInterrupt
        return got_result(self, res)
    with monkeypatch.context() as m:
        m.setattr(Sampler, 'got_result', interrupted)
        assert _run(m, folder, lines, _last(3)) == 1
    done = _checkpointed_iterations(folder, 'alg_backup.bp')
    assert done[0] == 60 and done[3] < 60
    assert _run(monkeypatch, folder, lines, _last(3), '-r', '0', overwrite=False) == 0
    written = _written(folder)
    assert [row[0] for row in written['samples.txt']] == sorted(
        'iter%drun%d' % (n, c) for n in range(31, 61) for c in range(CHAINS))
    assert _run(monkeypatch, straight, lines, _last(3)) == 0
    assert written == _written(straight)
