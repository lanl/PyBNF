"""The draws of a seeded dream run do not depend on the order its simulations finish in.

Each chain draws from its own generator, so which chain finishes first never mattered. Under
``n_try > 1`` the order within one chain did: its trials were picked from by position in the order
they came back, and the weights of its reference points were summed in that order. The distances
that set the crossover probabilities were summed over the chains in completion order, for every
``n_try``, which can change the last bits of the sum.

The jobs run in this process and are handed back in an order the test chooses, which is what
happens when some simulations are slower than others. Nothing here depends on timing.
"""
import copy
import itertools
import pickle
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.special import logsumexp

from . import integration_harness as H

CHAINS = 4
MEAN, VARIANCE = [1.0, 2.0], [9.0, 9.0]


def _parts(name):
    """``(iteration, chain, phase, number)`` of a job, phase 0 for a trial (or the single proposal
    of ``n_try = 1``) and 1 for a reference point."""
    iteration, chain, phase, number = re.fullmatch(
        r'iter(\d+)run(\d+)(?:(try|ref)(\d+))?', name).groups()
    return int(iteration), int(chain), int(phase == 'ref'), int(number or 0)


def _submitted(name):
    """Chain by chain, each chain's jobs in the order they were submitted."""
    return _parts(name)


def _trials_reversed(name):
    iteration, chain, phase, number = _parts(name)
    return iteration, chain, phase, number if phase else -number


def _references_reversed(name):
    iteration, chain, phase, number = _parts(name)
    return iteration, chain, phase, -number if phase else number


def _chains_reversed(name):
    iteration, chain, phase, number = _parts(name)
    return iteration, -chain, phase, number


def _all_reversed(name):
    """And no reference point before every chain's trials are in."""
    iteration, chain, phase, number = _parts(name)
    return iteration, phase, -chain, -number


ORDERS = [_trials_reversed, _references_reversed, _chains_reversed, _all_reversed]


def _alg(folder, job_type='dream', **settings):
    from pybnf.algorithms import DreamAlgorithm
    folder.mkdir()
    keys = dict(population_size=CHAINS, burn_in=30, max_iterations=45, sample_every=1,
                rhat_threshold=0, output_hist_every=10 ** 9, backup_every=10 ** 6, random_seed=1)
    if job_type == 'p_dream':
        keys['precondition_adapt'] = 10
    keys.update(settings)
    target, data = H.write_target(folder, H.gaussian_spec(MEAN, VARIANCE))
    alg = DreamAlgorithm(H.make_config(folder, job_type, target, data, len(MEAN), **keys))
    Path(alg.res_dir).mkdir(parents=True, exist_ok=True)
    return alg


def _hand_back(monkeypatch, order, stop=lambda: False):
    """Of the results that are ready, always hand back next the one ``order`` puts first.
    Interrupt the run when ``stop`` says so."""
    from pybnf.algorithms import core

    class Ordered(H.FakeAsCompleted):
        def __next__(self):
            if not self._queue:
                raise StopIteration
            if stop():
                raise KeyboardInterrupt
            future = min(self._queue, key=lambda f: order(f.result().pset.name))
            self._queue.remove(future)
            return future, future.result()
    monkeypatch.setattr(core, 'as_completed', Ordered)


def _record_sums(monkeypatch):
    """The weights of every sum over a chain's trials or reference points, in the order they are
    added. Two orders can differ in the last bits of the sum, too rarely to see in the draws."""
    from pybnf.algorithms.samplers import dream
    sums = []

    def recorded(weights):
        sums.append(tuple(np.asarray(weights).tolist()))
        return logsumexp(weights)
    monkeypatch.setattr(dream, 'logsumexp', recorded)
    return sums


def _written(alg):
    """Every draw, the diagnostics, the credible intervals and the crossover state, exactly."""
    results = Path(alg.res_dir)
    written = {'samples.txt': sorted((results / 'samples.txt').read_text().splitlines())}
    assert len(written['samples.txt']) == 1 + alg.num_parallel * (alg.max_iterations - alg.burn_in)
    intervals = sorted(results.glob('credible*_final.txt'))
    assert intervals
    for path in intervals + [results / 'diagnostics.txt']:
        written[path.name] = path.read_text()
    written['crossover'] = [alg.cr_probs.tolist(), alg.cr_total_distance.tolist(),
                            alg.cr_usage_count.tolist()]
    written['history'] = np.array(alg.chain_history).tolist()
    return written


@pytest.mark.parametrize('job_type, settings', [
    ('dream', dict(n_try=3, burn_in=50, max_iterations=60)),
    ('dream', dict(n_try=5, snooker_prob=0.5)),
    ('p_dream', dict(n_try=3)),
    ('dream', dict(n_try=1, population_size=8, burn_in=50, max_iterations=60)),
])
def test_a_seeded_run_gives_the_same_draws_in_any_completion_order(
        tmp_path, monkeypatch, job_type, settings):
    H.install(monkeypatch)
    sums = _record_sums(monkeypatch)
    written = []
    for i, order in enumerate([_submitted] + ORDERS):
        _hand_back(monkeypatch, order)
        alg = _alg(tmp_path / str(i), job_type, **settings)
        sums.clear()
        H.drive(alg)
        written.append(_written(alg))
        written[-1]['sums'] = sorted(sums)
    assert sum(alg.acceptances) > alg.num_parallel      # more than the initial points
    for order, other in zip(ORDERS, written[1:]):
        assert [n for n in other if other[n] != written[0][n]] == [], order.__name__


LONG_STEPS = dict(snooker_prob=0, adaptive_step_size=0, step_size=5)


@pytest.mark.parametrize('order', [_submitted, _chains_reversed])
@pytest.mark.parametrize('settings, threshold', [
    (dict(n_try=2), 1.0),                               # all the trials of some chains fail
    (dict(n_try=2, **LONG_STEPS), np.inf),              # or of every chain are out of bounds
    (dict(n_try=1, **LONG_STEPS), np.inf),
])
def test_the_periodic_histograms_hold_every_draw_so_far(
        tmp_path, monkeypatch, settings, threshold, order):
    """The histograms written at an iteration are numpy's, of the draws of samples.txt up to that
    iteration, whichever chain finished last and whether or not its proposals could be used."""
    from pybnf.algorithms import core
    H.install(monkeypatch)

    def run_job(job, *args, **kwargs):
        if job.params['p1'] > threshold and not job.job_id.startswith('iter0'):
            return core.FailedSimulation(job.params, job.job_id, 0)
        return H.slim_run_job(job, *args, **kwargs)
    monkeypatch.setattr(core, 'run_job', run_job)
    _hand_back(monkeypatch, order)
    alg = _alg(tmp_path / 'run', output_hist_every=1, **settings)
    H.drive(alg)
    assert sum(alg.acceptances) > CHAINS                # more than the initial points
    draws = np.loadtxt(Path(alg.res_dir) / 'samples.txt', usecols=(2, 3))
    for n in range(alg.burn_in + 1, alg.max_iterations + 1):
        so_far = draws[:CHAINS * (n - alg.burn_in)]
        for i, name in enumerate(['p1', 'p2']):
            written = np.loadtxt(Path(alg.res_dir) / 'Histograms' / f'{name}_{n}.txt')
            counts, edges = np.histogram(so_far[:, i], bins=alg.num_bins)
            assert written[:, 2].tolist() == counts.tolist(), (name, n)
            np.testing.assert_allclose(written[:, 0], edges[:-1], rtol=1e-12)


def _result(pset, score):
    from pybnf.algorithms import Result
    res = Result(pset, {}, pset.name)
    res.score = score
    return res


def _second_generation(alg):
    """Score the initial population 1.0 and return the proposals that follow, by name."""
    for pset in alg.start_run():
        proposals = alg.got_result(_result(pset, 1.0))
    return {pset.name: pset for pset in proposals}


@pytest.mark.parametrize('seed', [18, 20, 25, 36])      # four different picks
def test_the_trial_picked_and_the_acceptance_are_the_ones_worked_out_by_hand(
        tmp_path, monkeypatch, seed):
    """One chain's generation in all 24 orders its 4 trials can come back in. The prior is flat
    and the proposal symmetric, so a trial's weight is exp(-score). The trial picked is the one
    where the running total of the weights, in the submitted order, passes the chain's next
    uniform number, and it is accepted if the one after the reference points is below the ratio
    of the trials' total to the references' total."""
    H.install(monkeypatch)
    start = _alg(tmp_path / 'run', n_try=4, snooker_prob=0, random_seed=seed,
                 adaptive_step_size=0, step_size=0.1, gamma_prob=0)
    proposals = _second_generation(start)
    trials = [proposals['iter1run2try%d' % i] for i in range(4)]
    trial_scores, reference_scores = [2.0, 0.5, 1.5, 0.7], [0.9, 2.5, 1.2]
    outcomes = set()
    for order in itertools.permutations(range(4)):
        alg = copy.deepcopy(start)
        uniform = copy.deepcopy(alg.chain_rngs[2]).random()
        for i in order:
            references = alg.got_result(_result(trials[i], trial_scores[i]))
        weights = np.exp(-np.array(trial_scores))
        picked = int(np.argmax(np.cumsum(weights) / weights.sum() > uniform))
        assert alg.mt_selected[2]['pset'] is trials[picked]
        assert [r.name for r in references] == ['iter1run2ref%d' % i for i in range(3)]
        uniform = copy.deepcopy(alg.chain_rngs[2]).random()
        for i in order:
            if i < 3:
                alg.got_result(_result(references[i], reference_scores[i]))
        ratio = weights.sum() / (np.exp(-np.array(reference_scores)).sum() + np.exp(-1.0))
        accepted = uniform < ratio
        assert (alg.current_pset[2] is trials[picked]) == accepted
        outcomes.add((picked, bool(accepted), alg.chain_rngs[2].random()))
    assert len(outcomes) == 1           # and the generator is left at the same place


def test_the_crossover_distances_are_added_in_chain_order(tmp_path, monkeypatch):
    """The totals after a generation are the sums worked out here from the chains' positions, to
    the last bit, though the chains finished in reverse."""
    H.install(monkeypatch)
    alg = _alg(tmp_path / 'run', population_size=8, snooker_prob=0, crossover_number=1,
               burn_in=1000, max_iterations=2000)
    ready, order_matters = _second_generation(alg), 0
    total = 0.0
    for iteration in range(1, 30):
        before = np.array([chain[iteration - 1] for chain in alg.chain_history])
        proposed = [name in ready for name in ('iter%drun%d' % (iteration, i) for i in range(8))]
        for name in sorted(ready, reverse=True):
            following = alg.got_result(_result(ready[name], 1.0))       # every one is accepted
        after = np.array([chain[iteration] for chain in alg.chain_history])
        distances = (((after - before) / before.std(axis=0)) ** 2).sum(axis=1)[proposed]
        reverse = total
        for distance in distances:
            total += distance
        for distance in distances[::-1]:
            reverse += distance
        order_matters += reverse != total
        assert alg.cr_total_distance.tolist() == [total]
        ready = {pset.name: pset for pset in following}
    assert order_matters


def _trials_partly_in(alg):
    return any(0 < len(trials) < expected
               for trials, expected in zip(alg.mt_trials, alg.mt_trials_expected))


def _references_partly_in(alg):
    return any(0 < len(weights) < expected
               for weights, expected in zip(alg.mt_ref_logw, alg.mt_refs_expected))


def _some_chains_moved(alg):
    return any(move is not None and move[1] > 0 for move in alg.gen_cr_moves)


STOPS = [(3, _trials_partly_in), (3, _references_partly_in), (3, _some_chains_moved),
         (1, _some_chains_moved)]


def _interrupted_and_whole(tmp_path, monkeypatch, n_try, state):
    """The last backup of a run stopped in ``state`` after iteration 3, with a backup after each
    result, and what the same run writes when nothing stops it and the results come in order."""
    H.install(monkeypatch)
    settings = dict(n_try=n_try, burn_in=20, max_iterations=30)
    whole = _alg(tmp_path / 'whole', **settings)
    _hand_back(monkeypatch, _submitted)
    H.drive(whole)
    alg = _alg(tmp_path / 'stopped', **settings)
    monkeypatch.setattr(type(alg), 'get_backup_every', lambda self: 1)
    _hand_back(monkeypatch, _all_reversed, stop=lambda: min(alg.iteration) > 3 and state(alg))
    with pytest.raises(KeyboardInterrupt):
        H.drive(alg)
    return tmp_path / 'stopped' / 'out' / 'alg_backup.bp', _written(whole)


def _resume(monkeypatch, backup):
    from pybnf.pybnf import _load_resumed_algorithm
    alg, pending, _ = _load_resumed_algorithm(backup, SimpleNamespace(resume=0))
    _hand_back(monkeypatch, _all_reversed)
    alg.run(H.FakeClient(), resume=pending)
    return _written(alg)


@pytest.mark.parametrize('n_try, state', STOPS)
def test_a_run_interrupted_within_a_generation_gives_the_draws_of_one_run(
        tmp_path, monkeypatch, n_try, state):
    """The backup holds the trials, reference weights and moves that are in, and the resumed run
    adds the rest to them."""
    backup, whole = _interrupted_and_whole(tmp_path, monkeypatch, n_try, state)
    assert _resume(monkeypatch, backup) == whole


@pytest.mark.parametrize('n_try, state', STOPS)
def test_a_backup_from_a_release_is_resumed(tmp_path, monkeypatch, n_try, state):
    """A backup as v1.8.2 writes it, which is accepted before the first row of samples or
    diagnostics is written: the moves are already in the totals and the reference weights have no
    numbers. The draws are the ones of a run made in one piece; only the last bits of the totals
    can differ."""
    backup, whole = _interrupted_and_whole(tmp_path, monkeypatch, n_try, state)
    with open(backup, 'rb') as f:
        alg, pending = pickle.load(f)
    assert state(alg) and max(alg.iteration) < alg.cr_adapt_end
    for move in alg.gen_cr_moves:
        if move is not None:
            alg.cr_total_distance[move[0]] += move[1]
            alg.cr_usage_count[move[0]] += 1
    alg.mt_ref_logw = [[logw for _, logw in weights] for weights in alg.mt_ref_logw]
    del alg.gen_cr_moves, alg._appended_file_sizes
    with open(backup, 'wb') as f:
        pickle.dump((alg, pending), f)
    resumed = _resume(monkeypatch, backup)
    np.testing.assert_allclose(np.concatenate(resumed.pop('crossover')),
                               np.concatenate(whole.pop('crossover')), rtol=1e-12)
    assert resumed == whole
