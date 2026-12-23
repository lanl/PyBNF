"""Second look at whether a seeded dream run depends on the order its simulations finish in.

``tests/test_dream_completion_order.py`` hands results back in a few fixed orders, from simulations
that all succeed. Here the order is random, some simulations fail, some proposals fall outside the
bounds, and a chain can have more than ten trials.
"""
import copy
from pathlib import Path

import numpy as np
import pytest

from . import integration_harness as H
from .test_dream_completion_order import _alg, _hand_back, _result, _second_generation, _written


def _random_order(seed):
    rng = np.random.default_rng(seed)
    return lambda name: rng.random()


def _some_simulations_fail(monkeypatch, threshold):
    """After the initial population, a simulation fails if p1 is above ``threshold``."""
    from pybnf.algorithms import core

    def run_job(job, *args, **kwargs):
        if job.params['p1'] > threshold and not job.job_id.startswith('iter0'):
            return core.FailedSimulation(job.params, job.job_id, 0)
        return H.slim_run_job(job, *args, **kwargs)
    monkeypatch.setattr(core, 'run_job', run_job)


@pytest.mark.parametrize('settings, threshold', [
    (dict(n_try=3, snooker_prob=0.3), 1.0),                 # most trials fail
    (dict(n_try=4, bounds=(-1.0, 4.0)), 2.0),               # and many are out of bounds
])
def test_random_orders_with_failures_and_rejections_give_the_same_draws(
        tmp_path, monkeypatch, settings, threshold):
    H.install(monkeypatch)
    _some_simulations_fail(monkeypatch, threshold)
    written = []
    for seed in range(2):
        _hand_back(monkeypatch, _random_order(seed))
        alg = _alg(tmp_path / str(seed), **settings)
        H.drive(alg)
        written.append(_written(alg))
    assert sum(alg.acceptances) > alg.num_parallel          # more than the initial points
    assert [n for n in written[1] if written[1][n] != written[0][n]] == []


def test_ten_or_more_trials_are_taken_in_the_order_of_their_numbers(tmp_path, monkeypatch):
    """``try10`` comes after ``try9``, not after ``try1``. The trial picked is the one where the
    running total of the weights exp(-score), in the submitted order, passes the chain's next
    uniform number, worked out here for 20 values of that number."""
    H.install(monkeypatch)
    start = _alg(tmp_path / 'run', n_try=12, snooker_prob=0, adaptive_step_size=0, step_size=0.01,
                 gamma_prob=0)
    proposals = _second_generation(start)
    trials = [proposals['iter1run2try%d' % i] for i in range(12)]
    rng = np.random.default_rng(0)
    scores = rng.uniform(0, 2, size=12)
    cumulative = np.cumsum(np.exp(-scores)) / np.exp(-scores).sum()
    for seed in range(20):
        alg = copy.deepcopy(start)
        alg.chain_rngs[2] = np.random.default_rng(seed)
        picked = int(np.argmax(cumulative > np.random.default_rng(seed).random()))
        for i in rng.permutation(12):
            alg.got_result(_result(trials[i], scores[i]))
        assert alg.mt_selected[2]['pset'] is trials[picked]


def test_the_log_likelihoods_stay_beside_their_draws(tmp_path, monkeypatch):
    """With output_inference_data, row i of log_likelihood.txt belongs to row i of samples.txt. In
    any order, it is the Gaussian log-likelihood worked out here from that row's parameters, and
    the rows are the same ones."""
    from pybnf.algorithms import DreamAlgorithm
    H.install(monkeypatch)
    slope = np.array([[1.0, 0.2], [0.0, 1.0], [0.5, 0.7]])
    data, sigma = np.array([1.0, 2.0, 2.5]), np.array([1.0, 0.8, 1.2])
    rows = []
    for seed in range(2):
        _hand_back(monkeypatch, _random_order(seed))
        folder = tmp_path / str(seed)
        folder.mkdir()
        alg = DreamAlgorithm(H.make_linear_gaussian_config(
            folder, slope, data, sigma, bounds=(-4.0, 6.0), n_try=4, population_size=4,
            burn_in=15, max_iterations=25, sample_every=1, rhat_threshold=0, random_seed=1,
            output_inference_data=1))
        H.drive(alg)
        results = Path(alg.config.config['output_dir']) / 'Results'
        draws = np.loadtxt(results / 'samples.txt', usecols=(2, 3))
        written = np.loadtxt(results / 'log_likelihood.txt')
        residuals = (data - draws @ slope.T) / sigma
        expected = -0.5 * residuals ** 2 - np.log(sigma * np.sqrt(2 * np.pi))
        np.testing.assert_allclose(written, expected, rtol=1e-9, atol=1e-9)
        rows.append(sorted(map(tuple, np.hstack([draws, written]).tolist())))
    assert rows[0] == rows[1]


def test_the_crossover_probabilities_use_every_move_so_far(tmp_path, monkeypatch):
    """The probabilities set at iteration 10 are the mean squared distance moved at each crossover
    value, as shares of their sum, over all the moves up to then, those of the generation that has
    just finished included. Adding a generation's moves late would leave them out."""
    H.install(monkeypatch)
    chains, values = 6, 3
    alg = _alg(tmp_path / 'run', population_size=chains, snooker_prob=0, crossover_number=values,
               burn_in=1000, max_iterations=2000)
    ready, rng = _second_generation(alg), np.random.default_rng(0)
    distance, moves = np.zeros(values), np.zeros(values)
    for iteration in range(1, 10):
        assert alg.cr_probs.tolist() == [1 / values] * values
        crossover = [alg.gen_cr_indices[i] for i in range(chains)]
        moving = [i for i in range(chains) if 'iter%drun%d' % (iteration, i) in ready]
        before = np.array([chain[iteration - 1] for chain in alg.chain_history])
        for name in rng.permutation(sorted(ready)):
            following = alg.got_result(_result(ready[name], 1.0))       # every one is accepted
        after = np.array([chain[iteration] for chain in alg.chain_history])
        for i in moving:
            distance[crossover[i]] += (((after[i] - before[i]) / before.std(axis=0)) ** 2).sum()
            moves[crossover[i]] += 1
        ready = {pset.name: pset for pset in following}
    assert moving and moves.all()
    mean = distance / moves
    np.testing.assert_allclose(alg.cr_probs, mean / mean.sum(), rtol=1e-12)
