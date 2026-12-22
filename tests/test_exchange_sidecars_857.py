"""After a replica exchange, a pt chain writes the constraint record and pointwise
log-likelihoods of the point it now holds (#857).

sample_pset writes a row of samples.txt from a chain's current point, and the matching rows of
constraint_samples.txt and log_likelihood.txt from what the chain recorded when it accepted that
point. A replica exchange swaps the points between two chains. It used to leave those records
behind, so a chain sampled after an exchange wrote another draw's records beside its own row.

objective = expression has no constraints and no per-point likelihood, so the run records
stand-ins, made from the accepted point's own x and y where the real ones are made. They are
written by the run's own sample_pset. The oracle needs no PyBNF code: each row of the two files
must give the x and y of the samples.txt row beside it.
"""
import pickle

import numpy as np
import pytest

from . import lwf_harness as L


class _StandInConstraint:
    source_line = 'x > 1 (a stand-in)'

    def penalty(self, simdata):
        return 0


@pytest.fixture
def records_the_point(monkeypatch):
    from pybnf.algorithms.samplers import base
    sampler = base.BayesianAlgorithm
    start_run = sampler.start_run

    def start_with_records(self, setup_samples=True):
        self.all_constraints = [_StandInConstraint()]
        self._record_loglik = True
        return start_run(self, setup_samples)

    def evaluate_constraints(self, simdata, chain_index):
        # Called when chain_index accepts a point, which is then its current point.
        point = self.current_pset[chain_index]
        self.current_constraint_satisfied[chain_index] = [point['x'], point['y']]

    def record_pointwise_loglik(self, res, chain_index):
        if self._loglik_ids is None:
            self._loglik_ids = ['x', 'y']
        self.current_pointwise_loglik[chain_index] = [res.pset['x'], res.pset['y']]

    monkeypatch.setattr(sampler, 'start_run', start_with_records)
    monkeypatch.setattr(sampler, 'evaluate_constraints', evaluate_constraints)
    monkeypatch.setattr(sampler, 'record_pointwise_loglik', record_pointwise_loglik)


def _table(path):
    """(column names, rows as lists of strings) of a tab-separated file whose header is a
    '#' line."""
    with open(path) as f:
        lines = [line.rstrip('\n') for line in f if line.strip()]
    header = [line for line in lines if line.startswith('#')]
    rows = [line.split('\t') for line in lines if not line.startswith('#')]
    names = header[-1].lstrip('#').strip().split('\t') if header else []
    return [n.strip() for n in names], rows


def _run_pt(tmp_path, monkeypatch, max_iterations):
    conf = tmp_path / 'fit.conf'
    conf.write_text('\n'.join([
        'edition = 2', 'objective = expression',
        'expression = 0.5*((x - 1)/0.5)^2 + 0.5*((y - 3)/0.5)^2', 'job_type = pt',
        'uniform_var = x -5 5', 'uniform_var = y -5 10', 'max_iterations = %d' % max_iterations,
        'burn_in = 30', 'sample_every = 2', 'population_size = 4', 'beta_range = 0.5 1',
        'exchange_every = 3', 'random_seed = 1', 'output_dir = out', 'verbosity = 0']) + '\n')
    assert L.run_main(monkeypatch, tmp_path, conf, overwrite=True) == 0
    with open(tmp_path / 'out' / 'alg_finished.bp', 'rb') as f:
        alg, _ = pickle.load(f)
    return tmp_path / 'out' / 'Results', alg


@pytest.mark.petab      # objective = expression compiles its math with the petab extra
def test_each_record_beside_a_pt_sample_is_of_that_sample(tmp_path, monkeypatch,
                                                         records_the_point):
    results, alg = _run_pt(tmp_path, monkeypatch, 300)
    assert alg.exchange_accepted > 0     # the case under test happened
    names, samples = _table(results / 'samples.txt')
    x, y = names.index('x'), names.index('y')
    drawn = np.array([[float(row[x]), float(row[y])] for row in samples])
    assert len(drawn) > 50
    for name in ('constraint_samples.txt', 'log_likelihood.txt'):
        _, rows = _table(results / name)
        recorded = np.array([[float(v) for v in row[-2:]] for row in rows])
        assert recorded.shape == drawn.shape, name
        wrong = np.flatnonzero(~np.all(np.isclose(recorded, drawn), axis=1))
        assert wrong.size == 0, '%s: %d of %d rows are of another draw, the first at row %d' % (
            name, wrong.size, len(drawn), wrong[0])


def test_an_exchange_moves_everything_a_chain_holds_about_its_point():
    """Every per-chain list that describes the current point is swapped, and nothing else."""
    from pybnf.algorithms.samplers.basic_mcmc import BasicBayesMCMCAlgorithm
    alg = object.__new__(BasicBayesMCMCAlgorithm)
    alg.current_pset = ['p0', 'p1', 'p2']
    alg.ln_current_P = [-1.0, -2.0, -3.0]
    alg.current_constraint_satisfied = [[0], [1], [2]]
    alg.current_pointwise_loglik = [[0.0], [1.0], [2.0]]
    alg.iteration = [5, 6, 7]
    alg._exchange_current_points(0, 2)
    assert alg.current_pset == ['p2', 'p1', 'p0']
    assert alg.ln_current_P == [-3.0, -2.0, -1.0]
    assert alg.current_constraint_satisfied == [[2], [1], [0]]
    assert alg.current_pointwise_loglik == [[2.0], [1.0], [0.0]]
    assert alg.iteration == [5, 6, 7]    # a chain's own count stays with the chain
