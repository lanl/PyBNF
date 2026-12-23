"""Independent review of the mh and pt completion-order fix: cases the author's tests do not reach.

Written by a reviewer that did not write the change. The runs go through ``main()`` on the
author's in-process harness (``test_mcmc_completion_order``). The oracles do not go through the
code under test:

* the simulations a run must make are listed by hand: iteration ``n`` of a chain comes from the
  simulation ``iter<n-1>run<chain>``, so a run of N iterations runs each of ``iter0`` to
  ``iter<N-1>`` once per chain, however it was split into a first run and extensions;
* the number of exchanges is worked out by hand: one at each multiple of ``exchange_every``
  before the last iteration;
* the same run made in one piece, with the simulations finishing in another order;
* the draws a diagnostics row may use are taken from samples.txt by their row names;
* the rows of constraint_samples.txt and log_likelihood.txt carry the draw's own x and y, which
  are compared with the row of samples.txt beside them.

The last test reproduces a finding of this review: a pt run that an earlier PyBNF had extended,
and left with its chains out of step, was extended again without an error and stopped short again.

Author edit: adopted into tests/. That run is now refused, so the last test, a strict xfail when it
was written, checks the refusal.
"""
from collections import Counter

import numpy as np
import pytest

from pybnf import diagnostics
from pybnf.algorithms.core import FailedSimulation

from . import lwf_harness as L
from . import test_mcmc_completion_order as T
from .test_resume_rewind_933_review1 import _aligned, _write_sidecars

# objective = expression compiles its math with the optional petab extra; the dependency-floors
# CI leg has no petab.
pytestmark = pytest.mark.petab


def _count_simulations(monkeypatch, fail_above=None):
    """The names of the parameter sets the run takes results of, in a list filled as it goes.
    With ``fail_above``, a simulation at x above it fails."""
    from pybnf.algorithms import base
    names = []
    record = base.Algorithm._record_result_and_decide

    def recorded(self, res):
        names.append(res.pset.name)
        if fail_above is not None and res.pset['x'] > fail_above:
            res = FailedSimulation(res.pset, res.name, 0)
        return record(self, res)
    monkeypatch.setattr(base.Algorithm, '_record_result_and_decide', recorded)
    return names


@pytest.mark.parametrize('job_type, exchange_every, reps, ahead, extensions, fail_above', [
    ('pt', 2, 1, 0, (4, 2), None),     # with 1 the chains stay in step, and none finishes early
    ('pt', 8, 2, 3, (8, 8), None),     # one due at both old maxima
    ('pt', 24, 1, 3, (13,), 1.6),      # the first one of the run is the one due at the old maximum
    ('pt', 7, 2, 1, (11,), None),      # none due at the old maximum
    ('pt', 40, 1, 2, (6, 20), None),   # none until the second extension
    ('mh', None, 1, 2, (1, 9), 1.6),
])
def test_an_extended_run_simulates_and_exchanges_what_one_long_run_does(
        tmp_path, monkeypatch, job_type, exchange_every, reps, ahead, extensions, fail_above):
    """A 24-iteration run extended once or twice, from checkpoints at which chain ``ahead`` had
    finished. A finished chain used to skip the simulation of the iteration it had finished
    (iter24run<ahead>)."""
    extra = ['diagnostics_every = 1']
    if job_type == 'pt':
        extra += ['exchange_every = %d' % exchange_every, 'reps_per_beta = %d' % reps]

    def lines(n):
        return T._conf(job_type, n, *extra, burn_in=5, sample_every=1)
    extended, straight = tmp_path / 'extended', tmp_path / 'straight'
    names = _count_simulations(monkeypatch, fail_above)
    total = 24
    assert T._run(monkeypatch, extended, lines(24), T._first(ahead)) == 0
    for n in extensions:
        at_checkpoint = T._checkpointed_iterations(extended, 'alg_finished.bp')
        assert at_checkpoint[ahead] == total and min(at_checkpoint) < total
        total += n
        assert T._run(monkeypatch, extended, lines(24), T._first(ahead), '-r', str(n),
                      overwrite=False) == 0
    chains = range(T.CHAINS)
    assert set(names) == {'iter%drun%d' % (n, c) for n in range(total) for c in chains}
    # Only what was in flight at a checkpoint is simulated twice.
    again = Counter(names) - Counter(set(names))
    assert sum(again.values()) <= len(extensions) * T.CHAINS

    written = T._written(extended)
    sampled = [c for c in chains if job_type == 'mh' or (c + 1) % (T.CHAINS // reps) == 0]
    assert [row[0] for row in written['samples.txt']] == sorted(
        'iter%drun%d' % (n, c) for n in range(6, total + 1) for c in sampled)
    assert T._run(monkeypatch, straight, lines(total), T._last(ahead)) == 0
    assert written == T._written(straight)
    if job_type == 'pt':
        with open(extended / 'out' / 'alg_finished.bp', 'rb') as f:
            alg, _ = T.pickle.load(f)
        temperatures = T.CHAINS // reps
        assert alg.exchange_attempts == (
            (total - 1) // exchange_every * (temperatures - 1) * reps)


def test_every_diagnostics_row_of_an_extended_pt_run_uses_the_draws_up_to_its_iteration(
        tmp_path, monkeypatch):
    """R-hat, bulk ESS and tail ESS of each row, on both sides of the old maximum, are those of the
    max-beta replicas' draws that samples.txt names iter1 to iterN, with both of those replicas as
    far ahead of the tempered ones as the exchanges let them be."""
    lines = T._conf('pt', 60, 'exchange_every = 12', 'reps_per_beta = 2', 'diagnostics_every = 5',
                    burn_in=0, sample_every=1)

    def max_beta_first(name):
        iteration, chain = T._iteration_and_chain(name)
        return {3: 0, 1: 1}.get(chain, 2), iteration, chain
    folder = tmp_path / 'run'
    assert T._run(monkeypatch, folder, lines, max_beta_first) == 0
    assert T._run(monkeypatch, folder, lines, max_beta_first, '-r', '30', overwrite=False) == 0
    results = folder / 'out' / 'Results'
    draws = {T._iteration_and_chain(name): (float(x), float(y))
             for name, _, x, y in T._table(results / 'samples.txt')}
    rows = T._table(results / 'diagnostics.txt')
    assert [int(row[0]) for row in rows] == list(range(20, 91, 5))
    for row in rows:
        history = [np.array([draws[i, c] for i in range(1, int(row[0]) + 1)]) for c in (1, 3)]
        bulk, tail = diagnostics.ess(history, 2)
        rhat = diagnostics.rhat(history, 2)
        assert [float(v) for v in row[2::3]] == pytest.approx(rhat, rel=0, abs=1e-6)
        assert [float(v) for v in row[3::3]] == pytest.approx(bulk, rel=0, abs=0.0051)
        assert [float(v) for v in row[4::3]] == pytest.approx(tail, rel=0, abs=0.0051)


@pytest.mark.parametrize('job_type, extra, sampled', [
    ('pt', ['exchange_every = 20'], 1),
    ('pt', ['exchange_every = 25', 'reps_per_beta = 2'], 2),
    ('mh', [], 4)])
def test_the_sidecars_stay_row_aligned_when_a_finished_chain_goes_on(
        tmp_path, monkeypatch, job_type, extra, sampled):
    _write_sidecars(monkeypatch)
    lines = T._conf(job_type, 60, *extra, sample_every=1)
    folder = tmp_path / 'run'
    assert T._run(monkeypatch, folder, lines, T._first(3)) == 0
    assert T._checkpointed_iterations(folder, 'alg_finished.bp')[3] == 60
    assert T._run(monkeypatch, folder, lines, T._first(3), '-r', '30', overwrite=False) == 0
    assert _aligned(folder) == 60 * sampled                  # iterations 31 to 90


def _add_iterations_before_the_fix(self, n):
    """``BasicBayesMCMCAlgorithm.add_iterations`` as it was up to and including v1.8.2."""
    oldmax = self.max_iterations
    self.max_iterations += n
    for index in range(self.num_parallel):
        if self.iteration[index] >= oldmax:
            ps = self.try_to_choose_new_pset(index)
            if ps:
                ps.name = 'iter%irun%i' % (self.iteration[index], index)
                self.staged.append(ps)


def test_a_run_an_earlier_version_left_out_of_step_is_refused(tmp_path, monkeypatch, capsys):
    """The earlier version's ``-r 40`` left this run with chain 3 at 100 and the others at 80.
    Another ``-r 40`` exited 0 with three chains at 120 and the credible intervals of the first 60
    iterations. It is refused, for that reason, and changes no file of the run."""
    from pybnf.algorithms.samplers.basic_mcmc import BasicBayesMCMCAlgorithm as Sampler
    lines, folder = T._conf('pt', 60, 'exchange_every = 20'), tmp_path / 'run'
    assert T._run(monkeypatch, folder, lines, T._first(3)) == 0
    with monkeypatch.context() as m:
        m.setattr(Sampler, 'add_iterations', _add_iterations_before_the_fix)
        assert T._run(m, folder, lines, T._first(3), '-r', '40', overwrite=False) == 0
    before = L.files(folder / 'out')
    capsys.readouterr()
    assert T._run(monkeypatch, folder, lines, T._first(3), '-r', '40', overwrite=False) == 1
    said = ' '.join(capsys.readouterr().out.split())
    assert 'some chains were past a replica exchange that the others had not made' in said
    assert 'exchange_every = 20' in said
    assert L.files(folder / 'out') == before
