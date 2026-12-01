"""
Oracle-anchored tests for ``BasicBayesMCMCAlgorithm`` (pybnf/algorithms.py),
which implements plain Metropolis MCMC (``mh``) and parallel tempering (``pt``).
(Simulated annealing, formerly a third mode of this class, is now a standalone
optimizer — see ``test_simulated_annealing.py``.)

The Metropolis acceptance rule and the convergence diagnostics are inherited /
already covered (test_adaptive_mcmc, test_bayesian_diagnostics).  What is
specific to this class and tested here:

  * ``choose_new_pset`` — a *fixed-magnitude* random-walk proposal: a random
    direction scaled so the step vector has L2 norm exactly ``step_size``.  This
    differs from Adaptive_MCMC's per-coordinate N(0, step_size) walk, so it is
    not a duplicate.  Oracles: ‖proposed − current‖ = step_size exactly, the
    direction is isotropic, and an out-of-box move returns None.
  * ``replica_exchange`` — the parallel-tempering swap acceptance
    ln_p = min(0, −(β_lo − β_hi)(P_lo − P_hi)) and the state swap it performs.
    Oracle: moving the better posterior to the colder chain is always accepted
    (and swaps current_pset / ln_current_P), the reverse is (essentially) never.
  * ``should_sample`` — only max-β replicas are sampled under pt; all under mcmc.
  * ``start_run`` — refuses a run with max_iterations ≤ burn_in (no samples).

Construction follows test_dream_class / test_adaptive_mcmc: a real
config.Configuration over the three v*__FREE params in parabola.bngl.
"""
import json
import os

import numpy as np
import pytest

from .context import algorithms, config, pset, printing

PARABOLA = 'bngl_files/parabola.bngl'


def _make_config(tmp_path, var_spec, fit_type='mh', **overrides):
    out = str(tmp_path) + '/'
    os.makedirs(out + 'Results/Histograms', exist_ok=True)
    base = {
        'population_size': 4, 'max_iterations': 1000, 'step_size': 0.2,
        'output_hist_every': 100, 'sample_every': 1000, 'burn_in': 0,
        'output_every': 1000, 'credible_intervals': [68, 95], 'num_bins': 10,
        'output_dir': out, 'models': {PARABOLA}, 'exp_data': {'bngl_files/par1.exp'},
        'initialization': 'lh', PARABOLA: ['bngl_files/par1.exp'],
        'fit_type': fit_type,
    }
    base.update(var_spec)
    base.update(overrides)
    return config.Configuration(base)


NORMAL_VARS = {
    ('normal_var', 'v1__FREE'): [0.0, 1.0],
    ('normal_var', 'v2__FREE'): [0.0, 1.0],
    ('normal_var', 'v3__FREE'): [0.0, 1.0],
}
UNIFORM_VARS = {
    ('uniform_var', 'v1__FREE'): [0.0, 10.0],
    ('uniform_var', 'v2__FREE'): [0.0, 10.0],
    ('uniform_var', 'v3__FREE'): [0.0, 10.0],
}


def _normal_pset(values):
    return pset.PSet([
        pset.FreeParameter('v1__FREE', 'normal_var', 0.0, 1.0, values[0]),
        pset.FreeParameter('v2__FREE', 'normal_var', 0.0, 1.0, values[1]),
        pset.FreeParameter('v3__FREE', 'normal_var', 0.0, 1.0, values[2]),
    ])


def _uniform_pset(values):
    return pset.PSet([
        pset.FreeParameter('v1__FREE', 'uniform_var', 0.0, 10.0, values[0]),
        pset.FreeParameter('v2__FREE', 'uniform_var', 0.0, 10.0, values[1]),
        pset.FreeParameter('v3__FREE', 'uniform_var', 0.0, 10.0, values[2]),
    ])


# --------------------------------------------------------------------------- #
# choose_new_pset: fixed-magnitude random-walk proposal
# --------------------------------------------------------------------------- #
class TestChooseNewPset:

    def test_step_magnitude_is_exactly_step_size(self, tmp_path):
        """The proposal draws a random Gaussian direction and rescales it so the
        per-parameter deltas have L2 norm exactly step_size: delta_norm =
        step_size * g / ‖g‖. Hence ‖proposed − current‖ = step_size on every
        draw, independent of the random direction. (A missing normalization
        would give a Chi-distributed, not constant, magnitude.)"""
        step = 0.37
        cfg = _make_config(tmp_path, NORMAL_VARS, step_size=step)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        old = _normal_pset((5.0, -2.0, 1.0))     # unbounded -> never rejected
        old_vec = algo._param_vec(old)

        algo.chain_rngs[0] = np.random.default_rng(7)
        for _ in range(200):
            new = algo.choose_new_pset(old, 0)
            jump = algo._param_vec(new) - old_vec
            np.testing.assert_allclose(np.linalg.norm(jump), step, rtol=1e-12)

    def test_direction_is_isotropic(self, tmp_path):
        """The normalized direction is uniform on the sphere, so averaged over
        many draws the mean step is ~0 in every coordinate (no preferred
        direction). SEM per axis ~ step/sqrt(3*N); 4000 draws -> ~0.0017, test
        at a generous 0.02."""
        step = 0.2
        cfg = _make_config(tmp_path, NORMAL_VARS, step_size=step)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        old = _normal_pset((5.0, 5.0, 5.0))
        old_vec = algo._param_vec(old)
        algo.chain_rngs[0] = np.random.default_rng(11)
        jumps = np.array([algo._param_vec(algo.choose_new_pset(old, 0)) - old_vec
                          for _ in range(4000)])
        np.testing.assert_allclose(jumps.mean(axis=0), np.zeros(3), atol=0.02)

    def test_bounded_move_reflects_into_box(self, tmp_path):
        """choose_new_pset calls FreeParameter.add with the default reflect=True,
        so a step that overshoots a box bound is *reflected* back inside rather
        than rejected: the proposal is non-None and every coordinate stays
        within [0, 10] even for a step_size far larger than the box."""
        cfg = _make_config(tmp_path, UNIFORM_VARS, step_size=100.0)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        old = _uniform_pset((5.0, 5.0, 5.0))     # step_size 100 >> box width 10
        algo.chain_rngs[0] = np.random.default_rng(3)
        for _ in range(50):
            new = algo.choose_new_pset(old, 0)
            assert new is not None
            for name in ('v1__FREE', 'v2__FREE', 'v3__FREE'):
                assert 0.0 <= new[name] <= 10.0


# --------------------------------------------------------------------------- #
# start_run: guard against a run that would collect no samples
# --------------------------------------------------------------------------- #
class TestStartRunValidation:

    @pytest.mark.parametrize("max_iter,burn_in", [
        (5, 10),     # strictly fewer iterations than burn-in
        (10, 10),    # equal — the boundary the <= guards (no post-burn samples)
    ])
    def test_rejects_max_iterations_not_above_burn_in(self, tmp_path, max_iter, burn_in):
        """If max_iterations <= burn_in the chain would never produce a
        post-burn-in sample, so the run must be refused rather than run a pointless
        fit. The equal case pins the <= (a strict < would wrongly allow it). Since
        #921 the refusal is made when the configuration loads, for every sampler that
        records draws after burn_in, rather than in mh/pt's start_run."""
        with pytest.raises(printing.PybnfError, match='must be greater than burn_in'):
            _make_config(tmp_path, UNIFORM_VARS, max_iterations=max_iter, burn_in=burn_in,
                         sample_every=1)


# --------------------------------------------------------------------------- #
# should_sample: which replicas contribute to the posterior
# --------------------------------------------------------------------------- #
class TestShouldSample:

    def test_mcmc_samples_every_replica(self, tmp_path):
        """Plain MCMC (no tempering) samples all replicas."""
        cfg = _make_config(tmp_path, UNIFORM_VARS, population_size=4)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        assert all(algo.should_sample(i) for i in range(4))

    def test_pt_samples_only_max_beta_replicas(self, tmp_path):
        """Under parallel tempering only the cold (max-beta) replica of each
        group is sampled: with betas_per_group=3, indices 2 and 5 (the last of
        each group of 3) sample, the others do not."""
        cfg = _make_config(tmp_path, UNIFORM_VARS, fit_type='pt',
                           population_size=6, beta=[0.5, 0.8, 1.0],
                           reps_per_beta=2, exchange_every=10)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        assert algo.betas_per_group == 3
        sampled = [i for i in range(6) if algo.should_sample(i)]
        assert sampled == [2, 5]


# --------------------------------------------------------------------------- #
# replica_exchange: the parallel-tempering swap
# --------------------------------------------------------------------------- #
class TestReplicaExchange:

    def _pt_algo(self, tmp_path):
        cfg = _make_config(tmp_path, NORMAL_VARS, fit_type='pt',
                           population_size=2, beta=[0.5, 1.0], reps_per_beta=1,
                           exchange_every=10000, max_iterations=10000)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        algo.start_run()
        algo.iteration = [5, 5]
        return algo

    def test_better_hot_replica_swaps_to_cold(self, tmp_path):
        """Index 0 is the hotter chain (beta=0.5), index 1 the colder (beta=1.0).
        When the hot chain holds the *better* (higher) posterior, the exchange
        criterion ln_p = min(0, −(β1−β0)(P1−P0)) evaluates to 0 (always accept),
        so the algorithm moves the good state to the cold chain. Oracle: after
        the exchange, current_pset and ln_current_P at 0 and 1 are swapped."""
        algo = self._pt_algo(tmp_path)
        hot, cold = _normal_pset((1., 2., 3.)), _normal_pset((4., 5., 6.))
        algo.current_pset = [hot, cold]
        algo.ln_current_P = [10.0, 0.0]          # hot (idx 0) is better
        algo.replica_exchange()
        assert algo.current_pset[0] is cold and algo.current_pset[1] is hot
        assert algo.ln_current_P[0] == 0.0 and algo.ln_current_P[1] == 10.0

    def test_better_cold_replica_does_not_swap(self, tmp_path):
        """When the cold chain is already far better, the swap probability
        exp(−(β1−β0)(P1−P0)) underflows to ~0, so no exchange occurs and the
        state is unchanged. (P1−P0 = 1000, β1−β0 = 0.5 -> exp(−500) ≈ 0.)"""
        algo = self._pt_algo(tmp_path)
        hot, cold = _normal_pset((1., 2., 3.)), _normal_pset((4., 5., 6.))
        algo.current_pset = [hot, cold]
        algo.ln_current_P = [0.0, 1000.0]        # cold (idx 1) is better
        algo.replica_exchange()
        assert algo.current_pset[0] is hot and algo.current_pset[1] is cold
        assert algo.ln_current_P[0] == 0.0 and algo.ln_current_P[1] == 1000.0


# --------------------------------------------------------------------------- #
# The single-posterior-chain warning (#782)
# --------------------------------------------------------------------------- #
class TestSingleMaxBetaReplicaWarning:
    """Only max-beta replicas carry the posterior, so the R-hat / ESS diagnostics
    compare ``reps_per_beta`` chains. At the default of 1 that is a single chain
    and R-hat degrades to a split of it, which cannot detect a chain that never
    left one mode -- the failure pt is usually run to avoid.

    That is a property of the default configuration, not a mistake, so it is
    reported by labelling the statistic (see
    ``report_convergence_diagnostics``), not by a warning on every pt run --
    which would be a line every user learns to scroll past. The warning is
    reserved for the case where the statistic drives a decision:
    ``rhat_threshold > 0`` makes ``check_convergence`` end the run on it.
    """

    def _run(self, tmp_path, capsys, **overrides):
        kwargs = dict(fit_type='pt', population_size=4, beta=[0.25, 0.5, 0.75, 1.0],
                      reps_per_beta=1, exchange_every=10, max_iterations=100,
                      burn_in=0, sample_every=10)
        kwargs.update(overrides)
        algo = algorithms.BasicBayesMCMCAlgorithm(_make_config(tmp_path, NORMAL_VARS, **kwargs))
        algo.start_run()
        n_sampled = sum(algo.should_sample(i) for i in range(algo.num_parallel))
        return n_sampled, capsys.readouterr().out

    def test_warns_when_a_threshold_will_stop_on_a_single_chain(self, tmp_path, capsys):
        """One max-beta replica AND rhat_threshold set: the run can terminate
        itself on a statistic blind to the failure it is meant to catch."""
        n_sampled, out = self._run(tmp_path, capsys, rhat_threshold=1.05)
        assert n_sampled == 1
        assert '1 replica at the maximum beta' in out
        # The remedy must name both keys: reps_per_beta alone shortens the ladder.
        assert 'reps_per_beta = 2' in out and 'double population_size' in out

    def test_silent_on_a_default_run_that_only_reports_the_number(self, tmp_path, capsys):
        """The same configuration with rhat_threshold at its default of 0. R-hat is
        still computed and printed, but it stops nothing, so there is no decision
        to interrupt -- the label on the printed line carries the caveat instead.
        This is the shape of an ordinary pt run, and it must not warn."""
        n_sampled, out = self._run(tmp_path, capsys)
        assert n_sampled == 1
        assert 'maximum beta' not in out

    def test_silent_when_several_replicas_share_the_max_beta(self, tmp_path, capsys):
        """reps_per_beta=2 over 4 replicas gives a 2-rung ladder with 2 replicas
        each, so the diagnostics have two chains to compare and there is nothing
        to warn about even with a threshold set."""
        n_sampled, out = self._run(tmp_path, capsys, reps_per_beta=2,
                                   beta=[0.5, 1.0], population_size=4, rhat_threshold=1.05)
        assert n_sampled == 2
        assert 'maximum beta' not in out

    def test_silent_for_mh(self, tmp_path, capsys):
        """mh is not tempered -- every replica samples the posterior -- so the
        warning must not fire there however many replicas it runs."""
        n_sampled, out = self._run(tmp_path, capsys, fit_type='mh', beta=[1.0],
                                   rhat_threshold=1.05)
        assert n_sampled == 4
        assert 'maximum beta' not in out


# --------------------------------------------------------------------------- #
# The R-hat line names how many chains it compared (#782)
# --------------------------------------------------------------------------- #
class TestRhatLineNamesItsChainCount:
    """``Max R-hat: 1.0034`` reads as a between-chain statistic. It is computed
    over the replicas that carry the posterior, which under pt at the default
    ``reps_per_beta = 1`` is one chain. The printed line names the count, so the
    number does not overclaim on the line the reader is already reading -- and
    costs no extra output to ignore."""

    def _report(self, tmp_path, capsys, n_chains, **overrides):
        kwargs = dict(fit_type='pt', population_size=4, reps_per_beta=1,
                      exchange_every=10, max_iterations=100, burn_in=0,
                      sample_every=10, beta=[0.25, 0.5, 0.75, 1.0])
        kwargs.update(overrides)
        algo = algorithms.BasicBayesMCMCAlgorithm(_make_config(tmp_path, NORMAL_VARS, **kwargs))
        rng = np.random.default_rng(5)
        algo.chain_history = [[rng.normal(0, 1, 3) for _ in range(200)]
                              for _ in range(algo.num_parallel)]
        capsys.readouterr()
        algo.report_convergence_diagnostics(100)
        assert len(algo._posterior_chain_history()) == n_chains
        return capsys.readouterr().out

    def test_single_chain_is_named_a_split(self, tmp_path, capsys):
        out = self._report(tmp_path, capsys, n_chains=1)
        assert 'Max R-hat:' in out
        assert '(split, 1 chain)' in out

    def test_several_chains_report_their_count(self, tmp_path, capsys):
        out = self._report(tmp_path, capsys, n_chains=2, reps_per_beta=2,
                           beta=[0.5, 1.0], population_size=4)
        assert '(2 chains)' in out

    def test_untempered_run_counts_every_replica(self, tmp_path, capsys):
        """mh samples every replica, so the count is population_size and the line
        is unchanged in substance from before."""
        out = self._report(tmp_path, capsys, n_chains=4, fit_type='mh', beta=[1.0])
        assert '(4 chains)' in out

    def test_sidecar_records_the_same_provenance(self, tmp_path, capsys):
        """The console line is for a reader; ``Results/diagnostics_meta.json`` is the
        machine-readable copy, and the two must agree. ``diagnostics.txt`` itself keeps
        its format -- it is append-only across a ``--resume`` and is parsed by column
        name, so the provenance does not belong in it (#782)."""
        out = self._report(tmp_path, capsys, n_chains=1)
        meta = json.loads((tmp_path / 'Results' / 'diagnostics_meta.json').read_text())

        assert '(split, 1 chain)' in out
        assert meta['schema'] == 'pybnf-diagnostics-meta/1'
        assert meta['chains_compared'] == 1
        assert meta['chain_replicas'] == [3]      # (i+1) %% betas_per_group == 0, 4 rungs
        assert meta['chain_betas'] == [1.0]
        assert meta['num_parallel'] == 4

        header = (tmp_path / 'Results' / 'diagnostics.txt').read_text().splitlines()[0]
        cols = header.lstrip('#').strip().split('\t')
        assert cols[:2] == ['iteration', 'total_evaluations']
        assert all(c.startswith(('rhat_', 'bulk_ess_', 'tail_ess_')) for c in cols[2:])


# --------------------------------------------------------------------------- #
# Iteration accounting across a replica exchange (#710)
# --------------------------------------------------------------------------- #
class TestReplicaExchangeIterationAccounting:
    """A chain's per-iteration bookkeeping -- above all ``sample_pset``, which
    appends one row to samples.txt -- must run exactly once per iteration.

    The exchange resumes each chain from the barrier iteration it is already on,
    so it must not open a new iteration: it used to call
    ``try_to_choose_new_pset`` (which advances the counter and records) and then
    rewind the counter by one, so iteration E+1 was recorded twice -- once
    post-exchange and again post accept/reject -- giving one chain iteration two
    rows in samples.txt, two rows in log_likelihood.txt, and double weight in the
    histograms and credible intervals (#710).

    The configurations that hit it are those where (k*exchange_every + 1) %
    sample_every == 0, so these use sample_every=1, which hits it at every
    exchange. The shipped defaults (exchange_every=20, sample_every=100) never
    do, which is why it went unnoticed.
    """

    EXCHANGE_EVERY = 4

    def _pt_config(self, tmp_path, **overrides):
        # A pt run with two replicas at betas 0.5 / 1.0 and one rep per beta, so
        # betas_per_group = 2 and should_sample() is True for chain 1 only.
        # output_hist_every / output_every / diagnostics_every are pushed past
        # max_iterations: those paths are base-class plumbing (and early
        # convergence stopping), out of scope here.
        kwargs = dict(fit_type='pt', population_size=2, beta=[0.5, 1.0],
                      reps_per_beta=1, exchange_every=self.EXCHANGE_EVERY,
                      max_iterations=20, sample_every=1, burn_in=0,
                      output_hist_every=100000, output_every=100000,
                      diagnostics_every=100000, step_size=0.2)
        kwargs.update(overrides)
        return _make_config(tmp_path, NORMAL_VARS, **kwargs)

    @staticmethod
    def _sample_rows(algo):
        """The data rows of samples.txt (the first line is the header)."""
        with open(algo.samples_file) as f:
            return [line for line in f.read().splitlines()[1:] if line]

    def test_exchange_records_no_sample_for_the_barrier_iteration(self, tmp_path):
        """Both chains sit at the barrier iteration E=4, which has already been
        counted and recorded. The exchange swaps their states and proposes the
        moves out of E; it must write no samples.txt row and leave both counters
        on E. (Before the fix it advanced to E+1, recorded a draw there, then
        rewound to E -- so the row count rose by one while the counter looked
        unchanged.)"""
        algo = algorithms.BasicBayesMCMCAlgorithm(self._pt_config(tmp_path))
        algo.start_run()
        hot, cold = _normal_pset((1., 2., 3.)), _normal_pset((4., 5., 6.))
        hot.name, cold.name = 'iter4run0', 'iter4run1'
        algo.current_pset = [hot, cold]
        algo.ln_current_P = [0.0, 1.0]
        algo.iteration = [self.EXCHANGE_EVERY] * 2

        before = self._sample_rows(algo)
        proposed = algo.replica_exchange()

        assert self._sample_rows(algo) == before
        assert algo.iteration == [self.EXCHANGE_EVERY] * 2
        # The resumed psets are still named for the iteration they move out of,
        # which is what the rewind used to be there to arrange.
        assert sorted(p.name for p in proposed) == ['iter4run0', 'iter4run1']

    def test_driven_pt_run_records_each_sampled_iteration_once(self, tmp_path):
        """Drive a full pt run to STOP and watch every ``sample_pset`` call.
        Chain 1 is the only sampled replica and it runs iterations 1..20 with
        sample_every=1, so the draws must be exactly one per iteration, 1 through
        20, and samples.txt must hold 20 rows. With the rewind in place the run
        crosses barriers at 4, 8, 12 and 16 and records iterations 5, 9, 13 and
        17 twice -- 24 draws for 20 iterations."""
        cfg = self._pt_config(tmp_path)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        queue = list(algo.start_run())

        drawn = []
        inner = algo.sample_pset

        def spy(pset_, ln_prob, chain_index=None):
            drawn.append((chain_index, algo.iteration[chain_index]))
            return inner(pset_, ln_prob, chain_index)

        algo.sample_pset = spy

        rng = np.random.default_rng(0)
        stopped = False
        guard = 0
        while queue and guard < 10000:
            guard += 1
            ps = queue.pop(0)
            res = algorithms.Result(ps, {}, ps.name)
            res.score = float(rng.uniform(5, 15))
            out = algo.got_result(res)
            if out == 'STOP':
                stopped = True
                break
            queue.extend(out)

        assert stopped
        assert drawn == [(1, i) for i in range(1, algo.max_iterations + 1)]
        assert len(self._sample_rows(algo)) == algo.max_iterations

    def test_exchange_every_one_runs_to_completion(self, tmp_path):
        """``exchange_every = 1`` exchanges at every iteration, and the rewind
        made it impossible: the resume advanced to E+1, which is a barrier under
        this setting, so every chain parked itself again without proposing a
        move and the run aborted at the first exchange with 'I seem to have gone
        from one replica exchange to the next ... without proposing a single
        valid move'. Resuming on the barrier iteration skips that check -- the
        exchange for it has just happened -- so the run reaches max_iterations
        and samples each one once."""
        cfg = self._pt_config(tmp_path, exchange_every=1)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        queue = list(algo.start_run())

        rng = np.random.default_rng(0)
        stopped = False
        guard = 0
        while queue and guard < 10000:
            guard += 1
            ps = queue.pop(0)
            res = algorithms.Result(ps, {}, ps.name)
            res.score = float(rng.uniform(5, 15))
            out = algo.got_result(res)
            if out == 'STOP':
                stopped = True
                break
            queue.extend(out)

        assert stopped
        assert min(algo.iteration) >= algo.max_iterations
        # One exchange per iteration except the last, which ends the run before
        # it reaches the barrier check; two replicas one beta apart make each
        # exchange exactly one swap attempt.
        assert algo.exchange_attempts == algo.max_iterations - 1
        assert len(self._sample_rows(algo)) == algo.max_iterations


# --------------------------------------------------------------------------- #
# Driven MCMC run: the got_result / try_to_choose_new_pset loop to completion
# --------------------------------------------------------------------------- #
class TestDrivenMcmcRun:

    def test_run_terminates_at_max_iterations(self, tmp_path):
        """Drive a full plain-MCMC run end to end. Feeding scored results until
        the scheduler says 'STOP' must (a) actually stop, (b) leave every chain
        at >= max_iterations, and (c) keep the bookkeeping consistent
        (0 <= accepted <= attempts). This exercises the accept/reject body, the
        iteration-advance loop, periodic output, and the end-of-run STOP path."""
        # output_every beyond max_iterations skips output_results(), which is
        # base-class trajectory plumbing that needs a real backend (out of scope).
        cfg = _make_config(tmp_path, NORMAL_VARS, population_size=2,
                           max_iterations=12, burn_in=2, sample_every=2,
                           output_hist_every=2, output_every=10000, step_size=0.2)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        queue = list(algo.start_run())

        rng = np.random.default_rng(0)
        stopped = False
        guard = 0
        while queue and guard < 10000:
            guard += 1
            ps = queue.pop(0)
            res = algorithms.Result(ps, {}, ps.name)
            res.score = float(rng.uniform(5, 15))
            out = algo.got_result(res)
            if out == 'STOP':
                stopped = True
                break
            queue.extend(out)

        assert stopped
        assert min(algo.iteration) >= algo.max_iterations
        assert 0 <= algo.accepted <= algo.attempts

    def test_a_run_resumed_from_a_backup_taken_before_a_chains_first_result_goes_on(
            self, tmp_path):
        """mh chains run independently, so a fast chain can report twice before a slow one
        reports once, and the run loop's first backup comes after ``get_backup_every()`` =
        ``backup_every * population_size`` = 2 results. Taken there, it pickles chain 1's
        empty history, and the record came back unable to take an append: ``-r`` stopped at
        chain 1's first result with IndexError (#990). Oracle: the resumed algorithm holds
        one history row per result its chain has had."""
        import pickle
        cfg = _make_config(tmp_path, NORMAL_VARS, population_size=2, max_iterations=12,
                           burn_in=2, sample_every=2, output_hist_every=2,
                           output_every=10000, step_size=0.2)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        slow, fast = sorted(algo.start_run(), key=lambda ps: ps.name, reverse=True)
        assert (slow.name, fast.name) == ('iter0run1', 'iter0run0')

        def report(ps, score):
            res = algorithms.Result(ps, {}, ps.name)
            res.score = score
            return algo.got_result(res)

        [fast] = report(fast, 10.0)
        pending = report(fast, 9.0)
        assert algo.get_backup_every() == 2
        assert [len(h) for h in algo.chain_history] == [2, 0]
        # backup() pickles (algorithm, pending PSets); -r loads them back.
        algo, resumed = pickle.loads(pickle.dumps((algo, pending + [slow])))
        report(resumed[-1], 8.0)
        assert [len(h) for h in algo.chain_history] == [2, 1]
        assert [len(h) for h in algo.ln_posterior_history] == [2, 1]
        assert algo.chain_history[1][0].shape == (3,)


# --------------------------------------------------------------------------- #
# _pset_from_u: the inverse PSet bridge, hoisted onto Algorithm (#412)
# --------------------------------------------------------------------------- #
class TestPsetFromUBridge:
    """``_pset_from_u`` is the inverse peer of ``_param_vec``, hoisted onto
    ``Algorithm`` so the u-vector↔PSet conversion lives in one place (#412).
    Round-trips a PSet through u and back (linear and log10 parameters), and
    rejects an out-of-box coordinate when ``reflect=False`` (the DREAM path)."""

    _NAMES = ('v1__FREE', 'v2__FREE', 'v3__FREE')

    def test_round_trips_linear_params(self, tmp_path):
        cfg = _make_config(tmp_path, NORMAL_VARS)            # unbounded -> no reflect
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        ps = _normal_pset((5.0, -2.0, 1.3))
        back = algo._pset_from_u(algo._param_vec(ps))
        for name in self._NAMES:
            np.testing.assert_allclose(back[name], ps[name], rtol=1e-12)

    def test_round_trips_log10_params(self, tmp_path):
        """loguniform parameters live in log10 space, so the bridge must invert
        the forward log10 with 10**u, bit-for-bit."""
        spec = {('loguniform_var', n): [0.01, 100.0] for n in self._NAMES}
        cfg = _make_config(tmp_path, spec)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        ps = pset.PSet([pset.FreeParameter(n, 'loguniform_var', 0.01, 100.0, val)
                        for n, val in zip(self._NAMES, (0.05, 3.0, 42.0))])
        back = algo._pset_from_u(algo._param_vec(ps))
        for name in self._NAMES:
            np.testing.assert_allclose(back[name], ps[name], rtol=1e-12)

    def test_reflect_false_rejects_out_of_box(self, tmp_path):
        cfg = _make_config(tmp_path, UNIFORM_VARS)           # box [0, 10]
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        with pytest.raises(pset.OutOfBoundsException):
            algo._pset_from_u(np.array([20.0, 5.0, 5.0]), reflect=False)

    def test_name_is_applied(self, tmp_path):
        cfg = _make_config(tmp_path, NORMAL_VARS)
        algo = algorithms.BasicBayesMCMCAlgorithm(cfg)
        ps = algo._pset_from_u(np.zeros(3), name='probe')
        assert ps.name == 'probe'
