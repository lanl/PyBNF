"""BasicBayesMCMCAlgorithm — Metropolis-Hastings and Parallel Tempering (the
``mh`` and ``pt`` fit types).

mh is deprecated but still runs; pt is a working method sharing this class.
(Simulated annealing, formerly ``sa`` on this class, is now a standalone
optimizer — see optimizers/simulated_annealing.py, M2.2/ADR-0008.) Subclasses the
sampler base (BayesianAlgorithm) and inherits the run loop + execution seam from
Algorithm.
"""


from .base import BayesianAlgorithm, MCMCFamilyConfig
from ...pset import PSet
from ...printing import print0, print1, print2, PybnfError
from ...registry import register_fit_type

from typing import Any

import logging
import numpy as np


# Preserve the original module logger name so log records keep the
# 'pybnf.algorithms' channel.
logger = logging.getLogger('pybnf.algorithms')


class BasicMCMCConfig(MCMCFamilyConfig):
    """Config for the basic-MCMC codes mh/pt, co-located with the method
    (ADR-0006). Adds the one key those samplers read (``exchange_every``) on top
    of the shared family fields; the β-ladder ``postprocess`` hook is inherited.
    ``exchange_every`` is typed ``Any`` because the hook overwrites it with
    ``np.inf`` for the non-PT (mh) method (it holds both an int and an infinity).

    (``cooling``/``beta_max`` were sa-only; M2.2/ADR-0008 moved them to
    :class:`SimulatedAnnealingConfig` when sa became a standalone optimizer.)
    """

    exchange_every: Any = 20

    # reps_per_beta is a pt input the beta-ladder postprocess reads (and BasicMCMC's
    # __init__ reads after it defaults to 1); shared by mh/pt, who share this class and
    # so share its valid-key surface. Unioned onto the family's beta_range (#401).
    RUNTIME_KEYS = frozenset({'reps_per_beta'})


# Two codes share this class: pt is a working sampler; mh (= pt with
# exchange_every=inf) is deprecated but still runs. sa was historically a third
# code on this class (kwargs sa=True); M2.2 (ADR-0008) rewrote it as a true
# optimizer in optimizers/simulated_annealing.py, so it no longer registers here.
@register_fit_type('pt', family='sampler', display_name='Parallel Tempering MCMC',
                   schema=BasicMCMCConfig)
@register_fit_type('mh', family='sampler', display_name='Metropolis-Hastings MCMC',
                   deprecated=True, schema=BasicMCMCConfig)
class BasicBayesMCMCAlgorithm(BayesianAlgorithm):

    """
    Implements a Bayesian Markov chain Monte Carlo simulation.
    This is essentially a non-parallel algorithm, but here, we run n instances in parallel, and pool all results.
    This will give you a best fit (which is maybe not great), but more importantly, generates an extra result file
    that gives the probability distribution of each variable.
    This distribution depends on the prior, which is specified according to the variable initialization rules.
    """

    def __init__(self, config):  # expdata, objective, priorfile, gamma=0.1):
        super().__init__(config)

        self.exchange_every = config.config['exchange_every']
        self.pt = self.exchange_every != np.inf
        self.reps_per_beta = self.config.config['reps_per_beta']
        self.betas_per_group = self.num_parallel // self.reps_per_beta  # Number of unique betas considered (in PT)

        # The temperature of each replicate
        # For MCMC, probably n copies of the same number, unless the user set it up strangely
        # For PT, contains reps_per_beta copies of the same ascending sequence of betas, e.g.
        # [0.6, 0.8, 1., 0.6, 0.8, 1.]. Indices congruent to -1 mod (population_size/reps_per_beta) have the max beta
        # (probably 1), and only these replicas are sampled.
        self.betas = config.config['beta_list']

        self.wait_for_sync = [False] * self.num_parallel

        self.prior = None
        self.load_priors()

        self.attempts = 0
        self.accepted = 0
        self.exchange_attempts = 0
        self.exchange_accepted = 0

        self.staged = []  # Used only when resuming a run and adding iterations
        self.converged = False  # Set by try_to_choose_new_pset on R-hat convergence

    def reset(self, bootstrap=None):
        super().reset(bootstrap)

        self.current_pset = None
        self.ln_current_P = None
        self.iteration = [0] * self.num_parallel

        self.wait_for_sync = [False] * self.num_parallel
        self.samples_file = None

    def start_run(self):
        """
        Called by the scheduler at the start of a fitting run.
        Must return a list of PSets that the scheduler should run.
        :return: list of PSets
        """
        if not self.pt:
            print2('Running Markov Chain Monte Carlo on %i independent replicates in parallel, for %i iterations each.'
                   % (self.num_parallel, self.max_iterations))
        else:
            print2('Running parallel tempering on %i replicates for %i iterations, with replica exchanges performed '
                   'every %i iterations' % (self.num_parallel, self.max_iterations, self.exchange_every))

        print2('Statistical samples will be recorded every %i iterations, after an initial %i-iteration burn-in period'
               % (self.sample_every, self.burn_in))

        # Under pt only the max-beta replicas carry the posterior (#782), and at the
        # default reps_per_beta = 1 there is one of them -- so R-hat is a split of a
        # single chain, which cannot see a chain that never left one mode. That is a
        # property of the default configuration, not a mistake the user made, so it is
        # reported by labelling the statistic (report_convergence_diagnostics prints the
        # chain count) rather than by a warning every pt run would learn to scroll past.
        #
        # It becomes worth interrupting for only when that statistic is driving a
        # decision: rhat_threshold > 0 makes check_convergence end the run on it. That is
        # opt-in and rare, so a warning there is one a reader will actually read.
        if (self.rhat_threshold > 0 and self.pt
                and sum(self.should_sample(i) for i in range(self.num_parallel)) == 1):
            print1('Warning: rhat_threshold is set, but this parallel tempering run has 1 replica at '
                   'the maximum beta, so R-hat is a split-R-hat over a single chain. It detects a '
                   'chain whose two halves disagree, but not one that stayed in a single mode for '
                   'the whole run -- the failure parallel tempering is usually chosen to avoid -- so '
                   'the run can stop on it having seen no such failure. For a between-chain R-hat, '
                   'set reps_per_beta = 2 AND double population_size; raising reps_per_beta alone '
                   'halves the number of temperatures, which weakens the replica exchange.')

        return super().start_run(setup_samples=True)

    def got_result(self, res):
        """
        Called by the scheduler when a simulation is completed, with the pset that was run, and the resulting simulation
        data
        :param res: PSet that was run in this simulation
        :type res: Result
        :return: List of PSet(s) to be run next.
        """

        pset = res.pset
        score = res.score
        self.total_evaluations += 1

        # Figure out which parallel run this is from based on the .name field.
        index = self._chain_index_from_name(pset.name)

        # Calculate the acceptance probability
        lnprior = self.ln_prior(pset) # Need something clever for box constraints
        lnlikelihood = -score

        # Because the P's are so small to start, we express posterior, p_accept, and current_P in ln space
        lnposterior = lnprior + lnlikelihood

        # Never let min(0., nan) silently turn a NaN log-posterior (or -inf - -inf) into
        # accept probability 1 (#808/#828).
        if self.current_pset[index] is None:
            if np.isnan(lnposterior):
                raise PybnfError(
                    "Initial MCMC evaluation produced a NaN log-posterior; cannot initialize chain.",
                    "The initial MCMC evaluation produced a NaN log-posterior (check your prior "
                    "parameters, bounds, and objective function).")
            accept = True
        else:
            diff = lnposterior - self.ln_current_P[index]
            if np.isnan(lnposterior) or np.isnan(diff):
                ln_p_accept = -np.inf
            else:
                ln_p_accept = min(0., diff)
            accept = self.chain_rngs[index].random() < np.exp(ln_p_accept * self.betas[index])

        # Decide whether to accept move.
        self.attempts += 1
        if accept:
            # Accept the move, so update our current PSet and P
            self.accepted += 1
            self.current_pset[index] = pset
            self.ln_current_P[index] = lnposterior
            self.evaluate_constraints(self._result_simdata(res), index)
            self.record_pointwise_loglik(res, index)

        # Store chain history (after accept/reject, so it reflects the kept state)
        if self.current_pset[index] is not None:
            self.chain_history[index].append(self._param_vec(self.current_pset[index]))
            self.ln_posterior_history[index].append(self.ln_current_P[index])

        # Record the current PSet (clarification: what if failed? Sample old again?)
        # Using either the newly accepted PSet or the old PSet, propose the next PSet.
        proposed_pset = self.try_to_choose_new_pset(index)

        if proposed_pset is None:
            if self.converged:
                print0('Overall move accept rate: %f' % (self.accepted/self.attempts))
                return 'STOP'
            elif np.all(self.wait_for_sync):
                # Do the replica exchange, then propose n new psets so all chains resume
                self.wait_for_sync = [False] * self.num_parallel
                return self.replica_exchange()
            elif min(self.iteration) >= self.max_iterations:
                print0('Overall move accept rate: %f' % (self.accepted/self.attempts))
                self.update_histograms('_final')
                self.report_constraint_satisfaction('_final')
                return 'STOP'
            else:
                return []

        proposed_pset.name = 'iter%irun%i' % (self.iteration[index], index)
        # Note self.staged is empty unless we just resumed a run with added iterations and need to restart chains.
        if len(self.staged) != 0:
            toreturn = [proposed_pset] + self.staged
            self.staged = []
            return toreturn
        return [proposed_pset]

    def try_to_choose_new_pset(self, index, advance=True):
        """
        Helper function
        Advances the iteration number (unless ``advance`` is False) and, unless the chain has
        to stop there, proposes a new parameter set for chain ``index``.

        A proposal cannot fail: :meth:`choose_new_pset` folds a step that would leave the box
        back inside. So this returns None only when the advance reaches an iteration where the
        chain has to stop and wait (a replica exchange, the end, or convergence), and with
        ``advance=False`` it always returns a PSet. It used to retry in a loop, with warnings
        about a chain stuck against its box after 20 and 1000 tries, from when a step out of
        the box was rejected; the fold made both unreachable (#783).

        :param index: The chain index
        :type index: int
        :param advance: Whether this call opens a new iteration of the chain. True on the
            normal path, where a result just came back and the chain moves on to the next
            iteration. False when resuming a chain after a replica exchange: the chain is
            still on its barrier iteration, which has already been counted and recorded,
            so the proposal must not run that bookkeeping again (#710).
        :type advance: bool
        :return: The proposed PSet, or None if the chain has to stop.
        """
        if advance and self._advance_iteration(index):
            return None
        return self.choose_new_pset(self.current_pset[index], index)

    def _advance_iteration(self, index):
        """
        Opens the next iteration of chain ``index`` and does that iteration's bookkeeping:
        record a statistical sample, refresh the histograms, write output, report progress,
        and run the convergence diagnostics.

        Called exactly once per iteration of a chain. In particular, the replica exchange
        does not call it when it resumes the chains: the barrier iteration has already been
        through here, and running it again there wrote a second samples.txt row for a single
        iteration (#710).

        :param index: The chain index
        :type index: int
        :return: True if the chain has to stop here -- it converged, it finished, or it
            reached an exchange barrier and has to wait for the other chains -- and False if
            it should go on to propose a move.
        :rtype: bool
        """
        self.iteration[index] += 1
        # Check if it's time to do various things
        if self.iteration[index] > self.burn_in and self.iteration[index] % self.sample_every == 0 \
                and self.should_sample(index):
            self.sample_pset(self.current_pset[index], self.ln_current_P[index], index)
        if (self.iteration[index] > self.burn_in
           and self.iteration[index] % (self.output_hist_every * self.sample_every) == 0
           and self.iteration[index] == min(self.iteration)):
            self.update_histograms('_%i' % self.iteration[index])

        if self.iteration[index] == min(self.iteration):
            if self.iteration[index] % self.config.config['output_every'] == 0:
                self.output_results()
            if self.iteration[index] % 10 == 0:
                print1('Completed iteration %i of %i' % (self.iteration[index], self.max_iterations))
                print2('Current move accept rate: %f' % (self.accepted/self.attempts))
                if self.exchange_attempts > 0:
                    print2('Current replica exchange rate: %f' % (self.exchange_accepted / self.exchange_attempts))
            else:
                print2('Completed iteration %i of %i' % (self.iteration[index], self.max_iterations))
            # Convergence diagnostics (R-hat, ESS) on their own stride (PERF-1)
            if self.iteration[index] % self.diagnostics_every == 0:
                max_rhat = self.report_convergence_diagnostics(self.iteration[index])
                if self.check_convergence(self.iteration[index], max_rhat):
                    self.converged = True
                    return True
            logger.debug('Completed %i iterations' % self.iteration[index])
            logger.debug('Current move accept rate: %f' % (self.accepted/self.attempts))
            if self.exchange_attempts > 0:
                logger.debug('Current replica exchange rate: %f' % (self.exchange_accepted / self.exchange_attempts))
            print2('Current -Ln Likelihoods: ' + str(self.ln_current_P))
        if self.iteration[index] >= self.max_iterations:
            logger.info('Finished replicate number %i' % index)
            print2('Finished replicate number %i' % index)
            return True
        if self.iteration[index] % self.exchange_every == 0:
            # Need to wait for the rest of the chains to catch up to do replica exchange
            self.wait_for_sync[index] = True
            return True
        return False

    def should_sample(self, index):
        """
        Checks whether this replica index is one that gets sampled.
        For mcmc, always True. For pt, must be a replica at the max beta
        """
        return (index + 1) % self.betas_per_group == 0 if self.pt else True

    def choose_new_pset(self, oldpset, index):
        """
        Helper function to perturb the old PSet, generating a new proposed PSet.
        The step is a fixed-magnitude (step_size) random-walk move; any component
        that would leave the box is reflected back inside (see FreeParameter._reflect).
        :param oldpset: The PSet to be changed
        :type oldpset: PSet
        :param index: The chain index, selecting that chain's own Generator
        :type index: int
        :return: the new PSet
        """

        delta_vector = {k: self.chain_rngs[index].normal() for k in oldpset.keys()}
        delta_vector_magnitude = np.sqrt(sum([x ** 2 for x in delta_vector.values()]))
        delta_vector_normalized = {k: self.step_size * delta_vector[k] / delta_vector_magnitude for k in oldpset.keys()}
        new_vars = []
        for v in oldpset:
            # Box constraints are handled by reflection: FreeParameter.add defaults to
            # reflect=True, so a step that would leave the box is folded back inside
            # rather than rejected. The fold is symmetric, so the plain Metropolis
            # ratio in got_result still targets the correct bound-restricted posterior.
            new_var = v.add(delta_vector_normalized[v.name])
            new_vars.append(new_var)

        return PSet(new_vars)

    def replica_exchange(self):
        """
        Performs replica exchange for parallel tempering.
        Then proposes n new parameter sets to resume all chains after the exchange.
        :return: List of n PSets to run
        """
        logger.debug('Performing replica exchange on iteration %i' % self.iteration[0])
        # Who exchanges with whom is a little complicated. Each replica tries one exchange with a replica at the next
        # beta. But if we have multiple reps per beta, then the exchanges aren't necessarily within the same group of
        # reps. We use this random permutation to determine which groups exchange.
        for i in range(self.betas_per_group - 1):
            # Replica exchange is a cross-chain coordination step at the sync
            # barrier (all chains have reported), so it draws from the root rng.
            permutation = self.rng.permutation(self.reps_per_beta)
            for group in range(self.reps_per_beta):
                # Determine the 2 indices we're exchanging, ind_hi and ind_lo
                ind_hi = self.betas_per_group * group + i
                other_group = permutation[group]
                ind_lo = self.betas_per_group * other_group + i + 1
                # Consider exchanging index ind_hi (higher T) with ind_lo (lower T).
                # Guard against NaN log-posteriors (or -inf - -inf) so min(0., nan) cannot force a swap.
                diff_p = self.ln_current_P[ind_lo] - self.ln_current_P[ind_hi]
                if np.isnan(diff_p):
                    ln_p_exchange = -np.inf
                else:
                    ln_p_exchange = min(0., -(self.betas[ind_lo]-self.betas[ind_hi]) * diff_p)
                # Scratch work: Should there be a - sign in front? You want to always accept if moving the better answer
                # to the lower temperature. ind_lo has lower T so higher beta, so the first term is positive. The second
                # term is positive if ind_lo is better. But you want a positive final answer when ind_hi, currently at
                # higher T, is better. So you need a - sign.
                self.exchange_attempts += 1
                if self.rng.random() < np.exp(ln_p_exchange):
                    # Do the exchange
                    logger.debug('Exchanging individuals %i and %i' % (ind_hi, ind_lo))
                    self.exchange_accepted += 1
                    self._exchange_current_points(ind_hi, ind_lo)
        # Propose new psets, one per chain.
        proposed = []
        for j in range(self.num_parallel):
            # advance=False: chain j is still on its barrier iteration, which was counted
            # and recorded when it arrived here. The exchange resumes it from that same
            # iteration, so opening a new one now would run the iteration's bookkeeping
            # twice -- once here and once when the proposed pset comes back (#710). Without
            # the advance a proposal always comes back (#783).
            proposed_pset = self.try_to_choose_new_pset(j, advance=False)
            proposed_pset.name = 'iter%irun%i' % (self.iteration[j], j)
            proposed.append(proposed_pset)
        return proposed

    def cleanup(self):
        """Called when quitting due to error.
        Save the histograms in addition to the usual algorithm cleanup"""
        super().cleanup()
        self.update_histograms('_end')
        self.report_constraint_satisfaction('_end')

    @classmethod
    def check_run_budget(cls, conf, max_iterations=None):
        """Also refuse an ``exchange_every`` below 1: 0 stopped the run with a ZeroDivisionError,
        and a negative number was taken as a positive one."""
        super().check_run_budget(conf, max_iterations)
        if conf['exchange_every'] < 1:
            raise PybnfError(
                f"exchange_every must be at least 1, got {conf['exchange_every']}",
                f"job_type = pt exchanges replicas every 'exchange_every' iterations, so "
                f"'exchange_every' must be a positive whole number, not {conf['exchange_every']}.")

    #: Not the version that saved it: its ``-r`` counts a point twice or leaves the run short
    #: (:meth:`add_iterations`).
    _OLDER_BACKUP_HINT = 'Start the run again.'

    def check_appended_files(self):
        """Also refuse a pt backup whose chains are out of step (:meth:`_check_chains_in_step`).
        That comes first: a backup of a released version is refused either way, and this says
        what is wrong with the run."""
        if self.pt:
            self._check_chains_in_step()
        super().check_appended_files()

    def _check_chains_in_step(self):
        """Refuse a pt backup in which some chains are past an exchange that others have not made.

        :meth:`add_iterations` used to leave a run like that when it extended one in which some
        chains had finished. Its chains never all wait at the same exchange again, so once it is
        extended it stops short of ``max_iterations`` without an error."""
        # A chain that waits at an exchange, or finished where one is due, has not made it.
        made = {(n - (waiting or n >= self.max_iterations)) // self.exchange_every
                for n, waiting in zip(self.iteration, self.wait_for_sync)}
        if len(made) > 1:
            raise PybnfError(
                'The chains of this parallel tempering backup are out of step: iterations %s with '
                'exchange_every = %s' % (self.iteration, self.exchange_every),
                'This parallel tempering run cannot be resumed: at its last checkpoint some '
                'chains were past a replica exchange that the others had not made (iterations '
                '%s, exchange_every = %s). An earlier PyBNF left it that way when it extended the '
                'run with -r. A run in that state can stop before its last iteration, and its '
                'final credible intervals and histograms may be those of the run before it was '
                'extended.'
                % (', '.join(str(n) for n in self.iteration), self.exchange_every),
                hint='Start the run again with the max_iterations you want.')

    def add_iterations(self, n):
        """Extend the run by ``n`` iterations per chain, and restart the chains that had already
        finished when the backup was made, so that each draws what it would have drawn if the
        run had been this long from the start.

        A finished chain's last iteration was counted and recorded when it got there, so the
        chain proposes from it (``advance=False``), as after a replica exchange (#710). Opening
        another iteration here counted the chain's current point a second time, for an iteration
        with no proposal, and at an exchange iteration it carried the chain past the exchange, so
        that the chains exchanged at different iterations and the run stopped short of
        ``max_iterations``, waiting for a chain that had finished. Which chains had finished
        depends on the order the simulations came back in.
        """
        oldmax = self.max_iterations
        self.max_iterations += n
        for index in range(self.num_parallel):
            if not oldmax <= self.iteration[index] < self.max_iterations:
                continue                     # still running, or (with n = 0) still finished
            if self.iteration[index] % self.exchange_every == 0:
                # An exchange is due here. The chain waits for the others, as in
                # _advance_iteration, which stopped it as finished before it came to that.
                self.wait_for_sync[index] = True
                continue
            ps = self.try_to_choose_new_pset(index, advance=False)
            # Add to a list of new psets to run that will be submitted when the first result comes back.
            ps.name = 'iter%irun%i' % (self.iteration[index], index)
            logger.debug(f'Added PSet {ps.name} to BayesAlgorithm.staged to resume a chain')
            self.staged.append(ps)
