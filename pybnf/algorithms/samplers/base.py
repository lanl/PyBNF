"""The BayesianAlgorithm base class — shared by all Bayesian sampler fit types.

Extracted from the algorithms package (M1 Step 3). Holds posterior/prior
bookkeeping and the rank-normalized split-R-hat / ESS convergence diagnostics
(Vehtari et al. 2021). The run loop and execution seam live in the Algorithm
base (``..base``); BayesianAlgorithm inherits them and adds no core.* call of
its own, so this module does not import the ``core`` seam.
"""


from ..base import Algorithm, _name_list
from ...config_schema import PyBNFConfigModel
from ...printing import print1, print2, PybnfError
from ... import diagnostics

import copy
import json
import logging
import os
import numpy as np
from pathlib import Path
from pydantic import Field


# Preserve the original module logger name (was getLogger(__name__) in
# algorithms.py) so log records keep the 'pybnf.algorithms' channel.
logger = logging.getLogger('pybnf.algorithms')


class ChainRecord:
    """One chain's recorded history, stored as a single growing array.

    Semantically a list of draws -- ``append``, ``len``, slicing, slice assignment,
    iteration -- so every reader (``diagnostics.split_chains``,
    ``DreamAlgorithm._update_preconditioner``, the outlier reset) works on it
    unchanged, and a test that assigns a plain list in its place still works.

    The point is the pickle. ``chain_history`` is appended to once per chain per
    iteration, is never trimmed, and ``should_pickle`` keeps it, while the checkpoint
    fires once per iteration by default (``backup_every * population_size *
    smoothing``, all 1) -- so ``backup()`` re-serializes the entire history every
    iteration and the cost of a run is quadratic in ``max_iterations`` (#789). As a
    list of per-step arrays that is millions of small objects: measured on a real
    algorithm at 20 chains and 40,000 iterations, 46.45 MB and 1.335 s per
    checkpoint. As one array per chain it is a handful of buffers: 19.20 MB and
    0.0037 s, about 360x faster and half the size, with no draw dropped and no
    diagnostic value changed.

    The item shape is taken from the first value appended, so this holds both the
    ``(n_dim,)`` parameter vectors of ``chain_history`` and the scalars of
    ``ln_posterior_history``. Slicing returns a copy, as list slicing does, so a
    caller that keeps one is not aliasing a buffer that a later ``append`` may
    reallocate.
    """

    __slots__ = ('_buf', '_n')

    _INITIAL_CAPACITY = 64

    def __init__(self, values=None):
        self._buf = None
        self._n = 0
        for v in values or ():
            self.append(v)

    def append(self, value):
        value = np.asarray(value, dtype=float)
        if self._buf is None:
            self._buf = np.empty((self._INITIAL_CAPACITY,) + value.shape, dtype=float)
        elif self._n == len(self._buf):
            # Double rather than grow by one: amortizes the copy to O(1) per append.
            grown = np.empty((2 * self._n,) + self._buf.shape[1:], dtype=float)
            grown[:self._n] = self._buf
            self._buf = grown
        self._buf[self._n] = value
        self._n += 1

    def _used(self):
        """The filled prefix, without the capacity slack."""
        return self._buf[:self._n] if self._buf is not None else np.empty(0)

    def __len__(self):
        return self._n

    def __iter__(self):
        return iter(self._used())

    def __getitem__(self, key):
        return np.array(self._used()[key])

    def __setitem__(self, key, value):
        self._used()[key] = value

    def __eq__(self, other):
        """Compare element-wise against any sequence, as the list this replaced did.

        Keeps the record a drop-in in one more place: an assertion or a caller that
        writes ``history == [a, b]`` keeps meaning what it meant. NaN compares unequal
        here, matching ``np.array_equal``; a list of floats would have said equal for
        the *same* NaN object, which is not a distinction worth preserving.
        """
        if isinstance(other, ChainRecord):
            other = other[:]
        try:
            other = np.asarray(other, dtype=float)
        except (TypeError, ValueError):
            return NotImplemented
        used = self._used()
        return used.shape == other.shape and bool(np.array_equal(used, other))

    __hash__ = None      # mutable, like the list it replaces

    def __repr__(self):
        return 'ChainRecord(%d draws)' % self._n

    def __getstate__(self):
        # Only the filled prefix goes in the pickle -- the slack is an allocation
        # detail, and this is the object whose serialization cost is the point.
        return (np.array(self._used()),)

    def __setstate__(self, state):
        (used,) = state
        # An empty record comes back with no buffer, as a new one starts, so its first append
        # takes the item shape from the value. The pickled empty prefix is a (0,) array: it has
        # lost the item shape, and doubling a capacity of 0 gives 0, so that append raised
        # IndexError. An mh or pt chain whose first simulation is still running when the first
        # backup is written (the chains run independently) is such a record, and ``-r`` then
        # stopped at that chain's first result (#990).
        self._buf = used if len(used) else None
        self._n = len(used)


def _more_iterations_would_help(error):
    """Mark a run-budget refusal that more iterations would cure, so the refusal of a resumed
    run can point at -r N (``Configuration.check_sampler_run_settings``)."""
    error.more_iterations_help = True
    return error


#: The samplers whose accept test applies beta (``BasicBayesMCMCAlgorithm``). A fresh run of
#: any other sampler refuses a beta other than 1 and any beta_range
#: (``Configuration.check_sampler_run_settings``, #860); a new sampler stays in that refusing
#: group until it is wired to read beta_list.
BETA_READERS = frozenset({'mh', 'pt'})


class MCMCFamilyConfig(PyBNFConfigModel):
    """Config shared by the whole Bayesian/MCMC family (mh, pt, am, dream,
    p_dream), co-located with the family base (ADR-0002, ADR-0006). (sa was once
    in this family; M2.2/ADR-0008 made it a standalone optimizer.)

    Holds the defaulted keys the shared ``BayesianAlgorithm`` base reads (so they
    are common to every MCMC method) plus the β-ladder ``postprocess`` hook. The
    per-method keys live on the leaf models that subclass this and co-locate with
    their algorithm class: :class:`BasicMCMCConfig` (mh/pt/sa, in basic_mcmc.py),
    :class:`AdaptiveMCMCConfig` (am, in adaptive_mcmc.py),
    :class:`DreamConfig` (dream, in dream.py) and
    :class:`PDreamConfig` (p_dream, in pdream.py). ``neg_bin_r`` stays in
    ``GlobalConfig`` -- an objfunc param read regardless of fit_type. Values are
    byte-identical to the old global defaults; under narrowing (ADR-0013) these
    keys appear only in each MCMC fit_type's own effective config. The per-fit_type
    validity of individual keys is reported by ``check_unused_keys`` in
    ``config.py``.
    """

    step_size: float = 0.2
    burn_in: int = 10000
    sample_every: int = 100
    output_hist_every: int = 100
    hist_bins: int = 10
    adaptive: int = 10000
    credible_intervals: list = Field(default_factory=lambda: [68.0, 95.0])
    beta: list = Field(default_factory=lambda: [1.0])
    continue_run: int = 0
    rhat_threshold: float = 0.0       # R-hat / ESS diagnostics live on the base
    diagnostics_every: int = 0

    # beta_range is a user input the beta-ladder postprocess consumes (geomspaces it
    # into beta_list) rather than a stored field; valid for every MCMC fit (#401).
    RUNTIME_KEYS = frozenset({'beta_range'})

    @classmethod
    def postprocess(cls, conf_dict, fit_type):
        """The β-ladder (ported from ``Configuration.postprocess_mcmc_keys``).

        Algorithms 'mh', 'pt', 'am', 'dream', 'p_dream' have similar but
        non-identical valid config keys; this builds ``beta_list`` / ``reps_per_beta``
        and reconciles ``exchange_every`` / ``population_size``. Mutates ``conf_dict``
        in place (operating on the RAW config dict, before defaults merge, so
        raw-presence checks like ``'beta' not in conf_dict`` mean "user did not set
        it"). ``config._build_config`` dispatches this uniformly; non-MCMC models
        inherit the no-op ``postprocess`` from ``PyBNFConfigModel`` (ADR-0006 #3).

        Only the config *transformations* live here now. The per-method unused-key
        *warnings* this hook used to also emit (``exchange_every``/``reps_per_beta``
        on non-pt, the sa-only ``cooling``/``beta_max``, the DREAM-only
        ``crossover_number``/``zeta``/``lambda``/``gamma_prob`` on mh/pt/am) moved to
        the unified, schema-derived ``Configuration.check_unused_keys`` (#401,
        ADR-0014), which now warns about every foreign key each MCMC fit does not own
        -- more precisely than this hook's hand-listed branches did.
        """
        # exchange_every/reps_per_beta are pt-only; pin them for the non-pt methods
        # (the warning for a user who set them on a non-pt fit comes from
        # check_unused_keys now).
        if conf_dict['fit_type'] != 'pt':
            conf_dict['exchange_every'] = np.inf
            conf_dict['reps_per_beta'] = 1
        elif 'reps_per_beta' not in conf_dict:
            conf_dict['reps_per_beta'] = 1  # Default value if using pt but didn't specify

        # Create the starting list of betas based on the various available options. Warn if tried to do something weird
        if 'beta' not in conf_dict and 'beta_range' not in conf_dict:
            conf_dict['beta'] = [1.]

        # Handle the Parallel Tempering case where reps_per_beta is specified.
        # First, check it's divisible by the population size
        if conf_dict['population_size'] % conf_dict['reps_per_beta'] != 0:
            conf_dict['population_size'] -= conf_dict['population_size'] % conf_dict['reps_per_beta']
            print1('Warning: Lowered your population_size to %i so that it is divisible by your setting for '
                   'reps_per_beta' % conf_dict['population_size'])
        # Then, we want the beta_list generated below to contain only one copy of the spread of betas to use
        # At the end, we make reps_per_beta copies of that list to arrive at the final beta list.
        subpop_size = conf_dict['population_size'] // conf_dict['reps_per_beta']

        if 'beta_range' in conf_dict:
            if len(conf_dict['beta_range']) != 2:
                raise PybnfError("Wrong number of entries in beta_range",
                                 "Config key 'beta_range' must have exactly 2 numbers: the min and the max.")
            if 'beta' in conf_dict:
                print1("Warning: Ignoring config key 'beta' because it is overridden by config key 'beta_range'")
            if conf_dict['fit_type'] != 'pt':
                print1("Warning: You used 'beta_range' with the method {}. This is an odd thing to do. Usually, you "
                       "would want all your replicates starting at the same beta value.".format(conf_dict['fit_type']))
            betalist = list(np.geomspace(conf_dict['beta_range'][0], conf_dict['beta_range'][1], subpop_size))
        elif len(conf_dict['beta']) > 1:
            betalist = conf_dict['beta']
            if conf_dict['fit_type'] != 'pt':
                print1("Warning: You specified multiple beta values with the method {}. This is an odd thing to do. "
                       "Usually, you would specify one beta value to use with all your replicates. ".format(conf_dict['fit_type']))
            if len(betalist) != subpop_size:
                print1("Warning: You specified %i beta values, so I will run %i replicates instead of using your "
                       "population_size setting" % (len(betalist), len(betalist)*conf_dict['reps_per_beta']))
                conf_dict['population_size'] = len(betalist)*conf_dict['reps_per_beta']
        else:
            betalist = conf_dict['beta'] * subpop_size  # n copies of the single beta value
            if conf_dict['fit_type'] == 'pt':
                print1("Warning: You specified a single beta value with the method pt. This makes the algorithm's "
                       "replica exchanges accomplish nothing. To make good use of this algorithm, set the key "
                       "'beta_range' or specify multiple values with the 'beta' key.")
        betalist.sort()
        betalist = betalist * conf_dict['reps_per_beta']
        conf_dict['beta_list'] = betalist

        if conf_dict['fit_type'] == 'pt' and betalist[-1] != 1:
            print1('Warning: You are about to calculate a distribution with beta=%i instead of 1. That means your '
                   'calculated distribution will be %s than the true probability distribution' %
                   (betalist[-1], 'narrower' if betalist[-1] > 1 else 'broader'))
        return conf_dict


class BayesianAlgorithm(Algorithm):
    """Superclass for Bayesian MCMC algorithms"""

    #: Whether this sampler writes a draw to samples.txt at iteration ``i`` exactly when
    #: ``burn_in < i <= max_iterations`` and ``i % sample_every == 0``. mh, pt, am, dream
    #: and p_dream all do, and :meth:`check_run_budget` refuses a run of theirs that can record
    #: no draw at all (#921). A sampler that draws on some other schedule (hmc keeps every
    #: post-warmup draw) sets it to False and overrides :meth:`check_run_budget`.
    SAMPLES_AFTER_BURN_IN = True

    @classmethod
    def recording_windows(cls, conf):
        """The records of this sampler's draws, as ``[(label, after, record, empty)]``.

        Each record takes the iterations ``i`` with ``after < i <= max_iterations`` and
        ``i % sample_every == 0``. ``label`` names ``after`` as the config does, ``record`` names
        the file(s), and ``empty`` says what the run loses if the record gets no draw.
        """
        return [('burn_in', conf['burn_in'], 'samples.txt',
                 'the run would finish with no samples, histograms or credible intervals')]

    @classmethod
    def check_run_budget(cls, conf, max_iterations=None):
        """Refuse a run in which a record of the draws gets none (#921).

        Called when a fresh run starts and when one is resumed with ``-r``
        (``Configuration.check_sampler_run_settings``, with the resumed ``max_iterations``), and
        by :meth:`start_run`, so a sampler built and started directly is covered too.
        """
        if not cls.SAMPLES_AFTER_BURN_IN:
            return
        fit_type = conf['fit_type']
        if max_iterations is None:
            max_iterations = conf['max_iterations']
        sample_every = conf['sample_every']
        if sample_every < 1:
            raise PybnfError(
                f"sample_every must be at least 1, got {sample_every}",
                f"job_type = {fit_type} records a draw every 'sample_every' iterations, so "
                f"'sample_every' must be a positive whole number.")
        windows = cls.recording_windows(conf)
        for key in dict.fromkeys(k for label, *_ in windows for k in label.split(' + ')):
            if conf[key] < 0:
                raise PybnfError(
                    f"{key} must be 0 or more, got {conf[key]}",
                    f"'{key}' counts iterations of job_type = {fit_type}, so it cannot be "
                    f"negative.")
        for n, (label, after, record, empty) in enumerate(windows):
            keys = label.split(' + ')
            defaults = ("If the config file does not set %s, %s 10000."
                        % (' or '.join(keys), 'it is' if len(keys) == 1 else 'each is'))
            lower = ' or '.join(keys)
            if max_iterations <= after:
                raise _more_iterations_would_help(PybnfError(
                    f"max_iterations ({max_iterations}) must be greater than {label} ({after}), "
                    + ("otherwise no samples will be collected." if n == 0 else
                       f"otherwise {record} gets no draw."),
                    hint=f"job_type = {fit_type} records draws into {record} only after the "
                         f"first {label} iterations. {defaults} Raise max_iterations or lower "
                         f"{lower}."))
            # The last iteration that is a multiple of sample_every records a draw if it comes
            # after the window opens (after >= 0, so this also rules out "iteration" 0).
            last_sampled = (max_iterations // sample_every) * sample_every
            if last_sampled <= after:
                raise _more_iterations_would_help(PybnfError(
                    "no iteration of this run records a sample" if n == 0 else
                    f"no iteration of this run records a draw into {record}",
                    f"job_type = {fit_type} records a draw into {record} at each iteration "
                    f"after {label} ({after}) that is a multiple of sample_every "
                    f"({sample_every}). No iteration from {after + 1} to "
                    f"max_iterations ({max_iterations}) is a multiple of {sample_every}, so "
                    f"{empty}.",
                    f"Raise max_iterations, or lower {lower} or sample_every."))

    def empty_result_error(self, resumed=False):
        """The error for a run that ended with no draw in samples.txt (#921), else None.

        check_run_budget makes a run that cannot record a draw impossible to start, and
        check_convergence keeps an R-hat stop from coming first, but a run can still stop
        early for another reason: the wall-time budget (wall_time_fit), or min_objective in a
        program that starts the sampler without ``Configuration.check_fresh_run``, which refuses
        that key for a sampler (#1072).
        Finishing such a run with "Fitting complete" and no draw is the end state #921 is
        about, so ``pybnf.main`` ends it with this error instead, after the run's files and its
        method_chain.json are written. A samples.txt that is missing altogether counts as no
        draw. None for a sampler that keeps no samples file (a reset for a replicate).
        """
        if self.samples_file is None:
            return None
        # samples.txt's own window: the first record of the draws (am's second record,
        # combined_params.txt, opens later and is not what this file reports).
        label, after = self.recording_windows(self.config.config)[0][:2]
        window = 'at each multiple of sample_every (%d) after %s (%d)' % (self.sample_every,
                                                                           label, after)
        if os.path.exists(self.samples_file):
            with open(self.samples_file) as f:
                if any(line.strip() and not line.startswith('#') for line in f):
                    return None
            what = ('before any iteration recorded a draw into samples.txt, which takes one %s'
                    % window)
        else:
            what = ('and its samples.txt (%s) is missing; that file takes a draw %s'
                    % (self.samples_file, window))
        min_objective = self.config.config.get('min_objective', float('-inf'))
        best = self.trajectory.best_score() if len(self.trajectory) else None
        out = Path(self.config.config['output_dir'])
        resumable = (out / 'alg_backup.bp').exists() or (out / 'alg_finished.bp').exists()
        resume = ['Resume it with -r N to continue sampling.'] if resumable else []
        # A resumed run kept its pickled settings, so advice to edit them must say that only a
        # fresh run reads them.
        fresh = 'start a fresh run with ' if resumed else ''
        if self.stop_reason:
            cause = self.stop_reason
            hints = resume + [('To change the budget or the window, ' + fresh if resumed else
                               'Give the run ') + 'more time (wall_time_fit), or a lower burn_in '
                              'or sample_every.']
        elif best is not None and best < min_objective:
            cause = 'min_objective (%g) was reached, at objective %g' % (min_objective, best)
            hints = ['min_objective stops a sampler at the first parameter set that scores '
                     'below it, here before any draw was recorded. '
                     + ('A resumed run keeps it, so start a fresh run without min_objective.'
                        if resumed else 'Remove min_objective.')]
        else:
            cause = 'the sampler stopped'
            hints = resume + [('To change the window, ' + fresh if resumed else 'Use ')
                              + 'a lower burn_in or sample_every.']
        return PybnfError(
            'the run ended with no recorded draw',
            f"The run stopped at iteration {min(self.iteration)} of {self.max_iterations} "
            f"({cause}) {what}. The run has no posterior samples, histograms or credible "
            f"intervals.",
            hints)

    def _has_recorded_a_draw(self, iteration):
        """Whether iterations up to ``iteration`` put a draw into every record."""
        after = max(w[1] for w in self.recording_windows(self.config.config))
        last = (iteration // self.sample_every) * self.sample_every
        return last >= 1 and last > after

    def __init__(self, config):
        super().__init__(config)
        self.num_parallel = config.config['population_size']
        self.max_iterations = config.config.get('max_iterations', config.config.get('num_samples', 0))
        self.step_size = config.config['step_size']
        self.n_dim = len(self.variables)

        # One independent Generator per parallel chain, indexed by chain index, so
        # each chain's proposal/accept draws come from its own stream regardless of
        # dask completion order (cross-chain barriers still use the root self.rng).
        self._rebuild_chain_rngs()

        self.iteration = [0] * self.num_parallel  # Iteration number that each PSet is on

        self.current_pset = None  # List of n PSets corresponding to the n independent runs
        self.ln_current_P = None  # List of n probabilities of those n PSets.

        self.burn_in = config.config['burn_in']  # todo: 'auto' option
        self.adaptive = config.config['adaptive']
        self.sample_every = config.config['sample_every']
        self.output_hist_every = config.config['output_hist_every']
        # A list of the % credible intervals to save, eg [68. 95]
        self.credible_intervals = config.config['credible_intervals']
        self.num_bins = config.config['hist_bins']

        self.wait_for_sync = [False] * self.num_parallel

        self.prior = None
        self.load_priors()

        self.samples_file = str(Path(self.config.config['output_dir']) / 'Results' / 'samples.txt')

        # Chain history for convergence diagnostics (R-hat, ESS). ChainRecord rather
        # than a list because backup() re-pickles this every iteration (#789).
        self.chain_history = [ChainRecord() for _ in range(self.num_parallel)]
        # Index into chain_history[i] before which its entries are not draws from
        # chain i. Only DREAM moves it: its outlier reset overwrites a chain's window
        # with a copy of a donor's, which keeps the archive the whitened preconditioner
        # pools well formed but would let R-hat compare a chain against a duplicate of
        # itself and read low (#787). Stays 0 for every other sampler, and for a DREAM
        # run that never resets a chain, so their diagnostics are unchanged.
        self.chain_history_valid_from = [0] * self.num_parallel
        self.ln_posterior_history = [ChainRecord() for _ in range(self.num_parallel)]

        # Convergence threshold (0 = disabled)
        self.rhat_threshold = config.config['rhat_threshold']

        # How often (in iterations) to compute the R-hat/ESS convergence
        # diagnostics. Each computation rank-normalizes/autocorrelates the last
        # 50% of the chain history, whose length grows with the run, so a fixed
        # cadence makes total diagnostic cost ~O(max_iterations^2). A stride that
        # grows with the run instead caps the number of computations (~100),
        # keeping the cost ~O(max_iterations). The *value* reported at any given
        # iteration is unchanged — only how often it is computed. 0 = auto.
        self.diagnostics_every = config.config['diagnostics_every']
        if self.diagnostics_every <= 0:
            self.diagnostics_every = max(10, self.max_iterations // 100)

        # Total model evaluations for ESS/evaluation metric
        self.total_evaluations = 0

        # Constraint satisfaction tracking
        self.all_constraints = []
        for cset in self.config.constraints:
            self.all_constraints.extend(cset.constraints)
        self.current_constraint_satisfied = [None] * self.num_parallel
        self.constraint_samples_file = str(Path(self.config.config['output_dir']) / 'Results' / 'constraint_samples.txt')

        # Per-observation log-likelihood sidecar for LOO/WAIC (ADR-0056, #438 item 4).
        # Recorded only when output_inference_data is set AND the objective is a per-point
        # likelihood (a least-squares / distance / pass-through objective has no normalized
        # density to leave one out of -- warn once and stay off so the rest of the run is
        # untouched). Like constraint satisfaction, the accepted pset's pointwise vector is
        # cached per chain at accept time (where its simdata is in hand) and written for the
        # current pset at each sample iteration, so log_likelihood.txt stays row-aligned with
        # samples.txt (the bridge reads the two in lockstep).
        self.log_likelihood_file = str(Path(self.config.config['output_dir']) / 'Results' / 'log_likelihood.txt')
        self.current_pointwise_loglik = [None] * self.num_parallel
        self._loglik_ids = None
        self._loglik_header_written = False
        self._record_loglik = bool(self.config.config.get('output_inference_data')) \
            and getattr(self.objective, 'supports_pointwise_log_likelihood', False)
        if self.config.config.get('output_inference_data') and not self._record_loglik:
            print1("Note: output_inference_data is set, but objfunc '%s' is not a per-point "
                   "likelihood, so no pointwise log-likelihoods are recorded -- the "
                   "InferenceData will omit the log_likelihood group and az.loo/az.waic will "
                   "be unavailable. Use a likelihood objfunc (chi_sq, chi_sq_dynamic, "
                   "lognormal, laplace, neg_bin, neg_bin_dynamic) for LOO/WAIC."
                   % self.config.config.get('objfunc'))

        # Check that the iteration range is valid with respect to the burnin and or adaptive iterations
        

    def _rebuild_chain_rngs(self):
        """Spawn one independent Generator per parallel chain (overrides the base
        no-op). Called at construction and after each bootstrap-replicate reseed so
        every replicate's chains are reproducible from the run seed yet distinct."""
        self.chain_rngs = self.spawn_chain_rngs(self.num_parallel)

    def load_priors(self):
        """Builds the data structures for the priors, based on the variables specified in the config."""
        self.prior = dict()  # Maps each variable name to the FreeParameter containing its scipy.stats distribution.
        for var in self.variables:
            if var.has_prior:
                self.prior[var.name] = var

    def _seeded_start_source(self):
        """``'continue_run'`` or ``'starting_params'`` when start_run seeds every chain from
        that key, else None. Mirrors the precedence in :meth:`start_run` (#1014)."""
        if self.config.config.get('continue_run') == 1:
            return 'continue_run'
        if self.config.config.get('starting_params'):
            return 'starting_params'
        return None

    def start_run(self, setup_samples=True):
        self.check_run_budget(self.config.config, self.max_iterations)

        if self.config.config['initialization'] == 'lh':
            first_psets = self.random_latin_hypercube_psets(self.num_parallel)
        else:
            first_psets = [self.random_pset() for i in range(self.num_parallel)]

        # ADR-0043 Phase 2: seed exactly one chain's initial pset at the initial_value
        # point (a no-op unless a parameter: record declares one); the other chains stay
        # random. Placed before continue_run / starting_params below so those still take
        # precedence when set -- they override every chain's start uniformly.
        first_psets[0] = self._seed_start_point_pset(first_psets[0])

        self.ln_current_P = [np.nan]*self.num_parallel  # Forces accept on the first run
        self.current_pset = [None]*self.num_parallel

        if self.config.config['continue_run'] == 1:
            self.mle_start = np.loadtxt(Path(self.config.config['output_dir']) / 'adaptive_files' / 'MLE_params.txt')
            for n in range(self.num_parallel):
                for i,p in enumerate(first_psets[n]):
                    p.value = self.mle_start[i]
        if self.config.config['starting_params'] and self.config.config['continue_run'] != 1:
            for n in range(self.num_parallel):
                for i,p in enumerate(first_psets[n]):
                    p.value = self.config.config['starting_params'][i]           
        for i in range(len(first_psets)):
            first_psets[i].name = 'iter0run%i' % i

        # Set up the output files
        # Cant do this in the constructor because that happens before the output folder is potentially overwritten.
        if setup_samples:
            with open(self.samples_file, 'w') as f:
                f.write('# Name\tLn_probability\t'+first_psets[0].keys_to_string()+'\n')
            if self._record_loglik:
                # Truncate any stale sidecar in lockstep with samples.txt above (a fresh
                # run starts both empty; a continue_run leaves both untouched, so the two
                # append in step and stay row-aligned). The id header is written lazily on
                # the first sample, once an accepted draw reveals the observation labels.
                open(self.log_likelihood_file, 'w').close()
                self._loglik_header_written = False
            if self.all_constraints:
                with open(self.constraint_samples_file, 'w') as f:
                    header = '\t'.join(c.source_line or 'constraint_%i' % i
                                       for i, c in enumerate(self.all_constraints))
                    f.write('# ' + header + '\n')
            (Path(self.config.config['output_dir']) / 'Results' / 'Histograms').mkdir(parents=True, exist_ok=True)



        return first_psets

    def got_result(self, res):
        NotImplementedError("got_result() must be implemented in BayesianAlgorithm subclass")

    def ln_prior(self, pset):
        """
        Returns the value of the prior distribution for the given parameter set

        :param pset:
        :type pset: PSet
        :return: float value of ln times the prior distribution
        """
        total = 0.
        for v, prior_var in self.prior.items():
            contribution = prior_var.prior_logpdf(pset[v])
            if not np.isfinite(contribution) and prior_var.has_bounded_support:
                logger.warning(f'Box-constrained parameter {v} reached a value outside the box.')
            total += contribution
        return total

    @staticmethod
    def _result_simdata(res):
        """The full multi-model simulation-data dict for a completed Result, wherever
        the objective was scored.

        The default worker-scoring path (``local_objective_eval=0`` with
        ``parallelize_models=1``) scores on the worker and then nulls
        ``res.simdata`` to save memory, moving the data to ``res.out``
        (:meth:`core.Job.run_simulation`). Master-side scoring
        (``parallelize_models>1``) leaves the data on ``res.simdata`` and never
        sets ``res.out``. The per-sample constraint-satisfaction and
        pointwise-loglik bookkeeping needs the whole dict either way, because
        cross-model ``.prop`` references resolve suffixes across models -- so
        reading only ``res.simdata`` handed constraint evaluation ``None`` on the
        default path and crashed (lanl/PyBNF#480)."""
        simdata = getattr(res, 'simdata', None)
        if simdata is not None:
            return simdata
        return getattr(res, 'out', None)

    def evaluate_constraints(self, simdata, chain_index):
        """
        Evaluate all constraints against simulation data and cache the pass/fail results for this chain.

        :param simdata: Simulation data dictionary
        :param chain_index: Index of the chain that was accepted
        """
        if not self.all_constraints:
            return
        if simdata is None:
            # Defensive: a genuinely missing simdata would make cross-model
            # (dotted-suffix) constraint resolution iterate ``None`` and crash
            # (lanl/PyBNF#480). Callers pass the resolved simdata via
            # _result_simdata, so this should not happen; if it ever does, skip
            # this sample's satisfaction bookkeeping rather than abort the run --
            # the prior cached vector (if any) stays in place.
            logger.debug('No simulation data available to evaluate constraints for chain %d; '
                         'skipping constraint-satisfaction bookkeeping for this sample.', chain_index)
            return
        satisfied = []
        for c in self.all_constraints:
            satisfied.append(1 if c.penalty(simdata) == 0 else 0)
        self.current_constraint_satisfied[chain_index] = satisfied

    def record_pointwise_loglik(self, res, chain_index):
        """Cache the just-accepted pset's per-observation log-likelihoods for this chain
        (ADR-0056), mirroring :meth:`evaluate_constraints`: computed here, where the
        accepted pset's simulation data is in hand, and written later by
        :meth:`sample_pset` for whichever pset is current at a sample iteration. A no-op
        unless ``output_inference_data`` is set and the objective is a likelihood; any
        failure is logged, never fatal (the run must not die for a diagnostics sidecar).

        Reads the simdata through :meth:`_result_simdata` so it works whether the
        objective was scored worker-side (data on ``res.out``) or master-side (data on
        ``res.simdata``); see lanl/PyBNF#480."""
        if not self._record_loglik:
            return
        try:
            result = self.objective.evaluate_pointwise(self._result_simdata(res), self.exp_data, res.pset)
        except Exception:
            logger.debug('Could not compute pointwise log-likelihood for chain %d',
                         chain_index, exc_info=True)
            return
        if result is None:
            return
        ids, values = result
        if self._loglik_ids is None:
            self._loglik_ids = ids
        self.current_pointwise_loglik[chain_index] = values

    # What a chain holds about its current point, each a list indexed by chain. sample_pset
    # writes the constraint record and the pointwise log-likelihoods beside the point's row of
    # samples.txt, so when a chain takes another chain's point it must take all of this with
    # it, or it writes another draw's records beside its own row (#857, #861).
    _CURRENT_POINT = ('current_pset', 'ln_current_P', 'current_constraint_satisfied',
                      'current_pointwise_loglik')

    def _exchange_current_points(self, i, j):
        """Swap chains i and j's current points, as a replica exchange does."""
        for name in self._CURRENT_POINT:
            values = getattr(self, name)
            values[i], values[j] = values[j], values[i]

    def _copy_current_point(self, source, target):
        """Give chain ``target`` a copy of chain ``source``'s current point, as an outlier
        reset does."""
        for name in self._CURRENT_POINT:
            values = getattr(self, name)
            values[target] = copy.deepcopy(values[source])

    def _appended_files(self):
        """samples.txt and the files kept row by row beside it, and the diagnostics table: each
        gets rows as the chains advance, and is cut back to the checkpoint on resume (#933)."""
        results = Path(self.config.config['output_dir']) / 'Results'
        files = [self.samples_file, getattr(self, 'constraint_samples_file', None),
                 getattr(self, 'log_likelihood_file', None), str(results / 'diagnostics.txt')]
        return super()._appended_files() + [str(f) for f in files if f]

    def _checkpoint_note(self):
        iterations = sorted(set(vars(self).get('iteration') or []))
        if not iterations:
            return ''
        if len(iterations) == 1:
            return '. At that checkpoint every chain was on iteration %d' % iterations[0]
        return ('. At that checkpoint the chains were on iterations %s'
                % _name_list(str(i) for i in iterations))

    def sample_pset(self, pset, ln_prob, chain_index=None):
        """
        Adds this pset to the set of sampled psets for the final distribution.

        :param pset:
        :type pset: PSet
        :param ln_prob: The probability of this PSet to record in the samples file.
        :type ln_prob: float
        :param chain_index: Index of the chain recording the sample, which names its row
            (:meth:`_sample_name`) and looks up its cached constraint results.
        :type chain_index: int or None
        """
        name = pset.name if chain_index is None else self._sample_name(pset, chain_index)
        with open(self.samples_file, 'a') as f:
            f.write(name+'\t'+str(ln_prob)+'\t'+pset.values_to_string()+'\n')
        if self.all_constraints and chain_index is not None and self.current_constraint_satisfied[chain_index] is not None:
            with open(self.constraint_samples_file, 'a') as f:
                f.write('\t'.join(str(x) for x in self.current_constraint_satisfied[chain_index]) + '\n')
        if self._record_loglik:
            self._write_pointwise_loglik(chain_index)

    def _sample_name(self, pset, chain_index):
        """The Name of the samples.txt row chain ``chain_index`` records now:
        ``iter<iteration>run<chain>``, the chain and the iteration recording the draw.

        The bridge to ArviZ reads a row's chain from the ``run`` and orders its draws by the
        ``iter`` (``inference_data._parse_samples``). The row used to carry the name of the
        proposal that created the state, which is neither: a pt replica exchange moves a state
        into another slot, and a dream outlier reset copies a donor's, with the name of the
        chain that proposed it, so inference_data.nc split one chain into several and cut them
        all to the shortest; and a state held through rejections, or exchanged in, carries the
        iteration it was proposed at, so the draws were out of order (#858)."""
        return 'iter%irun%i' % (self.iteration[chain_index], chain_index)

    def _write_pointwise_loglik(self, chain_index):
        """Append the current chain's cached per-observation log-likelihood vector to
        log_likelihood.txt, one row per sample so it stays row-aligned with the
        samples.txt row :meth:`sample_pset` just wrote -- the bridge reads the two in
        lockstep (ADR-0056). The id header is written lazily on the first row, once the
        observation labels are known. If a vector is somehow missing but other chains
        have recorded (essentially impossible past burn-in, where every chain has
        accepted), a NaN row preserves the alignment rather than silently dropping a row."""
        if chain_index is None:
            return
        values = self.current_pointwise_loglik[chain_index]
        if values is None:
            if self._loglik_ids is None:
                return  # nothing recorded anywhere yet -- no row to align to
            values = np.full(len(self._loglik_ids), np.nan)
        with open(self.log_likelihood_file, 'a') as f:
            if not self._loglik_header_written:
                f.write('# ' + '\t'.join(self._loglik_ids) + '\n')
                self._loglik_header_written = True
            f.write('\t'.join('%.17g' % float(v) for v in values) + '\n')

    def report_constraint_satisfaction(self, file_ext):
        """
        Read the constraint samples file and write a summary of constraint satisfaction percentages.
        :param file_ext: String to append to the output file name
        """
        if not self.all_constraints:
            return
        try:
            # ndmin=2 for the same reason as update_histograms below: loadtxt drops any
            # axis of length one, so a fit with exactly one constraint -- or one that has
            # recorded exactly one sample -- read back flat and was skipped as though
            # nothing had been recorded, writing no report at all (lanl/PyBNF#769). The
            # shape is now always (n_samples, n_constraints) and the row count decides.
            dat = np.loadtxt(self.constraint_samples_file, ndmin=2)
        except (OSError, ValueError):
            return
        if dat.shape[0] == 0:
            return
        n_samples = dat.shape[0]
        filepath = self.config.config['output_dir'] + f'/Results/constraint_satisfaction{file_ext}.txt'
        with open(filepath, 'w') as f:
            f.write('# constraint\tpercent_satisfied\tn_satisfied\tn_total\n')
            for i, c in enumerate(self.all_constraints):
                n_satisfied = int(np.sum(dat[:, i]))
                pct = 100.0 * n_satisfied / n_samples
                label = c.source_line or 'constraint_%i' % i
                f.write('%s\t%.1f%%\t%i\t%i\n' % (label, pct, n_satisfied, n_samples))

    def update_histograms(self, file_ext):
        """
        Updates the files that contain histogram points for each variable
        :param file_ext: String to append to the save file names
        :type file_ext: str
        :return:
        """
        # Read each variable's column from the samples file by its name in the header.
        #
        # The file stores the parameters in alphabetical order (PSet.keys_to_string and
        # values_to_string), while self.variables is in the order the configuration
        # declares them. Pairing the two by position gave one parameter's credible
        # intervals and histogram another parameter's samples -- binned in the wrong
        # parameter's scale -- whenever the orders differed, which is the common case
        # (lanl/PyBNF#856).
        with open(self.samples_file) as f:
            header = f.readline().lstrip('#').split()
        if header[:2] != ['Name', 'Ln_probability']:
            raise PybnfError('Cannot read the samples file %s: its first line is not the '
                             '"# Name  Ln_probability  <parameters>" header PyBNF writes.'
                             % self.samples_file)
        names = header[2:]
        # The parameter columns must be exactly this fit's free parameters. A parameter
        # with no column, a column that is not a parameter, or a name that heads two
        # columns all mean the file does not belong to this configuration, so it is
        # refused rather than read for whatever names happen to overlap.
        column = {name: 2 + i for i, name in enumerate(names)}
        declared = {v.name for v in self.variables}
        problems = []
        missing = [v.name for v in self.variables if v.name not in column]
        if missing:
            problems.append('no column for %s' % ', '.join(missing))
        extra = [name for name in names if name not in declared]
        if len(extra) == 1:
            problems.append('a column for %s, which is not a free parameter of this fit'
                            % extra[0])
        elif extra:
            problems.append('columns for %s, which are not free parameters of this fit'
                            % ', '.join(extra))
        if len(column) < len(names):
            repeated = sorted({name for name in names if names.count(name) > 1})
            problems.append('more than one column for %s' % ', '.join(repeated))
        if problems:
            raise PybnfError('Cannot write histograms or credible intervals: the samples '
                             'file %s has %s.' % (self.samples_file, '; '.join(problems)))
        cols = [column[v.name] for v in self.variables]
        #
        # ndmin=2 because genfromtxt drops any axis of length one: one free parameter
        # reads back as a 1-D array of samples, a lone sample as a 1-D array of
        # parameters, and one of each as a 0-d scalar. The old guard tested ndim and
        # so read every one of those as an empty sample set, skipping the histograms
        # and the credible intervals for the whole run while the samples file filled
        # up as normal (lanl/PyBNF#769). With ndmin the shape is always
        # (n_samples, n_variables) and the row count alone decides.
        #
        # genfromtxt returns the columns in the order usecols lists them, so column i of
        # dat_array is self.variables[i].
        dat_array = np.genfromtxt(self.samples_file, delimiter='\t', dtype=float,
                                  usecols=cols, ndmin=2)

        if dat_array.shape[0] == 0:
            logger.warning('No samples collected — skipping histogram generation')
            return

        # Open the file(s) to save the credible intervals
        cred_files = []
        for i in self.credible_intervals:
            f = open(Path(self.config.config['output_dir']) / 'Results' / f'credible{i}{file_ext}.txt', 'w')
            f.write('# param\tlower_bound\tupper_bound\n')
            cred_files.append(f)

        for i in range(len(self.variables)):
            v = self.variables[i]
            fname = self.config.config['output_dir']+f'/Results/Histograms/{v.name}{file_ext}.txt'
            # Bin in the parameter's sampling space u -- log10 for a log variable,
            # identity otherwise; ask the parameter for the transform (#412). From a
            # contiguous copy: numpy 1.26 on an AVX-512 CPU gives log10 of a strided column
            # a last bit that depends on where malloc puts the result (see
            # LiuWestFilter._theta), so the same samples could write different bin edges.
            histdata = v.to_sampling_space(np.ascontiguousarray(dat_array[:, i]))
            # Label the bin edges with the variable's actual sampling space (log10 / ln /
            # linear) so a natural-log parameter is not mislabeled 'log10' (ADR-0043).
            edge_prefix = f'{v.scale_name}_' if v.log_space else ''
            header = f'{edge_prefix}lower_bound\t{edge_prefix}upper_bound\tcount'
            hist, bin_edges = np.histogram(histdata, bins=self.num_bins)
            result_array = np.stack((bin_edges[:-1], bin_edges[1:], hist), axis=-1)
            np.savetxt(fname, result_array, delimiter='\t', header=header)

            sorted_data = sorted(dat_array[:, i])
            for interval, file in zip(self.credible_intervals, cred_files):
                n = len(sorted_data)
                want = n * (interval/100)
                # Clamp to valid indices: an interval >= 100% (or rounding at small n)
                # would otherwise drive max_index to n (IndexError) or min_index < 0
                # (silently wraps to the wrong end via negative indexing).
                min_index = max(0, int(np.round(n/2 - want/2)))
                max_index = min(n - 1, int(np.round(n/2 + want/2 - 1)))
                file.write(f'{v.name}\t{sorted_data[min_index]}\t{sorted_data[max_index]}\n')

        for file in cred_files:
            file.close()

    def should_sample(self, index):
        """Whether replica ``index`` is one whose draws form the reported posterior.

        True for every replica here, which is right for any sampler that runs
        ``num_parallel`` copies of the same target. Parallel tempering overrides it:
        its replicas sit on a beta ladder, and only the max-beta ones target the
        posterior (see :meth:`BasicBayesMCMCAlgorithm.should_sample`).

        It gates ``sample_pset``, and so decides what reaches samples.txt,
        log_likelihood.txt, the histograms and the credible intervals. The
        convergence diagnostics read the same predicate, so they describe the draws
        the run actually reports (#782).

        :param index: The chain index
        :type index: int
        :rtype: bool
        """
        return True

    def _posterior_chain_history(self):
        """The per-chain histories the convergence diagnostics run on.

        The replicas :meth:`should_sample` selects, in index order. For every sampler
        but pt that is all of them; under pt it is the max-beta replicas alone.
        Pooling a tempered replica in would mix a chain targeting p(x)**beta into a
        statistic about p(x): it inflates R-hat by the spread of the beta ladder
        (a floor that does not shrink as the run converges) and inflates ESS with
        draws that never reach samples.txt (#782).

        Each is cut to the iterations every replica has completed, tempered ones included.
        The diagnostics run when the last replica completes an iteration, and by then another
        may have completed later ones: under pt, up to the next exchange. Without the cut, the
        diagnostics.txt row of iteration N described however many draws the max-beta replicas
        had by then, so the row, and a stop on ``rhat_threshold``, depended on the order in
        which the simulations finished.

        :return: A list of per-chain histories, possibly empty.
        :rtype: list
        """
        completed = min(len(h) for h in self.chain_history)
        return [h if len(h) == completed else h[:completed]
                for i, h in enumerate(self.chain_history) if self.should_sample(i)]

    def _mark_history_overwritten(self, index, valid_from):
        """Record that ``chain_history[index]`` holds entries before ``valid_from``
        that are not draws from chain ``index``, so the diagnostics do not read them.

        The floor only ever moves forward: a chain reset twice resumes at the later
        point. Creates the list when absent, so an algorithm unpickled by ``--resume``
        from a backup written before this existed keeps working (#787).

        :param index: The chain whose recorded history was overwritten
        :type index: int
        :param valid_from: The index at which that chain's own history resumes
        :type valid_from: int
        """
        if not hasattr(self, 'chain_history_valid_from'):
            self.chain_history_valid_from = [0] * self.num_parallel
        self.chain_history_valid_from[index] = max(
            self.chain_history_valid_from[index], valid_from)

    def _diagnostics_start_floor(self):
        """The earliest index the diagnostics may read, over the chains they compare.

        A chain whose history was overwritten contributes its own resume point; the
        window has to clear the latest of them, since R-hat reads one window across
        all the chains. ``getattr`` because an algorithm unpickled by ``--resume``
        from a backup written before this attribute existed will not carry it.

        :rtype: int
        """
        valid_from = getattr(self, 'chain_history_valid_from', None)
        if not valid_from:
            return 0
        selected = [i for i in range(self.num_parallel) if self.should_sample(i)]
        return max((valid_from[i] for i in selected), default=0)

    def compute_rhat(self):
        """Rank-normalized split-R-hat per parameter (Vehtari et al. 2021).

        Thin glue over :func:`pybnf.diagnostics.rhat` (ADR-0009): reads the
        posterior-bearing part of this instance's chain history and delegates the
        pure math. Returns an ``(n_dim,)`` array, or ``None`` if there is
        insufficient history.

        A pt ladder with ``reps_per_beta = 1`` (the default) leaves exactly one such
        replica. That is still a diagnostic -- split-R-hat halves the chain, which is
        what the split in "split-R-hat" is for -- but it cannot see a chain that never
        left one mode, which is the failure pt is usually run to avoid. A between-chain
        comparison at the max beta costs twice the replicas: ``reps_per_beta = 2`` *and*
        a doubled ``population_size``, because the number of temperatures is
        ``population_size // reps_per_beta`` and a shorter ladder weakens the exchange.
        :meth:`BasicBayesMCMCAlgorithm.start_run` warns when a run hits this.
        """
        history = self._posterior_chain_history()
        if not history:
            return None
        return diagnostics.rhat(history, len(history), self._diagnostics_start_floor())

    def compute_ess(self):
        """Bulk and tail effective sample size per parameter (Vehtari et al. 2021).

        Thin glue over :func:`pybnf.diagnostics.ess` (ADR-0009): reads the
        posterior-bearing part of this instance's chain history and delegates the
        pure math. Returns ``(bulk_ess, tail_ess)`` arrays of shape ``(n_dim,)``, or
        ``(None, None)``.
        """
        history = self._posterior_chain_history()
        if not history:
            return None, None
        return diagnostics.ess(history, len(history), self._diagnostics_start_floor())

    def report_convergence_diagnostics(self, iteration):
        """
        Compute and report R-hat, ESS, and ESS/evaluation. Called every 10 iterations.
        Returns max_rhat for convergence checking, or None.
        """
        rhat = self.compute_rhat()
        max_rhat = None
        if rhat is not None:
            max_rhat = np.nanmax(rhat)
            # Name what the number is. R-hat reads as a between-chain statistic, but it is
            # computed over the replicas that carry the posterior, and under pt at the
            # default reps_per_beta = 1 that is one chain -- split-R-hat, which cannot see a
            # chain that never left one mode. Printing the count says so on the line the
            # reader is already reading, without a warning to tune out (#782).
            n_chains = len(self._posterior_chain_history())
            print1(f'Max R-hat: {max_rhat:.4f} '
                   f'({"split, 1 chain" if n_chains == 1 else f"{n_chains} chains"})')
            print2(f'R-hat per parameter: {str(np.round(rhat, 4))}')
            logger.info(f'R-hat values: {str(rhat)}')

        bulk_ess, tail_ess = self.compute_ess()
        if bulk_ess is not None:
            print1(f'Min bulk ESS: {np.nanmin(bulk_ess):.1f}  Min tail ESS: {np.nanmin(tail_ess):.1f}')
            print2(f'Bulk ESS per parameter: {str(np.round(bulk_ess, 1))}')
            print2(f'Tail ESS per parameter: {str(np.round(tail_ess, 1))}')
            logger.info(f'Bulk ESS: {str(bulk_ess)}')
            logger.info(f'Tail ESS: {str(tail_ess)}')

            if self.total_evaluations > 0:
                ess_per_eval = bulk_ess / self.total_evaluations
                print2(f'Bulk ESS/evaluation: {str(np.round(ess_per_eval, 6))}')
                logger.info(f'Bulk ESS/evaluation: {str(ess_per_eval)}')

            # Write diagnostics to file
            self._write_diagnostics(iteration, rhat, bulk_ess, tail_ess)

        return max_rhat

    def check_convergence(self, iteration, max_rhat):
        """Check if R-hat has converged below threshold. Returns True if should stop."""
        # Not before the first recorded draw: a stop there ends the run with an empty
        # samples.txt, the end state #921 is about, which no check before the run can see.
        if (self.rhat_threshold > 0
                and iteration > self.burn_in
                and self._has_recorded_a_draw(iteration)
                and max_rhat is not None
                and max_rhat <= self.rhat_threshold):
            print1(f'R-hat converged ({max_rhat:.4f} <= {self.rhat_threshold:.4f}). Stopping.')
            self.update_histograms('_final')
            self.report_constraint_satisfaction('_final')
            return True
        return False

    #: Schema version of ``Results/diagnostics_meta.json``. Adding a field is backward
    #: compatible and does not bump it; removing one, renaming one, or changing what one
    #: means does. A reader should check the major version and ignore fields it does not
    #: know.
    DIAGNOSTICS_META_SCHEMA = 'pybnf-diagnostics-meta/1'

    def _write_diagnostics_meta(self, path):
        """Write the run-level provenance of ``diagnostics.txt`` as a sidecar JSON.

        Which replicas the diagnostics compared is a property of the run, not of any
        one row, and it is what separates a between-chain R-hat from a split of a
        single chain (#782). It is deliberately *not* in ``diagnostics.txt``:

        * That file is append-only and its header is written once, by whichever PyBNF
          version started the run. ``--resume`` reloads a pickled algorithm and appends
          to the existing file -- only a *fresh* run clears ``Results/``, which
          ``pybnf.py`` does with ``shutil.rmtree`` -- so a new column or a changed
          header would let a resumed run write rows that disagree with the header
          above them, silently.
        * ``inference_data.py`` reads ``lines[0]`` as the column header and matches
          columns by name prefix, and external consumers parse it as a plain TSV. A
          machine-read table should not be reshaped to carry a label.

        The sidecar is rewritten in full on every diagnostics write, so it is correct
        after a resume and needs no append protocol of its own.

        :param path: Where to write the sidecar.
        :type path: pathlib.Path
        """
        selected = [i for i in range(self.num_parallel) if self.should_sample(i)]
        # Only the tempered sampler has a beta ladder; for the rest the replicas are
        # interchangeable copies of one target and there is no per-chain beta to name.
        betas = getattr(self, 'betas', None)
        meta = {
            'schema': self.DIAGNOSTICS_META_SCHEMA,
            'statistic': 'rank-normalized split-R-hat and bulk/tail ESS '
                         '(Vehtari et al. 2021)',
            'chains_compared': len(selected),
            'chain_replicas': selected,
            'chain_betas': [betas[i] for i in selected] if betas is not None else None,
            'num_parallel': self.num_parallel,
            # 0 unless a chain's history was overwritten (DREAM's outlier reset, #787).
            'history_starts_at': self._diagnostics_start_floor(),
        }
        with open(path, 'w') as f:
            json.dump(meta, f, indent=2, sort_keys=True)
            f.write('\n')

    def _write_diagnostics(self, iteration, rhat, bulk_ess, tail_ess):
        """Append convergence diagnostics to the diagnostics output file.

        The table's format is fixed; its run-level provenance goes to the sidecar
        written by :meth:`_write_diagnostics_meta`.
        """
        diag_file = Path(self.config.config['output_dir']) / 'Results' / 'diagnostics.txt'
        write_header = not diag_file.exists()
        param_names = [v.name for v in self.variables]
        with open(diag_file, 'a') as f:
            if write_header:
                cols = ['iteration', 'total_evaluations']
                for name in param_names:
                    cols.extend([f'rhat_{name}', f'bulk_ess_{name}', f'tail_ess_{name}'])
                f.write('# ' + '\t'.join(cols) + '\n')
            vals = [str(iteration), str(self.total_evaluations)]
            for i in range(len(param_names)):
                rhat_val = f'{rhat[i]:.6f}' if rhat is not None else 'nan'
                bulk_val = f'{bulk_ess[i]:.2f}' if bulk_ess is not None else 'nan'
                tail_val = f'{tail_ess[i]:.2f}' if tail_ess is not None else 'nan'
                vals.extend([rhat_val, bulk_val, tail_val])
            f.write('\t'.join(vals) + '\n')
        self._write_diagnostics_meta(diag_file.with_name('diagnostics_meta.json'))

    def cleanup(self):
        """Called when quitting due to error.
        Save the histograms in addition to the usual algorithm cleanup"""
        super().cleanup()
        self.update_histograms('_end')
        self.report_constraint_satisfaction('_end')
