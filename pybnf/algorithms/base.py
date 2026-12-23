"""The Algorithm base class and the module-level helpers it relies on.

Extracted from ``algorithms.py`` (M1 Step 2). The run loop resolves the three
monkeypatched names as ``core.run_job`` / ``core.as_completed`` / ``core.Job``
(ADR-0001), so it imports the ``core`` module object rather than binding those
names locally; the never-patched data classes are imported by name.
"""


from . import core
from . import best_fit_confirmation
from . import multistart_report
from .core import (
    FailedSimulation,
    JobGroup,
    MultimodelJobGroup,
    HybridJobGroup,
    result_from_completed,
)
from subprocess import run, CalledProcessError, TimeoutExpired, STDOUT
from ..pset import PSet, Trajectory, BNGLModel, NetModel, run_subprocess, _stage_and_rewrite_tfun_files, _format_bngl_number
from .. import edition
from ..bngsim_model import (
    BngsimModel,
    BngsimNfModel,
    BNGSIM_AVAILABLE,
    BNGSIM_ERROR,
    BNGSIM_BACKEND_NET,
    BNGSIM_BACKEND_NF,
    BNGSIM_BACKEND_HYBRID,
    classify_actions_for_bngsim,
    missing_bngsim_nf_action_support,
)
from ..bngsim_model.classification import (action_lines_run, bngsim_unread_action_options,
                                            runs_protocol_block, runs_simulate_protocol)
from ..bngsim_model.grid import bng2pl_network_free_refusals, check_output_grids
from ..data import sd_companions
from ..printing import print0, print1, print2, DataMismatchError, PybnfError
from ..objective import (ObjectiveCalculator, likelihood_information_criteria,
                         replicated_information_criteria)
from ..budget import format_duration
from ..registry import FIT_TYPE_REGISTRY

from abc import ABC, abstractmethod
import contextlib
import logging
import numpy as np
import os
import shutil
import copy
import traceback
import pickle
import re
from pathlib import Path
from glob import glob
from concurrent.futures import CancelledError
from collections import Counter, namedtuple
from statistics import fmean


# Preserve the original module logger name (was getLogger(__name__) in
# algorithms.py) so log records keep the 'pybnf.algorithms' channel.
logger = logging.getLogger('pybnf.algorithms')


BNGL_BACKEND_AUTO = 'auto'
BNGL_BACKEND_BNGSIM = 'bngsim'
BNGSIM_SUPPORTED_BNGL_BACKENDS = (BNGSIM_BACKEND_NET, BNGSIM_BACKEND_NF, BNGSIM_BACKEND_HYBRID)


def _bngsim_runtime_available():
    return BNGSIM_AVAILABLE and not os.environ.get('PYBNF_NO_BNGSIM')


def _bngsim_unavailable_reason():
    if os.environ.get('PYBNF_NO_BNGSIM'):
        return 'PYBNF_NO_BNGSIM is set'
    return BNGSIM_ERROR or 'bngsim is not available'


BNGL_BACKEND_BIONETGEN = 'bionetgen'


def bng2pl_by_configuration(fit_type, bngl_backend):
    """``(why, remedy)`` when the configuration itself sends every BNGL model to BNG2.pl, on any
    machine, or ``None`` (#999):

    * ``job_type = check``: :class:`~pybnf.algorithms.ModelCheck` simulates the configuration's
      own BNGL models, which run BNG2.pl, whatever ``bngl_backend`` says (it does not set its
      models up through :meth:`Algorithm._initialize_models`);
    * ``bngl_backend = bionetgen``.

    The configuration refuses these when it loads. Where ``bngl_backend = auto`` sends a model
    depends on the machine it runs on (:func:`bng2pl_plan`), so that is refused when the fit
    sets its models up: the configuration is not wrong, and it still loads, on a machine
    without bngsim, for a reader that simulates nothing (``from_pybnf`` reloads a finished
    run's configuration to read its parameter scales)."""
    if fit_type == 'check':
        return ('job_type = check simulates every BNGL model with BNG2.pl, whatever '
                'bngl_backend says',
                'To score the model on bngsim, which runs network-free experiments on its own '
                'NFsim and RuleMonkey, make the job a one-generation fit with no free '
                'parameters: job_type = de, population_size = 4, max_iterations = 1, and '
                'bngl_backend = bngsim. It reports the objective of the model as written.')
    if bngl_backend == BNGL_BACKEND_BIONETGEN:
        return ('bngl_backend = bionetgen simulates it with BNG2.pl',
                'Set bngl_backend = bngsim, which runs network-free experiments on its own NFsim '
                'and RuleMonkey (or remove the line: auto picks bngsim when it is installed).')
    return None


def bng2pl_plan(model, fit_type, bngl_backend):
    """``(why, remedy)`` when the BNGL ``model`` will be simulated by BNG2.pl, as far as that is
    known before anything runs, or ``None`` when set-up plans to run it on bngsim (#999).

    Mirrors the choice :meth:`Algorithm._initialize_models` makes for the model:

    * what :func:`bng2pl_by_configuration` says (``job_type = check``, ``bionetgen``);
    * ``bngl_backend = bngsim`` runs it on bngsim, or refuses it at set-up, never BNG2.pl;
    * ``bngl_backend = auto`` runs a model with network-free actions on bngsim only when bngsim
      is available, the bridge classifies the actions as network-free (or as the hybrid of a
      generated network and network-free simulations, for a model that generates its network),
      and the installed bngsim has each network-free engine they name; otherwise on BNG2.pl.

    A set-up step that fails at run time (writing the XML, starting the bridge) also falls back
    to BNG2.pl under ``auto``; that cannot be known here, and :meth:`_initialize_models` refuses
    it after the fact (:func:`refuse_what_bng2pl_cannot_run`)."""
    configured = bng2pl_by_configuration(fit_type, bngl_backend)
    if configured is not None or bngl_backend != BNGL_BACKEND_AUTO:
        return configured
    actions = list(model.actions)
    if not _bngsim_runtime_available():
        return ('bngl_backend = auto simulates it with BNG2.pl, because bngsim is not available '
                '(%s)' % _bngsim_unavailable_reason(),
                'Make bngsim available (install it, and unset PYBNF_NO_BNGSIM if it is set): it '
                'runs network-free experiments on its own NFsim and RuleMonkey.')
    bridge = classify_actions_for_bngsim(action_lines_run(actions, model.protocol))
    if not (bridge == BNGSIM_BACKEND_NF
            or (bridge == BNGSIM_BACKEND_HYBRID and model.generates_network)):
        return ('bngl_backend = auto simulates it with BNG2.pl, because the bngsim bridge does '
                'not support this set of actions (bngl_backend = bngsim refuses the model for '
                'that reason)',
                'A network-free experiment runs only on bngsim, so the model it is in has to be '
                'one the bngsim bridge takes.')
    missing = missing_bngsim_nf_action_support(actions)
    if missing:
        return ('bngl_backend = auto simulates it with BNG2.pl, because the installed bngsim has '
                'no %s support' % ', '.join(missing),
                'Install a bngsim build with %s support.' % ', '.join(missing))
    return None


def refuse_what_bng2pl_cannot_run(model_name, action_lines, why, remedy, experiments=()):
    """Raise when BNG2.pl, which ``why`` says will simulate the BNGL model ``model_name``,
    cannot run one of its network-free ``action_lines`` (its actions and its protocol;
    :func:`~pybnf.bngsim_model.grid.bng2pl_network_free_refusals`). Each is named by its
    experiment when its suffix is one of ``experiments`` (the ``experiment:`` names), else by
    its kind and suffix. Returns quietly when BNG2.pl can run them all (#999)."""
    refusals = bng2pl_network_free_refusals(action_lines)
    if not refusals:
        return
    named = ['%s (%s)' % ("experiment '%s'" % suffix if suffix in experiments
                          else '%s action with suffix "%s"' % (kind, suffix), message)
             for kind, suffix, message, _cause in refusals]
    causes = '; and '.join(dict.fromkeys(cause for _kind, _suffix, _message, cause in refusals))
    hints = [remedy]
    if any(suffix not in experiments for _kind, suffix, _message, _cause in refusals):
        hints.append('Or write each action the way BNG2.pl runs it: method=>"nf", t_end, and '
                     'n_steps of 1 or more, with no continue.')
    raise PybnfError(
        'Model %s: BNG2.pl cannot run %s' % (model_name, '; '.join(named)),
        'Model %s: %s, and BNG2.pl cannot run %s. BNG2.pl stops %s with the message in '
        'parentheses, because %s, so every simulation of the model would fail.'
        % (model_name, why, '; '.join(named), 'it' if len(named) == 1 else 'each', causes),
        hint=hints)


def bng2pl_drops_protocol(model):
    """Whether PyBNF's BNG2.pl path cannot run the BNGL ``model`` as written: a model that
    generates its network runs on BNG2.pl from the generated ``.net`` file (a
    :class:`~pybnf.pset.NetModel`), which carries no protocol block, so an action that runs the
    protocol block (a ``simulate_protocol`` action, or a ``parameter_scan`` or ``bifurcate``
    with ``method=>"protocol"``; :func:`runs_protocol_block`) stops BNG2.pl where it runs it
    (#926)."""
    return bool(model.generates_network and model.protocol
                and runs_protocol_block(model.actions))


def refuse_protocol_on_bng2pl(model, why, remedy):
    """Raise when set-up would simulate the BNGL ``model`` with BNG2.pl, for the reason ``why``,
    and that cannot run it (:func:`bng2pl_drops_protocol`): every simulation of the model would
    fail. ``remedy`` says what runs it. Returns quietly otherwise (#1000)."""
    if not bng2pl_drops_protocol(model):
        return
    raise PybnfError(
        'Model %s: %s, which cannot run its protocol block' % (model.name, why),
        'Model %s runs its protocol block (a simulate_protocol action, or a parameter_scan or '
        'bifurcate with method=>"protocol"), and %s. PyBNF simulates a model that generates its '
        'network with BNG2.pl from the generated .net file, which carries no protocol block, so '
        'BNG2.pl would stop where the action runs it, and every simulation of the model would '
        'fail (lanl/PyBNF#926).'
        % (model.name, why), hint=[remedy])


def _unread_options(model):
    """``[(how an action is named, [option, ...])]`` for each action ``model`` runs that names
    an option BNG2.pl reads to decide its rows and the bngsim bridge does not (#994, #1000)."""
    named = [('The action with suffix "%s"' % suffix, options)
             for suffix, options in bngsim_unread_action_options(model.actions)]
    if runs_protocol_block(model.actions):
        named += [('An action in the protocol block', options)
                  for _suffix, options in bngsim_unread_action_options(model.protocol)]
    return named


def _unread_options_note(model):
    """What a refusal of ``bngl_backend = bngsim`` says about the options ``model``'s actions
    name that the bridge does not read, and where else the model can run."""
    elsewhere = ('bngl_backend = auto or bionetgen runs it on BNG2.pl.'
                 if not bng2pl_drops_protocol(model) else
                 "PyBNF's BNG2.pl path cannot run the model either, since it cannot run the "
                 "model's protocol block (lanl/PyBNF#926), so write the action's t_end and step "
                 "count into the action itself.")
    note = ''.join(' %s names %s, which BNG2.pl reads to decide its output rows and the bridge '
                   'does not%s; %s' % (where, ', '.join(options),
                                       ' read as BNG2.pl does' if 'stop_if' in options else '',
                                       elsewhere)
                   for where, options in _unread_options(model))
    if runs_simulate_protocol(model.actions):
        note += (' Its simulate_protocol action runs the protocol block, which the bridge runs '
                 'only from a parameter_scan with method=>"protocol"; %s'
                 % ("PyBNF's BNG2.pl path cannot run it either (lanl/PyBNF#926), so write the "
                    "protocol's steps into the actions block." if bng2pl_drops_protocol(model)
                    else 'bngl_backend = auto or bionetgen runs it on BNG2.pl.'))
    return note


#: The remedy for a model that runs its protocol block with ``simulate_protocol``: no backend PyBNF
#: has runs that action, so changing the backend does not help (#1005 review).
_SIMULATE_PROTOCOL_REMEDY = (
    'The bngsim bridge does not run a simulate_protocol action, and PyBNF\'s BNG2.pl path drops '
    "the protocol block: write the protocol's steps into the actions block, or run the protocol "
    'from a parameter_scan with method=>"protocol", which the bridge runs.')


def _bng2pl_reason(model, bngl_backend, bngsim_available, bridge_backend):
    """``(why, remedy)`` for :func:`refuse_protocol_on_bng2pl` when set-up hands the BNGL
    ``model``, which generates its network, to BNG2.pl rather than to the bngsim bridge. A model
    that runs its protocol with ``simulate_protocol`` gets that action's remedy whatever the
    reason, since the bridge does not run it either."""
    simulate_protocol = runs_simulate_protocol(model.actions)
    if bngl_backend == BNGL_BACKEND_BIONETGEN:
        return ('bngl_backend = bionetgen simulates it with BNG2.pl',
                _SIMULATE_PROTOCOL_REMEDY if simulate_protocol else
                'Set bngl_backend = bngsim (or remove the line: auto picks bngsim when it is '
                'installed), which runs the protocol block.')
    if not bngsim_available:
        return ('bngl_backend = auto simulates it with BNG2.pl, because bngsim is not available '
                '(%s)' % _bngsim_unavailable_reason(),
                _SIMULATE_PROTOCOL_REMEDY if simulate_protocol else
                'Make bngsim available (install it, and unset PYBNF_NO_BNGSIM if it is set): it '
                'runs the protocol block.')
    if bridge_backend in BNGSIM_SUPPORTED_BNGL_BACKENDS:
        return ('bngl_backend = auto simulates it with BNG2.pl, because the installed bngsim '
                'lacks the network-free engine its actions name',
                'Install a bngsim build with that engine.')
    unread = _unread_options(model)
    if unread:
        remedy = ("Write each such action's t_end and step count into the action itself (and "
                  "drop a stop_if on a stochastic method or a steady-state scan), so that the "
                  "bngsim bridge runs the model.")
        if simulate_protocol:
            remedy += ' ' + _SIMULATE_PROTOCOL_REMEDY
    elif simulate_protocol:
        remedy = _SIMULATE_PROTOCOL_REMEDY
    else:
        remedy = ('Change the actions the bngsim bridge does not support (the log file names '
                  'the model), so that it runs the model.')
    return ('bngl_backend = auto simulates it with BNG2.pl, because the bngsim bridge does not '
            'support its actions' + ''.join(
                ' (%s names %s, which the bridge does not read%s)'
                % (where[0].lower() + where[1:], ', '.join(options),
                   ' as BNG2.pl does' if 'stop_if' in options else '')
                for where, options in unread), remedy)


def unusable_score(score):
    """True when an objective value cannot be used to order parameter sets (#713).

    Every optimizer decides by comparing scores, so a value that is not an ordinary
    number (or ``+inf``) does not merely give a wrong answer -- it gives no answer at
    all, silently:

    * ``None`` -- the objective declined to score (a NaN or Inf *prediction*, the
      failed-simulation path).
    * ``NaN`` -- **inert in every comparison**. ``nan < best`` is False, so it never
      becomes the new best; ``nan > threshold`` is also False, so it is never rejected
      as bad either. The parameter set is neither accepted nor discarded, and the fit
      finishes reporting no error. lanl/PyBNF#707 was one producer of such a score.
    * ``-inf`` -- the mirror image: it wins every comparison forever, so one degenerate
      evaluation (a density that overflowed, say) pins itself as the best fit for the
      rest of the run.
    * anything not numeric at all -- a user post-processing script assigns
      ``res.score`` directly and is not obliged to assign a number.

    ``+inf`` is **not** unusable: it is this codebase's established "discard this
    parameter set" sentinel, written by the #388 handler and by the worker path, and it
    orders correctly against every real score.
    """
    if score is None:
        return True
    try:
        value = float(score)
    except (TypeError, ValueError):
        return True
    return np.isnan(value) or value == -np.inf


#: One simulation of the best fit that produced a usable log-likelihood, together with what
#: the objective profiled while scoring it: ``noise`` the analytically profiled noise scales
#: (ADR-0108), ``linear`` the profiled observable coefficients (ADR-0132), and ``at_bound``
#: the names the bounded solve held at a declared bound in this run.
#:
#: The profiled values ride WITH the log-likelihood they were profiled beside, rather than in
#: lists of their own, so every rule that drops a run from the reported average drops its
#: profiled values with it (#743). Two rules do: a run the objective could not score at all,
#: and a run that scored a different number of points from the rest. Both apply to a profiled
#: value by the same argument they apply to the log-likelihood -- a scale profiled over a
#: different set of scored points is a different quantity -- and ``profiled_noise.txt`` /
#: ``profiled_linear.txt`` are the only place these estimates are reported, so an average
#: over the wrong runs is a wrong reported parameter value, not a wrong caveat.
_ScoredReplicate = namedtuple('_ScoredReplicate',
                              ['log_likelihood', 'n', 'noise', 'linear', 'at_bound'])


def _replicate_number(row):
    """j, for a row of bootstrapped_parameter_sets.txt named bootstrap_run_j; infinity for a row
    named otherwise, which no replicate's checkpoint can account for."""
    name = row.split()[0] if row.split() else ''
    prefix = 'bootstrap_run_'
    if name.startswith(prefix) and name[len(prefix):].isdigit():
        return int(name[len(prefix):])
    return float('inf')


def _name_list(names):
    """'a', 'a and b', or 'a, b and c'."""
    names = list(names)
    return names[0] if len(names) == 1 else '%s and %s' % (', '.join(names[:-1]), names[-1])


def _mean_by_name(maps):
    """``{name: mean}`` over every name any of ``maps`` carries, averaged over just the maps
    that carry it, in sorted name order. A name a run did not profile is absent from that
    run's map rather than zero in it, which is the distinction this keeps."""
    names = sorted(set().union(*maps)) if maps else []
    return {name: fmean([m[name] for m in maps if name in m]) for name in names}


class Algorithm(ABC):
    """Base class for every PyBNF fit type ("method"); defines the run-loop contract.

    **The contract (ADR-0007).** A method plugs into the framework by subclassing
    ``Algorithm`` and implementing exactly two abstract methods:

    * :meth:`start_run` ``() -> list[PSet]`` — the initial parameter sets to evaluate.
    * :meth:`got_result` ``(Result) -> list[PSet] | 'STOP'`` — given one completed
      result, the next parameter sets to evaluate, or the string ``'STOP'`` to end
      the run.

    plus registering itself with a config schema via
    ``@register_fit_type(..., schema=...)`` (ADR-0002, ADR-0005). The ``.name`` of any
    returned PSet, if set, MUST be unique across the run (it determines the
    simulation folder name; uniqueness is not checked elsewhere).

    Everything else the framework needs has an overridable default (``reset``,
    ``add_iterations``, ``cleanup``, ``get_backup_every``, ``should_pickle``). The
    **run loop** itself — job submission, ``as_completed`` draining, backup cadence,
    best-fit save, sim-dir teardown — lives in :meth:`run` and is shared by every
    method, not replaceable: a method customizes *what to propose*, never the outer
    loop.
    """

    # Overridable flag, set True by SimplexAlgorithm. Replaces an
    # ``isinstance(self, SimplexAlgorithm)`` check in run()'s teardown so the
    # base class does not reference a leaf subclass.
    _is_simplex = False

    # Overridable flag, set True by the gradient optimizers (#386). When True,
    # run() keeps objective scoring on the master (calc_future = None) so each
    # Result returns with its full simdata -- the per-experiment forward
    # sensitivity tensors the gradient assembly consumes (#385). The worker
    # scoring path nulls res.simdata after scoring (core.Job.run_simulation), so
    # a method that needs simdata back must opt out of it. The same base-class
    # flag pattern as _is_simplex, so run() never references a leaf subclass.
    requires_master_scoring = False

    # Overridable: False when the method submits nothing to workers, so main() starts no cluster.
    needs_cluster = True

    # Overridable: ``(message, hint)`` with which main() refuses ``-r`` for this method, or None.
    resume_refusal = None

    # Overridable flag, set True by the generational optimizers (de, cmaes, ss).
    # These propose a whole generation of parameter sets, wait for every simulation
    # in it to finish, then propose the next generation. Toward the end of each
    # generation only a few simulations are still running, so some workers sit idle by
    # design. _report_parallelism() says so, to keep that expected idle time from being
    # mistaken for a fit that is using fewer processors than it should (#621). The same
    # base-class flag pattern as _is_simplex, so run() never names a leaf subclass.
    waits_for_full_generation = False

    #: How many simulations this run can execute at once, read from dask when the run
    #: loop starts (:meth:`_count_workers`), or None when it could not be read. A
    #: generational fit that knows it can tell, from how many jobs it has in flight, when
    #: processors are idle toward the end of a round (#660 step 4, ADR-0139).
    worker_count = None

    # Overridable: the name of the setting the parallelism report points at when it
    # advises the user (#655). Most fits size their concurrency from population_size, so
    # that is the default. A fit that follows a different setting names it instead (the
    # local multi-start optimizers name their own n_starts key), and a fit where no
    # single setting controls it sets this to None, which leaves the advice talking only
    # about how many processors to reserve.
    parallelism_setting = 'population_size'

    #: The fit's total wall-clock budget (``wall_time_fit``, #529/ADR-0093), or None for
    #: an unbounded fit. Set by ``pybnf.main()`` on the algorithm it is about to run --
    #: and passed on to a refiner / reused across bootstrap replicates -- so one deadline
    #: bounds the whole run rather than each phase separately. A **class** attribute so an
    #: algorithm unpickled by ``--resume`` (which deliberately does not carry the stale
    #: deadline; see :meth:`should_pickle`) still reads a well-defined None.
    budget = None

    #: Why the last :meth:`run` stopped, when that reason must not be mistaken for
    #: convergence (today: the wall-time budget). None for an ordinary run.
    stop_reason = None

    #: Simulations the last :meth:`run` consumed results from -- what the wall-time stop
    #: reason reports, kept so the run's phase record can report it too (#564). A class
    #: attribute for the same reason ``budget`` is: an unpickled algorithm reads 0.
    completed_simulations = 0

    #: The run's executed-method record (``Results/method_chain.json``, #564/ADR-0107),
    #: or None when nothing is keeping one. Like ``budget``, it is attached by
    #: ``pybnf.main()`` and shared with the refiner, so one file describes the whole run.
    method_chain = None

    #: The noise scales this fit profiled out of the search, at the best fit
    #: (``{name: sigma_hat}``, ``noise_profiling = 1``, ADR-0108) -- captured by the
    #: end-of-run tail when it scores the best point, and written to
    #: ``Results/profiled_noise.txt``. Empty for a fit that profiles nothing (the default).
    #: A **class** attribute, replaced rather than mutated, so an unpickled algorithm -- and
    #: the run loop's own tail -- always read a well-defined empty map.
    _profiled_noise = {}
    #: The analytically profiled linear coefficients at the best fit (ADR-0132, #671), and how
    #: many of the scoring runs held each at a declared bound; ``_emit_profiled_linear`` reports.
    _profiled_linear = {}
    _profiled_linear_bound_hits = {}

    #: Name of the parameter set ``Results/information_criteria_backup.txt`` currently
    #: describes (#560), or None while no checkpoint has been written. The checkpoint costs
    #: one re-simulation, so it is skipped while this still names the best fit -- the file on
    #: disk already describes it. A **class** attribute for the same reason ``_profiled_noise``
    #: is: an algorithm unpickled from a backup written before this existed reads a
    #: well-defined None and simply writes its first checkpoint.
    _ic_checkpoint_name = None

    def __init__(self, config):
        """
        Instantiates an Algorithm with a Configuration object.  Also initializes a
        Trajectory instance to track the fitting progress, and performs various additional
        configuration that is consistent for all algorithms

        :param config: The fitting configuration
        :type config: Configuration
        """
        self.config = config
        self.exp_data = self.config.exp_data
        self.objective = self.config.obj
        logger.debug('Instantiating Trajectory object')
        self.trajectory = Trajectory(self.config.config['num_to_output'])
        self.job_id_counter = 0
        self.output_counter = 0
        self.job_group_dir = dict()
        self.fail_count = 0
        self.success_count = 0
        self.max_iterations = config.config.get('max_iterations')

        logger.debug('Creating output directory')
        if not os.path.isdir(self.config.config['output_dir']):
            os.mkdir(self.config.config['output_dir'])

        if self.config.config['simulation_dir']:
            self.sim_dir = str(Path(self.config.config['simulation_dir']) / 'Simulations')
        else:
            self.sim_dir = str(Path(self.config.config['output_dir']) / 'Simulations')
        self.res_dir = str(Path(self.config.config['output_dir']) / 'Results')
        self.failed_logs_dir = str(Path(self.config.config['output_dir']) / 'FailedSimLogs')

        # Generate a list of variable names. Under noise_profiling (ADR-0108) this is the
        # SEARCHED subset: the estimated noise scales the objective solves for analytically
        # have been partitioned out into config.profiled_noise_params, so every algorithm
        # builds its box, population and PSets over the reduced dimension without knowing
        # profiling exists. They remain estimated parameters for AIC/BIC (see
        # _compute_information_criteria) and are reported by _emit_profiled_noise.
        self.variables = self.config.variables

        # Store a list of all Model objects. Change this as needed for compatibility with other parts
        logger.debug('Initializing models')
        self.model_list = self._initialize_models()
        self._check_refiner_against_models()

        self.bootstrap_number = None
        # Retry counter for the current bootstrap replicate (0 on the first attempt).
        # _run_bootstrapping bumps it before re-resetting a rejected replicate so reset()
        # advances the RNG sub-stream and the retry resamples afresh (see reset()).
        self.bootstrap_attempt = 0
        self.best_fit_obj = None
        self.calc_future = None  # Created during Algorithm.run()
        self.models_future = None  # Scattered model_list Future; created during Algorithm.run()
        self.refine = False

        # Random number generation. Every algorithm owns its own
        # np.random.Generator (PCG64) seeded from the run's resolved seed; the
        # legacy global np.random (MT19937) is no longer used. The seed was
        # resolved + logged by pybnf._initialize_random_seed before construction.
        self._init_rng()

    def _check_refiner_against_models(self):
        """Let the ``refine_method`` that will polish this fit refuse its models now.

        The refiner is built only after the search, and it is handed these models
        (:func:`pybnf.pybnf._refine_best_fit`), so a refusal it made of them then -- a gradient
        refiner given a model ``bngl_backend = auto`` sent to BNG2.pl, which has no forward
        sensitivities -- cost the whole search. A fit type that has such a check declares a
        ``check_models(models, config)`` classmethod.
        """
        settings = self.config.config
        if settings.get('refine') != 1 or settings.get('refine_method') == settings.get('fit_type'):
            return
        entry = FIT_TYPE_REGISTRY.get(settings.get('refine_method'))
        hook = getattr(entry.cls, 'check_models', None) if entry is not None else None
        if hook is not None:
            hook(self.model_list, self.config)

    def _init_rng(self):
        """Build this algorithm's random streams from the resolved config seed.

        ``self.rng`` is the root Generator used for algorithm-level draws and for
        cross-chain coordination (replica exchange, outlier reset) that happens at
        deterministic synchronization barriers. ``self._seed_sequence`` spawns
        independent per-chain Generators on demand (:meth:`spawn_chain_rngs`).
        """
        self._base_seed = self.config.config['random_seed']
        self._reseed(np.random.SeedSequence(self._base_seed))

    def _reseed(self, seed_sequence):
        """Point this algorithm's RNG at a (possibly fresh) SeedSequence.

        Used both at construction and per bootstrap replicate, where each replicate
        gets an independent, deterministic sub-stream so its fit is reproducible
        from the run seed yet distinct across replicates.
        """
        self._seed_sequence = seed_sequence
        self.rng = np.random.default_rng(seed_sequence)

    def spawn_chain_rngs(self, n):
        """Return ``n`` independent Generators, one per parallel chain/replica.

        Spawning is deterministic in ``(seed, n)``, so chain ``i`` always draws
        from the same stream regardless of the order in which dask returns its
        results. This is what makes the parallel samplers reproducible under
        nondeterministic scheduling -- a single shared stream would interleave by
        completion order and so would not reproduce run to run.
        """
        return [np.random.default_rng(s) for s in self._seed_sequence.spawn(n)]

    def _rebuild_chain_rngs(self):
        """Hook: rebuild any per-chain Generators after a :meth:`_reseed`.

        A no-op for the single-root-Generator optimizers; :class:`BayesianAlgorithm`
        overrides it to re-spawn its ``chain_rngs`` list.
        """

    def reset(self, bootstrap):
        """
        Resets the Algorithm, keeping loaded variables and models

        :param bootstrap: The bootstrap number (None if not bootstrapping)
        :type bootstrap: int or None
        :return:

        A rejected bootstrap replicate (objective over ``bootstrap_max_obj``) is retried
        with :attr:`bootstrap_attempt` incremented by the caller; that advances the RNG
        sub-stream so the retry draws a *fresh* resample and fit rather than repeating the
        identical failing run. ``bootstrap_attempt == 0`` (the first try, and every
        non-bootstrap reset) reproduces the historical replicate-only seeding byte for byte.
        """
        logger.info('Resetting Algorithm for another run')
        self.trajectory = Trajectory(self.config.config['num_to_output'])
        self.job_id_counter = 0
        self.output_counter = 0
        # The next run writes its own Results directory, so nothing there describes a
        # best fit yet -- and PSet names restart from iter0run0, so a name carried over
        # from the previous run would suppress the first checkpoint (#560).
        self._ic_checkpoint_name = None
        self.job_group_dir = dict()
        self.fail_count = 0
        self.success_count = 0

        if bootstrap is not None:
            self.bootstrap_number = bootstrap

            self.sim_dir = self.config.config['output_dir'] + f'/Simulations-boot{bootstrap}'
            self.res_dir = self.config.config['output_dir'] + f'/Results-boot{bootstrap}'
            self.failed_logs_dir = self.config.config['output_dir'] + f'/FailedSimLogs-boot{bootstrap}'
            for boot_dir in (self.sim_dir, self.res_dir, self.failed_logs_dir):
                if os.path.exists(boot_dir):
                    try:
                        shutil.rmtree(boot_dir)
                    except OSError:
                        logger.error('Failed to remove bootstrap directory '+boot_dir)
                os.mkdir(boot_dir)

            # Give this bootstrap replicate an independent, deterministic RNG
            # sub-stream (keyed by the replicate number, plus the retry counter so a
            # retried replicate resamples afresh) so the replicate's fit -- and its
            # resampled data weights -- are reproducible from the run seed yet distinct
            # from the main fit and from every other replicate/retry. The first attempt
            # keeps the historical replicate-only spawn key for backward compatibility.
            attempt = self.bootstrap_attempt
            spawn_key = (bootstrap + 1,) if attempt == 0 else (bootstrap + 1, attempt)
            self._reseed(np.random.SeedSequence(self._base_seed, spawn_key=spawn_key))
            self._rebuild_chain_rngs()

        self.best_fit_obj = None

    def _param_vec(self, pset):
        """Project a PSet onto its parameter vector in sampling space ``u``,
        ordered by ``self.variables`` (``log10`` for log-scaled parameters,
        identity otherwise).

        The single PSet→u bridge: the Bayesian samplers use it for chain history
        and proposal arithmetic, the start-point optimizers for their search
        coordinate (where it is also exposed under the name ``_u_from_pset``).
        Hoisted here from ``BayesianAlgorithm`` once the start-point optimizers
        grew the identical transform (the ≥2-user event, ADR-0009). Asks each
        parameter for its θ→u transform rather than inlining ``log10`` (#412).
        """
        return np.array(
            [v.to_sampling_space(pset[v.name]) for v in self.variables], dtype=float)

    def _pset_from_u(self, u, name=None, reflect=True):
        """Materialize a sampling-space vector ``u`` (ordered by ``self.variables``)
        into a PSet -- the inverse peer of :meth:`_param_vec`.

        Each coordinate is mapped back to a stored value by its parameter
        (``FreeParameter.from_sampling_space``) and assigned with ``set_value``,
        which folds it into the box when ``reflect`` is True. ``reflect=False``
        lets a caller reject an out-of-bounds proposal instead of folding it: the
        offending ``set_value`` raises ``OutOfBoundsException`` (DREAM relies on
        this to discard a proposal rather than reflect it).

        Hoisted here next to the forward bridge so the u-vector↔PSet conversion
        lives in one place (#412); the start-point optimizers reach it through the
        ``_u_from_pset`` / ``_pset_from_u`` alias pair in ``local_base``.
        """
        fps = [v.set_value(v.from_sampling_space(u[i]), reflect)
               for i, v in enumerate(self.variables)]
        ps = PSet(fps)
        if name is not None:
            ps.name = name
        return ps

    @staticmethod
    def _chain_index_from_name(name):
        """Parse the parallel-run index from a PSet name of the form
        ``...run<N>...`` — the ``iter%irun%i`` naming the population samplers
        and Simulated Annealing assign their per-chain PSets."""
        return int(re.search(r'(?<=run)\d+', name).group(0))

    @staticmethod
    def should_pickle(k):
        """
        Checks to see if key 'k' should be included in pickling.  Currently allows all entries in instance dictionary
        except for 'trajectory'

        'budget' is excluded too: a wall-clock deadline is meaningless once restored into
        a later process, and a resumed run is a new run of its own -- ``main()`` builds it
        a fresh budget from the same ``wall_time_fit``, so ``--resume`` grants another full
        budget rather than inheriting an already-expired one (#529). 'method_chain' is
        excluded for the same reason: it records the *phases this process executed*, and
        ``main()`` builds the resumed run its own (#564).

        :param k:
        :return:
        """
        return k not in set(['trajectory', 'calc_future', 'models_future', 'budget',
                             'method_chain'])

    def __getstate__(self):
        return {k: v for k, v in self.__dict__.items() if self.should_pickle(k)}

    def __setstate__(self, state):
        self.__dict__.update(state)
        try:
            backup_params = 'sorted_params_backup.txt' if not self.refine else 'sorted_params_refine_backup.txt'
            self.trajectory = Trajectory.load_trajectory(f'{self.res_dir}/{backup_params}',
                                                         self.config.variables, self.config.config['num_to_output'])
        except IOError:
            logger.exception('Failed to load trajectory from file')
            print1('Failed to load Results/sorted_params_backup.txt . Still resuming your run, but when I save the '
                   'best fits, it will only be the ones I\'ve seen since resuming.')
            self.trajectory = Trajectory(self.config.config['num_to_output'])

    def _initialize_models(self):
        """
        Checks initial BNGLModel instances from the Configuration object for models that
        can be reinstantiated as NetModel instances

        :return: list of Model instances
        """
        # Todo: Move to config or BNGL model class?
        # A model this set-up would hand to BNG2.pl must be one BNG2.pl can run (#999). Refused
        # first, before any network generation, naming why it goes to BNG2.pl: under auto,
        # bngsim unavailable, its bridge unable to take the actions, or an engine missing from
        # the installed build. The experiment names only name a refused action; a stand-in
        # configuration (the unit tests') has none, and its actions are named by suffix.
        experiments = getattr(self.config, '_experiment_data_keys', {})
        for m in self.config.models.values():
            if isinstance(m, BNGLModel):
                plan = bng2pl_plan(m, self.config.config.get('fit_type'),
                                   self.config.config.get('bngl_backend', BNGL_BACKEND_AUTO))
                if plan is not None:
                    refuse_what_bng2pl_cannot_run(m.name, list(m.actions) + list(m.protocol),
                                                  *plan, experiments=experiments)
        home_dir = os.getcwd()
        os.chdir(self.config.config['output_dir'])  # requires creation of this directory prior to function call
        logger.debug('Copying list of models')
        init_model_list = copy.deepcopy(list(self.config.models.values()))  # keeps Configuration object unchanged
        final_model_list = []
        init_dir = str(Path(os.getcwd()) / 'Initialize')
        bngl_backend = self.config.config.get('bngl_backend', BNGL_BACKEND_AUTO)
        auto_bngsim = bngl_backend == BNGL_BACKEND_AUTO
        explicit_bngsim = bngl_backend == BNGL_BACKEND_BNGSIM
        allow_bngsim = auto_bngsim or explicit_bngsim
        bngsim_available = _bngsim_runtime_available()
        # Match the subprocess BNGLModel/NetModel behavior: when
        # delete_old_files=0 (keep every per-evaluation file), bngsim-backed
        # models must write .gdat/.scan during execute() so the final-results
        # copy at delete_old_files==0 finds something to copy. Best-fit reruns
        # flip this on explicitly below.
        bngsim_save_files = self.config.config.get('delete_old_files', 1) == 0

        for m in init_model_list:
            bridge_backend = None
            if isinstance(m, BNGLModel):
                # The protocol block's lines with the actions, when an action runs it (#1000).
                bridge_backend = classify_actions_for_bngsim(action_lines_run(m.actions, m.protocol))
            missing_nf_support = ()
            if isinstance(m, BNGLModel) and bridge_backend in (BNGSIM_BACKEND_NF, BNGSIM_BACKEND_HYBRID):
                missing_nf_support = missing_bngsim_nf_action_support(m.actions)

            if isinstance(m, BNGLModel) and explicit_bngsim:
                if bridge_backend not in BNGSIM_SUPPORTED_BNGL_BACKENDS:
                    raise PybnfError(
                        f'bngl_backend = bngsim was requested for model {m.name}, but its BNGL actions are not '
                        'supported by the bngsim bridge.' + _unread_options_note(m))
                if not bngsim_available:
                    raise PybnfError(
                        f'bngl_backend = bngsim was requested for model {m.name}, but {_bngsim_unavailable_reason()}.'
                    )
                if missing_nf_support:
                    raise PybnfError(
                        'bngl_backend = bngsim was requested for model {}, but the installed bngsim '
                        'does not provide {} support.'.format(m.name, ', '.join(missing_nf_support))
                    )

            if isinstance(m, BNGLModel) and m.generates_network:
                logger.debug(f'Model {m.name} requires network generation')

                if not os.path.isdir(init_dir):
                    logger.debug(f'Creating initialization directory: {init_dir}')
                    os.mkdir(init_dir)
                os.chdir(init_dir)

                gnm_name = f'{m.name}_gen_net'
                default_pset = PSet([var.set_value(var.default_value) for var in self.variables])
                m.save(gnm_name, gen_only=True, pset=default_pset)
                gn_cmd = [self.config.config['bng_command'], f'{gnm_name}.bngl']
                if os.name == 'nt':  # Windows
                    # Explicitly call perl because the #! line in BNG2.pl is not supported.
                    gn_cmd = ['perl'] + gn_cmd
                try:
                    with open(f'{gnm_name}.log', 'w') as lf:
                        print2(f'Generating network for model {gnm_name}.bngl')
                        run_subprocess(gn_cmd, timeout=self.config.config['wall_time_gen'], stdout=lf, stderr=STDOUT)
                except CalledProcessError as c:
                    logger.error(f"Command {gn_cmd} failed in directory {os.getcwd()}")
                    logger.error(c.stdout)
                    print0(f'Error: Initial network generation failed for model {m.name}... see BioNetGen error log at '
                           f'{os.getcwd()}/{gnm_name}.log')
                    exit(1)
                except TimeoutExpired:
                    logger.debug("Network generation exceeded %d seconds... exiting" %
                                  self.config.config['wall_time_gen'])
                    print0("Network generation took too long.  Increase 'wall_time_gen' configuration parameter")
                    exit(1)
                except Exception:
                    # Deliberately not a bare `except:`. A Ctrl-C during network
                    # generation is the user asking to stop, not an unknown error to
                    # report as a bug, and a bare clause caught it here and reported it
                    # as one -- the same masking already removed from main()'s post-run
                    # cleanup (tests/test_pybnf_cleanup.py). KeyboardInterrupt and
                    # SystemExit now propagate; the `finally` below still restores the
                    # working directory on the way out.
                    tb = traceback.format_exc()
                    logger.debug(f"Other exception occurred:\n{tb}")
                    print0("Unknown error occurred during network generation, see log... exiting")
                    exit(1)
                finally:
                    os.chdir(home_dir)

                logger.info(f'Output for network generation of model {m.name} logged in {init_dir}/{gnm_name}.log')
                net_path = str(Path(init_dir) / f'{gnm_name}.net')
                use_bngsim = allow_bngsim and bngsim_available and bridge_backend == BNGSIM_BACKEND_NET
                use_hybrid = (
                    allow_bngsim
                    and bngsim_available
                    and bridge_backend in (BNGSIM_BACKEND_NF, BNGSIM_BACKEND_HYBRID)
                    and not missing_nf_support
                )
                if auto_bngsim and bngsim_available and bridge_backend not in BNGSIM_SUPPORTED_BNGL_BACKENDS:
                    logger.info(
                        'Model %s uses actions not supported by the `.net` bngsim bridge; '
                        'falling back to BioNetGen subprocess simulation',
                        m.name,
                    )

                if use_hybrid or use_bngsim:
                    # BNG2.pl's rules for each action's output grid (#990 review): refused here,
                    # outside the fall-back below, since BNG2.pl refuses the same actions.
                    check_output_grids(m.name, action_lines_run(m.actions, m.protocol))
                if use_hybrid:
                    # Hybrid path: generate_network already ran; now generate XML
                    # by running BNG2.pl again with generate_network + writeXML
                    logger.info(
                        'Model %s is hybrid (generate_network + NF simulate); '
                        'generating XML for bngsim network-free simulation',
                        m.name,
                    )
                    os.chdir(init_dir)
                    hybrid_name = f'{m.name}_gen_hybrid'
                    m_copy = copy.deepcopy(m)
                    m_copy.actions = ['writeXML()']
                    try:
                        m_copy.save(hybrid_name, pset=default_pset)
                    except Exception as exc:
                        if explicit_bngsim:
                            os.chdir(home_dir)
                            raise PybnfError(
                                f'bngl_backend = bngsim was requested for model {m.name}, but staging the '
                                f'hybrid BNGL for XML generation failed: {exc}'
                            )
                        logger.exception(
                            'Failed to stage the hybrid BNGL for model %s. '
                            'Falling back to subprocess simulation.',
                            m.name,
                        )
                        os.chdir(home_dir)
                        final_model_list.append(m)
                        final_model_list[-1].bng_command = m.bng_command
                        continue

                    hybrid_cmd = [self.config.config['bng_command'], f'{hybrid_name}.bngl']
                    if os.name == 'nt':
                        hybrid_cmd = ['perl'] + hybrid_cmd
                    try:
                        with open(f'{hybrid_name}.log', 'w') as lf:
                            print2(f'Generating XML for hybrid model {hybrid_name}.bngl')
                            run_subprocess(
                                hybrid_cmd,
                                timeout=self.config.config['wall_time_gen'],
                                stdout=lf,
                                stderr=STDOUT,
                            )
                    except (CalledProcessError, TimeoutExpired, Exception) as exc:
                        if explicit_bngsim:
                            raise PybnfError(
                                f'bngl_backend = bngsim was requested for model {m.name}, but hybrid XML '
                                f'generation failed: {exc}'
                            )
                        logger.exception(
                            'Hybrid XML generation failed for model %s. '
                            'Falling back to subprocess simulation.',
                            m.name,
                        )
                        os.chdir(home_dir)
                        final_model_list.append(m)
                        final_model_list[-1].bng_command = m.bng_command
                        continue
                    finally:
                        os.chdir(home_dir)

                    xml_path = str(Path(init_dir) / f'{hybrid_name}.xml')
                    if not os.path.isfile(xml_path):
                        if explicit_bngsim:
                            raise PybnfError(
                                f'bngl_backend = bngsim was requested for model {m.name}, but hybrid XML '
                                f'generation did not produce {xml_path}.'
                            )
                        logger.warning(
                            'XML file not found at %s for model %s. '
                            'Falling back to subprocess simulation.',
                            xml_path,
                            m.name,
                        )
                        final_model_list.append(m)
                        final_model_list[-1].bng_command = m.bng_command
                        continue

                    try:
                        model = BngsimNfModel(
                            m.name,
                            m.actions,
                            m.suffixes,
                            m.mutants,
                            xml_path,
                            bngl_model_lines=m.model_lines,
                            split_line_index=m.split_line_index,
                            param_names=m.param_names,
                            source_dir=os.path.dirname(os.path.abspath(m.file_path)),
                            protocol=m.protocol,
                            save_files=bngsim_save_files,
                        )
                        model.bng_command = m.bng_command
                        final_model_list.append(model)
                    except Exception as exc:
                        if explicit_bngsim:
                            raise PybnfError(
                                f'bngl_backend = bngsim was requested for model {m.name}, but bngsim NF '
                                f'bridge initialization failed: {exc}'
                            )
                        logger.exception(
                            'Failed to initialize the bngsim NF bridge for hybrid model %s. '
                            'Falling back to BNGLModel subprocess simulation.',
                            m.name,
                        )
                        final_model_list.append(m)
                        final_model_list[-1].bng_command = m.bng_command
                elif use_bngsim:
                    try:
                        logger.info(f'Using bngsim for in-process simulation of model {m.name}')
                        model = BngsimModel(m.name, m.actions, m.suffixes, m.mutants, nf=net_path,
                                            protocol=m.protocol, save_files=bngsim_save_files)
                    except Exception as exc:
                        if explicit_bngsim:
                            raise PybnfError(
                                f'bngl_backend = bngsim was requested for model {m.name}, but bngsim bridge '
                                f'initialization failed: {exc}'
                            )
                        refuse_protocol_on_bng2pl(
                            m, 'bngl_backend = auto could not set it up on bngsim (%s) and would '
                            'fall back to simulating it with BNG2.pl' % exc,
                            'Fix what stopped bngsim, or set bngl_backend = bngsim, which stops '
                            'with that reason instead of falling back.')
                        logger.exception(
                            'Failed to initialize bngsim bridge for model %s. Falling back to NetModel.',
                            m.name,
                        )
                        model = NetModel(m.name, m.actions, m.suffixes, m.mutants, nf=net_path)
                    final_model_list.append(model)
                    final_model_list[-1].bng_command = m.bng_command
                else:
                    refuse_protocol_on_bng2pl(m, *_bng2pl_reason(m, bngl_backend, bngsim_available,
                                                                 bridge_backend))
                    model = NetModel(m.name, m.actions, m.suffixes, m.mutants, nf=net_path)
                    final_model_list.append(model)
                    final_model_list[-1].bng_command = m.bng_command
            elif isinstance(m, BNGLModel) and allow_bngsim and bridge_backend == BNGSIM_BACKEND_NF:
                if not bngsim_available:
                    if explicit_bngsim:
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but {_bngsim_unavailable_reason()}.'
                        )
                    logger.info(
                        'Model %s uses NF actions, but bngsim is not available; '
                        'falling back to BioNetGen subprocess simulation',
                        m.name,
                    )
                    final_model_list.append(m)
                    continue

                if missing_nf_support:
                    if explicit_bngsim:
                        raise PybnfError(
                            'bngl_backend = bngsim was requested for model {}, but the installed bngsim '
                            'does not provide {} support.'.format(m.name, ', '.join(missing_nf_support))
                        )
                    logger.info(
                        'Model %s uses NF actions, but the installed bngsim lacks %s support; '
                        'falling back to BioNetGen subprocess simulation',
                        m.name,
                        ', '.join(missing_nf_support),
                    )
                    final_model_list.append(m)
                    continue

                # BNG2.pl's rules for each action's output grid (#990 review).
                check_output_grids(m.name, action_lines_run(m.actions, m.protocol))
                logger.info(f'Model {m.name} is NF-only; generating XML for bngsim network-free simulation')

                if not os.path.isdir(init_dir):
                    logger.debug(f'Creating initialization directory: {init_dir}')
                    os.mkdir(init_dir)
                os.chdir(init_dir)

                gnm_name = f'{m.name}_gen_xml'
                default_pset = PSet([var.set_value(var.default_value) for var in self.variables])
                m_copy = copy.deepcopy(m)
                m_copy.actions = ['writeXML()']
                try:
                    m_copy.save(gnm_name, pset=default_pset)
                except Exception as exc:
                    if explicit_bngsim:
                        os.chdir(home_dir)
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but staging the '
                            f'XML-generation BNGL failed: {exc}'
                        )
                    logger.exception(
                        'Failed to stage the XML-generation BNGL for model %s. '
                        'Falling back to subprocess simulation.',
                        m.name,
                    )
                    os.chdir(home_dir)
                    final_model_list.append(m)
                    continue

                gn_cmd = [self.config.config['bng_command'], f'{gnm_name}.bngl']
                if os.name == 'nt':
                    gn_cmd = ['perl'] + gn_cmd
                try:
                    with open(f'{gnm_name}.log', 'w') as lf:
                        print2(f'Generating XML for network-free model {gnm_name}.bngl')
                        run_subprocess(
                            gn_cmd,
                            timeout=self.config.config['wall_time_gen'],
                            stdout=lf,
                            stderr=STDOUT,
                        )
                except CalledProcessError as c:
                    logger.error(f"Command {gn_cmd} failed in directory {os.getcwd()}")
                    logger.error(c.stdout)
                    if explicit_bngsim:
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but XML generation '
                            f'failed: {c}'
                        )
                    logger.warning(
                        'XML generation failed for model %s. Falling back to subprocess simulation.',
                        m.name,
                    )
                    os.chdir(home_dir)
                    final_model_list.append(m)
                    continue
                except TimeoutExpired:
                    if explicit_bngsim:
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but XML generation '
                            'timed out.'
                        )
                    logger.warning(
                        'XML generation timed out for model %s. Falling back to subprocess simulation.',
                        m.name,
                    )
                    os.chdir(home_dir)
                    final_model_list.append(m)
                    continue
                except Exception as exc:
                    if explicit_bngsim:
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but XML generation '
                            f'failed: {exc}'
                        )
                    logger.exception(
                        'Unknown error during XML generation for model %s. '
                        'Falling back to subprocess simulation.',
                        m.name,
                    )
                    os.chdir(home_dir)
                    final_model_list.append(m)
                    continue
                finally:
                    os.chdir(home_dir)

                xml_path = str(Path(init_dir) / f'{gnm_name}.xml')
                if not os.path.isfile(xml_path):
                    if explicit_bngsim:
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but XML generation did '
                            f'not produce {xml_path}.'
                        )
                    logger.warning(
                        'XML file not found at %s for model %s. Falling back to subprocess simulation.',
                        xml_path,
                        m.name,
                    )
                    final_model_list.append(m)
                    continue

                try:
                    model = BngsimNfModel(
                        m.name,
                        m.actions,
                        m.suffixes,
                        m.mutants,
                        xml_path,
                        bngl_model_lines=m.model_lines,
                        split_line_index=m.split_line_index,
                        param_names=m.param_names,
                        source_dir=os.path.dirname(os.path.abspath(m.file_path)),
                        protocol=m.protocol,
                        save_files=bngsim_save_files,
                    )
                    model.bng_command = m.bng_command
                    final_model_list.append(model)
                except Exception as exc:
                    if explicit_bngsim:
                        raise PybnfError(
                            f'bngl_backend = bngsim was requested for model {m.name}, but bngsim NF bridge '
                            f'initialization failed: {exc}'
                        )
                    logger.exception(
                        'Failed to initialize the bngsim NF bridge for model %s. '
                        'Falling back to BNGLModel subprocess simulation.',
                        m.name,
                    )
                    final_model_list.append(m)
            else:
                logger.info(f'Model {m.name} does not require network generation')
                final_model_list.append(m)
        os.chdir(home_dir)
        # A set-up step above that failed under auto and fell back to BNG2.pl (#999): the
        # foreseeable cases were refused at the top of the loop, so a BNG2.pl model whose
        # actions BNG2.pl cannot run here got there by such a fallback. It used to leave every
        # simulation to fail. A BngsimModel is a NetModel by inheritance but runs in process.
        originals = {m.name: m for m in init_model_list}
        for model in final_model_list:
            if not isinstance(model, BNGLModel) or isinstance(model, BngsimModel):
                continue
            original = originals[model.name]
            refuse_what_bng2pl_cannot_run(
                model.name, list(original.actions) + list(original.protocol),
                'bngl_backend = auto could not set it up on bngsim (the log file says why) and '
                'fell back to simulating it with BNG2.pl',
                'Fix what stopped bngsim, or set bngl_backend = bngsim, which stops with that '
                'reason instead of falling back.', experiments=experiments)
        # Off-diagonal cross-product pruning (#484, ADR-0069): attach each model's emit-set
        # (the full output suffixes any consumer reads) to the *runtime* model, so the
        # backend execute() simulates only the scored (action, condition) diagonal. Set here
        # rather than in config because this method rebuilds the models (a fresh
        # BngsimModel/NetModel per model drops config-set attributes -- the same reason the
        # gradient path sets set_scored_suffixes on the model_list, not in config). A model
        # config left out of emit_suffixes gets None -> pruning off -> byte-identical. Rides
        # copy.copy/scatter to the workers alongside the model.
        emit_suffixes = getattr(self.config, 'emit_suffixes', {}) or {}
        if emit_suffixes:  # only edition-2 Mechanism-A jobs; else models keep the None default
            for model in final_model_list:
                model.emit_suffixes = emit_suffixes.get(model.name)
        nuisance = self.config._nuisance_params() if hasattr(self.config, '_nuisance_params') else set()
        if nuisance:
            nuisance_frozen = frozenset(nuisance)
            for model in final_model_list:
                model._nuisance_params = nuisance_frozen
        return final_model_list

    @abstractmethod
    def start_run(self):
        """
        Called by the scheduler at the start of a fitting run.
        Must return a list of PSets that the scheduler should run.

        Algorithm subclasses optionally may set the .name field of the PSet objects to give a meaningful unique
        identifier such as 'gen0ind42'. If so, they MUST BE UNIQUE, as this determines the folder name.
        Uniqueness will not be checked elsewhere.

        :return: list of PSets
        """

    @abstractmethod
    def got_result(self, res):
        """
        Called by the scheduler when a simulation is completed, with the pset that was run, and the resulting simulation
        data

        :param res: result from the completed simulation
        :type res: Result
        :return: List of PSet(s) to be run next or 'STOP' string.
        """

    def score_result(self, res):
        """Make sure this Result carries an objective value, and return it.

        Does nothing when the workers already scored it (the default path, where an
        ObjectiveCalculator was scattered). Otherwise normalizes, post-processes, and
        scores it here on the master, which is the path a smoothing / model-parallel /
        gradient fit takes. Anything that goes wrong penalizes this one evaluation with an
        infinite objective rather than crashing the run (lanl/PyBNF#388).

        Split out of :meth:`add_to_trajectory` so the end-of-fit confirmation stage
        (#659), which scores results it deliberately does not put in the trajectory, goes
        through exactly the same path the fit did.

        This is also where an unusable objective value is turned into ``+inf`` (#713).
        Doing it here covers every algorithm: the run loop calls this (through
        :meth:`add_to_trajectory`) *before* it reads ``res.score`` for the
        ``min_objective`` check and before it hands the result to the algorithm's own
        ``got_result``, which is where each optimizer reads the score.
        """
        # Evaluate the objective if it wasn't done on workers. This dispatch tests for None
        # and nothing else on purpose: a NaN is a score that WAS computed, not the absence of
        # one, so re-scoring it here would re-run normalize() over already-normalized simdata
        # (the transforms rewrite the column in place) on top of repeating the objective.
        # Validity is judged below, after both paths have converged.
        if res.score is None:
            try:
                res.normalize(self.config.config['normalization'])
                # Do custom postprocessing, if any
                try:
                    res.postprocess_data(self.config.postprocessing)
                except Exception:
                    logger.exception('User-defined post-processing script failed')
                    traceback.print_exc()
                    print0('User-defined post-processing script failed')
                    res.score = np.inf
                else:
                    res.score = self.objective.evaluate_multiple(res.simdata, self.exp_data, res.pset, self.config.constraints)
            except DataMismatchError:
                # The data and the simulation do not match, the same for every parameter set:
                # end the run with the message. Scored as ``inf`` here, it gave a gradient,
                # smoothing or model-parallel fit ``inf`` at every point and still reported a
                # best fit (#1030).
                raise
            except Exception:
                # Any other failure while normalizing or scoring this one parameter set
                # penalizes this evaluation, not the whole run. See lanl/PyBNF#388.
                logger.exception(f'Objective evaluation failed for Result {res.name}')
                res.score = np.inf
                print1(f'Objective evaluation failed for Result {res.name}; discarding this parameter set')
        # Both paths land here -- the master-scored one above AND a result the workers
        # already scored, which is the default path and formerly reached no check at all
        # (the old guard was nested inside the branch above). An unusable score becomes the
        # +inf that means "discard this parameter set", so the optimizers only ever compare
        # orderable values. See unusable_score for why NaN and -inf are as bad as None.
        if unusable_score(res.score):
            unusable = res.score
            res.score = np.inf
            logger.warning(f'Result {res.name} has an unusable objective value ({unusable!r}), '
                           f'which cannot be ordered against other parameter sets')
            logger.warning(f'Discarding Result {res.name} as having an infinite objective function value')
            print1(f'Result {res.name} has an unusable objective value ({unusable!r}).  '
                   f'Discarding this parameter set')
        return res.score

    def add_to_trajectory(self, res):
        """
        Adds the information from a Result to the Trajectory instance
        """
        self.score_result(res)
        logger.debug(f'Adding Result {res.name} to Trajectory with score {res.score:.4f}')
        self.trajectory.add(res.pset, res.score, res.name)

    def random_pset(self):
        """
        Generates a random PSet based on the distributions and bounds for each parameter specified in the configuration

        :return:
        """
        logger.debug("Generating a randomly distributed PSet")
        pset_vars = []
        for var in self.variables:
            pset_vars.append(var.sample_initial_value(self.rng))
        return PSet(pset_vars)

    def _seed_start_point_pset(self, sampled_pset):
        """Pin the parameters that declare a start point to it, in ONE pset.

        ADR-0043 Phase 2, re-pointed at the unified carrier by ADR-0117. The declared start
        point -- ``start_point = <p> <v>`` lines and ``parameter:`` records'
        ``initial_value:`` fields alike, resolved and validated into
        ``Configuration.start_point`` -- is where the search/walk should begin (a PEtab
        ``nominalValue``, a published optimum). Exactly one member of a population
        algorithm's initial population is seeded there: this helper takes a member already
        drawn from the prior/bounds and overwrites each parameter that declares a start,
        leaving every other parameter at its sampled draw. So a partially-specified seed is
        still a complete pset -- pinned where a start was given, drawn otherwise.

        Returns ``sampled_pset`` unchanged when nothing declares a start point (the common
        case), so runs without one are byte-for-byte unaffected. Only this one member is
        ever touched, so the rest of the population keeps the full diversity global search
        (de/pso/ss) needs; this is distinct from the sampler-only ``starting_params``, which
        overrode *every* chain uniformly.

        Reading the config's resolved dict rather than ``FreeParameter.value`` is what makes
        the carrier universal: ``.value`` is unset for a no-prior record (whose start the
        loader folds into ``p1`` in sampling space instead) and unreachable from a legacy
        ``*_var`` conf, so it could never have carried the start point for every declaration
        style. Values in the dict are already validated against the declared box, so
        ``set_value`` here can never fold one.
        """
        declared = getattr(self.config, 'start_point', None) or {}
        if not declared:
            return sampled_pset
        # Only the FIRST start is pinned. ``MultiStartOptimizer`` re-enters the inner
        # search's start_run once per start, so without this gate a declared start point
        # would re-seed one member of every start's population -- turning an n_starts
        # multi-start into n partially degenerate searches, and disagreeing with the
        # start-point optimizers, where a declared start pins start 0 and leaves the rest
        # scattered. ``_start_index`` is absent on a single-start algorithm, hence the 0
        # default (#583).
        if getattr(self, '_start_index', 0) != 0:
            return sampled_pset
        fps = [v.set_value(declared[v.name], reflect=False) if v.name in declared
               else sampled_pset.get_param(v.name)
               for v in self.variables]
        seeded = PSet(fps)
        seeded.name = sampled_pset.name
        return seeded

    def random_latin_hypercube_psets(self, n):
        """
        Generates n random PSets with a latin hypercube distribution. Variables
        with bounded initialization distributions follow the Latin hypercube;
        the others are randomized independently from their initializer.

        :param n: Number of psets to generate
        :return:
        """
        logger.debug("Generating PSets using Latin hypercube sampling")
        num_uniform_vars = sum(1 for var in self.variables
                               if var.has_bounded_initialization)

        # Generate latin hypercube of dimension = number of uniformly distributed variables.
        rands = latin_hypercube(n, num_uniform_vars, self.rng)
        psets = []

        for row in rands:
            # Initialize the variables
            # Convert the 0 to 1 random numbers to the required variable range
            pset_vars = []
            rowindex = 0
            for var in self.variables:
                if var.has_bounded_initialization:
                    pset_vars.append(var.initial_value_from_quantile(row[rowindex]))
                    rowindex += 1
                else:
                    pset_vars.append(var.sample_initial_value(self.rng))
            psets.append(PSet(pset_vars))
        return psets

    def _job_models(self, model_slice=None):
        """Return the ``(models, model_slice)`` pair to hand a Job.

        Prefer the model_list Future scattered once per fit in :meth:`run` (so a
        submit re-pickles only a lightweight Future, not the whole model graph);
        the Job resolves and slices it worker-side. Fall back to a concrete
        (already-sliced) list when no scatter is available -- e.g. make_job
        called outside run() (some tests). ``model_slice`` is ``(start, stop)``
        or ``None`` for the whole list. See issue #416.
        """
        if self.models_future is not None:
            return self.models_future, model_slice
        if model_slice is None:
            return self.model_list, None
        return self.model_list[model_slice[0]:model_slice[1]], None

    def make_job(self, params, replicate_offset=0):
        """
        Creates a new Job using the specified params, and additional specifications that are already saved in the
        Algorithm object
        If smoothing or model-level parallelism is turned on, makes grouped subjobs.

        ``replicate_offset`` shifts every job's replicate index by a fixed amount. Under
        the default ``stochastic_seed`` policy a stochastic simulation's seed is derived
        from the parameter values and the replicate index and nothing else, so running the
        same parameter set again with the same index reproduces the same trajectory
        exactly. The end-of-fit confirmation stage (#659) needs fresh trajectories for a
        parameter set the fit has already run, so it asks for an offset past every index
        the fit itself used. Zero, the default, is the ordinary path and is unchanged.

        :param params:
        :type params: PSet
        :param replicate_offset: Amount to add to every job's replicate index
        :type replicate_offset: int
        :return: list of Jobs
        """
        # A PSet an Algorithm returns from got_result can carry its own offset (ADR-0135,
        # #661): the run loop submits it through here with none, so this is where a request
        # for a fresh draw of an already-scored parameter set is honoured.
        if not replicate_offset:
            replicate_offset = int(getattr(params, 'replicate_offset', 0) or 0)
        if params.name:
            job_id = params.name
        else:
            self.job_id_counter += 1
            job_id = 'sim_%i' % self.job_id_counter
        logger.debug(f'Creating Job {job_id}')
        if self.config.config['smoothing'] > 1 and self.config.config['parallelize_models'] > 1:
            # Create smoothing replicates, and partition each replicate's model list across jobs
            newjobs = []
            replica_subjob_ids = []
            model_count = len(self.model_list)
            rep_count = self.config.config['parallelize_models']
            for rep in range(self.config.config['smoothing']):
                replica_id = '%s_rep%i' % (job_id, rep)
                newnames = []
                for part in range(rep_count):
                    thisname = '%s_part%i' % (replica_id, part)
                    newnames.append(thisname)
                    models, mslice = self._job_models(
                        (model_count*part//rep_count, model_count*(part+1)//rep_count))
                    newjobs.append(core.Job(models,
                                       params, thisname, self.sim_dir, self.config.config['wall_time_sim'],
                                       self.calc_future, self.config.config['normalization'], dict(),
                                       bool(self.config.config['delete_old_files']),
                                       replicate_index=replicate_offset + rep,
                                       stochastic_seed_policy=self.config.config['stochastic_seed'],
                                       model_slice=mslice))
                replica_subjob_ids.append((replica_id, newnames))
            new_group = HybridJobGroup(job_id, replica_subjob_ids)
            for n in new_group.subjob_ids:
                self.job_group_dir[n] = new_group
            return newjobs
        elif self.config.config['smoothing'] > 1:
            # Create multiple identical Jobs for use with smoothing
            newjobs = []
            newnames = []
            for i in range(self.config.config['smoothing']):
                thisname = '%s_rep%i' % (job_id, i)
                newnames.append(thisname)
                # calc_future is supposed to be None here - the workers don't have enough info to calculate the
                # objective on their own
                models, mslice = self._job_models()
                newjobs.append(core.Job(models, params, thisname,
                                   self.sim_dir, self.config.config['wall_time_sim'], self.calc_future,
                                   self.config.config['normalization'], dict(),
                                   bool(self.config.config['delete_old_files']),
                                   replicate_index=replicate_offset + i,
                                   stochastic_seed_policy=self.config.config['stochastic_seed'],
                                   model_slice=mslice))
            new_group = JobGroup(job_id, newnames)
            for n in newnames:
                self.job_group_dir[n] = new_group
            return newjobs
        elif self.config.config['parallelize_models'] > 1:
            # Partition our model list into n different jobs
            newjobs = []
            newnames = []
            model_count = len(self.model_list)
            rep_count = self.config.config['parallelize_models']
            for i in range(rep_count):
                thisname = '%s_part%i' % (job_id, i)
                newnames.append(thisname)
                # calc_future is supposed to be None here - the workers don't have enough info to calculate the
                # objective on their own
                models, mslice = self._job_models(
                    (model_count*i//rep_count, model_count*(i+1)//rep_count))
                newjobs.append(core.Job(models,
                                   params, thisname, self.sim_dir, self.config.config['wall_time_sim'],
                                   self.calc_future, self.config.config['normalization'], dict(),
                                   bool(self.config.config['delete_old_files']),
                                   replicate_index=replicate_offset,
                                   stochastic_seed_policy=self.config.config['stochastic_seed'],
                                   model_slice=mslice))
            new_group = MultimodelJobGroup(job_id, newnames)
            for n in newnames:
                self.job_group_dir[n] = new_group
            return newjobs
        else:
            # Create a single job
            models, mslice = self._job_models()
            return [core.Job(models, params, job_id,
                    self.sim_dir, self.config.config['wall_time_sim'], self.calc_future,
                    self.config.config['normalization'], self.config.postprocessing,
                    bool(self.config.config['delete_old_files']),
                    replicate_index=replicate_offset,
                    stochastic_seed_policy=self.config.config['stochastic_seed'],
                    model_slice=mslice)]


    def output_results(self, name='', no_move=False):
        """
        Tells the Trajectory to output a log file now with the current best fits.

        This should be called periodically by each Algorithm subclass, and is called by the Algorithm class at the end
        of the simulation.
        :return:
        :param name: Custom string to add to the saved filename. If omitted, we just use a running counter of the
        number of times we've outputted.
        :param no_move: If True, overrides the config setting delete_old_files=2, and does not move the result to
        overwrite sorted_params.txt
        :type name: str
        """
        if name == '':
            name = str(self.output_counter)
            self.output_counter += 1
        alias = None
        if self.refine:
            # A refine's END-OF-RUN output is the RUN's end-of-run output, so it is
            # written under the conventional name too, not only the refine_-prefixed one.
            # Historically sorted_params_final.txt kept the PRE-refine point while
            # information_criteria.txt (which the refiner rewrites from the same tail)
            # described the refined one -- two files in Results/ disagreeing about which
            # parameter set they describe, with the conventional name carrying the point
            # the user's requested method chain did not end on (#564).
            if name == 'final':
                alias = 'final'
            name = f'refine_{name}'
        filepath = f'{self.res_dir}/sorted_params_{name}.txt'
        logger.info(f'Outputting results to file {filepath}')
        self.trajectory.write_to_file(filepath)

        # If the user has asked for fewer output files, each time we're here, move the new file to
        # Results/sorted_params.txt, overwriting the previous one.
        if self.config.config['delete_old_files'] >= 2 and not no_move:
            logger.debug("Overwriting previous 'sorted_params.txt'")
            noname_filepath = f'{self.res_dir}/sorted_params.txt'
            if os.path.isfile(noname_filepath):
                os.remove(noname_filepath)
            os.replace(filepath, noname_filepath)
            # That single file is already the alias: everything collapses into it.
        elif alias is not None:
            alias_path = f'{self.res_dir}/sorted_params_{alias}.txt'
            logger.info(f'Also outputting the refined results to {alias_path}')
            self.trajectory.write_to_file(alias_path)

    def backup(self, pending_psets=()):
        """
        Create a backup of this algorithm object that can be reloaded later to resume the run

        :param pending_psets: Iterable of PSets that are currently submitted as jobs, and will need to get re-submitted
            when resuming the algorithm
        :return:
        """

        logger.info('Saving a backup of the algorithm')
        # Save a backup of the PSets
        self.output_results(name='backup', no_move=True)

        try:
            self._save_backup_pickle(pending_psets)
        except IOError as e:
            logger.exception('Failed to save backup of algorithm')
            print1('Failed to save backup of the algorithm.\nSee log for more information')
            if e.strerror == 'Too many open files':
                print0('Too many open files! See "Troubleshooting" in the documentation for how to deal with this '
                       'problem.')

        # Then the other half of a scoreable result: the absolute log-likelihood behind the
        # information criteria, which lives in no parameter table (#560). LAST, because it is
        # the only part of a checkpoint that can take a while -- it re-simulates the best fit
        # -- and a kill during it must not leave the resume state a whole interval behind the
        # parameter sets it belongs with.
        self._checkpoint_information_criteria()

    def _save_backup_pickle(self, pending_psets):
        """Write alg_backup.bp: this algorithm and the PSets that are out for evaluation."""
        # How long each file the run appends to is at this checkpoint, so that a resume can cut
        # off what the run writes after it, which the resumed run writes again (#933).
        self._appended_file_sizes = self._appended_file_sizes_now()

        # Save to a temporary file first, so we can't get interrupted and left with no backup.
        os.replace(self._write_temporary_backup(pending_psets),
                   '{}/alg_backup.bp'.format(self.config.config['output_dir']))

    def _write_temporary_backup(self, pending_psets):
        temppicklepath = '{}/alg_backup_temp.bp'.format(self.config.config['output_dir'])
        try:
            with open(temppicklepath, 'wb') as f:
                pickle.dump((self, pending_psets), f)
        except OSError:
            # Part of a backup is of no use, and would take up room on a disk that may be full.
            with contextlib.suppress(OSError):
                os.remove(temppicklepath)
            raise
        return temppicklepath

    def check_backup_can_be_saved(self, pending_psets):
        """Refuse ``-r N`` if :meth:`save_added_iterations` could not save the run, while its files
        are still as they were. This writes the run as loaded to the temporary file, which that
        save then writes again."""
        try:
            self._write_temporary_backup(pending_psets)
        except OSError as e:
            raise self._cannot_save_added_iterations(e)

    def save_added_iterations(self, pending_psets):
        """Save the run ``-r N`` has just extended, before it starts.

        The checkpoint it was loaded from has the budget from before the extension. A run that
        ended, or was stopped, before its next checkpoint left that one in place, and the N
        iterations were lost: another ``-r N`` counted from the old budget, and a bare ``-r``
        finished the shorter run. Only the pickle is written. sorted_params_backup.txt, which a
        resume reads beside it, is already the one of this checkpoint."""
        try:
            self._save_backup_pickle(pending_psets)
        except OSError as e:
            raise self._cannot_save_added_iterations(e)

    def _cannot_save_added_iterations(self, error):
        output_dir = self.config.config['output_dir']
        return PybnfError(
            'Could not save the extended run in %s: %s' % (output_dir, error),
            'PyBNF could not save the run with the iterations you added to it in %s (%s), so '
            'it did not start. A later resume would not have counted them.' % (output_dir, error),
            hint='Make sure that folder can be written to and has free space, then resume again.')

    def _appended_files(self):
        """The files this algorithm appends a row to as it runs, as paths.

        A resumed run starts again from its last checkpoint, so whatever was appended after it
        is appended again (#933). These files are recorded at each checkpoint and cut back on
        resume (:meth:`rewind_appended_files`). An optimizer writes its other outputs whole, so
        here it is only a bootstrap replicate's bootstrapped_parameter_sets.txt, which gets a
        row as each replicate is accepted. The samplers add their own."""
        if self.bootstrap_number is None:
            return []
        return [str(Path(self.config.config['output_dir']) / 'Results' /
                    'bootstrapped_parameter_sets.txt')]

    def _appended_file_sizes_now(self):
        return {path: os.path.getsize(path) for path in self._appended_files()
                if os.path.isfile(path)}

    def _may_hold_rows_after_checkpoint(self, path):
        """For a backup saved before checkpoints recorded file lengths: whether ``path``, one of
        :meth:`_appended_files`, may hold rows written after the checkpoint, which a resume
        would write again. In general that is any row of results, as opposed to a header line,
        which starts with ``#``. For bootstrapped_parameter_sets.txt the checkpoint's place is
        known without a length: every backup of a replicate comes after the rows of the
        replicates before it, so only a row of this replicate or a later one counts."""
        with open(path) as f:
            rows = [line for line in f if line.strip() and not line.startswith('#')]
        if (self.bootstrap_number is not None
                and Path(path).name == 'bootstrapped_parameter_sets.txt'):
            return any(_replicate_number(row) >= self.bootstrap_number for row in rows)
        return bool(rows)

    #: What to do about a backup that is refused because an older PyBNF saved it.
    _OLDER_BACKUP_HINT = ('Start the run again, or resume it with the PyBNF that saved it and '
                          'then remove the duplicated rows from these files by hand.')

    def check_appended_files(self):
        """Refuse a resume whose appended files cannot be cut back to its checkpoint, changing
        nothing. Called when the backup is loaded; :meth:`rewind_appended_files` cuts them only
        once the resumed run is about to start.

        A file shorter than at the checkpoint, or gone, has been changed since, and resuming
        would add to a record that no longer matches the run's state. A backup saved before
        checkpoints recorded these lengths cannot be cut back, so it is refused if any of the
        files may hold rows written after the checkpoint."""
        files = self._appended_files()
        recorded = vars(self).get('_appended_file_sizes')
        if recorded is None:
            written = [p for p in files
                       if os.path.isfile(p) and self._may_hold_rows_after_checkpoint(p)]
            if written:
                names = [Path(p).name for p in written]
                raise PybnfError(
                    'Backup has no record of the length of %s at its checkpoint' % written[0],
                    'This run was saved by an older PyBNF, which did not record the length of '
                    '%s at its last checkpoint. A resumed run starts again from that checkpoint, '
                    'so it would write a second time the rows written after it%s.'
                    % (_name_list(names), self._checkpoint_note()),
                    hint=self._OLDER_BACKUP_HINT)
            return
        for path, size in sorted(recorded.items()):
            if os.path.isfile(path) and os.path.getsize(path) >= size:
                continue
            where = ''
            if not os.path.isabs(path):
                where = (' The run recorded the path relative to the folder it was started in; '
                         'PyBNF looks for it in %s.' % os.getcwd())
            if not os.path.isfile(path):
                raise PybnfError(
                    '%s, written by this run up to the checkpoint being resumed, is missing'
                    % path,
                    '%s is missing. At the checkpoint this run resumes from, it held %d bytes, '
                    'and a resumed run adds to it from there.%s' % (path, size, where),
                    hint='Resume from the folder the run was started in, restore the file, or '
                         'start the run again.')
            raise PybnfError(
                '%s is shorter than at the checkpoint being resumed' % path,
                '%s is %d bytes now; at the checkpoint this run resumes from it held %d bytes. A '
                'resumed run adds to it from that point, so the file would no longer match the '
                'run.' % (path, os.path.getsize(path), size),
                hint='Restore the file, or start the run again.')

    def _checkpoint_note(self):
        """For the refusal of an older backup: where the checkpoint is, to say which rows a
        resumed run writes again. Empty here; the samplers give each chain's iteration."""
        return ''

    def rewind_appended_files(self):
        """Cut every file the run appends to back to its length at the checkpoint being resumed.

        A file that did not exist then was written after it, and is removed. The rows removed
        are the ones the resumed run writes again, from the checkpoint on: without this, those
        iterations were in the samples twice, and in the histograms and credible intervals
        made from them, and a bootstrap replicate was in bootstrapped_parameter_sets.txt twice
        (#933). Refuses first, changing nothing, what :meth:`check_appended_files` refuses."""
        self.check_appended_files()
        recorded = vars(self).get('_appended_file_sizes')
        if recorded is None:
            return
        cut = []
        for path in self._appended_files():
            if not os.path.isfile(path):
                continue
            size = recorded.get(path)
            if size is None:
                os.remove(path)
                cut.append(path)
            elif os.path.getsize(path) > size:
                with open(path, 'r+b') as f:
                    f.truncate(size)
                cut.append(path)
        if cut:
            logger.info('Cut back to the checkpoint being resumed: %s' % ', '.join(cut))
            print1('Removed what the run wrote after its last checkpoint from %s; the resumed '
                   'run continues from that checkpoint and writes it again.'
                   % _name_list(sorted({Path(p).name for p in cut})))

    def get_backup_every(self):
        """
        Returns a number telling after how many individual simulation returns should we back up the algorithm.
        Makes a good guess, but could be overridden in a subclass
        """
        return self.config.config['backup_every'] * self.config.config['population_size'] * \
            self.config.config['smoothing']

    def add_iterations(self, n):
        """
        Adds n additional iterations to the algorithm.
        May be overridden in subclasses that don't use self.max_iterations to track the iteration count
        """
        self.max_iterations += n

    def prepare_resume(self):
        """Called once on an algorithm reloaded from a backup by ``-r``, before it runs again.

        A no-op here. An algorithm whose backups from an earlier PyBNF hold less than its own
        do overrides it to fill the gap (``Adaptive_MCMC.prepare_resume``, #990)."""

    def _fold_group_result(self, res):
        """Accumulate one completed sub-result into its JobGroup (smoothing /
        model-level parallelism). Returns the combined Result once every sub-job
        in the group has finished, or None if more are still pending.

        Split out of run() so the folding decision can be unit-tested without a
        dask client. See tests/test_run_loop.py.
        """
        group = self.job_group_dir.pop(res.name)
        done = group.job_finished(res)
        if not done:
            return None
        return group.average_results()

    def _record_result_and_decide(self, res):
        """Classify a completed (already group-folded) result, record it in the
        trajectory, and decide what the run loop should do next.

        Returns ``'STOP'`` to end the run, or the list of PSets the algorithm
        wants evaluated next. Raises ``PybnfError`` on a fatal condition (all
        jobs failing with none succeeding, or a cancelled future).

        Split out of run() so these decisions can be unit-tested without a dask
        client. See tests/test_run_loop.py.
        """
        if isinstance(res, FailedSimulation):
            if res.fail_type >= 1:
                self.fail_count += 1
            tb = '\n'+res.traceback if res.fail_type == 1 else ''

            logger.debug('Job %s failed with code %d%s' % (res.name, res.fail_type, tb))
            if res.fail_type >= 1:
                print1(f'Job {res.name} failed')
            else:
                print1(f'Job {res.name} timed out')
            if self.success_count == 0 and self.fail_count >= self.config.config['max_failed_simulations']:
                raise PybnfError('Aborted because all jobs are failing',
                                 'Your simulations are failing to run. Logs from failed simulations are saved in '
                                 'the FailedSimLogs directory. For help troubleshooting this error, refer to '
                                 'https://lanl.github.io/PyBNF/troubleshooting.html#failed-simulations')
        elif isinstance(res, CancelledError):
            raise PybnfError('PyBNF has encountered a fatal error. If the error has occurred on the initial run please verify your model '
                            'is functional. To resume the run please restart PyBNF using the -r flag')
        else:
            self.success_count += 1
            logger.debug('Job %s complete', res.name)

        self.add_to_trajectory(res)
        if res.score < self.config.config['min_objective']:
            logger.info('Minimum objective value achieved')
            print1('Minimum objective value achieved')
            return 'STOP'
        response = self.got_result(res)
        if response == 'STOP':
            self.best_fit_obj = self.trajectory.best_score()
            logger.info(f"Stop criterion satisfied with objective function value of {self.best_fit_obj}")
            print1(f"Stop criterion satisfied with objective function value of {self.best_fit_obj}")
            return 'STOP'
        return response

    def run(self, client, resume=None, debug=False):
        """Main loop for executing the algorithm.

        Submits work, drains completions through :meth:`_drain_job_pool`, and then runs
        the end-of-fit path -- final parameter sets, best-fit simulations, information
        criteria, the inference-data sidecar, the backup rename, the sim-dir teardown.
        That path is reached the same way however the loop ended: on the algorithm's own
        stop criterion, on an exhausted job pool, or on the wall-time budget
        (``wall_time_fit``, #529). A budgeted run is a *finished* run whose search was
        cut short, so it writes exactly what a converged one writes; only
        :attr:`stop_reason` differs (ADR-0093).
        """

        self.stop_reason = None
        self.completed_simulations = 0
        if self.refine:
            logger.debug('Setting up Simplex refinement of previous algorithm')

        backup_every = self.get_backup_every()

        logger.debug('Generating initial parameter sets')
        if resume:
            psets = resume
            logger.debug('Resume algorithm with the following PSets: %s' % [p.name for p in resume])
        else:
            psets = self.start_run()

        # Record where this fit actually began, before anything is scored (#583, ADR-0117).
        # Placed here because it is the one point every family passes through with its start
        # in hand: the start-point optimizers resolved theirs in __init__, the populations and
        # samplers in the start_run() just above, and a resumed run has none of either.
        self._emit_start_point(psets, resumed=bool(resume))

        if not os.path.isdir(self.failed_logs_dir):
            os.mkdir(self.failed_logs_dir)

        # Decide where the objective is scored. The default offloads scoring to
        # the workers (scatter an ObjectiveCalculator) for parallelism. A
        # gradient optimizer instead needs every Result's simdata back on the
        # master to assemble the residual Jacobian (#386), so it forces
        # master-side scoring via requires_master_scoring -- the worker path
        # would otherwise null res.simdata after scoring (#385).
        if self.config.config['local_objective_eval'] == 0 and self.config.config['smoothing'] == 1 and \
                self.config.config['parallelize_models'] == 1 and not self.requires_master_scoring:
            calculator = ObjectiveCalculator(self.objective, self.exp_data, self.config.constraints)
            [self.calc_future] = client.scatter([calculator], broadcast=True)
        else:
            self.calc_future = None

        # Scatter the parameter-independent model_list once and broadcast it to
        # every worker, so each job submission carries a lightweight Future
        # instead of re-serializing the whole model graph on every evaluation
        # (parameters live in the separate PSet). Jobs resolve and slice it
        # worker-side; see make_job and core.Job._get_models. Mirrors the
        # calc_future scatter above (issue #416).
        #
        # Both scattered Futures (models_future here, calc_future above) are
        # handed to client.submit below as *direct kwargs* -- NOT left buried as
        # Job attributes. dask only substitutes a Future for its concrete value
        # when the Future is a direct submit arg; a Future pickled inside the Job
        # deserializes broken on the worker under distributed >= 2026.6.0 and
        # raises on .result() (lanl/PyBNF #476). core.run_job rebinds the resolved
        # values onto the Job. See core._ResolvedFuture.
        [self.models_future] = client.scatter([self.model_list], broadcast=True)

        pending = dict()  # Maps pending futures to tuple (PSet, job_id).
        if self._budget_spent():
            # The budget was already gone before a single job was submitted (model
            # loading / network generation ate it). Launch nothing -- an expired budget
            # means "stop launching new work" -- and go straight to the finalize path,
            # which reports whatever this run has (nothing, on a fresh fit).
            self.stop_reason = self._wall_time_stop_reason(0)
        else:
            jobs = []
            for p in psets:
                jobs += self.make_job(p)
            jobs[0].show_warnings = True  # For only the first job submitted, show warnings if exp data is unused.
            logger.info('Submitting initial set of %d Jobs' % len(jobs))
            futures = []
            for job in jobs:
                f = client.submit(core.run_job, job, True, self.failed_logs_dir,
                                  models=self.models_future, calc=self.calc_future)
                futures.append(f)
                pending[f] = (job.params, job.job_id)
            # With a wall-time budget, bound the blocking wait for the next completion by
            # what is left of it, so the deadline lands on time even while every worker is
            # mid-simulation: as_completed then raises TimeoutError out of next() instead
            # of blocking until a simulation happens to finish (#529). Without a budget the
            # call is exactly the historical one.
            pool_kwargs = {'timeout': self.budget.remaining()} if self.budget is not None else {}
            pool = core.as_completed(futures, with_results=True, raise_errors=False, **pool_kwargs)
            self.worker_count = self._count_workers(client)
            self._report_parallelism(client, len(futures), len(psets))
            self.completed_simulations = self._drain_job_pool(client, pool, pending, backup_every, debug)

        logger.info("Cancelling %d pending jobs" % len(pending))
        client.cancel(list(pending.keys()))
        self._finalize_run(client)

    def expected_parallelism(self):
        """How many parameter sets this fit has out for evaluation at once once it is under
        way, or None when that is however many the run loop submits in its first batch
        (#655).

        The run loop knows only the size of the first batch of jobs it submits. For most
        fits that is also how many run at once for the rest of the fit, so the default
        here is None and :meth:`_report_parallelism` uses the first batch. A fit whose
        first batch is a one-time initialization round of a different size overrides this
        and returns the number it settles at, so the parallelism report describes the fit
        rather than its opening move. Scatter search is the case that prompted this: it
        starts with ``init_size`` parameter sets and then runs
        ``population_size * (population_size - 1)`` simulations per iteration forever
        after.

        Count parameter sets, not jobs. One parameter set is several jobs under
        ``smoothing`` or ``parallelize_models``, and :meth:`_report_parallelism` applies
        that multiplier itself.
        """
        return None

    @staticmethod
    def _count_workers(client):
        """How many simulations ``client`` can run at once: the threads of every connected
        worker, summed, from dask's scheduler information, which a local cluster and a
        cluster run both provide. ``None`` when it cannot be read; anything that goes wrong
        is logged and never stops a fit (#660 step 4)."""
        try:
            workers = client.scheduler_info().get('workers', {})
            count = sum(int(w.get('nthreads', 1) or 1) for w in workers.values())
        except Exception:
            logger.debug('Could not read the number of connected workers from dask', exc_info=True)
            return None
        return count if count > 0 else None

    def _report_parallelism(self, client, jobs_in_flight, psets_in_flight=None):
        """Log how many jobs the fit runs at once against how many workers connected, and
        warn when the two differ by a large margin (#621).

        How many simulations a fit runs at once follows its settings, usually
        population_size, not how many processors were reserved. When many more workers
        connect than there are jobs to run, the extra workers sit idle for the whole run
        and nothing else would say so, so a user can reserve several machines and quietly
        use a fraction of them. The opposite, many more jobs than workers, means work
        queues up and the larger population buys no extra speed. Either way both numbers go
        in the log so a finished run can be looked at afterwards.

        The number reported is the one the fit sustains, from :meth:`expected_parallelism`,
        which is not always the size of the first batch of jobs the run loop submits
        (#655). When the two differ, the first batch is a one-time initialization round, so
        it is reported as such and the warnings are decided on the sustained number.
        ``psets_in_flight`` is how many parameter sets that first batch of jobs came from,
        which is how a parameter-set count is converted into a job count; None means one
        job per parameter set.

        Only cluster runs are reported. A local run's worker count is exactly what the user
        asked for through parallel_count, so there is nothing to compare it against. The
        worker count comes from dask; anything that goes wrong reading it is logged and
        never stops a fit.
        """
        # A local run hands its Client the LocalCluster it drives, so client.cluster is set.
        # A cluster run connects to a scheduler by file or address and has no such object.
        if getattr(client, 'cluster', None) is not None:
            return
        try:
            n_workers = len(client.scheduler_info().get('workers', {}))
        except Exception:
            logger.exception('Could not read the number of connected workers from dask, '
                             'so the parallelism report is skipped')
            return
        if n_workers <= 0:
            return

        n_jobs = self.expected_parallelism()
        if n_jobs is None or n_jobs <= 0:
            n_jobs = jobs_in_flight
        elif psets_in_flight:
            # expected_parallelism() counts parameter sets, but one parameter set is more
            # than one job when smoothing runs replicates of it or parallelize_models
            # splits it across models. The first batch shows how many jobs a parameter set
            # becomes, and that ratio holds for the rest of the fit.
            n_jobs = int(round(n_jobs * jobs_in_flight / psets_in_flight))

        logger.info('Parallelism: the fit runs %d job(s) at a time and %d worker(s) are '
                    'connected.' % (n_jobs, n_workers))

        notes = []
        # A first batch of a different size is a one-time initialization round. Say so, so
        # that a user watching the start of the fit is not surprised by it and does not
        # read it as how busy the fit will be.
        if jobs_in_flight != n_jobs:
            notes.append('This fit begins with a one-time round of %d job(s) before it '
                         'settles at %d.' % (jobs_in_flight, n_jobs))
        # A generational fit drains each generation to almost nothing before starting the
        # next, so some idle time is expected with one and should not be read as a fault.
        if self.waits_for_full_generation:
            notes.append('This fit runs one generation at a time and waits for all of it '
                         'to finish before starting the next, so some idle time toward '
                         'the end of each generation is expected.')
        note = (' ' + ' '.join(notes)) if notes else ''

        # Name the setting that sizes the concurrency, when one setting does. A fit where
        # none does (profile likelihood, whose concurrency follows how many parameters it
        # profiles) leaves the advice to talk about processors only.
        setting = self.parallelism_setting
        by_setting = ('the fitting settings, mainly %s,' % setting) if setting \
            else 'the fitting settings,'
        raise_setting = ('raising %s or ' % setting) if setting else ''
        lower_setting = ('lowering %s or ' % setting) if setting else ''

        # A factor of two in either direction is the "large margin" that draws a warning.
        if n_workers >= 2 * n_jobs:
            msg = ('The fit runs only %d job(s) at a time but %d worker(s) are connected, '
                   'so about %d worker(s) will sit idle. How many jobs run at once is set '
                   'by %s not by how many processors were reserved. '
                   'Consider %sreserving fewer processors.%s'
                   % (n_jobs, n_workers, n_workers - n_jobs, by_setting,
                      raise_setting, note))
            logger.warning(msg)
            print1('Warning: ' + msg)
        elif n_jobs >= 2 * n_workers:
            msg = ('The fit runs %d job(s) at a time but only %d worker(s) are connected, '
                   'so jobs will queue and the extra jobs buy no extra speed. How many '
                   'jobs run at once is set by %s not by how many processors were '
                   'reserved. Consider %sreserving more processors.%s'
                   % (n_jobs, n_workers, by_setting, lower_setting, note))
            logger.warning(msg)
            print1('Warning: ' + msg)
        elif note:
            # The counts are close, but there is still something worth putting on the
            # record for this run.
            logger.info(note.strip())

    def _finalize_run(self, client=None):
        """The end-of-fit path: stop reason, final parameter sets, best-fit artifacts,
        teardown.

        ``client`` is the dask client the run was driven with, which the best-fit
        confirmation stage (#659) needs because it submits simulations of its own. It is
        optional so a caller that has no client -- some tests -- still gets every other
        artifact; that stage is the only thing skipped without one.

        Reached the same way however the search ended -- the algorithm's own stop
        criterion, an exhausted job pool, or the wall-time budget -- because a budgeted run
        is a *finished* run whose search was cut short and writes exactly what a converged
        one writes (ADR-0093). Split out of :meth:`run` so a method that does **not** drive
        the propose/score loop still writes the same artifacts every other fit type does,
        rather than forking the tail: today that is ``job_type = ms``, whose unit of work is
        a trajectory segment rather than a PSet evaluation and which therefore overrides
        :meth:`run` (as ``hmc`` does, for the same reason). Everything here reads
        :attr:`trajectory` and :attr:`stop_reason` and nothing about how they were filled.
        """
        self._announce_stop_reason()
        # How every start of a multi-start fit did, next to why the fit stopped -- both are
        # statements about the run rather than about its best parameter set, and a fit whose
        # starts all failed still has this to report even though it has no best fit below.
        self._emit_multistart_summary()

        # Write the final parameter sets, then copy the best simulations into the results
        # folder. A run that stopped before any result came back (an expired budget, an
        # immediately exhausted pool) has no parameter sets at all, so there is nothing to
        # write, copy, re-simulate, or score -- say so rather than raising out of an
        # otherwise-finished run.
        if len(self.trajectory) == 0:
            logger.warning('No parameter set completed, so there is no best fit to report')
            print1('No simulation completed, so there is no best fit to report.')
        else:
            # Decide which of the top parameter sets is really the best before anything
            # reads the best fit below. For a stochastic model the search ranked its
            # candidates on one noisy simulation each, so the entry holding the lowest
            # value is often just the one that got lucky (#659). A no-op for every
            # deterministic fit.
            self._confirm_best_fit(client)
            self.output_results('final')
            best_name = self.trajectory.best_fit_name()
            best_pset = self.trajectory.best_fit()
            self._copy_best_fit_sims(best_pset, best_name)
            self._rerun_best_fit_to_save_data(best_pset)
            self._emit_best_fit_bngl(best_pset, best_name)
            self._emit_information_criteria(self._compute_information_criteria(
                best_pset, replicates=self._information_criteria_replicates(), client=client))
            self._emit_profiled_noise()
            self._emit_profiled_linear()
        self._finalize_backup_pickle()
        self._teardown_sim_dir()
        # Results/inference_data.nc is not written here but by the driver, once the fit is
        # recorded and known to have draws (pybnf.pybnf._write_inference_data, #1130).

        logger.info("Fitting complete")

    def _drain_job_pool(self, client, pool, pending, backup_every, debug):
        """Drain completed jobs until the run stops, resubmitting what the algorithm asks
        for. Mutates ``pending`` (the in-flight future -> (PSet, job_id) map) and returns
        the number of results consumed.

        :meth:`run`'s inner loop, extracted so its three exits -- the algorithm's own
        ``'STOP'``, an exhausted pool, and the wall-time budget (#529) -- are one unit
        that can be exercised without the surrounding setup. A budget exit records
        :attr:`stop_reason` and leaves the pending futures for ``run`` to cancel, exactly
        as a ``'STOP'`` exit does: the difference between a budgeted stop and a converged
        one is the reason, not the artifacts.
        """
        sim_count = 0
        backed_up = True
        while True:
            if sim_count % backup_every == 0 and not backed_up:
                self.backup(self._pending_psets(pending))
                backed_up = True
            try:
                f, res = next(pool)
            except StopIteration:
                logger.warning('Job pool exhausted unexpectedly — no pending futures remain. '
                               'This can happen when all proposed parameter sets in a generation '
                               'are out of bounds. Ending run.')
                print1('Warning: job pool exhausted (all proposals may have been out of bounds). Ending run.')
                break
            except TimeoutError:
                # The budget ran out while every worker was still busy; the in-flight
                # simulations are abandoned (run() cancels them next).
                self.stop_reason = self._wall_time_stop_reason(sim_count)
                break
            res = result_from_completed(f, res, pending[f][0], pending[f][1])
            del pending[f]
            # For smoothing / model-parallel runs, accumulate sub-results into
            # their group and skip ahead until the group is complete. Only a real
            # Result belongs to a group: a cancelled future is not a sub-job's output
            # but the absence of one, and carries no ``name`` to fold under, so it goes
            # straight to the fatal-condition check below -- the same one it reaches on
            # an ungrouped fit, which tells the user to restart with ``-r``. Folding it
            # first raised ``AttributeError`` out of the run loop instead (#712), losing
            # that guidance on exactly the long grouped fits worth resuming. The two
            # other collection loops in this file type-check before folding for the same
            # reason.
            if isinstance(res, core.Result) and (self.config.config['smoothing'] > 1
                                                 or self.config.config['parallelize_models'] > 1):
                res = self._fold_group_result(res)
                if res is None:
                    continue
            sim_count += 1
            backed_up = False
            decision = self._record_result_and_decide(res)
            if decision == 'STOP':
                break
            # The completed result is recorded first (it is already paid for), then the
            # budget decides whether anything new may be launched.
            if self._budget_spent():
                self.stop_reason = self._wall_time_stop_reason(sim_count)
                break
            # Submit the next round of jobs the algorithm asked for.
            new_futures = []
            for ps in decision:
                new_js = self.make_job(ps)
                for new_j in new_js:
                    new_f = client.submit(core.run_job, new_j, (debug or self.fail_count < 10),
                                          self.failed_logs_dir,
                                          models=self.models_future, calc=self.calc_future)
                    pending[new_f] = (ps, new_j.job_id)
                    new_futures.append(new_f)
            logger.debug('Submitting %d new Jobs' % len(new_futures))
            pool.update(new_futures)
        return sim_count

    @staticmethod
    def _pending_psets(pending):
        """The PSets of ``pending``, which a resumed run submits again: each once, although it is
        several jobs under smoothing or parallelize_models, and in the order they went out. (One
        that was scored early because one of its jobs failed is still among them, see #918.)

        Two PSets with equal values both count. They used to be collected in a set, which kept one
        of them, because a PSet is compared by its values. A resumed ``de`` run then waited for a
        result that never came, and ended there with exit code 0."""
        return list({id(pset): pset for pset, _ in pending.values()}.values())

    def _budget_spent(self):
        """Whether this fit's total wall-clock budget (``wall_time_fit``) is gone.
        Always False when no budget was configured (the default)."""
        return self.budget is not None and self.budget.expired()

    def _wall_time_stop_reason(self, sim_count):
        """The one-line reason a wall-time budget stop is reported under (#529).

        Deliberately in universal terms -- elapsed time, simulations completed, best
        objective so far -- because there is no iteration counter shared by every fit
        type (a generation, a start, and a chain step are all "one iteration" to
        different algorithms).
        """
        best = self.trajectory.best_score() if len(self.trajectory) else None
        # A held-back reserve means this phase stopped short of the run's own deadline,
        # on purpose, to leave the refine something to run on (#564). Say so, or the
        # elapsed time will not add up against wall_time_fit for anyone reading it.
        allowance = ''
        if self.budget.reserve > 0:
            allowance = (', less %d s reserved for the refine (wall_time_refine_frac)'
                         % int(round(self.budget.reserve)))
        return ('Wall-time budget reached: %sstopped after %s (wall_time_fit = %d s%s) and %d completed '
                'simulation(s), with a best objective of %s.'
                % ('the refine ' if self.refine else '',
                   format_duration(self.budget.elapsed()), int(self.budget.limit), allowance, sim_count,
                   ('%.10g' % best) if best is not None else 'n/a (no completed simulation)'))

    def _announce_stop_reason(self):
        """Log, print, and record why a run stopped, when it stopped for a reason the
        user must not mistake for convergence (today: the wall-time budget, #529).

        The durable half is ``Results/stop_reason.txt``: a budgeted run writes the same
        artifacts a converged one writes, so the *presence* of this file -- and nothing
        in the scoreable outputs -- is what tells a downstream consumer the fit hit its
        deadline instead of its stop criterion. A no-op for an ordinary run.

        A refine's reason is **appended** rather than written over the fit's: both phases
        share one Results directory, and a run where the search hit the deadline AND the
        polish did has two facts to report, not one that replaces the other (#564). The
        per-phase, machine-readable form of the same thing is ``method_chain.json``.
        """
        if not self.stop_reason:
            return
        logger.info(self.stop_reason)
        print1(self.stop_reason)
        path = str(Path(self.res_dir) / 'stop_reason.txt')
        try:
            with open(path, 'a' if self.refine else 'w') as f:
                f.write(self.stop_reason + '\n')
        except Exception:
            logger.exception('Failed to write stop_reason.txt')

    def _best_fit_confirmation_settings(self):
        """How many candidate parameter sets to run again at the end of a stochastic fit,
        and how many times to run each, as a ``(candidates, replicates)`` pair (#659).

        Ten and ten under a modern edition, which the issue's arithmetic says removes about
        ninety percent of the optimism in the reported objective value. Off under the
        legacy edition, whose whole contract is that a conf that does not name an edition
        keeps behaving exactly as it always has (ADR-0031); a legacy fit that wants the
        stage names the two keys itself, and one whose models are stochastic is told so at
        config load. An explicit value wins under either edition.
        """
        modern = edition.is_modern(edition.resolve_edition(self.config.config.get('edition')))
        default = 10 if modern else 0
        candidates = self.config.config.get('best_fit_candidates')
        replicates = self.config.config.get('best_fit_replicates')
        return (default if candidates is None else int(candidates),
                default if replicates is None else int(replicates))

    def _replicates_would_differ(self):
        """Whether running a parameter set again would actually give a different answer.

        True when some model is stochastic, with one exception: under an ``_honorbngl``
        seed policy an explicit ``seed=>N`` in a BNGL action is honored verbatim, so every
        run of that model reproduces one trajectory. When that pins every stochastic model
        in the fit there is nothing for replicates to average over, and running them would
        only spend simulations. This is the same trap ``smoothing`` guards against in
        ``Configuration._check_smoothing_misuse``.
        """
        models = list(self.config.models.values())
        stochastic = [m for m in models if getattr(m, 'stochastic', False)]
        if not stochastic:
            return False
        policy = str(self.config.config.get('stochastic_seed') or 'auto')
        if policy.endswith('_honorbngl') and all(getattr(m, 'seeded', False) for m in stochastic):
            return False
        return True

    def _confirm_best_fit(self, client):
        """Decide which of the top parameter sets a stochastic fit really found, by running
        each of them again several times and ranking them by average objective value (#659).

        A stochastic model gives a different objective value every time it is run, so every
        value the search recorded is a noisy measurement of that parameter set rather than
        a fixed number. The search picks its answer by taking the best value it ever saw,
        over tens of thousands of parameter sets, so the winner of that comparison is very
        often the parameter set that happened to get a lucky simulation. Two things then
        come out wrong: the reported objective value is the best of many noisy draws and so
        is optimistic by a wide margin, and the reported parameter values are not the best
        ones found.

        This runs the top ``best_fit_candidates`` parameter sets ``best_fit_replicates``
        more times each, ranks them by their average, records the winner as the run's best
        fit (:meth:`pybnf.pset.Trajectory.pin_best`, so every later artifact agrees on it),
        and writes ``Results/best_fit_confirmation.txt``. All of the simulations go out at
        once, which uses processors that would otherwise sit idle at the end of a run.

        Only a candidate that produced a usable objective value in more than half of its
        runs can win. A failed or non-finite run is a bad outcome rather than a missing
        measurement, so averaging over the runs that worked would hand the answer to
        whichever parameter set got a lucky simulation, which is the thing this stage is
        here to stop (:func:`~pybnf.algorithms.best_fit_confirmation.confirmed`, #720).
        When no candidate clears that bar the search's own pick stands and the report says
        why.

        A no-op unless at least one model is stochastic, and a no-op without a dask client
        to submit the work to. Deliberately scoped to the final answer: the same noise also
        biases the search while it runs, which is a much larger piece of work.

        Every failure is logged and swallowed. The fit has finished by this point, and this
        stage must never be the reason a finished run dies.
        """
        try:
            n_candidates, n_replicates = self._best_fit_confirmation_settings()
            if n_candidates < 1 or n_replicates < 2:
                return
            if not self._replicates_would_differ():
                return
            if client is None:
                logger.info('No dask client available, so the best fit of this stochastic '
                            'fit was not confirmed by running its top parameter sets again')
                return
            if self._budget_spent():
                # A wall-time budget is a promise about the whole run, and this stage costs
                # candidates x replicates more simulations. A run that is already out of
                # time spends nothing further, since overrunning it risks the run being
                # killed before it has written anything at all.
                msg = ('The wall-time budget is spent, so the best fit was not confirmed by '
                       'running the top parameter sets again. This fit used a stochastic '
                       'model, so the objective value it reports is the best of many noisy '
                       'single simulations and is optimistic. Raise wall_time_fit to leave '
                       'room for the check.')
                logger.info(msg)
                print1('Warning: ' + msg)
                return
            candidates = self.trajectory.top_fits(n_candidates)
            if not candidates:
                return
            print1('Confirming the best fit: this fit used a stochastic model, so the top '
                   '%d parameter set(s) are each being run %d more times to see which of '
                   'them is really best.' % (len(candidates), n_replicates))
            scored = self._run_confirmation_replicates(client, candidates, n_replicates)
        except Exception:
            logger.exception('Failed to confirm the best fit by running the top parameter '
                             'sets again; reporting the best fit the search picked')
            print1('Could not confirm the best fit by running the top parameter sets again, '
                   'so the best fit the search picked is reported as is. See log for details.')
            return
        try:
            self._emit_best_fit_confirmation(scored, n_replicates)
        except Exception:
            logger.exception('Failed to write the best-fit confirmation report')

    def _run_confirmation_replicates(self, client, candidates, n_replicates):
        """Run each candidate ``n_replicates`` more times and collect its objective values.

        Returns one :class:`~pybnf.algorithms.best_fit_confirmation.Candidate` per input
        candidate, in the order the search ranked them. Every simulation is submitted
        before any result is collected.

        Each replicate is a whole evaluation as this fit defines one, built by
        :meth:`make_job` and scored by :meth:`score_result`, so its objective value is the
        same quantity the search recorded and the two are directly comparable. Under
        ``smoothing`` that means one replicate is itself an average of ``smoothing``
        simulations.

        The replicate indices start past every index the fit itself used, because under the
        default seed policy a stochastic simulation's seed comes from the parameter values
        and the replicate index, so reusing an index would reproduce a trajectory the fit
        has already seen instead of drawing a new one.
        """
        smoothing = max(1, int(self.config.config.get('smoothing') or 1))
        grouped = smoothing > 1 or self.config.config.get('parallelize_models', 1) > 1

        jobs = []
        owner = dict()  # job name of a finished evaluation -> index of the candidate it belongs to
        for i, (_, _, chosen_pset) in enumerate(candidates):
            for r in range(n_replicates):
                # A copy so the run gets its own name (which is the name of the folder it
                # writes to) without renaming the parameter set the trajectory holds.
                replicate_pset = copy.copy(chosen_pset)
                replicate_pset.name = 'bestfit_check%d_run%d' % (i + 1, r + 1)
                owner[replicate_pset.name] = i
                jobs += self.make_job(replicate_pset, replicate_offset=(r + 1) * smoothing)

        logger.info('Confirming the best fit: submitting %d job(s) for %d candidate '
                    'parameter set(s) at %d replicate(s) each'
                    % (len(jobs), len(candidates), n_replicates))

        pending = dict()
        futures = []
        for job in jobs:
            f = client.submit(core.run_job, job, False, self.failed_logs_dir,
                              models=getattr(self, 'models_future', None),
                              calc=getattr(self, 'calc_future', None))
            futures.append(f)
            pending[f] = (job.params, job.job_id)

        scores = [[] for _ in candidates]
        failures = [0 for _ in candidates]
        pool = core.as_completed(futures, with_results=True, raise_errors=False)
        for f, raw in pool:
            res = result_from_completed(f, raw, pending[f][0], pending[f][1])
            del pending[f]
            if not isinstance(res, core.Result):
                # A cancelled future, which the run loop treats as fatal. Here the fit is
                # already over, so it costs this replicate and nothing more.
                logger.warning('A best-fit confirmation job was cancelled')
                continue
            if grouped:
                res = self._fold_group_result(res)
                if res is None:
                    continue
            index = owner.get(res.name)
            if index is None:
                logger.warning('Ignoring unexpected best-fit confirmation result %s' % res.name)
                continue
            if isinstance(res, FailedSimulation):
                failures[index] += 1
                continue
            score = self.score_result(res)
            if score is None or not np.isfinite(score):
                failures[index] += 1
            else:
                scores[index].append(float(score))

        return [best_fit_confirmation.Candidate(name=name, pset=candidate_pset,
                                                search_objective=float(obj),
                                                scores=tuple(scores[i]), failures=failures[i])
                for i, (obj, name, candidate_pset) in enumerate(candidates)]

    def _emit_best_fit_confirmation(self, candidates, n_replicates):
        """Record the winner as this run's best fit and write
        ``Results/best_fit_confirmation.txt`` (#659).

        The winner is pinned on the trajectory rather than handed to the caller, so
        everything downstream of here -- the saved simulations, the best-fit model file,
        the information criteria, a refine's start point, a bootstrap replicate's recorded
        answer -- reports the same parameter set without any of them having to know this
        stage exists.

        A refine writes to the ``_refine`` name, as the other artifacts of a second phase
        do, rather than writing over the searching fit's own table.
        """
        best = best_fit_confirmation.winner(candidates)
        if best is None:
            if any(c.scores for c in candidates):
                logger.warning('Every candidate parameter set failed half of its replicate '
                               'runs or more, so none of them was confirmed and the best fit '
                               'the search picked stands')
            else:
                logger.warning('No candidate parameter set produced a usable objective value '
                               'when it was run again, so the best fit the search picked stands')
        else:
            self.trajectory.pin_best(best.pset,
                                     best_fit_confirmation.mean_objective(best), best.name)
            logger.info('Best-fit confirmation: %s wins with an average objective of %.10g '
                        'over %d of %d run(s); the search had recorded %.10g for it'
                        % (best.name, best_fit_confirmation.mean_objective(best),
                           len(best.scores), best_fit_confirmation.attempts(best),
                           best.search_objective))

        name = 'best_fit_confirmation_refine.txt' if self.refine else 'best_fit_confirmation.txt'
        path = str(Path(self.res_dir) / name)
        lines = best_fit_confirmation.summary_lines(candidates, n_replicates)
        with open(path, 'w') as f:
            f.write('\n'.join(lines) + '\n')
        logger.info('Wrote the best-fit confirmation table %s' % path)
        for line in best_fit_confirmation.console_lines(candidates, n_replicates, path):
            print1(line)

    def _copy_best_fit_sims(self, best_pset, best_name):
        """Copy the best-fit parameter set's simulation outputs into Results/.

        For each model, save a fresh copy parameterized by ``best_pset``; and when
        ``delete_old_files == 0`` (nothing was cleaned mid-run), also copy each
        suffix's already-written gdat/scan from ``Simulations/<best_name>/`` into
        Results/. A missing best-fit file is logged, not fatal.

        Split out of run()'s tail so the copy orchestration can be unit-tested
        without a dask client. See tests/test_run_loop.py.
        """
        logger.info('Copying simulation results from best fit parameter set to Results/ folder')
        for m in self.config.models:
            this_model = self.config.models[m]
            to_save = this_model.copy_with_param_set(best_pset)
            to_save.save_all(f'{self.res_dir}/{to_save.name}_{best_name}')
            if self.config.config['delete_old_files'] == 0:
                for suffix_entry in this_model.suffixes:
                    # Most model types carry (sim_type, suffix) 2-tuples, but
                    # AnalyticalModel and SbmlModelNoTimeout use plain-string
                    # suffixes. Accept both rather than crashing on the unpack.
                    if isinstance(suffix_entry, (tuple, list)):
                        simtype, suf = suffix_entry
                    else:
                        simtype, suf = 'simulate', suffix_entry
                    if simtype == 'simulate':
                        ext = 'gdat'
                    else:  # parameter_scan
                        ext = 'scan'
                    if self.config.config['smoothing'] > 1:
                        best_name = best_name + '_rep0'  # Look for one specific replicate of the data
                    try:
                        shutil.copy(f'{self.sim_dir}/{best_name}/{m}_{best_name}_{suf}.{ext}',
                                    f'{self.res_dir}')
                    except FileNotFoundError:
                        logger.error('Cannot find files corresponding to best fit parameter set')
                        print0('Could not find your best fit gdat file. This could happen if all of the simulations\n'
                               ' in your run failed, or if that gdat file was somehow deleted during the run.')

    def _rerun_best_fit_to_save_data(self, best_pset):
        """Rerun the best-fit pset so its gdat/scan files land in Results/.

        Only when delete_old_files>0 (the per-suffix copy in _copy_best_fit_sims
        was skipped) and save_best_data is set. Toggles save_files on the in-process
        backends (SBML / Antimony / bngsim BNGL+NF; subprocess BNGLModels write via
        BNG2.pl regardless), submits a single bestfit Job through the core seam, and
        on success copies every gdat/scan into Results/. save_files is restored even
        if the rerun raises, so later bootstrapping/refinement is unaffected.

        Split out of run()'s tail so the rerun orchestration — and the core.Job /
        core.run_job seam (ADR-0001) — can be unit-tested without a dask client.
        See tests/test_run_loop.py.
        """
        if self.config.config['delete_old_files'] > 0 and self.config.config['save_best_data']:
            # Rerun the best fit parameter set so the gdat file(s) are saved in the Results folder.
            logger.info('Rerunning best fit parameter set to save data files.')
            # Enable saving files for in-process backends (SBML / Antimony / bngsim BNGL+NF).
            # Subprocess BNGLModels always write via BNG2.pl so they're skipped here.
            for m in self.model_list:
                if hasattr(m, 'save_files'):
                    m.save_files = True
            finaljob = core.Job(self.model_list, best_pset, 'bestfit',
                           self.sim_dir, self.config.config['wall_time_sim'], None,
                           self.config.config['normalization'], self.config.postprocessing,
                           False,
                           stochastic_seed_policy=self.config.config['stochastic_seed'])
            try:
                core.run_job(finaljob)
            except Exception:
                logger.exception('Failed to rerun best fit parameter set')
                print1('Failed to rerun best fit parameter set. See log for details')
            else:
                # Copy all gdat and scan to Results
                for fname in glob(str(Path(self.sim_dir) / 'bestfit' / '*.gdat')) + glob(str(Path(self.sim_dir) / 'bestfit' / '*.scan')):
                    shutil.copy(fname, self.res_dir)
            # Restore save_files defaults (in case there is future bootstrapping or refinement)
            for m in self.model_list:
                if hasattr(m, 'save_files'):
                    m.save_files = False

    def _emit_best_fit_bngl(self, best_pset, best_name):
        """Write a stable-named, family-labelled best-fit BNGL per model (ADR-0048).

        New-era (``edition >= 2``) only, and a no-op when there is no best fit (e.g.
        every evaluation failed). For each BNGL model, render ``best_pset`` into a
        runnable ``Results/<model>_bestfit.bngl`` prefaced by a header comment that
        records the objective value and labels the point honestly per algorithm
        family: an optimizer's *best fit (minimum objective)*; a Bayesian sampler's
        *maximum-likelihood point* -- the recorded objective excludes the prior, so
        it is NOT the MAP (see :meth:`_best_fit_header` and the ADR). When
        ``embed_best_fit_data`` is set, each time-indexed observable's experimental
        data is embedded inline (ADR-0054) as a ``tfun([t...],[y...], time)`` reference
        function (:meth:`_build_exp_data_tfuns`); when ``smooth_plot_points`` is set,
        the data-derived time-course actions render on a uniform fine grid so the
        artifact plots a smooth curve (:meth:`_smooth_action_lines`).

        Reuses the ADR-0034 rendering path (``copy_with_param_set`` -> ``model_text``)
        and the same ``_stage_and_rewrite_tfun_files`` staging ``save()`` uses, so a
        legacy run is untouched (it never reaches here) and a model carrying its own
        tfun file refs stays runnable. Split out of run()'s tail so it can be unit
        tested without a dask client; per-model failures are logged, never fatal.
        """
        if not edition.is_modern(edition.resolve_edition(self.config.config.get('edition'))):
            return
        if best_pset is None:
            return
        try:
            best_obj = self.trajectory.best_score()
        except (ValueError, IndexError):
            # Empty trajectory -> no best fit to emit.
            return
        header = self._best_fit_header(best_obj, best_name)
        embed = bool(self.config.config.get('embed_best_fit_data'))
        for m in self.config.models:
            model = self.config.models[m]
            if not isinstance(model, BNGLModel):
                # Only BNGL models render to a .bngl artifact; SBML/analytical models
                # carry non-BNGL text and are out of scope here.
                continue
            try:
                self._write_one_best_fit_bngl(model, best_pset, header, embed)
            except Exception:
                logger.exception('Failed to write best-fit BNGL for model %s' % m)
                print1('Could not write the best-fit BNGL artifact for model %s; see log.' % m)

    def _information_criteria_replicates(self):
        """How many times the end of a fit simulates its best fit for the information
        criteria (#676): ``best_fit_replicates`` when the runs would differ, otherwise one.

        One for every deterministic fit, since a second simulation would give the same
        trajectory and the same log-likelihood, and one for a stochastic fit whose seed
        policy pins every model to one trajectory (:meth:`_replicates_would_differ`). One
        under the legacy edition, where ``best_fit_replicates`` defaults to off, so a conf
        that names no edition keeps costing exactly what it always has (ADR-0031). And one
        once the wall-time budget is spent, by the confirmation stage's argument: a budget
        is a promise about the whole run. The checkpoint never comes through here; it is
        always a single simulation, because it fires on a cadence.
        """
        if not self._replicates_would_differ():
            return 1
        _, replicates = self._best_fit_confirmation_settings()
        if replicates < 2:
            return 1
        if self._budget_spent():
            logger.info('The wall-time budget is spent, so the information criteria come from a '
                        'single simulation of the best fit rather than from %d' % replicates)
            return 1
        return replicates

    def _compute_information_criteria(self, best_pset, replicates=1, client=None):
        """AIC / BIC / AICc for the best-fit parameter set, or ``None``.

        A no-op (``None``) unless there is a best fit AND the objective is a proper
        likelihood (``supports_pointwise_log_likelihood`` -- the ADR-0011 noise
        families). A bare least-squares / distance / pass-through objective carries
        no normalized density, so no information criterion is defined for it -- the
        same gate LOO/WAIC use (ADR-0056).

        Otherwise the best pset is re-simulated to get its simulation data back
        (``core.run_job`` with no calculator future does not null ``res.simdata`` the
        way worker-side scoring does), then scored through the same normalize ->
        postprocess -> pointwise-``log_density`` path the fit used -- giving the FULL
        normalized log-likelihood behind an ABSOLUTE AIC. It is the only place the best
        pset's simdata is in hand (an optimizer discards it after scoring on the workers).

        ``replicates`` is how many times it is simulated (#676, ADR-0131). One, the
        default, is a single in-process simulation at replicate index 0, which is what
        every deterministic fit and every checkpoint asks for; under the default seed
        policy that index reproduces the trajectory the fit itself scored. For a
        stochastic model one simulation is a draw, so the log-likelihood it gives is a
        noisy measurement of the parameter set. With ``replicates`` of two or more the
        parameter set is simulated that many times, at replicate indices past every one
        the fit and the best-fit confirmation stage (#659) used so each is a fresh draw,
        and the reported log-likelihood is the mean over them with its standard error
        beside it. The mean of the log-likelihoods is the quantity
        ``best_fit_confirmation.txt`` averages, so the two files estimate the same thing
        for the same parameter set. The simulations are independent, so they go out
        through ``client`` together when one is given, and run one after another
        in-process otherwise. A replicate that fails or scores nothing is left out and
        the count reported is the number that were used, beside the number that were run
        so the report can say how many were lost (#741); a profiled noise scale
        (ADR-0108) and a profiled linear coefficient (ADR-0132) are averaged over the
        same runs, and over nothing else -- each run's profiled values are carried beside
        its log-likelihood, so a run dropped for failing to score or for scoring a
        different ``n`` takes them with it (#743, :meth:`_record_profiled_values`).

        Every failure is logged and swallowed (returns ``None``): the run has
        otherwise completed, and a diagnostics field must never abort it. Split out
        of run()'s tail so it can be unit-tested without a dask client.
        """
        if best_pset is None:
            return None
        if not getattr(self.objective, 'supports_pointwise_log_likelihood', False):
            return None
        try:
            replicates = max(1, int(replicates))
            if replicates < 2:
                names, indices = ['bestfit_infocrit'], [0]
            else:
                # Past the fit's own indices (0 .. smoothing-1 for every parameter set) and
                # past the confirmation stage's, which used the next best_fit_replicates
                # blocks of smoothing; see _run_confirmation_replicates.
                smoothing = max(1, int(self.config.config.get('smoothing') or 1))
                names = ['bestfit_infocrit_run%d' % (r + 1) for r in range(replicates)]
                indices = [(replicates + r + 1) * smoothing for r in range(replicates)]
            # A job submitted through the client carries the model_list Future scattered
            # once per fit, as every other submitted job does (_job_models, #416); one run
            # in-process carries the concrete list, as it always has.
            models = self._job_models()[0] if client is not None and replicates > 1 else self.model_list
            # calc_future=None keeps simdata on the Result (no worker-side scoring);
            # delete_folder=True cleans up the one-off rerun (its gdat/scan are already
            # saved by _copy_best_fit_sims / _rerun_best_fit_to_save_data above).
            jobs = [core.Job(models, best_pset, name,
                             self.sim_dir, self.config.config['wall_time_sim'], None,
                             self.config.config['normalization'], self.config.postprocessing,
                             True,
                             replicate_index=index,
                             stochastic_seed_policy=self.config.config['stochastic_seed'])
                    for name, index in zip(names, indices)]
            results = self._run_information_criteria_jobs(jobs, client)

            # An analytically profiled noise scale (ADR-0108) is still an ESTIMATED quantity,
            # so it keeps counting in k -- only the search dropped it. Counting the searched
            # variables alone would shift every AIC/BIC in a profiled fit relative to the same
            # fit run without profiling, which is exactly the comparison k exists to support.
            profiled = getattr(self.config, 'profiled_noise_params', ()) or ()
            # A profiled linear coefficient is an estimated quantity too (ADR-0132, #671).
            linear = getattr(self.config, 'profiled_linear_params', ()) or ()
            k = len(self.variables) + len(profiled) + len(linear)
            replicate_runs = []
            for res in results:
                if res is None or getattr(res, 'failed', False) or res.simdata is None:
                    continue
                # Mirror add_to_trajectory's scoring setup so the log-likelihood is scored
                # against exactly the data the fit's objective saw.
                res.normalize(self.config.config['normalization'])
                res.postprocess_data(self.config.postprocessing)
                ic = likelihood_information_criteria(
                    self.objective, res.simdata, self.exp_data, best_pset, k)
                if ic is None:
                    # Nothing is read from a run that produced no log-likelihood, because what
                    # the objective is carrying is not this run's (#743): the profiled values
                    # are assigned only once a whole evaluation has succeeded, so an
                    # unscoreable run leaves the PREVIOUS run's values in place, and reading
                    # them here counted that run twice and gave this one a number that was
                    # never its own.
                    continue
                # The scoring call put every profiled scale and coefficient at its MLE for this
                # run, so the objective now holds the values this fit estimated for the removed
                # dimensions. They travel with this run's log-likelihood so the filter below
                # applies to both (ADR-0108, ADR-0132).
                replicate_runs.append(_ScoredReplicate(
                    log_likelihood=ic.log_likelihood, n=ic.n,
                    noise=dict(getattr(self.objective, '_profiled_noise', None) or {}),
                    linear=dict(getattr(self.objective, '_profiled_linear', None) or {}),
                    at_bound=tuple(getattr(self.objective, '_profiled_linear_at_bound', None)
                                   or ())))
            counts = [rep.n for rep in replicate_runs]
            n = Counter(counts).most_common(1)[0][0] if counts else None
            if len(set(counts)) > 1:
                # Sums over different numbers of points are not the same quantity, so keep
                # the runs that scored the usual number and say so. The whole run goes, not
                # just its log-likelihood: a scale profiled over a different set of scored
                # points is a different quantity by the same argument (#743).
                logger.warning('The replicate runs of the best fit scored different numbers of '
                               'points (%s); the information criteria use the %d run(s) that '
                               'scored %d' % (sorted(set(counts)), counts.count(n), n))
                replicate_runs = [rep for rep in replicate_runs if rep.n == n]
            self._record_profiled_values(replicate_runs)
            if not replicate_runs:
                logger.warning('No simulation of the best fit produced a usable log-likelihood, '
                               'so no information criteria were computed')
                return None
            if len(replicate_runs) < len(jobs):
                logger.warning('%d of %d simulation(s) of the best fit produced a usable '
                               'log-likelihood for the information criteria'
                               % (len(replicate_runs), len(jobs)))
            # The count of simulations run travels with the criteria so the report can say
            # that the average is over fewer runs than the fit asked for, rather than
            # leaving a reader to spot that `replicates` is below best_fit_replicates and
            # guess why (#741).
            return replicated_information_criteria(
                [rep.log_likelihood for rep in replicate_runs], k, n, requested=len(jobs))
        except Exception:
            logger.exception('Failed to compute information criteria for the best fit')
            return None

    def _record_profiled_values(self, replicate_runs):
        """Average the profiled noise scales (ADR-0108) and linear coefficients (ADR-0132)
        over ``replicate_runs`` onto the attributes ``_emit_profiled_noise`` and
        ``_emit_profiled_linear`` report.

        ``replicate_runs`` is exactly the set of :class:`_ScoredReplicate` behind the reported
        log-likelihood, which is what makes ADR-0131's "averaged over the same runs" true: a
        profiled value is fitted but never proposed, so ``profiled_noise.txt`` and
        ``profiled_linear.txt`` are the only place its estimate is reported, and averaging it
        over a different set of runs than the log-likelihood reports an estimate for a fit that
        was never scored (#743).

        Each name is averaged over the runs that carry it (:func:`_mean_by_name`).
        ``_profiled_linear_bound_hits`` counts, per name, how many of these runs held that
        coefficient at a declared bound, which is what ``profiled_linear.txt``'s ``at_bound``
        column reports.

        **Empty maps when no run survived**, so the two files are a no-op rather than carrying
        a number from somewhere else. Neither file states what its value is averaged over --
        there is no ``replicates`` or ``n`` row in them -- so a value written when nothing
        scored could not be told apart from one that was: the objective's map is the previous
        evaluation's whenever the profile was degenerate (a different parameter set, at the
        single-simulation path), and is this run's own only when the run scored points and
        merely summed to a non-finite likelihood. A number trustworthy only in a case the
        reader cannot identify is the same defect as an average over the wrong runs. The files
        are also the siblings of ``information_criteria.txt``, which is not written either when
        the pass yields nothing (ADR-0108). Because an absent file otherwise reads exactly like
        a fit that profiled nothing at all, the reason is logged.
        """
        self._profiled_noise = _mean_by_name([rep.noise for rep in replicate_runs])
        self._profiled_linear = _mean_by_name([rep.linear for rep in replicate_runs])
        hits = {}
        for rep in replicate_runs:
            for name in rep.at_bound:
                hits[name] = hits.get(name, 0) + 1
        self._profiled_linear_bound_hits = hits
        if not replicate_runs:
            names = sorted(set(getattr(self.config, 'profiled_noise_params', ()) or ())
                           | set(getattr(self.config, 'profiled_linear_params', ()) or ()))
            if names:
                logger.warning('No simulation of the best fit could be scored, so no value is '
                               'reported for the analytically profiled parameter(s) %s either. '
                               'The estimate left on the objective belongs to an earlier '
                               'evaluation rather than to the best fit, so reporting it would '
                               'state a value this fit never scored'
                               % ', '.join(names))

    def _run_information_criteria_jobs(self, jobs, client):
        """Run the best fit's information-criteria simulations and return one Result per
        job, in submission order, with ``None`` standing in for one that could not run.

        In-process, one after another, without a client or for a single job -- the path
        every deterministic fit and every checkpoint takes, and the one the folder-free
        test harnesses drive. Through ``client`` all at once otherwise, the way the
        confirmation stage submits its replicates, since the simulations are independent
        and the processors are idle at the end of a run. No calculator goes with them, so
        the simdata comes back rather than being scored and dropped on the worker.
        """
        if client is None or len(jobs) < 2:
            results = []
            for job in jobs:
                try:
                    results.append(core.run_job(job))
                except Exception:
                    logger.exception('Failed to re-simulate the best fit (%s) for the '
                                     'information criteria' % job.job_id)
                    results.append(None)
            return results
        pending = dict()
        futures = []
        for job in jobs:
            f = client.submit(core.run_job, job, False, self.failed_logs_dir,
                              models=getattr(self, 'models_future', None))
            futures.append(f)
            pending[f] = (job.params, job.job_id)
        by_future = dict()
        for f, raw in core.as_completed(futures, with_results=True, raise_errors=False):
            res = result_from_completed(f, raw, pending[f][0], pending[f][1])
            if not isinstance(res, core.Result):
                # A cancelled future, which the run loop treats as fatal. Here the fit is
                # already over, so it costs this replicate and nothing more.
                logger.warning('An information-criteria simulation of the best fit was cancelled')
                res = None
            by_future[f] = res
        return [by_future.get(f) for f in futures]

    def _checkpoint_information_criteria(self):
        """Write ``Results/information_criteria_backup.txt`` for the best fit so far -- the
        information-criteria half of the run's checkpoint (#560).

        ``sorted_params_backup.txt`` has been checkpointed since forever, but the information
        criteria were written only on the terminal path, so the two halves of a scoreable
        result had entirely different lifetimes: a run was un-scoreable at every moment
        except its last, even though the best parameter vector had been on disk the whole
        time. That matters because ``log_likelihood`` here is the only place PyBNF reports
        the FULL normalized log-likelihood -- the minimized ``Obj`` column of the parameter
        table is the *reduced* objective -- so an absolute AIC/BIC, or any benchmark score
        built on one, cannot be computed from the parameter checkpoint alone. A killed,
        crashed, or simply not-yet-finished run now carries both halves.

        Cheap by construction, and free unless it has something new to say:

        * a no-op unless the objective is a proper likelihood (the gate in
          :meth:`_compute_information_criteria`), so nothing is spent on the ``sos`` /
          ``sod`` / ``norm_sos`` / ``kl`` / ``wasserstein`` / ``direct_pass`` fits for which
          no information criterion is defined;
        * a no-op while the best fit is unchanged -- the file on disk already describes it.
          That is exactly the long converged tail of a search, where the reported number has
          stopped moving and only stragglers are still running;
        * otherwise one extra simulation per checkpoint, i.e. one per ``backup_every *
          population_size * smoothing`` simulation returns. ``backup_information_criteria =
          0`` turns it off for a model where even that is too expensive.

        Failures are logged and swallowed by the two helpers this calls: a diagnostics file
        must never abort a run, and a *periodic* one must not start aborting one mid-flight
        either.
        """
        if not self.config.config['backup_information_criteria']:
            return
        if len(self.trajectory) == 0:
            return
        best_name = self.trajectory.best_fit_name()
        if best_name == self._ic_checkpoint_name:
            logger.debug('Best fit is unchanged since the last information-criteria checkpoint; '
                         'not re-simulating it')
            return
        # _compute_information_criteria captures the profiled noise scales at whatever point
        # it scores, and profiled_noise.txt reports the run's FINAL best fit, so a checkpoint
        # must not leave a mid-run value behind for the end-of-run tail to report if its own
        # scoring pass fails.
        saved = (self._profiled_noise, self._profiled_linear, self._profiled_linear_bound_hits)
        try:
            ic = self._compute_information_criteria(self.trajectory.best_fit())
        finally:
            self._profiled_noise, self._profiled_linear, self._profiled_linear_bound_hits = saved
        if ic is None:
            return
        # Mirrors sorted_params_backup.txt / sorted_params_refine_backup.txt, so both halves
        # of one phase's checkpoint carry the same name, and the final artifact keeps its
        # exact current meaning.
        name = 'refine_backup' if self.refine else 'backup'
        wrote = self._emit_information_criteria(
            ic, name=name,
            preamble=['# CHECKPOINT of a run still in progress: the best fit SO FAR, not the',
                      "#   run's result. That is information_criteria.txt, written at the end.",
                      '# Parameter set: %s -- its row in sorted_params_%s.txt.' % (best_name, name)])
        if wrote:
            # Only a written file licenses skipping the next recompute; a transient I/O
            # failure must not leave the checkpoint permanently stale on a run whose best
            # fit never changes again.
            self._ic_checkpoint_name = best_name

    def _start_pset_for_record(self, psets):
        """The PSet that is genuinely this algorithm's start, for :meth:`_emit_start_point`.

        Not simply ``psets[0]``. A start-point optimizer resolved its start in ``__init__``
        and keeps it (``start_pset`` for CMA-ES, ``start_psets`` for the concurrent
        multi-start family), and for CMA-ES in particular the start is **never evaluated** --
        it only seeds the distribution mean, so the first generation's members are draws
        around it and none of them is the start. The population algorithms and samplers have
        no such attribute: their start really is the first member of the initial population,
        which ``_seed_start_point_pset`` has already pinned.
        """
        pset = getattr(self, 'start_pset', None)
        if pset is not None:
            return pset
        psets_attr = getattr(self, 'start_psets', None)
        if psets_attr:
            return psets_attr[0]
        return psets[0] if psets else None

    def empty_result_error(self, resumed=False):
        """A PybnfError if the run that just finished produced none of the result the user
        asked for, else None. ``pybnf.main`` raises it after recording the phase, so the run's
        files and its method_chain.json are written first; ``resumed`` says the run was
        resumed with -r and so kept its pickled settings. None here; the samplers override it
        (#921)."""
        return None

    def _seeded_start_source(self):
        """The config key that set every coordinate of this fit's start, or None.

        For the start_point.txt ``source`` column. Only the samplers have such a key
        (``starting_params``, ``continue_run``); they override this. Everything else
        returns None, and each coordinate's source is worked out on its own.
        """
        return None

    def _emit_start_point(self, psets, resumed=False):
        """Write ``Results/start_point.txt`` -- where this fit actually began (#583, ADR-0117).

        Provenance, not configuration: it answers "what point did the search start from,
        and was that the point I asked for?" for a run that has already happened. Every
        failure #583 catalogues is silent precisely because no artifact ever recorded the
        resolved start, so a fit displaced from its intended start is indistinguishable from
        a correct one -- the 1.97x displacement that motivated the issue was caught only
        because a known point failed to score what it provably scores.

        One row per free parameter, in **declaration** order (which is the order every
        u-space vector uses; note ``PSet``'s own string helpers sort alphabetically, so the
        two must not be mixed). Each row carries the start value, the box it was checked
        against, and its source, so the file is readable without the .conf beside it.

        ``psets`` is the initial population/start list. The first is the one the start point
        governs; the count is reported so a multi-start fit says outright how many of its
        starts were scattered rather than pinned. Written to ``self.res_dir``, so a bootstrap
        replicate records its own. Log-and-swallow on failure, like every artifact here: a
        provenance file must never be the reason a fit dies.
        """
        if resumed:
            # A resumed run has no start to resolve: `psets` is the pending in-flight list
            # unpickled from the backup, i.e. arbitrary mid-run individuals. Writing them
            # here would overwrite the original run's record -- destroying the one artifact
            # that says where the fit began -- and label mid-run values as a start point.
            # The record the original run left is the true one; leave it alone.
            return
        try:
            declared = getattr(self.config, 'start_point', None) or {}
            first = self._start_pset_for_record(psets)
            # Whether this algorithm RESOLVES a start point (a start-point optimizer, which
            # keeps `start_pset`/`start_psets`) or DRAWS an initial population. For the
            # latter an undeclared coordinate is a random / Latin-hypercube draw, not the box
            # centre -- labelling it 'box_center' would be a false statement in the one file
            # that exists so a reader can tell a displaced start from a correct one.
            resolves_start = (getattr(self, 'start_pset', None) is not None
                              or bool(getattr(self, 'start_psets', None)))
            # A sampler seeded by starting_params or continue_run sets every coordinate of
            # every chain from that key, after the start point is resolved, so it outranks
            # every other source (#1014). The config refuses either key together with a
            # declared start point, so the two never compete for a row.
            seeded = self._seeded_start_source()
            rows = []
            for v in self.variables:
                spk = getattr(self, 'START_POINT_KEY', None)
                if spk is not None and spk in self.config.config:
                    source = 'refine'
                elif seeded is not None:
                    source = seeded
                elif v.name in declared:
                    source = getattr(self.config, 'start_point_spelling', {}).get(v.name, 'declared')
                elif not resolves_start:
                    source = 'sampled'
                elif v.has_bounded_support:
                    source = 'box_center'
                elif not v.has_prior:
                    source = 'point'
                else:
                    source = 'prior'
                try:
                    value = '%.17g' % first.get_param(v.name).value if first is not None else 'n/a'
                except Exception:
                    value = 'n/a'
                lo_u, hi_u = v.prior_support()
                lo = '%.10g' % v.from_sampling_space(lo_u) if np.isfinite(lo_u) else '-inf'
                hi = '%.10g' % v.from_sampling_space(hi_u) if np.isfinite(hi_u) else 'inf'
                rows.append('%s\t%s\t%s\t%s\t%s' % (v.name, value, source, lo, hi))

            lines = [
                '# The point this fit started from, recorded before any parameter set was scored.',
                '# One row per free parameter, in declaration order (NOT the alphabetical order',
                '#   the parameter tables use).',
                '# source: start_point -- a "start_point = <p> <v>" line',
                '#         initial_value -- the initial_value: field of a parameter: record',
                '#         box_center -- the 0.5 quantile of the bounded prior. For a truncated',
                '#           non-uniform prior this is the MEDIAN, which is not the location',
                '#           parameter under asymmetric truncation -- declare a start point to pin it',
                '#         point      -- the single var / logvar / lnvar value',
                '#         prior      -- an unbounded prior with no declared start (p1)',
                '#         sampled    -- drawn from the prior / bounds, as a population',
                '#           algorithm or sampler does for every undeclared coordinate',
                '#         refine     -- the previous phase best fit, injected by a method chain',
                '#         starting_params -- the "starting_params" line, which a sampler',
                '#           applies to every chain',
                '#         continue_run -- adaptive_files/MLE_params.txt, which continue_run = 1',
                '#           applies to every chain',
                '# lower/upper are the DECLARED box, or +-inf where the parameter declares none',
                '#   (a parameter with no box can also finish outside any range you have in mind).',
                # A multi-start fit pins its FIRST start and scatters the rest, so say how
                # many there are: a reader who assumes their declared point governed the
                # whole fit is making the mistake this file exists to prevent. Only
                # MultiStartOptimizer has a start COUNT; for everyone else the initial pset
                # list is a population or a chain set, which is a different thing entirely.
                'starts\t%d' % int(getattr(self, 'n_starts', 1) or 1),
                'starts_pinned\t%d' % (1 if (declared or seeded is not None) else 0),
                '#',
                '# parameter\tstart\tsource\tlower\tupper',
            ] + rows
            # A refine shares the fit's Results/ directory (pybnf.py points the refiner at
            # alg.res_dir), so it takes the _refine filename suffix every other artifact of a
            # second phase uses rather than overwriting the fit's own record.
            name = 'start_point_refine.txt' if self.refine else 'start_point.txt'
            path = str(Path(self.res_dir) / name)
            with open(path, 'w') as f:
                f.write('\n'.join(lines) + '\n')
            logger.info('Wrote start point %s' % path)
        except Exception:
            logger.exception('Failed to write start_point.txt')

    def _emit_information_criteria(self, ic, name='', preamble=()):
        """Write ``Results/information_criteria.txt`` (and a console line) for a fit.

        ``ic`` is the :class:`~pybnf.objective.InformationCriteria` from
        :meth:`_compute_information_criteria`, or ``None`` -- a non-likelihood
        objective, or no best fit -- in which case nothing is written. AIC/BIC/AICc
        rank this fit against competing models (lower is better); this is the
        first-class form of the AIC lesson 45 (model selection) computes by hand.

        :param name: File suffix. ``''`` (the default) writes the run's result,
            ``information_criteria.txt``; anything else writes
            ``information_criteria_<name>.txt`` -- today the periodic checkpoint
            (:meth:`_checkpoint_information_criteria`, #560). A checkpoint differs from
            the result only in its ``#`` comments and in staying off the console, so one
            parser reads either file.
        :param preamble: Extra ``#`` comment lines placed above the standard header.
        :return: True if a file was written.
        """
        if ic is None:
            return False
        aicc_str = ('%.10g' % ic.aicc) if ic.aicc is not None else 'n/a (n <= k+1)'
        se = ic.log_likelihood_standard_error
        se_str = ('%.10g' % se) if se is not None else 'n/a (one simulation)'
        # `lost` is clamped, and a missing request count reads as "nothing was lost", so a
        # partly-filled criteria object can never make the end of a finished run raise (#741).
        requested = ic.replicates if ic.replicates_requested is None else ic.replicates_requested
        lost = max(0, requested - ic.replicates)
        lines = list(preamble) + [
            '# Information criteria for the best-fit parameter set (lower is better).',
            '# Valid for a likelihood objective only (normal / lognormal / lnnormal / laplace /',
            '#   neg_bin / student_t). Computed from the full normalized log-likelihood',
            "#   at the best fit (the sum of the noise model's per-point log_density,",
            '#   ADR-0056), so AIC is an absolute value comparable across models.',
            '#   AIC  = 2k - 2*lnL',
            '#   BIC  = k*ln(n) - 2*lnL',
            '#   AICc = AIC + 2k(k+1)/(n-k-1)   (undefined when n <= k+1)',
            '# replicates_requested is how many simulations of the best fit were run for',
            '#   this file. One for a deterministic model, whose simulation is exact. For a',
            '#   stochastic model every simulation is a draw, so at the end of the fit the',
            '#   best fit is run best_fit_replicates times.',
            '# replicates is how many of those produced a usable log-likelihood, and so how',
            '#   many log_likelihood is the mean over. A simulation that fails, that scores',
            '#   nothing, or that scores a different number of points from the rest is left',
            '#   out, so this can be lower than replicates_requested; when it is, a line',
            '#   below says so. Comparing two models means comparing two of these averages,',
            '#   and one taken over fewer runs than were asked for is worth knowing about',
            '#   before the comparison is made.',
            '# log_likelihood_standard_error is the uncertainty in that mean, and AIC, BIC',
            '#   and AICc each carry twice it. Two models whose AIC values differ by less',
            '#   than that have not been told apart by these runs.',
        ]
        # Above the numbers rather than below them, so it is read before they are.
        if lost:
            lines += [
                '#',
                '# %d of the %d simulations of the best fit produced no usable log-likelihood,'
                % (lost, requested),
                '#   so log_likelihood below is the mean over the %d that did. A run that'
                % ic.replicates,
                '#   produces nothing is a bad outcome rather than a missing measurement, so',
                '#   that mean is optimistic by however much the lost runs would have pulled',
                '#   it down. Weigh it against another model\'s accordingly, and look into why',
                '#   the simulations are failing. The log says what went wrong with each.',
            ]
        lines += [
            'k\t%d' % ic.k,
            'n\t%d' % ic.n,
            'replicates_requested\t%d' % requested,
            'replicates\t%d' % ic.replicates,
            'log_likelihood\t%.10g' % ic.log_likelihood,
            'log_likelihood_standard_error\t%s' % se_str,
            'AIC\t%.10g' % ic.aic,
            'BIC\t%.10g' % ic.bic,
            'AICc\t%s' % aicc_str,
        ]
        filename = 'information_criteria.txt' if name == '' else 'information_criteria_%s.txt' % name
        path = str(Path(self.res_dir) / filename)
        try:
            with open(path, 'w') as f:
                f.write('\n'.join(lines) + '\n')
        except Exception:
            logger.exception('Failed to write %s' % filename)
            return False
        logger.info('Wrote information criteria %s' % path)
        if name == '':
            # The checkpoint says the same thing about a run still in progress, on a
            # cadence; like the parameter-set checkpoint beside it, it stays in the log.
            spread = ('' if se is None
                      else ', over %d runs, lnL standard error %.3g' % (ic.replicates, se))
            print1('Information criteria (best fit): AIC=%.6g  BIC=%.6g  AICc=%s  '
                   '(k=%d, n=%d, lnL=%.6g%s)'
                   % (ic.aic, ic.bic, aicc_str, ic.k, ic.n, ic.log_likelihood, spread))
            if lost:
                # Not folded into `spread`, which only appears once two runs have produced
                # a value -- the case where the most was lost is the case it would hide.
                print1('  %d of the %d simulations of the best fit produced no usable '
                       'log-likelihood, so that is the mean over the %d that did and is '
                       'optimistic by however much the rest would have pulled it down.'
                       % (lost, requested, ic.replicates))
        return True

    def multistart_records(self):
        """One :class:`~pybnf.algorithms.multistart_report.StartRecord` per start of this
        fit, in any order -- :meth:`_emit_multistart_summary` sorts them (#658).

        Empty here, which is right for the great majority of fit types: they run one
        search and have nothing to compare it against. The three families that run several
        starts override this, each reading the numbers off wherever it happens to keep
        them (see :mod:`pybnf.algorithms.multistart_report`).
        """
        return ()

    def _emit_multistart_summary(self):
        """Write ``Results/multistart_summary.txt`` and print a short version of it (#658).

        A fit that runs several searches from different starting points reports the best
        of them. On its own that number says nothing about whether the search can be
        trusted, because a run whose starts all agreed and a run whose starts all
        disagreed print the same thing. This is the table that separates them: one row per
        start, best objective value first.

        Nothing is written for a fit with fewer than two starts, which includes every fit
        type that does not run a multi-start at all and every refine (a refine polishes
        the one point it was handed). A refine that does run several starts writes to the
        ``_refine`` name, as the other artifacts of a second phase do, rather than
        overwriting the searching fit's own table.

        Every failure is logged and swallowed. The fit has finished by this point, and a
        report must never be the reason a finished run dies.
        """
        try:
            records = list(self.multistart_records() or ())
        except Exception:
            logger.exception('Failed to collect the per-start results for the multi-start summary')
            return
        if len(records) < 2:
            return
        name = 'multistart_summary_refine.txt' if self.refine else 'multistart_summary.txt'
        path = str(Path(self.res_dir) / name)
        lines = multistart_report.summary_lines(
            records, job_type=self.config.config.get('fit_type'))
        try:
            with open(path, 'w') as f:
                f.write('\n'.join(lines) + '\n')
        except Exception:
            logger.exception('Failed to write %s' % name)
            return
        logger.info('Wrote the multi-start summary %s' % path)
        for line in multistart_report.console_lines(records, path):
            print1(line)

    def _emit_profiled_noise(self):
        """Write ``Results/profiled_noise.txt`` for a fit that profiles a noise scale out of
        the search (``noise_profiling = 1``, ADR-0108, #562).

        A profiled scale is fitted, not proposed: it is not a coordinate of the best PSet, so
        it appears in no ``sorted_params_*.txt`` row. This is where its estimate is reported --
        the maximum-likelihood value over the points that share it, at the best fit -- so a
        profiled run states every quantity it estimated, exactly as an unprofiled one does.

        A no-op when nothing was profiled (the default) or when the end-of-run scoring that
        produces the values did not run. Every failure is logged and swallowed: the run has
        completed, and a report must never abort it."""
        if not self._profiled_noise:
            return
        lines = [
            '# Noise scales profiled out of the search analytically (noise_profiling = 1).',
            '# Each value is the maximum-likelihood scale over the scored points that share',
            '#   it, evaluated at the best fit -- the estimate for a parameter the search',
            '#   never proposed, so it appears in no sorted_params_*.txt row. These ARE',
            '#   estimated parameters: they are counted in k in information_criteria.txt.',
            '# parameter\tvalue',
        ]
        lines += ['%s\t%.10g' % (name, value) for name, value in sorted(self._profiled_noise.items())]
        path = str(Path(self.res_dir) / 'profiled_noise.txt')
        try:
            with open(path, 'w') as f:
                f.write('\n'.join(lines) + '\n')
        except Exception:
            logger.exception('Failed to write profiled_noise.txt')
            return
        logger.info('Wrote profiled noise scales %s' % path)
        print1('Profiled noise scale(s) at the best fit: %s'
               % ', '.join('%s=%.6g' % (n, v) for n, v in sorted(self._profiled_noise.items())))

    def _emit_profiled_linear(self):
        """Write ``Results/profiled_linear.txt`` for a fit that solves an observable's linear
        coefficients out of the search (``linear_profiling = 1``, ADR-0132, #671).

        The sibling of :meth:`_emit_profiled_noise`, by the same argument: a profiled
        coefficient is fitted, not proposed, so it is no coordinate of the best PSet and
        appears in no ``sorted_params_*.txt`` row. This reports its least-squares value at the
        best fit, and whether the bounded solve held it at a declared bound there, which is the
        one way a profiled coefficient can still be a statement about the declared box.

        A no-op when nothing was profiled or the end-of-run scoring did not run; every failure
        is logged and swallowed, since a report must never abort a completed run."""
        if not self._profiled_linear:
            return
        hits = self._profiled_linear_bound_hits or {}
        lines = [
            '# Observable coefficients solved out of the search analytically (linear_profiling = 1).',
            '# Each value is the weighted least-squares coefficient over the scored points that',
            '#   read it, evaluated at the best fit -- the estimate for a parameter the search',
            '#   never proposed, so it appears in no sorted_params_*.txt row. These ARE estimated',
            '#   parameters: they are counted in k in information_criteria.txt.',
            '# at_bound is yes when the unconstrained least-squares value lay outside the',
            '#   declared box and the solve held the coefficient at a bound; the value is then',
            '#   the best inside the box, not the closed form.',
            '# parameter\tvalue\tat_bound',
        ]
        lines += ['%s\t%.10g\t%s' % (name, value, 'yes' if hits.get(name) else 'no')
                  for name, value in sorted(self._profiled_linear.items())]
        path = str(Path(self.res_dir) / 'profiled_linear.txt')
        try:
            with open(path, 'w') as f:
                f.write('\n'.join(lines) + '\n')
        except Exception:
            logger.exception('Failed to write profiled_linear.txt')
            return
        logger.info('Wrote profiled linear coefficients %s' % path)
        print1('Profiled observable coefficient(s) at the best fit: %s'
               % ', '.join('%s=%.6g%s' % (n, v, ' (at bound)' if hits.get(n) else '')
                           for n, v in sorted(self._profiled_linear.items())))

    def _emit_inference_data(self):
        """Write Results/inference_data.nc when ``output_inference_data`` is set (ADR-0055).

        Builds the InferenceData from the saved samples via
        :func:`pybnf.inference_data.from_pybnf`, passing the live ``self.variables`` so log
        parameters land in sampling space without a config reload.

        Called by the driver (:func:`pybnf.pybnf._write_inference_data`), not by :meth:`run`:
        after the fit is recorded in ``method_chain.json`` and found to have draws, and before
        any refine, so that a run with no draw ends with that error (#921) and a failure here
        is recorded as the reason the later phases did not run (#1130).

        A run that sets the key but cannot write the file is refused when it starts
        (:meth:`pybnf.config.Configuration.check_inference_data_output`): a job type that is
        not a sampler, or an environment without arviz or the netCDF packages it needs. A
        failure that still happens here raises a PybnfError naming its cause. The file is
        written under a temporary name and moved into place only when complete, so a failed
        write leaves no partial file that would read back as a smaller posterior.

        The one silent return left is for a job type that is not a sampler, which reaches here
        only in a run resumed with ``-r`` from before that refusal existed, or from a backup of
        the refiner that follows a sampler, whose file was written before the refine began.
        """
        if not self.config.config.get('output_inference_data'):
            return
        from .samplers.base import BayesianAlgorithm
        if not isinstance(self, BayesianAlgorithm):
            return
        out_path = str(Path(self.res_dir) / 'inference_data.nc')
        partial = out_path + '.partial'
        try:
            from ..inference_data import from_pybnf
            idata = from_pybnf(self.res_dir, variables=self.variables)
            idata.to_netcdf(partial)
            os.replace(partial, out_path)
        except Exception as error:
            logger.exception('Failed to write %s' % out_path)
            if os.path.exists(partial):
                os.remove(partial)
            cause = '%s: %s' % (type(error).__name__, str(error).rstrip('. '))
            raise PybnfError(
                'Could not write %s: %s' % (out_path, cause),
                "output_inference_data = 1 asked for %s, but writing it failed: %s. The "
                "sampler's own results, its samples among them, are in %s; a refine or "
                "bootstrap the run asked for has not run." % (out_path, cause, self.res_dir),
                hint="Fix the cause above, then build the file from the samples with "
                     "pybnf.inference_data.from_pybnf(%r).to_netcdf(%r)."
                     % (self.res_dir, out_path)) from error
        logger.info('Wrote ArviZ InferenceData %s' % out_path)

    def _best_fit_header(self, best_obj, best_name):
        """The comment block prefacing a best-fit BNGL, labelled by family (ADR-0048).

        Optimizers get *best fit*; Bayesian samplers get *maximum-likelihood point*
        with an explicit note that the recorded objective omits the prior (so it is
        not the MAP) and a pointer to ``samples.txt`` for the posterior mode. The
        discriminator is the ``BayesianAlgorithm`` family base every sampler
        subclasses, imported lazily here to avoid the base<-sampler import cycle.
        """
        from .samplers.base import BayesianAlgorithm
        lines = [
            '# Best-fit model emitted by PyBNF (ADR-0048).',
            '# job_type: %s' % self.config.config.get('fit_type', '?'),
            '# Parameter set: %s' % best_name,
            '# Objective (minimum recorded): %.10g' % best_obj,
        ]
        if isinstance(self, BayesianAlgorithm):
            lines += [
                '# Point: MAXIMUM-LIKELIHOOD (minimum recorded objective).',
                '# NOTE: this is NOT the MAP. The recorded objective is the negative',
                '#   log-likelihood only -- the prior is not folded in. For the',
                '#   posterior mode (MAP), take the row with the largest Ln_probability',
                '#   in Results/samples.txt.',
            ]
        else:
            lines.append('# Point: BEST FIT (minimum objective).')
        return '\n'.join(lines) + '\n'

    def _write_one_best_fit_bngl(self, model, best_pset, header, embed):
        """Render one BNGL model's best-fit artifact (+ optional embedded data) to Results/."""
        to_save = model.copy_with_param_set(best_pset)
        # Smooth-curve opt-in (ADR-0054): re-render the data-derived time-course actions
        # onto a uniform fine grid so the artifact plots as a smooth curve. Acts only on
        # this deep-copied artifact model -- the fit already scored on the data grid, so
        # the objective is untouched. A no-op (0) leaves the ragged grid byte-identical.
        smooth = self.config.config.get('smooth_plot_points', 0) or 0
        if smooth > 0:
            to_save.actions = self._smooth_action_lines(to_save.actions, smooth)
        text = to_save.model_text()
        # Stage any tfun file refs the *source* model already carries (as save() does).
        # The embedded data below is now inline (ADR-0054), so it needs no staging.
        text = _stage_and_rewrite_tfun_files(
            text, os.path.dirname(model.file_path), self.res_dir)
        if embed:
            text = self._inject_function_lines(text, self._build_exp_data_tfuns(model))
        out_path = str(Path(self.res_dir) / ('%s_bestfit.bngl' % to_save.name))
        with open(out_path, 'w') as f:
            f.write(header + text)
        logger.info('Wrote best-fit BNGL artifact %s' % out_path)

    # The bracketed sample_times list of a synthesized time-course simulate action.
    _SAMPLE_TIMES_RE = re.compile(r'sample_times=>\[([^\]]*)\]')

    @classmethod
    def _smooth_action_lines(cls, action_lines, n_points):
        """Re-render data-derived time-course actions onto a uniform fine grid (ADR-0054).

        A new-era time course is emitted with the data's ragged ``sample_times=>[t0,...,tN]``
        grid (``pset._timecourse_line``); for a smooth, plottable best-fit artifact each such
        ``simulate(...)`` is re-rendered as ``t_end=>{max(tᵢ)},n_steps=>{n_points}`` -- exactly
        the uniform form ``_timecourse_line`` emits when ``explicit_points is None``, so
        ``method``/``t_start``/``suffix``/condition ``setParameter``s are preserved and the
        artifact stays a faithful, denser re-simulation of the same experiment.

        Only ``sample_times`` lists are rewritten: ``parameter_scan`` actions carry
        ``par_scan_vals`` (a swept axis, not time) and the steady-state pre-equilibration
        phase carries no ``sample_times`` -- both are left as-is. Returns a new list; the
        input is not mutated. Scoring is unaffected (this only touches the end-of-run
        artifact copy).
        """
        def repl(m):
            pts = [float(x) for x in m.group(1).split(',') if x.strip()]
            return 't_end=>%s,n_steps=>%d' % (_format_bngl_number(max(pts)), n_points)
        return [cls._SAMPLE_TIMES_RE.sub(repl, line) for line in action_lines]

    def _build_exp_data_tfuns(self, model):
        """Embed this model's experimental data as inline ``tfun`` reference functions.

        For each time-indexed experiment in ``self.exp_data[model.name]`` and each of
        its observable columns (excluding the independent variable and each ``<obs>_SD``
        beside an ``<obs>``), return an inline function line embedding the experimental (time, value)
        pairs directly in the BNGL (ADR-0054, was a sidecar ``.tfun`` file under ADR-0048)::

            <fn>() = tfun([t0,t1,...],[y0,y1,...], time)

        so ``<model>_bestfit.bngl`` self-contains its comparison curves in one file (no
        sidecar directory). The pairs are sorted and de-duplicated to the strictly-
        increasing index ``tfun`` requires; default linear interpolation. ``tfun`` is a
        bngsim feature (BNG2.pl parses no ``tfun`` form), so the embedded overlay is
        consumed through a bngsim path -- see ADR-0054.

        Non-time-indexed experiments (parameter scan / dose-response, whose indvar is
        a swept parameter) are skipped with a log note: a ``tfun(..., time)`` would
        misrepresent them. Columns with fewer than two finite points are skipped
        (``tfun`` needs at least two). Returns ``[]`` when nothing is embeddable.
        """
        func_lines = []
        model_data = self.exp_data.get(model.name, {})
        for suffix in sorted(model_data):
            data = model_data[suffix]
            if data.indvar != 'time':
                logger.info('best-fit data embed: skipping non-time experiment %r '
                            '(independent variable %r)' % (suffix, data.indvar))
                continue
            times = data[data.indvar]
            noise = sd_companions(data.cols, data.indvar)
            for obs in sorted(data.cols, key=data.cols.get):
                if obs == data.indvar or obs in noise:
                    continue
                pairs = self._clean_tfun_pairs(times, data[obs])
                if len(pairs) < 2:
                    continue
                fn = self._sanitize_id('expt_%s_%s' % (suffix, obs))
                ts = ','.join(_format_bngl_number(t) for t, _ in pairs)
                vs = ','.join(_format_bngl_number(v) for _, v in pairs)
                func_lines.append('%s() = tfun([%s],[%s], time)' % (fn, ts, vs))
        return func_lines

    @staticmethod
    def _clean_tfun_pairs(times, values):
        """(time, value) pairs ready for a ``.tfun``: finite, sorted, strictly increasing.

        Drops NaN/Inf in either column, sorts by time, and collapses repeated times to
        the first value seen (``tfun`` requires a strictly increasing index)."""
        pairs = []
        seen = set()
        for t, v in sorted(zip(times, values), key=lambda p: p[0]):
            if not (np.isfinite(t) and np.isfinite(v)) or t in seen:
                continue
            seen.add(t)
            pairs.append((float(t), float(v)))
        return pairs

    @staticmethod
    def _sanitize_id(name):
        """A safe BNGL identifier / filename stem: non-word chars -> ``_``, never
        leading-digit (the ``expt_``/``<exp>__`` prefixes already guarantee this)."""
        s = re.sub(r'\W', '_', str(name))
        return s if re.match(r'[A-Za-z_]', s) else '_' + s

    @staticmethod
    def _inject_function_lines(text, func_lines):
        """Insert ``func_lines`` into ``text``'s ``begin functions`` block (ADR-0048).

        Merges into an existing ``functions`` block (before its ``end functions``);
        otherwise opens a fresh ``begin functions ... end functions`` block before the
        model's ``end model`` (or, lacking one, ``begin actions``). A no-op for an
        empty ``func_lines``."""
        if not func_lines:
            return text
        body = '\n'.join(func_lines)
        end_fn = re.search(r'(?im)^[ \t]*end[ \t]+functions\b', text)
        if end_fn and re.search(r'(?im)^[ \t]*begin[ \t]+functions\b', text):
            i = end_fn.start()
            return text[:i] + body + '\n' + text[i:]
        block = 'begin functions\n' + body + '\nend functions\n'
        anchor = (re.search(r'(?im)^[ \t]*end[ \t]+model\b', text)
                  or re.search(r'(?im)^[ \t]*begin[ \t]+actions\b', text))
        if anchor:
            i = anchor.start()
            return text[:i] + block + text[i:]
        return text + '\n' + block

    def _finalize_backup_pickle(self):
        """Rename the periodic backup pickle to its 'finished' name on completion.

        On the final (non-intermediate-bootstrap) pass, alg_backup.bp becomes
        alg_finished.bp — or alg_refine_finished.bp for a Simplex refinement — so a
        resumed run can tell a completed fit from one interrupted mid-flight. A
        missing backup (it was never written) is a warning, not a failure.

        Split out of run()'s tail so the rename can be unit-tested without a dask
        client. See tests/test_run_loop.py.
        """
        if self.bootstrap_number is None or self.bootstrap_number == self.config.config['bootstrap']:
            try:
                os.replace('{}/alg_backup.bp'.format(self.config.config['output_dir']),
                          '{}/alg_{}.bp'.format(self.config.config['output_dir'],
                                            ('finished' if not self.refine else 'refine_finished')))
                logger.info('Renamed pickled algorithm backup to alg_%s.bp' %
                            ('finished' if not self.refine else 'refine_finished'))
            except OSError:
                logger.warning('Tried to move pickled algorithm, but it was not found')

    def _teardown_sim_dir(self):
        """Delete the Simulations/ working directory at the end of a fit.

        Skipped for an intermediate bootstrap replicate (bootstrap_number set) and
        for a non-final pass of a refinement chain (refine==1 on a non-Simplex
        algorithm), and only when delete_old_files>=1. Uses ``rm -rf`` on POSIX
        (more robust than rmtree against partially-written sim trees) and
        shutil.rmtree on Windows.

        Split out of run()'s tail so the teardown decision can be unit-tested
        without a dask client. See tests/test_run_loop.py.
        """
        if (self._is_simplex or self.config.config['refine'] != 1) and self.bootstrap_number is None:
            # End of fitting; delete unneeded files
            if self.config.config['delete_old_files'] >= 1:
                if os.name == 'nt':  # Windows
                    try:
                        shutil.rmtree(self.sim_dir)
                    except OSError:
                        logger.error('Failed to remove simulations directory '+self.sim_dir)
                else:
                    run(['rm', '-rf', self.sim_dir])  # More likely to succeed than rmtree()

    def cleanup(self):
        """
        Called before the program exits due to an exception.
        :return:
        """
        self.output_results('end')


def latin_hypercube(nsamples, ndims, rng):
    """
    Latin hypercube sampling.

    Returns a nsamples by ndims array, with entries in the range [0,1]
    You'll have to rescale them to your actual param ranges.

    ``rng`` is the caller's np.random.Generator (the algorithm's root rng).
    """
    if ndims == 0:
        # Weird edge case - needed for other code counting on result having a number of rows
        return np.zeros((nsamples, 0))
    value_table = np.transpose(np.array([[i/nsamples + 1/nsamples * rng.random() for i in range(nsamples)]
                                         for dim in range(ndims)]))
    for dim in range(ndims):
        rng.shuffle(value_table[:, dim])
    return value_table


def exp10(n):
    """
    Raise 10 to the power of a possibly user-defined value, and raise a helpful error if it overflows
    :param n: A float
    :return: 10.** n
    """
    try:
        with np.errstate(over='raise'):
            ans = 10.**n
    except (OverflowError, FloatingPointError):
        logger.error('Overflow error in exp10()')
        logger.error(''.join(traceback.format_stack()))  # Log the entire traceback
        raise PybnfError('Overflow when calculating 10^%d\n'
                         'Logs are saved in bnf.log\n'
                         'This may be because you declared a lognormal_var or a logvar, and specified the '
                         'arguments in regular space instead of log10 space.' % n)
    return ans
