"""Classes and methods for configuring the fitting run"""


from ._bngl_parameters import network_function_parameters
from .data import Data, DuplicateColumnError, has_no_observed_value, sd_companions
from . import objective  # noqa: F401 -- imported for its side effect: running the module fires the @register_objfunc decorators, populating OBJFUNC_REGISTRY before _load_obj_func dispatches.
from . import algorithms  # noqa: F401 -- imported for its side effect: running the leaves fires the @register_fit_type decorators, populating FIT_TYPE_REGISTRY (incl. each method's config schema) before _build_config dispatches. No cycle: nothing in algorithms/ imports config.
from .registry import OBJFUNC_REGISTRY, FIT_TYPE_REGISTRY
from .parameter_record import free_parameter_from_record
from . import config_schema
from . import edition

from pydantic import ValidationError

from .pset import BNGLModel, ModelError, SbmlModel, SbmlModelNoTimeout, FreeParameter, TimeCourse, ParamScan, \
    Mutation, MutationSet, OutOfBoundsException, support_bounds_note
from .bngsim_sbml_model import (
    BNGSIM_HAS_PER_SPECIES_ATOL,
    BNGSIM_HAS_SBML,
    BNGSIM_HAS_TRACKING_ATOL,
    BNGSIM_SBML_ERROR,
    BngsimSbmlModelNoTimeout,
    parse_atol_setting,
    parse_species_atol_setting,
)
from .bngsim_antimony_model import (
    BNGSIM_HAS_ANTIMONY,
    BNGSIM_ANTIMONY_ERROR,
    BngsimAntimonyModelNoTimeout,
)
from .printing import verbosity, print1, PybnfError
from .output_keys import (
    output_pairs, refuse_ambiguous_output_keys, refuse_duplicate_action_suffixes,
    simulation_conditions)
from .constraint import (
    AtConstraint,
    BetweenConstraint,
    CONSTRAINT_READ_ATTRS,
    ConstraintSet,
    SplitAtConstraint,
)

import difflib
import numpy as np
import os
import re
import logging
import subprocess
from pathlib import Path


logger = logging.getLogger(__name__)

# A PEtab per-measurement placeholder symbol surviving in a measurement-model formula
# (``observableParameter1_obs_y``): its presence marks a row-varying scale/offset bound per data
# point (a ``PerMeasurementModel``, ADR-0045), not a constant pre-materialized column.
_MEASUREMENT_PLACEHOLDER = re.compile(r'(?:observable|noise)Parameter\d+_\w+')

# The fit types that do NOT drive the shared simulation run loop, and so cannot honor the
# total wall-clock budget (``wall_time_fit``, ADR-0093): ``hmc`` runs blackjax NUTS in
# process over an analytical target, with no per-simulation point for the budget to stop
# at. Naming the budget for one of these is refused, not silently ignored (#529).
_NO_WALL_TIME_FIT = frozenset({'hmc'})

# The run types that search nothing, so asking the user for a population size and an iteration
# budget would be asking for numbers that mean nothing: the model check, and the experimental
# design (#574), which evaluates one supplied best fit and then does arithmetic on the
# information matrix it produced. The model check reads neither key; the design run passes through
# the shared Algorithm setup, which does, so it fills in the values that are true of it (one
# point, evaluated once) itself. So does the Liu–West filter (lwf), which assimilates each
# row once.
_NO_SEARCH_RUNS = frozenset({'check', 'design', 'lwf'})


def init_logging(file_prefix, debug=False, log_level_name='info'):

    file_name = f'{file_prefix}.log'

    # Parse log level
    if log_level_name == 'debug' or log_level_name == 'd':
        log_level = logging.DEBUG
    elif log_level_name == 'info' or log_level_name == 'i':
        log_level = logging.INFO
    elif log_level_name == 'warning' or log_level_name == 'w':
        log_level = logging.WARNING
    elif log_level_name == 'error' or log_level_name == 'e':
        log_level = logging.ERROR
    elif log_level_name == 'critical' or log_level_name == 'c':
        log_level = logging.CRITICAL
    elif log_level_name == 'none' or log_level_name == 'n':
        log_level = logging.CRITICAL
        file_name = os.devnull
    else:
        # Should not get here because ArgumentParser catches invalid input
        raise ValueError(f'Invalid --log_level setting "{log_level_name}"')


    fmt = logging.Formatter(fmt='%(asctime)s %(name)-15s %(levelname)-8s %(processName)-10s %(message)s')

    fh = logging.FileHandler(file_name, mode='a')
    fh.setLevel(log_level)
    fh.setFormatter(fmt)

    root = logging.getLogger()
    root.setLevel(10)
    root.addHandler(fh)

    # Route Python warnings (numpy RuntimeWarning, YAMLLoadWarning, etc.) through
    # the logging system so they go to the log file instead of spamming the terminal.
    logging.captureWarnings(True)

    dlog = logging.getLogger('distributed')
    dlog.handlers[:] = []  # remove any existing handlers
    dlog.setLevel(max(logging.WARNING, log_level))
    dlog.addHandler(fh)

    tlog = logging.getLogger('tornado')
    tlog.handlers[:] = []  # remove any existing handlers
    tlog.setLevel(logging.CRITICAL)
    tlog.addHandler(fh)

    talog = logging.getLogger('tornado.application')
    talog.handlers[:] = []
    talog.setLevel(logging.CRITICAL)
    talog.addHandler(fh)

    asynclog = logging.getLogger('asyncio')
    asynclog.setLevel(999)  # Higher than critical -> silent

    if debug:
        dfh = logging.FileHandler(f'{file_prefix}_debug.log', mode='a')
        dfh.setLevel(logging.DEBUG)
        dfh.setFormatter(fmt)

        root.addHandler(dfh)
        dlog.addHandler(dfh)
        tlog.addHandler(dfh)
        talog.addHandler(dfh)

def reinit_logging(file_prefix, debug=False, log_level_name='info'):
    """
    Shut down logging, then restart it.
    Used when some module (e.g. distributed v1.22.0) breaks the logging.
    """
    if logging.root:
        del logging.root.handlers[:]
    init_logging(file_prefix, debug, log_level_name)


# The one cross-fit_type config reach (ADR-0013, generalized in ADR-0015): when
# refine == 1, the optimizer named by ``refine_method`` (a start-point refiner --
# sim / powell / cmaes) polishes a *non*-self fit's best fit, so that fit's
# effective config must carry the whole chosen-refiner schema as a coherent group.
# ``Configuration._refiner_schema`` (a registry-keyed lookup off ``refine_method``)
# plus ``_refine_pulls_in`` are the single source of this fact, shared by
# ``_build_config`` (which overlays the schema) and ``check_unused_keys`` (which
# exempts the refiner's keys from the unused-key warning) -- so narrowing does not
# duplicate the refine fact, and adding a refiner is one ``refiner=True`` registry
# flag, not a config-py edit. Defaults to ``sim`` for backward compatibility.


# Non-schema config keys that are valid for *every* fit_type, so they never count as
# unused (#401, ADR-0014). They are the keys not modeled by any Pydantic schema yet
# still legitimate: the run selector ``fit_type``; the structural keys ``parse.py``
# synthesizes (``models``/``exp_data``) or the user supplies (``mutant``); the two
# required user keys (``population_size``/``max_iterations``); and the two run-level
# keys consumed outside the typed schema -- ``verbosity`` (read before config is
# built) and ``postprocess`` (loaded by ``_load_postprocessing``). Model-path keys
# (matched by the ``*.bngl/xml/ant`` regex) and tuple free-parameter keys are
# structural too, recognized positionally in ``_is_unused_key`` rather than listed.
# This set is the schema-free remainder of what the old model-checking ``used``
# whitelist hand-listed (which mis-spelled ``postprocess`` as ``postprocessing`` and
# omitted the global-schema keys -- both fixed by deriving from the schema instead).
STRUCTURAL_PASSTHROUGH = frozenset({
    'fit_type', 'models', 'exp_data', 'mutant',
    'population_size', 'max_iterations', 'verbosity', 'postprocess',
    # The bring-your-own objective expression (ADR-0050): consumed by
    # _add_inline_expression_target (which synthesizes the ExpressionModel), not the typed
    # schema, so it is a legitimate non-schema key like 'postprocess' -- never an unused-key
    # warning.
    'expression',
    # The bring-your-own objective callable (ADR-0050, the expression form's sibling): consumed
    # by _add_inline_callable_target (which synthesizes the CallableModel), not the typed schema
    # -- a legitimate non-schema key like 'expression', never an unused-key warning.
    'callable',
    # Experimental data bound to a callable objective (ADR-0050 data follow-up): the ``data =
    # f.exp, ...`` files _add_inline_callable_target loads onto the CallableModel. A legitimate
    # non-schema key consumed only on the callable path; never an unused-key warning.
    'data',
})


def _implicit_median_neg_bin_scopes(config, obj, explicit_global):
    """The scopes (the whole-fit default and/or named observables) where a ``neg_bin``
    noise model resolves to the modern median default (ADR-0031) without an explicit
    location -- the warn-worthy set, since ``neg_bin``'s legacy centering was the mean.
    The location-scale families are silent (byte-identical at the median). Takes the raw
    config so it works through the ``_load_obj_func`` test idiom (no ``self``)."""
    scopes = []
    # The class default (objective = neg_bin, or a whole-fit noise_model line): warn only
    # when median was reached implicitly -- not via an explicit global noise_location,
    # nor an explicit location field on the whole-fit line.
    whole_fit = config.get(('noise_model', None))
    line_set_location = whole_fit is not None and whole_fit[2] is not None
    if (obj.noise is not None and isinstance(obj.noise, objective.NegBinomial)
            and obj.noise.location is objective.MEDIAN
            and not explicit_global and not line_set_location):
        scopes.append('the whole fit')
    # Per-observable noise_model overrides carry their own location; a neg_bin override
    # with no location field resolves to the median default implicitly.
    for k, v in config.items():
        if isinstance(k, tuple) and k[0] == 'noise_model' and k[1] is not None:
            family, _fields, loc = v
            if family.lower() == 'neg_bin' and loc is None:
                scopes.append(f"observable '{k[1]}'")
    return scopes


class Configuration:
    def __init__(self, d=None):
        """
        Instantiates a Configuration object using a dictionary generated
        by the configuration file parser.  Default key, value pairs are used
        when possible for pairs not present in the provided dictionary.
        :param d: The result from parsing a configuration file
        :type d: dict
        """
        if d is None:
            d = dict()

        # The resolved start point, empty until _load_start_point runs. Declared up front so
        # every reader (the algorithms) sees the attribute even if construction raises early.
        self.start_point = {}
        self.start_point_spelling = {}

        # An inline analytical objective -- a named target (ADR-0059: ``objective = banana,
        # ...``) or a bring-your-own expression / callable (ADR-0050: ``objective = expression``
        # + ``expression = ...``, or ``objective = callable`` + ``callable = mod:func``) --
        # synthesizes its own model from the config line, so it needs no ``model`` / ``model:``
        # declaration: that is the whole point of the no-sidecar surface.
        _obj = d.get('objective')
        # An inline analytical/expression/callable objective synthesizes its own model. Orphan
        # ``mode:`` lines (``('objective_modes', None)`` with no objective target) count here too,
        # so the model-presence guard does not pre-empt the pointed "you wrote mode: lines but no
        # 'objective = multimodal'" error _add_inline_analytical_target gives.
        has_inline_target = (('objective_target', None) in d
                             or ('objective_modes', None) in d
                             or (isinstance(_obj, str) and _obj.lower() in ('expression', 'callable')))
        if (('models' not in d or len(d['models']) == 0) and not has_inline_target):
            raise UnspecifiedConfigurationKeyError("'model' must be specified in the configuration file.")
        # Edition-gate the new-era `model:` declaration syntax (ADR-0028) before the
        # run selector, so a legacy conf that reaches for it gets the model-syntax
        # error rather than an incidental fit_type default warning.
        self._resolve_model_declarations(d)
        # Normalize the run selector across editions into the internal 'fit_type'
        # slot (ADR-0028): the modern edition names the run with 'job_type', legacy
        # with 'fit_type'. Surface-only -- downstream reads and the registry are
        # untouched. Must precede _build_config (line below), which dispatches on
        # d['fit_type'].
        self._resolve_run_selector(d)
        # Whether the user named the legacy ``objfunc`` key (raw presence, before the
        # schema injects its 'chi_sq' default): the modern objective surface forbids it
        # (ADR-0031), and _load_obj_func reads this to tell "user wrote objfunc" from
        # "schema defaulted it". A modern conf names an objective through the new keys,
        # so the legacy "defaulting to chi_sq" warning would mislead -- suppress it
        # there (the edition int is already parse-coerced; full validation is later in
        # _check_edition).
        self._user_objfunc = 'objfunc' in d
        # Raw presence: the schema defaults min_objective to -inf, so raw presence lets
        # check_sampler_run_settings refuse even an explicit 'min_objective = -inf' (#1072).
        self._user_min_objective = 'min_objective' in d
        # Raw presence: main() later writes a drawn seed into config['random_seed'].
        self.random_seed_given = 'random_seed' in d
        # Raw presence for hmc's unread-max_iterations check (#1077).
        self._user_max_iterations = 'max_iterations' in d
        _ed = d.get('edition')
        _modern_hint = isinstance(_ed, int) and not isinstance(_ed, bool) and _ed >= 2
        if not self._user_objfunc and not _modern_hint:
            print1('Warning: objfunc was not specified. Defaulting to chi_sq.')
        req_params = self._req_user_params(d['fit_type'])
        if not req_params <= d.keys() and d['fit_type'] not in _NO_SEARCH_RUNS:
            unspecified_keys = []
            for k in req_params:
                if k not in d.keys():
                    unspecified_keys.append(k)
            raise UnspecifiedConfigurationKeyError(
                "The following configuration keys must be specified:\n\t"+",".join(unspecified_keys))

        if 'proposal' in d and d['fit_type'] != 'dream':
            if d['fit_type'] == 'p_dream':
                raise PybnfError(
                    "Config key 'proposal' cannot be set with job_type = p_dream",
                    "Config key 'proposal' cannot be set with job_type = p_dream: "
                    "p_dream pins the DREAM proposal operator to 'whitened'.",
                    "Remove 'proposal', or use 'job_type = dream' to choose 'proposal = de', "
                    "'whitened', or 'kalman'.")
            raise PybnfError(
                f"Config key 'proposal' is only valid for job_type = dream, not job_type = {d['fit_type']}",
                f"Config key 'proposal' is only valid for job_type = dream, not job_type = {d['fit_type']}.",
                "Remove 'proposal', or use 'job_type = dream' with proposal = de, whitened, or kalman.")

        if d['fit_type'] == 'check':
            # Model checking cannot run refine or bootstrap; strip them so they do
            # not crash downstream (always, regardless of verbosity). The unused-key
            # warning below is the same schema-derived derivation every fit_type uses
            # -- check just has no method schema, so its valid set is global +
            # structural (#401, ADR-0014).
            self._strip_uncheckable_keys(d)
        self._check_refine_method(d)
        if verbosity >= 1:
            self.check_unused_keys(d)
        # The MCMC-family beta-ladder preprocessing now runs inside _build_config
        # as the method schema's postprocess() hook (ADR-0006 #3), dispatched
        # uniformly there; non-MCMC methods inherit a no-op.
        self.config = self._build_config(d)
        self._check_random_seed()
        self._check_wall_time_fit()
        self._check_wall_time_refine_frac()
        self._check_edition()

        self._data_map = dict()  # Internal structure to help get both regular and mutant data to the right place
        self._entities_read = {}  # model file -> its named entities (see _model_entities)
        self.models = self._load_models()
        logger.debug('Loaded models')
        self._load_actions()
        logger.debug('Loaded actions')
        self._load_simulators()
        logger.debug('Loaded simulators')
        self._perturbed = []  # (mutant or condition, model, targets), as they are loaded
        self._load_mutants()
        logger.debug('Loaded mutants')
        self._load_conditions()
        logger.debug('Loaded conditions')
        self.mapping = self._check_actions()  # dict of model prefix -> set of experimental data prefixes
        logger.debug('Loaded model:exp mapping')
        self.exp_data, self.constraints = self._load_exp_data()
        logger.debug('Loaded data')
        # New-era experiment: front-end (ADR-0028, Chunk 3). Runs after exp_data and
        # mapping exist so it can extend them directly: it synthesizes each experiment's
        # action (suffix = experiment name, output points derived from the data), attaches
        # it to the resolved model, and adds the stacked-replicate Data + mapping entry --
        # keyed by the experiment name (the link is stated, so _check_actions' suffix-match
        # wart is bypassed: a new-era model carries no data on its model line).
        self._load_experiments()
        logger.debug('Loaded experiments')
        # Every model now has all its actions (legacy, synthesized) and conditions / mutants, so
        # every output key it can produce is known: refuse two simulations that spell one key a
        # consumer reads (#850, #833) before anything reads a key back. Postprocessing targets
        # are read later, so the check runs again once they are loaded.
        self._check_output_keys_unique()
        # ...and a datum is at a time its simulation writes a row at, where that is known now.
        self._refuse_data_without_rows()
        # ...and a constraint naming an independent-variable time/value lies inside the
        # simulated range, where that range is known now (#1048).
        self._refuse_constraints_outside_time_range()
        # An action's ODE tolerances are numbers an integrator accepts, on every backend (#1038).
        self._refuse_bad_action_tolerances()
        # Deferred until here (post-_load_experiments) so the 'smoothing' misuse check sees the
        # edition-2 models' synthesized simulate/parameter_scan actions -- and thus their
        # `stochastic` flag (#471). Legacy models set the flag at parse time, so the check is
        # order-independent for them.
        self._check_smoothing_misuse()
        # Same deferral, same reason: the end-of-fit stage that confirms the best fit of a
        # stochastic fit keys off the models' `stochastic` flags (#659).
        self._check_best_fit_confirmation()
        # Also deferred until the edition-2 experiments are synthesized: a network-free action
        # that BNG2.pl cannot run, on a model that will be simulated with BNG2.pl (#999).
        self._refuse_what_bng2pl_cannot_run()
        # New-era observable: column-header overrides (ADR-0028, Chunk 4). Runs after every
        # experimental Data exists (so it can rename columns across all of them) and before
        # the objective is built (so the objective's by-name column match + per-observable
        # noise see the final names): renames each data column <header> -> <entity> (and
        # <header>_SD -> <entity>_SD) so a differently-named data column matches its model
        # observable. Edition-gated (>= 2); a legacy/same-named conf is untouched.
        self._load_observables()
        logger.debug('Loaded observable overrides')
        self.obj = self._load_obj_func()
        logger.debug('Loaded objective function')
        # Refuse a bootstrap whose replicates would all refit the same data (#1015, #822), and
        # validate per-observable noise_model / cumulative names against the loaded data
        # columns (#818).
        self._check_bootstrap_resamples()
        self._check_per_observable_names()
        self.variables = self._load_variables()
        # After the experiments, which settle whether a BNGL model is run as a network, and the
        # free parameters, whose values replace their definitions.
        self._refuse_targets_bng2pl_makes_functions()
        # New-era measurement-model observation layer (ADR-0036). Runs after the objective
        # (which it attaches to) and the variables (whose free-parameter names it excludes
        # from the constant snapshot): compiles each `observable: <id>, formula: <expr>`
        # line into a MeasurementModel evaluated post-simulation. No-op when none declared.
        # Built *before* the free-parameter orphan check below so an observation-layer nuisance
        # (an observableParameters scale referenced only by a measurement model, ADR-0044) is
        # recognized as used, not mis-flagged as a typo.
        self._load_measurement_models()
        logger.debug('Loaded measurement models')
        # Prediction-dependent noise (a combined additive+proportional error model whose σ
        # scales with the simulated output -- ADR-0075). Classifies each PredictionFormulaSigma's
        # symbols against the model namespace (which are free-parameter coefficients vs simulated
        # columns), so its estimated nuisances surface through required_free_noise_params to both
        # the declared check below and the orphan check. After the measurement layer (whose
        # namespace it shares) and before the orphan check; a no-op when none is declared.
        self._load_prediction_noise()
        logger.debug('Loaded prediction-dependent noise')
        # Cross-check measurement_params sidecars against noise and measurement-model placeholders
        # in both directions (#958) before scoring or orphan checks.
        self._check_measurement_params()
        self._set_noise_columns()
        self._refuse_time_error_noise()
        if self.config['fit_type'] != 'check':
            self._check_variable_correspondence()
        logger.debug('Loaded variables')
        self._postprocess_normalization()
        # A count noise family scores counts, and a normalized value is not one (#997). Read off
        # the compiled normalization grid and the built objective's per-column families.
        self._refuse_normalized_counts()
        # design_grid adds extra simulated rows that alter row-coupled transforms (#823).
        self._refuse_design_grid_conflicts()
        # ...and so does the dense grid of a time_error experiment (#820).
        self._refuse_normalization_on_a_time_error_grid()
        self._refuse_normalized_measurement_columns()
        # Analytic per-series scaling (ADR-0066) is resolved in _postprocess_normalization, so it
        # attaches to the (already-built) objective here, after the normalization grid is compiled.
        self._attach_analytic_scale()
        # Analytic noise profiling (ADR-0108, #562). Runs last of the objective-facing
        # steps: it needs the fully built objective (whose per-observable noise specs it
        # reads) and the loaded free parameters (which it partitions), and it must follow
        # _check_variable_correspondence, which is a statement about the DECLARED variables
        # -- profiling removes a declared parameter from the search, not from the .conf.
        # A no-op (leaves self.variables untouched) unless noise_profiling = 1.
        self._apply_noise_profiling()
        # Analytic linear-coefficient profiling (ADR-0132, #671), the same shape of change one
        # step later: it reads the noise partition above (a group's solve must not depend on
        # a scale that depends on it) and removes more declared parameters from the search.
        self._apply_linear_profiling()
        # The fit's start point (#583/#559, ADR-0117). Deliberately the first thing after
        # _apply_noise_profiling: that is the earliest point at which self.variables is
        # FINAL (profiling prunes parameters out of the search here), so a start_point
        # naming a profiled-out parameter is caught rather than silently ignored.
        self._load_start_point()
        self._check_starting_params()
        self._load_postprocessing()
        # A postprocessing target is one more key a consumer reads (#850).
        self._check_output_keys_unique()
        # Each fit type this run will build refuses here what it cannot honour (#912).
        self._check_fit_type_surfaces()
        # Off-diagonal cross-product pruning (#484, ADR-0069). Runs last, when exp_data,
        # constraints, and postprocessing are all populated: records per model the full
        # output suffixes any consumer reads, so the backend execute() can skip the
        # unscored {action} x {condition} cross-product it would otherwise compute and
        # discard. A no-op (leaves emit_suffixes empty) for every non-edition-2 or
        # not-cleanly-separable model, so legacy jobs are byte-identical.
        self._compute_emit_suffixes()
        logger.debug('Completed configuration')

    def _check_fit_type_surfaces(self):
        """Give each fit type this run will build its say on the loaded configuration.

        A fit type that cannot honour part of a configuration declares a
        ``check_loaded_config(config)`` classmethod, which raises. It is called for the job's
        own fit type and, under ``refine = 1``, for the refiner too: the refiner is built
        only after the search before it has finished, so a refusal it made at run time would
        cost the user that whole search (#912). Called last, once the data, the constraints,
        the objective and the postprocessing are all loaded.
        """
        codes = [self.config.get('fit_type')]
        if self.config.get('refine') == 1:
            codes.append(self.config.get('refine_method'))
        for code in dict.fromkeys(codes):
            entry = FIT_TYPE_REGISTRY.get(code)
            hook = getattr(entry.cls, 'check_loaded_config', None) if entry is not None else None
            if hook is not None:
                hook(self)

    @staticmethod
    def default_config():
        """Default configuration values.

        The defaults now live in the typed Pydantic schema (``config_schema``,
        ADR-0002); this is a thin compat shim over it so existing callers keep
        working. Returns a fresh plain dict each call.
        """
        return config_schema.default_config_dict()

    @staticmethod
    def _build_config(d):
        """Build the effective config dict from a raw parsed config ``d``.

        The flow is ``raw dict -> Pydantic (validate / coerce / default) ->
        effective dict`` (ADR-0002). The effective dict is **narrowed** to the keys
        the selected fit_type actually reads (ADR-0013, M2.1 Stage c) -- so a ``de``
        fit no longer carries ``cognitive`` / ``simplex_*`` / the MCMC defaults --
        assembled in (up to) four overlays:

        1. the validated *global* keys (``GlobalConfig``) -- its full defaults
           overlaid by the global keys the user set;
        2. the selected fit_type's *method* schema -- its validated keys plus its
           own defaults (absent for ``check``, which has no co-located schema);
        3. the **refine->simplex overlay** -- the one cross-fit_type reach: when
           ``refine == 1`` on a non-``sim`` fit, the whole Simplex schema as a
           coherent group (``_REFINER_SCHEMA`` / :meth:`_refine_pulls_in`), so
           ``_refine_best_fit`` never meets a half-populated state;
        4. the *extras* -- required user keys (``population_size`` /
           ``max_iterations``), keys of *other* methods the user set, and the
           structural model-path / free-parameter (tuple) / ``models`` /
           ``exp_data`` keys -- carried through unchanged (already parse-coerced).

        The raw dict is partitioned by key ownership: a string key owned by
        ``GlobalConfig`` is a global key, one owned by the selected method's
        schema is a method key, everything else (including the keys of *other*
        methods) is an extra. The three buckets are disjoint, so an extra never
        clobbers a validated default. Narrowing drops only the *unset defaults* of
        other methods: a user-set foreign key (e.g. ``cognitive`` on a ``de`` fit)
        rides through as an extra unchanged, reported by ``check_unused_keys``
        exactly as before. A Pydantic ``ValidationError`` becomes a ``PybnfError``.

        The result is a plain dict so the existing ``config.config['x']`` reaches
        and writes stay untouched (dict-compat per ADR-0002); typed access
        migrates opportunistically in Stage (c).
        """
        entry = FIT_TYPE_REGISTRY.get(d.get('fit_type'))
        method_schema = entry.schema if entry is not None else None
        if method_schema is not None:
            # Method-owned preprocessing on the RAW dict, before defaults merge
            # (raw-presence semantics like ``'beta' not in d`` mean "user did not
            # set it"): the MCMC family's beta-ladder mutates d in place, DREAM's
            # postprocess also pins adaptive_step_size off when step_size is set;
            # every other model inherits the no-op postprocess (ADR-0006 #3).
            method_schema.postprocess(d, d.get('fit_type'))
        global_keys = config_schema.SCHEMA_KEYS
        method_keys = method_schema.owned_keys() if method_schema is not None else frozenset()

        global_input = {k: v for k, v in d.items()
                        if isinstance(k, str) and k in global_keys}
        method_input = {k: v for k, v in d.items()
                        if isinstance(k, str) and k in method_keys}
        extras = {k: v for k, v in d.items()
                  if not (isinstance(k, str) and (k in global_keys or k in method_keys))}
        try:
            effective = config_schema.build_effective_global(global_input)
            if method_schema is not None:
                effective.update(
                    config_schema.build_effective_method(method_schema, method_input))
            # The one cross-fit_type reach (ADR-0013/0015): when refine pulls in
            # the chosen refiner (refine_method) on a fit that is not itself that
            # refiner, overlay the whole refiner schema as a coherent group (its
            # defaults overlaid by any of its keys the user set). A fit that *is*
            # the refiner already carries the group via its own method schema above.
            refiner_schema = Configuration._refiner_schema(d)
            if (Configuration._refine_pulls_in(d) and refiner_schema is not None
                    and d.get('fit_type') != d.get('refine_method', 'sim')):
                refiner_input = {k: v for k, v in d.items()
                                 if isinstance(k, str) and k in refiner_schema.owned_keys()}
                effective.update(
                    config_schema.build_effective_method(refiner_schema, refiner_input))
        except ValidationError as e:
            raise PybnfError('Invalid configuration', f'Invalid configuration:\n{e}')
        effective.update(extras)
        return effective

    @staticmethod
    def _refine_pulls_in(conf_dict):
        """True when ``refine`` will run a refiner over this fit's config, so the
        whole chosen-refiner schema must be present (ADR-0013/0015). The single
        predicate behind both the :meth:`_build_config` overlay and
        ``check_unused_keys``'s refiner-key exemption -- the refine fact in one
        place."""
        return conf_dict.get('refine') == 1

    @staticmethod
    def _refiner_schema(conf_dict):
        """The config schema of the refiner selected by ``refine_method`` (default
        ``sim``), or ``None`` when ``refine_method`` is not a registered refiner.

        Registry-keyed (ADR-0005/0015): adding a refiner is a ``refiner=True`` flag
        on its ``register_fit_type``, with no edit here. An invalid ``refine_method``
        is reported with a friendly error by :meth:`_check_refine_method`; this
        helper degrades to ``None`` so the build does not also raise."""
        method = conf_dict.get('refine_method', 'sim')
        entry = FIT_TYPE_REGISTRY.get(method)
        if entry is not None and entry.refiner:
            return entry.schema
        return None

    @staticmethod
    def _check_refine_method(conf_dict):
        """Validate ``refine_method`` when ``refine == 1``: it must name a
        registered refiner (``refiner=True``). Raises ``PybnfError`` otherwise.
        A no-op when refine is off (or stripped, e.g. for ``check``)."""
        if conf_dict.get('refine') != 1:
            return
        method = conf_dict.get('refine_method', 'sim')
        entry = FIT_TYPE_REGISTRY.get(method)
        if entry is None or not entry.refiner:
            valid = ', '.join(sorted(c for c, e in FIT_TYPE_REGISTRY.items() if e.refiner))
            raise PybnfError(f'Invalid refine_method {method}',
                             f"Invalid refine_method '{method}'. Options are: {valid}.")

    def _check_random_seed(self):
        """Validate the optional random seed before NumPy consumes it."""
        seed = self.config['random_seed']
        if seed is None:
            return
        if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)) or seed < 0 or seed >= 2**32:
            raise PybnfError(f'Invalid random_seed {seed}',
                             "Config key 'random_seed' must be an integer from 0 to %i." % (2**32 - 1))
        self.config['random_seed'] = int(seed)

    def _check_wall_time_fit(self):
        """Validate the fit's total wall-clock budget (``wall_time_fit``, ADR-0093).

        A non-negative integer number of seconds; 0 (the default) means unbounded.
        The budget is honored by every fit that drives the shared run loop -- it is
        the loop that stops launching work and finalizes -- so a fit type that runs
        its own loop instead is **refused** here rather than silently ignoring the
        key: ``hmc`` samples in process through blackjax, with no per-simulation
        dispatch point for the budget to stop at.
        """
        limit = self.config.get('wall_time_fit', 0)
        if isinstance(limit, (bool, np.bool_)) or not isinstance(limit, (int, np.integer)) or limit < 0:
            raise PybnfError(f'Invalid wall_time_fit {limit}',
                             "Config key 'wall_time_fit' must be a non-negative integer number of seconds "
                             "(0, the default, means no total time limit).")
        self.config['wall_time_fit'] = int(limit)
        if limit and self.config['fit_type'] in _NO_WALL_TIME_FIT:
            raise PybnfError(
                f"wall_time_fit is not honored by fit_type {self.config['fit_type']}",
                f"Config key 'wall_time_fit' is not honored by job_type = "
                f"{self.config['fit_type']}: that job runs its own in-process sampling loop "
                f"instead of the simulation run loop the budget stops, so a deadline set here "
                f"would never fire.",
                hint='Bound this job with its own budget keys (num_warmup / num_samples / '
                     'num_parallel), or remove wall_time_fit.')

    def _check_wall_time_refine_frac(self):
        """Validate the refine's share of the wall-clock budget (``wall_time_refine_frac``,
        ADR-0107).

        A fraction in [0, 1): the tail of ``wall_time_fit`` the search may not spend, so
        that the refine ``refine = 1`` asked for actually runs (#564). 1 is excluded
        because it would leave the search nothing at all -- a fit that never searches is
        not what any conf means -- and a negative reserve is meaningless. The key is inert
        without both ``wall_time_fit`` and ``refine = 1``, so it is validated whether or
        not it is in play: a typo should be caught where it is written, not where it
        happens to bite.
        """
        frac = self.config.get('wall_time_refine_frac', 0.0)
        if isinstance(frac, (bool, np.bool_)) or not isinstance(frac, (int, float, np.integer, np.floating)) \
                or not 0.0 <= float(frac) < 1.0:
            raise PybnfError(f'Invalid wall_time_refine_frac {frac}',
                             "Config key 'wall_time_refine_frac' must be a number in [0, 1): the share of "
                             "wall_time_fit held back from the search so the refine can run "
                             "(0.1, the default, reserves a tenth of the budget; 0 reserves nothing "
                             "and lets the search spend it all).")
        self.config['wall_time_refine_frac'] = float(frac)

    @staticmethod
    def _resolve_model_declarations(d):
        """Edition-gate the new-era ``model:`` declaration syntax (ADR-0028, Chunk 1).

        The parser folds each ``model:`` file into the *same* structures a legacy
        ``model = file : none`` line produces -- the ``models`` set plus an empty exp
        list -- so the downstream model loader is untouched (a different front-end,
        the same internal objects). It also accumulates the declared files in the
        structural ``'model'`` marker. This gate requires ``edition >= 2`` for that
        syntax (the parser accepts it regardless, so the error is an explanatory
        ``require_edition`` rather than a bare parse failure), then consumes the marker
        so it never reaches the schema or the unused-key warning.

        The legacy ``model = file : exp`` form is **unchanged at every edition** -- a
        modern conf still uses it to bind data until the ``experiment:`` / ``data:``
        surface lands (Chunk 3); the "refuse legacy everything" pass is Chunk 5.
        Mutates ``d``.
        """
        declared = d.pop('model', None)
        # A per-model tolerance record (#586) can only ride a ``model:`` line, so the
        # marker above already gates it; named here too so the gate does not depend on that
        # coincidence, and so the error says which syntax was refused.
        stated_tolerances = any(isinstance(k, tuple) and k[0] == 'model_tolerances' for k in d)
        if declared or stated_tolerances:
            ed = edition.resolve_edition(d.get('edition'))
            edition.require_edition(
                ed, 2,
                "the 'model:' declaration syntax" if declared else
                "the 'model:' line's per-model solver tolerances")

    @staticmethod
    def _resolve_run_selector(d):
        """Normalize the run selector into the internal ``fit_type`` slot, honoring
        the edition-gated ``fit_type`` -> ``job_type`` rename (ADR-0028 addendum).

        ``fit_type`` is a misnomer: the key selects across optimizers, samplers, and
        the model checker -- not just *fitting* -- so the modern era renames it to
        ``job_type`` (the value names the procedure; the key names the *kind of job*).
        This is a **surface-only** rename: whichever key the edition allows is read
        here and written into ``d['fit_type']``, so ``FIT_TYPE_REGISTRY`` and the
        downstream ``config['fit_type']`` reads are untouched. The gate mirrors
        :meth:`_load_obj_func`'s ``objfunc`` -> ``objective`` gating exactly:

        * **Modern** (``edition >= 2``): ``job_type`` names the run; the legacy
          ``fit_type`` key is rejected, and -- as with the modern objective surface --
          there is **no implicit default**, so ``job_type`` must be named.
        * **Legacy** (no ``edition`` / implicit edition 1): ``fit_type`` names the run
          (defaulting to ``de``); a modern ``job_type`` is rejected with the edition it
          needs (``require_edition``). The historical ``bmc`` -> ``mh`` alias is kept
          (legacy-only).

        Mutates ``d`` so the run selector lives in ``d['fit_type']``. (The edition is
        already parse-coerced to an int; a malformed value raises here via
        ``resolve_edition``, the same validation :meth:`_check_edition` repeats later.)
        """
        ed = edition.resolve_edition(d.get('edition'))
        if edition.is_modern(ed):
            if 'fit_type' in d:
                raise PybnfError(
                    'fit_type is legacy syntax',
                    f"Config key 'fit_type' is legacy (edition 1) syntax and is not "
                    f"available under edition {ed}. Name the run with 'job_type' instead "
                    f"(e.g. 'job_type = de').")
            if 'job_type' not in d:
                raise UnspecifiedConfigurationKeyError(
                    f"Under edition {ed} the run must be named explicitly with "
                    f"'job_type = <name>' (an optimizer, a sampler, or 'check'); there is "
                    f"no implicit default.")
            d['fit_type'] = d['job_type']
        else:
            if 'job_type' in d:
                edition.require_edition(ed, 2, "the 'job_type' key")
            if 'fit_type' not in d:
                d['fit_type'] = 'de'
                # Legacy branch only: 'job_type' is rejected at this edition, so name the
                # key this reader actually sets rather than the modern one (#525 follow-up).
                print1('Warning: No job type was specified (legacy key: fit_type). '
                       'Defaulting to de (Differential Evolution).')
            if d['fit_type'] == 'bmc':
                d['fit_type'] = 'mh'  # 'bmc' option was renamed to 'mh'. Preserve backwards compatibility.

    def _check_edition(self):
        """Validate the optional ``edition`` marker (ADR-0031) before any
        edition-gated logic reads it. Absent (``None``) is legacy and always valid;
        an explicit value must be a supported integer edition. Translation to the
        legacy edition is left to each read site via ``edition.resolve_edition`` so
        the effective config keeps the raw value."""
        value = self.config['edition']
        if value is not None:
            edition.validate_edition(value)

    def check_trajectory_output_job_type(self):
        """Refuse ``output_trajectory`` / ``output_noise_trajectory`` outside ``job_type = am``,
        the one job type that writes them (#990). Both are global keys, so every other job type
        accepted them, warned about nothing, and wrote no file.

        Called when a fresh run starts (``pybnf.main``), not when a configuration loads: a
        configuration is also loaded to read a finished run back (``inference_data.from_pybnf``
        reloads the run's archived ``.conf`` for its parameter scales), and a run made before
        this refusal existed, which set the key under ``dream``, was valid when it was made. A
        run resumed with ``-r`` is not refused either, for the same reason."""
        named = [k for k in ('output_trajectory', 'output_noise_trajectory') if self.config[k]]
        job_type = self.config['fit_type']
        if not named or job_type == 'am':
            return
        raise PybnfError(
            f"{' and '.join(named)} {'is' if len(named) == 1 else 'are'} written only by "
            f"job_type = am, and this is job_type = {job_type}",
            f"{' and '.join(named)} {'is' if len(named) == 1 else 'are'} written only by "
            f"job_type = am (Adaptive MCMC); job_type = {job_type} would ignore "
            f"{'it' if len(named) == 1 else 'them'} and write no trajectory file.",
            hint=f"Remove {' and '.join(named)}, or run job_type = am.")

    def check_inference_data_output(self, resumed=False):
        """Refuse ``output_inference_data = 1`` where the run could not write the file (#1130).

        ``Results/inference_data.nc`` is written at the end of a sampler run. Before #1130 a run
        that could not write it went ahead, sampled, and ended without it, saying so only in one
        line of output. Two cases are refused when a run starts instead:

        * a job type that is not a Bayesian sampler, which never writes the file. The key is
          global, so these job types accepted it and warned about nothing. Not refused for a run
          resumed with ``-r``, for the reason :meth:`check_trajectory_output_job_type` gives.
        * an environment that cannot write the file: arviz, or a package its netCDF write needs,
          is missing or broken. Checked by writing a small file the same way the end of the run
          writes its own (:func:`pybnf.inference_data.check_can_write`). A resumed run is checked
          too, since its end would fail in the same way.

        Called when a run starts, not when a configuration loads: ``from_pybnf`` loads a
        finished run's configuration to read it back, and must not be refused for a key that
        only affects what the run writes at its end.
        """
        if not self.config.get('output_inference_data'):
            return
        fit_type = self.config['fit_type']
        entry = FIT_TYPE_REGISTRY.get(fit_type)
        if entry is None or entry.family != 'sampler':
            if resumed:
                return
            samplers = ' / '.join(sorted(c for c, e in FIT_TYPE_REGISTRY.items()
                                         if e.family == 'sampler'))
            raise PybnfError(
                f"output_inference_data is written only by a Bayesian sampler, and this is "
                f"job_type = {fit_type}",
                f"output_inference_data = 1 writes Results/inference_data.nc from a sampler's "
                f"posterior samples. Only the samplers ({samplers}) write it; job_type = "
                f"{fit_type} would ignore the setting and write no file.",
                hint=f"Remove output_inference_data, or run one of the samplers ({samplers}).")
        from . import inference_data
        try:
            inference_data.check_can_write()
        except Exception as error:
            source = ('The run being resumed was started with' if resumed
                      else 'This config file sets')
            hints = ['Install the optional arviz extra, which includes the packages the file '
                     'needs: pip install pybnf[arviz]']
            if not resumed:
                hints.append('Or remove output_inference_data. The samples are written to '
                             'Results/ either way, and pybnf.inference_data.from_pybnf can '
                             'build the InferenceData from them later on a machine with arviz, '
                             'but without the log_likelihood group that az.loo and az.waic '
                             'need: a run records the per-point log-likelihoods only when '
                             'output_inference_data = 1.')
            raise PybnfError(
                'output_inference_data = 1, but this environment cannot write '
                f'Results/inference_data.nc: {type(error).__name__}: {error}',
                f"{source} 'output_inference_data = 1', which writes Results/inference_data.nc "
                f"at the end of the run, but a test write of that file failed: "
                f"{type(error).__name__}: {error}",
                hint=hints) from error

    @staticmethod
    def _valid_config_keys(conf_dict):
        """The config keys the chosen fit_type legitimately reads (#401, ADR-0014).

        Derived entirely from the registry's schemas -- the single source of truth
        that replaced the hand-maintained ``alg_specific`` dict and the model-checking
        ``used`` whitelist. It is the union of:

        * the global schema (``GlobalConfig``, run-level keys read for any fit_type);
        * the selected fit_type's own method schema -- its owned fields *plus* the
          runtime-defaulted keys it reads but does not model (``schema.valid_keys()``);
          absent for ``check``, which has no co-located schema, so its valid set is
          just global + structural;
        * the chosen-refiner group, when ``refine`` pulls in the ``refine_method``
          refiner on a fit that is not itself that refiner (the one cross-fit_type
          reach, ``_refiner_schema``, ADR-0013/0015);
        * :data:`STRUCTURAL_PASSTHROUGH` -- the schema-free always-valid keys.

        This is exactly the ownership ``_build_config`` partitions a raw dict by, so
        "what narrowing keeps" and "what the warning accepts" cannot drift.
        """
        keys = set(config_schema.SCHEMA_KEYS) | set(STRUCTURAL_PASSTHROUGH)
        entry = FIT_TYPE_REGISTRY.get(conf_dict.get('fit_type'))
        if entry is not None and entry.schema is not None:
            keys |= entry.schema.valid_keys()
        refiner_schema = Configuration._refiner_schema(conf_dict)
        if (Configuration._refine_pulls_in(conf_dict) and refiner_schema is not None
                and conf_dict.get('fit_type') != conf_dict.get('refine_method', 'sim')):
            keys |= refiner_schema.valid_keys()
        return keys

    @staticmethod
    def _is_unused_key(k, valid_keys):
        """True when raw config key ``k`` is unused (ignored) for the fit_type whose
        ``valid_keys`` were passed: a string key the method does not read and that is
        not a structural model-path key. A non-string key is a free-parameter tuple
        (e.g. ``('uniform_var', 'p1')``), which is structural and never unused -- the
        ``isinstance(k, str)`` guard also keeps ``re.search`` off a tuple (CFG-CHECK-1).
        """
        if not isinstance(k, str):
            return False
        if k in valid_keys:
            return False
        # A model-path key (e.g. 'parabola.bngl', 'gaussian.target') is structural,
        # not a config knob. The extensions MUST match the model_file grammar in
        # parse.py (``.*?\.(bngl|xml|ant|target)``) -- a missing ``target`` here
        # spuriously warned on every .target model under the broad policy (#401).
        return re.search(r'\.(bngl|xml|ant|target)', k) is None

    @staticmethod
    def check_unused_keys(conf_dict):
        """Warn for each config key the chosen fit_type will ignore.

        A key is unused precisely when it is a non-structural *extra* -- owned by
        neither the global schema, the fit_type's own method schema (including its
        runtime keys), nor the refine->simplex group, and not a structural
        model-path / free-parameter / ``models`` / ``exp_data`` / required key
        (#401, ADR-0014). This one derivation, off :meth:`_valid_config_keys`,
        replaced three hand-maintained per-fit_type ownership encodings -- the
        ``alg_specific`` dict, the model-checking ``used`` whitelist, and the
        warn-only branches of ``MCMCFamilyConfig.postprocess`` -- so they can no
        longer drift from what ``_build_config`` narrows to. Runs on the raw config
        dict before ``_build_config`` (the same dict narrowing partitions), and so
        covers every fit_type uniformly, ``check`` included.
        """
        valid = Configuration._valid_config_keys(conf_dict)
        for k in conf_dict:
            if Configuration._is_unused_key(k, valid):
                # % (k,) (not % k): only string keys reach here, but keep the
                # single-arg tuple form so the message can never spread a value.
                print1('Warning: Configuration key {} is not used in job_type {}, so I am ignoring it'.format(k, conf_dict['fit_type']))
                logger.warning('Ignoring unused key {} for fitting algorithm {}'.format(k, conf_dict['fit_type']))

    @staticmethod
    def _strip_uncheckable_keys(conf_dict):
        """Remove the keys ``job_type = check`` cannot honor so they do not crash
        downstream: ``refine`` and ``bootstrap`` (model checking runs neither), and
        ``wall_time_fit`` (a check is one evaluation of given parameters, not a
        search, so there is no run to budget). The unused-key *warnings* for check now
        come from the unified :meth:`check_unused_keys`; this keeps only the
        crash-prevention deletion the old ``check_unused_keys_model_checking`` also
        did. Mutates and returns ``conf_dict``.
        """
        for k in ('refine', 'bootstrap', 'wall_time_fit'):
            conf_dict.pop(k, None)
        return conf_dict

    @staticmethod
    def _req_user_params(fit_type=None):
        """Configuration keys that the user must specify"""
        if fit_type == 'hmc':
            return {'models', 'population_size'}
        return {'models', 'population_size', 'max_iterations'}

    @staticmethod
    def _absolute(directory):
        """
        Convert relative paths to absolute paths
        """
        home_dir = os.getcwd()
        if os.name == 'nt':  # Windows
            if directory == '':
                return ''
            # Check for both unix-like and windows-like paths starting from root
            if directory[0] == '/' or re.match(r'[A-Z]:', directory):
                return directory
            else:
                return os.path.join(home_dir, directory)
        return '' if directory == '' else directory if directory[0] == '/' else str(Path(home_dir) / directory)

    def _resolve_model_tolerances(self):
        """The per-model CVODE tolerance records, checked and keyed by model file (#586).

        The new-era ``model:`` declaration carries this model's own ``atol:`` / ``rtol:`` /
        ``species_atol:`` (ADR-0116), parsed into ``('model_tolerances', <file>)`` structural
        keys. ``sbml_atol`` and ``sbml_rtol`` remain the fit-wide defaults; a record
        overrides them for the one model it names, field by field, so a job can state one
        model's tolerance without saying anything about the others -- which is the whole of
        what one global key could not do, and the reason a hand-written per-species vector
        had no unambiguous reading until now.

        Everything checkable without the model is checked here, at config load, before any
        model is built:

        * the record names a model this job actually declares;
        * that model is one with a CVODE tolerance to state -- an ``.xml``/``.ant`` model on
          ``sbml_backend = bngsim``, integrated by CVODE rather than by Gillespie. The
          simulations PyBNF writes for a ``.bngl`` model's experiments carry no
          ``atol``/``rtol`` (and the edition-2 model may not carry a simulation of its own,
          #969), the RoadRunner backend has its own integrator settings, and
          ``sbml_integrator = gillespie`` makes every action of every model stochastic
          (``_resolve_method``), where a run carries no tolerances at all -- so accepting
          the record in any of the three would silently do nothing;
        * the values have a legal shape, through the same ``parse_atol_setting`` /
          ``parse_species_atol_setting`` the model constructor uses, so the two cannot
          disagree about what a value means;
        * the backend can carry what was asked for (``tracking``, a per-species vector).

        What is *not* checked here is the one thing that needs the model: whether a
        ``species_atol`` names species this model has. That is checked in the constructor,
        against the species list bngsim will integrate under, and still at config load --
        ``_load_models`` runs before the fit starts.
        """
        records = {key[1]: value for key, value in self.config.items()
                   if isinstance(key, tuple) and key[0] == 'model_tolerances'}
        if not records:
            return {}
        backend = self.config.get('sbml_backend')
        resolved = {}
        if not BNGSIM_HAS_SBML:
            # Ahead of the capability probes below, which would otherwise report a specific
            # missing bngsim API to somebody who has no bngsim at all. This is the same
            # message ``_load_models`` gives that job one step later.
            raise PybnfError(
                f'sbml_backend = bngsim was requested, but {BNGSIM_SBML_ERROR}.')
        declared = self.config.get('models') or ()
        for mf, record in records.items():
            if mf not in declared:
                raise PybnfError(
                    f"Solver tolerances were stated for model '{mf}', which this job does "
                    'not declare. State them on that model\'s own `model:` line.')
            if not re.search(r'\.(xml|ant)$', mf):
                raise PybnfError(
                    f"Model '{mf}' cannot take the `model:` line's solver tolerances "
                    f'({", ".join(sorted(record))}): they are CVODE settings, and only an '
                    'SBML (.xml) or Antimony (.ant) model on sbml_backend = bngsim uses '
                    'them. The simulations PyBNF writes for a BNGL model\'s experiments '
                    'carry no atol/rtol.')
            if backend != 'bngsim':
                raise PybnfError(
                    f"Model '{mf}' states solver tolerances "
                    f'({", ".join(sorted(record))}) on its `model:` line, which is only '
                    f'supported when sbml_backend = bngsim. Current sbml_backend is '
                    f'"{backend}".')
            if self.config.get('sbml_integrator') == 'gillespie':
                # A stochastic run has no CVODE tolerances to set -- BngsimSbmlModel's
                # _resolve_method returns 'ssa' for every action under this integrator, and
                # a stochastic run's kwargs carry neither rtol nor atol. Refused for the
                # same reason a .bngl model and the RoadRunner backend are: a tolerance
                # accepted and then not applied is the failure this surface exists to stop.
                raise PybnfError(
                    f"Model '{mf}' states solver tolerances "
                    f'({", ".join(sorted(record))}) on its `model:` line, but '
                    'sbml_integrator = gillespie runs every action stochastically, and a '
                    'stochastic run has no CVODE tolerances to set.',
                    'Use sbml_integrator = cvode, or drop the tolerance fields.')
            own = {}
            if 'rtol' in record:
                if not np.isfinite(record['rtol']) or record['rtol'] <= 0.:
                    raise PybnfError(
                        f"Model '{mf}': `rtol:` must be a finite positive number; got "
                        f"{record['rtol']}.")
                own['rtol'] = record['rtol']
            if 'atol' in record:
                try:
                    _, atol_mode, _ = parse_atol_setting(record['atol'])
                except ValueError as exc:
                    raise PybnfError(f"Model '{mf}': `atol:` {exc}") from exc
                if atol_mode == 'tracking' and not BNGSIM_HAS_TRACKING_ATOL:
                    raise PybnfError(
                        f"Model '{mf}': `atol: tracking` needs a bngsim whose "
                        'Simulator.run takes a trajectory-following absolute tolerance '
                        '(lanl/bngsim#213, bngsim.TrackingAtol); this build does not have '
                        'one.',
                        'Upgrade bngsim, or state a number (or "auto") instead.')
                own['atol'] = record['atol']
            if 'species_atol' in record:
                try:
                    species_atol = parse_species_atol_setting(record['species_atol'])
                except ValueError as exc:
                    raise PybnfError(f"Model '{mf}': `species_atol:` {exc}") from exc
                if species_atol and not BNGSIM_HAS_PER_SPECIES_ATOL:
                    raise PybnfError(
                        f"Model '{mf}': `species_atol:` needs a bngsim whose Simulator.run "
                        'takes a per-species absolute tolerance (lanl/bngsim#196, '
                        'bngsim.normalize_atol_vector); this build does not have one.',
                        'Upgrade bngsim, or state one `atol:` number for the whole model.')
                own['species_atol'] = species_atol
            resolved[mf] = own
        return resolved

    def _load_models(self):
        """
        Loads models specified in configuration file in a dictionary keyed on
        Model.name
        """
        self._model_files = {}      # model name -> the file it was loaded from

        allowed_sbml_backends = ('roadrunner', 'bngsim')
        if self.config['sbml_backend'] not in allowed_sbml_backends:
            raise PybnfError('Invalid sbml_backend {}. Options are: {}.'.format(self.config['sbml_backend'], ', '.join(allowed_sbml_backends)))
        allowed_bngl_backends = ('auto', 'bionetgen', 'bngsim')
        bngl_backend = self.config.get('bngl_backend', 'auto')
        self.config['bngl_backend'] = bngl_backend
        if bngl_backend not in allowed_bngl_backends:
            raise PybnfError('Invalid bngl_backend {}. Options are: {}.'.format(bngl_backend, ', '.join(allowed_bngl_backends)))

        allowed_stochastic_seed = ('auto', 'auto_honorbngl', 'random', 'random_honorbngl')
        stochastic_seed = self.config.get('stochastic_seed', 'auto')
        self.config['stochastic_seed'] = stochastic_seed
        if stochastic_seed not in allowed_stochastic_seed:
            raise PybnfError('Invalid stochastic_seed {}. Options are: {}.'.format(stochastic_seed, ', '.join(allowed_stochastic_seed)))

        # If needed, choose the default timeout, which depends on what simulators the models use.
        if self.config['wall_time_sim'] is None:
            self.config['wall_time_sim'] = 0
            for mf in self.config['models']:
                if re.search(r'\.bngl$', mf):
                    self.config['wall_time_sim'] = 3600
                    break

        # New-era (edition >= 2) BNGL models bind free parameters by id and carry no
        # ``__FREE`` markers (ADR-0034), so the "no __FREE -> error" guard is legacy-only;
        # the model checker (``fit_type == 'check'``) suppresses it at every edition.
        modern = edition.is_modern(edition.resolve_edition(self.config.get('edition')))

        # Per-model CVODE tolerances stated on the ``model:`` line (#586, ADR-0116),
        # validated once here so a bad one is a config-load error naming the model file.
        per_model_tol = self._resolve_model_tolerances()

        md = {}
        for mf in self.config['models']:
            # Initialize model type based on extension
            try:
                if re.search(r'\.bngl$', mf):
                    # #473: the model-scoped generate_network conf option rides into the
                    # BNGLModel so its edition-2-synthesized generate_network line carries the
                    # cap (max_stoich / max_agg / max_iter). None when unset -> the bare default.
                    model = BNGLModel(mf, suppress_free_param_error=(self.config['fit_type']=='check' or modern),
                                      generate_network_options=self.config.get('generate_network'))
                    model.bng_command = self._absolute(self.config['bng_command'])
                    logger.debug(f'Set model {mf} command to {model.bng_command}')
                elif re.search(r'\.xml$', mf):
                    save_flag = (self.config['delete_old_files'] == 0)
                    if self.config['sbml_backend'] == 'bngsim':
                        if not BNGSIM_HAS_SBML:
                            raise PybnfError(
                                f'sbml_backend = bngsim was requested, but {BNGSIM_SBML_ERROR}.'
                            )
                        strict_ssa = bool(self.config.get('sbml_ssa_strict', 1))
                        # bngsim now enforces wall_time_sim in-process via
                        # SimulationTimeout, so the subprocess wrapper is no
                        # longer needed for either zero or positive timeouts.
                        own = per_model_tol.get(mf, {})
                        model = BngsimSbmlModelNoTimeout(
                            mf,
                            self._absolute(mf),
                            save_files=save_flag,
                            integrator=self.config['sbml_integrator'],
                            strict_ssa=strict_ssa,
                            rtol=own.get('rtol', self.config.get('sbml_rtol')),
                            atol=own.get('atol', self.config.get('sbml_atol')),
                            species_atol=own.get('species_atol'),
                        )
                    elif self.config['wall_time_sim'] == 0:
                        model = SbmlModelNoTimeout(
                            mf,
                            self._absolute(mf),
                            save_files=save_flag,
                            integrator=self.config['sbml_integrator'],
                        )
                    else:
                        model = SbmlModel(
                            mf,
                            self._absolute(mf),
                                save_files=save_flag,
                                integrator=self.config['sbml_integrator'],
                            )
                elif re.search(r'\.ant$', mf):
                    save_flag = (self.config['delete_old_files'] == 0)
                    if not BNGSIM_HAS_ANTIMONY:
                        raise PybnfError(
                            f'Antimony model support was requested, but {BNGSIM_ANTIMONY_ERROR}.'
                        )
                    strict_ssa = bool(self.config.get('sbml_ssa_strict', 1))
                    # bngsim now enforces wall_time_sim in-process via
                    # SimulationTimeout, so the subprocess wrapper is no
                    # longer needed for either zero or positive timeouts.
                    own = per_model_tol.get(mf, {})
                    model = BngsimAntimonyModelNoTimeout(
                        mf,
                        self._absolute(mf),
                        save_files=save_flag,
                        integrator=self.config['sbml_integrator'],
                        strict_ssa=strict_ssa,
                        rtol=own.get('rtol', self.config.get('sbml_rtol')),
                        atol=own.get('atol', self.config.get('sbml_atol')),
                        species_atol=own.get('species_atol'),
                    )
                elif re.search(r'\.target$', mf):
                    from .analytical_model import AnalyticalModel
                    model = AnalyticalModel(mf)
                else:
                    # Should not get here - should be caught in parsing
                    raise ValueError(f'Unrecognized model suffix in {mf}')
            except FileNotFoundError:
                raise PybnfError(f'Model file {mf} was not found.')
            except ModelError as e:
                raise PybnfError(f'In model file {mf}: {e.message}')
            if model.name in md:
                raise PybnfError(f'Multiple models with the name "{model.name}". Please give all your models different names. ')
            md[model.name] = model
            self._data_map[model.name] = self.config[mf]  # List of exp files associated with this model
            self._model_files[model.name] = mf

        self._validate_analytical_data_key()
        self._add_inline_analytical_target(md)
        self._add_inline_expression_target(md)
        self._add_inline_callable_target(md)

        for model in md.values():
            if isinstance(model, BNGLModel) and not model.has_observables:
                print1(f'Warning: Model {model.file_path} has no observables defined. Fitting will not work without observables.')
                logger.warning(f'Model {model.file_path} has no observables defined')

        # The 'smoothing' misuse check (stochastic-method + explicit-seed) is deferred to
        # _check_smoothing_misuse(), called from __init__ AFTER _load_experiments(): an
        # edition-2 model's simulate/parameter_scan is synthesized there from the experiment
        # line (BNGLModel.add_action), so its `stochastic` flag is not yet set at this point
        # (#471). Checking here would false-alarm on every edition-2 ssa/nf fit.

        # Warn once per model when explicit BNGL seeds will be overridden by the
        # current policy. Saves the user from "this fit gives different numbers
        # than I expected and I forgot model.bngl had seed=>42 in it" debugging.
        if self.config['stochastic_seed'] in ('auto', 'random'):
            for m in md.values():
                if isinstance(m, BNGLModel) and m.seeded:
                    print1('Warning: model {} contains an explicit "seed" argument; it will be '
                           'overridden by stochastic_seed={}. Use stochastic_seed={}_honorbngl to '
                           'honor the BNGL seed.'.format(m.name, self.config['stochastic_seed'], self.config['stochastic_seed']))

        if self.config['parallelize_models'] > len(md):
            raise PybnfError('Job contains %i models, so "parallelize_models" should be at most %i' % (len(md), len(md)))

        return md

    def _check_smoothing_misuse(self):
        """Warn/raise on ``smoothing > 1`` used with non-stochastic models or honored BNGL seeds.

        Called from ``__init__`` AFTER ``_load_experiments()`` so it sees the fully-synthesized
        actions: an edition-2 model's ``simulate``/``parameter_scan`` is built there from the
        experiment line (``BNGLModel.add_action``), which is where its ``stochastic`` flag gets
        set (#471). Running this inside ``_load_models`` (before experiments are loaded) would
        flag every edition-2 ``method: ssa``/``nf`` fit as non-stochastic and false-alarm.
        """
        if self.config['smoothing'] <= 1:
            return
        md = self.models
        stochastic = np.any([m.stochastic for m in md.values()])
        if not stochastic:
            print1('Warning: You specified smoothing=%i, but it looks like none of your models use a stochastic '
                   'method. All of your smoothing replicates will come out identical.' % self.config['smoothing'])
        seeded_models = [m for m in md.values() if isinstance(m, BNGLModel) and m.seeded]
        if seeded_models and self.config['stochastic_seed'].endswith('_honorbngl'):
            raise PybnfError(
                'You specified smoothing=%i with stochastic_seed=%s, and one of your simulation '
                'commands contains an explicit "seed" argument. Under the "_honorbngl" policies, '
                'that seed is honored verbatim, which would cause all of your smoothing replicates '
                'to come out the same. Switch to stochastic_seed=auto (default) or stochastic_seed=random '
                'so PyBNF overrides the BNGL seed per replicate.'
                % (self.config['smoothing'], self.config['stochastic_seed'])
            )

    def _refuse_what_bng2pl_cannot_run(self):
        """Refuse a BNGL model that will be simulated with BNG2.pl and has a network-free action
        BNG2.pl cannot run (#999).

        An edition-2 ``method: nf`` experiment writes its data's times as ``sample_times`` (#427),
        or, as a dose-response, a ``parameter_scan`` with no ``n_steps``. bngsim's NFsim runs
        both; BNG2.pl's ``simulate_nf`` refuses both, and has no RuleMonkey (``method: rm``) at
        all (:func:`~pybnf.bngsim_model.grid.bng2pl_network_free_refusals`). Such a model used to
        be accepted, and every one of its simulations then failed, so the run ended with
        "Your simulations are failing to run", or exited 0 with an objective of ``inf`` for
        every parameter set and the cause only in ``FailedSimLogs``.

        Refused here when the configuration itself sends every BNGL model to BNG2.pl, whatever
        the machine (:func:`~pybnf.algorithms.base.bng2pl_by_configuration`:
        ``bngl_backend = bionetgen``, and every model under ``job_type = check``). Where
        ``bngl_backend = auto`` sends a model depends on whether bngsim is installed here, so
        that is refused as the fit sets its models up (``Algorithm._initialize_models``, before
        any network generation): the configuration is not wrong, and it still loads, on a
        machine without bngsim, for a reader that simulates nothing (``from_pybnf`` reloads a
        finished run's configuration to read its parameter scales). Hand-written actions are
        read the same way (a trailing ``;`` or comment, ``simulate_nf``), since BNG2.pl refuses
        them alike."""
        from .algorithms.base import bng2pl_by_configuration, refuse_what_bng2pl_cannot_run
        plan = bng2pl_by_configuration(self.config['fit_type'], self.config['bngl_backend'])
        if plan is None:
            return
        for name, model in self.models.items():
            if isinstance(model, BNGLModel):
                refuse_what_bng2pl_cannot_run(name, list(model.actions) + list(model.protocol),
                                              *plan, experiments=self._experiment_data_keys)

    def _check_best_fit_confirmation(self):
        """Validate the two best-fit confirmation keys, and tell a fit that needs the stage
        but is not getting it (#659).

        Called from ``__init__`` right after ``_check_smoothing_misuse`` and for the same
        reason: an edition-2 model's ``stochastic`` flag is only set once the experiment
        lines have been turned into actions (#471), so a check placed any earlier reads
        every stochastic fit as deterministic.

        Two things get said here. A legacy conf (no ``edition`` line) does not run the
        stage, because the legacy edition's contract is that an unchanged conf keeps
        behaving exactly as it always has, so a legacy fit with a stochastic model is told
        that the objective value it is about to report will be too good and what to set to
        fix that. And a fit that has asked for the stage but has pinned its stochastic
        models to one seed is told that its replicates will all come out the same.
        """
        candidates = self.config.get('best_fit_candidates')
        replicates = self.config.get('best_fit_replicates')
        for key, value in (('best_fit_candidates', candidates), ('best_fit_replicates', replicates)):
            if value is not None and value < 0:
                raise PybnfError('%s must be zero or a positive whole number, not %s'
                                 % (key, value))

        md = self.models
        stochastic = [m for m in md.values() if getattr(m, 'stochastic', False)]
        if not stochastic:
            return

        modern = edition.is_modern(edition.resolve_edition(self.config.get('edition')))
        on = (10 if modern else 0) if replicates is None else replicates
        n_candidates = (10 if modern else 0) if candidates is None else candidates
        if on < 2 or n_candidates < 1:
            if not modern and replicates is None:
                print1(
                    'Warning: at least one of your models is stochastic, so running it twice with '
                    'the same parameter values gives two different objective values. This fit will '
                    'report the single best value it ever saw, which is optimistic, and the '
                    'parameter set that saw it, which is often just the one that got a lucky '
                    'simulation rather than the best one found. Set best_fit_replicates = 10 (and '
                    'best_fit_candidates = 10) to have PyBNF run the top parameter sets again at '
                    'the end of the fit and report the one that is really best.')
            return

        if self.config['stochastic_seed'].endswith('_honorbngl') and \
                all(isinstance(m, BNGLModel) and m.seeded for m in stochastic):
            print1(
                'Warning: you asked for best_fit_replicates=%i, but stochastic_seed=%s honors the '
                'explicit "seed" argument in your simulation commands, so every replicate would '
                'reproduce the same trajectory. PyBNF will skip confirming the best fit. Switch to '
                'stochastic_seed=auto (default) or stochastic_seed=random to enable it.'
                % (on, self.config['stochastic_seed']))

    def _add_inline_analytical_target(self, md):
        """Synthesize the AnalyticalModel for an inline named objective (ADR-0059 item 6).

        The whole off-the-shelf analytical menu is declarable inline in an edition-2 config now --
        no ``.target`` JSON sidecar for any of them::

            objective = gaussian,        mean = 0 0,  variance = 1 1
            objective = rotated_gaussian, mean = 0 0, variances = 2 0.5, angle = 0.5236
            objective = rotated_quartic, mean = 0 0,  angle = 0.5236, coeff = 0.01 1
            objective = banana,          a = 1, b = 100
            objective = multimodal                       # components on separate mode: lines
            mode: weight = 0.5, mean = -4 -4, variance = 0.5 0.5
            mode: weight = 0.5, mean =  4  4, variance = 0.5 0.5

        The parser leaves a structural ``('objective_target', None)`` = ``(name, {field: value})``
        (and, for multimodal, a ``('objective_modes', None)`` list of component dicts); this method
        validates them against the target's field schema, builds the same ``target_def`` dict a
        ``.target`` file would (deriving ``rotated_gaussian``'s covariance from variances + angle),
        and injects an in-memory :class:`AnalyticalModel` into the model dict ``md`` -- so the run
        executes it like any other model and ``DirectPassObjective`` reads its ``score``; no
        experimental data is needed.

        Edition-2 gated. Fields default to the documented values and are **echoed** at run start so
        the geometry is never silently assumed (the #425 discoverability footgun); an unknown name,
        an unknown/duplicate/missing field, or a scalar-vs-vector mismatch errors clearly."""
        spec = self.config.get(('objective_target', None))
        modes_raw = self.config.get(('objective_modes', None))
        if spec is None:
            if modes_raw:
                raise PybnfError(
                    "'mode:' line(s) were given without an inline 'objective = multimodal' target. "
                    "A mode: record declares one mixture component of a multimodal objective.")
            return
        from .analytical_model import (AnalyticalModel, INLINE_TARGET_SCHEMAS,
                                       MULTIMODAL_MODE_SCHEMA, build_rotated_covariance)
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(
            ed, 2, "the inline 'objective = <target>, <field> = <value>' named-target syntax")
        target_name, user_fields = spec
        schema = INLINE_TARGET_SCHEMAS[target_name]   # parser only emits known names
        consts = self._coerce_inline_target_fields(target_name, schema, user_fields,
                                                   where=f"objective '{target_name}'")

        if target_name == 'multimodal':
            if not modes_raw:
                raise PybnfError(
                    "'objective = multimodal' needs at least one mixture component. Add a "
                    "'mode: weight = .., mean = .. .., variance = .. ..' line per mode.")
            consts['modes'] = [self._coerce_inline_target_fields(
                                   'multimodal', MULTIMODAL_MODE_SCHEMA, m, where='a mode: record')
                               for m in modes_raw]
        elif modes_raw:
            raise PybnfError(
                f"'mode:' line(s) are only valid with 'objective = multimodal', not "
                f"'objective = {target_name}'.")

        if target_name == 'rotated_gaussian':
            # Sugar: derive the covariance matrix the model consumes from the conf-friendly
            # principal-variances + angle form (2-D), then drop the friendly fields.
            variances, angle = consts.pop('variances'), consts.pop('angle')
            if len(variances) != 2:
                raise PybnfError(
                    "Inline 'objective = rotated_gaussian' is 2-D (a single angle defines a planar "
                    f"rotation); 'variances' needs exactly 2 values, got {variances}.")
            consts['covariance'] = build_rotated_covariance(variances, angle)

        model = AnalyticalModel(target_def={'type': target_name, **consts}, name=target_name)
        if model.name in md:
            raise PybnfError(
                f'The inline objective target "{model.name}" collides with a declared model '
                f'of the same name. Rename the model file.')
        md[model.name] = model
        self._data_map[model.name] = []   # analytical target: no experimental data
        # _check_actions reads the per-model exp list at self.config[model.file_path];
        # mirror the .target path's empty list (there is no file, so file_path == name).
        self.config[model.file_path] = []
        # Eager bind-by-name validation (ADR-0034): an inline objective line is unambiguously an
        # analytical fit whose declared free parameters ARE the target's coordinates, so validate
        # them here -- a pointed config-load error (the #425 footgun example), not a swallowed
        # failed-simulation at run. (The file ``.target`` path stays lazy: there a param-agnostic
        # ``AnalyticalModel`` may be a throwaway vehicle for an unrelated config feature.) Declared
        # ids come from the config keys -- the same source _load_variables reads, which has not run
        # yet (it follows _load_models).
        declared = sorted(k[1] for k in self.config.keys() if self._is_free_param_key(k))
        if declared:
            model.coordinate_order(declared)   # raises a pointed PybnfError on a bad name set
        print1(f'Objective: analytical {target_name} target ({self._echo_inline_target(consts)}).')
        logger.info(f'Inline analytical objective: {target_name} with {consts}')

    @staticmethod
    def _coerce_inline_target_fields(target_name, schema, user_fields, *, where):
        """Validate the parsed inline fields against a target/mode field ``schema`` and coerce each
        to its declared kind (ADR-0059 item 6 completion).

        ``schema`` maps ``field -> (kind, default)`` (``kind`` ``'scalar'``/``'vector'``, ``default``
        ``None`` = required). Unknown, duplicate (already caught by the parser), or missing-required
        fields, and a scalar-where-vector (or vice-versa) value, all raise a pointed ``PybnfError``
        naming ``where``. A 1-D vector parsed as a bare scalar (``mean = 0``) is wrapped back into a
        one-element list; a scalar field keeps its single number. Returns the coerced ``{field:
        value}`` dict (vectors as ``list``, scalars as ``float``)."""
        unknown = sorted(set(user_fields) - set(schema))
        if unknown:
            raise PybnfError(
                f"Unknown field(s) {unknown} for {where}.",
                f"It takes field(s) {sorted(schema)}; got unexpected {unknown}.")
        coerced = {}
        for field, (kind, default) in schema.items():
            if field not in user_fields:
                if default is None:
                    raise PybnfError(
                        f"{where[0].upper() + where[1:]} is missing the required field '{field}' "
                        f"({kind}). Required fields: "
                        f"{sorted(f for f, (_, d) in schema.items() if d is None)}.")
                coerced[field] = default
                continue
            value = user_fields[field]
            is_list = isinstance(value, list)
            if kind == 'scalar':
                if is_list:
                    raise PybnfError(
                        f"In {where}, field '{field}' takes a single number, got {value}.")
                coerced[field] = float(value)
            else:   # vector: accept a 1-element bare scalar as a 1-D vector
                coerced[field] = [float(x) for x in (value if is_list else [value])]
        return coerced

    @staticmethod
    def _echo_inline_target(consts):
        """A compact, deterministic echo of an inline target's resolved fields for the run-start
        banner (the #425 'never silently assume the geometry' principle). Modes are summarized by
        count; scalars/vectors print as given."""
        parts = []
        for k in sorted(consts):
            if k == 'modes':
                parts.append(f'{len(consts[k])} modes')
            else:
                parts.append(f'{k} = {consts[k]}')
        return ', '.join(parts)

    def _add_inline_expression_target(self, md):
        """Synthesize the :class:`ExpressionModel` for a bring-your-own objective (ADR-0050).

        ``objective = expression`` + ``expression = 0.5*((1 - x1)^2 + 100*(x2 - x1^2)^2)``
        declares the user's closed-form negative log-likelihood directly on the config line,
        with no ``.bngl`` / ``.target`` model file and no ``.exp``. The expression is compiled
        to a numpy callable over the **declared free parameters** (bind-by-name, ADR-0050 §4)
        and the resulting model is injected straight into the model dict ``md`` -- so the run
        executes it like any other model and ``DirectPassObjective`` reads its ``score`` cell
        (the same fileless synthesis / injection / score path as the named-target sibling
        :meth:`_add_inline_analytical_target`).

        **Data binding (ADR-0050 follow-up).** With a ``data = curve.exp`` key the expression is a
        *per-observation* NLL over the parameters and the bound data columns: the data files are
        loaded, their column headers join the parameters in the compile namespace (so the
        expression may reference them), and the synthesized model evaluates the expression per row
        and sums it (:meth:`ExpressionModel.execute`). A column header that collides with a declared
        parameter name is a pointed error (the symbol would be ambiguous). With no ``data`` key the
        expression is the original pure-parameter form.

        Edition-2 gated. Every free symbol must be a declared free parameter (or a bound data
        column); an undeclared symbol (a typo, or a parameter the user forgot to declare) errors
        clearly, naming it. The expression is echoed at run start. No-op unless
        ``objective = expression``."""
        if str(self.config.get('objective', '')).lower() != 'expression':
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(ed, 2, "the 'objective = expression' bring-your-own objective")
        formula = self.config.get('expression')
        if not formula or not str(formula).strip():
            raise PybnfError(
                "objective = expression requires an 'expression' key",
                "You set 'objective = expression' but did not supply the expression itself. Add a "
                "companion line, e.g. 'expression = 0.5*((1 - x1)^2 + 100*(x2 - x1^2)^2)', a "
                "PEtab-math negative log-likelihood over your declared free parameters (ADR-0050).")
        formula = str(formula).strip()
        # The declared free-parameter names -- the same source _load_variables reads (legacy
        # ``(*_var, id)`` tuples + new-era ``('parameter', id)`` records). _load_models runs
        # before _load_variables, so derive the names from the config keys directly rather than
        # from self.variables (not yet built).
        declared = {k[1] for k in self.config.keys() if self._is_free_param_key(k)}
        # Load any bound experimental data and collect its column headers -- the data-binding
        # follow-up. The headers join the parameters in the compile namespace so the expression may
        # reference them; a header that shadows a declared parameter is rejected (ambiguous symbol).
        model_data = self._load_analytical_data(self.config.get('data'))
        data_columns = self._analytical_data_columns(model_data)
        clash = sorted(data_columns & declared)
        if clash:
            raise PybnfError(
                f"Data column(s) {clash} collide with declared free parameter name(s) of the same "
                f"name.",
                "An objective expression binds a symbol to either a free parameter or a data "
                "column, so the two namespaces must be disjoint; rename the parameter or the data "
                "column.")
        from .analytical_model import ExpressionModel
        from .petab.formula import compile_objective_expression
        # Compile + validate now (at config load) so an unparseable expression or an undeclared
        # symbol surfaces immediately with a pointed error -- not mid-run on a dask worker.
        _func, ordered_names = compile_objective_expression(formula, declared,
                                                            data_columns=data_columns)
        referenced_columns = [n for n in ordered_names if n in data_columns]
        if model_data and not referenced_columns:
            print1("Warning: 'data' was bound but the objective expression references no data "
                   "column; the data is unused (the expression is a pure function of the "
                   "parameters).")
        # Fail fast: every bound experiment must carry every column the expression references, so a
        # per-observation evaluation never hits a missing column mid-run on a worker.
        for exp_name, d in (model_data or {}).items():
            missing = [c for c in referenced_columns if c not in d.cols]
            if missing:
                raise PybnfError(
                    f"Experiment '{exp_name}' is missing data column(s) {sorted(missing)} that the "
                    f"objective expression references.",
                    f"Its columns are {sorted(d.cols)}. Every bound experiment must carry every "
                    f"data column the expression references (ADR-0050 data binding).")
        model = ExpressionModel(formula, ordered_names, name='expression',
                                data=model_data, data_columns=referenced_columns)
        if model.name in md:
            raise PybnfError(
                f'The inline objective expression model "{model.name}" collides with a declared '
                f'model of the same name. Rename the model file.')
        md[model.name] = model
        self._data_map[model.name] = []   # bring-your-own analytical target: no suffix-matched data
        # _check_actions reads the per-model exp list at self.config[model.file_path]; mirror the
        # named-target path's empty list (there is no file, so file_path == name).
        self.config[model.file_path] = []
        bound_params = ', '.join(model._param_names) if model._param_names else '(no free parameters)'
        bound = bound_params + (f'; data columns {sorted(data_columns)}' if referenced_columns else '')
        print1(f'Objective: bring-your-own expression NLL = {formula} [binds {bound}].')
        logger.info(f'Inline expression objective: {formula!r} binding {ordered_names}')

    def _add_inline_callable_target(self, md):
        """Synthesize the :class:`CallableModel` for a bring-your-own callable objective (ADR-0050).

        ``objective = callable`` + ``callable = mymodule:negative_log_likelihood`` points at a
        Python entry point computing the user's negative log-likelihood -- the escape hatch for
        densities the inline ``expression`` grammar cannot express (logsumexp mixtures, loops,
        ``scipy.stats``). The entry point is resolved + validated **at config load** (fail fast --
        a missing module / bad attribute / non-callable errors here, not mid-run on a dask worker)
        and the synthesized model is injected straight into the model dict ``md`` -- the same
        fileless synthesis / injection / score path as the sibling
        :meth:`_add_inline_expression_target`, swapping "compile an expression" for "import a
        function".

        Experimental data is optional and bound by the ``data = f1.exp, f2.exp`` key (ADR-0050
        data follow-up): each ``.exp`` file is loaded into a :class:`~pybnf.data.Data` and handed
        to the callable as a name->Data mapping keyed by file stem (``f(params, data)``), one entry
        per experiment -- so multi-experiment data is presented by name, mirroring ``params``. With
        no ``data`` key the callable is invoked ``data=None`` (the pure-analytical case). The
        ``data`` key's objective scoping is enforced once in :meth:`_validate_analytical_data_key`.

        Edition-2 gated. Gradient-free (a general callable is not JAX-traceable), so
        ``job_type = hmc`` rejects the resulting model with a pointed error
        (:meth:`HMCSampler._resolve_analytical_model`). No-op unless ``objective = callable``."""
        if str(self.config.get('objective', '')).lower() != 'callable':
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(ed, 2, "the 'objective = callable' bring-your-own objective")
        entry_point = self.config.get('callable')
        if not entry_point or not str(entry_point).strip():
            raise PybnfError(
                "objective = callable requires a 'callable' key",
                "You set 'objective = callable' but did not supply the entry point itself. Add a "
                "companion line, e.g. 'callable = mymodule:negative_log_likelihood', a "
                "'module:func' (or 'path/to/file.py:func') reference to a Python callable "
                "f(params, data=None) -> float returning your negative log-likelihood (ADR-0050).")
        entry_point = str(entry_point).strip()
        from .analytical_model import CallableModel, resolve_callable_entry_point
        # Resolve + validate now (at config load) so a bad reference surfaces immediately with a
        # pointed error -- not mid-run on a dask worker. (The resolved function is re-imported
        # lazily on the worker; here we only fail-fast on a broken reference.)
        resolve_callable_entry_point(entry_point)
        # Load the bound experimental data (if any) into a name->Data map keyed by file stem -- one
        # entry per experiment, the multi-experiment presentation handed to the callable. Loaded
        # eagerly here (fail fast on a missing/unreadable file) and carried on the model to the
        # workers, NOT routed through self.exp_data: a callable scores its own NLL, so its data is
        # never suffix-matched to a model action (DirectPassObjective ignores exp_data entirely).
        model_data = self._load_analytical_data(self.config.get('data'))
        model = CallableModel(entry_point, name='callable', data=model_data)
        if model.name in md:
            raise PybnfError(
                f'The inline objective callable model "{model.name}" collides with a declared '
                f'model of the same name. Rename the model file.')
        md[model.name] = model
        self._data_map[model.name] = []   # bring-your-own analytical target: no experimental data
        # _check_actions reads the per-model exp list at self.config[model.file_path]; mirror the
        # named-target/expression path's empty list (there is no file, so file_path == name). This
        # also repurposes the 'callable' config slot (which held the entry-point string, already
        # captured on the model) as that empty exp list.
        self.config[model.file_path] = []
        if model_data:
            bound = ', '.join(sorted(model_data))
            print1(f'Objective: bring-your-own callable NLL = {entry_point} '
                   f'[data: {bound}].')
        else:
            print1(f'Objective: bring-your-own callable NLL = {entry_point} '
                   f'(params-only; no data bound).')
        logger.info(f'Inline callable objective: {entry_point!r} '
                    f'with data {sorted(model_data) if model_data else None}')

    def _validate_analytical_data_key(self):
        """The ``data = f.exp, ...`` key binds measurements to a bring-your-own *analytical*
        objective (``expression`` or ``callable``); any other objective binds data through a model /
        experiment, so a stray ``data`` key there is a misconfiguration. Enforce that scoping once,
        with a pointed error, before either synthesis path consumes the key (ADR-0050 data
        follow-up)."""
        data_files = self.config.get('data')
        if not data_files:
            return
        objective = str(self.config.get('objective', '')).lower()
        if objective not in ('expression', 'callable'):
            raise PybnfError(
                "the 'data' key is only valid with 'objective = expression' or "
                "'objective = callable'",
                "You declared 'data = %s' but the objective is %r. A bring-your-own analytical "
                "objective scores its own measurements (ADR-0050); other objectives bind "
                "experimental data through a model / experiment, not the top-level 'data' key."
                % (', '.join(map(str, data_files)), self.config.get('objective')))

    def _load_analytical_data(self, data_files):
        """Load the ``data = f1.exp, ...`` files for a bring-your-own analytical objective
        (``expression`` or ``callable``) into a name->Data map keyed by file stem (ADR-0050 data
        follow-up), or ``None`` when no data is declared.

        Each ``.exp`` file is one experiment; the stem (``curve1.exp`` -> ``curve1``) is its name,
        so the objective indexes its measurements by experiment exactly as it indexes parameters by
        name. Loaded eagerly (a missing/unreadable file is a pointed config-load error, not a
        mid-run worker failure); two files sharing a stem collide with a pointed error (the name
        would be ambiguous). Returns ``None`` (not an empty dict) for the no-data case so the
        ``data=None`` default and the pure-analytical contract are preserved exactly."""
        if not data_files:
            return None
        model_data = {}
        for ef in data_files:
            key = self._file_prefix(ef)
            if key in model_data:
                raise PybnfError(
                    f"Two analytical-objective data files map to the same experiment name '{key}'.",
                    "An analytical objective's data files are keyed by their stem (the name before "
                    "'.exp'), so each must have a distinct stem; rename one of the colliding files.")
            try:
                model_data[key] = Data(file_name=self._absolute(ef))
            except FileNotFoundError:
                raise PybnfError(f"Analytical objective data file '{ef}' was not found.")
        return model_data

    @staticmethod
    def _analytical_data_columns(model_data):
        """The set of data-column headers across all bound experiments (the symbols an
        ``objective = expression`` may reference in addition to the free parameters). Empty when no
        data is bound."""
        if not model_data:
            return set()
        columns = set()
        for d in model_data.values():
            columns.update(d.cols)
        return columns

    def _load_mutants(self):

        if 'mutant' not in self.config:
            return

        for base, name, mutations, exps in self.config['mutant']:
            base = self._file_prefix(base, '(bngl|xml|ant)')
            if base not in self.models:
                raise PybnfError(f'Mutant {name} declared corresponding to model {base}, but that model was not found')
            seen_targets = set()
            for var, _op, _val in mutations:
                if var in seen_targets:
                    raise PybnfError(
                        f"Mutant '{name}' sets target '{var}' more than once",
                        f"Mutant '{name}' lists target '{var}' more than once. Each target may "
                        "appear at most once per mutant; combine or remove the duplicate perturbation.")
                seen_targets.add(var)
            self._refuse_unmatched_targets(f"Mutant '{name}'", self.models[base],
                                           [var for var, _op, _val in mutations])
            mut_objects = [Mutation(var, op, float(val)) for var, op, val in mutations]
            mut_set = MutationSet(mut_objects, name)
            self.models[base].add_mutant(mut_set)
            # Check that the exp files will have simulation outputs -- of this mutant. A file's
            # stem is the output it is scored against, so it is resolved from the model's
            # (action, mutant) pairs: matching the mutant's name inside the stem accepted
            # xbc.exp under mutant b (as x + b + c) and scored it against the unmutated
            # action xbc (#850).
            for ex in exps:
                ename = self._file_prefix(ex, '(exp|con|prop)')
                suffix_choices = [x[1] for x in self.models[base].suffixes]
                if len(suffix_choices) == 0:
                    raise PybnfError(f"Model {base} has no action suffixes, so I can't have mutant model {name} with "
                                     f"data file {ex} based on that model")
                producers = [(suffix, condition) for key, suffix, _action, condition
                             in output_pairs(self.models[base]) if key == ename]
                if len(producers) == 1 and producers[0][1] is mut_set:
                    continue
                if not producers:
                    raise PybnfError(f'Experimental file name {ex} in mutant model {name}. This file name should consist of '
                                     f'the model suffix it corresponds to, followed by the mutant name (e.g. {suffix_choices[0]}{name}.exp)')
                found = '; '.join(
                    f"action '{suffix}' " + ('with no mutant' if condition is None
                                             else f"under mutant '{condition.suffix}'")
                    for suffix, condition in producers)
                raise PybnfError(
                    f"Experimental file {ex} is listed under mutant {name}, but its name '{ename}' is "
                    f"the output of {found}, not of an action under mutant {name}, so it would be "
                    f"scored against that simulation.",
                    hint=f"Name the file for the action it measures followed by the mutant name (e.g. "
                         f"{suffix_choices[0]}{name}.exp), or list it under the model or mutant it "
                         f"belongs to.")
            # Stages these exp files to get loaded along with regular model ones
            self._data_map[base] += exps

    def _load_conditions(self):
        """Map new-era ``condition:`` lines to MutationSets on the base model (ADR-0028).

        A ``condition:`` is a named set of parameter perturbations -- a PyBNF Mutant = a
        PEtab Condition -- i.e. the *perturbation half* of a legacy ``mutant``, with **no
        data binding** (data is introduced only by an experiment's ``data:``, Chunk 3).
        So this reuses ``_load_mutants``' asset (``Mutation`` / ``MutationSet`` /
        ``add_mutant``) but skips the legacy ``: exps`` suffix-matching and ``_data_map``
        staging that couple a mutant to its data.

        Edition-gated (``>= 2``): the parser accepts ``condition:`` regardless, so the
        error is an explanatory ``require_edition`` rather than a parse failure. The base
        model is the single declared model when ``model:`` is omitted, or the named model
        (resolved by filename stem) otherwise; under multiple models a ``model:`` ref is
        required (the multi-model end-to-end path is exercised once the multi-model
        exporter lands -- ADR-0027/0028).
        """
        # Free parameters a condition perturbation *references by value* (a per-condition
        # estimated initial condition, ADR-0076): they bind no model entity of their own, so
        # the new-era typo check (_check_variable_correspondence_modern) treats them as
        # nuisances -- legitimate, condition-wired free parameters, not typos.
        self._condition_free_params = set()
        # `perturbations: none` conditions (#906, ADR-0150), model name -> condition names. Such a
        # condition changes nothing, so it never becomes a mutant (no model copy to simulate):
        # as `preequilibrate:` it contributes no perturbation, and as a measured `condition:` the
        # experiment is read exactly as if `condition:` were omitted (_load_experiments).
        self._unperturbed_conditions = {}
        conditions = [(k[1], v) for k, v in self.config.items()
                      if isinstance(k, tuple) and k[0] == 'condition']
        if not conditions:
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(ed, 2, "the 'condition:' syntax")
        for name, (model_ref, perts) in conditions:
            if model_ref is not None:
                base = self._file_prefix(model_ref, '(bngl|xml|ant|target)')
                if base not in self.models:
                    raise PybnfError(
                        f"Condition '{name}' references model '{model_ref}', but no model "
                        f"with id '{base}' was declared.")
            elif len(self.models) == 1:
                base = next(iter(self.models))
            else:
                raise PybnfError(
                    f"Condition '{name}' does not name a model, but the job declares "
                    f"{len(self.models)} models. Add 'model: <file>' to the condition to "
                    f"say which model it perturbs.")
            if not perts:
                self._unperturbed_conditions.setdefault(base, set()).add(name)
                logger.debug(f"Condition '{name}' on model '{base}' changes nothing "
                             f"(perturbations: none)")
                continue
            seen_targets = set()
            for var, _op, _val in perts:
                if var in seen_targets:
                    raise PybnfError(
                        f"Condition '{name}' sets target '{var}' more than once",
                        f"Condition '{name}' lists target '{var}' more than once in "
                        f"'perturbations:'. Each target may appear at most once per "
                        f"condition; combine or remove the duplicate perturbation.")
                seen_targets.add(var)
            self._refuse_unmatched_targets(f"Condition '{name}'", self.models[base],
                                           [var for var, _op, _val in perts])
            mut_objects = [self._build_condition_mutation(name, var, op, val)
                           for var, op, val in perts]
            self._condition_free_params.update(
                m.value for m in mut_objects if getattr(m, 'is_param_ref', False))
            self.models[base].add_mutant(MutationSet(mut_objects, name))
            logger.debug(f"Condition '{name}' applied to model '{base}' "
                         f"({len(mut_objects)} perturbation(s))")

    def _refuse_unmatched_targets(self, what, model, targets):
        """Refuse a mutant or condition (``what``) with a target that ``model`` has no id for (#838).

        The SBML and Antimony backends used to skip such a target, and BNG2.pl an ``=`` one, so
        the perturbed data were fitted against the unperturbed simulation. A target must be an
        id the backends can set: a parameter of a BNGL model (or a legacy ``__FREE`` token), a
        species or global parameter of an SBML or Antimony model. Ids are case-sensitive.

        Two kinds of target are left to the checks that own them: a BNGL species pattern
        (``A(b)``), which only a pre-equilibration protocol can apply, and any target of a
        model that takes no perturbations at all, which ``add_mutant`` refuses.
        """
        if not hasattr(model, 'mutants'):
            return
        self._perturbed.append((what, model, targets))
        is_bngl = isinstance(model, BNGLModel)
        known = self._bindable_param_ids(model) | set(model.param_names)
        unmatched = [t for t in targets if t not in known and not (is_bngl and '(' in t)]
        if not unmatched:
            return
        kinds = 'parameter' if is_bngl else 'species or global parameter'
        compartments = set() if is_bngl else set(
            self._model_entities(model.file_path).compartment_names)
        by_lower = {}
        for name in sorted(known):
            by_lower.setdefault(name.lower(), []).append(name)
        hints = []
        for target in unmatched:
            if target in compartments:
                hints.append(f"'{target}' is a compartment. PyBNF cannot change a compartment's "
                             f"size in a mutant or condition.")
                continue
            close = difflib.get_close_matches(target.lower(), list(by_lower), n=3, cutoff=0.6)
            names = [repr(name) for key in close for name in by_lower[key]]
            if names:
                hints.append(f"For '{target}', did you mean {' or '.join(names)}? "
                             f"Names are case-sensitive.")
        ids = sorted(known)
        shown = ', '.join(ids[:30]) + (f', and {len(ids) - 30} more' if len(ids) > 30 else '')
        hints.append(f"The {kinds} ids of model '{model.name}' are: {shown or '(none)'}")
        raise PybnfError(
            f"{what} perturbs {', '.join(repr(t) for t in unmatched)}, but model '{model.name}' "
            f"has no {kinds} with that name, so the perturbation would have no effect.",
            hint=hints)

    def _refuse_targets_bng2pl_makes_functions(self):
        """Refuse a mutant or condition on a BNGL parameter that BNG2.pl writes to the network as
        a function. A fit cannot set one on either BNGL backend: it dropped the perturbation (#838).

        That is a parameter whose definition refers to a parameter defined below it, to an
        observable or function, or to another such parameter. A free parameter is not one,
        whatever its definition, since its value replaces the definition before BNG2.pl reads
        the model. A model that is not run as a network has no such limit, since its parameters
        block itself is given the new value.

        A model check, and a pre-equilibration run by BNG2.pl, can set one. They are refused as
        well, so that a job does not depend on the backend or pass a check and then not fit.
        """
        free = {v.name for v in self.variables}
        for what, model, targets in self._perturbed:
            if not (isinstance(model, BNGLModel) and model.generates_network):
                continue
            entities = self._model_entities(model.file_path)
            causes = network_function_parameters(
                {name: '1' if name in free else rhs for name, rhs in entities.parameters.items()},
                entities.observable_names | entities.function_names
                | entities.labelled_function_names)
            for target in targets:
                if target in causes:
                    # The definition to move is the first of a chain (`d 2*c` below `c c0`), which
                    # ends at a name that is not itself made a function. BNG2.pl refuses a cycle.
                    first, seen = target, {target}
                    while causes[first] in causes and causes[first] not in seen:
                        first = causes[first]
                        seen.add(first)
                    raise PybnfError(
                        f"{what} perturbs '{target}', which model '{model.name}' defines as "
                        f"'{entities.parameters[target]}'. That refers to '{causes[target]}', which "
                        f"is not a parameter with a value at that point in the file, so BioNetGen "
                        f"turns '{target}' into a function. A fit cannot set a function, so the "
                        f"perturbation would be dropped.",
                        hint=f"If '{causes[first]}' is a parameter, define it above '{first}' in "
                             f"the model file. Otherwise perturb a parameter that '{target}' is "
                             f"computed from.")

    def _is_unperturbed_condition(self, model, condition_name):
        """Whether ``condition_name`` is a ``perturbations: none`` condition of ``model``
        (#906, ADR-0150)."""
        return condition_name in getattr(self, '_unperturbed_conditions', {}).get(model.name, ())

    @staticmethod
    def _build_condition_mutation(cond_name, var, op, val):
        """Build a :class:`~pybnf.pset.Mutation` for one condition perturbation, routing a
        BNGL **species pattern** target (contains ``(``) to a ``setConcentration`` species
        perturbation and a bare identifier to a ``setParameter`` parameter perturbation (#474).

        A species perturbation keeps its value UNEVALUATED (a number or a param-expression
        string like ``IGF1_cold_conc*(NA*Vecf)``) for inline emission; only ``=`` (an absolute
        setConcentration) is meaningful for a species amount. A parameter perturbation is the
        pre-#474 behaviour: ``op`` in ``= * / + -`` with a float value -- OR, when the value is
        a bare identifier rather than a number, a **parameter reference**: the condition sets
        ``var`` to the current fit value of the named free parameter (a per-condition estimated
        initial condition, PEtab's parameter-valued condition ``targetValue``, ADR-0076),
        resolved from the PSet at apply time (:meth:`~pybnf.pset.Mutation.amount`)."""
        if '(' in var:
            if op != '=':
                raise PybnfError(
                    f"Condition '{cond_name}': species perturbation \"{var}\" {op} {val} uses a "
                    f"relative operator '{op}', but a species amount (setConcentration) supports "
                    "only '=' (an absolute set -- a wash to 0, or a bolus/amount). Use '='.")
            return Mutation(var, op, val, is_species=True)
        try:
            return Mutation(var, op, float(val))
        except (TypeError, ValueError):
            return Mutation(var, op, val, is_param_ref=True)

    def _load_experiments(self):
        """Map new-era ``experiment:`` lines to synthesized actions + exp_data (ADR-0028).

        An ``experiment:`` is a named simulation bound to its measurement files -- a PEtab
        v2 Experiment. The experiment NAME replaces the legacy BNGL Suffix as the
        simulation's identity: it is the synthesized action's suffix AND the ``exp_data``
        key. Unlike the legacy filename->suffix convention, the data<->simulation link is
        *stated* here, so the suffix-match wart in ``_check_actions`` does not apply (a
        new-era model carries no data on its model line, so ``_check_actions`` already
        passed it with an empty mapping, which this method then extends).

        For each experiment this:

        * resolves the base model (the single declared model when ``model:`` is omitted, or
          the named model by filename stem otherwise);
        * reads the ``data:`` files and **stacks replicates** -- multiple files become one
          ``Data`` whose rows are concatenated, NOT averaged (averaging is *smoothing*, a
          different axis; the objective sums over every row, so replicate rows simply
          contribute more measurement terms -- the thing the legacy surface cannot do);
        * infers the simulation type from the data's independent variable (``time`` =>
          time_course; anything else names a swept parameter => parameter_scan) unless
          ``type:`` states it;
        * synthesizes the action with the data's independent-variable points as explicit
          output points (Chunk 3a) -- a ``TimeCourse`` over the data's time grid, or a
          ``ParamScan`` over the data's dose grid (ADR-0046) -- so the simulation lands on
          exactly the data and the objective's by-indvar match always succeeds, with no
          hand-tuned uniform grid;
        * attaches the action to the model and registers the stacked ``Data`` under the
          experiment's data key (the experiment name, or name+condition when a condition
          is applied -- the conditioned simulation output's suffix) in ``self.exp_data``
          and ``self.mapping``.

        Edition-gated (``>= 2``): the parser accepts ``experiment:`` regardless, so the
        error is an explanatory ``require_edition`` rather than a parse failure.

        A **parameter_scan** (dose-response) experiment runs each dose to steady state by
        default (no ``t_end:``), mapping to PEtab ``time=inf`` (ADR-0046); an optional
        ``t_end:`` fixes a finite endpoint. ``.con``/``.prop`` (BPSL) files in an
        experiment's ``data:`` are split off by :meth:`_partition_experiment_data` and loaded
        as constraints bound to the experiment's simulation (:meth:`_load_experiment_constraints`);
        they are PyBNF-native, so the PEtab exporter refuses an experiment carrying them.
        """
        # Parameter ids referenced only as a row-varying per-measurement noise token (the
        # ADR-0045 binding table) -- recognized as used by the free-parameter orphan check
        # (_check_variable_correspondence_modern), like the measurement-layer nuisances. Always
        # defined (even with no experiments) so the check can union it unconditionally.
        self._per_measurement_free_params = set()
        # experiment name -> (base model, data_key) for the new-era per-experiment
        # normalization override (`normalization <experiment>.<observable> = <type>`,
        # ADR-0053): users author by experiment NAME, but the exp_data/sim suffix is the
        # data_key (name, or name+condition for a conditioned experiment), so
        # _postprocess_normalization resolves the qualifier through this map. Always
        # defined (even with no experiments) so the resolver can read it unconditionally.
        self._experiment_data_keys = {}
        # experiment name -> the condition it is measured under ('' for none, and for a
        # pre-equilibration, whose conditions are applied inline to the model as written), so
        # the output-key check can tell an experiment's own pair from one it never asked for.
        self._experiment_conditions = {}
        experiments = [(k[1], v) for k, v in self.config.items()
                       if isinstance(k, tuple) and k[0] == 'experiment']
        if not experiments:
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(ed, 2, "the 'experiment:' syntax")

        # The model defines the model and the conf defines the protocol (#969, ADR-0152): a BNGL
        # model that experiment: lines simulate may carry, in its actions, only the network
        # definition (generate_network, setOption). Checked before any experiment is synthesized
        # onto it, against what the scan read from the file -- not model.actions, which a legacy
        # time_course key may already have extended. A model no experiment simulates (one bound
        # the legacy way, model = X : Y.exp) keeps its actions: they are its protocol. A model
        # bound both ways is refused, and told why its simulate lines are not leftovers.
        for base in dict.fromkeys(self._resolve_experiment_model(name, fields.get('model'))
                                  for name, fields in experiments):
            model = self.models[base]
            if not isinstance(model, BNGLModel):
                continue
            legacy = self._data_map.get(base)
            model.require_no_protocol_actions(note=(
                f"This model also binds data the legacy way ({', '.join(legacy)} on its "
                "'model =' line), which only its own actions simulate: bind that data with "
                "'experiment:' lines too, or simulate this model with no 'experiment:' line."
                if legacy else None))

        # Conditions a pre-equilibration experiment CONSUMES (applies inline as setParameter,
        # ADR-0052): base model -> set of condition suffixes. Removed from each model's mutant
        # list after the loop so they do not also run as redundant separate simulations.
        consumed_conditions = {}
        # Conditions used the ordinary way (a regular conditioned experiment's mutant suffix),
        # so a consumed one cannot also be a live mutant: base -> set of condition suffixes.
        regular_conditions = {}

        for name, fields in experiments:
            base = self._resolve_experiment_model(name, fields.get('model'))
            model = self.models[base]
            if self._is_unperturbed_condition(model, fields.get('condition')):
                # A measured `condition:` naming a `perturbations: none` condition (#906,
                # ADR-0150) is the experiment with `condition:` omitted, read that way here so it
                # takes the omitted path on every backend: the base run, the bare data key, no
                # mutant. (A mutant copy of the model is not the same run on bngsim, where it is
                # cloned after the base run and inherits its inline setParameters, #869.)
                fields = {**fields, 'condition': None}
            exp_files, constraint_files = self._partition_experiment_data(name, fields['data'])
            preequilibrate = fields.get('preequilibrate')
            if preequilibrate is None and fields.get('equil_t_end') is not None:
                raise PybnfError(
                    f"Experiment '{name}' sets 'equil_t_end: {fields['equil_t_end']}' without 'preequilibrate:'",
                    f"Experiment '{name}' sets 'equil_t_end: {fields['equil_t_end']}', which sets "
                    "the fixed duration of a pre-equilibration phase, but has no 'preequilibrate:' "
                    "condition, so no equilibration would be run.",
                    "Add 'preequilibrate: <condition>' (use a 'perturbations: none' condition to "
                    "equilibrate the unperturbed model), or remove 'equil_t_end:'.")
            data_key = self._resolve_experiment_data_key(
                name, model, base, fields.get('condition'), preequilibrate)
            self._experiment_data_keys[name] = (base, data_key)
            self._experiment_conditions[name] = (
                fields.get('condition') or '' if preequilibrate is None else '')
            method = fields.get('method', 'ode')
            if preequilibrate is None and fields.get('condition') is not None:
                regular_conditions.setdefault(base, set()).add(fields['condition'])

            if exp_files:
                # The common case: quantitative .exp data drives the simulation grid (and the
                # objective). A constraint, if any, rides the same simulation (below).
                stacked, replicate_lengths = self._load_experiment_data(name, exp_files)
                if fields.get('measurement_params'):
                    self._attach_measurement_params(
                        name, stacked, fields['measurement_params'], replicate_lengths)
                action_type = self._infer_experiment_type(name, stacked, fields.get('type'))
                points = sorted({float(x) for x in stacked[stacked.indvar]})
                if (fields.get('t_start') is not None and float(fields['t_start']) != 0.0
                        and not self._time_error_active()):
                    # A grid read from the data starts the run at t = 0, whatever t_start
                    # says, so the field was dropped without a word and every fit type
                    # scored the model run from 0 -- a different model when the author meant
                    # it to start late. Only a time_error grid and a constraint-only
                    # experiment, which have no data grid, read it.
                    raise PybnfError(
                        f"Experiment '{name}' sets t_start: {fields['t_start']}, which an "
                        "experiment with .exp data does not use: its simulation starts at "
                        "t = 0 and outputs at the data's own times.",
                        f"Experiment '{name}' sets t_start: {fields['t_start']}, which an "
                        "experiment with .exp data does not use: its simulation starts at "
                        "t = 0 and outputs at the data's own times, so the line was being "
                        "dropped. Remove t_start: from the experiment line, or, to start the "
                        "model at a later time, put the simulate() with its t_start in the "
                        "model's actions block and map the data to it.")
                if self._time_error_active():
                    # A time_error (marginalized) fit integrates the likelihood over the latent
                    # measurement time, which is only defined for a time course sampled densely
                    # over the support (ADR-0112, #587). Pre-equilibration, steady-state, and
                    # parameter-scan experiments carry no such time axis to marginalize, so they
                    # are refused rather than silently integrated over the wrong grid.
                    if preequilibrate is not None or action_type != 'time_course':
                        raise PybnfError(
                            f"Experiment '{name}': a time_error fit supports only a plain "
                            "time-course experiment.",
                            "The latent measurement time is marginalized over a dense time grid, "
                            "which a preequilibrate:, steady_state, or parameter_scan experiment "
                            "does not provide.")
                    action = self._time_error_timecourse(name, method, fields)
                    self._attach_nf_options(action, fields, method)
                elif preequilibrate is not None:
                    # New-era pre-equilibration (ADR-0052, #440): equilibrate UNDER the named
                    # condition (unmeasured, to steady state), perturb to the measurement
                    # condition, then measure -- one simulation, two phases, state carried over.
                    # The measured phase is a time course OR (#474) a parameter_scan (a
                    # preincubate->wash->dose-scan protocol); the scan sweeps the data's
                    # independent-variable column (stacked.indvar).
                    action = self._build_preequilibration_action(
                        name, model, base, method, points, action_type, fields,
                        consumed_conditions, indvar=stacked.indvar)
                elif action_type == 'steady_state':
                    # Steady-state measurement (ADR-0086, #521): the data's only time is
                    # ``inf``, so there is no output grid -- the run relaxes to equilibrium
                    # (BNGL ``steady_state=>1`` / bngsim's early-stop on ||dx/dt|| / the
                    # RoadRunner steady-state solve) and the objective scores that final
                    # state. ``t_end:`` bounds the relaxation (default 1e6); it is a
                    # max-time bound here, not a readout time.
                    action = self._steady_state_action(name, method, fields)
                elif action_type == 'time_course':
                    action = TimeCourse({'suffix': name, 'method': method},
                                        explicit_points=self._with_design_grid(points))
                    self._attach_nf_options(action, fields, method)
                else:
                    # parameter_scan / dose-response (ADR-0046): the data's independent-variable
                    # column (col 0) is the swept parameter -- its values are the doses, fed to the
                    # scan as explicit_points (par_scan_vals). A `t_end:` field fixes the endpoint
                    # (a finite PEtab measurement time); with none the scan runs each dose to
                    # STEADY STATE (the new-era default, mapping to PEtab time=inf). steady_state=1
                    # requests bngsim's KINSOL solve with the parity fallback (ss_method=>"newton",
                    # not user-exposed); that execution and its warn-and-score-last-value policy on
                    # non-convergence already live in bngsim_model -- the only new wire is requesting it.
                    scan = {'suffix': name, 'method': method, 'param': stacked.indvar}
                    t_end = fields.get('t_end')
                    if t_end is not None:
                        scan['time'] = self._time_after_start(name, 't_end', t_end)
                    else:
                        scan['steady_state'] = 1
                    action = ParamScan(scan, explicit_points=points)
                    self._attach_nf_options(action, fields, method)
                model.add_action(action)
                self.exp_data.setdefault(base, {})[data_key] = stacked
                self.mapping.setdefault(base, set()).add(data_key)
                logger.debug(f"Experiment '{name}' ({action_type}) on model '{base}': "
                             f"{len(points)} point(s), data key '{data_key}', "
                             f"{len(exp_files)} replicate file(s)")
            else:
                # Constraint-only experiment (data: is .con/.prop only -- ADR-0028 addendum).
                # There is no measurement grid to derive, so the experiment carries its own
                # timing on the experiment line (`t_end:` + optional `n_steps:`) -- the new-era
                # home for the simulation the legacy model kept in its `begin actions` block.
                # A uniform-grid TimeCourse is synthesized and run; no exp_data/mapping entry is
                # registered (there is no quantitative data to score), but the action still runs
                # (the engine simulates every model action), producing the output the
                # constraints below read.
                if preequilibrate is not None:
                    raise PybnfError(
                        f"Experiment '{name}' uses pre-equilibration (preequilibrate:) but has "
                        "no .exp measurement data. Pre-equilibration measures a time course over "
                        "the data grid after equilibrating; give it an .exp file (ADR-0052).")
                if fields.get('measurement_params'):
                    raise PybnfError(
                        f"Experiment '{name}' has a measurement_params file but no .exp data",
                        f"Experiment '{name}' has a measurement_params file but no .exp "
                        f"measurement data. The file gives values for the data points of an .exp "
                        f"file, so none of them would be used (#958). Remove "
                        f"'measurement_params:', or add the .exp file it belongs to.")
                action = self._constraint_only_action(name, method, fields)
                model.add_action(action)
                logger.debug(f"Experiment '{name}' (constraint-only time_course) on model "
                             f"'{base}': t_end={action.time}, n_steps={action.stepnumber}, "
                             f"data key '{data_key}', {len(constraint_files)} constraint file(s)")


            # BPSL constraints (.con/.prop) ride along with this experiment's simulation
            # (ADR-0028 addendum): each binds to the experiment's own simulation output
            # (base_model = the experiment's model, base_suffix = its data_key), so a bare
            # observable in the constraint resolves to this experiment's sim columns --
            # inheriting the experiment's condition and model -- and the objective adds the
            # penalty alongside the .exp terms. They are PyBNF-native (no PEtab v2 shape), so
            # the exporter refuses an experiment carrying them.
            for cf in constraint_files:
                self._load_experiment_constraints(name, base, data_key, cf)

        # Remove the conditions that pre-equilibration experiments consumed (applied inline as
        # setParameter, ADR-0052) from each model's mutant list, so they do not also run as
        # redundant separate simulations. A condition cannot be both consumed and a live mutant:
        # if one is also used as a regular conditioned experiment's measurement condition, that
        # is ambiguous -- raise.
        for base, conds in consumed_conditions.items():
            clash = conds & regular_conditions.get(base, set())
            if clash:
                raise PybnfError(
                    f"Condition(s) {sorted(clash)} are used both for pre-equilibration "
                    "(applied inline as setParameter) and as a regular experiment's "
                    "'condition:' (a separate mutant simulation) on the same model. A "
                    "condition cannot be both; use distinct conditions (ADR-0052).")
            model = self.models[base]
            model.mutants = [m for m in model.mutants if m.suffix not in conds]

    def _check_output_keys_unique(self):
        """Refuse a model that registers one output suffix twice
        (:func:`pybnf.output_keys.refuse_duplicate_action_suffixes`), or two of whose simulations
        produce one output key a consumer reads
        (:func:`pybnf.output_keys.refuse_ambiguous_output_keys`, #850, #833).

        An output is named by its action suffix (an edition-2 experiment's name) followed by
        its condition's (an edition-2 ``condition:`` or an edition-1 mutant), so a wildtype
        experiment ``data`` and an experiment ``dat`` run under a condition ``a`` both produce
        ``data``. The simulation dict and the loaded data then keep one of the two, and every
        consumer that reads a key back -- the gradient's routing, the per-condition sensitivity
        request, multiple shooting, recorded trajectories -- can attribute it to either.

        Edition 1 runs every pair and ``am`` records every key, so every collision is refused.
        Edition 2 runs a pair only when its key is read (:meth:`_compute_emit_suffixes`), so a
        collision is refused only on a key :meth:`_consumed_output_keys` lists."""
        ed = edition.resolve_edition(self.config.get('edition'))
        declared = getattr(self, '_experiment_conditions', {})
        # BNG2.pl stores a suffix-less action's output in its own file, never under a suffix.
        bng2pl = self.config.get('bngl_backend') == 'bionetgen'
        for base, model in self.models.items():
            refuse_duplicate_action_suffixes(model, edition=ed)
            consumed = self._consumed_output_keys(base, model) if ed >= 2 else None
            refuse_ambiguous_output_keys(
                model, edition=ed, consumed=consumed, bng2pl=bng2pl,
                declared={name: cond for name, cond in declared.items()
                          if self._experiment_data_keys[name][0] == base})

    def _consumed_output_keys(self, base, model):
        """Every output key of ``model`` something reads: the scored data, every experiment's own
        output (a constraint-only one too), each constraint's home and cross-references, every
        postprocessing target loaded so far, and every key of an action no experiment
        synthesized (a legacy ``time_course`` / ``param_scan`` key, or a model bound the legacy
        way), which runs under every condition unpruned and ``am`` records. This is the emit
        set of :meth:`_compute_emit_suffixes` widened to those actions: a key outside it is one
        no pair is run for (#484), so two pairs that spell it overwrite nothing anyone reads."""
        consumed = set(self.exp_data.get(base, {}))
        experiment_names = set()
        for name, (model_name, data_key) in self._experiment_data_keys.items():
            if model_name == base:
                experiment_names.add(name)
                consumed.add(data_key)
        consumed |= self._constraint_read_suffixes(base, set(model.get_suffixes()))
        consumed |= {suffix for (model_name, suffix) in getattr(self, 'postprocessing', {}) or {}
                     if model_name == base}
        conditions = simulation_conditions(model)
        for entry in getattr(model, 'suffixes', None) or []:
            suffix = entry if isinstance(entry, str) else entry[1]
            if suffix not in experiment_names:
                consumed |= {suffix + (c.suffix if c is not None else '') for c in conditions}
        return consumed

    @staticmethod
    def _times_text(rows):
        """The times of an output's rows, for a message: all of them, or the first and last few
        of a long grid."""
        shown = ['%g' % t for t in rows]
        return ', '.join(shown if len(shown) <= 12 else shown[:5] + ['...'] + shown[-5:])

    def _refuse_bad_action_tolerances(self):
        """Refuse an ``atol=>`` or ``rtol=>`` on a BNGL action that is not a finite number of at
        least 0 (#1038).

        Every path that integrates the action reads the value as
        :func:`~pybnf.bngsim_model.expressions.action_tolerance` does, and refuses there too,
        but only once a simulation runs; on BNG2.pl the value goes to run_network, which fails
        every simulation instead. Read here, from the model's own action and protocol lines,
        it stops the configuration before anything runs, whichever backend it is for.
        """
        from .bngsim_model.expressions import TOLERANCE_KEYS, action_tolerance
        from .bngsim_model.parsing import _collapse_action_line_continuations, _parse_action_dict
        for model in self.models.values():
            if not isinstance(model, BNGLModel):
                continue
            lines = list(getattr(model, 'actions', None) or []) + \
                list(getattr(model, 'protocol', None) or [])
            for raw in lines:
                line = re.sub(r'#.*$', '', _collapse_action_line_continuations(str(raw))).strip()
                match = re.match(r'(\w+)\s*\(\s*\{', line)
                if match is None:
                    continue
                name = match.group(1)
                if not (name.startswith('simulate') or name in ('parameter_scan', 'bifurcate')):
                    continue
                params = _parse_action_dict(line.rstrip(';').strip(), name) or {}
                for key in TOLERANCE_KEYS:
                    if key in params:
                        action_tolerance(params[key], key,
                                         'Model %s: the action %s' % (model.name, line))

    def _refuse_data_without_rows(self):
        """Refuse a datum at a time that the output it is scored against has no row at (#872
        review).

        ``execute`` keeps one output per suffix: the last action that writes it
        (:func:`~pybnf.bngsim_model.grid.kept_outputs`). When that is a ``simulate`` whose grid
        is its ``sample_times``, it writes the rows
        :func:`~pybnf.bngsim_model.grid.sample_time_rows` lists, on BNG2.pl and on the bngsim
        bridge alike: from ``t_start``, and no later than ``t_end``; one with a step count writes
        ``t_start`` and its equal steps to ``t_end``. A ``simulate`` with ``continue=>1`` appends
        its rows to the output of the run before it on the suffix, so a chain of them writes the
        union of their rows. When those are known as the configuration
        loads (:func:`~pybnf.bngsim_model.grid.kept_output_rows`), every time of the data
        scored against the output must be one of them, matched as the objective matches it
        (:func:`~pybnf.objective.matching_row`: equal to within numpy's relative tolerance, so
        a datum a step grid or a printed file hits to within rounding is matched). Otherwise
        every evaluation raises, every job is scored as a failed simulation, and the fit ends
        "Fitting complete" at an objective of inf.
        Nothing is refused with ``ind_var_rounding = 1``, where the objective takes the nearest
        row, or with ``time_error``, which integrates over a dense grid the data need not be on;
        a datum at ``t = inf`` (a steady state) is scored against the last row. Data are matched
        to an output by key, its condition included
        (:func:`~pybnf.output_keys.output_pairs`). Not judged: a kept output that is a scan, or
        whose rows are known only when it runs (a chain among them, when a run in it starts on a
        clock not known before; see ``kept_outputs``); nor an output a ``postprocess``
        script is applied to, which may rewrite its times (docs/advanced.rst) -- every output key
        the script names, and, for an action suffix it names, that action's outputs under every
        condition too."""
        from .bngsim_model.grid import kept_outputs
        from .objective import matching_row
        from .output_keys import output_pairs
        if self.config.get('ind_var_rounding', 0) or self._time_error_active():
            return
        postprocessed = {suffix for spec in (self.config.get('postprocess') or [])
                         for suffix in list(spec)[1:]}
        # BNG2.pl stores a suffix-less action's output in its own file, never under a suffix.
        bng2pl = self.config.get('bngl_backend') == 'bionetgen'
        for model in self.models.values():
            data = self.exp_data.get(model.name) or {}
            if not isinstance(model, BNGLModel) or not data:
                continue
            kept = kept_outputs(model.actions, bng2pl)
            grids = [(suffix, rows) for suffix, (kind, _params, rows, _chained) in kept.items()
                     if kind == 'simulate' and rows is not None]
            for key, suffix, rows, _condition in output_pairs(model, grids):
                exp = data.get(key)
                if key in postprocessed or suffix in postprocessed:
                    continue
                if exp is None or min(exp.cols, key=exp.cols.get) != 'time':
                    continue
                times = np.unique(exp.data[:, exp.cols['time']])
                missing = [t for t in times if np.isfinite(t)
                           and matching_row(rows, t) is None]
                if not missing:
                    continue
                # Full precision: '%g' printed every time from t = 1e6 on as '1e+06'.
                listed = ', '.join('%.15g' % t for t in missing)
                kept_by = ('It is the last action that writes "%s", so its output is the one '
                           'kept.' % suffix)
                if kept[suffix][3]:
                    kept_by = ('It is the last action that writes "%s", and continues the runs '
                               'before it on that suffix (continue=>1), which append their rows '
                               'into the one output kept: those are the rows of all of them.'
                               % suffix)
                raise PybnfError(
                    'Model %s, simulate action with suffix "%s": the data for "%s" has t = %s, '
                    'where the action writes no row' % (model.name, suffix, key, listed),
                    'Model %s, simulate action with suffix "%s" writes rows at t = %s, on BNG2.pl '
                    'and on the bngsim bridge alike: the run starts at t_start and writes that '
                    'row, then those of its step count, or of its sample_times after t_start and '
                    'before the end and then the end (its t_end when it gives one, else its last '
                    'sample time). %s The data for "%s" has t = %s, which no simulation, on '
                    'either backend, has a row to score against, so every evaluation would fail. '
                    'Give the action an output time there (in its sample_times or its step count, '
                    'and with its t_end past it), or remove the data.'
                    % (model.name, suffix, self._times_text(rows), kept_by, key, listed))

    def _model_indvar_ranges(self, model, bng2pl):
        """Return ``[(action_suffix, (indvar, lo, hi, monotonic_dir))]`` for actions of
        ``model`` whose simulated independent-variable range is known at configuration load.

        ``monotonic_dir`` is ``+1`` for non-decreasing (with at least one increase), ``-1``
        for non-increasing (with at least one decrease), and ``0`` for non-monotonic or
        constant sequences.
        """
        from .bngsim_model.grid import _number, kept_outputs

        def _seq_dir(vals):
            if len(vals) < 2:
                return 0
            if vals == sorted(vals) and vals[0] < vals[-1]:
                return 1
            if vals == sorted(vals, reverse=True) and vals[0] > vals[-1]:
                return -1
            return 0

        ranges = []
        if isinstance(model, BNGLModel):
            kept = kept_outputs(model.actions, bng2pl)
            for suffix, (kind, params, rows, _chained) in kept.items():
                if kind == 'simulate' and rows is not None and len(rows) > 0:
                    ranges.append((suffix, ('time', float(min(rows)), float(max(rows)), 1)))
                elif kind in ('parameter_scan', 'bifurcate') and 'parameter' in params:
                    indvar = params['parameter']
                    if 'par_scan_vals' in params and isinstance(params['par_scan_vals'], list):
                        vals = [_number(v) for v in params['par_scan_vals']]
                        if vals and None not in vals and all(np.isfinite(v) for v in vals):
                            ranges.append((suffix, (indvar, float(min(vals)), float(max(vals)),
                                                    _seq_dir(vals))))
                    elif 'par_min' in params and 'par_max' in params:
                        lo = _number(params['par_min'])
                        hi = _number(params['par_max'])
                        if lo is not None and hi is not None and np.isfinite(lo) and np.isfinite(hi):
                            mdir = 1 if lo < hi else (-1 if lo > hi else 0)
                            ranges.append((suffix, (indvar, float(min(lo, hi)), float(max(lo, hi)), mdir)))
        else:
            # SBML / Antimony models store Action objects (TimeCourse / ParamScan); last per suffix wins.
            # When a ParamScan scans a species initial concentration, both RoadRunner and bngsim
            # name the independent-variable column ``<species>_0`` while keeping ``<species>`` as
            # the output observable column.
            species_names = set(getattr(model, 'species_names', None) or ())
            per_suffix = {}
            for act in getattr(model, 'actions', None) or ():
                if isinstance(act, TimeCourse) and not act.steady_state:
                    if act.explicit_points is not None and len(act.explicit_points) > 0:
                        lo, hi = float(act.explicit_points[0]), float(act.explicit_points[-1])
                    else:
                        lo, hi = float(act.t_start), float(act.time)
                    if np.isfinite(lo) and np.isfinite(hi):
                        per_suffix[act.suffix] = ('time', lo, hi, 1 if lo < hi else 0)
                elif isinstance(act, ParamScan) and act.param:
                    indvar = f'{act.param}_0' if act.param in species_names else act.param
                    if act.explicit_points is not None and len(act.explicit_points) > 0:
                        pts = [float(p) for p in act.explicit_points]
                        if all(np.isfinite(p) for p in pts):
                            per_suffix[act.suffix] = (indvar, min(pts), max(pts), _seq_dir(pts))
                    elif act.min is not None and act.max is not None:
                        lo, hi = float(act.min), float(act.max)
                        if np.isfinite(lo) and np.isfinite(hi):
                            mdir = 1 if lo < hi else (-1 if lo > hi else 0)
                            per_suffix[act.suffix] = (indvar, min(lo, hi), max(lo, hi), mdir)
            ranges = list(per_suffix.items())
        return ranges

    def _refuse_constraints_outside_time_range(self):
        """Refuse any constraint that names an independent-variable value (e.g. ``at time=8``,
        ``between 0, 8``, ``A at 2 < B at 8``) outside the simulated range when that range is
        known at load time (#1048).

        Without this check, ``_penalty_intervals`` finds no crossing, returns ``[]``, and the
        constraint silently scores 0 and is reported as satisfied. Covers BNGL (edition 1 and
        edition 2), SBML, and Antimony models, including conditioned experiments and dotted
        cross-suffix references. Actions whose range is not known at load (parameter-valued
        ``t_end``, ``steady_state``, ``stop_if``, or postprocessed outputs) are checked at
        scoring time instead by :meth:`pybnf.constraint.Constraint._check_indvar_in_range`.
        """
        if not self.constraints:
            return
        postprocessed = {suffix for spec in (self.config.get('postprocess') or [])
                         for suffix in list(spec)[1:]}
        bng2pl = self.config.get('bngl_backend') == 'bionetgen'

        # Map (model_name, output_key) -> (indvar, lo, hi, monotonic_dir)
        ranges_by_key = {}
        models_by_key = {}
        for model in self.models.values():
            action_ranges = self._model_indvar_ranges(model, bng2pl)
            if not action_ranges:
                continue
            for key, suffix, spec, _condition in output_pairs(model, action_ranges):
                if key in postprocessed or suffix in postprocessed:
                    continue
                ranges_by_key[(model.name, key)] = spec
                models_by_key.setdefault(key, []).append(model.name)

        def resolve_target(cs, var_name):
            if var_name is None:
                return cs.base_model, cs.base_suffix, None
            if '.' not in var_name:
                return cs.base_model, cs.base_suffix, var_name
            parts = var_name.split('.')
            if len(parts) != 2:
                return None
            target_suffix, col_name = parts
            owners = models_by_key.get(target_suffix, [])
            if len(owners) != 1:
                return None
            return owners[0], target_suffix, col_name

        def check_condition(con, cs, var_name, val):
            target = resolve_target(cs, var_name)
            if target is None:
                return None
            model_name, key, col_name = target
            spec = ranges_by_key.get((model_name, key))
            if spec is None:
                return None
            indvar, lo, hi, monotonic_dir = spec
            if col_name is not None and col_name != indvar:
                return None
            if (val < lo and not np.isclose(lo, val, atol=0.)) or (val > hi and not np.isclose(hi, val, atol=0.)):
                label = con.source_line or f'{con.quant1}<{con.quant2}'
                if indvar == 'time':
                    range_note = f'[{lo:g}, {hi:g}] (t_end={hi:g})'
                    fix_hint = f'Extend t_end (or t_start) to cover {val:g}, or adjust the constraint.'
                else:
                    range_note = f'[{lo:g}, {hi:g}]'
                    fix_hint = f'Extend the scan range for {indvar} to cover {val:g}, or adjust the constraint.'
                raise PybnfError(
                    f"Constraint '{label}' checks {indvar}={val:g} on experiment/suffix '{key}', "
                    f"which is outside the simulated range {range_note}.",
                    f"Constraint '{label}' references {indvar}={val:g} on model '{model_name}', "
                    f"suffix '{key}', whose simulation covers {range_note}. "
                    f"A constraint at a {indvar} the simulation never reaches cannot be checked. "
                    f"{fix_hint}")
            return model_name, key, indvar, monotonic_dir

        for cs in self.constraints:
            for con in cs.constraints:
                if isinstance(con, AtConstraint):
                    check_condition(con, cs, con.atvar, con.atval)
                elif isinstance(con, SplitAtConstraint):
                    check_condition(con, cs, con.atvar1, con.atval1)
                    check_condition(con, cs, con.atvar2, con.atval2)
                elif isinstance(con, BetweenConstraint):
                    s_info = check_condition(con, cs, con.startvar, con.startval)
                    e_info = check_condition(con, cs, con.endvar, con.endval)
                    if s_info is not None and e_info is not None and s_info[:3] == e_info[:3]:
                        mdir = s_info[3]
                        label = con.source_line or f'{con.quant1}<{con.quant2}'
                        indvar = s_info[2]
                        if mdir > 0 and con.endval <= con.startval:
                            raise PybnfError(
                                f"Constraint '{label}' has between {indvar}={con.startval:g}, "
                                f"{indvar}={con.endval:g}: the end {indvar} must be greater than "
                                f"the start {indvar}.",
                                f"Constraint '{label}' on model '{s_info[0]}', suffix '{s_info[1]}' "
                                f"specifies a 'between' window from {indvar}={con.startval:g} to "
                                f"{indvar}={con.endval:g}. Because {indvar} is non-decreasing, "
                                f"{indvar}={con.endval:g} can never occur after {indvar}={con.startval:g}.")
                        if mdir < 0 and con.endval >= con.startval:
                            raise PybnfError(
                                f"Constraint '{label}' has between {indvar}={con.startval:g}, "
                                f"{indvar}={con.endval:g}: the end {indvar} must be less than "
                                f"the start {indvar}.",
                                f"Constraint '{label}' on model '{s_info[0]}', suffix '{s_info[1]}' "
                                f"specifies a 'between' window from {indvar}={con.startval:g} to "
                                f"{indvar}={con.endval:g}. Because {indvar} is non-increasing, "
                                f"{indvar}={con.endval:g} can never occur after {indvar}={con.startval:g}.")

    def _preequilibration_perturbations(self, exp_name, model, condition_name):
        """Absolute ``(kind, name, value)`` perturbations for a pre-equilibration phase, read
        from a named condition's ``MutationSet`` (ADR-0052, #474).

        A pre-equilibration condition is applied INLINE (a mid-protocol change), so each of its
        mutations must resolve to an absolute (``=``) value; a relative op (``* / + -``) needs
        the nominal value and is deferred, so it raises a clear message here. ``kind`` is
        ``'param'`` for a parameter target (emitted as ``setParameter``, what receptor's
        ``Ligand_isPresent = 1`` uses) or ``'species'`` for a BNGL species pattern target
        (emitted as ``setConcentration`` -- a wash / bolus, #474); a species ``value`` may be a
        number or a param-expression string (``IGF1_cold_conc*(NA*Vecf)``), kept unevaluated.
        A ``perturbations: none`` condition (#906, ADR-0150) has no mutant and no perturbation."""
        if self._is_unperturbed_condition(model, condition_name):
            return []
        mut_set = next((m for m in model.mutants if m.suffix == condition_name), None)
        if mut_set is None:
            raise PybnfError(
                f"Experiment '{exp_name}' references condition '{condition_name}', but no "
                f"condition with that name is defined. Define it with a 'condition:' line.")
        perts = []
        for mut in mut_set.mutations:
            if getattr(mut, 'is_param_ref', False):
                raise PybnfError(
                    f"Experiment '{exp_name}': pre-equilibration condition '{condition_name}' "
                    f"sets '{mut.name}' to the value of free parameter '{mut.value}'. A "
                    f"parameter-valued condition perturbation (a per-condition estimated initial "
                    f"condition, ADR-0076) is not yet supported inline in a pre-equilibration "
                    f"phase; use it in the measurement 'condition:' of an ordinary experiment.")
            if mut.operation != '=':
                raise PybnfError(
                    f"Experiment '{exp_name}': pre-equilibration condition '{condition_name}' "
                    f"uses a relative perturbation ('{mut.name} {mut.operation} {mut.value}'). "
                    "Pre-equilibration currently supports only absolute ('=') perturbations; "
                    "use '=' (ADR-0052).")
            kind = 'species' if getattr(mut, 'is_species', False) else 'param'
            perts.append((kind, mut.name, mut.value))
        return perts

    @staticmethod
    def _time_after_start(name, field, value):
        """``value`` of an experiment's ``t_end:`` (a parameter scan's readout time) or
        ``equil_t_end:`` (a fixed equilibration's duration), refused unless it is a finite time
        after t = 0, where the run starts (#952). At or before 0 BNG2.pl integrates nothing --
        a scan scores every dose at its starting state, and an equilibration is skipped -- while
        bngsim fails every simulation; either way the fit reports nothing true."""
        try:
            time = float(value)
        except (TypeError, ValueError):
            raise PybnfError(f"Experiment '{name}': '{field}: {value}' is not a number.")
        if not (np.isfinite(time) and time > 0):
            what = ('the time each dose is read, after its run starts at t = 0' if field == 't_end'
                    else 'how long the equilibration runs before the measured part starts')
            raise PybnfError(
                f"Experiment '{name}' has '{field}: {value}', which is not a finite time after 0",
                f"Experiment '{name}' has '{field}: {value}'. The {field} is {what}, so it must "
                "be a finite time after 0. At or before 0 BNG2.pl integrates nothing (a scan "
                "scores every dose at its starting state; an equilibration is skipped), and "
                "bngsim fails every simulation.")
        return value

    @staticmethod
    def _steady_state_action(name, method, fields):
        """The measured ``TimeCourse`` for a steady-state experiment (ADR-0086, #521): a
        relaxation to equilibrium whose final row is scored against the data's ``time =
        inf`` row(s).

        ``t_end:`` is the max-time BOUND on the relaxation (as it is for a steady-state
        parameter_scan, ADR-0046), not a readout time; omitted, it defaults to bngsim's own
        ``steady_state(max_time=1e6)`` bound.

        Deterministic (``ode``) only, the same boundary the steady-state parameter_scan
        draws: a stochastic trajectory has a stationary *distribution*, not a fixed point
        that ``||dx/dt|| -> 0`` detects, and NFsim has no steady-state solve at all
        (ADR-0052). Refuse rather than silently integrate to the bound."""
        if method != 'ode':
            raise PybnfError(
                f"Experiment '{name}' measures a steady state (its data's time is inf), but "
                f"its method is '{method}'. A steady state is a deterministic fixed point "
                "(the relaxation early-stops on ||dx/dt||), so it needs 'method: ode' -- a "
                "stochastic run has a stationary distribution, not a fixed point, and NFsim "
                "has no steady-state solve. Use 'method: ode', or measure a finite time "
                "course instead.")
        tc = {'suffix': name, 'method': method, 'steady_state': 1}
        if fields.get('t_end') is not None:
            tc['time'] = fields['t_end']
        return TimeCourse(tc)

    @staticmethod
    def _attach_nf_options(action, fields, method):
        """Carry the optional NFsim options (``gml:``, ``complex:``) from an experiment's fields
        onto its synthesized action, for a ``method: nf`` experiment. No-op off the NF path, so
        an ODE/SSA action is unchanged. :meth:`pybnf.pset.BNGLModel` emits them into the NFsim
        simulate/parameter_scan."""
        if method != 'nf':
            return
        if fields.get('gml') is not None:
            action.gml = fields['gml']
        if fields.get('complex') is not None:
            action.complex = fields['complex']

    def _build_preequilibration_action(self, name, model, base, method, points, action_type,
                                       fields, consumed_conditions, indvar=None):
        """Build the measured action for a pre-equilibration experiment (ADR-0052, #474) and
        record the conditions it consumes.

        Reads the ``preequilibrate:`` condition (the unmeasured equilibration state) and the
        measurement ``condition:`` (optional -- omitted measures at the model default) as
        absolute inline perturbations (``setParameter`` for a parameter target, ``setConcentration``
        for a species target -- a wash / bolus, #474), attaches them to the measured action, and
        marks both conditions consumed (removed from the model's mutants after the loop).

        The measured phase is a ``TimeCourse`` over the data's time grid (ADR-0052) OR, when the
        data's independent variable is a swept parameter (``type: parameter_scan``, #474), a
        ``ParamScan`` over the data's dose grid -- the preincubate->wash->dose-scan protocol. A
        pre-equilibrated scan resets each dose to the post-intervention state
        (``reset_conc=>1``), which bngsim honors natively (lanl/bngsim#11), and records that
        state under its own label so no later experiment starts from it (ADR-0151); ``t_end:``
        fixes the scan's measurement time (e.g. a dissociation read at 20/60 min), or with none
        each dose runs to steady state (ADR-0046)."""
        if action_type not in ('time_course', 'parameter_scan', 'steady_state'):
            raise PybnfError(
                f"Experiment '{name}' uses pre-equilibration (preequilibrate:) with unsupported "
                f"type '{action_type}'. The measured phase must be a time_course, a "
                "steady_state or a parameter_scan.")
        preequil_cond = fields['preequilibrate']
        # A `perturbations: none` condition (#906, ADR-0150) contributes nothing: the experiment
        # equilibrates the model as it stands (free parameters at the trial point), which the
        # experiment start's resetParameters (ADR-0151) restores whatever experiment ran before.
        equil_perts = self._preequilibration_perturbations(name, model, preequil_cond)
        consumed_conditions.setdefault(base, set()).add(preequil_cond)
        meas_cond = fields.get('condition')
        if meas_cond is not None:
            measure_perts = self._preequilibration_perturbations(name, model, meas_cond)
            consumed_conditions[base].add(meas_cond)
        else:
            measure_perts = []
        # NFsim has no steady-state solve, so an NF pre-equilibration cannot equilibrate to
        # steady state; it must run its equilibration phase for a FIXED time given by
        # ``equil_t_end:`` (any method may use it; ODE/SSA default to a steady-state solve).
        equil_t_end = fields.get('equil_t_end')
        if equil_t_end is not None:
            equil_t_end = self._time_after_start(name, 'equil_t_end', equil_t_end)
        if method == 'nf' and equil_t_end is None:
            raise PybnfError(
                f"Experiment '{name}' is a network-free (method: nf) pre-equilibration, but NFsim "
                "has no steady-state solve. Give the equilibration a fixed duration with "
                "'equil_t_end: <time>' (the interval to run before the measured phase).")
        if action_type == 'parameter_scan':
            # The measured phase is a dose-response scan (#474). Its endpoint is the scan's
            # measurement time (``t_end:``, e.g. the 20/60-min dissociation read); with none each
            # dose runs to steady state (ADR-0046 default). The scan resets each dose to the
            # carried post-intervention state (reset_conc=>1) -- the pre-equilibrated dissociation.
            scan = {'suffix': name, 'method': method, 'param': indvar}
            t_end = fields.get('t_end')
            if t_end is not None:
                scan['time'] = self._time_after_start(name, 't_end', t_end)
            else:
                scan['steady_state'] = 1
            action = ParamScan(scan, explicit_points=points)
        elif action_type == 'steady_state':
            # The measured phase is itself a steady state (ADR-0086, #521): equilibrate,
            # intervene, then relax to the NEW equilibrium and score that. ``t_end:`` bounds
            # the measured relaxation (the equilibration phase keeps its own bound).
            action = self._steady_state_action(name, method, fields)
        else:
            action = TimeCourse({'suffix': name, 'method': method}, explicit_points=points)
        action.set_preequilibration(equil_perts, measure_perts, equil_fixed_time=equil_t_end)
        self._attach_nf_options(action, fields, method)
        return action

    def _resolve_experiment_model(self, name, model_ref):
        """Resolve an experiment's base model: the single declared model when ``model:`` is
        omitted, or the named model (by filename stem) otherwise. Mirrors the condition
        resolution idiom (ADR-0028)."""
        if model_ref is not None:
            base = self._file_prefix(model_ref, '(bngl|xml|ant|target)')
            if base not in self.models:
                raise PybnfError(
                    f"Experiment '{name}' references model '{model_ref}', but no model "
                    f"with id '{base}' was declared.")
            return base
        if len(self.models) == 1:
            return next(iter(self.models))
        raise PybnfError(
            f"Experiment '{name}' does not name a model, but the job declares "
            f"{len(self.models)} models. Add 'model: <file>' to the experiment to say "
            "which model it simulates.")

    def _resolve_experiment_data_key(self, name, model, base, condition, preequilibrate=None):
        """The exp_data/sim-output key for an experiment: the experiment name for a
        wildtype experiment, or name+condition for a conditioned one (the suffix the
        conditioned simulation output carries -- action suffix + the condition's
        MutationSet suffix). Validates that the named condition exists on the model.

        Under pre-equilibration (``preequilibrate:`` set -- ADR-0052), BOTH the
        pre-equilibration condition and the measurement ``condition:`` are applied INLINE as
        ``setParameter`` actions on the single measured (base) simulation, not as a separate
        mutant. So the data key is just the experiment name (the conditions are validated and
        consumed in :meth:`_load_experiments`, not turned into a mutant suffix here)."""
        if preequilibrate is not None:
            return name
        if condition is None:
            return name
        cond_suffixes = {m.suffix for m in model.mutants}
        if condition not in cond_suffixes:
            raise PybnfError(
                f"Experiment '{name}' references condition '{condition}', but no condition "
                f"with that name is defined on model '{base}'. Define it with a "
                "'condition:' line.")
        return name + condition

    def _compute_emit_suffixes(self):
        """Record, per model, the full output suffixes any consumer actually reads --
        the emit-set (#484, ADR-0069). Populates ``self.emit_suffixes[model_name]`` only
        for edition-2 Mechanism-A models whose actions are cleanly separable; every other
        model is left out (pruning off -> byte-identical).

        Under edition-2 Mechanism A (ONE model + ``condition:`` perturbations) the single
        model runs every synthesized action under every condition mutant, but only the
        diagonal ``(action, its own condition)`` pairs are consumed. The emit-set is the
        union over three consumer channels:

        * the scored objective -- the ``exp_data`` data-keys (the diagonal);
        * constraints -- each ``ConstraintSet``'s home ``base_suffix`` (which covers a
          constraint-only experiment whose data-key is not in ``exp_data``) plus any
          producible ``suffix.observable`` cross-reference (:meth:`_constraint_ref_suffixes`);
        * postprocessing scripts -- their ``(model, suffix)`` targets (a hard direct index,
          ``Result.postprocess_data``).

        Enabled per model only when ALL hold: edition >= 2; the model received
        experiment-synthesized actions; and every action suffix equals an experiment name
        (**separability** -- no hand-written ``begin actions`` block is mixed in, so each
        synthesized action is its own reset-independent block that can be skipped
        individually). Anything else fails safe (the model is absent from
        ``self.emit_suffixes`` -> the backend guard is a no-op).

        Raises a :class:`PybnfError` if a constraint/postprocessing consumer references a
        suffix no ``action x condition`` pair produces -- turning a would-be silent drop
        into an actionable load-time error.
        """
        self.emit_suffixes = {}
        ed = edition.resolve_edition(self.config.get('edition'))
        if ed < 2:
            return
        # Experiment names synthesized as actions onto each model (= the action suffixes).
        exp_names_by_model = {}
        for name, (base, _dk) in self._experiment_data_keys.items():
            exp_names_by_model.setdefault(base, set()).add(name)
        for base, model in self.models.items():
            if base not in exp_names_by_model:
                continue  # no experiment-synthesized actions -> nothing to prune
            action_suffixes = {s[1] for s in model.suffixes}
            if action_suffixes != exp_names_by_model[base]:
                # Another action is mixed in -> not separable, fail safe. For a BNGL model it can
                # no longer be one from the model's own actions block, which the edition-2 rule
                # refuses (#969); a legacy time_course / param_scan key still adds one.
                continue
            producible = set(model.get_suffixes())
            emit = set(self.exp_data.get(base, {}).keys())
            emit |= self._constraint_read_suffixes(base, producible)
            emit |= {suff for (m, suff) in self.postprocessing if m == base}
            missing = emit - producible
            if missing:
                raise PybnfError(
                    f"Model '{base}': a constraint or postprocessing script references output "
                    f"suffix(es) {sorted(missing)} that no experiment x condition pair produces. "
                    f"Add the missing experiment (e.g. \"experiment: <name>, condition: <cond>\") "
                    f"so the pair is simulated (lanl/PyBNF#484).")
            self.emit_suffixes[base] = emit

    def _constraint_read_suffixes(self, base, producible):
        """Every output suffix of model ``base`` a constraint reads: the home ``base_suffix`` of
        each constraint set on ``base``, and every dotted ``suffix.observable`` reference of
        **any** constraint set that names one of ``base``'s outputs -- a constraint resolves a
        dotted reference against every model (:meth:`pybnf.constraint.Constraint.get_key`), so
        one bound to another model reads this one's output too (#1011 review)."""
        reads = set()
        for cs in getattr(self, 'constraints', None) or []:
            if cs.base_model == base:
                reads.add(cs.base_suffix)
            for c in cs.constraints:
                reads |= self._constraint_ref_suffixes(c, producible)
        return reads

    #: Every attribute through which a constraint reads an output: its two sides, the
    #: ``altpenalty`` sides, and the enforcement variables of ``at X=v``, a split ``at``, and
    #: ``between X=v1, Y=v2`` (:mod:`pybnf.constraint`).
    _CONSTRAINT_READS = CONSTRAINT_READ_ATTRS

    @classmethod
    def _constraint_ref_suffixes(cls, constraint, producible):
        """The producible output suffixes one constraint references through a dotted
        ``suffix.observable`` quantity: its two sides, any ``altpenalty`` sides, and its
        enforcement variables (``at EgfTnfInh.Aobs=3`` reads ``EgfTnfInh``). A bare observable
        (no ``.``) resolves to the constraint's own ``base_suffix`` (already unioned by the
        caller), so only dotted cross-references matter here. Restricting to ``producible``
        suffixes keeps a stray token (e.g. a numeric bound that slipped through) from polluting
        the emit-set; a genuine dotted ref to an off-diagonal cell is kept alive (defensive)
        rather than silently pruned (#484)."""
        refs = set()
        for attribute in cls._CONSTRAINT_READS:
            q = getattr(constraint, attribute, None)
            if isinstance(q, str) and '.' in q:
                prefix = q.split('.', 1)[0]
                if prefix in producible:
                    refs.add(prefix)
        return refs

    @staticmethod
    def _partition_experiment_data(name, data_files):
        """Split an experiment's ``data:`` files by kind (ADR-0028): ``.exp`` measurement
        files (quantitative data, drive the simulation grid + the objective) vs ``.con``/
        ``.prop`` BPSL constraint files (qualitative data, scored as penalties). Any other
        extension is an error. Returns ``(exp_files, constraint_files)`` preserving order."""
        exp_files, constraint_files = [], []
        for ef in data_files:
            if re.search(r'\.exp$', ef):
                exp_files.append(ef)
            elif re.search(r'\.(con|prop)$', ef):
                constraint_files.append(ef)
            else:
                raise PybnfError(
                    f"Experiment '{name}' data file '{ef}': unsupported extension. A "
                    "'data:' file is either an .exp measurement file or a .con/.prop "
                    "constraint file.")
        return exp_files, constraint_files

    def _constraint_only_action(self, name, method, fields):
        """Synthesize the time-course action for a **constraint-only** experiment -- one whose
        ``data:`` is BPSL ``.con``/``.prop`` files only, with no ``.exp`` measurements
        (ADR-0028 addendum).

        With no measurement data there is no independent-variable grid to derive, and a
        constraint's times are often variable conditions (``at A=5.5`` -- "when column A
        reaches 5.5") that cannot be resolved before the trajectory exists. So the experiment
        states its own simulation timing -- the new-era home for what a legacy ``.prop`` job
        kept in the model's ``begin actions`` block: ``t_end:`` (the integration endpoint,
        required here), an optional ``t_start:`` (the integration start; default 0, like every
        config-action time course), and an optional ``n_steps:`` (the uniform output
        resolution over ``[t_start, t_end]``; default = the :class:`~pybnf.pset.TimeCourse`
        step of 1). A uniform-grid ``TimeCourse`` is returned (no ``explicit_points``); the
        constraints (loaded separately) score against its output. Neither
        ``type: parameter_scan`` (a scan's swept axis comes from data) nor
        ``type: steady_state`` (whose ``time = inf`` grid likewise comes from data, ADR-0086)
        has a constraint-only form; both are refused."""
        action_type = (fields.get('type') or 'time_course').lower()
        if action_type not in ('time_course', 'timecourse'):
            raise PybnfError(
                f"Experiment '{name}' has only constraint data (.con/.prop) and type "
                f"'{fields['type']}'. A constraint-only experiment runs a time course to a "
                "fixed endpoint; a parameter_scan's swept axis and a steady_state's "
                "'time = inf' grid can only come from .exp data.")
        t_end = fields.get('t_end')
        if t_end is None:
            raise PybnfError(
                f"Experiment '{name}' has only constraint data (.con/.prop) and no .exp to "
                "derive its simulation grid. Give it an explicit endpoint with 't_end: "
                "<time>' (and optionally 't_start: <t0>' / 'n_steps: <N>') -- the new-era home "
                "for the timing a legacy job kept in the model's 'begin actions' block.")
        d = {'suffix': name, 'method': method, 'time': t_end}
        t_start = fields.get('t_start')
        if t_start is not None:
            if float(t_start) >= float(t_end):
                raise PybnfError(
                    f"Experiment '{name}': t_start ({t_start}) must be less than t_end ({t_end}).")
            d['t_start'] = t_start
        span = float(t_end) - float(t_start if t_start is not None else 0.0)
        n_steps = fields.get('n_steps')
        if n_steps is not None:
            if float(n_steps) < 1:
                raise PybnfError(
                    f"Experiment '{name}': 'n_steps' must be a positive integer (got {n_steps}).")
            d['step'] = span / float(n_steps)
        return TimeCourse(d)

    def _time_error_active(self):
        """Whether a ``time_error`` clause (ADR-0112, #587) is present -- so a data-driven time
        course must be simulated on a dense grid over the support, not at the reported times."""
        return any(isinstance(k, tuple) and k[0] == 'time_error' for k in self.config)

    def _design_grid_active(self):
        """Whether ``design_grid`` actually applies to this job_type (#823)."""
        fit_type = self.config.get('fit_type')
        if fit_type is None:
            # Direct unit-test call on a minimal Configuration.__new__ stub.
            return True
        if fit_type == 'design':
            return True
        if fit_type == 'profile_likelihood' and self.config.get('profile_likelihood_design'):
            return True
        return False

    def _with_design_grid(self, points):
        """An experiment's measured times, plus the extra times an experimental design may
        recommend measuring at (``design_grid`` / ``design_t_end``, #574).

        Active only for ``job_type = design`` and ``job_type = profile_likelihood`` with
        ``profile_likelihood_design = 1`` (#823): an ordinary fit announces ``design_grid``
        as ignored and must not silently alter the simulated time grid.
        """
        if not self._design_grid_active():
            return points
        count = int(self.config.get('design_grid') or 0)
        if count <= 0 or not points:
            return points
        t_end = float(self.config.get('design_t_end') or 0) or max(points)
        return sorted({float(p) for p in points}
                      | {float(t) for t in np.linspace(min(points), t_end, count)})

    def _refuse_design_grid_conflicts(self):
        """Refuse an active ``design_grid`` when the job uses transforms coupled across rows (#823).

        Adding extra simulated time points alters cumulative differencing (which differences
        adjacent simulated rows), whole-column normalizations (``init``, ``peak``, ``unit``,
        ``zero``, ``floor``), and column-joint objectives (``kl``, ``wasserstein``).
        """
        if not self._design_grid_active():
            return
        if int(self.config.get('design_grid') or 0) <= 0:
            return
        cumulative_obs = sorted(
            k[1] for k in self.config if isinstance(k, tuple) and k[0] == 'cumulative'
        )
        if cumulative_obs:
            raise PybnfError(
                "design_grid cannot be used with cumulative observables",
                f"This configuration enables 'design_grid = {self.config['design_grid']}' with "
                f"cumulative observable(s) {', '.join(cumulative_obs)}. Extra simulated grid rows "
                "change the adjacent-row cumulative differences and corrupt the objective and "
                "profiles.",
                "Remove 'design_grid' (and 'design_t_end') when fitting cumulative observables.")
        if isinstance(self.obj, objective.ColumnSummationObjective):
            raise PybnfError(
                "design_grid cannot be used with column-joint objectives (kl / wasserstein)",
                f"This configuration enables 'design_grid = {self.config['design_grid']}' with a "
                "column-joint objective that compares simulated and experimental rows by position.",
                "Remove 'design_grid' (and 'design_t_end') when using kl or wasserstein.")
        if self.constraints:
            raise PybnfError(
                "design_grid cannot be used with BPSL trajectory constraints (.con / .prop)",
                f"This configuration enables 'design_grid = {self.config['design_grid']}' alongside "
                "BPSL constraint file(s). Extra simulated grid rows change trajectory-wide "
                "constraint evaluation (such as 'always' / 'once' penalties) and corrupt the "
                "objective and profiles.",
                "Remove 'design_grid' (and 'design_t_end') when fitting with .con/.prop constraints.")
        settings = self.config.get('normalization')
        if isinstance(settings, dict):
            norm_names = set()
            for by_key in self.exp_data.values():
                for data_key in by_key:
                    groups = settings.get(data_key)
                    if not isinstance(groups, list):
                        continue
                    for transform, _columns in groups:
                        tname = transform[0] if isinstance(transform, tuple) else transform
                        norm_names.add(tname)
            if norm_names:
                raise PybnfError(
                    "design_grid cannot be used with whole-column normalization",
                    f"This configuration enables 'design_grid = {self.config['design_grid']}' with "
                    f"normalization transform(s) {', '.join(sorted(norm_names))}. Extra simulated "
                    "grid rows change whole-column normalization statistics (such as peak/min/floor) "
                    "and alter the objective.",
                    "Remove 'design_grid' (and 'design_t_end'), or use analytic 'scale' normalization.")

    def _refuse_normalization_on_a_time_error_grid(self):
        """Refuse a normalization other than ``init`` with a ``time_error``, whatever its
        ``sigma_t`` (#820).

        A ``time_error`` experiment is simulated on a dense grid over ``[t_start, t_end]``, which
        runs past the last data point. ``peak``, ``unit``, ``floor`` and ``zero`` divide by, or
        add, a statistic of all the simulated rows: a maximum, or a mean and a standard deviation.
        They would use that of the grid, and the data were normalized with that of the measured
        points. Exact data of an observable that still grows at the last data point were then
        fitted best by a wrong rate. ``init`` reads the first row, the state that every experiment
        starts from, so it is the same as without a ``time_error``. It falls back to a later row
        if an observable has no value in the first one, and that row does depend on the grid, so
        ``('init', 'start')`` takes the place of ``init`` and ends the run in that case.
        """
        if ('time_error', None) not in self.config:
            return
        refused = {}
        settings = self.config.get('normalization') or {}
        for groups in settings.values():
            for transform, columns in groups:
                method = transform[0] if isinstance(transform, tuple) else transform
                if method != 'init':
                    refused.setdefault(method, set()).update(columns)
        if refused:
            methods = ' and '.join(sorted(refused))
            columns = ', '.join(sorted(set().union(*refused.values())))
            raise PybnfError(
                f"normalization = {methods} is not supported with time_error",
                f"normalization = {methods} is set for {columns}, in a fit with a time_error. "
                f"Such an experiment is simulated on a dense grid of times up to its t_end, and "
                f"the normalization would use the maximum, or the mean and the standard "
                f"deviation, of the whole grid, not of the measured points, so the simulation and "
                f"the data would be on different scales.",
                "Remove 'time_error', or use 'normalization = init', which reads the initial "
                "value only.")
        for data_key, groups in settings.items():
            settings[data_key] = [(('init', 'start'), columns) for _init, columns in groups]

    def _time_error_timecourse(self, name, method, fields):
        """A uniform dense grid over ``[t_start, t_end]`` for a marginalized (``time_error``)
        experiment (ADR-0112, #587).

        A marginalized column integrates the likelihood over the latent measurement time, so the
        trajectory must be sampled densely over the whole timing-uncertainty **support** -- NOT
        at the (sparse) reported data times, which only *centre* the timing prior and need not be
        grid points. So a ``time_error`` experiment states its support and resolution on the
        experiment line exactly like a constraint-only one: ``t_end:`` (required -- the upper
        support bound ``tmax``, set beyond the last data point so the prior is not hard-truncated),
        optional ``t_start:`` (default 0 = the paper's ``t0``), and optional ``n_steps:`` (the
        quadrature resolution; default 100 -- make it dense relative to ``sigma_t``). The objective
        infers ``[t0, tmax]`` from this grid's span and integrates over its points."""
        t_end = fields.get('t_end')
        if t_end is None:
            raise PybnfError(
                f"Experiment '{name}' is part of a time_error (marginalized) fit, so it must be "
                "simulated on a dense grid over the whole timing-uncertainty support -- not at the "
                "reported data times.",
                "State the support on the experiment line: 't_end: <tmax>' (required -- the upper "
                "support bound, beyond the last data point so the timing prior is not truncated), "
                "and optionally 't_start: <t0>' (default 0) and 'n_steps: <N>' (default 100; the "
                "quadrature resolution -- make it dense relative to sigma_t).")
        d = {'suffix': name, 'method': method, 'time': t_end}
        t_start = fields.get('t_start')
        if t_start is not None:
            if float(t_start) >= float(t_end):
                raise PybnfError(
                    f"Experiment '{name}': t_start ({t_start}) must be less than t_end ({t_end}).")
            d['t_start'] = t_start
        span = float(t_end) - float(t_start if t_start is not None else 0.0)
        n_steps = float(fields.get('n_steps', 100))
        if n_steps < 1:
            raise PybnfError(
                f"Experiment '{name}': 'n_steps' must be a positive integer (got {n_steps}).")
        d['step'] = span / n_steps
        return TimeCourse(d)

    def _load_experiment_constraints(self, name, base, data_key, constraint_file):
        """Load a BPSL constraint file (``.con``/``.prop``) bound to a new-era experiment
        (ADR-0028 addendum).

        The constraint reads the experiment's *own* simulation output: ``base_model`` is the
        experiment's resolved model and ``base_suffix`` is the experiment's ``data_key`` (the
        experiment name, or name+condition when a condition is applied -- the suffix the
        conditioned simulation output carries). So a bare observable in the constraint file
        resolves to ``sim_data_dict[base][data_key]`` -- this experiment's simulation --
        inheriting the experiment's condition and model with no extra binding syntax. The
        resulting :class:`~pybnf.constraint.ConstraintSet` joins ``self.constraints``, so the
        objective adds its penalty alongside the experiment's quantitative ``.exp`` terms
        (:meth:`pybnf.objective.ObjectiveFunction.evaluate_multiple`). BPSL has no core-PEtab
        representation, so the PEtab v2 exporter refuses an experiment carrying it."""
        cs = ConstraintSet(base, data_key)
        try:
            cs.load_constraint_file(constraint_file, scale=self.config['constraint_scale'],
                                    qualitative_loss=self.config['qualitative_loss'],
                                    qualitative_scale=self._qualitative_scale_param())
        except FileNotFoundError:
            raise PybnfError(
                f"Constraint file {constraint_file} for experiment '{name}' was not found.")
        self.constraints.add(cs)

    def _load_experiment_data(self, name, data_files):
        """Read an experiment's ``.exp`` ``data:`` files and stack their replicates.

        Returns ``(stacked_data, replicate_lengths)``; the row counts retain the block boundary
        needed to align a replicate-aware ``measurement_params`` sidecar (ADR-0083). A single
        file's Data is returned as-is. Multiple files are **replicates**: their rows are
        vertically concatenated into one ``Data`` (NOT averaged -- the objective sums over
        all rows, so duplicate-indvar rows from replicates add measurement terms).
        *Ragged* replicates -- replicate files that measure different subsets of observables
        (issue #494) -- are stacked onto the **union** of their columns via
        :meth:`_stack_replicates`, so ``_SD`` noise columns still ride through intact
        (ADR-0021). ``data_files`` is the ``.exp`` subset (constraint ``.con``/``.prop``
        files are split off by :meth:`_partition_experiment_data` and loaded separately); a
        stray non-``.exp`` here is an internal-consistency error."""
        datas = []
        for ef in data_files:
            if not re.search(r'\.exp$', ef):
                raise PybnfError(
                    f"Experiment '{name}' data file '{ef}': expected an .exp measurement "
                    "file (constraint .con/.prop files are routed separately).")
            try:
                datas.append(Data(file_name=ef))
            except FileNotFoundError:
                raise PybnfError(f"Experimental data file {ef} for experiment '{name}' was not found.")
            except DuplicateColumnError as err:
                raise PybnfError(f"Parsing data file {ef} for experiment '{name}'. {err.args[0]}")
        replicate_lengths = [d.data.shape[0] for d in datas]
        if len(datas) == 1:
            return datas[0], replicate_lengths
        return self._stack_replicates(datas), replicate_lengths

    @staticmethod
    def _stack_replicates(datas):
        """Vertically stack replicate ``.exp`` grids into one ``Data``, padding ragged
        replicates (issue #494).

        Replicates that measure **different** subsets of observables -- e.g. a PEtab
        measurement table with ragged ``replicateId`` coverage, which reconstructs to
        per-replicate ``.exp`` files with different column sets (ADR-0039) -- are stacked
        onto the **union** of every file's columns, ``NaN``-filling the cells a replicate
        does not measure. The objective skips ``NaN`` exp cells (#479), so a padded column
        scores over its measured points only and the fit is unchanged (PyBNF sums residuals
        over all rows regardless of which file each lived in). Columns follow first-appearance
        order across the files, so the independent variable (column 0 of every ``.exp``)
        stays first; a **homogeneous** replicate set (every file the same columns in the same
        order) stacks byte-identically to a plain ``vstack``, matching by column *name* so a
        reordered-but-equal-columns set stacks correctly too.
        """
        union = []
        for d in datas:
            for j in range(d.data.shape[1]):
                header = d.headers[j]
                if header not in union:
                    union.append(header)
        col_index = {header: i for i, header in enumerate(union)}
        blocks = []
        for d in datas:
            block = np.full((d.data.shape[0], len(union)), np.nan)
            for j in range(d.data.shape[1]):
                block[:, col_index[d.headers[j]]] = d.data[:, j]
            blocks.append(block)
        stacked = Data()
        stacked.cols = dict(col_index)
        stacked.headers = {i: header for header, i in col_index.items()}
        stacked.indvar = datas[0].indvar
        stacked.data = np.vstack(blocks)
        return stacked

    def _attach_measurement_params(self, name, stacked, mp_file, replicate_lengths):
        """Attach an experiment's per-measurement binding table to its exp ``Data`` (ADR-0045).

        Reads the ``measurement_params: <file>.tsv`` sidecar -- ``{column: {placeholder:
        {key: token}}}`` -- and rebuilds it onto ``stacked.measurement_params`` as
        ``{column: {placeholder: [token_per_row]}}`` aligned to ``stacked``'s row order (so a
        :class:`~pybnf.noise.PerMeasurementFormulaSigma` can read the row's token at
        ``exp_row``). In the ADR-0083 five-column format ``key`` is ``(replicate, time)`` and
        ``replicate_lengths`` maps each stacked row back to the owning ``data:`` file. In a
        legacy ADR-0045 four-column sidecar ``key`` is a bare time and its token is shared by all
        replicates. A token that is a parameter id (not a number) is collected into
        ``_per_measurement_free_params`` so the free-parameter orphan check recognizes it as used.
        A ragged replicate's NaN-padded cell gets a ``None`` token without requiring a sidecar
        entry because the objective does not score that absent measurement.
        """
        from .petab._measurement_params import read_measurement_params
        raw = read_measurement_params(self._absolute(mp_file))
        row_times = list(stacked[stacked.indvar])
        if sum(replicate_lengths) != len(row_times):
            raise PybnfError(
                f"Experiment '{name}': internal replicate row counts do not match the stacked "
                "experimental data while loading measurement_params (ADR-0083).")
        row_replicates = [replicate for replicate, length in enumerate(replicate_lengths)
                          for _ in range(length)]
        binding = {}
        for column, by_placeholder in raw.items():
            binding[column] = {}
            for placeholder, by_time in by_placeholder.items():
                tokens = []
                for exp_row, (replicate, t) in enumerate(zip(row_replicates, row_times)):
                    # _stack_replicates NaN-pads a column absent from a ragged replicate. It is
                    # not a measured point and therefore needs no token for that replicate.
                    if column in stacked.cols and np.isnan(stacked.data[exp_row, stacked.cols[column]]):
                        tokens.append(None)
                    else:
                        tokens.append(self._token_at_time(
                            by_time, t, name, column, placeholder, replicate))
                binding[column][placeholder] = tokens
                for tok in tokens:
                    if tok is not None and not self._is_numeric_token(tok):
                        self._per_measurement_free_params.add(tok)
        stacked.measurement_params = binding

    @staticmethod
    def _is_numeric_token(token):
        """Whether a per-measurement binding token is a numeric literal (inlined at eval) vs a
        parameter id (resolved from the PSet -- a free-parameter nuisance)."""
        try:
            float(token)
            return True
        except (TypeError, ValueError):
            return False

    @staticmethod
    def _token_at_time(by_time, t, name, column, placeholder, replicate=None):
        """The sidecar token for ``(replicate, time)`` with legacy bare-time fallback.

        Exact hits precede a tight-tolerance match (the .exp and sidecar times share a source,
        so tolerance only absorbs float-repr noise). Raises if no row matches.
        """
        replicate_key = (replicate, t)
        if replicate is not None and replicate_key in by_time:
            return by_time[replicate_key]
        if replicate is not None:
            for key, token in by_time.items():
                if (isinstance(key, tuple) and len(key) == 2 and key[0] == replicate
                        and np.isclose(key[1], t, rtol=0, atol=1e-9)):
                    return token
        # A four-column ADR-0045 sidecar intentionally shares a time binding across every
        # replicate. Bare-time rows in a mixed table provide the same explicit fallback.
        if t in by_time:
            return by_time[t]
        for key, token in by_time.items():
            if not isinstance(key, tuple) and np.isclose(key, t, rtol=0, atol=1e-9):
                return token
        replicate_hint = '' if replicate is None else f' in replicate {replicate + 1}'
        raise PybnfError(
            f"Experiment '{name}': the measurement_params sidecar has no token for "
            f"placeholder '{placeholder}' of column '{column}' at time={t}{replicate_hint} "
            "(ADR-0083).")

    def _infer_experiment_type(self, name, data, explicit_type):
        """Infer an experiment's simulation type from the data's independent variable
        (``time`` => time_course, or steady_state when every time is ``inf``; otherwise
        the indvar names a swept parameter => parameter_scan), unless ``type:`` states it.
        Returns ``'time_course'``, ``'steady_state'`` or ``'parameter_scan'`` (a scan runs
        each dose to steady state by default -- ADR-0046).

        A ``time`` column of ``inf`` is PEtab's steady-state measurement (ADR-0086, #521):
        the datum is the t -> infinity limit, so the experiment relaxes to equilibrium
        instead of integrating to an endpoint the (infinite) grid cannot supply."""
        n_infinite, n_points = self._infinite_indvar_count(data)
        if explicit_type is not None:
            t = explicit_type.lower()
            if t in ('time_course', 'timecourse'):
                return 'time_course'
            if t in ('parameter_scan', 'param_scan', 'parameterscan'):
                return 'parameter_scan'
            if t in ('steady_state', 'steadystate'):
                if n_infinite != n_points:
                    # A relaxation outputs no grid a finite measurement time could name, so
                    # the two statements contradict: say so here rather than at scoring time.
                    raise PybnfError(
                        f"Experiment '{name}' declares 'type: steady_state', but its data is "
                        f"not measured at steady state ({n_points - n_infinite} of "
                        f"{n_points} row(s) carry a finite time). A steady-state measurement "
                        "is written with 'time = inf' in the .exp.")
                return 'steady_state'
            raise PybnfError(
                f"Experiment '{name}' has type '{explicit_type}', which is not recognized. "
                "Use 'time_course', 'steady_state' or 'parameter_scan' (bifurcate is not "
                "supported).")
        if data.indvar is not None and data.indvar.lower() == 'time':
            if n_infinite and n_infinite == n_points:
                return 'steady_state'
            if n_infinite:
                # A steady state and a time course are two different simulations, so one
                # experiment cannot carry both grids; split them into two experiments.
                raise PybnfError(
                    f"Experiment '{name}' mixes steady-state measurements (time = inf) with "
                    f"{n_points - n_infinite} finite time(s). A steady state is a separate "
                    "simulation from a time course, so give each its own 'experiment:' (and "
                    "its own .exp).")
            return 'time_course'
        return 'parameter_scan'

    @staticmethod
    def _infinite_indvar_count(data):
        """``(n_infinite, n_points)`` over the data's independent-variable column -- how many
        rows are measured at ``+inf`` (a steady state, ADR-0086) out of how many."""
        if data.indvar is None:
            return 0, 0
        values = np.asarray([float(x) for x in data[data.indvar]])
        return int(np.count_nonzero(np.isposinf(values))), int(values.size)

    def _load_observables(self):
        """Apply new-era ``observable:`` column-header overrides (ADR-0028, Chunk 4).

        By default a ``.exp`` column header IS the model observable/function name, and the
        objective matches an experimental column to a simulation column **by name** (so the
        default needs no override). An ``observable: <entity>, column: <header>`` line is
        the opt-in override for the common case where the measured data column is named
        something other than the model entity: it renames the ``<header>`` column to
        ``<entity>`` -- and its ``<header>_SD`` per-point noise companion (ADR-0021) to
        ``<entity>_SD`` -- in every experimental ``Data``, so the by-name match succeeds and
        the fit scores the column. Without it a differently-named data column has no
        matching simulation column and the objective **raises** at eval time
        (``_check_columns``); the rename is therefore load-bearing, not cosmetic.

        The override is global -- a top-level line, not per-experiment -- so it applies
        across all experimental data; a data file that does not contain ``<header>`` is
        left unchanged (an experiment that simply does not measure that observable). A
        ``<header>`` present in **no** data file is almost always a typo and errors,
        listing the columns actually present. The independent-variable column cannot be
        remapped and an ``<entity>`` that would clobber an existing column errors -- both
        enforced by ``Data.rename_column``.

        Edition-gated (``>= 2``): the parser accepts ``observable:`` regardless, so the
        error is an explanatory ``require_edition`` rather than a parse failure. Runs after
        ``_load_experiments`` (so every experimental ``Data`` -- experiment-sourced or
        legacy ``model = X : Y.exp`` -- already exists in ``self.exp_data``) and before
        ``_load_obj_func`` (so the objective's per-observable noise / column logic sees the
        final names).
        """
        overrides = [(k[1], v) for k, v in self.config.items()
                     if isinstance(k, tuple) and k[0] == 'observable']
        if not overrides:
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(ed, 2, "the 'observable:' syntax")
        all_data = [d for model_data in self.exp_data.values() for d in model_data.values()]
        for entity, header in overrides:
            found = False
            for d in all_data:
                # The observable column and its _SD noise companion are renamed
                # independently: each is present iff the data file measures (the noise of)
                # this observable, and finding either marks the override applied so a
                # genuine typo (present nowhere) still errors below.
                if header in d.cols:
                    d.rename_column(header, entity)
                    found = True
                sd = f'{header}_SD'
                if sd in d.cols:
                    d.rename_column(sd, f'{entity}_SD')
                    found = True
            if not found:
                present = sorted({c for d in all_data for c in d.cols})
                raise PybnfError(
                    f"Observable override 'observable: {entity}, column: {header}' names "
                    f"data column '{header}', but no experimental data file contains a "
                    f"column with that name (columns present: {present}). Check for a typo "
                    "in the column name.")
            logger.debug(f"Observable override: data column '{header}' -> model entity "
                         f"'{entity}' (with its _SD companion, where present)")

    def _load_measurement_models(self):
        """Build the measurement-model observation layer (ADR-0036) and attach it to the
        objective.

        A new-era ``observable: <id>, formula: <expr>`` line declares a *measurement model*:
        a PEtab ``observableFormula`` evaluated as a post-simulation transform over the output
        trajectory + the PSet (the observation layer), never by editing the model file. Each
        formula is validated against the model's expression namespace (the BNGL ``ParamList``
        via ``_bngl``; SBML species u parameters via ``_sbml`` -- ADR-0026/0036) and carried
        as a :class:`~pybnf.measurement.MeasurementModel`; fixed model constants are
        snapshotted (free parameters resolve from the PSet at eval time). The layer attaches
        to ``self.obj`` and is applied at the objective's ``evaluate_multiple`` seam before
        the by-name column match. Edition-gated (>= 2); a job with no formula line leaves
        ``self.obj.measurement`` as the no-op default.
        """
        # The free parameters any measurement model references but no model entity provides
        # (an observation-layer nuisance, e.g. an observableParameters scale -- ADR-0044);
        # surfaced to the orphan check so it is not mis-flagged as a typo. Always defined.
        self._measurement_free_params = set()
        specs = [(k[1], v) for k, v in self.config.items()
                 if isinstance(k, tuple) and k[0] == 'measurement']
        if not specs:
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(
            ed, 2, "the 'observable: <id>, formula: <expr>' measurement-model syntax")

        from .measurement import MeasurementLayer, MeasurementModel, PerMeasurementModel
        from .petab.formula import compile_petab_formula, inline_derived_symbols

        namespace, constants, derived = self._model_expression_namespace()
        free_names = {v.name for v in self.variables}
        # Free parameters resolve from the PSet at eval time, not from the constant snapshot.
        constants = {n: val for n, val in constants.items() if n not in free_names}
        # A measurement-model formula may reference any model entity OR any declared free
        # parameter (resolved from the PSet at eval time, ADR-0036 §4). The model-id case was
        # always in ``namespace``; widening it to ``free_names`` admits an observation-layer
        # nuisance -- a free parameter that is *not* a model entity, e.g. an observableParameters
        # scale/offset substituted into the observableFormula (ADR-0044).
        allowed = namespace | free_names

        models = []                 # constant measurement models -> pre-materialized layer
        per_measurement = {}        # row-varying ones -> bound per data point in the objective
        for obs_id, formula in specs:
            # A derived SBML entity is declared in the model (so it would pass the namespace check
            # if it were not excluded) but has no value of its own, so it cannot be resolved as a
            # symbol at fit time. Inline it instead: substitute its defining RHS down to the
            # species/parameters it is computed from (recursively), so
            # `observable: Epo_cells, formula: Epo_cells` just works -- the D2D convenience
            # observable IS an assignment rule (#465, the option-2 successor to #464's
            # reconstruct-from-species rejection), and an observable over a parameter an
            # initialAssignment derives scores the value the model actually starts from instead of
            # a stale declared attribute (#795). A formula naming no derived entity is returned
            # verbatim; one that cannot be resolved (untranslatable MathML, a cyclic dependency, or
            # an initial assignment over something that moves) raises a pointed error here at
            # load, not late in materialize.
            if derived:
                formula = inline_derived_symbols(formula, derived, observable_id=obs_id)
            # A surviving per-measurement placeholder marks a row-varying scale/offset (ADR-0045):
            # its token differs per data row, so it is bound per data point, NOT pre-materialized.
            # Admit the placeholder symbol(s) to the allowed set so the rest validates fail-fast.
            placeholders = set(_MEASUREMENT_PLACEHOLDER.findall(formula))
            allowed_here = allowed | placeholders
            # Fail fast at load: parse + validate the formula's free symbols against the allowed
            # set (a pointed PybnfError on an unknown symbol / missing petab extra). The callable
            # is rebuilt lazily at eval time (dropped across pickling), so this is a validation
            # pass, not the runtime compile -- but its free-symbol list records which free
            # parameters the model reads from the PSet (the nuisances above).
            _func, names = compile_petab_formula(
                formula, allowed_here,
                detail=(f"Measurement model '{obs_id}': allowed symbols are the model's "
                        f"species/parameters/observables/functions, the fit's free "
                        f"parameters {sorted(allowed)}, and any row-varying placeholder."))
            # The placeholder tokens are per-row nuisances (collected from the sidecar, ADR-0045),
            # not always-present PSet names; only the non-placeholder free symbols are nuisances.
            self._measurement_free_params |= (set(names) - placeholders) & free_names
            if placeholders:
                per_measurement[obs_id] = PerMeasurementModel(
                    obs_id, formula, allowed_here, constants)
            else:
                models.append(MeasurementModel(obs_id, formula, allowed, constants))
        self.obj.measurement = MeasurementLayer(models)
        if per_measurement:
            self._attach_per_measurement_models(per_measurement)
        logger.debug("Built measurement-model layer with %d model(s) + %d per-measurement: %s",
                     len(models), len(per_measurement),
                     [m.observable_id for m in models] + sorted(per_measurement))

    def _attach_per_measurement_models(self, per_measurement):
        """Register the row-varying measurement models on the objective (ADR-0045).

        A :class:`~pybnf.measurement.PerMeasurementModel` is bound per data point in the
        objective's prediction step (``_prediction``), which only the per-point objfuncs (the
        :class:`~pybnf.objective.SummationObjective` family -- least-squares + the likelihoods)
        have. The column-joint ``kl`` / ``wasserstein`` (a
        :class:`~pybnf.objective.ColumnSummationObjective`) score a whole column's shape at once
        and have no per-point seam, so a row-varying observable scale has no meaning there --
        raise rather than silently drop it.

        Two settings replace or skip that step, and scored the column without its per-row
        factor (#820): ``time_error``, which integrates over the simulated column, and
        ``cumulative``, which the per-row model takes the place of.
        """
        from .measurement.time_error import MarginalizedTimeObjective
        from .objective import SummationObjective
        if not isinstance(self.obj, SummationObjective):
            raise NotImplementedError(
                f"A row-varying observableParameters scale/offset (a per-measurement measurement "
                f"model, ADR-0045) is bound per data point in the objective's prediction step, "
                f"which the column-joint objective '{type(self.obj).__name__}' (kl / wasserstein) "
                f"does not have. Use a per-point objective (chi_sq, sos, laplace, ...).")
        names = ', '.join(sorted(per_measurement))
        if isinstance(self.obj, MarginalizedTimeObjective):
            raise PybnfError(
                'a per-measurement observable formula is not supported with time_error',
                f"The measurement formula of {names} reads a per-measurement value "
                f"(observableParameter...), which belongs to one data point. time_error integrates "
                f"each data point over the whole simulated column and would leave that value out "
                f"of the score (#820).",
                hint="Remove 'time_error', or use a formula with the same parameters for every "
                     "data point.")
        cumulative = sorted(col for col in per_measurement if self.obj._is_cumulative(col))
        if cumulative:
            raise PybnfError(
                "a per-measurement observable formula is not supported with 'cumulative'",
                f"{', '.join(cumulative)} has a measurement formula that reads a per-measurement "
                f"value (observableParameter...) and is also declared 'cumulative'. The formula "
                f"is evaluated at one simulated row, so the counts would not be differenced "
                f"(#820).",
                hint="Remove 'cumulative', or use a formula with the same parameters for every "
                     "data point.")
        self.obj._per_measurement_models = per_measurement

    def _load_prediction_noise(self):
        """Classify each prediction-dependent noise source and validate it (ADR-0075).

        A ``noise_model <obs> = <family>, <param> = prediction_formula <expr>`` line builds a
        :class:`~pybnf.noise.PredictionFormulaSigma`: an expression whose σ scales with the
        simulated output (a combined additive+proportional error model ``σ_abs + σ_rel * y``).
        Which of its symbols are **free-parameter coefficients** (the estimated nuisances,
        resolved from the PSet) vs **model entities** (columns read from the current
        simulation) is model-namespace dependent, so it is settled here at load -- after the
        objective and variables are built and the model namespace is available (the same source
        the measurement layer uses), before the free-parameter orphan check.

        Each formula is validated against the model namespace u the declared free parameters
        (``compile_petab_formula`` -- a pointed error on an unknown symbol / missing petab
        extra, so an undeclared coefficient is caught cleanly here rather than at eval), then
        its free-parameter symbols are recorded on the source (``set_param_names``) so they
        surface through ``required_free_noise_params`` to the orphan check as legitimate
        nuisances. Edition-gated (>= 2); a no-op when no prediction_formula source is declared.
        """
        sources = self._prediction_noise_sources()
        if not sources:
            return
        ed = edition.resolve_edition(self.config.get('edition'))
        edition.require_edition(
            ed, 2, "a prediction-dependent 'sigma = prediction_formula <expr>' noise source")
        from .petab.formula import compile_petab_formula, inline_derived_symbols
        namespace, _constants, derived = self._model_expression_namespace()
        free_names = {v.name for v in self.variables}
        allowed = namespace | free_names
        for label, src in sources:
            # A prediction noise formula reads the same model namespace as a measurement formula,
            # so a derived SBML entity has to be inlined here too. Without this the sibling layers
            # disagree: the same symbol works in `observable:` and is rejected as unknown in
            # `sigma = prediction_formula` (#465 for a rule target, #795 for an initialAssignment).
            if derived:
                src.formula = inline_derived_symbols(
                    src.formula, derived, observable_id=label,
                    feature='A prediction_formula noise model')
            # Validate every symbol is a model entity or a declared free parameter, and adopt the
            # compiler's canonical ordering (the callable is rebuilt lazily worker-side, dropped
            # across pickling -- this is the validation pass, ADR-0036 §5).
            _func, names = compile_petab_formula(
                src.formula, allowed,
                detail=(f"Prediction-dependent noise for {label}: allowed symbols are the "
                        f"model's species/parameters/observables/functions and the fit's free "
                        f"parameters {sorted(allowed)}."),
                feature='A prediction_formula noise model')
            param_names = set(names) & free_names       # the estimated coefficient nuisances
            model_entities = set(names) - free_names    # ⊆ namespace (compile validated it)
            if not model_entities:
                raise PybnfError(
                    f"Prediction-dependent noise for {label} references no model output "
                    f"({src.formula!r}): its σ does not depend on the simulation, so use the "
                    f"'formula' source (an expression over free parameters), not "
                    f"'prediction_formula' (ADR-0075).")
            src.set_param_names(param_names)
            src.names = names
        logger.debug("Classified %d prediction-dependent noise source(s)", len(sources))

    def _prediction_noise_sources(self):
        """The ``(label, PredictionFormulaSigma)`` pairs on the objective -- the whole-fit
        default sources and every per-observable ``noise_model`` override (ADR-0075). Empty
        for a job with no prediction_formula source (the common case)."""
        from .noise import PredictionFormulaSigma
        obj = self.obj
        found = []
        if hasattr(obj, '_default_sources'):
            for src in obj._default_sources().values():
                if isinstance(src, PredictionFormulaSigma):
                    found.append(('the whole-fit noise model', src))
        for col, (_family, srcs) in getattr(obj, 'overrides', {}).items():
            for src in srcs.values():
                if isinstance(src, PredictionFormulaSigma):
                    found.append((f"observable '{col}'", src))
        return found

    def _model_expression_namespace(self):
        """The union expression namespace + fixed-constant snapshot across the job's models,
        read from the model files directly (stdlib, simulator-free -- the same source the
        importer uses): the BNGL ``ParamList`` (parameters u observables u functions) for a
        ``.bngl`` model, species u parameters u compartments for a ``.xml`` SBML model
        (ADR-0026/0036).

        An Antimony (``.ant``) model is converted to SBML at load (the same
        ``antimony.getSBMLString`` the model loader uses) and shares the SBML branch, so its
        species/parameter namespace is available to a measurement formula exactly as for a
        ``.xml`` model -- ``.ant`` and ``.xml`` are interchangeable everywhere else, and a
        formula over a ``.ant`` model's species must not be rejected as "not a known model
        entity" just because the namespace was built by parsing the file as BNGL (#463).

        Returns ``(namespace_symbols, constants, derived)``, where ``derived`` maps every SBML
        entity the model file defines in terms of others to a ``DerivedSymbol``: an
        assignment-rule variable, which is algebraically computed at every step (#465), and a
        parameter or compartment an ``initialAssignment`` derives, whose declared attribute is a
        placeholder the model never starts from (#795). Neither can be resolved as a symbol at
        ``materialize``, so both are **excluded** from ``namespace_symbols``, and ``derived`` lets
        the loader **inline** a formula that references one down to the entities it is computed
        from."""
        namespace = set()
        constants = {}
        derived = {}
        for mf in self.config['models']:
            ent = self._model_entities(mf)
            if mf.endswith(('.xml', '.ant')):
                namespace |= ent.namespace_symbols
                constants.update(ent.constants)
                derived.update(ent.derived_symbols)
            else:  # .bngl -- the BNGL ParamList (parameters u observables u functions)
                namespace |= (set(ent.parameters) | set(ent.observable_names)
                              | set(ent.function_names))
                for name, rhs in ent.parameters.items():
                    try:
                        constants[name] = float(rhs)
                    except (TypeError, ValueError):
                        pass  # an expression-valued parameter is not a numeric constant
        return namespace, constants, derived

    def _model_entities(self, mf):
        """The named entities of model file ``mf``, read from the file: a
        :class:`~pybnf.petab._sbml.SbmlEntities` for an SBML or Antimony model, else a
        :class:`~pybnf.petab._bngl.BnglEntities`. Each file is read once per configuration."""
        from ._bngl_parameters import read_bngl_file
        from .petab._bngl import parse_model as parse_bngl
        from .petab._sbml import parse_model as parse_sbml
        if mf not in self._entities_read:
            if mf.endswith(('.xml', '.ant')):
                text = Path(self._absolute(mf)).read_text(encoding='utf-8', errors='replace')
                if mf.endswith('.ant'):
                    # Convert Antimony -> SBML text the same way the model loader does, so the
                    # SBML scanner sees the model's species/parameters (#463). A .ant model
                    # already needs the antimony package to run at all, so requiring it to
                    # validate a .ant measurement formula is consistent.
                    from .bngsim_antimony_model import _antimony_text_to_sbml_text
                    text = _antimony_text_to_sbml_text(text, self._absolute(mf))
                self._entities_read[mf] = parse_sbml(text)
            else:
                # Read keeping a lone \r, which BNG2.pl does not read as a line break (#1097).
                self._entities_read[mf] = parse_bngl(read_bngl_file(self._absolute(mf)))
        return self._entities_read[mf]

    def _load_simulators(self):

        model_types = set([type(m) for m in self.models.values()])

        # For each model type that exists in the run, check that the simulator is available, and pass the simulator
        # path to the appropriate Model subclass
        if BNGLModel in model_types:
            if self.config['bng_command'] == '':
                raise PybnfError('The location of the BioNetGen simulator (BNG2.pl) is not specified. Please set the '
                                 '"bng_command" configuration key to the location of the file BNG2.pl, or set the '
                                 'BNGPATH environmental variable to the folder containing BNG2.pl.\n'
                                 'If BioNetGen is not yet installed, please refer to installation instructions at '
                                 'https://lanl.github.io/PyBNF/installation.html#bionetgen')
            elif re.search(r'BNG2.pl', self.config['bng_command']) is None:
                raise PybnfError('The specified "bng_command" parameter in the configuration file must include the script '
                                 'name at the end of the path (e.g. /path/to/BNG2.pl)')
            else:  # check to make sure BNG2.pl is available
                try:
                    logger.info('Checking to make sure bng_command is appropriately set')
                    cmd = [self.config['bng_command'], '-v']
                    if os.name == 'nt':  # Windows
                        cmd = ['perl'] + cmd
                    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT)
                except subprocess.CalledProcessError:
                    #  Occurs on Windows if BNG2.pl is nonexistent, or on Mac/Linux if BNG2.pl exists but crashed
                    raise PybnfError('BioNetGen failed to execute. Please check that "bng_command" parameter in the '
                                     'configuration file points to the BNG2.pl script, or that the BNGPATH environmental '
                                     'variable is set to the folder containing BNG2.pl.\n'
                                     'For help, refer to '
                                     'https://lanl.github.io/PyBNF/installation.html#bionetgen')
                except FileNotFoundError:
                    #  Occurs on Mac/Linux if BNG2.pl is nonexistent.
                    raise PybnfError('The BioNetGen simulator (BNG2.pl) was not found at the specified location. Please set the '
                                     '"bng_command" configuration key to the location of the file BNG2.pl, or set the '
                                     'BNGPATH environmental variable to the folder containing BNG2.pl.\n'
                                     'If BioNetGen is not yet installed, please refer to installation instructions at '
                                     'https://lanl.github.io/PyBNF/installation.html#bionetgen')
        # The CVODE tolerances are positive, and both are bngsim-only (#546): the
        # RoadRunner backend has its own integrator settings, and the BNGL path takes
        # atol/rtol from the actions block, so accepting either key elsewhere would
        # silently do nothing.
        for tol_key in ('sbml_rtol', 'sbml_atol'):
            tol = self.config.get(tol_key)
            if tol is None:
                continue
            if self.config['sbml_backend'] != 'bngsim':
                raise PybnfError(
                    'Config option "{}" is only supported when sbml_backend = bngsim. '
                    'Current sbml_backend is "{}".'.format(tol_key, self.config['sbml_backend'])
                )
            if tol_key == 'sbml_atol':
                # sbml_atol also carries the two derivation opt-ins (#557), so its shape
                # check is parse_atol_setting's -- the same function the model constructor
                # uses, so the two cannot disagree about what a value means. Rejected
                # here, at config load, because the alternative is a ModelError raised
                # once per model after the run has already started.
                try:
                    _, atol_mode, _ = parse_atol_setting(tol)
                except ValueError as exc:
                    raise PybnfError(f'Config option "sbml_atol": {exc}') from exc
                if atol_mode == 'tracking' and not BNGSIM_HAS_TRACKING_ATOL:
                    raise PybnfError(
                        'Config option "sbml_atol = tracking" needs a bngsim whose '
                        'Simulator.run takes a trajectory-following absolute tolerance '
                        '(lanl/bngsim#213, bngsim.TrackingAtol); this build does not have '
                        'one.',
                        'Upgrade bngsim, or state a number (or "auto") instead.')
                continue
            # Finite as well as positive: the conf grammar's number token also matches
            # ``inf`` (an open truncation side, ADR-0047), so ``sbml_rtol = inf`` parses to
            # a float that clears a bare ``> 0`` and then reaches CVODE as a relative
            # tolerance that turns error control off.
            if not np.isfinite(tol) or tol <= 0.:
                raise PybnfError(
                    f'Config option "{tol_key}" must be a finite positive number; got {tol}.')
        # Check that the integrator is valid
        if self.config['sbml_backend'] == 'bngsim':
            bngsim_integrators = ('cvode', 'gillespie')
            if self.config['sbml_integrator'] not in bngsim_integrators:
                raise PybnfError(
                    'Config option "sbml_backend = bngsim" supports sbml_integrator in {}; got {}.'.format(', '.join(bngsim_integrators), self.config['sbml_integrator'])
                )
        else:
            integrators = ('cvode', 'euler', 'rk4', 'gillespie')
            if self.config['sbml_integrator'] not in integrators:
                raise PybnfError('Invalid sbml_integrator {}. Options are: {}.'.format(self.config['sbml_integrator'],
                                                                                   ', '.join(integrators)))
            if self.config['sbml_integrator'] == 'euler':
                # Roadrunner's euler integrator needs libroadrunner 1.5.1, which the declared
                # floor (2.5.0, #1023) now guarantees, so no run-time version check is needed.
                print1('Warning: "sbml_integrator = euler" can be numerically unstable. Confirm that your model is '
                       'producing reasonable output.')
            if self.config.get('sbml_ssa_strict', 1) != 1:
                raise PybnfError(
                    'Config option "sbml_ssa_strict" is only supported when sbml_backend = bngsim. '
                    'Current sbml_backend is "{}".'.format(self.config['sbml_backend'])
                )

    def _load_actions(self):

        for (key, ActionType) in (('time_course', TimeCourse), ('param_scan', ParamScan)):
            # Iterate through all time courses and param scans included in the config dict, create the corresponding
            # Action objects, and add them to the appropriate model(s).
            for action_dict in self.config[key]:
                if 'subdivisions' in action_dict and self.config['sbml_integrator'] != 'euler':
                    print1('Warning: Ignoring "subdivisions" setting because that is only used with sbml_integrator = '
                           'euler')
                if 'model' in action_dict:
                    action = ActionType(action_dict)
                    try:
                        # Model lookup - should work if model name included the extension or not.
                        model_key = self._file_prefix(action_dict['model'], '(bngl|xml|ant)')
                        self.models[model_key].add_action(action)
                    except KeyError:
                        raise PybnfError('{} declared for model {}, but that model was not found.'.format(key, action_dict['model']))
                else:
                    # Apply to all models (hopefully just 1)
                    if len(self.models) > 1:
                        print1(f'Warning: Applying the same {key} action to all models in this fitting run.')
                    for m in self.models:
                        self.models[m].add_action(ActionType(action_dict))

    @staticmethod
    def _file_prefix(ef, ext="exp"):
        return re.sub(r"\."+ext, "", re.split('/', ef)[-1])

    def _load_exp_data(self):
        """
        Loads experimental data files in a nested dictionary keyed on model name, then data prefix
        Also loads constraint files (which at this point are stored in the same structures as the exp files) and stores
        them in a set.
        """
        ed = {}
        csets = set()
        for m in self._data_map:
            ed[m] = {}
            loaded_paths = {}
            for ef in self._data_map[m]:
                if re.search("exp$", ef):
                    try:
                        d = Data(file_name=ef)
                    except FileNotFoundError:
                        raise PybnfError(f'Experimental data file {ef} was not found.')
                    except DuplicateColumnError as err:
                        raise PybnfError(f'Parsing data file {ef}. {err.args[0]}')
                    prefix = self._file_prefix(ef)
                    if prefix in ed[m]:
                        prev_ef = loaded_paths[prefix]
                        raise PybnfError(
                            f"Duplicate data suffix '{prefix}' for model '{m}' ({prev_ef} and {ef})",
                            f"Model '{m}' lists two experimental data files with the same suffix "
                            f"'{prefix}': '{prev_ef}' and '{ef}'. Legacy model/mutant lines key "
                            f"data by filename stem, so '{ef}' would silently overwrite '{prev_ef}'.",
                            "Give each .exp file a distinct filename matching its simulation suffix, "
                            "or use edition = 2 'experiment: <name>, data: file1.exp, file2.exp' "
                            "to combine replicates.")
                    ed[m][prefix] = d
                    loaded_paths[prefix] = ef
                else:
                    cs = ConstraintSet(self._file_prefix(m, '(bngl|xml|ant)'), self._file_prefix(ef, '(con|prop)'))
                    try:
                        cs.load_constraint_file(ef, scale=self.config['constraint_scale'],
                                                qualitative_loss=self.config['qualitative_loss'],
                                                qualitative_scale=self._qualitative_scale_param())
                    except FileNotFoundError:
                        raise PybnfError(f'Constraint file {ef} was not found')
                    csets.add(cs)
        return ed, csets

    def _check_actions(self):
        mapping = dict()
        for model in self.models.values():
            suffs = set(model.get_suffixes())
            efs_per_m = {self._file_prefix(ef) for ef in self.config[model.file_path] if re.search(r"\.exp$", ef)}
            if not efs_per_m <= suffs:
                for ef in efs_per_m:
                    if ef not in suffs:
                        raise UnmatchedExperimentalDataError(f"Action not specified for '{ef}.exp'",
                              f"You specified that model {model.name} corresponds to data file {ef}.exp, but I can't find the "
                              f"corresponding action in the model file or config file. One of the actions in {model.file_path} "
                              f"needs to include the argument 'suffix=>\"{ef}\" ', or your config file needs to include "
                              f"an action with the suffix {ef}.")
            logger.debug(f'Model {model.name} was mapped to {efs_per_m}')
            mapping[model.name] = efs_per_m
        return mapping

    def _load_obj_func(self):
        """Build the objective function, honoring the edition-gated objective surface
        (ADR-0031).

        * **Legacy edition** (no ``edition`` / implicit edition 1): the historical
          ``objfunc`` key selects a registered objective, byte-identical to before; a
          modern key, if named, errors with the edition it needs (``require_edition``).
        * **Modern edition** (``edition >= 2``): ``objfunc`` is rejected as legacy
          syntax, and the objective is named through exactly one of the three modern
          keys -- ``objective`` (a per-point named token desugaring to a noise model, or
          the bare ``score`` passthrough), a whole-fit ``noise_model`` line, or
          ``profile_objective`` (column-joint) -- with **no implicit default**.

        A shared tail applies the whole-fit ``noise_location`` default and warns when a
        ``neg_bin`` resolves to the modern median centering implicitly (median is the
        universal default baked into every family's constructor; ADR-0031).
        """
        ed = edition.resolve_edition(self.config.get('edition'))
        user_objfunc = getattr(self, '_user_objfunc', 'objfunc' in self.config)
        has_objective = self.config.get('objective') is not None
        has_profile = self.config.get('profile_objective') is not None
        has_whole_noise = ('noise_model', None) in self.config
        has_per_obs_noise = any(isinstance(k, tuple) and k[0] == 'noise_model' and k[1] is not None
                                for k in self.config)

        if edition.is_modern(ed):
            if user_objfunc:
                raise UnknownObjectiveFunctionError(
                    'objfunc is legacy syntax',
                    f"Config key 'objfunc' is legacy (edition 1) syntax and is not available under "
                    f"edition {ed}. Name the objective with the modern surface instead: "
                    f"'objective = <name>' (a per-point noise model, or 'score'), "
                    f"'noise_model = <family>, ...' (whole-fit per-point), or "
                    f"'profile_objective = <name>' (column-joint).")
            selected = [name for name, present in
                        (('objective', has_objective), ('noise_model', has_whole_noise),
                         ('profile_objective', has_profile)) if present]
            if not selected:
                raise UnknownObjectiveFunctionError(
                    'No objective specified',
                    f"Under edition {ed} the objective must be named explicitly (there is no "
                    f"implicit default). Set exactly one of: 'objective = <name>', "
                    f"'noise_model = <family>, ...', or 'profile_objective = <name>'.")
            if len(selected) > 1:
                raise UnknownObjectiveFunctionError(
                    'Multiple objective keys specified',
                    f"Specify exactly one global objective; got {', '.join(selected)}. "
                    f"(Per-observable 'noise_model <obs> = ...' overrides are separate and may "
                    f"accompany 'objective' or a whole-fit 'noise_model'.)")
            if has_profile:
                if has_per_obs_noise:
                    raise UnknownObjectiveFunctionError(
                        'profile_objective cannot take per-observable noise_model overrides',
                        f"profile_objective = {self.config['profile_objective']} is a column-joint "
                        f"objective; per-observable 'noise_model <obs> = ...' overrides apply only to "
                        f"a per-point objective ('objective' or a whole-fit 'noise_model').")
                obj = objective.build_profile_objective(self.config, self.config['profile_objective'])
            elif has_objective:
                obj = objective.build_named_objective(self.config, self.config['objective'])
            else:
                obj = objective.build_whole_fit_noise_objective(self.config)
        else:
            # Legacy edition: a modern key, if named, must opt into the edition first
            # (require_edition raises at edition 1, naming the key and the fix).
            if has_objective:
                edition.require_edition(ed, 2, "the 'objective' key")
            if has_profile:
                edition.require_edition(ed, 2, "the 'profile_objective' key")
            if has_whole_noise:
                edition.require_edition(ed, 2, "a whole-fit 'noise_model = <family>, ...' line")
            # The historical objfunc path. Cross-config requirement check stays in
            # config (not the registry, which holds only the construction recipe):
            # neg_bin cannot be built without its r parameter.
            objfunc = self.config['objfunc']
            if objfunc == 'neg_bin' and 'neg_bin_r' not in self.config:
                raise UnknownObjectiveFunctionError("Objective function neg_bin cannot be defined "
                                                    "without configuration neg_bin_r defined")
            entry = OBJFUNC_REGISTRY.get(objfunc)
            if entry is None:
                raise UnknownObjectiveFunctionError(f"Objective function {objfunc} not defined",
                      f"Objective function {objfunc} is not defined. Valid objective function choices "
                      "are: chi_sq, chi_sq_dynamic, lognormal, laplace, sos, sod, norm_sos, "
                      "ave_norm_sos, neg_bin, neg_bin_dynamic, kl, direct_pass")
            # Uniform construction (ADR-0011): every objective builds itself from the
            # config via its from_config classmethod -- no per-objfunc recipe.
            obj = entry.cls.from_config(self.config)

        # Per-observable ``noise_model <obs> = ...`` lines are only read by LikelihoodObjective
        # subclasses (#825). Legacy non-likelihood objfuncs (sos, sod, norm_sos, ave_norm_sos,
        # kl, direct_pass) and modern non-likelihood objectives (score, expression, callable,
        # analytical targets) would silently ignore them.
        if has_per_obs_noise and not isinstance(obj, objective.LikelihoodObjective):
            obs_names = sorted(k[1] for k in self.config
                               if isinstance(k, tuple) and k[0] == 'noise_model'
                               and k[1] is not None)
            raise UnknownObjectiveFunctionError(
                'per-observable noise_model overrides require a likelihood objective',
                f"Per-observable 'noise_model <obs> = ...' override(s) ({', '.join(obs_names)}) "
                f"are only supported for a likelihood (per-point noise-model) objective, not "
                f"'{type(obj).__name__}'. Use a likelihood objective (edition = 2 with "
                f"'objective = ...' or 'noise_model = ...', or legacy chi_sq / lognormal / "
                f"laplace / neg_bin), or remove the per-observable noise_model line(s).")

        # Measurement-time uncertainty (ADR-0112, #587): a ``time_error`` clause on the
        # noise_model line marginalizes the latent sampling time out of the likelihood. Parsed
        # under its own ('time_error', observable) structural key, so it is read here and swaps
        # the built per-point objective for a MarginalizedTimeObjective (lazy import, avoiding a
        # config<->measurement cycle). No key -> exact no-op. Named off the class (not ``self``)
        # so the ``_load_obj_func`` no-self test idiom (a SimpleNamespace) still works.
        obj = Configuration._maybe_marginalize_time(self.config, obj, ed)

        # Whole-fit default location (ADR-0024): the mean/median interpretation of the
        # prediction, applied to a per-point objective's default noise model
        # (per-observable noise_model location fields override it).
        location = self.config.get('noise_location')
        if location is not None:
            if location not in objective._NOISE_LOCATIONS:
                raise PybnfError(
                    f"noise_location must be 'mean' or 'median', not {location!r}.")
            if not isinstance(obj, objective.LikelihoodObjective):
                raise UnknownObjectiveFunctionError(
                    "noise_location is only meaningful for a likelihood (per-point noise-model) "
                    "objective (normal/lognormal/laplace/neg_bin/...); the selected objective has "
                    "no noise model whose location can be set.")
            obj.set_default_location(location)
        if edition.is_modern(ed) and isinstance(obj, objective.LikelihoodObjective):
            # The universal default centering is the median (ADR-0031), baked into every
            # family's constructor -- so no flip is needed here. The location-scale
            # families are byte-identical at the median; the one family whose legacy
            # centering was the mean is neg_bin, so a neg_bin that resolves to median
            # *implicitly* (no explicit location) is a number change from legacy and
            # almost always a forgotten 'location = mean'. Warn for it (explicit
            # mean/median is silent).
            scopes = _implicit_median_neg_bin_scopes(self.config, obj, explicit_global=location is not None)
            if scopes:
                logger.warning(
                    f"neg_bin is defaulting to median centering under edition {ed} for "
                    f"{', '.join(scopes)} (ADR-0031); its legacy default was the mean. Set "
                    f"'location = mean' (or 'noise_location = mean' for the whole fit) to keep "
                    f"mean centering, or '= median' to silence this warning.")

        # The explicit per-observable cumulative->incident prediction transform (ADR-0051,
        # #418): differences a declared column's cumulative counts to per-interval increments
        # in the objective's prediction step. Family-independent -- it attaches to any per-point
        # objective (the SummationObjective family) regardless of the noise family, the
        # generalization of neg_bin_dynamic's legacy `_Cum` substring. Bound per data point in
        # `_prediction`, which the column-joint kl / wasserstein lack, so raise rather than
        # silently drop it (mirrors `_attach_per_measurement_models`).
        cumulative_cols = objective._build_cumulative_cols(self.config)
        if cumulative_cols:
            if ('time_error', None) in self.config:
                # Not only for the marginal-time objective: 'sigma_t = fix_at 0' keeps the
                # ordinary one, but the experiment is still simulated on the dense grid.
                raise UnknownObjectiveFunctionError(
                    'cumulative is not supported with time_error',
                    f"The cumulative->incident prediction transform "
                    f"({', '.join(sorted(cumulative_cols))}) cannot be combined with time_error, "
                    f"whatever its sigma_t. It subtracts the count of the simulated row before, "
                    f"and a time_error experiment is simulated on a dense grid of times, so the "
                    f"result would be the increase over one step of that grid, not over the time "
                    f"between two data points (#820). Remove 'cumulative' or remove "
                    f"'time_error'.")
            if not isinstance(obj, objective.SummationObjective):
                raise UnknownObjectiveFunctionError(
                    'cumulative is not available for a column-joint objective',
                    f"The cumulative->incident prediction transform (#418) is applied per data "
                    f"point in the objective's prediction step, which the column-joint objective "
                    f"'{type(obj).__name__}' (kl / wasserstein) does not have. Declare 'cumulative' "
                    f"only with a per-point objective (chi_sq, sos, laplace, neg_bin, ...).")
            obj._cumulative_cols = cumulative_cols
        return obj

    def _check_bootstrap_resamples(self):
        """Refuse a ``bootstrap`` that would refit the same data in every replicate.

        A replicate is resampled only through the per-point weights that
        ``pybnf._run_bootstrapping`` draws on ``exp_data``, so a fit whose score never reads
        them gives N refits of the full data set, and a spread that is optimizer noise:

        * ``objective = expression`` / ``callable`` keep their data out of ``exp_data`` (#1015);
        * ``objective = score`` (legacy ``direct_pass``), an analytical target included, passes
          the model's own score through and reads no data;
        * a column-joint objective (``kl``, ``wasserstein``) scores whole columns (#822);
        * a fit to constraints alone has no data points, and constraints are not resampled.

        A sampler is left to :meth:`check_bootstrap_supported`, which refuses every bootstrap
        when the run starts: a finished sampler run is read back by loading its configuration.
        """
        n_boot = self.config.get('bootstrap') or 0
        if n_boot <= 0:
            return
        entry = FIT_TYPE_REGISTRY.get(self.config['fit_type'])
        if entry is not None and entry.family == 'sampler':
            return
        from .analytical_model import CallableModel, ExpressionModel
        kinds = {type(model) for model in self.models.values()}
        if any(issubclass(kind, ExpressionModel) for kind in kinds):
            what, why = 'objective = expression', 'an expression objective does not read'
        elif any(issubclass(kind, CallableModel) for kind in kinds):
            what, why = 'objective = callable', 'cannot be applied to a user-supplied callable'
        elif isinstance(self.obj, objective.DirectPassObjective):
            what = ('an objective that passes a score through (objective = score, direct_pass or '
                    'an analytical target)')
            why = 'such an objective does not read'
        elif isinstance(self.obj, objective.ColumnSummationObjective):
            what = 'a column-joint objective (profile_objective = kl or wasserstein, objfunc = kl)'
            why = 'an objective that scores a whole column at once does not read'
        elif not any(self.exp_data.values()):
            what = 'a fit with no experimental data'
            why = ('has nothing to act on here: this fit has only constraints, which are not '
                   'resampled')
        else:
            return
        raise PybnfError(
            f"bootstrap is not supported for {what}",
            f"bootstrap = {n_boot} is not supported for {what}. A bootstrap replicate resamples "
            f"the experimental data by giving each data point a weight, which {why}, so every "
            f"replicate would refit the same data and the spread between them would not measure "
            f"the uncertainty of the fit.",
            "Remove 'bootstrap', or fit experimental data with a per-point objective (such as "
            "chi_sq or sos).")

    def _check_per_observable_names(self):
        """Verify that every per-observable ``noise_model <obs>`` and ``cumulative`` directive
        names a column that at least one experimental data file has to score (#818).

        Without this check a mistyped observable name (even differing only in case) silently
        matches nothing and leaves the real column scored with the default noise model / raw
        cumulative counts. A column named by ``output_noise_trajectory`` needs no data: its
        counts are drawn from its own noise model, ``cumulative`` flag included
        (``Adaptive_MCMC._noise_draw_spec``), which checks that the simulation has the column.
        """
        # A 'cumulative' flag is on a noise_model line, whose own key is stored beside it.
        named = sorted(k[1] for k in self.config
                       if isinstance(k, tuple) and k[0] == 'noise_model' and k[1] is not None)
        if not named:
            return
        scored = {c for m, model_data in self.exp_data.items() for d in model_data.values()
                  for c in self._scored_columns_of(m, d)}
        drawn = set(self.config.get('output_noise_trajectory') or ())
        for obs in named:
            if obs not in scored | drawn:
                raise PybnfError(
                    f"Per-observable noise_model '{obs}' matches no data column",
                    f"'noise_model {obs} = ...' names observable '{obs}', which does not match any "
                    f"scored column in the experimental data (available columns: "
                    f"{', '.join(sorted(scored)) or '(none)'}). Check for a typo or case mismatch "
                    f"(#818). If '{obs}' is right and this fit has no data for it, the line has "
                    f"no effect: remove it.")

    def _refuse_time_error_noise(self):
        """Refuse a noise scale or family that the marginal-time likelihood cannot integrate
        (#820). Each of these loaded, and then failed at every evaluation of the fit. A column
        with no reading is never scored, so its noise model is not judged."""
        from .measurement.time_error import MarginalizedTimeObjective
        if not isinstance(self.obj, MarginalizedTimeObjective):
            return
        for m, model_data in self.exp_data.items():
            for d in model_data.values():
                for column in sorted(self._scored_columns_of(m, d)):
                    if not has_no_observed_value(d[column]):
                        self.obj.refuse_unsupported_noise(column)

    def _check_measurement_params(self):
        """Cross-check ``measurement_params:`` tables against noise and measurement-model
        placeholders in both directions (#958).

        * Forward: every ``(column, placeholder)`` in an experiment's ``measurement_params``
          must be on a scored column and referenced by that column's
          :class:`~pybnf.noise.PerMeasurementFormulaSigma` or
          :class:`~pybnf.measurement.PerMeasurementModel`. The column may be one that only
          another experiment scores, if that experiment names the same file.
        * Reverse: every placeholder referenced by a column's noise source or measurement model
          must be bound in ``measurement_params`` for every experiment that scores that column
          (with at least one non-NaN measurement).
        """
        from .noise import PerMeasurementFormulaSigma
        spec_for = getattr(self.obj, '_spec_for', None)
        pm_models = getattr(self.obj, '_per_measurement_models', None) or {}

        def _expected_placeholders(col):
            expected = set()
            if spec_for is not None:
                _family, sources = spec_for(col)
                for source in sources.values():
                    if isinstance(source, PerMeasurementFormulaSigma):
                        expected |= source.placeholders()
            if col in pm_models:
                expected |= pm_models[col].placeholders()
            return expected

        file_of = {}
        for name, key in getattr(self, '_experiment_data_keys', {}).items():
            named = self.config.get(('experiment', name), {}).get('measurement_params')
            if named:
                file_of[key] = os.path.realpath(self._absolute(named))
        scored_with = {}                    # file -> the columns that its experiments score
        for (m, exp_name), mp_file in file_of.items():
            if exp_name in self.exp_data.get(m, {}):
                scored_with.setdefault(mp_file, set()).update(
                    self._scored_columns_of(m, self.exp_data[m][exp_name]))
        for m, model_data in self.exp_data.items():
            for exp_name, d in model_data.items():
                table = getattr(d, 'measurement_params', None) or {}
                scored_cols = self._scored_columns_of(m, d)
                readable = scored_with.get(file_of.get((m, exp_name)), scored_cols)
                # Forward: every (column, placeholder) in measurement_params must be read.
                for col in sorted(table):
                    by_ph = table[col]
                    if col not in readable:
                        phs = ', '.join(sorted(by_ph))
                        raise PybnfError(
                            f"Unused measurement_params column '{col}' in experiment '{exp_name}'",
                            f"Experiment '{exp_name}': measurement_params specifies placeholder(s) "
                            f"({phs}) for column '{col}', but no experiment that names this "
                            f"file has data for an observable of that name (scored columns: "
                            f"{', '.join(sorted(readable)) or '(none)'}).")
                    expected = _expected_placeholders(col)
                    for ph in sorted(by_ph):
                        if ph not in expected:
                            raise PybnfError(
                                f"Unused measurement_params placeholder '{ph}' for '{col}' "
                                f"in experiment '{exp_name}'",
                                f"Experiment '{exp_name}': measurement_params specifies "
                                f"placeholder '{ph}' for column '{col}', but neither the noise "
                                f"model nor any measurement formula for '{col}' reads '{ph}' "
                                f"(expected placeholders: "
                                f"{', '.join(sorted(expected)) or '(none)'}). Remove the unused "
                                f"measurement_params entry, or reference '{ph}' in a "
                                f"'sigma = formula ...' / 'observable: {col}, formula: ...' line.")
                # Reverse: every placeholder referenced on a scored column must be bound.
                for col in sorted(scored_cols):
                    expected = _expected_placeholders(col)
                    if not expected:
                        continue
                    if has_no_observed_value(d[col]):
                        continue
                    bound = table.get(col) or {}
                    for ph in sorted(expected):
                        if ph not in bound:
                            raise PybnfError(
                                f"Missing measurement_params binding for placeholder '{ph}' of "
                                f"'{col}' in experiment '{exp_name}'",
                                f"Experiment '{exp_name}': column '{col}' references "
                                f"per-measurement placeholder '{ph}' in its noise model or "
                                f"measurement formula, but this experiment does not bind '{ph}' "
                                f"for '{col}' in a 'measurement_params:' file (bound placeholders "
                                f"for '{col}': {', '.join(sorted(bound)) or '(none)'}).")

    #: Gradient fit types the marginal-time objective still cannot serve, each for its own reason
    #: (phase 2 lifted ``lbfgs`` / ``gntr``; ADR-0113). ``trf`` needs an *exact least-squares
    #: residual*, which ``−log z_k`` (the log of an integral) never is; ``hmc`` is PyBNF's
    #: JAX/analytic-model NUTS path, which does not consume the bngsim forward-sensitivity tensor
    #: the marginal-time gradient rides; ``ms`` (multiple shooting) is the ``shooting/``
    #: transcription layer with its own gradient assembly, not wired to a marginal-time objective.
    _TIME_ERROR_GRADIENT_UNSUPPORTED = frozenset({'trf', 'hmc', 'ms'})

    #: The per-fit-type diagnosis + redirect for the still-refused gradient methods above.
    _TIME_ERROR_GRADIENT_REASON = {
        'trf': ("job_type = trf needs an exact least-squares residual, but the marginal-time "
                "objective's per-datum term −log z_k is the log of an integral, never a sum of "
                "squares. Use job_type = lbfgs (the scalar gradient) or gntr (its Gauss-Newton "
                "Fisher), both of which support time_error (ADR-0113)."),
        'hmc': ("job_type = hmc is PyBNF's JAX/analytical-model NUTS sampler, which differentiates "
                "an analytic likelihood rather than the bngsim forward-sensitivity tensor the "
                "marginal-time gradient rides, so it cannot fit a simulator time_error posterior. "
                "Use a gradient-free sampler (dream / mh) for uncertainty, or job_type = lbfgs / "
                "gntr for a gradient MAP fit (ADR-0113)."),
        'ms': ("job_type = ms (multiple shooting) is a trajectory-transcription optimizer with its "
               "own gradient assembly, not wired to the marginal-time objective. Use job_type = "
               "lbfgs or gntr for a gradient time_error fit (ADR-0113)."),
    }

    @staticmethod
    def _maybe_marginalize_time(config, obj, ed):
        """Swap ``obj`` for a marginal-time objective when a ``time_error`` clause is present
        (ADR-0112, #587); otherwise return it unchanged.

        Phase-1 scope and its refusals live here (not in the objective) because they are
        config-level facts -- the edition, the run selector, the interaction with
        ``noise_profiling``, and whether a per-observable clause was used. A ``@staticmethod``
        over ``config`` (not ``self``) so the ``_load_obj_func`` no-self test idiom keeps working.
        """
        time_keys = [k for k in config
                     if isinstance(k, tuple) and k[0] == 'time_error']
        if not time_keys:
            return obj

        edition.require_edition(ed, 2, "the 'time_error' measurement-time marginalization")

        # Per-observable time priors are deferred (phase 1 is whole-fit only): a single time
        # prior applies to every scored column.
        per_obs = sorted(k[1] for k in time_keys if k[1] is not None)
        if per_obs:
            raise UnknownObjectiveFunctionError(
                'a per-observable time_error clause is not yet supported',
                f"time_error was declared per observable ({', '.join(per_obs)}); only a whole-fit "
                f"clause is supported ('noise_model = <family>, ..., time_error = <shape>, "
                f"sigma_t = <source>'). Per-observable time priors are a follow-up (ADR-0112).")
        if ('time_error', None) not in config:
            # Only per-observable keys existed, already rejected above; defensive.
            return obj

        # The integrand is a per-point density integrated over the trajectory, so the objective
        # must be a per-point likelihood -- not a profile / score / expression / callable / target.
        from .objective import LikelihoodObjective
        if not isinstance(obj, LikelihoodObjective):
            raise UnknownObjectiveFunctionError(
                'time_error requires a per-point likelihood objective',
                f"time_error marginalizes a per-observation density p(ȳ_k | y(τ)) over the latent "
                f"time, so it needs a per-point noise-model objective (gaussian / lognormal / "
                f"laplace / ...). The selected objective '{type(obj).__name__}' has no such "
                f"density (a column-joint profile objective, or a score / expression / callable "
                f"target).")

        # Phase 2 (ADR-0113) lifted lbfgs / gntr: the marginal-time objective assembles its own
        # dz_k/dθ by sensitivity-chaining over the stored trajectory (no augmented ODE). The
        # remaining gradient methods each refuse for their own reason (see the table above).
        # The refiner too: it is built only after the search, so a refusal it made then would
        # cost the whole search.
        methods = [('job_type', config.get('fit_type'))]
        if config.get('refine') == 1:
            methods.append(('refine_method', config.get('refine_method')))
        for key, method in methods:
            if method in Configuration._TIME_ERROR_GRADIENT_UNSUPPORTED:
                raise UnknownObjectiveFunctionError(
                    f'{key} = {method} is not supported with time_error',
                    Configuration._TIME_ERROR_GRADIENT_REASON[method].replace(
                        f'job_type = {method}', f'{key} = {method}', 1))

        if config.get('noise_profiling'):
            raise UnknownObjectiveFunctionError(
                'noise_profiling cannot combine with time_error',
                "noise_profiling = 1 *maximizes* a noise scale out (ADR-0108); time_error "
                "*integrates* the latent time out (ADR-0112). Composing the two on the same fit "
                "is ill-defined -- run one or the other.")

        from .measurement.time_error import build_time_error_spec, build_time_error_objective
        prior, sigma_t_source = build_time_error_spec(*config[('time_error', None)])
        return build_time_error_objective(obj, prior, sigma_t_source)

    def _attach_analytic_scale(self):
        """Attach the resolved analytic per-series scaling to the objective (ADR-0066, #479).

        Runs *after* ``_postprocess_normalization`` (unlike ``cumulative``, whose set is read
        straight from the raw parse keys, ``scale`` needs the resolved experiment x observable
        grid), so it keys off the compiled ``config['analytic_scale']`` (``{data_key:
        frozenset(cols)}``). The objective profiles out each declared series' optimal
        multiplicative scale at scoring time (family-appropriate -- geomean for a log family,
        least-squares otherwise), so an overall scale difference between model and arbitrary-unit
        data is not penalized. Like ``cumulative`` it rides the per-point prediction seam, so it
        needs a per-point (``SummationObjective``) objective; a column-joint kl / wasserstein has
        no such seam and is refused."""
        analytic_scale = self.config.get('analytic_scale')
        if not analytic_scale:
            return
        from .measurement.time_error import MarginalizedTimeObjective
        if isinstance(self.obj, MarginalizedTimeObjective):
            raise UnknownObjectiveFunctionError(
                'analytic scale is not supported with time_error',
                "Analytic per-series scaling ('normalization ... = scale', #479) cannot be "
                "combined with time_error marginalization: MarginalizedTimeObjective does not "
                "profile a scale factor inside the time integral (#820). Remove 'scale' (or "
                "declare a free scale parameter in an 'observable: ..., formula: c * ...' "
                "measurement model), or remove 'time_error'.")
        self._refuse_scale_for_a_sampler(analytic_scale)
        if not isinstance(self.obj, objective.SummationObjective):
            raise UnknownObjectiveFunctionError(
                'analytic scale is not available for a column-joint objective',
                f"Analytic per-series scaling ('normalization <obs> = scale', #479) is profiled "
                f"per data point at scoring time, which the column-joint objective "
                f"'{type(self.obj).__name__}' (kl / wasserstein) does not have. Declare 'scale' "
                f"only with a per-point objective (lognormal, chi_sq, sos, ...).")
        self._require_additive_scale(analytic_scale)
        self.obj._analytic_scale = analytic_scale

    def _output_names_of(self, model_name):
        """The names a data column of model ``model_name`` can be scored against: the observables
        and functions of a BNGL model, the species of an SBML or Antimony model, and the
        observables that an ``observable: <id>, formula: ...`` line defines. A BNGL function
        counts even if a legacy action leaves it out of its output (``print_functions=>0``).
        bngsim, but not RoadRunner, also outputs each parameter and compartment that a rate rule
        of an SBML or Antimony model drives."""
        names = {k[1] for k in self.config if isinstance(k, tuple) and k[0] == 'measurement'}
        mf = self._model_files.get(model_name)
        if mf is None:       # an analytical target, which has no file and no named outputs
            return names
        entities = self._model_entities(mf)
        if mf.endswith(('.xml', '.ant')):
            if mf.endswith('.ant') or self.config['sbml_backend'] == 'bngsim':
                names |= entities.rate_rule_names
            return names | entities.species_names
        return (names | entities.observable_names | entities.function_names
                | entities.labelled_function_names)

    def _scored_columns_of(self, model_name, data):
        """The columns of ``data``, an experiment of model ``model_name``, that hold readings of an
        observable: all but the independent variable and the noise columns."""
        return set(data.cols) - self._noise_columns_of(model_name, data) - {data.indvar}

    def _noise_columns_of(self, model_name, data):
        """The columns of ``data``, an experiment of model ``model_name``, that a noise model reads
        as a per-point scale, not as an observable: the ``<obs>_SD`` of every other column
        (:func:`~pybnf.data.sd_companions`), and any column a ``noise_model`` source reads from
        the data, such as ``<obs>_err`` under ``sigma = read_exp_file _err``.

        An ``<obs>_SD`` that is itself the name of an output of the model is no companion: the
        objective scores every data column that the simulation provides
        (:func:`~pybnf.objective._refuse_unmatched_columns`).

        Whole-fit and per-file normalization leave these out. Normalization transforms the
        simulation output, which has no such column, so including one failed every evaluation,
        and the error named a missing simulated column, not the cause (#1030).
        """
        noise = sd_companions(data.cols, data.indvar)
        if noise:
            noise -= self._output_names_of(model_name)
        spec_for = getattr(getattr(self, 'obj', None), '_spec_for', None)
        if spec_for is None:
            return noise
        overrides = getattr(self.obj, 'overrides', {}) or {}
        for column in data.cols:
            if column == data.indvar:
                continue
            _family, sources = spec_for(column)
            for source in sources.values():
                read = source.exp_column(column)
                if read is not None:
                    if read in overrides and read in data.cols:
                        # Read as the noise of `column` and given a noise model of its own as an
                        # observable: two roles for one column, refused here with the cause.
                        # Without an override of its own the same conflict is refused when the
                        # column is first scored (LikelihoodObjective._check_columns), where the
                        # simulated outputs are known (#1030).
                        raise PybnfError(
                            f"Column {read} is both the noise of {column} and an observable",
                            f"The data column {read} is read as the per-point noise of {column} "
                            f"by its noise_model, and also has a noise_model of its own, so it is "
                            f"scored as an observable too. One column cannot be both.",
                            hint=f"Rename the observable, or read the noise of {column} from a "
                                 f"column with a different suffix.")
                    noise.add(read)
        return noise

    def _set_noise_columns(self):
        """Tell each experimental data set which of its columns are noise, so that a bootstrap
        replicate draws from the measured values only (:meth:`~pybnf.data.Data._valid_indices`)."""
        for model_name, by_experiment in self.exp_data.items():
            for data in by_experiment.values():
                data.noise_columns = frozenset(self._noise_columns_of(model_name, data))

    def _refuse_normalized_measurement_columns(self):
        """Refuse normalization of a column that the measurement layer computes (#1030).

        An ``observable: <id>, formula: <expr>`` column (ADR-0036), and a row-varying one
        (ADR-0045), exists only once the objective evaluates the measurement layer during
        scoring. Normalization runs on the simulated data before that, so it cannot find the
        column: every evaluation raised ``KeyError``, was scored as a failed simulation, and
        the fit finished with an objective of ``inf`` everywhere. Refuse the combination here,
        with the cause, rather than let it reach scoring.
        """
        settings = self.config.get('normalization')
        if not isinstance(settings, dict):
            return
        measurement = getattr(self.obj, 'measurement', None)
        computed = {m.observable_id for m in getattr(measurement, 'models', ())}
        computed |= set(getattr(self.obj, '_per_measurement_models', {}) or {})
        if not computed:
            return
        # Per experiment: normalization of one experiment's simulation output never reaches a
        # formula scored only in another, so only a formula column this experiment scores is
        # at risk from what this experiment normalizes.
        from .petab.formula import formula_free_symbols
        models = list(getattr(measurement, 'models', ()))
        models += list((getattr(self.obj, '_per_measurement_models', {}) or {}).values())
        inputs = {
            model.observable_id: set(formula_free_symbols(
                model.formula, feature='An expression observableFormula'))
            for model in models
        }
        normalized, readers = set(), {}
        for by_key in self.exp_data.values():
            for data_key, exp in by_key.items():
                groups = settings.get(data_key)
                if not isinstance(groups, list):
                    continue
                here = set()
                for _transform, columns in groups:
                    here |= set(columns)
                normalized |= here
                # A formula this experiment scores, reading a column it normalizes, is computed
                # from the normalized value, not the model output it names: silently wrong.
                for observable_id, reads in inputs.items():
                    if observable_id in exp.cols:
                        for name in here & reads:
                            readers.setdefault(name, set()).add(observable_id)
        if readers:
            name = sorted(readers)[0]
            users = ', '.join(sorted(readers[name]))
            raise PybnfError(
                f"normalization is set for {name}, which the measurement-layer formula of "
                f"{users} reads",
                f"normalization is set for {name}, and the 'observable: ..., formula: ...' "
                f"line for {users} reads it in an experiment that scores {users}. "
                f"Normalization is applied to the simulation output before the measurement "
                f"layer computes its formulas, so {users} would be computed from the normalized "
                f"{name}, not the model output the formula names.",
                hint=f"Remove the normalization from {name} in that experiment, or normalize "
                     f"inside the formula.")
        refused = computed & normalized
        if not refused:
            return
        names = ', '.join(sorted(refused))
        raise PybnfError(
            f"normalization is set for {names}, which the measurement layer computes",
            f"normalization is set for {names}, an 'observable: ..., formula: ...' column. "
            f"Normalization is applied to the simulation output before the measurement layer "
            f"computes its formula columns, so it cannot normalize one, and PyBNF does not "
            f"support the combination.",
            hint=f"Remove the normalization from {names}, or put the scaling in the formula "
                 f"itself, for example with a free scale parameter.")

    def _refuse_normalized_counts(self):
        """Refuse any normalization of a column that a count noise family scores (#997).

        A count family (``scores_counts``: today ``neg_bin``, from ``objfunc = neg_bin`` /
        ``neg_bin_dynamic``, ``objective = neg_bin``, or ``noise_model [<obs>] = neg_bin``) is a
        probability mass function over the non-negative integers, with its dispersion and its
        Poisson part in count units. ``init`` / ``peak`` / ``zero`` / ``unit`` make the compared
        values ratios or z-scores and ``floor`` adds a fraction of the maximum to both columns,
        so none of them is a count any more. The family would score them anyway, through the
        mass function's continuous (gamma-function) extension, which is not a likelihood, and
        whose best prediction moves with the normalizing constant; under ``init`` / ``peak``
        that constant is the simulated series' own, so the noise model would change with the
        parameter set during the fit.

        Runs on the compiled setting (``{data key: [(transform, [columns])]}``, either
        edition and every form; the legacy per-file form also keeps each file name as a key,
        which names no experiment and is skipped). ``scale`` is not in that setting: it is
        routed to the objective, and :meth:`_require_additive_scale` refuses it on a family
        with no additive scale, as ``neg_bin`` is, so that case keeps the one message it
        already had. (``scale`` leaves the data as they are and multiplies the prediction, so
        on a count family that did have an additive scale it would not be a normalized
        count.)"""
        spec_for = getattr(self.obj, '_spec_for', None)
        if spec_for is None:
            return      # no per-column noise family (least squares, an analytical objective)
        settings = self.config.get('normalization')
        if not isinstance(settings, dict):
            return
        refused = {}
        for by_key in self.exp_data.values():
            for data_key in by_key:
                groups = settings.get(data_key)
                if not isinstance(groups, list):
                    continue
                for transform, columns in groups:
                    name = transform[0] if isinstance(transform, tuple) else transform
                    for column in columns:
                        family, _sources = spec_for(column)
                        if family is not None and family.scores_counts:
                            refused.setdefault((column, family), {}).setdefault(
                                name, set()).add(data_key)
        if not refused:
            return

        def token_of(family):
            """The noise_model token(s) a user writes for ``family`` (``neg_bin``)."""
            return ', '.join(sorted(t for t, make in objective._NOISE_FAMILIES.items()
                                    if type(make()) is type(family))) or type(family).__name__

        def described(column, family):
            uses = '; '.join('%s in experiment %s' % (
                name, ', '.join(self.experiment_label(dk) for dk in sorted(data_keys)))
                for name, data_keys in sorted(refused[(column, family)].items()))
            return '%s (%s, scored by %s)' % (column, uses, token_of(family))

        keys = sorted(refused, key=lambda key: key[0])
        column, family = keys[0]
        token = token_of(family)
        normalizations = ', '.join(sorted(refused[keys[0]]))
        others = ('' if len(keys) == 1 else ' The same holds for %s.'
                  % '; '.join(described(*key) for key in keys[1:]))
        raise PybnfError(
            f"normalization {normalizations} transforms {column}, which the count noise model "
            f"{token} scores",
            f"normalization transforms {described(column, family)}. {token} is a count noise "
            f"model: a probability mass function over the non-negative integers, with its "
            f"dispersion in count units. A normalized value is not a count, so it would be "
            f"scored through the mass function's continuous extension, which is not a "
            f"likelihood, and the best fit would move with the normalizing constant.{others}",
            hint=f"Fit the counts as counts: remove the normalization from {column}. To relate "
                 f"a count to a rescaled readout, put the scale in the measurement layer (an "
                 f"'observable:' formula with a free scale parameter). If the data are not "
                 f"counts, score {column} with a continuous noise model (normal, lognormal, "
                 f"...).")

    def experiment_label(self, data_key):
        """How a message names the experiment of ``data_key``: an edition-2 experiment by its
        name and condition (``epi2 (condition hi)`` for ``epi2hi``), any other by its data key,
        which in edition 1 is the data file's name without ``.exp``."""
        for name, (_base, key) in self._experiment_data_keys.items():
            if key == data_key and key != name and key.startswith(name):
                return '%s (condition %s)' % (name, key[len(name):])
        return data_key

    def _bayesian_sampler(self):
        """The registry entry of this fit's job type when it is a Bayesian sampler (registry
        family ``'sampler'``: am, dream, hmc, mh, p_dream, pt), else ``None``.

        A sampler draws from a posterior, which integrates every nuisance over its prior. The
        three switches that instead maximize a nuisance out -- ``noise_profiling``,
        ``linear_profiling`` and ``normalization ... = scale`` -- are each refused for every
        job type this returns, so all three refusals read the one definition (ADR-0108, #996).
        The Liu-West filter (``lwf``, family ``'filter'``) refuses all three on its own,
        together with every other normalization."""
        entry = FIT_TYPE_REGISTRY.get(self.config.get('fit_type'))
        return entry if entry is not None and entry.family == 'sampler' else None

    def _refuse_scale_for_a_sampler(self, analytic_scale):
        """Refuse ``normalization ... = scale`` under a Bayesian sampler (#996).

        ``scale`` replaces each declared series' multiplicative scale by its best fit to the
        data at every evaluation: a profile, exactly as ``noise_profiling`` and
        ``linear_profiling`` are, and refused for the same reason. For a Gaussian series
        ``y_i ~ N(c m_i(theta), sigma_i^2)`` with a flat prior on ``c`` the marginal is the
        profile times ``sqrt(2 pi / A(theta))``, ``A = sum m_i^2 / sigma_i^2``. ``A`` depends on
        the parameters through the prediction, so a chain that samples the profile does not
        sample the posterior the configuration describes. Keyed off the compiled
        ``analytic_scale``, so every form that can declare ``scale`` -- whole-fit, per
        observable, per experiment, in either edition -- is covered."""
        entry = self._bayesian_sampler()
        if entry is None:
            return
        columns = sorted({column for cols in analytic_scale.values() for column in cols})
        names = ', '.join(columns)
        # scale profiles one factor per series: each experiment's column (analytic_scale is
        # keyed by data key), so the free parameters that replace it are one per series too.
        series = [(column, self.experiment_label(data_key))
                  for data_key in sorted(analytic_scale)
                  for column in sorted(analytic_scale[data_key])]
        listed = '; '.join('%s in experiment %s' % pair for pair in series)
        fit_type = self.config['fit_type']
        column = series[0][0]
        modern = edition.is_modern(edition.resolve_edition(self.config.get('edition')))
        if len(series) == 1:
            free = (f"Sample the scale as a free parameter instead: remove scale from the "
                    f"normalization of {column}, and multiply the model output by a free "
                    f"parameter, ")
            free += (f"in the measurement layer: an 'observable:' line whose formula is c * "
                     f"{column}, with c declared free (e.g. 'loguniform_var = c 1e-3 1e3')."
                     if modern else
                     f"in the model: a function c__FREE * {column}, with c__FREE declared free "
                     f"(e.g. 'loguniform_var = c__FREE 1e-3 1e3'), measured instead.")
        else:
            free = (f"Sample the scales as free parameters instead, one for each series scale "
                    f"profiles: {len(series)} here ({listed}). One parameter shared by them "
                    f"would be a different model, in which every series has the same scale. "
                    f"Remove scale from their normalization, and give each series its own "
                    f"parameter, ")
            free += (f"in the measurement layer: one 'observable:' line per series, whose "
                     f"formula multiplies the model output by that series' parameter, with the "
                     f"series' data column named after the line (e.g. 'observable: "
                     f"{column}_1, formula: c_1 * {column}' and 'loguniform_var = c_1 1e-3 "
                     f"1e3', for a column {column}_1 in the data of the first)."
                     if modern else
                     "in the model: one function per series that multiplies the observable by "
                     "that series' __FREE parameter, measured in that series' data.")
        raise PybnfError(
            f"normalization scales {names} analytically (scale), which is not available for a "
            f"Bayesian sampler",
            f"normalization scales {listed} analytically (scale): at every evaluation it "
            f"replaces each series' multiplicative scale by its best fit to the data. That is a "
            f"PROFILE, not a marginal: it maximizes the nuisance out where a posterior "
            f"integrates it over its prior, and for a Gaussian series the two differ by a "
            f"factor that depends on the model parameters. Draws from '{fit_type}' "
            f"({entry.display_name}) would therefore not be posterior draws. noise_profiling "
            f"and linear_profiling are refused for every sampler for the same reason.",
            hint=[free, "Or keep scale and fit with an optimizer (for example job_type = de, "
                        "or lbfgs)."])

    def _require_additive_scale(self, analytic_scale):
        """Refuse ``scale`` on a column whose noise family has no additive scale (#990).

        The profile is taken in the space the family adds its error in: least squares on a
        linear scale, the geometric-mean ratio on a log scale (``_scale_mode``, which reads the
        family's ``additive_on``). A family without one -- ``neg_bin``, whose counts are scored
        by a probability mass function -- has no such space. It used to be accepted here, and
        every evaluation then raised ``AttributeError`` inside the objective, which the scoring
        turned into a failed simulation, so every parameter set was scored as a failure. A
        least-squares objective has no noise family and profiles linearly, as ``_scale_mode``
        says."""
        spec_for = getattr(self.obj, '_spec_for', None)
        if spec_for is None:
            return
        refused = {}
        for data_key, columns in analytic_scale.items():
            for column in columns:
                family, _sources = spec_for(column)
                if getattr(family, 'additive_on', None) is None:
                    refused.setdefault((column, type(family).__name__), []).append(data_key)
        if not refused:
            return
        (column, family), data_keys = sorted(refused.items())[0]
        with_scale = sorted(token for token, make in objective._NOISE_FAMILIES.items()
                            if getattr(make(), 'additive_on', None) is not None)
        raise PybnfError(
            f"normalization scales {column} analytically, but its noise model {family} has no "
            f"additive scale",
            f"'scale' profiles a per-series factor in the space the noise model adds its error "
            f"in: by least squares on a linear scale, by the geometric-mean ratio on a log scale. "
            f"{column} (experiment {', '.join(sorted(data_keys))}) is scored by {family}, which "
            f"has no such space, so there is no profile to take.",
            hint=f"Remove scale from {column}'s normalization, or score it with a noise model "
                 f"that has an additive scale: {', '.join(with_scale)}.")

    def _apply_noise_profiling(self):
        """Resolve ``noise_profiling = 1`` and partition the free parameters (ADR-0108, #562).

        Profiling replaces every estimated noise scale that IS a free parameter with its
        closed-form MLE at each evaluation, so those parameters are no longer *searched*: they
        are removed from :attr:`variables` (the list every algorithm builds its box, population
        and PSets from) into :attr:`profiled_variables`, and their names are handed to the
        objective, which solves for them per evaluation.

        Three things deliberately do **not** change:

        * the parameters stay **declared**. ``noise_profiling`` is a switch on an otherwise
          valid .conf, so the same file runs with and without it (and the declaration is still
          what ``required_free_noise_params`` validates against). Their bounds and prior become
          inert -- which is the point: a profiled scale has no box to run into;
        * they stay **estimated quantities**, so they keep counting in ``k`` for AIC/BIC/AICc
          (``Algorithm._compute_information_criteria``). Only the *search* drops them;
        * their fitted values are still reported -- as ``Results/profiled_noise.txt``, since a
          value the fit solves for rather than proposes is not a coordinate of the best PSet.

        Refusals (all pointed, all before the run starts): a non-per-point objective, an
        estimated scale with no closed-form profile (each reason listed by
        :meth:`~pybnf.objective.LikelihoodObjective.noise_profiling_plan`), a fit with nothing
        to profile, and a **Bayesian sampler** -- profiling maximizes the nuisance out where a
        posterior integrates it out, so a profiled sampler's draws would not be posterior draws.
        """
        self.profiled_noise_params = []
        self.profiled_variables = []
        if not self.config.get('noise_profiling'):
            return
        if not isinstance(self.obj, objective.LikelihoodObjective):
            raise UnknownObjectiveFunctionError(
                'noise_profiling needs a likelihood objective',
                f"noise_profiling = 1 profiles out an estimated noise scale, but the objective "
                f"'{type(self.obj).__name__}' has no per-point noise model to estimate one "
                f"with. Use a likelihood objective (normal / lognormal / lnnormal / laplace) "
                f"whose scale is declared 'fit <parameter>'.")
        entry = self._bayesian_sampler()
        if entry is not None:
            raise PybnfError(
                'noise_profiling is not available for a Bayesian sampler',
                f"noise_profiling = 1 replaces each estimated noise scale by its maximum-"
                f"likelihood value, which is a PROFILE, not a marginal: it maximizes the "
                f"nuisance out where a posterior integrates it over its prior. Draws from "
                f"'{self.config['fit_type']}' ({entry.display_name}) would therefore not be "
                f"posterior draws, and the model parameters' credible intervals would be too "
                f"narrow. Drop noise_profiling for this fit and sample the scale as a free "
                f"parameter, or use it with an optimizer.")
        names, refusals = self.obj.noise_profiling_plan()
        if refusals:
            listed = '\n  * '.join(refusals)
            raise PybnfError(
                'noise_profiling cannot profile every estimated noise scale in this fit',
                f"noise_profiling = 1 applies to EVERY estimated noise scale in the fit -- "
                f"profiling some while searching others would silently change what the searched "
                f"ones mean -- and this fit has one it cannot profile:\n  * {listed}\n"
                f"Declare those scales as 'fit <parameter>' free parameters (the only form with "
                f"a closed-form profile), or drop noise_profiling and search them.")
        if not names:
            raise PybnfError(
                'noise_profiling has nothing to profile in this fit',
                "noise_profiling = 1 was set, but no observable in this fit estimates its noise "
                "scale as a free parameter -- every scale is fixed (read from a data column, a "
                "constant, or the measurement). There is no search dimension to remove. Drop "
                "noise_profiling, or declare a scale with 'noise_model <obs> = <family>, "
                "<scale> = fit <parameter>'.")
        profiled = set(names)
        declared = {v.name for v in self.variables}
        missing = sorted(profiled - declared)
        if missing:
            # An invariant guard rather than a user-facing path: _load_variables already
            # refuses an undeclared estimated noise parameter, and it and self.variables read
            # the same config keys. Kept because the alternative failure -- a profiled name
            # that no evaluation can solve for -- surfaces as a KeyError deep inside scoring.
            raise PybnfError(
                f"noise_profiling: noise parameter(s) {', '.join(missing)} are not free parameters",
                f"noise_profiling = 1 profiles the estimated noise scale(s) "
                f"{', '.join(missing)}, but they are not declared as free parameters. A profiled "
                f"scale is still a declared, estimated parameter -- the switch removes it from "
                f"the SEARCH, not from the .conf -- so declare each one, e.g. "
                f"'loguniform_var = {missing[0]} 1e-3 1e3'.")
        self.profiled_variables = [v for v in self.variables if v.name in profiled]
        self.variables = [v for v in self.variables if v.name not in profiled]
        self.profiled_noise_params = sorted(profiled)
        self.obj._profiled_noise_params = frozenset(profiled)
        print1('Analytic noise profiling: %d estimated noise scale(s) (%s) are profiled out '
               'of the search (%d searched parameter(s) remain).'
               % (len(self.profiled_noise_params), ', '.join(self.profiled_noise_params),
                  len(self.variables)))
        logger.info('noise_profiling: profiling %s; searching %s'
                    % (self.profiled_noise_params, [v.name for v in self.variables]))

    #: Job types that cannot run with ``linear_profiling``, and why (ADR-0132, ADR-0133).
    #: The gradient optimizers are supported: the scalar gradient is the partial at the solved
    #: coefficients (the envelope theorem), and the residual Jacobian and Gauss-Newton matrix
    #: are projected off the span of the solved design (Kaufman's variable projection). What
    #: remains is a job type whose assembly is not the shared one.
    _LINEAR_PROFILING_UNSUPPORTED = {
        'ms': ("job_type = ms (multiple shooting) assembles each trajectory segment's gradient "
               "separately, while a profiled coefficient is solved over every segment's data "
               "at once, so the projection its Jacobian needs would couple segments. Use "
               "job_type = lbfgs, gntr or trf with linear_profiling, or drop it for ms."),
        'design': ("job_type = design scores a planned measurement by the Fisher term it adds, "
                   "which is a sum over points, while the information about the dynamics with "
                   "a coefficient solved out is a Schur complement over all the points at once. "
                   "Drop linear_profiling for the design run; the fit it follows can keep it."),
    }

    def _apply_linear_profiling(self):
        """Resolve ``linear_profiling = 1`` and partition the free parameters (ADR-0132, #671).

        Profiling solves every observation-layer free parameter that enters an observable
        formula affinely -- a scale, an offset, or the coupled pair -- from the data in closed
        form at each evaluation, so those parameters are no longer *searched*: they move from
        :attr:`variables` (the list every algorithm builds its box, population and PSets from)
        into :attr:`linear_profiled_variables`, and the objective solves for them per
        evaluation from the groups handed to it here. Modelled on
        :meth:`_apply_noise_profiling`, and everything that does not change there does not
        change here either: the parameters stay **declared**, they stay **estimated** and
        count in ``k``, and their fitted values are reported, in ``Results/profiled_linear.txt``.

        One thing differs from a profiled noise scale. A profiled coefficient's declared bounds
        are **not** inert: the closed form is unconstrained and on the ADR-0130 fixture returned
        a negative scale for a ``loguniform`` parameter at a third of the sampled points, so the
        solve is box-constrained to the declared support and says when a bound held.

        Refusals, all pointed and all before the run starts: a non-likelihood objective, a
        Bayesian sampler (a profile is not a marginal, ADR-0108's argument unchanged), a job
        type whose assembly is not the shared one (:attr:`_LINEAR_PROFILING_UNSUPPORTED`), a
        fit with no observable formula, every per-coefficient reason
        :meth:`~pybnf.objective.LikelihoodObjective.linear_profiling_plan` lists, and a fit with
        nothing to profile. All-or-nothing: profiling some linear coefficients while searching
        others would silently change what the searched ones mean.
        """
        self.profiled_linear_params = []
        self.linear_profiled_variables = []
        if not self.config.get('linear_profiling'):
            return
        if not isinstance(self.obj, objective.LikelihoodObjective):
            raise UnknownObjectiveFunctionError(
                'linear_profiling needs a likelihood objective',
                f"linear_profiling = 1 solves an observable's linear coefficients out of the "
                f"search as the minimizer of a Gaussian likelihood, but the objective "
                f"'{type(self.obj).__name__}' has no per-point noise model. Use a linear-scale "
                f"Gaussian likelihood (chi_sq / normal).")
        entry = self._bayesian_sampler()
        if entry is not None:
            raise PybnfError(
                'linear_profiling is not available for a Bayesian sampler',
                f"linear_profiling = 1 replaces each linear observable coefficient by its "
                f"least-squares value, which is a PROFILE, not a marginal: it maximizes the "
                f"nuisance out where a posterior integrates it over its prior. Draws from "
                f"'{self.config['fit_type']}' ({entry.display_name}) would therefore not be "
                f"posterior draws. Drop linear_profiling for this fit and sample the "
                f"coefficients as free parameters, or use it with an optimizer.")
        fit_type = self.config.get('fit_type')
        if fit_type in self._LINEAR_PROFILING_UNSUPPORTED:
            raise PybnfError(f'job_type = {fit_type} is not supported with linear_profiling',
                             self._LINEAR_PROFILING_UNSUPPORTED[fit_type])
        if not (self.obj.measurement or self.obj._per_measurement_models):
            raise PybnfError(
                'linear_profiling has nothing to profile in this fit',
                "linear_profiling = 1 was set, but no observable in this fit is declared with a "
                "formula ('observable: <id>, formula: <expr>'), so no free parameter enters an "
                "observable linearly. There is no search dimension to remove. Drop "
                "linear_profiling, or declare the observable formula that carries the "
                "coefficient.")
        namespace, _constants, _rules = self._model_expression_namespace()
        free = {v.name: v for v in self.variables}
        groups, refusals = self.obj.linear_profiling_plan(
            set(free), set(namespace), self.exp_data,
            profiled_noise=set(self.profiled_noise_params))
        if refusals:
            listed = '\n  * '.join(refusals)
            raise PybnfError(
                'linear_profiling cannot profile every linear coefficient in this fit',
                f"linear_profiling = 1 applies to EVERY free parameter that enters an observable "
                f"formula linearly -- profiling some while searching others would silently change "
                f"what the searched ones mean -- and this fit has one it cannot profile:\n  * "
                f"{listed}\nDrop linear_profiling and search them, or change the declaration.")
        if not groups:
            raise PybnfError(
                'linear_profiling has nothing to profile in this fit',
                "linear_profiling = 1 was set, but no declared free parameter enters an observable "
                "formula linearly (a scale, an offset, or the coupled pair). There is no search "
                "dimension to remove. Drop linear_profiling.")
        from .measurement.linear import LinearGroup
        built = []
        for names, cols, space in groups:
            lower = np.array([self._declared_bound(free[n], 'lower_bound', -np.inf) for n in names])
            upper = np.array([self._declared_bound(free[n], 'upper_bound', np.inf) for n in names])
            built.append(LinearGroup(tuple(names), frozenset(cols), lower, upper, space))
        profiled = {name for names, _cols, _space in groups for name in names}
        self.linear_profiled_variables = [v for v in self.variables if v.name in profiled]
        self.variables = [v for v in self.variables if v.name not in profiled]
        self.profiled_linear_params = sorted(profiled)
        self.obj._profiled_linear_params = frozenset(profiled)
        self.obj._linear_groups = tuple(built)
        print1('Analytic linear profiling: %d observable coefficient(s) (%s) are solved out of '
               'the search in %d group(s) (%d searched parameter(s) remain).'
               % (len(self.profiled_linear_params), ', '.join(self.profiled_linear_params),
                  len(built), len(self.variables)))
        logger.info('linear_profiling: profiling %s in groups %s; searching %s'
                    % (self.profiled_linear_params,
                       [(g.names, sorted(g.columns), g.space) for g in built],
                       [v.name for v in self.variables]))

    @staticmethod
    def _declared_bound(variable, attr, default):
        """One side of a free parameter's declared support in its own units, or ``default``
        for an open side (an unbounded prior with no truncation there)."""
        value = getattr(variable, attr, None)
        if value is None:
            return default
        value = float(value)
        return value if np.isfinite(value) else default

    def _qualitative_scale_param(self):
        """The free-parameter name that ``qualitative_scale = fit <param>`` ties every qualitative
        constraint's scale (logit ``s`` / probit ``sigma``) to, or ``None`` when
        the scales are fixed as authored. Validates the only supported form, ``fit <param>``."""
        spec = self.config.get('qualitative_scale')
        if not spec:
            return None
        tokens = list(spec)
        if len(tokens) != 2 or str(tokens[0]).lower() != 'fit':
            raise PybnfError(
                f"Invalid qualitative_scale = {' '.join(map(str, tokens))}",
                "The only supported form is 'qualitative_scale = fit <parameter>', naming a declared "
                "free parameter to estimate the qualitative-constraint scale jointly with the fit.")
        return tokens[1]

    def _load_variables(self):
        """
        Loads the variable names from the config dict into FreeParameter instances.
        :return: a list of FreeParameter instances
        """
        # Every free-parameter noise source the objective estimates -- the objfunc's
        # own default (chi_sq_dynamic's sigma__FREE, neg_bin_dynamic's r__FREE,
        # laplace's b__FREE) plus any per-observable noise_model 'fit' source -- must
        # be declared as a free parameter. One general check derived from the
        # objective's sources (ADR-0021) replacing the old per-objfunc magic-name
        # special cases; self.obj is already built (it precedes _load_variables).
        declared_params = {k[1] for k in self.config.keys() if self._is_free_param_key(k)}
        missing = self.obj.required_free_noise_params() - declared_params
        if missing:
            names = ', '.join(sorted(missing))
            raise PybnfError(f'Noise free parameter(s) {names} not declared',
                             f'Objective function {self.config["objfunc"]} (or a per-observable noise_model) '
                             f'estimates the noise parameter(s) {names}, but they are not declared as free '
                             f'parameters in the .conf file (and the model file). Declare each as a variable, '
                             f'e.g. "uniform_var = {sorted(missing)[0]} <lower> <upper>".')
        # An estimated qualitative-constraint scale (qualitative_scale = fit <param>) likewise names
        # a free parameter that must be declared.
        qscale = self._qualitative_scale_param()
        if qscale is not None and qscale not in declared_params:
            raise PybnfError(f'qualitative_scale free parameter {qscale} not declared',
                             f'qualitative_scale = fit {qscale} ties every qualitative-constraint scale to a '
                             f'free parameter, but {qscale} is not declared. Declare it as a positive '
                             f'(log-scaled) variable, e.g. "loguniform_var = {qscale} <lower> <upper>".')
        fit_type = self.config['fit_type']
        variables = []
        initialization_distribution = self.config.get('initialization_distribution', 'prior')
        for k in self.config.keys():
            if isinstance(k, tuple) and re.search('var$', k[0]):
                if k[0] in ('var', 'logvar'):
                    # 2nd number (step size) may be absent, must fill in appropriately
                    if len(self.config[k]) >= 2:
                        stepsize = self.config[k][1] # easy, it was right there
                    else:
                        stepsize = None  # Will sort out within SimplexAlgorithm
                    free_param = FreeParameter(k[1], k[0], self.config[k][0], stepsize)
                else:
                    if len(self.config[k]) == 3:
                        free_param = FreeParameter(k[1], k[0], self.config[k][0], self.config[k][1],
                                                       bounded=self.config[k][2],
                                                       initialization_distribution=initialization_distribution)
                    else:
                        # Two numbers (a location/scale family) or one (a one-parameter
                        # unbounded family: exponential/chisquare/rayleigh -- ADR-0010/#417);
                        # p2 is absent for the latter.
                        p2 = self.config[k][1] if len(self.config[k]) >= 2 else None
                        free_param = FreeParameter(k[1], k[0], self.config[k][0], p2,
                                                   initialization_distribution=initialization_distribution)
            elif isinstance(k, tuple) and k[0] == 'parameter':
                # New-era ``parameter:`` record (ADR-0043) -- a fully-labeled free-parameter
                # declaration. Edition-gated (>= 2); the legacy positional ``*_var`` lines above
                # are unchanged at every edition.
                ed = edition.resolve_edition(self.config.get('edition'))
                edition.require_edition(ed, 2, "the 'parameter:' declaration syntax")
                try:
                    free_param = self._free_parameter_from_record(k[1], self.config[k],
                                                                  initialization_distribution)
                except OutOfBoundsException:
                    # An out-of-box initial_value. FreeParameter's own constructor check
                    # fires here, during _load_variables, long before _load_start_point can
                    # give it a proper message -- and OutOfBoundsException subclasses
                    # Exception, so pybnf.main reports it as "an unknown error ... please
                    # report this bug" (#583). Say what is actually wrong instead.
                    raise PybnfError(
                        f"start point out of bounds for '{k[1]}'",
                        f"Parameter '{k[1]}' declares an initial_value outside its own "
                        f"lower/upper bounds. A start point is refused rather than moved into "
                        f"the box.",
                        "Correct the initial_value, or widen the parameter's bounds.")
            else:
                continue

            logger.debug(f'Adding parameter {free_param.name} with bounds [{free_param.lower_bound}, {free_param.upper_bound}]')
            variables.append(free_param)
        # After the loop, not before it: the rule is about what each parameter turned out
        # to BE (a start point, a box, an unbounded prior), which is a property of the
        # built FreeParameter rather than of the config key that declared it (#603).
        self._check_variable_keyword_combination(fit_type, variables)
        logger.info('Loaded variables')
        return variables

    @staticmethod
    def _is_free_param_key(k):
        """Whether a config key declares a free parameter -- a legacy ``(*_var, id)`` tuple
        or a new-era ``('parameter', id)`` record (ADR-0043)."""
        return isinstance(k, tuple) and (bool(re.search('var$', k[0])) or k[0] == 'parameter')

    @staticmethod
    def _start_point_box(v):
        """The box a start point for ``v`` must lie in, as ``(lo, hi)`` in sampling space ``u``.

        :meth:`FreeParameter.prior_support` is the right source and the b/u flag is
        deliberately not consulted: ``prior_support`` is the *declared* box -- finite for a
        ``uniform``/``loguniform`` box and for a truncated prior, ``(-inf, inf)`` (or a
        half-line) for an untruncated family or a no-prior ``var``/``logvar``. The b/u flag
        governs only whether the search *reflects* off that box; ``uniform_var = k 1 10 u``
        still declares [1, 10] on its own conf line, and a start outside it is still a
        contradiction worth refusing. An infinite side means there is no wall to violate --
        the case :meth:`_warn_unbounded_start_points` reports separately.
        """
        return v.prior_support()

    @classmethod
    def _refuse_bad_start_value(cls, v, theta, where, box_hint=None):
        """Refuse a start value ``theta`` (in ``v``'s own units) that ``v`` cannot start at.

        Shared by the two ways a configuration gives a start value: ``start_point`` /
        ``initial_value`` (by name) and ``starting_params`` (by position, #1013), so both
        refuse exactly the same values. ``where`` names the line the value came from.
        ``box_hint`` replaces the last sentence of the out-of-box message.
        """
        name = v.name
        if not np.isfinite(theta):
            raise PybnfError(
                f"non-finite start point for '{name}'",
                f"{where} is not a finite number. A start point is a point the fit "
                f"evaluates, so it must be finite.")
        if v.log_space and theta <= 0.0:
            raise PybnfError(
                f"non-positive start point for log-scaled parameter '{name}'",
                f"{where} is not positive, but '{name}' is sampled on a log scale, so its "
                f"value must be > 0.",
                f"A start point is always given in the parameter's OWN units, never in log "
                f"space. If you meant the point whose log10 is {theta}, write "
                f"{10.0 ** theta:g}.")
        lo_u, hi_u = cls._start_point_box(v)
        u = v.to_sampling_space(theta)
        # Two checks, because two different comparisons are made downstream and they must
        # not disagree. The first is against the DECLARED box in sampling space, which is
        # the only one that sees a `u`-flagged box (there lower_bound/upper_bound are
        # +-inf). The second replays the exact theta-space comparison every consumer
        # makes via ``set_value(..., reflect=False)``. They are not equivalent at ULP
        # resolution: ``log10`` is monotone but not injective there, so a theta a few ULP
        # outside a log-scaled wall maps to exactly the wall's ``u``. Checking only the
        # first accepted such a value at load and then let it raise a bare
        # OutOfBoundsException at run time -- reported as "an unknown error ... please
        # report this bug", which is precisely what this method exists to prevent (#583).
        out_of_box = not (lo_u <= u <= hi_u)
        if not out_of_box:
            try:
                v.set_value(theta, reflect=False)
            except OutOfBoundsException:
                out_of_box = True
        if out_of_box:
            lo_t, hi_t = v.from_sampling_space(lo_u), v.from_sampling_space(hi_u)
            raise PybnfError(
                f"start point out of bounds for '{name}'",
                f"{where} lies outside the box declared for '{name}', "
                f"[{lo_t:g}, {hi_t:g}].",
                "A start point is refused rather than moved. PyBNF does not clamp an "
                "out-of-box value to the nearest bound -- it reflects it back inside, "
                "which lands the fit on an arbitrary interior point that is neither the "
                "point you asked for nor the bound. "
                + (box_hint or "Widen the bounds or correct the value."))

    def _load_start_point(self):
        """Resolve the fit's declared start point into ``self.start_point`` (#583/#559, ADR-0117).

        One fact with two spellings, merged here into one theta-space dict so that every
        algorithm family reads a single carrier:

        * ``start_point = <parameter> <value>`` -- edition-agnostic, one line per parameter,
          independent of how the parameter was declared. The only spelling available to a
          legacy ``*_var`` conf, which is the configuration #559 was filed against.
        * ``parameter: <id>, ..., initial_value: <v>`` -- the edition-2 record field
          (ADR-0043), stating the same fact inline.

        Both are **partial by design**: a parameter with no declared start keeps exactly
        today's behaviour (box centre, Latin-hypercube draw, or ``p1``), matching the
        contract :meth:`Algorithm._seed_start_point_pset` has implemented for the population
        algorithms since ADR-0043. Declaring both spellings for one parameter is fine when
        they agree and refused when they do not -- silently preferring one would reintroduce
        exactly the class of failure this work exists to remove.

        Every value is validated here, where the declared box is still in hand, and every
        failure is a :class:`PybnfError` -- never the bare ``OutOfBoundsException``, which
        ``pybnf.main`` reports as 'an unknown error ... please report this bug'. Nothing is
        clamped and nothing is folded: an out-of-box start point is refused, because the
        historical alternative (:meth:`FreeParameter.set_value`'s periodic reflection) moves
        the fit to an arbitrary interior point and says so only at DEBUG.
        """
        self.start_point = {}
        self.start_point_spelling = {}
        by_name = {v.name: v for v in self.variables}
        declared = {}   # name -> (theta, spelling)

        # The `parameter:` records' initial_value: fields, read from the RAW record rather
        # than back off the built FreeParameter. `.value` would be the wrong source: the
        # loader carries it there for a prior/box record but folds a no-prior record's start
        # into `p1` in *sampling* space and never sets `.value` at all, so no single
        # attribute on FreeParameter holds every declaration style's start point in theta.
        for k in sorted((k for k in self.config if isinstance(k, tuple) and k[0] == 'parameter'),
                        key=lambda k: k[1]):
            raw = self.config[k].get('initial_value')
            if raw is None:
                continue
            try:
                declared[k[1]] = (float(raw), 'initial_value')
            except (TypeError, ValueError):
                raise PybnfError(f"Parameter '{k[1]}': field 'initial_value' must be a number, "
                                 f"got {raw!r}.")
        for k in sorted((k for k in self.config if isinstance(k, tuple) and k[0] == 'start_point'),
                        key=lambda k: k[1]):
            name, theta = k[1], float(self.config[k])
            if name in declared:
                other, _ = declared[name]
                # Both spellings, one parameter. Agreement is harmless (a record that names
                # its own start plus a start_point line restating it); disagreement is a
                # genuine contradiction and there is no defensible winner.
                if not (other == theta or (np.isnan(other) and np.isnan(theta))):
                    raise PybnfError(
                        f"contradictory start point for '{name}'",
                        f"Parameter '{name}' is given two different start points: "
                        f"initial_value: {other} on its 'parameter:' record, and "
                        f"'start_point = {name} {theta}'. Delete one of them.")
            declared[name] = (theta, 'start_point')

        if not declared:
            return

        if self.config['fit_type'] == 'check':
            # Only the explicit `start_point =` line is refused here. An `initial_value:` is
            # part of a parameter's own declaration, and pointing an existing fit conf at
            # `job_type = check` -- the documented way to test that the models simulate
            # before fitting -- must keep working; refusing it would demand deleting fields
            # the real fit needs. A `start_point` line, by contrast, says nothing except
            # "start the fit here", which `check` cannot honour.
            explicit = sorted(n for n, (_, s) in declared.items() if s == 'start_point')
            if explicit:
                raise PybnfError(
                    'start point declared for job_type = check',
                    f"start_point is set for {', '.join(explicit)}, but job_type = check does "
                    f"not fit anything -- it simulates each model at the values in the model "
                    f"file itself and ignores every free parameter. Remove the start_point "
                    f"line(s), or choose a job_type that fits.")
            self.start_point = {}
            self.start_point_spelling = {}
            return

        for name in sorted(declared):
            theta, spelling = declared[name]
            where = (f"'start_point = {name} {theta}'" if spelling == 'start_point'
                     else f"initial_value: {theta} on parameter '{name}'")
            v = by_name.get(name)
            if v is None:
                known = ', '.join(sorted(by_name)) or '(none)'
                # Distinguish "typo" from "profiled out": noise_profiling prunes a declared
                # parameter out of the search after it loads, so its name is real but it is
                # no longer something the fit can start at.
                if any(self._is_free_param_key(k) and k[1] == name for k in self.config):
                    raise PybnfError(
                        f"start point for non-searched parameter '{name}'",
                        f"{where} names a parameter that is declared but is not part of the "
                        f"search: noise_profiling = 1 or linear_profiling = 1 profiles it out "
                        f"analytically, so it has no start point to set. Remove that line.")
                raise PybnfError(
                    f"start point for unknown parameter '{name}'",
                    f"{where} names '{name}', which is not a declared free parameter. "
                    f"The declared free parameters are: {known}.")
            self._refuse_bad_start_value(v, theta, where)
            self.start_point[name] = theta
            self.start_point_spelling[name] = spelling

        if self.config.get('starting_params'):
            raise PybnfError(
                'both start_point and starting_params are set',
                "This config file declares a start point (start_point / initial_value) and also "
                "sets 'starting_params'. They are two ways to say the same thing and they are "
                "matched differently -- 'starting_params' is positional, by declaration order, "
                "while a start point is by name. Keep the start point and delete "
                "'starting_params'.")
        self._warn_unbounded_start_points()

    def _check_starting_params(self):
        """Refuse ``starting_params`` on a fit_type that has never read it (#559 §1).

        ``starting_params`` is a global key read at exactly one place -- the Bayesian
        sampler base -- so on any of the fourteen non-sampler fit_types it has always been
        accepted, validated against nothing, and then discarded without a word. That is the
        failure #559 was filed for: a ``gntr`` job seeded with it produced bit-identical
        output to the same job with the line deleted.

        Refusing rather than warning is deliberate and is #559's own preference: a warning
        about a key that has never done anything is indistinguishable from the silence that
        caused the bug report. For the six sampler fit_types that do read it, its values are
        checked when a fresh run starts (:meth:`check_sampler_run_settings`, #1013).
        """
        if not self.config.get('starting_params'):
            return
        fit_type = self.config['fit_type']
        entry = FIT_TYPE_REGISTRY.get(fit_type)
        if entry is not None and entry.family == 'sampler':
            return
        samplers = ' / '.join(sorted(c for c, e in FIT_TYPE_REGISTRY.items()
                                     if e.family == 'sampler'))
        raise PybnfError(
            f"'starting_params' is not read by job_type = {fit_type}",
            f"This config file sets 'starting_params', but job_type = {fit_type} has never "
            f"read it -- only the samplers ({samplers}) do. Until now the line was accepted "
            f"and then silently discarded, so the fit started somewhere else entirely.",
            "Use the start point instead, which every job_type reads and which is matched by "
            "NAME rather than by declaration order: one 'start_point = <parameter> <value>' "
            "line per parameter you want to pin.")

    def check_fresh_run(self):
        """Every check a fresh run makes before it touches its output directory.

        The refusals of settings a job_type would ignore or cannot honour are made when a run
        starts, not when a configuration loads (see :meth:`check_trajectory_output_job_type`),
        so every driver that starts a fit must make them: ``pybnf.main``, and the notebook
        helper ``examples/notebooks/pybnf_notebook.py``, which builds and runs a fit in-process
        (review 8 of #860 / #1013). One method, so a driver cannot call some and miss others.
        """
        self.check_trajectory_output_job_type()
        self.check_inference_data_output()
        self.check_sampler_run_settings()

    def check_sampler_run_settings(self, resumed=False, max_iterations=None):
        """Refuse sampler settings that cannot give the run the user asked for.

        Called by ``pybnf.main`` when a fresh run starts, and with ``resumed=True`` (and the
        resumed run's ``max_iterations``) when one is resumed with ``-r`` -- not when a
        configuration loads, for the reason :meth:`check_trajectory_output_job_type` gives: a
        configuration is also loaded to read a finished run back (``inference_data.from_pybnf``
        reloads the run's archived ``.conf``). A resumed run is refused only for what would
        make the rest of it wrong or empty (beta, min_objective, the run budget), or for a
        run-budget setting that is malformed in itself (a negative burn_in or adaptive,
        sample_every below 1, or exchange_every below 1 for pt), which no resume can mend and a fresh run fixes; the checks of how
        it started (bootstrap is refused at its own phase, starting_params, a start point beside
        continue_run) do not apply, because that start has happened and was allowed when it
        was made. A no-op for every job_type that is not a sampler, whose configuration may
        carry a sampler key that check_unused_keys already reports as ignored.

        * ``bootstrap`` (#935, #862). No sampler restores its own state for a replicate: mh,
          pt and am stopped with a TypeError at the first replicate, after the whole main run;
          dream and p_dream reported a prior draw as each replicate's fit and emptied the main
          run's samples.txt; hmc has no reset at all.
        * ``min_objective`` (#1072). It stopped a sampler at its first draw near the mode, after a
          fraction of the iterations asked for, and reported success.
        * ``beta`` / ``beta_range`` on a sampler that does not temper (#860). Only
          ``BETA_READERS`` apply beta; the others sample the beta = 1 posterior whatever it says,
          and a list of betas still reset their population_size to its length.
        * A run in which a record of the draws gets none (#921): dream and p_dream checked
          nothing, so a run with the default burn_in finished "successfully" with an empty
          samples.txt. The rule is each sampler class's ``check_run_budget``: samples.txt after
          burn_in for all of them, am's combined_params.txt (read back by a later continue_run)
          after burn_in + adaptive, and at least one num_samples for hmc.
        * ``starting_params`` (#1013): one finite, in-box value per free parameter, in
          declaration order, checked as a start point is; and not beside ``continue_run = 1``,
          which sets every chain itself. A start point beside ``continue_run = 1`` likewise.
        """
        fit_type = self.config['fit_type']
        entry = FIT_TYPE_REGISTRY.get(fit_type)
        if entry is None or entry.family != 'sampler':
            return

        if not resumed:
            self.check_bootstrap_supported()

        # min_objective is an optimizer's stop criterion (#1072): stopping a sampler at the first
        # proposal below a threshold makes the run's length path-dependent and truncates the
        # posterior sample. Refuse for every sampler (fresh or resumed with a pickled threshold).
        min_obj = self.config.get('min_objective', float('-inf'))
        has_min_obj = getattr(self, '_user_min_objective', False) or min_obj != float('-inf')
        if has_min_obj:
            setting = f"'min_objective = {min_obj:g}'"
            raise PybnfError(
                f"min_objective is not supported for job_type = {fit_type}",
                (f"The run being resumed was started with {setting} on the sampler "
                 f"job_type = {fit_type}. " if resumed else
                 f"This config file sets {setting} with the sampler job_type = {fit_type}. ")
                + "min_objective applies only to optimizers: stopping a Bayesian sampler as soon "
                  "as a single proposal scores below a threshold makes the chain length depend on "
                  "its own path and does not produce a valid posterior sample.",
                ["A resumed run keeps the settings it was started with; start a fresh run "
                 "without min_objective."] if resumed else
                "Remove the 'min_objective' line from the configuration file (or use an "
                "optimizer job_type).")

        # Imported here: the samplers package imports this module.
        from .algorithms.samplers.base import BETA_READERS
        if fit_type not in BETA_READERS:
            self._refuse_unread_beta(fit_type, BETA_READERS, resumed)

        if fit_type == 'hmc' and not resumed and getattr(self, '_user_max_iterations', False):
            raise PybnfError(
                "'max_iterations' is not read by job_type = hmc",
                "This config file sets 'max_iterations', but job_type = hmc does not read it: "
                "NUTS controls its run length with 'num_warmup' and 'num_samples'.",
                "Remove the 'max_iterations' line and set 'num_warmup' and 'num_samples' instead.")

        if fit_type == 'hmc' and not resumed and self.config.get('refine') == 1:
            raise PybnfError(
                "refine = 1 is not supported for job_type = hmc",
                "This config file sets 'refine = 1' with job_type = hmc, but HMC samples a "
                "posterior directly and does not maintain a point-estimate optimization trajectory "
                "for local refinement.",
                "Remove 'refine = 1', or use an optimizer job_type if you want a local refine phase.")

        try:
            entry.cls.check_run_budget(self.config, max_iterations)
        except PybnfError as error:
            if not resumed:
                raise
            # A resumed run keeps the settings it was pickled with; the config file is not read
            # for them, so its hints ("lower burn_in") cannot be followed. -r N can.
            raise PybnfError(
                'cannot resume: ' + error.log_message,
                error.message.split('\n  -> ')[0],
                ["A resumed run keeps the settings it was started with; the config file is not "
                 "read for them, so editing it does not change them.",
                 "Resume with -r N to add N iterations, or start a fresh run."
                 if getattr(error, 'more_iterations_help', False) else
                 "Start a fresh run with a corrected config file."]) from None
        if resumed:
            return

        self._check_starting_params_values(fit_type)

        if self.config.get('continue_run') == 1 and self.start_point:
            # The sampler base seeds the start point into the first chain and then overwrites
            # every chain with adaptive_files/MLE_params.txt, so the start point was accepted
            # and never used (found with #1013).
            raise PybnfError(
                'both start_point and continue_run are set',
                "This config file declares a start point (start_point / initial_value) and also "
                "sets 'continue_run = 1'. continue_run starts every chain from the previous "
                "run's adaptive_files/MLE_params.txt, so the start point would never be used. "
                "Delete the 'start_point' line(s) and 'initial_value:' field(s) (every sampler "
                "parameter has a prior, so the field is optional), or remove 'continue_run = 1'.")

    def check_bootstrap_supported(self, resumed=False):
        """Refuse ``bootstrap`` with a sampler (#935, #862).

        Called for a fresh run by :meth:`check_sampler_run_settings`, and by ``pybnf.main``
        before the bootstrap phase of every run, so a run resumed with ``-r`` finishes its fit
        and then stops before a replicate can empty its samples.txt. A resumed run's settings
        are the pickled ones, so with ``resumed`` the message says so rather than blaming the
        config file.
        """
        fit_type = self.config['fit_type']
        entry = FIT_TYPE_REGISTRY.get(fit_type)
        if entry is None or entry.family != 'sampler':
            return
        if (self.config.get('bootstrap') or 0) > 0:
            setting = f"'bootstrap = {self.config['bootstrap']}'"
            raise PybnfError(
                f"bootstrap is not supported for job_type = {fit_type}",
                (f"The run being resumed was started with {setting}. Its fit is complete and "
                 f"written, and no bootstrap replicate is run. " if resumed else
                 f"This config file sets {setting} with the sampler job_type = {fit_type}. ")
                + "No sampler restarts cleanly for a bootstrap replicate: depending on the "
                  "sampler, the run either stopped with an error after the whole main run, or "
                  "reported a random draw from the prior as each replicate's fit. A sampler's "
                  "posterior samples already describe the parameter uncertainty.",
                ["Use the credible intervals this run wrote. A resumed run keeps the settings it "
                 "was started with; the config file is not read for them.",
                 "To bootstrap, fit with an optimizer job_type."] if resumed else
                "Remove the 'bootstrap' line and use the credible intervals the sampler writes, "
                "or bootstrap a fit with an optimizer job_type.")

    def _refuse_unread_beta(self, fit_type, readers, resumed=False):
        """Refuse beta / beta_range on a sampler that does not temper (#860). A resumed run's
        settings are the pickled ones, so its message says so rather than blaming the file."""
        readers = ' and '.join(sorted(readers))
        if resumed and all(float(b) == 1.0 for b in (self.config.get('beta_range')
                                                     or self.config.get('beta') or [1.0])):
            # Betas that are all 1, from a list or from beta_range = 1 1, set population_size
            # when the run started; the rest of the run samples the beta = 1 posterior it asked
            # for, so there is nothing wrong to stop (review 4; beta_range, review 8).
            return
        source = 'The run being resumed was started with' if resumed else 'This config file sets'
        resume_hint = ("A resumed run keeps the settings it was started with, and the config "
                       "file is not read for them, so it cannot be continued with beta "
                       "honoured. Start a fresh run instead.")
        if self.config.get('beta_range') is not None:
            raise PybnfError(
                f"'beta_range' is not read by job_type = {fit_type}",
                f"{source} 'beta_range', but job_type = {fit_type} does not "
                f"temper its target: it samples the beta = 1 posterior whatever beta is "
                f"set to. Only {readers} read beta.",
                resume_hint if resumed else
                "Remove the 'beta_range' line, or use job_type = pt for a tempered ladder.")
        beta = [float(b) for b in self.config.get('beta') or [1.0]]
        if beta != [1.0]:
            values = ' '.join('%g' % b for b in beta)
            raise PybnfError(
                f"'beta' is not read by job_type = {fit_type}",
                f"{source} 'beta = {values}', but job_type = {fit_type} does "
                f"not temper its target: it samples the beta = 1 posterior whatever beta "
                f"is set to. Only {readers} read beta"
                + (f", and a list of {len(beta)} betas {'set' if resumed else 'would set'} "
                   f"population_size to {len(beta)}." if len(beta) > 1 else "."),
                resume_hint if resumed else
                "Remove the 'beta' line, or use job_type = pt, which tempers by beta (mh does "
                "too, but is deprecated)." if len(beta) == 1 else
                "Remove the 'beta' line, or use job_type = pt for a ladder of betas (mh, given "
                "several, pools every chain's draws whatever its beta, and is deprecated).")

    def _check_starting_params_values(self, fit_type):
        """Check a sampler's ``starting_params`` against the parameters it lands on (#1013).

        The sampler copies the values into every chain by position, in declaration order
        (samplers/base.py start_run). Before this, an out-of-box value left am stuck outside
        the box for the whole run, an extra value was dropped and a missing one was an
        IndexError.
        """
        values = self.config.get('starting_params')
        if not values:
            return
        if self.config.get('continue_run') == 1:
            raise PybnfError(
                "both 'starting_params' and 'continue_run' are set",
                "This config file sets 'starting_params' and also 'continue_run = 1'. "
                "continue_run starts every chain from the previous run's "
                "adaptive_files/MLE_params.txt, so 'starting_params' would never be used. "
                "Delete one of the two lines.")
        order = ', '.join(v.name for v in self.variables)
        if len(values) != len(self.variables):
            raise PybnfError(
                f"'starting_params' has {len(values)} values for {len(self.variables)} "
                f"free parameters",
                f"'starting_params' gives one value per free parameter, in the order the "
                f"parameters are declared: {order}. This config file gives {len(values)} "
                f"value(s) for {len(self.variables)} parameter(s), so the values cannot be "
                f"matched to the parameters.",
                "Give exactly one value per parameter in that order, or use one "
                "'start_point = <parameter> <value>' line per parameter instead, which is "
                "matched by name.")
        for i, (v, raw) in enumerate(zip(self.variables, values)):
            self._refuse_bad_start_value(
                v, float(raw),
                f"Value {i + 1} of 'starting_params' ({raw}), which is for '{v.name}' "
                f"(declaration order: {order}),",
                box_hint="'starting_params' is matched to the parameters by declaration "
                         "order. samples.txt and sorted_params*.txt sort their columns by "
                         "name, so a row pasted from one of them can put a value on the wrong "
                         "parameter. Check the order, widen the bounds, or correct the value.")

    def _warn_unbounded_start_points(self):
        """Warn once for start points that no declared box can validate (#583 item 3, #559 §2).

        ``var`` / ``logvar`` and an untruncated prior carry no finite support, so a start
        point for them is accepted unchecked and the search that follows can leave any box
        the user believes in without a word. That is the failure mode that produced an
        apparent record fit whose parameters had left their declared range, so it is worth a
        line even though the resolver itself is behaving correctly.
        """
        by_name = {v.name: v for v in self.variables}
        loose = [n for n in sorted(self.start_point)
                 if not all(np.isfinite(b) for b in self._start_point_box(by_name[n]))]
        if not loose:
            return
        names = ', '.join(loose)
        logger.warning(f'Start point declared for unbounded parameter(s): {names}')
        print1(f"Warning: the start point for {names} cannot be checked against a box, because "
               f"{'that parameter declares' if len(loose) == 1 else 'those parameters declare'} "
               f"no bounds. The fit may also finish outside the range you have in mind. Give "
               f"each a 'lower:'/'upper:' box (or a uniform/loguniform prior) to have both the "
               f"start point and the search bounded.")

    def _free_parameter_from_record(self, pid, raw_fields, initialization_distribution):
        """Build a :class:`~pybnf.pset.FreeParameter` from a new-era ``parameter:`` record.

        The mapping itself lives in :mod:`pybnf.parameter_record`, because the PEtab
        exporter reads the same records when it serializes a job and must land on the
        same object this does -- it used to skip them entirely for want of a builder it
        could reach (#733). Kept as a method so the loader below, and the ADR-0043 tests
        that exercise the record grammar directly, still call one name.
        """
        return free_parameter_from_record(pid, raw_fields, initialization_distribution)

    @staticmethod
    def _declaration_kind(v):
        """How ``v`` was declared, for the coherence rules: ``'point'`` (a single start
        value, no prior), ``'box'`` (a prior with bounded support -- a uniform box, or any
        family truncated to one), or ``'unbounded'`` (a prior with no box).

        Read off the built :class:`~pybnf.pset.FreeParameter` rather than off the config
        key that declared it. That is what makes the rules apply to **both** declaration
        syntaxes: the legacy positional ``*_var`` keywords and the new-era ``parameter:``
        record produce the same FreeParameter, so they get the same answer here (#603).
        """
        if not v.has_prior:
            return 'point'
        return 'box' if v.has_bounded_support else 'unbounded'

    def _check_variable_keyword_combination(self, fit_type, variables):
        """Validate that the fit's free-parameter declarations match what the fit_type
        accepts -- the var/logvar-vs-prior rule, generalized for the box optimizers.

        Two categories of fit_type (ADR-0005):

        * **start-point optimizer** (``refiner``): runs either from a single
          ``var`` / ``logvar`` point *or* over a bounded-prior box, but not a mix, and
          not an unbounded prior (which has no box to span).
        * **everything else** (samplers, population optimizers): draws every
          variable from a prior, so it never takes ``var`` / ``logvar``.

        ADR-0015 derived the var/logvar rule from ``refiner`` alone because "is a
        refiner" and "takes a var/logvar point" then coincided; #404/ADR-0017 split box
        mode onto ``start_from_box``. Every registered refiner now also carries
        ``start_from_box``, so the two sets are identical and the third category ADR-0015
        anticipated -- a point-only start optimizer -- is empty. The branch that served it
        was dead code and is gone.

        Takes ``variables`` (the built :class:`~pybnf.pset.FreeParameter` list) rather
        than reading config keys. The old form pattern-matched key names with
        ``re.search('var$', k[0])``, which a ``('parameter', id)`` record never matches --
        so the whole rule was silently bypassed by the edition-2 syntax, and a
        configuration this refuses when written positionally was accepted when written as
        a record (#603). Keying on the FreeParameter is also the only correct discriminator:
        a *truncated* prior carries a real finite box while its family does not, so the
        family-keyed keyword set called it unbounded.
        """
        start_point_types = {code for code, e in FIT_TYPE_REGISTRY.items() if e.refiner}
        kinds = {v.name: self._declaration_kind(v) for v in variables}
        point = sorted(n for n, k in kinds.items() if k == 'point')
        prior = sorted(n for n, k in kinds.items() if k != 'point')
        unbounded = sorted(n for n, k in kinds.items() if k == 'unbounded')

        point_names, prior_names = ', '.join(point), ', '.join(prior)

        if fit_type not in start_point_types:
            if point:
                methods = ' / '.join(sorted(start_point_types))
                raise PybnfError(
                    'Tried to use start-point variable type in another algorithm.',
                    f"Parameter(s) {point_names} are declared as a single start point -- the "
                    f"var / logvar keyword, or a 'parameter:' record with no prior and no "
                    f"bounds -- but job_type = {fit_type} draws every parameter from a prior, "
                    f"so there is nothing for a lone start value to mean.\nA start point is "
                    f"only a complete declaration for the start-point optimizers "
                    f"(job_type = {methods}). For any other method give each parameter a prior "
                    f"(uniform_var / loguniform_var / normal_var / ...), or a 'parameter:' "
                    f"record with a 'prior:' or a 'lower:'/'upper:' box.")
            return

        # A start-point optimizer from here on.
        if not prior:
            return  # classic single-point start (var / logvar only, or no vars)

        if point:
            raise PybnfError(
                'Mixed start-point and box variable types',
                f"job_type = {fit_type} is given both kinds of declaration at once: "
                f"{point_names} declared as a single start point (var / logvar, or a "
                f"'parameter:' record with no prior), and {prior_names} declared with a "
                f"prior.\nUse one consistent style -- a start point for every parameter, or a "
                f"bounded prior for every parameter. To search a box *and* begin at a chosen "
                f"point, give every parameter a bounded prior and name the point with "
                f"'start_point = <parameter> <value>'.")
        if unbounded:
            unbounded_names = ', '.join(unbounded)
            # A record whose 'lower:'/'upper:' lie at the prior's own support truncates
            # nothing (ADR-0047, #1090). The advice below is to add a box, so say why the
            # bounds such a record already declares do not make one.
            support_note = support_bounds_note(v for v in variables if v.name in unbounded)
            support_note = f'\n{support_note}' if support_note else ''
            raise PybnfError(
                'Box-mode optimizer requires a bounded prior',
                f"job_type = {fit_type} runs a global box search when given priors, which "
                f"needs a bounded box, but parameter(s) {unbounded_names} have an unbounded "
                f"prior.\nUse uniform_var / loguniform_var for box mode, add a "
                f"'lower:'/'upper:' box to the parameter's record to truncate the prior, or "
                f"use var / logvar for a single-point start.{support_note}")

    def _check_variable_correspondence(self):
        """Verify the config's free parameters and the models' parameters line up.

        PyBNF's load-time guard against a mistyped or orphaned free parameter. It
        runs once at config load (every fit_type except 'check') and raises rather
        than letting a fit proceed with a silently-wrong parameterization. Two
        directions:

        * config -> model: every .conf variable must appear in *at least one*
          model; a variable in no model is almost always a typo. This is what makes
          the per-model appliers' silent skip safe -- BngsimModel.execute and
          SbmlModelNoTimeout._modify_params deliberately skip a parameter not in
          *that* model (it may belong to another model in a multi-model fit), and
          this check catches a genuine typo here, before any simulation runs.
        * model -> config: every ``__FREE`` declared in a model file must be in the
          .conf, so you can't forget to fit one.

        Parameter names are unioned across all models, so multi-model and
        mixed-type fits work (a variable valid in any one model passes). The models
        spell parameters differently -- BNGL uses ``k__FREE``, SBML/bngsim use the
        bare ``kcat`` -- and the union accommodates both in one PSet.

        Param-agnostic models are skipped: a model exposing no enumerable parameter
        set takes its parameters from the .conf, so nothing can be proven a typo
        against it. AnalyticalModel and ExpressionModel are the examples (empty
        ``param_names`` by design -- the analytical menu and the bring-your-own
        expression); the ``hasattr`` guard also covers any future model type that never
        sets ``param_names``. This is the single config-level correspondence guard;
        do not add a duplicate elsewhere, and keep its regression tests
        (test_config_class) in sync.

        Under a new-era edition (>= 2) this delegates to
        :meth:`_check_variable_correspondence_modern`: BNGL free parameters bind by
        id with no ``__FREE`` marker (ADR-0034), so the model -> config "must-fit"
        direction goes away and the config -> model direction resolves against each
        model's full parameter namespace. The legacy body below is unchanged.
        """
        from .analytical_model import AnalyticalModel, CallableModel, ExpressionModel

        if edition.is_modern(edition.resolve_edition(self.config.get('edition'))):
            self._check_variable_correspondence_modern()
            return

        # Skip if any model is param-agnostic (no enumerable parameter set): its
        # parameters come from the .conf, so nothing here is provably a typo. The
        # hasattr clause future-proofs against a model type that never sets
        # param_names (which would otherwise AttributeError in the union below).
        for m in self.models.values():
            if isinstance(m, (AnalyticalModel, ExpressionModel, CallableModel)) or not hasattr(m, 'param_names'):
                return

        model_vars = set()
        for m in self.models.values():
            model_vars.update(getattr(m, 'param_names', set()))

        variables_names = {v.name for v in self.variables}
        extra_in_conf = variables_names.difference(model_vars)
        # An estimated qualitative-constraint scale (qualitative_scale = fit) is a
        # nuisance bound to no model parameter, not a typo.
        qscale = self._qualitative_scale_param()
        if qscale is not None:
            extra_in_conf.discard(qscale)
        extra_in_model = set(model_vars).difference(variables_names)
        # Only __FREE-suffixed names are "must-fit" model parameters; ignore other
        # model params (e.g. SBML species/globals) that legitimately aren't fit.
        # (Was `p[-8:] == '__FREE'`, comparing an 8-char slice to a 6-char string --
        # always False, so this whole direction silently never fired.)
        extra_in_model = {p for p in extra_in_model if p.endswith('__FREE')}

        if len(extra_in_conf) > 0:
            raise PybnfError('The following variables are declared in the .conf file, but were not found in any model '
                             f'file: {extra_in_conf}')
        if len(extra_in_model) > 0:
            raise PybnfError('The following free parameters are in your model files, but are not declared in your '
                             f'.conf file: {extra_in_model}')

    def _nuisance_params(self):
        """Free parameter names consumed outside the model itself (estimated noise scales,
        measurement-layer parameters, per-measurement tokens, condition-only parameters,
        and an estimated qualitative-constraint scale)."""
        nuisance = set(self.obj.required_free_noise_params()) if getattr(self, 'obj', None) is not None else set()
        nuisance |= getattr(self, '_measurement_free_params', set())
        nuisance |= getattr(self, '_per_measurement_free_params', set())
        nuisance |= getattr(self, '_condition_free_params', set())
        qscale = self._qualitative_scale_param()
        if qscale is not None:
            nuisance.add(qscale)
        return nuisance

    def _check_variable_correspondence_modern(self):
        """New-era (edition >= 2) free-parameter typo check (ADR-0034).

        Bind-by-id: a config free parameter whose name matches a model parameter id
        is bound to that parameter (``set_param``) -- the same contract the SBML and
        bngsim backends use -- with no ``__FREE`` marker and the model file carried
        verbatim. The model-file marker used to double as a wiring check; this
        replaces that with a typo check on the config free parameters:

        * a free parameter matching a model parameter id -> bound (the common case);
        * a free parameter matching no id but referenced by the objective /
          ``noise_model`` surface (an intended nuisance, e.g. a free sigma the model
          never sees) -> fine -- the same source :meth:`_load_variables` validates;
        * a free parameter matching no id **and** referenced by no such surface ->
          almost certainly a typo -> error (listing the models' parameter names).

        There is no model -> config direction in the new era: a verbatim model
        carries no ``__FREE`` markers, so every model parameter is an optional knob,
        fit only when declared (unlike legacy's must-fit ``__FREE``). Ids are unioned
        across models, so multi-model fits work (a variable valid in any one model
        passes), mirroring the legacy union.
        """
        from .analytical_model import AnalyticalModel, CallableModel, ExpressionModel

        # Param-agnostic models (the analytical menu's AnalyticalModel, the bring-your-own
        # ExpressionModel / CallableModel) take their parameters from the .conf -- and the
        # expression/callable binds them by name itself -- so nothing can be proven a typo against
        # them: skip the whole check, exactly as the legacy branch does.
        for m in self.models.values():
            if isinstance(m, (AnalyticalModel, ExpressionModel, CallableModel)) or not hasattr(m, 'param_names'):
                return

        model_ids = set()
        for m in self.models.values():
            model_ids.update(self._bindable_param_ids(m))

        # Free parameters the objective / per-observable noise_model, measurement layer,
        # per-measurement bindings, conditions, or qualitative_scale consume outside the model.
        nuisance = self._nuisance_params()

        orphans = sorted(v.name for v in self.variables
                         if v.name not in model_ids and v.name not in nuisance)
        if orphans:
            listed = ', '.join(sorted(model_ids)) if model_ids else '(none)'
            raise PybnfError(
                'Free parameter(s) match no model parameter: ' + ', '.join(orphans),
                f"The free parameter(s) {', '.join(orphans)} are declared in the .conf "
                f"file but match no parameter id in any model file, and are not "
                f"referenced by the objective or a noise_model as a nuisance parameter. "
                f"Under edition >= 2 a free parameter binds to a model parameter by id "
                f"(there is no '__FREE' marker), so this is almost certainly a typo.\n"
                f"The model parameter ids are: {listed}")

    @staticmethod
    def _bindable_param_ids(model):
        """The model parameter ids a new-era config free parameter may bind to.

        For a BNGL model this is the full ``begin parameters`` namespace
        (``model_param_names``, ADR-0034), not the legacy ``__FREE`` tokens
        (``param_names``); for the SBML / bngsim backends it is ``param_names``
        (species + globals), already the bind-by-id namespace. Returns an empty set
        for a model exposing neither (the caller has already excluded the
        param-agnostic models that legitimately take their parameters from the conf).
        """
        if isinstance(model, BNGLModel):
            return set(getattr(model, 'model_param_names', ()))
        return set(getattr(model, 'param_names', ()))

    def _postprocess_normalization(self):
        """
        Postprocessing on the 'normalization' key
        :return:
        """
        seedoc = "\nSee the documentation for the syntax options for the 'normalization' key"
        # peak/init/zero/unit rescale the SIMULATED column before scoring; floor (an additive
        # measurement-noise floor x' = x + rho*max(x)) and scale (analytic per-series optimal
        # scaling) are the ADR-0066 primitives, applied to the data too. floor/scale are
        # edition-2-only new-era features that can chain, so the legacy per-file form keeps only
        # the original four.
        valid = ('init', 'peak', 'zero', 'unit', 'floor', 'scale')
        legacy_valid = ('init', 'peak', 'zero', 'unit')

        # New-era per-observable rules (ADR-0053, #444; chains ADR-0066, #479): structural
        # ('normalization', target) tuple keys, where target is an observable name or
        # '<experiment>.<observable>' and the value is a *chain* (a bare string, or a list of
        # transforms each a string or a (name, arg) tuple). Normalization is a per-observable
        # *prediction* transform (a sibling of the per-observable noise_model / cumulative
        # surface, ADR-0021/0051), so the new era keys it by observable (and optionally an
        # experiment), never a filename. Collected + validated here, then resolved against the
        # (experiment x column) grid below; the layers form a total specificity order (whole-fit
        # default < per-observable < per-(experiment, observable)).
        ed = edition.resolve_edition(self.config.get('edition'))
        per_obs, per_exp_obs = {}, {}
        norm_tuple_keys = [k for k in self.config
                           if isinstance(k, tuple) and k[0] == 'normalization']
        for k in norm_tuple_keys:
            target = k[1]
            chain = self._canonical_norm_chain(self.config[k], valid, f" for '{target}'", seedoc)
            if '.' in target:
                exp_name, obs = target.split('.', 1)
                per_exp_obs[(exp_name, obs)] = chain
            else:
                per_obs[target] = chain
        if norm_tuple_keys:
            edition.require_edition(
                ed, 2, "per-observable normalization ('normalization <observable> = <type>')")

        base = self.config['normalization']

        if type(base) == dict:
            # Legacy per-FILE normalization (keyed by .exp filename). It is incompatible
            # with the new-era surface, which keys data by experiment name, not filename
            # (ADR-0028): the filename stem is no longer the data key, so a per-file rule
            # would silently fail to resolve (issue #444). Under a modern edition redirect
            # to the per-observable form rather than mis-resolve; legacy edition keeps the
            # historical filename behaviour byte-identical.
            if ed >= 2:
                raise PybnfError(
                    "Per-file normalization (normalization = <type>: <file.exp>) is a legacy "
                    "form not supported under edition >= 2",
                    "Under edition >= 2 a config keys its data by experiment name, not by .exp "
                    "filename, so per-file normalization does not apply. Use the per-observable "
                    "form 'normalization <observable> = <type>' (every experiment) or "
                    "'normalization <experiment>.<observable> = <type>' (one experiment)."
                    + seedoc)
            self._postprocess_legacy_normalization_dict(legacy_valid, seedoc)
            return

        whole_fit = (self._canonical_norm_chain(base, valid, "", seedoc)
                     if isinstance(base, (str, list)) else None)
        if whole_fit is None and not norm_tuple_keys:
            return  # nothing declared (base is None and no per-observable rules)

        result, analytic_scale, exp_ops = self._resolve_normalization_grid(
            whole_fit, per_obs, per_exp_obs, seedoc)
        # {data_key: [(transform, [cols])]} of the SIM-side (peak/init/zero/unit/floor) transforms.
        self.config['normalization'] = result or None
        # {data_key: frozenset(cols)} the objective analytically scales at scoring time, or None.
        if analytic_scale:
            self.config['analytic_scale'] = analytic_scale
        # Apply the SYMMETRIC transforms (floor) to the experimental data in place, once: a floor
        # is only meaningful applied identically to sim and data (ADR-0066). The sim side is
        # floored per-evaluation from result[data_key]; here the data is floored from its own max.
        for m, dk, ops in exp_ops:
            self.exp_data[m][dk].normalize(ops)

    #: Normalization transforms applied *symmetrically* to sim and data (ADR-0066): a floor
    #: (``x' = x + rho*max(x)``) is only meaningful applied identically to both. peak/init/
    #: zero/unit remain sim-only (the data is pre-normalized by the user). ``scale`` is applied
    #: to neither column directly -- it is profiled jointly from both at scoring time.
    _SYMMETRIC_NORMALIZATIONS = frozenset({'floor'})

    @staticmethod
    def _canonical_norm_chain(value, valid, where, seedoc):
        """Canonicalize a normalization value (a bare string or a chain list; parse.py, ADR-0066)
        into a list of transforms, validating each transform name against ``valid``. Each
        transform stays a bare string (argument-less) or a ``(name, arg)`` tuple (``floor``'s
        rho). ``where`` is a context suffix for the error (`` for 'x'``)."""
        chain = list(value) if isinstance(value, list) else [value]
        for t in chain:
            name = t[0] if isinstance(t, tuple) else t
            if name not in valid:
                raise PybnfError(
                    f"Invalid normalization type '{name}'{where}",
                    f"Invalid normalization type '{name}'. Options are: init, peak, zero, unit, "
                    f"floor, scale." + seedoc)
        return chain

    def _resolve_normalization_grid(self, whole_fit, per_obs, per_exp_obs, seedoc):
        """Resolve the per-(experiment, observable) normalization grid from the layered
        new-era rules (ADR-0053; chains + scale ADR-0066): for each measured observable column
        of each experiment, the most specific rule wins -- a per-(experiment, observable)
        override (``<exp>.<obs>``), else a per-observable rule (``<obs>``), else the whole-fit
        default (``normalization = <chain>``). Each rule is a *chain* of transforms.

        Returns ``(result, analytic_scale, exp_ops)``:

        * ``result`` -- ``{data_key: [(transform, [columns])]}`` of the SIM-side transforms
          (peak/init/zero/unit/floor), applied in order, the form ``Result.normalize`` /
          ``Data.normalize`` already consume (a ``transform`` is a bare string or a ``(name,
          arg)`` tuple).
        * ``analytic_scale`` -- ``{data_key: frozenset(columns)}`` the objective profiles a
          per-series optimal ``scale`` for at scoring time (routed to the objective, not a
          ``Data`` transform).
        * ``exp_ops`` -- ``[(model, data_key, [(transform, [columns])])]`` of the SYMMETRIC
          transforms (floor) the caller applies to the *experimental* data in place.

        Validates that every declared target matched a real measured observable (a typo
        otherwise), mirroring the new-era ``observable:`` override's unknown-header check.
        """
        # data_key (model, suffix) -> experiment name, so a ``<exp>.<obs>`` override matches
        # by the experiment NAME the user wrote even when the data_key is name+condition.
        dk_to_name = {(base, dk): name
                      for name, (base, dk) in self._experiment_data_keys.items()}
        known_exp_names = set(self._experiment_data_keys)

        matched_obs, matched_exp_obs, all_observables = set(), set(), set()
        result, analytic_scale, exp_ops = {}, {}, []
        for m in self.exp_data:
            for dk in self.exp_data[m]:
                d = self.exp_data[m][dk]
                noise = self._noise_columns_of(m, d)
                cols = [c for c in d.cols if d.cols[c] != 0 and c not in noise]
                all_observables.update(cols)
                exp_name = dk_to_name.get((m, dk), dk)
                # Resolve each column's chain (most specific rule wins), preserving column order.
                chain_of_col = {}
                for c in cols:
                    if (exp_name, c) in per_exp_obs:
                        chain_of_col[c] = per_exp_obs[(exp_name, c)]
                        matched_exp_obs.add((exp_name, c))
                    elif c in per_obs:
                        chain_of_col[c] = per_obs[c]
                        matched_obs.add(c)
                    elif whole_fit is not None:
                        chain_of_col[c] = whole_fit
                    # else: covered by no rule -> left un-normalized
                # Group columns sharing an identical chain (in first-appearance order), then emit
                # each group's transforms in chain order, splitting them by seam: peak/init/zero/
                # unit/floor are Data-level SIM transforms (floor also lands on the data via
                # exp_ops); scale is an analytic scoring-time transform routed to the objective.
                by_chain, order = {}, []
                for c in cols:
                    if c not in chain_of_col:
                        continue
                    key = tuple(chain_of_col[c])
                    if key not in by_chain:
                        by_chain[key] = (chain_of_col[c], [])
                        order.append(key)
                    by_chain[key][1].append(c)
                sim_groups, scale_cols, sym_ops = [], [], []
                for key in order:
                    chain, gcols = by_chain[key]
                    for t in chain:
                        name = t[0] if isinstance(t, tuple) else t
                        if name == 'scale':
                            scale_cols.extend(gcols)
                        else:
                            sim_groups.append((t, list(gcols)))
                            if name in self._SYMMETRIC_NORMALIZATIONS:
                                sym_ops.append((t, list(gcols)))
                if sim_groups:
                    result[dk] = sim_groups
                if scale_cols:
                    analytic_scale[dk] = frozenset(scale_cols)
                if sym_ops:
                    exp_ops.append((m, dk, sym_ops))

        # Typo guards: a declared observable / experiment.observable that matched nothing.
        unmatched_obs = sorted(set(per_obs) - matched_obs)
        if unmatched_obs:
            raise PybnfError(
                f"normalization references unknown observable(s) {unmatched_obs}",
                f"normalization was specified for {unmatched_obs}, but no experiment measures "
                f"an observable by that name. Measured observables are "
                f"{sorted(all_observables)}." + seedoc)
        for (exp_name, obs) in per_exp_obs:
            if exp_name not in known_exp_names:
                raise PybnfError(
                    f"normalization references unknown experiment '{exp_name}'",
                    f"normalization '{exp_name}.{obs}' names experiment '{exp_name}', which is "
                    f"not defined. Experiments are {sorted(known_exp_names)}." + seedoc)
            if (exp_name, obs) not in matched_exp_obs:
                raise PybnfError(
                    f"normalization references unknown observable '{obs}' in experiment "
                    f"'{exp_name}'",
                    f"normalization '{exp_name}.{obs}' names observable '{obs}', which experiment "
                    f"'{exp_name}' does not measure." + seedoc)
        if whole_fit is not None and not result and not analytic_scale:
            raise PybnfError(
                'Whole-fit normalization has no measured .exp observable columns to apply to',
                "A whole-fit 'normalization' setting applies to measured observables in .exp "
                "data files, but this configuration has no measured .exp columns (for example, "
                "a constraint-only fit). Remove 'normalization', or add an .exp measurement file."
                + seedoc)
        return result, analytic_scale, exp_ops

    def _postprocess_legacy_normalization_dict(self, valid, seedoc):
        """Legacy per-FILE normalization (``normalization = <type>: <file.exp>``), keyed by
        ``.exp`` filename -- the historical surface, kept byte-identical for legacy-edition
        jobs (the new-era per-observable form lives in :meth:`_resolve_normalization_grid`).
        Re-keys the filename dict to the data suffix and expands each entry to the
        ``{suffix: [(type, [columns])]}`` form the normalizer consumes."""
        newdict = dict()
        for ef in self.config['normalization']:
            if not isinstance(ef, str):
                continue  # skip the modern ('normalization', target) tuple keys
            if ef not in self.config['exp_data']:
                raise PybnfError(f"Invalid exp file {ef} under the normalization key",
                                 f"The exp file {ef} given under the 'normalization' keyword is not associated with "
                                 "any model." + seedoc)
            val = self.config['normalization'][ef]

            # Figure out how to get to the right data object (it's in a dict keyed on model name, then suffix)
            m = None
            for modelpath in self.config['models']:
                if ef in self.config[modelpath]:
                    m = self._file_prefix(modelpath, '(bngl|xml|ant)')
                    break
            suff = self._file_prefix(ef)

            def checkval(v):
                if v not in valid:
                    raise PybnfError("Invalid normalization type '{}'".format(self.config['normalization'][ef]),
                                     "Invalid normalization type '{}'. Options are: init, peak, zero, unit".format(self.config['normalization'][ef]) + seedoc)
            if type(val) == str:
                # This exp file has a single normalization type for all columns.
                # Convert to column-specific form using only the columns present in the .exp file,
                # so that simulation columns used only by .prop constraints are not normalized.
                checkval(val)
                exp_cols = [c for c in self.exp_data[m][suff].cols
                            if self.exp_data[m][suff].cols[c] != 0
                            and c not in self._noise_columns_of(m, self.exp_data[m][suff])]
                if not exp_cols:
                    continue
                val = [(val, exp_cols)]
            else:
                # This exp file has a list of one or more pairs specifying (normalization_type, [columns])
                for (i, (ntype, cols)) in enumerate(val):
                    checkval(ntype)
                    new_cols = []
                    if type(cols[0]) == int:
                        # Need to convert to string labels, because the indices into the sim data will be different
                        to_convert = cols
                        for label in self.exp_data[m][suff].cols:
                            ci = self.exp_data[m][suff].cols[label]
                            if ci in to_convert:
                                to_convert.remove(ci)
                                new_cols.append(label)
                        if len(to_convert) > 0:
                            raise PybnfError(f"Invalid normalization column {to_convert[0]} for file {ef}",
                                             "Specified normalization for column %i in file %s, but that file "
                                             "contains only %i columns." % (
                                             to_convert[0], ef, self.exp_data[m][suff].data.shape[1]) + seedoc)
                    else:
                        new_cols = cols
                    # Iterate over a copy: the _SD branch below removes from
                    # new_cols, and aliasing the iterator to the same list
                    # would skip the element after each removal (so a second
                    # consecutive _SD column was silently kept).
                    new_cols_iter = list(new_cols)
                    for c in new_cols_iter:
                        if c not in self.exp_data[m][suff].cols:
                            raise PybnfError(f"Invalid normalization column {c} for file {ef}",
                                             f"Specified normalization for column {c} in file {ef}, but that file does "
                                             "not contain that column name." + seedoc)
                        if (c[-3:] == '_SD'
                                and c in self._noise_columns_of(m, self.exp_data[m][suff])):
                            logger.info(f'Removing {c} from the normalization list')
                            print1(f"Warning: You specified a normalization for {c}, but I can't normalize a "
                                   "standard deviation separately, because it's not an output of the simulation. "
                                   f"I'm ignoring your {c} setting and assuming it's on the same scale as its data "
                                   "column.")
                            new_cols.remove(c)
                    # Update with the postprocessed normalization info
                    val[i] = (ntype, new_cols)

            newdict[suff] = val
        self.config['normalization'].update(newdict)

    def _load_postprocessing(self):
        """
        Loads config info for user-specified Python scripts for postprocessing data
        :return:
        """
        self.postprocessing = dict()
        if 'postprocess' not in self.config:
            return

        for spec in self.config['postprocess']:
            script = self._absolute(spec[0])
            suffixes = spec[1:]

            # Check for simple errors in the script here, before we start running anything.
            try:
                # This incantation loads the module as postproc
                import importlib.util
                logger.info(f'Prepare to load the script {script}')
                spec = importlib.util.spec_from_file_location("postprocessor", script)
                if not spec:
                    raise PybnfError(f'Could not load the postprocessing script {script}. Make sure this is a Python '
                                     'file (.py)')
                postproc = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(postproc)
                # Now postproc is the user-defined Python module
            except OSError:
                raise PybnfError(f'Could not load the postprocessing script {script}')
            # AttributeError, not NameError: `postproc` is a module object, and a
            # missing attribute on one raises AttributeError. NameError is what an
            # unbound local or global raises, which this expression is not -- so the
            # message below was unreachable and the user got a raw traceback from the
            # catch-all in pybnf.main() instead (#748). Mirrors the same check in
            # analytical_model._resolve_callable_entry_point, written later against the
            # same loader: the script is validated here, at config load, rather than
            # failing mid-run on a dask worker in Result.postprocess_data.
            try:
                func = getattr(postproc, 'postprocess')
            except AttributeError:
                raise PybnfError(f'The postprocessing script {script} should contain a definition of the function '
                                 'postprocess(data). This function was not found.')
            if not callable(func):
                raise PybnfError(f'The postprocessing script {script} defines postprocess as a non-callable '
                                 f'{type(func).__name__}. It should define the function postprocess(data), which '
                                 'takes a Data object and returns one.')

            for suff in suffixes:

                # Need to backsolve the model name based on the suffix.
                model_choices = []
                for modelname in self.models:
                    if suff in self.models[modelname].get_suffixes():
                        model_choices.append(modelname)
                if len(model_choices) == 0:
                    raise PybnfError(f'Suffix {suff} was specified for a postprocessing script, but that suffix was not '
                                     'found in any model')
                if len(model_choices) > 1:
                    raise PybnfError(f'Suffix {suff} was specified for a postprocessing script, but was found in multiple '
                                     'models. Please rename suffixes to avoid this ambiguity.')
                key = (model_choices[0], suff)
                if key in self.postprocessing:
                    prev_script = self.postprocessing[key]
                    raise PybnfError(
                        f"Suffix '{suff}' is assigned multiple postprocess scripts",
                        f"Suffix '{suff}' on model '{model_choices[0]}' is targeted by more than "
                        f"one 'postprocess' entry ({prev_script} and {script}). PyBNF runs at most "
                        "one postprocess script per suffix; combine the transforms into one script "
                        "or remove the duplicate 'postprocess' line.")
                self.postprocessing[key] = script


class UnknownObjectiveFunctionError(PybnfError):
    pass


class UnspecifiedConfigurationKeyError(PybnfError):
    pass


class UnmatchedExperimentalDataError(PybnfError):
    pass
