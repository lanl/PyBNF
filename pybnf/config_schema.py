"""Pydantic config schema — the typed substrate behind ``Configuration`` (ADR-0002).

M2.1 turns PyBNF's configuration knowledge from scattered, untyped sources (the
``parse.py`` key-type lists, the hand-rolled ``default_config()`` dict, the
per-fit_type preprocessing) into a typed Pydantic model that owns the defaults,
types, and coercion in one place. This module holds the **global** schema and the
shared :class:`PyBNFConfigModel` base; the per-method (family) schemas subclass
that base and co-locate with their algorithm classes (M2.1 Stage b, ADR-0006),
reached by ``Configuration._build_config`` through the registry
(``FitTypeEntry.schema``).

Each fit_type's effective config is **narrowed** to the keys that method reads
(ADR-0013, M2.1 Stage c): ``global defaults + its own method schema (defaults +
overrides) + extras``, so a ``de`` fit no longer carries ``cognitive`` /
``particle_weight`` / the MCMC defaults. :func:`default_union` (global defaults
unioned with every method schema's defaults) is **no longer** the
``_build_config`` baseline; it survives only behind the ``default_config()``
compat shim as the "every possible default" view. The one cross-fit_type reach --
``refine`` pulling in the whole Simplex schema -- is an explicit overlay in
``Configuration._build_config`` (the ``_REFINER_SCHEMA`` seam).

The flow is ``pyparsing (structural) -> raw dict -> Pydantic (validate / coerce /
default) -> effective dict``. ``Configuration`` keeps exposing a plain dict
(``config.config``) so the ~294 existing ``config.config['x']`` reaches stay
untouched (dict-compat per ADR-0002); typed access migrates opportunistically in
Stage (c). A Pydantic ``ValidationError`` is translated to ``PybnfError`` at the
call site in ``config.py``.

Faithfulness notes (the golden-config net, ``test_config_golden.py``, is the
oracle):

* Pydantic v2 does **not** validate field defaults, so an int-literal default on
  a float-typed field (e.g. ``adaptive_n_max = 30``) is stored and dumped as the
  int ``30`` -- byte-identical to the old ``default_config()``. A *user-supplied*
  value still coerces through the field type.
* For a key with a typed scalar field, ``parse.ploop`` has already coerced the
  value (the ``numkeys_int`` / ``numkeys_float`` / ``mult*`` lists), so per-field
  coercion here is redundant -- both produce the same type. It is **not** a no-op
  for every token-list key, though: ~15 have no typed field that coerces, so for
  those ``parse.py`` is the *sole* coercion source -- ``credible_intervals`` is a
  bare ``list``; ``exchange_every`` / ``adaptive_step_size`` / ``starting_params``
  / ``calculate_covari`` are ``Any``; the required keys ``population_size`` /
  ``max_iterations`` / ``verbosity`` and the ``RUNTIME_KEYS`` ride through as
  extras. Making the schema own *all* coercion would mean modeling those 15 --
  decided not worth it (lanl/PyBNF#402, closed): the redundancy is benign and it
  would fight the deliberate extras / ``RUNTIME_KEYS`` / ``Any`` escape hatches.
* ``exchange_every`` is typed ``Any`` (now on ``MCMCFamilyConfig``): ``parse``
  coerces it to ``int``, but the MCMC family's ``postprocess`` hook overwrites it
  with ``np.inf`` for the non-PT methods, so the field must hold both an int and an
  infinity without re-coercion.
* ``lambda`` is a Python keyword, so its field is ``lambda_`` with
  ``alias='lambda'``; the model is dumped ``by_alias=True`` to emit ``'lambda'``.

Keys a user may legitimately set that are *not* in this schema (the required
``population_size`` / ``max_iterations``, method-only keys like ``beta_range`` /
``init_size``, and the structural model/exp/free-parameter keys) are not modeled
here: ``Configuration`` carries them through as "extras" alongside the dumped
schema. They gain typed validation as method schemas land in Stage (b).
"""

from typing import Any, ClassVar, Literal, Optional

import os
from pathlib import Path

from pydantic import BaseModel, ConfigDict, Field

from .registry import FIT_TYPE_REGISTRY


def _default_bng_command():
    """Reproduce ``default_config()``'s BNGPATH-derived default exactly."""
    try:
        return str(Path(os.environ['BNGPATH']) / 'BNG2.pl')
    except KeyError:
        return ''


class PyBNFConfigModel(BaseModel):
    """Shared base for every PyBNF config model -- the global schema and each
    per-method (family) schema (M2.1 Stage b, ADR-0006).

    Carries the common pydantic settings, the :meth:`owned_keys` helper
    ``Configuration._build_config`` uses to partition a raw config dict into
    global / method / pass-through keys, and a no-op :meth:`postprocess` hook the
    MCMC family overrides with the beta-ladder logic (all other models inherit
    the no-op).
    """

    model_config = ConfigDict(
        populate_by_name=True,     # accept either 'lambda' (alias) or 'lambda_'
        extra='forbid',            # only this model's keys are passed in; catch leaks
        arbitrary_types_allowed=True,
    )

    # Config keys this method's algorithm reads at runtime but does NOT model as a
    # schema field, because they default at runtime from other state (e.g. scatter
    # search's ``init_size`` -> ``10*len(variables)``, simplex's
    # ``simplex_max_iterations`` -> ``max_iterations``) rather than from a fixed
    # literal -- the schema docstrings explain each exclusion. They are nonetheless
    # *valid* keys for their fit_type, so ``owned_keys()`` alone would wrongly flag
    # them as unused; :meth:`valid_keys` unions them in. Each method schema overrides
    # this with its own set; they merge across the class hierarchy in
    # :meth:`runtime_keys` (#401, ADR-0014). Declared ``ClassVar`` so pydantic treats
    # it as a plain class attribute, not a model field (subclasses may override with a
    # bare assignment -- pydantic keeps the ``ClassVar`` semantics).
    RUNTIME_KEYS: ClassVar[frozenset] = frozenset()

    @classmethod
    def owned_keys(cls):
        """The config-key names (aliases where defined) this model owns."""
        return frozenset(
            (f.alias or name) for name, f in cls.model_fields.items()
        )

    @classmethod
    def runtime_keys(cls):
        """The runtime-defaulted config keys this method reads (:data:`RUNTIME_KEYS`),
        merged across the class hierarchy so a leaf schema's set unions its bases'
        (e.g. ``BasicMCMCConfig`` adds ``reps_per_beta`` to the MCMC family's
        ``beta_range``). Reads each class's *own* ``__dict__`` entry so inheritance
        does not double-count."""
        return frozenset().union(
            *(klass.__dict__.get('RUNTIME_KEYS', frozenset()) for klass in cls.__mro__))

    @classmethod
    def valid_keys(cls):
        """Every config key this method legitimately reads: its owned schema fields
        plus its runtime-defaulted keys. The per-fit_type validity unit that
        ``Configuration.check_unused_keys`` checks a raw key against, replacing the
        hand-maintained ``alg_specific`` dict (#401, ADR-0014)."""
        return cls.owned_keys() | cls.runtime_keys()

    @classmethod
    def postprocess(cls, conf_dict, fit_type):
        """No-op preprocessing hook (ADR-0006). ``MCMCFamilyConfig`` overrides this
        with the beta ladder (``algorithms/samplers/base.py``); every other model
        inherits this no-op. Mutates and returns the raw config dict."""
        return conf_dict


class GlobalConfig(PyBNFConfigModel):
    """The global (run-level) configuration defaults, typed.

    Field order and grouping mirror the old ``Configuration.default_config()``
    so the two stay easy to diff. The per-method groups (PSO, DE, ... ) lift out
    into per-method schemas as Stage (b) migrates each method; what remains here
    is the truly run-level surface plus not-yet-migrated method blocks.
    """

    # --- edition (ADR-0031): the select-and-freeze conventions marker ---
    # An optional integer opting the .conf into a frozen set of modernized
    # conventions (``pybnf/edition.py``). ``None`` == absent == legacy (implicit
    # edition 1, byte-identical to historical behavior). Validated and resolved in
    # ``Configuration._check_edition``; the modern-syntax guard and the neg_bin
    # median-centering default key off it. Kept raw (None / int) in the effective
    # config -- the resolution to the legacy edition happens at each read site.
    edition: Optional[int] = None

    # --- global / run-level ---
    # job_type is the MODERN (edition >= 2) name for the run selector -- the key that
    # chooses across optimizers / samplers / the model checker (ADR-0028 addendum).
    # 'fit_type' was a misnomer (the registry's `family` spans more than fitting), so
    # the modern era renames it. This is a surface-only rename: Configuration normalizes
    # whichever key the edition allows into the internal STRUCTURAL_PASSTHROUGH
    # 'fit_type' slot (see _resolve_run_selector), so the registry lookup and every
    # downstream config['fit_type'] read are untouched. None == the key was not named
    # (legacy confs name the run with 'fit_type', which never reaches this field).
    job_type: Optional[str] = None
    # objfunc is the LEGACY (edition-1) objective key; the modern surface (ADR-0031)
    # is the three keys below. Under a modern edition (`edition >= 2`) naming `objfunc`
    # is an error; in the legacy edition it works as it always has. Its 'chi_sq'
    # default is only consulted on the legacy path (the modern surface has no implicit
    # default -- an objective must be named).
    objfunc: str = 'chi_sq'
    # The modern objective surface (ADR-0031), each gated to `edition >= 2`:
    #   * objective -- the named per-point catch-all: a legacy token that desugars to a
    #     noise model (sos / chi_sq / laplace / ...), or the bare `score` passthrough.
    #   * profile_objective -- a column-joint (shape-comparison) objective: kl or
    #     wasserstein.
    # The whole-fit per-point `noise_model = <family>, ...` line is the third key; it
    # rides the structural ('noise_model', None) tuple, not a typed field. None == the
    # key was not named (each defaults None so presence == user intent at the read site
    # in _load_obj_func, which enforces "exactly one objective key").
    objective: Optional[str] = None
    profile_objective: Optional[str] = None
    output_dir: str = 'pybnf_output'
    delete_old_files: int = 1
    num_to_output: int = 5000
    output_every: int = 20
    initialization: str = 'lh'
    initialization_distribution: Literal['prior', 'bounds'] = 'prior'
    refine: int = 0
    # Which local optimizer polishes the best fit when refine == 1 (#403). One of
    # the start-point optimizer fit_type codes -- 'sim' (Nelder-Mead Simplex,
    # default + backward-compatible), 'powell' (conjugate-direction), or 'cmaes'
    # (CMA-ES). The chosen refiner's whole method schema is pulled into a non-self
    # fit's effective config as a coherent group (the refiner seam, ADR-0013/0015);
    # validated against the registry in Configuration. Run-level (not method-owned)
    # because it selects across methods.
    refine_method: str = 'sim'
    bng_command: str = Field(default_factory=_default_bng_command)
    smoothing: int = 1
    # The end-of-fit stage that decides which parameter set a stochastic fit really found
    # (#659). A stochastic model gives a different objective value every time it is run, and
    # a fit picks its answer by taking the best value it ever saw, so the winner is often
    # just the parameter set that got a lucky simulation: the reported objective is too
    # good and the reported parameters are not the best ones found. So at the end of the
    # fit the top `best_fit_candidates` parameter sets are each run `best_fit_replicates`
    # more times, and the one with the best average objective value is reported.
    #
    # Both are ignored unless at least one model is stochastic. None == the key was not
    # named, which resolves at the read site (Algorithm._best_fit_confirmation_settings)
    # to 10 and 10 under edition >= 2 and to off under the legacy edition, whose contract
    # is that an unchanged conf keeps behaving exactly as it always has. Setting
    # best_fit_replicates to 0 turns the stage off; the cost is candidates x replicates
    # simulations (x smoothing, when smoothing is also on) after the search has ended.
    best_fit_candidates: Optional[int] = None
    best_fit_replicates: Optional[int] = None
    backup_every: int = 1
    # Also checkpoint the best fit's information criteria (#560): every backup that finds a
    # new best fit re-simulates it once and writes Results/information_criteria_backup.txt,
    # so a run that has not terminated -- or was killed -- is scoreable from its own
    # artifacts, rather than only after the terminal path writes information_criteria.txt.
    # Already a no-op for an objective that is not a proper likelihood. 0 = off, for a model
    # where one extra simulation per backup interval is too expensive.
    backup_information_criteria: int = 1
    time_course: Any = ()
    param_scan: Any = ()
    min_objective: float = float('-inf')
    bootstrap: int = 0
    bootstrap_max_obj: Optional[float] = None
    ind_var_rounding: int = 0
    local_objective_eval: int = 0
    constraint_scale: float = 1.0
    # Global override for the qualitative (BPSL .con/.prop) penalty family.
    # 'auto' (default) keeps each constraint's authored family -- weight -> hinge,
    # confidence/pmin/tolerance -> probit, `logit scale` -> logit. Any other value coerces every
    # constraint to that family, deriving a scale-matched parameter from whatever was authored
    # (Constraint.coerce_penalty_model), so one .prop set runs under all three losses without
    # re-authoring. A benchmarking convenience; the recommended user default is 'auto'.
    qualitative_loss: Literal['auto', 'hinge', 'probit', 'logit'] = 'auto'
    # Tie every qualitative (BPSL) constraint's scale (logit s / probit sigma) to a fittable free
    # parameter, so a fit estimates it jointly with the model parameters. The
    # two-token value `fit <param>` names an already-declared free parameter (positive; declare it
    # log-scaled). None (default) keeps the authored fixed scales. Applies to logit/probit
    # constraints only (the hinge has no scale to estimate).
    qualitative_scale: Any = None
    sbml_integrator: str = 'cvode'
    sbml_backend: str = 'roadrunner'
    bngl_backend: str = 'auto'
    sbml_ssa_strict: int = 1
    # CVODE tolerances for the bngsim SBML/Antimony backend (#546, ADR-0103). None =
    # unset: rtol takes bngsim's default (1e-8) and atol is DERIVED from the model's
    # median nonzero species value, which can only tighten it -- an order-one model
    # keeps 1e-8 exactly. Stating either pins it for every deterministic run of every
    # SBML/Antimony model in the fit. bngsim backend only; the BNGL path takes its
    # tolerances from the actions block, which is BioNetGen's own surface for them.
    #
    # sbml_atol also takes two non-numeric settings (#557), which is why it is typed
    # loosely here rather than as a float: `auto` lifts the derivation's only-ever-tighten
    # ceiling, so a model living far ABOVE one gets the looser tolerance its own scale
    # asks for; `tracking [decades]` adds lanl/bngsim#213's trajectory-following weights
    # on top. Their shape is owned by bngsim_sbml_model.parse_atol_setting and checked in
    # config.py, so a bad one is a pointed error at config load rather than a Pydantic
    # union report.
    sbml_rtol: Optional[float] = None
    sbml_atol: Any = None
    # What a gradient fit does when bngsim declines the analytic sensitivity RHS for a
    # model and CVODES' internal difference quotient carries every column instead
    # (#606, ADR-0121). The substitution is correctness-preserving and cost-multiplying
    # -- one extra RHS evaluation per column per step -- so the default says so and
    # proceeds:
    #   * 'warn'   (default) -- name the model, the cost, and bngsim's reason when it
    #              gave one, at job start, before the fit has spent anything.
    #   * 'error'  -- refuse instead, for a run nobody will be watching. Keys off the
    #              verdict (read off the codegen artifact), which is stable across a
    #              warm or cold codegen cache, so a fit refuses or does not refuse
    #              reproducibly.
    #   * 'ignore' -- skip the check entirely, including the one Simulator construction
    #              it costs per model.
    # bngsim backends only; a gradient fit is bngsim-only anyway (the backend gate).
    sensitivity_fallback: Literal['warn', 'error', 'ignore'] = 'warn'
    stochastic_seed: str = 'auto'
    parallel_count: Optional[int] = None
    save_best_data: int = 0
    # Opt-in (new-era only): also embed each time-indexed observable's experimental
    # data into the end-of-run Results/<model>_bestfit.bngl artifact as inline
    # tfun() reference functions (ADR-0054, was sidecar .tfun under ADR-0048), so
    # the model self-contains its comparison curves in one file. tfun is a bngsim
    # feature. A no-op in legacy (the artifact itself is edition >= 2 only) and when
    # unset.
    embed_best_fit_data: int = 0
    # Opt-in (new-era only): render the end-of-run Results/<model>_bestfit.bngl
    # artifact's data-derived time-course actions on a uniform fine grid of this
    # many output steps instead of the data's ragged sample_times, so running the
    # artifact yields a smooth plot curve (ADR-0054, #444). 0 = off (ragged grid,
    # as authored). Cross-engine; does not affect the fit (the artifact is a
    # post-fit re-render).
    smooth_plot_points: int = 0
    # Opt-in (MCMC fits only): at the end of a Bayesian sampler run, also write
    # Results/inference_data.nc -- an ArviZ InferenceData built from the saved
    # samples (pybnf.inference_data.from_pybnf, ADR-0055) -- so the posterior is
    # ready for the ArviZ/bayesplot/loo ecosystem with no extra user step. Needs
    # the optional `arviz` extra (pip install pybnf[arviz]). Refused when a run
    # starts on a job type that is not a sampler, or where a test write of the
    # file fails (Configuration.check_inference_data_output, #1130). 0 = off.
    # Edition-agnostic (the bridge reads samples.txt, which any sampler writes).
    output_inference_data: int = 0
    simulation_dir: Optional[str] = None
    parallelize_models: int = 1
    starting_params: Any = None
    random_seed: Optional[int] = None

    # --- differential evolution ---
    # Migrated to DEFamilyConfig / DifferentialEvolutionConfig / AsyncDEConfig in
    # algorithms/optimizers/differential_evolution.py (Stage b); under narrowing
    # (ADR-0013) present only in a de/ade fit's effective config.

    # --- particle swarm ---
    # Migrated to PSOConfig in algorithms/optimizers/particle_swarm.py (Stage b);
    # under narrowing (ADR-0013) present only in a pso fit's effective config.

    # --- scatter search ---
    # Migrated to ScatterSearchConfig in algorithms/optimizers/scatter_search.py
    # (Stage b); under narrowing (ADR-0013) present only in an ss fit's config.

    # --- MCMC samplers ---
    # Migrated to MCMCFamilyConfig in algorithms/samplers/base.py (Stage b); under
    # narrowing (ADR-0013) present only in each MCMC fit_type's own config.
    # neg_bin_r stays here: it is an objfunc/noise param (read when objfunc=neg_bin
    # regardless of fit_type), NOT MCMC-family knowledge.
    neg_bin_r: float = 24.0
    # noise_location is likewise an objfunc/noise param: the whole-fit default
    # interpretation of the model prediction -- 'mean' or 'median' -- for the global
    # objfunc's noise model (ADR-0024). None -> each family's own default (median for
    # the location-scale families). Per-observable ``noise_model ... location =``
    # fields override it. Validated + applied in Configuration._load_obj_func.
    noise_location: Optional[str] = None
    # Analytic noise profiling (ADR-0108, #562), likewise an objfunc/noise key. 1 removes every
    # estimated noise scale that IS a free parameter (a FreeParameterSigma) from the search and
    # replaces it, at every evaluation, with its closed-form MLE over the points that share it --
    # so the fit searches 1..k fewer dimensions, no draw is ranked by how wrong its sampled sigma
    # happens to be, and no sigma can run into a box bound. 0 (the default) is an exact no-op:
    # an estimated scale stays an ordinary searched free parameter. Refused, with the reason, for
    # an estimated scale with no closed form (a formula / prediction-formula / per-measurement
    # sigma, a Student-t df, a MEAN on a log scale) and for a Bayesian sampler (a profile is not
    # a marginal, so the posterior it would produce is not one). Resolved in
    # Configuration._apply_noise_profiling.
    noise_profiling: int = 0
    # Analytic linear-coefficient profiling (ADR-0132, #671): 1 solves every observation-layer
    # free parameter that enters an observable formula affinely (a scale, an offset, or the
    # coupled pair) out of the search in closed form at each evaluation. Resolved by
    # Configuration._apply_linear_profiling.
    linear_profiling: int = 0

    # --- simplex ---
    # Migrated to SimplexConfig in algorithms/optimizers/simplex.py (Stage b);
    # under narrowing (ADR-0013) present in a sim fit's config, or in any fit with
    # refine == 1 via the refine->simplex overlay (the _REFINER_SCHEMA seam).

    # --- failure / wall-time / normalization ---
    max_failed_simulations: int = 100
    wall_time_gen: int = 3600
    wall_time_sim: Optional[int] = None   # chosen when loading models
    # The fit's TOTAL wall-clock budget in seconds (#529, ADR-0093) -- the peer of the
    # two per-unit-of-work limits above, which bound one simulation and one network
    # generation but never the run. 0 (the default) = unbounded, byte-identical to
    # pre-#529. When set, the run loop stops launching work once the budget is spent
    # and runs the NORMAL end-of-fit path against the best point found so far, so a
    # budgeted result is scoreable exactly like a converged one; the stop reason is
    # logged, printed, and written to Results/stop_reason.txt. Cross-edition,
    # cross-fit_type (every fit that drives the shared run loop); see pybnf/budget.py.
    wall_time_fit: int = 0
    # The share of wall_time_fit held back from the search so the post-fit refine can
    # run (#564, ADR-0107). refine = 1 asks for a METHOD -- search globally, then polish
    # locally -- and a wall-clock-budgeted search has no reason to leave anything behind,
    # so without a reserve the polish essentially never runs. A fraction in [0, 1); 0
    # restores the pre-#564 first-come-first-served split (the search may spend the whole
    # budget and the refine is then skipped, loudly). Inert unless BOTH wall_time_fit and
    # refine = 1 are set, so it changes nothing for a run that names no budget.
    wall_time_refine_frac: float = 0.1
    normalization: Any = None
    # Model-scoped network-generation options for edition-2 synthesis (#473). When the
    # edition-2 surface strips the model's ``begin actions`` block, pybnf synthesizes a
    # bare ``generate_network({overwrite=>1})``; this free-form BNGL options fragment --
    # e.g. ``max_stoich=>{EGF=>4,EGFR=>4}`` -- is injected as the additional options so a
    # model whose reaction network is finite only under a stoichiometry / aggregation cap
    # can express that cap in the JOB config rather than re-introducing an actions block.
    # Consumed by pset.BNGLModel (both the BNG2.pl and bngsim ``.net`` paths read the
    # synthesized line); an explicit ``generate_network`` line in the model always wins.
    # None (default) preserves the bare line -- byte-identical to pre-#473 for any job
    # that does not set it.
    generate_network: Optional[str] = None

    # --- cluster ---
    cluster_type: Optional[str] = None
    scheduler_node: Optional[str] = None
    scheduler_file: Optional[str] = None
    worker_nodes: Any = None
    output_trajectory: Any = None
    output_noise_trajectory: Any = None

    # --- DREAM family ---
    # Migrated to MCMCFamilyConfig in algorithms/samplers/base.py (Stage b); under
    # narrowing (ADR-0013) present only in a dream/p_dream fit's own config.


# The config keys the global schema is the source of truth for. Used by
# Configuration to split a raw config dict into global keys vs the selected
# method's keys vs pass-through extras (tuple free-parameter keys, model-path
# keys, required user keys, not-yet-migrated method keys, ...). Method-owned keys
# (e.g. PSO's) are NOT in this set; they live on the per-method schema.
SCHEMA_KEYS = GlobalConfig.owned_keys()


def _registered_schemas():
    """The distinct, non-None per-method schemas in the fit_type registry,
    deduplicated by identity (several codes may share one schema)."""
    seen = []
    for entry in FIT_TYPE_REGISTRY.values():
        schema = entry.schema
        if schema is not None and schema not in seen:
            seen.append(schema)
    return seen


def default_union():
    """The fully-defaulted config as a plain dict: the global defaults unioned
    with every registered method schema's defaults (ADR-0006).

    Historically the ``_build_config`` baseline (every fit_type saw every method's
    defaults); ADR-0013 narrowing removed it from that role, so this is now only
    the "every possible default" view behind the ``default_config()`` compat shim,
    not any fit's effective config. Requires the algorithm leaves to be imported
    so the registry is populated (``config.py`` does a side-effect ``from . import
    algorithms``); with an empty registry it degrades to the global defaults alone.
    """
    eff = GlobalConfig().model_dump(by_alias=True)
    for schema in _registered_schemas():
        eff.update(schema().model_dump(by_alias=True))
    return eff


def default_config_dict():
    """The fully-defaulted config as a plain dict (replaces the old hand-rolled
    ``default_config()`` literal; single source of truth). Returns the full union
    of global + per-method defaults so callers reading method keys off it keep
    working."""
    return default_union()


def build_effective_global(schema_subset):
    """Validate/coerce/default the global portion of a raw config and return it
    as a plain dict (keys by alias). ``schema_subset`` must contain only keys in
    :data:`SCHEMA_KEYS`. Raises ``pydantic.ValidationError`` on invalid input;
    the caller (``config.py``) translates that to ``PybnfError``.
    """
    return build_effective_method(GlobalConfig, schema_subset)


def build_effective_method(schema, schema_subset):
    """Validate/coerce/default the portion of a raw config owned by a per-method
    ``schema`` (a :class:`PyBNFConfigModel` subclass) and return it as a plain
    dict (keys by alias). ``schema_subset`` must contain only keys in
    ``schema.owned_keys()``. Raises ``pydantic.ValidationError`` on invalid
    input; the caller translates it to ``PybnfError``.
    """
    return schema(**schema_subset).model_dump(by_alias=True)
