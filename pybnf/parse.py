"""Grammar and methods for parsing the configuration file"""


from .printing import PybnfError, print1
from .priors import var_keyword_grammar
from .config import Configuration

from string import punctuation

import logging
import pyparsing as pp
import re


logger = logging.getLogger(__name__)

# What ``sbml_atol``'s numeric form looks like, so ploop can tell it from a MODE token
# (#557) without a try/except around ``float`` that would also swallow ``inf``/``nan``.
_NUMERIC_VALUE = re.compile(r'[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?')


_one_of = pp.one_of if hasattr(pp, 'one_of') else pp.oneOf
_DelimitedList = pp.DelimitedList if hasattr(pp, 'DelimitedList') else pp.delimitedList


def _parse_all(parser, text):
    if hasattr(parser, 'parse_string'):
        return parser.parse_string(text, parse_all=True)
    return parser.parseString(text, parseAll=True)


numkeys_int = ['verbosity', 'parallel_count', 'delete_old_files', 'population_size',
               'smoothing', 'max_iterations',
               'num_to_output', 'output_every', 'islands', 'migrate_every', 'num_to_migrate', 'init_size',
               'local_min_limit', 'reserve_size', 'burn_in', 'sample_every', 'output_hist_every',
               'hist_bins', 'refine', 'simplex_max_iterations', 'wall_time_sim', 'wall_time_gen',
               # The fit's total wall-clock budget in seconds (#529): 0 = unbounded.
               'wall_time_fit', 'verbosity',
               'exchange_every', 'backup_every', 'backup_information_criteria',
               'bootstrap', 'crossover_number', 'ind_var_rounding',
               # Profile every estimated free-parameter noise scale out analytically instead
               # of searching it (#562, ADR-0108): 0 = off.
               'noise_profiling', 'linear_profiling',
               'local_objective_eval', 'reps_per_beta', 'save_best_data', 'embed_best_fit_data',
               'smooth_plot_points', 'output_inference_data',
               'parallelize_models', 'adaptive', 'continue_run',
               'delta', 'archive_size', 'archive_thin_rate', 'precondition_adapt',
               'adaptive_step_size', 'powell_max_iterations',
               'max_failed_simulations', 'random_seed', 'sbml_ssa_strict', 'diagnostics_every', 'edition',
               # HMC (job_type = hmc, ADR-0059): per-chain warmup/draw counts.
               'num_warmup', 'num_samples',
               # Liu–West filter (job_type = lwf).
               'lwf_particles', 'lwf_forecast_intervals', 'lwf_independent_runs', 'lwf_continue',
               # profile likelihood (job_type = profile_likelihood, #446/#466): the polish
               # budget, the per-direction grid-point cap, the per-point re-opt cap, and the
               # cross-parameter parallel-track cap (#467).
               'profile_likelihood_max_iterations', 'profile_likelihood_max_points',
               'profile_likelihood_reopt_max_iterations', 'profile_likelihood_max_parallel',
               # Whether a profile-likelihood run ends by recommending the measurements to
               # make next (job_type = design's report, #574): 0 = off.
               'profile_likelihood_design',
               # optimal experimental design (job_type = design, #574): how many
               # measurements to recommend, and how many extra times to simulate for it to
               # choose from (0 = only the times already measured).
               'design_points', 'design_grid',
               # gradient optimizers (job_type = trf / lbfgs / gntr, #386/#481): the
               # int-valued tunables -- L-BFGS-B's curvature-history depth and the three
               # cycle budgets (runtime-guarded RUNTIME_KEYS, defaulting to max_iterations).
               'lbfgs_history', 'trf_max_iterations', 'lbfgs_max_iterations',
               'gntr_max_iterations',
               # multiple shooting (job_type = ms, #563/ADR-0110): the finest rung of the
               # coarsening ladder and the factor between rungs, the per-outer-iteration
               # inner-solve cap, and the outer-iteration budget per rung (a runtime-guarded
               # RUNTIME_KEY, defaulting to max_iterations).
               # ms_parallel_segments is how many of a point's segments are integrated at
               # once, on warm engine+simulator lanes (1 = serially on the master).
               'ms_segments', 'ms_coarsening', 'ms_inner_iterations', 'ms_max_iterations',
               'ms_parallel_segments',
               # DREAM multi-try count (ADR-0067 Stage 2, #357): candidate proposals
               # per chain per generation (n_try = 1 is the classic single-try engine).
               'n_try',
               # CMA-ES restart (job_type = cmaes, #498/ADR-0070): the maximum number
               # of IPOP / BIPOP restarts (0 = a single run), and the optional
               # per-run generation cap (#507/ADR-0085).
               'cmaes_restarts', 'cmaes_run_maxgen',
               # CMA-ES uncertainty handling on a stochastic model (#661/ADR-0135): the
               # switch, and the cap on simulations per candidate it may grow to.
               'cmaes_noise_handling', 'cmaes_noise_max_evals',
               # Scatter search's noise-aware reference set (#660 step 3 / ADR-0136).
               'ss_noise_handling', 'ss_noise_max_draws', 'ss_fill_idle',
               # How the deferral it costs is paid for (#696 / ADR-0145): the leading side
               # of an open contest taking the slot, and a cap on a round's re-draws.
               'ss_noise_optimistic', 'ss_noise_redraw_budget',
               # The diverse half of the first reference set chosen by distance (#660
               # step 2 / ADR-0137); unset follows the edition.
               'ss_diverse_by_distance',
               # The improvement method (#660 step 1 / ADR-0138): the switch (unset follows
               # the edition), its cadence, its budget and its concurrency.
               'ss_local_search', 'ss_local_every', 'ss_local_max_iterations',
               'ss_local_max_running',
               # General multi-start for the metaheuristics (de / ss / pso / ade, #498/
               # ADR-0071): the number of independent starts, keeping the global best
               # (1 = a single run).
               'n_starts',
               # Differential evolution's learned mutation settings (job_type = de / ade,
               # #667/ADR-0142): the switch (0 = off, the configured pair is used as
               # written) and how many generations of successes the history remembers.
               'de_adapt_mutation', 'de_adapt_memory',
               # Differential evolution's copy guarantee (job_type = de / ade, #698/
               # ADR-0143): a candidate always mutates a parameter its donors move, so it is
               # never an exact copy of its base; unset follows the edition.
               'de_force_mutation',
               # Crossing the mutant with the member the candidate will replace rather than
               # with its base (job_type = de / ade, #700/ADR-0144); off by default.
               'de_cross_with_target',
               # The end-of-fit stage that confirms which parameter set a stochastic fit
               # really found (#659): how many of the top parameter sets to run again, and
               # how many times to run each of them.
               'best_fit_candidates', 'best_fit_replicates']
numkeys_float = ['min_objective', 'cognitive', 'social', 'particle_weight',
                 'particle_weight_final', 'adaptive_n_max', 'adaptive_n_stop', 'adaptive_abs_tol', 'adaptive_rel_tol',
                 'mutation_rate', 'mutation_factor', 'stop_tolerance',
                 # Differential Evolution (job_type = de / ade, #561/ADR-0115): the
                 # convergence tolerance as an absolute range in objective units
                 # (unset it follows stop_tolerance).
                 'de_tolfun',
                 'step_size', 'simplex_step', 'simplex_log_step',
                 'simplex_reflection', 'simplex_expansion', 'simplex_contraction', 'simplex_shrink', 'cooling',
                 'beta_max', 'bootstrap_max_obj', 'simplex_stop_tol', 'v_stop', 'gamma_prob', 'zeta', 'lambda',
                 'constraint_scale', 'neg_bin_r', 'stablizingCov',
                 'rhat_threshold', 'snooker_prob', 'kalman_burnin_frac',
                 # The share of wall_time_fit reserved for the refine phase (#564).
                 'wall_time_refine_frac',
                 'powell_step', 'powell_line_tol', 'powell_stop_tol',
                 'cmaes_sigma0', 'cmaes_stop_tol',
                 # CMA-ES restart battery (job_type = cmaes, #550/ADR-0106): the TolFun
                 # best-objective stagnation tolerance, a range in objective units
                 # (unset it follows cmaes_stop_tol).
                 'cmaes_tolfun',
                 # CMA-ES restart (job_type = cmaes, #498/ADR-0070): the IPOP / BIPOP
                 # geometric population-growth factor per restart (2.0 = doubling).
                 'cmaes_ipop_factor',
                 # gradient optimizers (job_type = trf / lbfgs / gntr, #386/#481): the
                 # float-valued tunables -- the trust-region-reflective / L-BFGS-B / EFIM
                 # optimality + step tolerances, L-BFGS-B's Armijo constant / backtrack
                 # factor, and GNTR's relative Levenberg ridge on the Fisher Hessian.
                 'trf_grad_tol', 'trf_step_tol', 'lbfgs_grad_tol', 'lbfgs_step_tol',
                 'lbfgs_c1', 'lbfgs_backtrack',
                 'gntr_grad_tol', 'gntr_step_tol', 'gntr_ridge',
                 # multiple shooting (job_type = ms, #563/ADR-0110): the augmented-Lagrangian
                 # penalty schedule (rho_0, gamma, the ceiling), the KKT feasibility +
                 # optimality tolerances the outer loop stops on, and the half-width in
                 # decades of an auxiliary segment-start state's box.
                 'ms_penalty', 'ms_penalty_growth', 'ms_max_penalty',
                 'ms_feasibility_tol', 'ms_optimality_tol', 'ms_final_grad_tol', 'ms_aux_decades',
                 # HMC (job_type = hmc, ADR-0059): NUTS dual-averaging target acceptance.
                 'target_accept',
                 # profile likelihood (job_type = profile_likelihood, #446/#466): confidence
                 # level, the adaptive log10-space grid step + its bounds and Delta chi2
                 # target, and the re-optimization tolerances.
                 'profile_likelihood_confidence', 'profile_likelihood_step',
                 'profile_likelihood_min_step', 'profile_likelihood_max_step',
                 'profile_likelihood_dchi2_target', 'profile_likelihood_grad_tol',
                 'profile_likelihood_step_tol',
                 # optimal experimental design (job_type = design, #574): the confidence
                 # level the report's predicted intervals are quoted at, and how far past the
                 # last measurement a recommendation may reach.
                 'design_confidence', 'design_t_end',
                 # Liu–West filter (job_type = lwf).
                 'lwf_jitter', 'lwf_resample_threshold',
                 # CVODE tolerances for the bngsim SBML/Antimony backend (#546). Unset
                 # leaves rtol at the backend default and DERIVES atol from the model's
                 # own state scale; stating either pins it.
                 'sbml_rtol', 'sbml_atol']
multnumkeys = ['credible_intervals', 'beta', 'beta_range', 'starting_params', 'calculate_covari',
               # multiple shooting (job_type = ms, #563): explicit knot times for the
               # finest rung, in the experiments' own independent-variable units. Supplying
               # them fixes the finest segment count at len(ms_knots) + 1, so it replaces
               # ms_segments rather than accompanying it.
               'ms_knots']
# The prior-family var keywords are derived from the registry (ADR-0010): each
# family yields {base}_var (linear) + log{base}_var (log10). Bounded-support
# families (b_var_def_keys) take the optional b/u flag in the grammar and have
# their bound read in ploop; unbounded ones (var_def_keys) don't. var/logvar are
# the no-prior Simplex start-point keywords (one or two numbers, no family).
b_var_def_keys, var_def_keys, one_param_var_keys = var_keyword_grammar()
# The two-number keywords are every var keyword except the one-parameter families.
two_param_var_keys = [k for k in var_def_keys + b_var_def_keys
                      if k not in one_param_var_keys]
var_def_keys_1or2nums = ['var', 'logvar']
strkeylist = ['bng_command', 'output_dir', 'fit_type', 'job_type', 'objfunc', 'objective',
              'profile_objective', 'initialization',
              'initialization_distribution',
              'cluster_type', 'scheduler_node', 'scheduler_file', 'de_strategy', 'sbml_integrator',
              'sbml_backend', 'bngl_backend', 'stochastic_seed', 'simulation_dir',
              'outlier_method', 'proposal', 'refine_method', 'noise_location',
              # CMA-ES restart schedule (job_type = cmaes, #498/ADR-0070): ipop | bipop.
              'cmaes_restart_strategy',
              # multiple shooting (job_type = ms, #563): where the knots go --
              # equal_time | equal_observations. Explicit knots come from ms_knots.
              'ms_knot_placement',
              # Global qualitative (BPSL) penalty-family override:
              # auto | hinge | probit | logit.
              'qualitative_loss',
              # What a gradient fit does when bngsim declines a model's analytic
              # sensitivity RHS (#606, ADR-0121): warn | error | ignore.
              'sensitivity_fallback',
              # optimal experimental design (#574): what makes one design better than
              # another -- a (average parameter variance) | d (confidence region volume) |
              # e (worst-determined direction).
              'design_criterion',
              # Liu–West filter (job_type = lwf).
              'lwf_bounds', 'lwf_state_file']
multstrkeys = ['worker_nodes', 'postprocess', 'output_trajectory', 'output_noise_trajectory',
               # profile likelihood (#446/#466): the subset of free parameters to profile
               # (a list of parameter ids; absent -> profile every free parameter).
               'profile_likelihood_params',
               # optimal experimental design (#574): the free parameters a design is aimed
               # at, and the observables it may recommend measuring (absent -> all of them).
               'design_target', 'design_observables',
               # qualitative scale as a fittable parameter: the two-token
               # value `fit <param>` ties every qualitative constraint's scale to a free parameter.
               'qualitative_scale']
dictkeys = ['time_course', 'param_scan']
punctuation_safe = re.sub('[:,]', '', punctuation)
# The characters a single item of a multi-string value may not contain: ``,`` separates
# items and ``#`` opens a comment, so neither belongs to a name (#751).
punctuation_listitem = re.sub('[,#]', '', punctuation)


def parse(s):
    equals = pp.Suppress('=')
    colon = pp.Suppress(':')
    comment = pp.Suppress(pp.Optional(pp.Literal('#') - pp.ZeroOrMore(pp.Word(pp.printables))))
    # set up multiple grammars

    # single str value
    strkeys = _one_of(' '.join(strkeylist), caseless=True)
    string = pp.Word(pp.alphanums + punctuation)
    strgram = strkeys - equals - string - comment

    # single num value
    numkeys = _one_of(' '.join(numkeys_int + numkeys_float), caseless=True)
    point = pp.Literal(".")
    e = pp.CaselessLiteral("E")
    # An optionally-signed infinity (an open truncation side, ADR-0047 -- 'inf' / '-inf')
    # or a real number. inf is tried first so '-inf' matches it whole rather than the
    # real-number branch consuming the lone sign.
    inf_num = pp.Combine(pp.Optional(pp.Word("+-", exact=1)) + pp.CaselessLiteral("inf"))
    real_num = pp.Combine(pp.Word("+-" + pp.nums, pp.nums) +
                         pp.Optional(point + pp.Optional(pp.Word(pp.nums))) +
                         pp.Optional(e + pp.Word("+-" + pp.nums, pp.nums)))
    num = inf_num | real_num
    numgram = numkeys - equals - num - comment

    # variable definition grammar, split by the family's parameter count so the arity is
    # enforced at parse time (a clean error, not a downstream TypeError). The two-number
    # families (location/scale: mean/sd, location/b, shape/scale; and the bounded box) take
    # ``<p> <num> <num>`` plus the optional reflecting-bounds b/u flag a bounded family
    # carries; the one-parameter unbounded families (exponential scale, chisquare dof,
    # rayleigh scale -- ADR-0010/#417) take a single ``<p> <num>``.
    bng_parameter = pp.Word(pp.alphas, pp.alphanums + "_")
    two_param_keys = _one_of(' '.join(two_param_var_keys), caseless=True)
    two_param_nums = bng_parameter - num - num - pp.Optional(pp.Word("ubBU"))
    one_param_keys = _one_of(' '.join(one_param_var_keys), caseless=True)
    one_param_nums = bng_parameter - num
    strnumgram = ((two_param_keys - equals - two_param_nums)
                  | (one_param_keys - equals - one_param_nums)) - comment

    # multiple string value grammar. Items are separated by whitespace, by commas, or by
    # both, and a trailing comment is a comment rather than an item (#751).
    #
    # The generic ``string`` accepts every punctuation character, so it used to swallow both
    # separators into the value: ``a, b, c`` tokenized as ``a,`` ``b,`` ``c``, ``a,b,c`` as a
    # single item, and ``a b # note`` as five. Each consumer then had a name that does not
    # exist -- and the diagnostic printed the name with its comma still attached, so the user
    # was told that ``k1,`` is not a declared parameter and advised to list parameter ids,
    # which is what they had done. ``output_trajectory`` / ``output_noise_trajectory``, whose
    # documented examples are comma-separated, were the two keys that worked, via a
    # ``replace(',', '')`` in the sampler that fixed ``a, b`` and silently glued ``a,b`` into
    # one name ``ab``; that hand-strip is gone now that the separator is handled here.
    multstr_item = pp.Word(pp.alphanums + punctuation_listitem)
    multstrkey = _one_of(' '.join(multstrkeys), caseless=True)
    multstrgram = multstrkey - equals - pp.OneOrMore(multstr_item | pp.Suppress(',')) - comment

    # var and logvar alt grammar (only one number given)
    varkeys = _one_of(' '.join(var_def_keys_1or2nums), caseless=True)
    vargram = varkeys - equals - bng_parameter - num - pp.Optional(num) - comment

    # multiple num value
    multnumkey = _one_of(' '.join(multnumkeys), caseless=True)
    multnumgram = multnumkey - equals - pp.OneOrMore(num) - comment

    # the bngsim SBML absolute tolerance's non-numeric settings (#557):
    #   sbml_atol = auto                 -- trust the derivation in BOTH directions
    #   sbml_atol = tracking [<decades>] -- auto's vector as a ceiling, followed down the
    #                                       trajectory (lanl/bngsim#213)
    # ``sbml_atol`` stays in ``numkeys_float`` for the pinned-number form, so this has to be
    # tried BEFORE ``numgram`` -- which error-stops (``-``) right after its ``=`` and so
    # cannot backtrack out of a non-numeric value. Built with ``+`` up to the mode token for
    # the mirror-image reason: a numeric value fails here and must fall through to
    # ``numgram``. Once a mode has matched, the rest error-stops, so ``tracking 1 2`` reports
    # a bad depth rather than reading as an unknown key.
    sbml_atol_key = pp.CaselessLiteral('sbml_atol')
    sbml_atol_mode = _one_of('auto tracking', caseless=True)
    sbml_atol_gram = sbml_atol_key + equals + sbml_atol_mode - pp.Optional(num) - comment

    # model-data mapping grammar
    mdmkey = pp.CaselessLiteral("model")
    nonetoken = pp.Suppress(pp.CaselessLiteral("none"))
    # The shared file tokens. Every ``model``, ``mutant``, ``data``, ``condition: model:`` and
    # ``experiment: model:/data:/measurement_params:`` line runs through one of these three, so
    # they are the widest-blast-radius tokens in the grammar and are deliberately permissive:
    # unanchored (a path may start with anything -- ``../``, ``~``, a drive letter) and lazy (so
    # a comma list stops at the first extension rather than swallowing the whole line).
    #
    # The one thing they are NOT permissive about is ``#`` (#599, ADR-0120). Being unanchored,
    # a ``.*?`` would start mid-line and run across spaces and a ``#`` to reach the next
    # extension it could find, so a stray trailing comma followed by a COMMENT became a second
    # file: ``model: a.xml, # note about b.xml`` declared a model named
    # ``# note about b.xml``, and ``model = a.xml : d.exp, # note about e.exp`` invented an exp
    # file the same way. ``[^#\n]`` is the fix and it is the only narrowing -- a comment is
    # never part of a filename, in this format or any other, because ``#`` is what ENDS the
    # part of the line a filename could live in. The cost is that a filename containing a
    # literal ``#`` is no longer expressible; nothing in the corpus or the tutorial suite has
    # one, and a conf file that supports ``#`` comments could not round-trip such a name
    # anyway. It lands on all three tokens at once so the two spellings of a model-data
    # mapping (``model:`` and ``model = ... : ...``) can never disagree about which files
    # exist. ``[^#\n]`` rather than ``[^#]`` keeps the historical no-crossing-a-newline
    # behaviour of ``.`` explicit now that the class is spelled out.
    model_file = pp.Regex(r"[^#\n]*?\.(bngl|xml|ant|target)")
    exp_file = pp.Regex(r"[^#\n]*?\.(exp|con|prop)")
    # A per-measurement binding-table sidecar (ADR-0045): a .tsv referenced by an
    # experiment's ``measurement_params:`` field, carrying a row-varying placeholder's
    # per-row token (an estimated id that cannot ride a float .exp column).
    param_file = pp.Regex(r"[^#\n]*?\.tsv")
    mdmgram = mdmkey - equals - model_file - colon - (_DelimitedList(exp_file) ^ nonetoken) - comment

    # new-era model declaration grammar (ADR-0028):
    #   model: <file>[, <file>...]
    # A pure model *declaration* -- data never binds here (it is introduced only by an
    # experiment's `data:` sub-field). Repeatable/accumulating across lines; modelId =
    # filename stem (uniqueness enforced when models load). It shares the ``model``
    # keyword with the legacy ``model = file : exp`` form, so it is tried first and
    # ``mdmkey + colon`` (a non-error-stop ``+``) lets a legacy ``model =`` line
    # backtrack cleanly to ``mdmgram``; once the colon commits, the file list is
    # error-stopped (``-``). A parse action tags it ``model_decl`` so ploop can route
    # the colon form -- whose tokens are otherwise shaped like ``mdmgram``'s -- to the
    # declaration handler. Edition-gated (>= 2) in config.py.
    #
    # The declaration also carries this model's own CVODE tolerances (#586, ADR-0116):
    #   model: <file>[, atol: <num>|auto|tracking [<decades>]][, rtol: <num>]
    #                [, species_atol: <species> <num>[, <species> <num>...]]
    # ``sbml_atol``/``sbml_rtol`` are one global key each, applying to every SBML/Antimony
    # model in the fit, which is why neither could ever take a per-species vector: a
    # positional one has no ordering a conf author can see, and a species-keyed one has no
    # reading across models that do not share species names. Scoping the statement to one
    # declared model file answers both -- the names are checked against that model's own
    # species list, and two models cannot collide. Each field is the usual labeled
    # ``pp.Group(pp.Suppress(',') + <label> + colon + <value>)`` of the ``experiment:`` /
    # ``condition:`` family, combined with ``pp.Each`` so they may appear in any order, and
    # every one of them is optional. ``atol:`` takes exactly what ``sbml_atol`` takes (the
    # mode alternative first, for parse_atol_setting's reason); ``species_atol:`` takes
    # ``<name> <value>`` pairs, whose delimited list ends cleanly at the next labeled field
    # because ``rtol: 1e-9`` fails the ``<name> <num>`` shape and backtracks out.
    # A comma list of files is still legal and a field still ends it -- a ``model:`` line
    # that carries fields must declare exactly ONE model, which ploop enforces with a
    # pointed message rather than the grammar with a parse failure.
    md_species = pp.Word(pp.alphas + '_', pp.alphanums + '_')
    md_atol_value = (sbml_atol_mode + pp.Optional(num)) | num
    md_atol_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('atol') + colon - md_atol_value)
    md_rtol_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('rtol') + colon - num)
    md_species_atol_field = pp.Group(
        pp.Suppress(',') + pp.CaselessLiteral('species_atol') + colon
        - _DelimitedList(pp.Group(md_species + num)))
    md_tolerance_fields = (pp.Optional(md_atol_field) & pp.Optional(md_rtol_field)
                           & pp.Optional(md_species_atol_field))
    # The declaration's file token is the shared ``model_file`` regex behind a guard, and the
    # guard exists because that regex is still UNANCHORED and lazy: it will start mid-line and
    # run across commas, colons and spaces to reach the next extension it can find. (It no
    # longer runs across ``#`` -- see the token above -- so the comment half of what this
    # guard was built for in #586 is now closed at the token as well; the guard is what
    # covers the rest of the line.) Harmless while a ``model:`` line was
    # files-and-nothing-else, and not harmless once a comma can be followed by something that
    # is not a file. Without it, ``model: a.xml, atol: 1e-4, b.xml`` hands ``_DelimitedList``
    # the comma and lets the regex swallow the field as part of a second "model file" named
    # ``atol: 1e-4, b.xml``, walking straight past the one-model rule the field list is
    # supposed to obey.
    #
    # A tolerance field label is never a filename, so the file list ends where the fields
    # begin. The lookahead needs the label AND its colon, so a model genuinely named
    # ``rtol.xml`` still parses. A file written *after* a field is then a plain parse error
    # carrying the ``model`` format hint, which is where the line's legal shape is spelled
    # out.
    md_field_label = _one_of('atol rtol species_atol', caseless=True)
    model_decl_file = ~(md_field_label + pp.Literal(':')) + model_file
    model_decl_gram = (mdmkey + colon - _DelimitedList(model_decl_file)
                       + md_tolerance_fields - comment)
    model_decl_gram.set_parse_action(lambda t: ['model_decl'] + list(t)[1:])

    # normalization mapping grammar
    normkey = pp.CaselessLiteral("normalization")
    anything = pp.Word(pp.alphanums+punctuation+' ')
    normgram = normkey - equals - anything  # The set of legal grammars for normalization is too complicated,
    # Will handle with separate code.

    # new-era per-observable normalization grammar (ADR-0053, #444; chains ADR-0066, #479):
    #   normalization <obs> = <chain>           -- per-observable (every experiment)
    #   normalization <exp>.<obs> = <chain>      -- per-(experiment, observable) override
    # where <chain> is a comma-separated, ordered list of transforms, each a bare token
    # (``peak``) or a token with a numeric argument (``floor 0.03``); e.g.
    # ``floor 0.03, scale``.
    # Normalization is a per-observable *prediction* transform -- a sibling of the
    # per-observable noise_model / cumulative surface (ADR-0021/0051) -- so the new era
    # keys it by observable (and optionally an experiment), never a filename. The bare
    # token before the ``=`` is what distinguishes this from the legacy / whole-fit
    # ``normalization = <chain>[: <files>]`` form, so it is tried first and the recoverable
    # ``normkey + norm_target`` backtracks cleanly to ``normgram`` when no token precedes
    # the ``=`` (the whole-fit / legacy forms). The ``.`` in norm_target carries the
    # optional ``<experiment>.`` qualifier. The chain string is kept permissive here (the
    # transform names/args are parsed + validated in ``parse_normalization_chain`` /
    # config.py) so a typo gives a clear "Invalid normalization type" rather than a parse
    # failure. Tagged ``normalization_obs`` so ploop routes it; edition-gated (>= 2) in
    # config.py.
    norm_target = pp.Word(pp.alphas, pp.alphanums + '_.')
    norm_chain_rhs = pp.Regex(r'[^#\n]+')
    norm_modern_gram = normkey + norm_target - equals - norm_chain_rhs - comment
    norm_modern_gram.set_parse_action(lambda t: ['normalization_obs'] + list(t)[1:])

    # Grammar for dictionary-like specification of simulation actions
    # We are intentionally over-permissive here, because the Action class will be able to give more helpful error
    # messages than a failed parse.
    dict_entry = pp.Word(pp.alphas) - colon - pp.Word(pp.alphanums + punctuation_safe)
    dict_key = _one_of(' '.join(dictkeys), caseless=True)
    dictgram = dict_key - equals - _DelimitedList(dict_entry) - comment

    # native noise model grammar (ADR-0021, ADR-0031):
    #   noise_model [<obs>] = <family>, <param> = <verb> [<arg>][, <param> = <verb> [<arg>]]...
    # e.g. ``noise_model obs2 = laplace, scale = fit b_obs2__FREE`` (per-observable) or
    # ``noise_model = gaussian, sigma = fix_at 1`` (the whole-fit default, no
    # observable). The verbs map to the SigmaSource kinds (fit -> free parameter,
    # read_exp_file -> data column, fix_at -> constant, relative -> constant-CV,
    # column_mean -> the column's mean); the arg is permissive (a __FREE name, a column
    # suffix like _SD, a number) and is interpreted in objective.py. ``relative`` takes
    # an optional CV and ``column_mean`` takes none, so the source arg is optional.
    noise_model_key = pp.CaselessLiteral('noise_model')
    nm_token = pp.Word(pp.alphas, pp.alphanums + '_')   # observable / family / param name
    nm_verb = _one_of('fit read_exp_file fix_at relative column_mean', caseless=True)
    nm_arg = pp.Word(pp.alphanums + '_+-.')
    # An optional ``location = mean|median`` field (the prediction's interpretation,
    # ADR-0024) rides alongside the ``<param> = <source>`` fields. MatchFirst tries
    # the ``location`` literal first, so a real noise-parameter name falls through to
    # a source field (and an invalid ``location = <x>`` errors rather than silently
    # parsing as a source, since the literal has committed).
    nm_location_field = pp.Group(pp.CaselessLiteral('location') - equals - _one_of('mean median', caseless=True))
    # The ``formula`` source (ADR-0044): an expression sigma over free parameters, e.g.
    # ``sigma = formula 0.1 + 0.05*scaling``. Its arg is the rest of the field (a PEtab
    # math expression: operators / parens / whitespace), captured up to the next comma or
    # comment so the comma-delimited field grammar is untouched (a noiseFormula carries no
    # comma). Uses ``+`` (not ``-``) so a non-``formula`` field backtracks to nm_source_field.
    nm_formula_arg = pp.Regex(r'[^,#\n]+').set_parse_action(lambda t: t[0].strip())
    nm_formula_field = pp.Group(nm_token + equals + pp.CaselessLiteral('formula') + nm_formula_arg)
    # The ``prediction_formula`` source (ADR-0075): a σ that depends on the *simulated
    # prediction*, e.g. a combined error model ``sigma = prediction_formula sd_abs + sd_rel*y``
    # (the σ scales with the model output ``y`` plus estimated coefficients). Same
    # rest-of-field arg as ``formula``; a distinct literal so ``formula`` never shadows it
    # (neither string is a prefix of the other at the post-``=`` position).
    nm_prediction_formula_field = pp.Group(
        nm_token + equals + pp.CaselessLiteral('prediction_formula') + nm_formula_arg)
    nm_source_field = pp.Group(nm_token - equals - nm_verb - pp.Optional(nm_arg))
    # An optional bare ``cumulative`` flag field (ADR-0051, #418): declares the column's
    # prediction a cumulative count, differenced to its per-interval increment before scoring.
    # A *prediction* transform, orthogonal to the noise family/source -- it rides the
    # per-observable noise_model line for ergonomics, but ploop stores it under its own
    # ('cumulative', observable) structural key. A bare literal (no ``=``), matched first so it
    # never shadows a ``<param> = <source>`` field.
    nm_cumulative_field = pp.Group(pp.CaselessLiteral('cumulative'))
    # A measurement-time-uncertainty clause (ADR-0112, #587): the prior-shape literal
    # ``time_error = <family>`` and its scale source ``sigma_t = <verb> [<arg>]``. Orthogonal
    # to the noise family/source (it marginalizes the latent sampling time out of the
    # likelihood, not a per-point scale), so ploop stores it under its own
    # ('time_error', observable) key -- the cumulative pattern -- rather than folding it into
    # the (family, fields, location) tuple. Matched before nm_source_field so ``sigma_t = fit
    # st__FREE`` is the time clause, not a generic noise-source field named "sigma_t"; the
    # verb set is the shared nm_verb (build_time_error_spec rejects all but fit/fix_at).
    nm_time_error_field = pp.Group(
        pp.CaselessLiteral('time_error') - equals - _one_of('truncated_normal uniform', caseless=True))
    nm_sigma_t_field = pp.Group(pp.CaselessLiteral('sigma_t') - equals - nm_verb - pp.Optional(nm_arg))
    nm_field = (nm_cumulative_field | nm_time_error_field | nm_sigma_t_field | nm_location_field
                | nm_prediction_formula_field | nm_formula_field | nm_source_field)
    # The observable is optional: present -> a per-observable override; absent
    # (``noise_model = <family>``) -> the whole-fit default (ADR-0031). pyparsing
    # distinguishes them by whether a bare token precedes the ``=``.
    noise_model_gram = noise_model_key - pp.Optional(nm_token) - equals - nm_token - pp.Suppress(',') - \
        _DelimitedList(nm_field) - comment

    # native named-analytical-target grammar (ADR-0059 item 6):
    #   objective = <target>[, <const> = <number>]...
    # e.g. ``objective = banana, a = 1, b = 100``. The target is a built-in closed-form
    # objective whose scalar constants ride the objective line -- the noise_model field
    # grammar's shape, but with bare ``<name> = <number>`` fields (no verbs). The target name
    # is an explicit keyword set (canonical home: analytical_model.INLINE_TARGET_TYPES; kept
    # literal here to avoid an import cycle), so a *bare* token like ``objective = score`` is
    # NOT a target and backtracks -- via the leading ``+`` -- to the plain strgram. Constants
    # are optional; their defaults are documented and echoed at run start (config.py).
    # The full off-the-shelf analytical menu is declarable inline now (ADR-0059 item 6 completion):
    # the scalar-constant ``banana`` plus the vector-field ``gaussian`` / ``rotated_gaussian`` /
    # ``rotated_quartic`` (and ``multimodal`` via the repeated ``mode:`` record below), so no target
    # needs a ``.target`` JSON sidecar. A field value is now ONE OR MORE numbers -- a scalar
    # (``a = 1``) or a vector (``mean = 0 0``) -- and config.py coerces per the target's field
    # schema. Names kept literal here (canonical home: analytical_model.INLINE_TARGET_TYPES) to
    # avoid an import cycle; a bare ``objective = score`` is not a target and backtracks (leading
    # ``+``) to the plain strgram.
    objective_key = pp.CaselessLiteral('objective')
    objective_target_name = _one_of('banana gaussian rotated_gaussian rotated_quartic multimodal',
                                    caseless=True)
    obj_const_field = pp.Group(nm_token + equals + pp.OneOrMore(num))
    objective_target_gram = (objective_key + equals + objective_target_name
                             + pp.Optional(pp.Suppress(',') + _DelimitedList(obj_const_field))
                             - comment)
    objective_target_gram.set_parse_action(lambda t: ['objective_spec'] + list(t)[1:])

    # A single mixture component of an inline ``objective = multimodal`` target (ADR-0059 item 6
    # completion): ``mode: weight = 0.5, mean = -4 -4, variance = 0.5 0.5``. Repeated, id-less, and
    # order-preserving -- the one menu target whose data (a variable-length list of weighted
    # Gaussians) does not fit a single objective line, so it gets a record per component instead of
    # a ``.target`` sidecar. Same vector-valued ``<name> = <num>+`` fields as the objective line;
    # config.py accumulates the modes and validates them against the mixture-component schema.
    mode_field = pp.Group(nm_token + equals + pp.OneOrMore(num))
    mode_gram = (pp.CaselessLiteral('mode') + colon - _DelimitedList(mode_field) - comment)
    mode_gram.set_parse_action(lambda t: ['mode'] + list(t)[1:])

    # bring-your-own analytical objective expression (ADR-0050):
    #   objective   = expression
    #   expression  = 0.5*((1 - x1)^2 + 100*(x2 - x1^2)^2)
    # ``objective = expression`` selects it (a plain ``objective`` string value -- not a named
    # target -- so it flows through ``strgram``), and the companion ``expression`` key carries
    # the user's PEtab-math NLL over the declared free parameters. The value grammar is kept
    # deliberately permissive (the rest of the line, up to a ``#`` comment) -- mirroring
    # ``normgram``'s ``anything`` and the measurement-model ``obs_formula`` -- because PEtab
    # math (operators / parens / ``^`` powers / function calls with internal commas) is too
    # rich to enumerate here; config.py compiles and validates it (an unparseable expression or
    # an undeclared symbol gives a pointed error there, not a parse failure). NB PEtab math uses
    # ``^`` for exponentiation, not ``**``.
    expression_key = pp.CaselessLiteral('expression')
    expression_value = pp.Regex(r'[^#\n]+').set_parse_action(lambda t: t[0].strip())
    expression_gram = expression_key - equals - expression_value - comment

    # bring-your-own analytical objective callable (ADR-0050, the expression form's sibling):
    #   objective = callable
    #   callable  = mymodule:negative_log_likelihood
    # ``objective = callable`` selects it (a plain ``objective`` string value -- not a named
    # target -- so it flows through ``strgram``), and the companion ``callable`` key carries the
    # entry point: a ``module:func`` (or ``path/to/file.py:func``) reference. The value grammar is
    # the same permissive rest-of-line ``expression_value`` uses, because the entry point carries
    # ``:`` / ``.`` / ``/`` (and ``strkeys`` does not list ``callable``), which the plain
    # ``string`` token would split; config.py resolves and validates it (a missing module / bad
    # attribute / non-callable gives a pointed error there, not a parse failure).
    callable_key = pp.CaselessLiteral('callable')
    callable_value = pp.Regex(r'[^#\n]+').set_parse_action(lambda t: t[0].strip())
    callable_gram = callable_key - equals - callable_value - comment

    # Optional experimental data bound to a bring-your-own callable objective (ADR-0050 data
    # follow-up):
    #   data = curve1.exp, curve2.exp
    # A comma list of ``.exp`` files -- each is ONE experiment, presented to the callable as a
    # name->Data mapping keyed by file stem (``{'curve1': Data, ...}``), mirroring how the params
    # dict is keyed by name. Reuses the comma ``exp_file`` list the model/mutant lines use. Valid
    # ONLY with ``objective = callable`` (config.py errors otherwise -- nothing else consumes it).
    data_key = pp.CaselessLiteral('data')
    data_gram = data_key - equals - _DelimitedList(exp_file) - comment

    # model-scoped network-generation options (#473):
    #   generate_network = max_stoich=>{EGF=>4,EGFR=>4}
    #   generate_network = max_stoich=>{EGF=>4,EGFR=>4}, max_iter=>3, max_agg=>8
    # A free-form BNGL options fragment injected into the edition-2-synthesized
    # ``generate_network({overwrite=>1, <opts>})`` (pset.BNGLModel), so a model whose
    # reaction network is finite only under a stoichiometry / aggregation cap can
    # express that cap in the JOB config once its ``begin actions`` block is stripped
    # (edition-2 convention) -- without it the bare default synthesizes an unbounded
    # (hanging) network. The value carries ``=>`` / ``{}`` / commas / spaces (e.g.
    # ``max_stoich=>{EGF=>4,EGFR=>4}, max_iter=>3``), too rich for the space-splitting
    # ``string`` token, so it reuses the permissive rest-of-line regex the analytical
    # ``expression`` / ``callable`` values do; pset injects it verbatim and BNG / bngsim
    # validate the fragment (a malformed option gives a pointed BNG error there, not a
    # parse failure). Honors a trailing ``#`` comment. An explicit ``generate_network``
    # line in the model always wins (captured in BNGLModel.__init__); this only fills the
    # synthesized default.
    gennet_key = pp.CaselessLiteral('generate_network')
    gennet_value = pp.Regex(r'[^#\n]+').set_parse_action(lambda t: t[0].strip())
    gennet_gram = gennet_key - equals - gennet_value - comment

    # mutant model grammar
    mutkey = pp.CaselessLiteral('mutant')
    mut_op = pp.Group(pp.Word(pp.alphas+'_', pp.alphanums+'_') - _one_of('+ - * / =') - num)
    mutgram = mutkey - equals - string - string - pp.Group(pp.OneOrMore(mut_op)) - \
        pp.Group(colon - (_DelimitedList(exp_file) ^ nonetoken)) - comment

    # new-era condition grammar (ADR-0028) -- a PyBNF Mutant = a PEtab Condition:
    #   condition: <name>[, model: <file>], perturbations: <var op val>[, <var op val>...]
    # A named set of parameter perturbations (op in = * / + -; ``=`` absolute, the rest
    # relative to the nominal value) -- the perturbation half of a legacy ``mutant``,
    # with NO data binding (data is introduced only by an experiment's ``data:``). The
    # ``model:`` sub-field is optional (omittable when there is a single model). Output:
    # ``['condition', <name>, <model-ref group>?, <perturbations group>]`` -- the model
    # ref (when present) and the perturbations are each a single ``pp.Group``, so their
    # positions are fixed (perturbations last; the model ref present iff len == 4) and
    # ploop reads them unambiguously. Edition-gated (>= 2) in config.py.
    condition_key = pp.CaselessLiteral('condition')
    cond_name = pp.Word(pp.alphas, pp.alphanums + '_')
    cond_model_key = pp.Suppress(pp.CaselessLiteral('model'))
    perturbations_key = pp.Suppress(pp.CaselessLiteral('perturbations'))
    # A parameter perturbation: bare identifier <op> value (op in = * / + -). The value is a
    # NUMBER or -- a per-condition estimated initial condition (PEtab's parameter-valued
    # condition ``targetValue``, ADR-0076) -- a bare identifier naming a FREE PARAMETER whose
    # fit value supplies the amount (``I0_ = I0_CA``). The identifier alternative is tried first
    # so an alpha-leading value is a parameter reference and a digit/sign/``inf``-leading value
    # is a number (the two token shapes never overlap, so the order is unambiguous); config.py
    # routes a non-numeric value to a param-reference Mutation resolved from the PSet.
    cond_param_ident = pp.Word(pp.alphas+'_', pp.alphanums+'_')
    cond_param_val = cond_param_ident.copy() | num
    cond_param_op = pp.Group(cond_param_ident.copy() - _one_of('+ - * / =') - cond_param_val)
    # A SPECIES perturbation (#474): a QUOTED BNGL species pattern = value -- emitted as a
    # ``setConcentration("<pattern>", <value>)`` (a wash / bolus / removal of a species pool),
    # vs. a parameter perturbation's ``setParameter``. The pattern is quoted because it carries
    # commas (``IGF1(ds,hs,label~hot)``) that would otherwise split the comma-delimited
    # perturbation list; the value is a NUMBER or a param EXPRESSION (``IGF1_cold_conc*(NA*Vecf)``
    # -- how a competitor amount tracks the scanned dose), quotable when it needs commas. Only
    # ``=`` (absolute) is meaningful for a species amount. config.py routes a target containing
    # ``(`` to setConcentration; the species case is applied inline in a pre-equilibration
    # protocol (ADR-0052), not as a mutant parameter block.
    cond_species_val = pp.QuotedString('"') | pp.Regex(r'[^,#\n]+').set_parse_action(lambda t: t[0].strip())
    # Accept any op after a quoted species pattern so the op is validated in config.py with an
    # actionable message (only ``=`` -- an absolute setConcentration -- is meaningful for a species
    # amount); a relative op raises there rather than as a generic parse failure.
    cond_species_op = pp.Group(pp.QuotedString('"') - _one_of('+ - * / =') - cond_species_val)
    cond_op = cond_species_op | cond_param_op
    # ``perturbations: none`` (#906, ADR-0150): a condition that declares it changes nothing --
    # as a ``preequilibrate:`` it equilibrates the model as it stands (PEtab v2's blank
    # ``conditionId`` on a ``time = -inf`` period). A perturbation always carries an operator
    # after its target, so a bare ``none`` (caseless, a whole word) is unambiguous; the
    # ``~FollowedBy`` keeps a model parameter that happens to be named ``none`` usable as an
    # ordinary target (``none = 2``). Tried before ``cond_op``, whose error stop after the
    # identifier would otherwise reject a bare ``none`` for its missing operator. ploop keeps it
    # as the plain string ``'none'`` among the perturbation groups and refuses it anywhere but
    # as the entire list.
    cond_none = pp.CaselessKeyword('none') + ~pp.FollowedBy(_one_of('+ - * / ='))
    cond_model_ref = pp.Group(pp.Suppress(',') + cond_model_key + colon + model_file)
    cond_perts = pp.Group(_DelimitedList(cond_none | cond_op))
    condition_gram = condition_key + colon - cond_name + pp.Optional(cond_model_ref) + \
        pp.Suppress(',') + perturbations_key + colon - cond_perts - comment

    # new-era experiment grammar (ADR-0028) -- a PEtab Experiment carrying its data:
    #   experiment: <name>[, condition: <c>][, preequilibrate: <c0>][, model: <f>], data: <f1>[, <f2>...][, type: ...][, method: ...][, t_end: <t>][, t_start: <t0>][, n_steps: <n>]
    # A named simulation bound to its measurement files. The experiment NAME replaces the
    # legacy BNGL Suffix as the simulation's identity (it becomes both the action suffix and
    # the exp_data key); ``data:`` is a comma list whose multiple files are REPLICATES (all
    # measurements under the one experiment). The optional ``condition:`` names the Condition
    # to apply (omitted => wildtype), ``preequilibrate:`` names the Condition to equilibrate
    # under first (unmeasured, to steady state -- ADR-0052 pre-equilibration #440),
    # ``model:`` resolves the base model (omittable when one
    # model), ``type:`` overrides the data-driven type inference (which reads an all-``inf``
    # time column as a steady state -- ADR-0086), ``method:`` the simulator,
    # and ``t_end:`` a parameter_scan's fixed endpoint time (absent => steady state, the
    # new-era scan default -- ADR-0046) or a steady-state experiment's max-time bound. Each
    # labeled sub-field is a single pp.Group, combined
    # with pp.Each (``&``) so they may appear in ANY order after the name; only ``data:`` is
    # required. ploop reads the groups by their label, so order does not matter. Output:
    # ``['experiment', <name>, <field group>, ...]``. Edition-gated (>= 2) in config.py.
    experiment_key = pp.CaselessLiteral('experiment')
    exp_name = pp.Word(pp.alphas, pp.alphanums + '_')
    exp_field_token = pp.Word(pp.alphas, pp.alphanums + '_')
    exp_condition_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('condition') + colon + cond_name)
    # The optional ``preequilibrate:`` field (ADR-0052, new-era pre-equilibration #440): names
    # the Condition the system equilibrates UNDER (unmeasured, to steady state -- PEtab time=-inf)
    # before the measurement ``condition:`` perturbs and the data grid is measured. Its presence
    # triggers the two-phase action synthesis in config.py (equilibrate -> setParameter -> measure,
    # state carried over). Mirrors ``condition:`` (a single condition name). config.py by label.
    exp_preequilibrate_field = pp.Group(
        pp.Suppress(',') + pp.CaselessLiteral('preequilibrate') + colon + cond_name)
    exp_model_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('model') + colon + model_file)
    exp_data_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('data') + colon + _DelimitedList(exp_file))
    exp_type_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('type') + colon + exp_field_token)
    exp_method_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('method') + colon + exp_field_token)
    # The optional ``t_end:`` field: a fixed simulation endpoint time. For a parameter_scan
    # (ADR-0046) it is the scan's measurement time (absent => steady state, PEtab time=inf,
    # the new-era default). For a *steady-state* experiment (a ``time = inf`` data grid,
    # ADR-0086) it is instead the max-time BOUND on the relaxation, default 1e6 -- there is
    # no readout time to give. For a *constraint-only* experiment (``data:`` is .con/.prop only,
    # so there is no measurement time grid to derive -- ADR-0028 addendum) it is the
    # time-course endpoint, the new-era home for the timing a legacy job kept in the model's
    # begin actions block. Ignored for a time course that has .exp data (its grid comes from
    # the data). A single number; config.py reads it by label.
    exp_tend_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('t_end') + colon + num)
    # The optional ``t_start:`` field (ADR-0028 addendum): the integration start time for a
    # constraint-only experiment's synthesized time course (with ``t_end:``); the legacy
    # begin-actions ``t_start``. Absent => 0 (every config-action time course's default).
    # Refused when the grid comes from data (which starts at t=0), except under time_error,
    # whose dense grid reads it: it used to be dropped there without a word. config.py by label.
    exp_tstart_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('t_start') + colon + num)
    # The optional ``n_steps:`` field (ADR-0028 addendum): the number of uniform output steps
    # for a constraint-only experiment's synthesized time course (with ``t_end:``); the legacy
    # begin-actions ``n_steps``. Absent => the TimeCourse default (step = 1). Inert when the
    # grid comes from data. A single number; config.py reads it by label.
    exp_nsteps_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('n_steps') + colon + num)
    # The optional per-measurement binding-table sidecar (ADR-0045): names a .tsv whose
    # per-row placeholder tokens config.py attaches to this experiment's exp Data.
    exp_measparams_field = pp.Group(
        pp.Suppress(',') + pp.CaselessLiteral('measurement_params') + colon + param_file)
    # The optional ``equil_t_end:`` field (edition-2 NF pre-equilibration): a FIXED equilibration
    # duration. Pre-equilibration (ADR-0052) equilibrates *to steady state* (``steady_state=>1``)
    # by default, but NFsim has no steady-state solve, so an NF pre-equilibration must instead run
    # its (unmeasured) equilibration phase for a fixed time -- this field gives that time. When
    # present the equilibration integrates to ``equil_t_end`` WITHOUT steady_state (any method);
    # it is required for a ``method: nf`` pre-equilibration. A single number; config.py by label.
    exp_equil_tend_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('equil_t_end') + colon + num)
    # The optional NFsim options ``gml:`` (global molecule limit) and ``complex:`` (track
    # molecular complexes; 0/1) for a ``method: nf`` experiment -- the network-free counterparts
    # of atol/rtol, carried into the synthesized NFsim simulate/parameter_scan (a large
    # aggregating model needs a raised gml and complex bookkeeping). Ignored off the NF path.
    # Single numbers; config.py reads them by label.
    exp_gml_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('gml') + colon + num)
    exp_complex_field = pp.Group(pp.Suppress(',') + pp.CaselessLiteral('complex') + colon + num)
    experiment_gram = experiment_key + colon - exp_name + \
        (pp.Optional(exp_condition_field) & pp.Optional(exp_preequilibrate_field)
         & pp.Optional(exp_model_field) & exp_data_field
         & pp.Optional(exp_type_field) & pp.Optional(exp_method_field)
         & pp.Optional(exp_tend_field) & pp.Optional(exp_tstart_field)
         & pp.Optional(exp_nsteps_field) & pp.Optional(exp_measparams_field)
         & pp.Optional(exp_equil_tend_field) & pp.Optional(exp_gml_field)
         & pp.Optional(exp_complex_field)) - comment

    # new-era observable grammar (ADR-0028) -- a column-header override:
    #   observable: <entity>, column: <header>
    # By default a .exp column header IS the model observable/function name, and the
    # objective matches an experimental column to a simulation column BY NAME. This line is
    # the opt-in override for the common case where the measured data column is named
    # something other than the model entity: it maps the model <entity> to the data
    # <header>, so config.py can rename the data column <header> -> <entity> (and its
    # <header>_SD per-point noise companion, ADR-0021) and the by-name match succeeds --
    # without it a differently-named data column has no matching sim column and the
    # objective raises. One required ``column:`` field, no optionals. The key is the model
    # entity, the value the data header. Output: ['observable', <entity>, <header>].
    # Edition-gated (>= 2) in config.py.
    observable_key = pp.CaselessLiteral('observable')
    obs_entity = pp.Word(pp.alphas, pp.alphanums + '_')
    obs_column_key = pp.Suppress(pp.CaselessLiteral('column'))
    obs_column = pp.Word(pp.alphas, pp.alphanums + '_')
    # New-era measurement-model alternative (ADR-0036): ``observable: <id>, formula: <expr>``
    # declares a *measurement model* -- a PEtab observableFormula evaluated post-simulation
    # over the output trajectory (the observation layer), not a column rename. The ``formula``
    # keyword is *kept* in the output (not suppressed) so ``ploop`` distinguishes the two
    # forms by length; the formula is the rest of the line (a PEtab math expression -- internal
    # commas/spaces/parens allowed) up to an optional ``#`` comment. Output:
    # ``['observable', <id>, 'formula', <expr>]`` vs the column form's ``['observable', <entity>,
    # <header>]``.
    obs_formula_kw = pp.CaselessLiteral('formula')
    obs_formula = pp.Regex(r'[^#\n]+')
    observable_gram = observable_key + colon - obs_entity + pp.Suppress(',') + \
        ((obs_column_key + colon - obs_column)
         | (obs_formula_kw + colon - obs_formula)) - comment

    # new-era free-parameter record (ADR-0043) -- every part of the line is named:
    #   parameter: <id>[, prior: <family>][, parameter_scale: lin|log10|ln][, <field>: <num> ...]
    #             [, lower: <num>, upper: <num>][, initial_value: <num>]
    # (``parameter_scale`` is the sampling-space transform; a family's own ``scale`` field, e.g.
    #  cauchy/gamma/student_t, is a distinct distribution parameter -- no collision.)
    # The fully-labeled replacement for the legacy positional ``<family>_var = id p1 p2``
    # (which stays, edition-gated): no positional numbers, the family names its own params
    # (normal -> mean/sd, ...), bounds are named lower/upper, and the prior-truncation box of
    # #417 is just the lower/upper fields. Parsed permissively into ordered (field, value)
    # pairs -- the noise_model/observable pattern -- and config.py validates the field set
    # against the family + builds the FreeParameter. A field value is a number or a bare word
    # (a family name like ``normal`` or a scale like ``log10``). Output:
    # ``['parameter', <id>, [<field>, <value>], ...]``. Edition-gated (>= 2) in config.py.
    parameter_key = pp.CaselessLiteral('parameter')
    param_id = pp.Word(pp.alphas, pp.alphanums + '_')
    param_field_name = pp.Word(pp.alphas, pp.alphanums + '_')
    param_field_value = num | pp.Word(pp.alphas, pp.alphanums + '_')
    parameter_field = pp.Group(pp.Suppress(',') + param_field_name + colon - param_field_value)
    parameter_gram = parameter_key + colon - param_id - pp.ZeroOrMore(parameter_field) - comment

    # the start point of the fit, one parameter per line (#583, ADR-0117):
    #   start_point = <parameter> <value>
    # The value is always in the parameter's own units (theta), never in sampling space, at
    # every ``parameter_scale`` -- so a log10 parameter takes ``start_point = k 0.017``, not
    # ``-1.77``. Edition-agnostic and independent of how the parameter was declared, so it is
    # the one spelling a legacy ``*_var`` conf can use; the edition-2 ``parameter:`` record's
    # ``initial_value:`` field states the same fact inline, and config.py merges the two into
    # one resolved dict (refusing a disagreement). Stored under a structural ('start_point',
    # id) tuple key -- a sibling of ('parameter', id) -- so it rides the structural-key path
    # (ADR-0014) and is never flagged as an unused key.
    start_point_key = pp.CaselessLiteral('start_point')
    start_point_gram = start_point_key - equals - bng_parameter - num - comment

    # lwf_parameter_jitter = <parameter> <h>: one free parameter's Liu–West jitter (job_type = lwf)
    lwf_jitter_key = pp.CaselessLiteral('lwf_parameter_jitter')
    lwf_jitter_gram = lwf_jitter_key - equals - bng_parameter - num - comment

    # check each grammar and output somewhat legible error message
    parser = model_decl_gram | mdmgram | noise_model_gram | objective_target_gram | mode_gram | expression_gram | callable_gram | data_gram | gennet_gram | condition_gram | experiment_gram | observable_gram | parameter_gram | start_point_gram | lwf_jitter_gram | sbml_atol_gram | strgram | numgram | strnumgram | multnumgram | multstrgram | vargram | norm_modern_gram | normgram | dictgram | mutgram
    line = _parse_all(parser, s).asList()

    return line


def load_config(path):
    try:
        infile = open(path, 'r', encoding='utf-8', errors='replace')
    except FileNotFoundError:
        raise PybnfError(f'Configuration file {path} not found')
    with infile:
        param_dict = ploop(infile.readlines())
    return Configuration(param_dict)


def flatten(vs):
    return vs[0] if len(vs) == 1 else vs


def _one_declared_model(files, fields):
    """The single model a ``model:`` line's tolerance fields are about (#586).

    A ``model:`` line may declare several files, and a tolerance field on such a line has
    no reading: ``model: a.xml, b.xml, atol: 1e-4`` cannot say which model the ``1e-4`` is
    a statement about, and the whole point of moving the tolerance off ``sbml_atol`` was to
    stop a single number meaning several things at once (ADR-0116). Refused here rather
    than in the grammar so the message can say what to do about it.
    """
    if len(files) == 1:
        return files[0]
    labels = ', '.join(sorted({str(f[0]).lower() for f in fields}))
    raise PybnfError(
        f'A `model:` line that states its own solver tolerances ({labels}) must declare '
        f'exactly one model; this one declares {len(files)} ({", ".join(files)}). '
        'Give each model its own `model:` line.')


def _model_tolerance_record(fields):
    """The ``('model_tolerances', <file>)`` payload of one ``model:`` line (#586).

    ``atol`` is normalized exactly the way the global ``sbml_atol`` key is -- a number
    becomes a float and a mode becomes one lower-cased string -- so the two reach
    :func:`~pybnf.bngsim_sbml_model.parse_atol_setting`, the one authority on that value's
    shape, in the same shape. ``species_atol`` becomes a plain ``{name: float}`` dict; the
    names are not checked here, because the species list belongs to the model and the
    model has not been loaded yet (config.py checks them, with a message that lists the
    names the model actually has).
    """
    record = {}
    for field in fields:
        label = str(field[0]).lower()
        if label == 'species_atol':
            by_species = {}
            for entry in field[1:]:
                name, value = str(entry[0]), float(entry[1])
                if name in by_species:
                    raise PybnfError(
                        f"Species '{name}' is given a species_atol more than once on one "
                        '`model:` line.')
                by_species[name] = value
            record[label] = by_species
        elif label == 'atol':
            tokens = [str(t) for t in field[1:]]
            record[label] = (float(tokens[0]) if _NUMERIC_VALUE.fullmatch(tokens[0])
                             else ' '.join(tokens).lower())
        else:
            # ``rtol``, and any later single-number field the grammar adds.
            record[label] = float(field[1])
    return record


def ploop(ls):  # parse loop
    d = {}
    models = set()
    legacy_models = set()
    exp_data = set()
    for i, line in enumerate(ls, start=1):
        if re.match(r'\s*$', line) or re.match(r'\s*#', line):
            continue
        try:
            logger.debug(f'Parsing line {line.strip()}')
            l = parse(line)

            # Find parameter assignments that reference distinct parameters
            if l[0] in b_var_def_keys:
                key = (l[0], l[1])
                values = [float(x) for x in l[2:4]]
                if len(l) == 5:
                    values.append(re.fullmatch('b', l[4], flags=re.IGNORECASE) is not None)
                else:
                    values.append(True)
            elif l[0] in var_def_keys_1or2nums or l[0] in var_def_keys:
                key = (l[0], l[1])
                values = [float(x) for x in l[2:]]
            elif l[0] in numkeys_int:
                key = l[0]
                try:
                    values = int(l[1])
                except ValueError:
                    # '2.5' passes the grammar's number token; int() then raised, and the run
                    # ended with "an unknown error" instead of naming the key.
                    raise PybnfError(
                        f"Misconfigured config key '{line.strip()}' at line: {i}",
                        f"Parsing configuration key '{l[0]}' on line {i}.\n"
                        f"{l[0]} takes a whole number; got {l[1]}.") from None
            elif l[0] == 'sbml_atol' and not _NUMERIC_VALUE.fullmatch(l[1]):
                # A tolerance MODE rather than a number (#557): 'auto' / 'tracking [d]'.
                # Carried through as one lower-cased string so config.py and the model
                # constructor read the same value; parse_atol_setting owns its shape.
                key = l[0]
                values = ' '.join(l[1:]).lower()
            elif l[0] in numkeys_float:
                key = l[0]
                values = float(l[1])
            elif l[0] in multnumkeys:
                key = l[0]
                values = [float(x) for x in l[1:]]
            elif l[0] in multstrkeys:
                key = l[0]
                values = l[1:]
            elif l[0] not in ('model', 'model_decl'):
                key = l[0]
                values = flatten(l[1:])

            # Find parameter assignments defining model and experimental data
            if l[0] == 'model':
                key = l[1]
                values = l[2:]
                if key in d:
                    raise PybnfError(
                        f"Config key 'model' specifies '{key}' multiple times",
                        f"Model file '{key}' is listed on more than one 'model' line. "
                        f"Put all data files for '{key}' on a single line: "
                        f"'model = {key} : file1.exp, file2.exp' (or use edition = 2 "
                        f"'model:' + 'experiment:' declarations).")
                d[key] = values  # individual data files remain in list
                models.add(key)
                legacy_models.add(key)
                exp_data.update(values)
            elif l[0] == 'model_decl':
                # New-era `model:` declaration (ADR-0028): a pure model declaration with
                # no data binding (data is introduced only by an experiment's `data:`).
                # Fold each file exactly like a legacy `model = file : none` line -- add
                # it to the models set with an empty exp list -- and accumulate the
                # declared files in the structural 'model' marker so config.py can
                # edition-gate the new syntax (>= edition 2). modelId = filename stem;
                # stem-uniqueness is enforced when models load (Model.name).
                #
                # The line's optional tolerance fields (#586) arrive as pp.Groups, i.e. as
                # LISTS among the plain-string filenames, so the two are separated by type
                # rather than by position -- pp.Each puts the fields in whatever order the
                # author wrote them.
                files = [x for x in l[1:] if isinstance(x, str)]
                fields = [x for x in l[1:] if not isinstance(x, str)]
                for mf in files:
                    if mf in legacy_models:
                        raise PybnfError(
                            f"Model '{mf}' is declared with both 'model =' and 'model:'",
                            f"Model file '{mf}' was declared with a legacy 'model = {mf} : ...' "
                            f"line and again with 'model: {mf}'. Use one declaration form per model.")
                    if mf not in d:
                        d[mf] = []
                    models.add(mf)
                d.setdefault('model', []).extend(files)
                if fields:
                    tol_key = ('model_tolerances', _one_declared_model(files, fields))
                    if tol_key in d:
                        raise PybnfError(
                            f"Model '{tol_key[1]}' is given solver tolerances more than once. "
                            'Put every tolerance field for one model on one `model:` line.')
                    d[tol_key] = _model_tolerance_record(fields)
            elif l[0] in dictkeys:
                # Multiple declarations allowed; config dict entry should contain a list of all the declarations.
                # Convert the line into a dict of key-value pairs. Keep everything as strings, check later
                entry = dict()
                for xi in range(0, len(values), 2):
                    if values[xi] in entry:
                        raise PybnfError(f'For config key {l[0]}, attribute {values[xi]} is specified multiple times')
                    entry[values[xi]] = values[xi+1]
                if l[0] in d:
                    d[l[0]].append(entry)
                else:
                    d[l[0]] = [entry]
            elif l[0] == 'mutant':
                mut_name = l[2]
                seen_targets = set()
                for var, _op, _val in l[3]:
                    if var in seen_targets:
                        raise PybnfError(
                            f"Mutant '{mut_name}' sets target '{var}' more than once",
                            f"Mutant '{mut_name}' lists target '{var}' more than once. "
                            "Each target may appear at most once per mutant; combine or remove "
                            "the duplicate perturbation.")
                    seen_targets.add(var)
                if 'mutant' in d:
                    d['mutant'].append(l[1:])
                else:
                    d['mutant'] = [l[1:]]
                exp_data.update(l[-1])
            elif l[0] == 'condition':
                # New-era `condition:` (ADR-0028) -- a named set of parameter
                # perturbations on a base model (a PyBNF Mutant = a PEtab Condition),
                # with NO data binding. Store as a structural ('condition', name) tuple
                # key (like a noise_model key) -> (model_ref or None, [(var, op, val),
                # ...]); config.py edition-gates these and maps each to a MutationSet.
                # The perturbations are always the last group; the optional model ref is
                # l[2][0], present iff len(l) == 4 (one optional + one required group).
                name = l[1]
                # ``perturbations: none`` (#906, ADR-0150) arrives as the plain string 'none'
                # among the perturbation groups and stores as an EMPTY list: a condition that
                # changes nothing. It must be the whole list -- ``none, L = 2`` contradicts
                # itself, so it is refused here, naming the condition.
                raw_perts = list(l[-1])
                if any(isinstance(op, str) for op in raw_perts):
                    if len(raw_perts) > 1:
                        raise PybnfError(
                            f"Condition '{name}' lists 'none' together with other "
                            f"perturbations. 'perturbations: none' declares a condition that "
                            f"changes nothing, so 'none' must be the whole list; remove it, or "
                            f"remove the other perturbations.")
                    perts = []
                else:
                    perts = [tuple(op) for op in raw_perts]
                    seen_targets = set()
                    for var, _op, _val in perts:
                        if var in seen_targets:
                            raise PybnfError(
                                f"Condition '{name}' sets target '{var}' more than once",
                                f"Condition '{name}' lists target '{var}' more than once in "
                                f"'perturbations:'. Each target may appear at most once per "
                                f"condition; combine or remove the duplicate perturbation.")
                        seen_targets.add(var)
                model_ref = l[2][0] if len(l) == 4 else None
                cond_key = ('condition', name)
                if cond_key in d:
                    raise PybnfError(f"Condition '{name}' is specified multiple times")
                d[cond_key] = (model_ref, perts)
            elif l[0] == 'experiment':
                # New-era `experiment:` (ADR-0028) -- a named simulation bound to its data:
                # files. Store as a structural ('experiment', name) tuple key (like a
                # condition / noise_model key) -> a dict of the labeled sub-fields. Each
                # field group is ['<label>', <value>...] (data carries a list, the rest a
                # single value); reading by label means the grammar's any-order pp.Each is
                # handled here without depending on group order. config.py edition-gates
                # these and synthesizes the TimeCourse/ParamScan action + exp_data entry.
                # The data files are also staged into the exp_data set so the normalization
                # key can validate against them (as legacy model/mutant lines do).
                name = l[1]
                fields = {}
                for grp in l[2:]:
                    label = grp[0].lower()
                    if label == 'data':
                        fields['data'] = list(grp[1:])
                    else:
                        fields[label] = grp[1]
                exp_key = ('experiment', name)
                if exp_key in d:
                    raise PybnfError(f"Experiment '{name}' is specified multiple times")
                d[exp_key] = fields
                exp_data.update(fields.get('data', []))
            elif l[0] == 'observable':
                # New-era `observable:` -- either a column-header override (ADR-0028, Chunk 4)
                # or a measurement-model formula (ADR-0036). The grammar keeps the 'formula'
                # keyword in the output so the two forms are distinguished here by length:
                #   column form  -> ['observable', <entity>, <header>]        (len 3)
                #   formula form -> ['observable', <id>, 'formula', <expr>]   (len 4)
                # The column form stores a structural ('observable', entity) tuple key ->
                # the data column header (config.py renames the data column <header> ->
                # <entity>, and <header>_SD -> <entity>_SD, so the objective's by-name match
                # succeeds). The formula form stores a ('measurement', id) tuple key -> the
                # PEtab observableFormula string; config.py compiles it into the measurement-
                # model observation layer (evaluated post-simulation, ADR-0036).
                if len(l) == 4 and str(l[2]).lower() == 'formula':
                    obs_id, expr = l[1], l[3].strip()
                    meas_key = ('measurement', obs_id)
                    if meas_key in d:
                        raise PybnfError(f"Observable '{obs_id}' is specified multiple times")
                    d[meas_key] = expr
                else:
                    entity, header = l[1], l[2]
                    obs_key = ('observable', entity)
                    if obs_key in d:
                        raise PybnfError(f"Observable '{entity}' is specified multiple times")
                    d[obs_key] = header
            elif l[0] == 'parameter':
                # New-era parameter record (ADR-0043): ['parameter', <id>, [field, value], ...].
                # Store under a structural ('parameter', id) tuple key -> an ordered dict of the
                # named string fields (prior/scale/<family params>/lower/upper/initial_value).
                # config.py edition-gates these and builds the FreeParameter; keeping the values
                # as strings here lets config.py do the float/family-aware interpretation.
                pid = l[1]
                fields = {}
                for grp in l[2:]:
                    fname, fval = grp[0].lower(), grp[1]
                    if fname in fields:
                        raise PybnfError(f"Parameter '{pid}': field '{fname}' is specified multiple times")
                    fields[fname] = fval
                pkey = ('parameter', pid)
                if pkey in d:
                    raise PybnfError(f"Parameter '{pid}' is specified multiple times")
                d[pkey] = fields
            elif l[0] == 'start_point':
                # ``start_point = <parameter> <value>`` (#583): the point the fit starts from,
                # one parameter per line. Stored under a structural ('start_point', id) tuple
                # key -> the theta-space float. config.py resolves it against the declared
                # parameters (a name that is not a free parameter is refused there, where the
                # variables exist) and merges it with any ``initial_value:`` spelling.
                spid, sval = l[1], float(l[2])
                skey = ('start_point', spid)
                if skey in d:
                    raise PybnfError(f"start_point for '{spid}' is specified multiple times",
                                     f"The config file sets 'start_point = {spid} ...' more than once. "
                                     f"A parameter has exactly one start point; delete the duplicate line.")
                d[skey] = sval
            elif l[0] == 'lwf_parameter_jitter':
                # Accumulated as (id, h) pairs; a parameter given twice is refused here.
                jid, jval = l[1], float(l[2])
                given = d.setdefault('lwf_parameter_jitter', [])
                earlier = [h for name, h in given if name == jid]
                if earlier:
                    raise PybnfError(
                        f"lwf_parameter_jitter for '{jid}' is specified multiple times",
                        f"The config file gives lwf_parameter_jitter for '{jid}' twice, as "
                        f"{earlier[0]!r} and as {jval!r}. Give each parameter one line.")
                given.append((jid, jval))
            elif l[0] == 'noise_model':
                # noise_model [<obs>] = <family>, <param> = <verb> [<arg>][, location = mean|median]
                # (ADR-0021, ADR-0024, ADR-0031). Store as a structural ('noise_model',
                # observable) tuple key (like a free-parameter key) -> (family,
                # {param: (verb, arg)}, location); objective.py interprets the tokens into
                # a (NoiseModel, SigmaSource). The observable is None for the whole-fit
                # default line ``noise_model = <family>, ...``. The observable is present
                # iff a bare token precedes the family (l[2] is then the family string;
                # otherwise l[1] is the family and l[2] is the first field group).
                if isinstance(l[2], str):
                    observable, family, raw_fields = l[1], l[2], l[3:]
                else:
                    observable, family, raw_fields = None, l[1], l[2:]
                where = "the whole-fit noise_model" if observable is None else f"noise_model for {observable}"
                fields = {}
                location = None
                cumulative = False
                time_error = None            # the time-prior family token (ADR-0112, #587)
                sigma_t = None               # the (verb, arg) for the time-error scale source
                for field in raw_fields:
                    if field[0].lower() == 'time_error':
                        if time_error is not None:
                            raise PybnfError(f"In {where}, time_error is specified multiple times")
                        time_error = field[1].lower()
                        continue
                    if field[0].lower() == 'sigma_t':
                        if sigma_t is not None:
                            raise PybnfError(f"In {where}, sigma_t is specified multiple times")
                        sigma_t = (field[1], field[2] if len(field) > 2 else None)   # (verb, arg)
                        continue
                    if field[0].lower() == 'cumulative':
                        # A bare flag (ADR-0051, #418): a per-observable prediction transform,
                        # orthogonal to the noise spec -- stored under its own ('cumulative',
                        # observable) key below, not folded into the (family, fields, location)
                        # noise tuple.
                        if cumulative:
                            raise PybnfError(f"In {where}, cumulative is specified multiple times")
                        cumulative = True
                        continue
                    if field[0].lower() == 'location':
                        if location is not None:
                            raise PybnfError(f"In {where}, location is specified multiple times")
                        location = field[1].lower()
                        continue
                    param, verb = field[0], field[1]
                    arg = field[2] if len(field) > 2 else None   # relative/column_mean may omit it
                    if param in fields:
                        raise PybnfError(f"In {where}, noise parameter '{param}' "
                                         "is specified multiple times")
                    fields[param] = (verb, arg)
                nm_key = ('noise_model', observable)
                if nm_key in d:
                    target = "The whole-fit noise_model" if observable is None else f"noise_model for observable '{observable}'"
                    raise PybnfError(f"{target} is specified multiple times")
                d[nm_key] = (family, fields, location)
                if cumulative:
                    # The transform differences ONE column's cumulative counts into per-interval
                    # increments, so it is inherently per-observable; a whole-fit ('cumulative',
                    # None) would mean "every column is cumulative", an easy foot-gun -- reject it.
                    if observable is None:
                        raise PybnfError(
                            "The whole-fit noise_model line cannot be 'cumulative'",
                            "The cumulative->incident prediction transform (#418) is per-observable: "
                            "it differences one column's cumulative counts to per-interval "
                            "increments. Declare it on a per-observable line, e.g. "
                            "'noise_model <obs> = <family>, <param> = <source>, cumulative'.")
                    d[('cumulative', observable)] = True
                if time_error is not None or sigma_t is not None:
                    # Both-or-neither: a time-prior shape needs its scale source and vice versa
                    # (ADR-0112, #587). Stored under its own structural key -- config.py's
                    # objective dispatch reads it and swaps in the MarginalizedTimeObjective.
                    if time_error is None:
                        raise PybnfError(
                            f"In {where}, 'sigma_t' was given without 'time_error'",
                            "A timing-error scale needs a time-prior shape: add "
                            "'time_error = truncated_normal' (or 'uniform') to the line.")
                    if sigma_t is None:
                        raise PybnfError(
                            f"In {where}, 'time_error' was given without 'sigma_t'",
                            "A time-prior shape needs its scale: add "
                            "'sigma_t = fit <param__FREE>' or 'sigma_t = fix_at <number>'.")
                    d[('time_error', observable)] = (time_error, sigma_t)
            elif l[0] == 'objective_spec':
                # Named analytical objective with inline constants (ADR-0059 item 6):
                # ``objective = banana, a = 1, b = 100``. Record the target name as the modern
                # ``objective`` value (so the edition-gated objective-key machinery and the
                # "exactly one objective" check engage), plus a structural
                # ('objective_target', None) key carrying the (name, {const: value}) the model
                # synthesis reads -- the structural-tuple-key pattern noise_model uses.
                # Constants are optional; config.py applies + echoes the documented defaults.
                target_name = l[1]
                consts = {}
                for field in l[2:]:
                    cname = field[0]
                    # One or more numbers per field: a scalar (a = 1) stays scalar, a vector
                    # (mean = 0 0) becomes a list. config.py coerces per the target's field schema
                    # (and wraps a 1-D vector scalar back into a list), so banana's scalar
                    # constants are unchanged while gaussian/rotated_* carry mean/variance vectors.
                    vals = [float(x) for x in field[1:]]
                    if cname in consts:
                        raise PybnfError(f"In 'objective = {target_name}', constant "
                                         f"'{cname}' is specified multiple times")
                    consts[cname] = vals[0] if len(vals) == 1 else vals
                if 'objective' in d or ('objective_target', None) in d:
                    raise PybnfError("The 'objective' key is specified multiple times")
                d['objective'] = target_name
                d[('objective_target', None)] = (target_name, consts)
            elif l[0] == 'mode':
                # A mixture component of an inline ``objective = multimodal`` target (ADR-0059
                # item 6 completion): ['mode', [field, num...], ...]. id-less and order-preserving,
                # so accumulate into an ordered list under the structural ('objective_modes', None)
                # key (the tuple-key pattern the other structural records use, exempt from the
                # unused-key check); config.py validates each against the mixture-component schema.
                fields = {}
                for grp in l[1:]:
                    fname = grp[0]
                    vals = [float(x) for x in grp[1:]]
                    if fname in fields:
                        raise PybnfError(f"In a 'mode:' line, field '{fname}' is specified "
                                         f"multiple times")
                    fields[fname] = vals[0] if len(vals) == 1 else vals
                d.setdefault(('objective_modes', None), []).append(fields)
            elif l[0] == 'data':
                # Top-level experimental-data binding for a callable objective (ADR-0050 data
                # follow-up): a comma list of .exp files, each ONE experiment. Stored as a plain
                # list under 'data'; config._add_inline_callable_target loads them into the
                # CallableModel keyed by file stem. NOT added to the exp_data set -- a callable
                # scores its own NLL, so its data is never suffix-matched to a model action (the
                # whole point of the fileless seam), and joining exp_data would wrongly enlist it
                # in normalization / correspondence machinery.
                if 'data' in d:
                    raise PybnfError("Config key 'data' is specified multiple times")
                d['data'] = list(l[1:])
            elif l[0] == 'postprocess':
                if len(values) < 2:
                    raise PybnfError("Config key 'postprocess' should specify a python file, followed by one or more "
                                     "suffixes.")
                if 'postprocess' in d:
                    d['postprocess'].append(values)
                else:
                    d['postprocess'] = [values]
            elif l[0] == 'normalization':
                # Normalization defined with way too many possible options
                # At the end of all this, the config dict has one of the following formats:
                # 'normalization' : 'type'
                # 'normalization' : {'expfile':'type', 'expfile2':[('type1', [numbers]), ('type2', [colnames]), ...]}

                parsed = parse_normalization_def(values)
                if isinstance(parsed, (str, list)):
                    # Whole-fit form: a bare token (str) or a chain (list, ADR-0066); either
                    # applies to every observable, so at most one may be declared.
                    if 'normalization' in d:
                        raise PybnfError('contradictory normalization keys',
                                         "Config file contains multiple 'normalization' keys, one of which specifies"
                                         " no specific exp files, thereby applying to all of them. If you are using "
                                         "this option, you should only have one 'normalization' key in the config file.")
                    d['normalization'] = parsed
                else:
                    if 'normalization' in d:
                        if type(d['normalization']) != dict:
                            raise PybnfError('contradictory normalization keys',
                                             "Config file contains multiple 'normalization' keys, one of which specifies"
                                             " no specific exp files, thereby applying to all of them. If you are using "
                                             "this option, you should only have one 'normalization' key in the config file.")
                    else:
                        d['normalization'] = dict()
                    for k in parsed:
                        if k in d['normalization'] and (type(parsed[k]) == str or type(d['normalization'][k]) == str):
                            raise PybnfError(f'contradictory normalization keys for {k}',
                                             f"File {k} has normalization specified multiple times in a way that is "
                                             "contradictory.")
                        if type(parsed[k]) == str:
                            d['normalization'][k] = parsed[k]
                        else:
                            if k not in d['normalization']:
                                d['normalization'][k] = []
                            d['normalization'][k].append(parsed[k])
            elif l[0] == 'normalization_obs':
                # New-era per-observable normalization (ADR-0053, #444):
                # ``normalization <target> = <type>`` where <target> is an observable, or
                # ``<experiment>.<observable>`` for a per-experiment override. Stored as a
                # structural ('normalization', target) tuple key -- a sibling of
                # ('noise_model', obs) / ('cumulative', obs) -- so it rides the structural-key
                # path (ADR-0014, never flagged unused) and is resolved against the
                # (experiment x column) grid in config.py::_postprocess_normalization, where
                # the type is also validated. The whole-fit default stays under the plain
                # 'normalization' string key (above); the two coexist as specificity layers.
                # The value is a chain (ADR-0066): a bare string (single argument-less legacy
                # token, backward-compatible) or a list of transforms, each a string or a
                # (name, arg) tuple (e.g. ('floor', 0.03)).
                target, chain = l[1], parse_normalization_chain(l[2])
                norm_key = ('normalization', target)
                if norm_key in d:
                    raise PybnfError(f"normalization for '{target}' is specified multiple times")
                d[norm_key] = chain
            else:
                if key in d:
                    if d[key] == values:
                        print1(f"Warning: Config key '{key}' is specified multiple times")
                    else:
                        raise PybnfError(f"Config key '{key}' is specified multiple times with different values.")
                d[key] = values

        except pp.ParseBaseException:
            # Split on space, '=', and ':' so a colon-form key (the new-era
            # ``model:`` / ``experiment:`` / ... syntax) reports the bare keyword.
            key = re.split(r'[\s=:]', line.strip())[0].lower()
            fmt = ''
            if key in {k.lower() for k in numkeys_int}:
                fmt = f"'{key}=x' where x is an integer"
            elif key == 'sbml_atol':
                fmt = ("'sbml_atol=x' where x is a positive decimal number, or "
                       "'sbml_atol=auto' (derive it from the model's own species scale, in "
                       "both directions), or 'sbml_atol=tracking [decades]' (auto, plus an "
                       "absolute tolerance that follows the trajectory)")
            elif key in {k.lower() for k in numkeys_float}:
                fmt = f"'{key}=x' where x is a decimal number"
            elif key in {k.lower() for k in multnumkeys}:
                fmt = f"'{key}=x1 x2 ...' where x1, x2, ... is a list of numbers"
            elif key in {k.lower() for k in multstrkeys}:
                fmt = f"'{key}=s1 s2 ...' (or comma-separated) where s1, s2, ... are strings"
            elif key in {k.lower() for k in one_param_var_keys}:
                fmt = f"'{key}=v x' where v is a variable name and x is a number"
            elif key in {k.lower() for k in var_def_keys}:
                fmt = f"'{key}=v x y' where v is a variable name, and x and y are numbers"
            elif key in {k.lower() for k in b_var_def_keys}:
                fmt = f"'{key}=v x y z' where v is a variable name, x and y are numbers, and z is optional and specifies " \
                      "whether or not the variable should be bounded ('u' is unbounded, 'b' or left blank is bounded)"
            elif key in {k.lower() for k in var_def_keys_1or2nums}:
                fmt = f"'{key}=v x' or '{key}=v x y' where v is a variable name, and x and y are decimal numbers"
            elif key == 'lwf_parameter_jitter':
                fmt = ("'lwf_parameter_jitter = v h' where v is the name of one free parameter and h "
                       "is its jitter, a number strictly between 0 and 1. One line per parameter")
            elif key == 'start_point':
                fmt = ("'start_point = v x' where v is the name of one declared free parameter and x is "
                       "a decimal number, in that parameter's own units (not log space) whatever its "
                       "parameter_scale. One line per parameter")
            elif key == 'objective':
                fmt = ("'objective = <name>' (e.g. 'chi_sq', 'sos', 'score', 'expression', 'callable'), "
                       "or an inline analytical target 'objective = <target>[, <const> = <number> ...]' "
                       "(e.g. 'objective = banana, a = 1, b = 100')")
            elif key in {k.lower() for k in strkeylist}:
                fmt = f"'{key}=s' where s is a string"
            elif key == 'noise_model':
                fmt = ("'noise_model [<obs>] = <family>, <param> = <verb> [<arg>][, ...]' where "
                       "<verb> is one of 'fit', 'read_exp_file', 'fix_at', 'relative', "
                       "'column_mean', 'formula', or 'prediction_formula' (e.g. "
                       "'noise_model = normal, sigma = fix_at 4' or "
                       "'noise_model A = normal, sigma = fit s_A__FREE')")
            elif key == 'mode':
                fmt = ("'mode: weight = <w>, mean = <m1 m2 ...>, variance = <v1 v2 ...>' "
                       "(one line per mixture component of 'objective = multimodal')")
            elif key == 'expression':
                fmt = "'expression = <formula>' where <formula> is a PEtab-math expression (with 'objective = expression')"
            elif key == 'callable':
                fmt = "'callable = <module:func>' (or '<path/to/file.py:func>', with 'objective = callable')"
            elif key == 'model':
                fmt = "'model=modelfile.bngl : datafile.exp' or 'model=modelfile.bngl : datafile1.exp, datafile2.exp'" \
                      " (legacy), or the new-era declaration 'model: modelfile.bngl' or " \
                      "'model: modelfile1.bngl, modelfile2.bngl' (requires edition >= 2)." \
                      " A single-model declaration may also state that model's own CVODE" \
                      " tolerances in any order: 'atol: <number>|auto|tracking [decades]'," \
                      " 'rtol: <number>', and 'species_atol: <species> <number>[, <species>" \
                      " <number>...]' -- e.g. 'model: weber.xml, atol: auto, species_atol:" \
                      " PKD 1e-3, CERT 1e-2' (bngsim SBML/Antimony models only)." \
                      " Supported modelfile extensions are .bngl, .xml, .ant, and .target"
            elif key == 'normalization':
                fmt = (f"'{key}=s' or '{key}=s : datafile1.exp, datafile2.exp' (legacy), or "
                       f"'{key} <obs> = <chain>' / '{key} <exp>.<obs> = <chain>' (edition >= 2), "
                       "where transforms include 'init', 'peak', 'unit', 'zero', 'scale', 'floor'")
            elif key == 'generate_network':
                fmt = "'generate_network = <options>' where <options> is a BNGL generate_network options fragment, " \
                      "e.g. 'max_stoich=>{EGF=>4,EGFR=>4}' or 'max_stoich=>{EGF=>4,EGFR=>4}, max_iter=>3, max_agg=>8'"
            elif key in dictkeys:
                fmt = f"'{key}=key1: value1, key2: value2,...' where key1, key2, etc are attributes of the {key} (see " \
                      "documentation for available options)"
            elif key == 'mutant':
                fmt = "'mutant=base model var1=val1 var2*val2 ... : datafile1.exp, datafile2.exp' where mutation " \
                      "operations (var1=val1 etc) have the format [variable_name][operator][number] and other " \
                      "arguments are strings"
            elif key == 'condition':
                fmt = "'condition: name, perturbations: var1 op val1, var2 op val2, ...' where op is one of " \
                      "= * / + - , or 'condition: name, perturbations: none' for a condition that changes " \
                      "nothing, optionally with 'model: modelfile' before perturbations (requires edition >= 2)"
            elif key == 'experiment':
                fmt = "'experiment: name, data: file1.exp[, file2.exp ...]' (data files may be .exp " \
                      "measurements and/or .con/.prop constraints) optionally with 'condition: c', " \
                      "'preequilibrate: c0' (equilibrate under c0 to steady state, unmeasured, before " \
                      "measuring -- ADR-0052), " \
                      "'model: modelfile', 'type: time_course|steady_state|parameter_scan', " \
                      "'method: ode|ssa|pla|nf', " \
                      "'t_end: <number>' (a parameter_scan's fixed endpoint, a steady_state's max-time " \
                      "bound, or a constraint-only " \
                      "experiment's time-course endpoint), 't_start: <number>' / 'n_steps: <number>' " \
                      "(a constraint-only experiment's integration start / output resolution), or " \
                      "'measurement_params: file.tsv' in any order (requires edition >= 2)"
            elif key == 'data':
                # `data` is a real key (data_gram, above) -- narrow, but real. Without this
                # branch it fell through to the `fmt == ''` fallback and a malformed line was
                # told "data is not a valid configuration key", which is simply untrue and
                # sends the reader looking for a typo in the key rather than in the file list.
                fmt = "'data = file1.exp[, file2.exp ...]' binding experimental data to a " \
                      "bring-your-own callable objective -- each file is one experiment, " \
                      "presented to the callable as a name->Data mapping keyed by file stem " \
                      "(ADR-0050). Valid only with 'objective = callable'"
            elif key == 'observable':
                fmt = ("'observable: entity, column: header' or 'observable: id, formula: <expr>' "
                       "(requires edition >= 2)")
            elif key == 'parameter':
                fmt = "'parameter: id, prior: <family>, <field>: <num>, ...' with named fields -- e.g. " \
                      "'parameter: k, prior: normal, mean: 0, sd: 1, lower: -5, upper: 5' or " \
                      "'parameter: k, prior: uniform, lower: 0, upper: 10' (optionally parameter_scale: log10|ln, " \
                      "initial_value: x) (requires edition >= 2)"

            message = f"Parsing configuration key '{key}' on line {i}.\n"
            if fmt == '':
                message += f'{key} is not a valid configuration key.'
            else:
                message += f'{key} should be specified in the format {fmt}'

            raise PybnfError(f"Misconfigured config key '{line.strip()}' at line: {i}", message)

    d['models'] = models
    d['exp_data'] = exp_data
    return d


# The normalization transforms that take a single numeric argument, and the default the
# argument takes when omitted (ADR-0066, #479). ``floor 0.03`` is the paper's default.
_NORM_TRANSFORM_DEFAULT_ARG = {'floor': 0.03}


def parse_normalization_chain(s):
    """Parse a normalization value string into a canonical chain of transforms (ADR-0066, #479).

    A *chain* is a comma-separated, ordered list of transforms; each transform is a bare token
    (``peak``) or a token with a single numeric argument (``floor 0.03``). Returns either a bare
    ``str`` -- when the chain is a single argument-less token, so a legacy ``normalization = peak``
    / ``normalization x = peak`` round-trips byte-identically -- or a list whose elements are each
    a ``str`` (argument-less) or a ``(name, float)`` tuple (``('floor', 0.03)``). Transform-name
    validity is checked in config.py (which owns the "Invalid normalization type" message); this
    only enforces the ``<name> [<number>]`` shape and supplies a defaulted argument for a
    transform (``floor``) declared without one.
    """
    chain = []
    for part in s.split(','):
        toks = part.split()
        if not toks:
            raise PybnfError(f"Empty normalization transform in '{s.strip()}'",
                             "A normalization value is a comma-separated list of transforms, each "
                             "'<type>' or '<type> <number>' (e.g. 'floor 0.03, scale').")
        name = toks[0].lower()
        if len(toks) == 1:
            # A bare token; supply the default argument for a transform that takes one (floor).
            chain.append((name, _NORM_TRANSFORM_DEFAULT_ARG[name])
                         if name in _NORM_TRANSFORM_DEFAULT_ARG else name)
        elif len(toks) == 2:
            try:
                chain.append((name, float(toks[1])))
            except ValueError:
                raise PybnfError(
                    f"normalization transform '{part.strip()}' has a non-numeric argument",
                    f"The argument to normalization transform '{name}' must be a number, not "
                    f"'{toks[1]}'.")
        else:
            raise PybnfError(f"Could not parse normalization transform '{part.strip()}'",
                             "Each normalization transform is '<type>' or '<type> <number>' "
                             "(e.g. 'floor 0.03').")
    if len(chain) == 1 and isinstance(chain[0], str):
        return chain[0]      # single argument-less token -> bare string (backward-compatible)
    return chain


def parse_normalization_def(s):
    """
    Parse the complicated normalization grammar
    If the grammar is specified incorrectly, it will end up calling something invalid the normalization type or the
    exp file, and this error will be caught later.

    :param s: The string following the equals sign in the normalization key
    :return: What to write in the config dictionary: A string or a chain (list of transforms,
        ADR-0066) for the whole-fit form, or a dictionary {expfile: string} or
        {expfile: (string, index_list)} or {expfile: (string, name_list)} for the legacy per-file form
    """

    def parse_range(x):
        """Parse a string as a set of numbers like 10,"""
        result = []
        for part in x.split(','):
            if '-' in part:
                a, b = part.split('-')
                a, b = int(a), int(b)
                result.extend(range(a, b + 1))
            else:
                a = int(part)
                result.append(a)
        return result

    # The legacy per-file form is detected by a ':' (the type<->file separator); a chain never
    # contains one. Detect on a space-stripped copy but parse the chain from the original so a
    # transform's numeric argument ('floor 0.03') keeps its word boundary (ADR-0066).
    if ':' not in re.sub(r'\s', '', s):
        # Whole-fit chain: a bare token, a token+argument, or a comma-separated chain, applied
        # to every observable of every experiment.
        return parse_normalization_chain(s.strip())

    # Remove all spaces
    s = re.sub(r'\s', '', s)
    if ':' in s:
        # List of exp files
        res = dict()
        i = s.index(':')
        normtype = s[:i]
        explist = s[i+1:]
        exps = re.split(r',(?![^()]*\))', explist) # Dark magic: split on commas that aren't inside parentheses
        # Achievement unlocked: Use 16 punctuation marks in a row
        for e in exps:
            if e[0] == '(' and e[-1] == ')':
                # It's an exp in parentheses with column-wise specs
                pair = e[1:-1].split(':')
                if len(pair) == 1:
                    res[pair[0]] = normtype
                elif len(pair) == 2:
                    e, cols = pair
                    if re.match(r'^[\d,\-]+$', cols):
                        col_nums = parse_range(cols)
                        res[e] = (normtype, col_nums)
                    else:
                        col_names = cols.split(',')
                        res[e] = (normtype, col_names)
                else:
                    raise PybnfError(f"Parsing normalization key - the item '{e}' has too many colons in it")
            else:
                # It's just an exp
                res[e] = normtype
        return res
    else:
        # Single string for all
        return s
