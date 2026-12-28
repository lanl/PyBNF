"""The bngsim net-backend model: BngsimModel (ODE/SSA/PSA, scans, protocols).

Executes BNGL action lines in-process via the bngsim Simulator, including the
parameter_scan/bifurcate strategies and steady-state handling. Reads the bngsim
package + capability flags through the _runtime seam (ADR-0018).
"""


import ast
import concurrent.futures
import copy
import logging
import os
import re
from dataclasses import dataclass, field

import numpy as np

from . import _runtime
from ..data import Data, OutputSensitivities, stack_scan_sensitivities
from ..pset import NetModel
from ..printing import PybnfError
from .._seed import resolve_action_seed
from .._bngsim_seeding import (
    check_overridden_derived,
    check_seeding,
    declare_rows,
    derived_parameter_inputs,
    experiment_columns,
    live_parameters,
    seed_rows,
)
from .parsing import (
    _collapse_action_line_continuations,
    _parse_simulate_action,
    _parse_parameter_scan_action,
    _parse_bifurcate_action,
    _parse_set_parameter,
    _parse_set_concentration,
    _parse_set_concentration_expr,
    _parse_add_concentration,
    _is_reset_concentrations,
    _is_reset_parameters,
    _is_save_concentrations,
    _is_save_parameters,
    _snapshot_label,
)
from .expressions import (
    TOLERANCE_KEYS,
    action_flag,
    action_tolerance,
    _bngl_failure,
    _bngl_value,
    _eval_numeric,
    _eval_model_expression,
    _build_mutant_param_set,
    _parse_net_species_initializers,
    _parse_net_rhs_symbols,
    _net_param_definitions,
    _net_species_ic_seed_map,
    _intervention_expression_reads,
    _intervention_seed_row,
    _model_param_values,
)
from ..gradient.derivative import NotDifferentiable
from ..gradient.routing import IC
from .scan import (
    _with_sim_timeout,
    _resolve_scan_points,
    _SS_METHOD_PARITY,
    _SS_METHOD_NEWTON,
    _SS_SCAN_N_POINTS,
)
from .output import _write_saved_action_outputs
from .grid import describe_action, grid_refusal, scan_output_grid, simulate_output_grid
from .classification import (
    _normalize_action_method,
    _normalize_sim_timeout,
    _normalize_ss_method,
)


logger = logging.getLogger(__name__)


# A pristine engine per ``.net`` file, loaded on first use by the gradient path and never
# configured or run: ``{path: ((size, mtime_ns), Model, memo)}``, ``memo`` holding answers read
# off it. It is what the router's two backend
# questions are answered from, and the source of the seeding a re-derived initial state has
# (:meth:`BngsimModel._seed_template_engine`). Module scope, like the SBML backend's template
# cache, because a model is unpickled fresh on each worker.
_SEED_TEMPLATES = {}


@dataclass
class _SimulateActionState:
    """Mutable simulator state carried across the simulate() actions of one run.

    Both ``BngsimModel._execute_actions`` and ``._run_protocol`` walk a list of
    action lines, recreating the simulator when the method changes and tracking
    the running model time for ``continue=>1``. This bundles that shared state so
    the duplicated simulate() handling can live in one place
    (``_prepare_simulate_run``).

    ``carried_state`` mirrors bngsim's own "the persistent simulator was advanced
    by a prior ``run()`` with no reset since" notion (the gradient pre-equilibration
    seam, GH #210 / #457): ``True`` once a simulate has run on the current
    ``sim``, cleared by a ``resetConcentrations()`` (``model.reset()``) or a
    simulator (re)creation. On the gradient path it is the trigger for
    ``carry_sensitivities=True`` so the measurement phase's forward-sensitivity
    ICs are seeded from the equilibration steady-state sensitivity ``dx_ss/dθ``
    instead of zero (ADR-0052).

    ``carried_baseline`` is what a ``resetConcentrations()`` resets *to*. An unlabelled
    ``saveConcentrations()`` redefines the reset target to the live state, so once one
    has been taken of an advanced state, a later reset returns to a carried state rather
    than to the seed initial conditions -- and bngsim restores that state's ``dx/dθ``
    with it (#532). A hand-written block can make that sequence; the synthesized
    experiments no longer do, since a pre-equilibrated scan labels its snapshot (#830,
    ADR-0151). A labelled snapshot's own carried flag is kept beside it in the action loop.

    ``stopped_early`` says the carried state is the trigger row of a ``stop_if`` run, put back
    after the run (#1010) without the ``dx/dθ`` bngsim would carry: a sensitivity run (or scan)
    that carries it is refused rather than seeded from nothing. A snapshot keeps the flag of the
    state it saved (``stopped_baseline`` for the default slot), and a reset to it restores it.
    """
    sim: object
    method: str = 'ode'
    poplevel: object = None
    current_time: float = 0.0
    carried_state: bool = False
    carried_baseline: bool = False
    stopped_early: bool = False
    stopped_baseline: bool = False
    # The gradient path's record of the initial-condition seeding (pybnf._bngsim_seeding):
    # ``baseline_seed`` is what a fresh start from the reset target is seeded with -- read
    # before the save that made it, declared again after every reset back to it -- and
    # ``assigned`` / ``baseline_assigned`` the species an action gave a value of its own since
    # that start, whose seeding the assignment replaced. ``None`` off the gradient path.
    baseline_seed: object = None
    assigned: set = field(default_factory=set)
    baseline_assigned: set = field(default_factory=set)


@dataclass
class _SimulateRunPlan:
    """A parsed-and-prepared simulate() action, ready to hand to a simulator run.

    ``_prepare_simulate_run`` produces this; ``_run_prepared_simulate`` consumes
    it. The split lets ``_execute_actions`` record per-action info between the
    two steps (the protocol path skips that), without duplicating the parsing.
    """
    sim: object
    method: str
    suffix: str
    print_funcs: bool
    sample_times: object
    t_start: float
    t_end: float
    n_steps: int
    run_kwargs: dict
    stop_if: object
    stopped: bool = False     # set when the run stops early on its stop_if (#1010)


def _require_continuation_start(where, t_start, current_time):
    """Refuse a ``continue=>1`` whose explicit ``t_start`` is not the current model time.

    BNG2.pl aborts such an action ("t_start must equal current model time for continuation",
    ``BNGAction.pm``). bngsim would integrate on from the state the last run left and label it
    ``t_start``, so the run is the trajectory shifted in time, and appended to the output of its
    suffix it is scored as one (#1009 review). Compared at 15 significant digits, as the output
    grid check compares times (#872)."""
    if float('%.15g' % float(t_start)) == float('%.15g' % float(current_time)):
        return
    raise PybnfError(
        "%s continues the run before it (continue=>1) from t_start = %.15g, but the current "
        "model time is %.15g. BNG2.pl refuses this (t_start must equal the current model time "
        "for a continuation): the state carried over is the one at %.15g, so the run would be "
        "that trajectory relabelled. Omit t_start, or set it to %.15g."
        % (where, float(t_start), float(current_time), float(current_time),
           float(current_time)))


def _is_continuation(sim_params):
    """Whether a parsed ``simulate`` asks to continue the run before it (``continue=>1``), read
    as :meth:`BngsimModel._prepare_simulate_run` reads it."""
    return action_flag(sim_params.get('continue', 0), 'continue',
                       'The simulate action with suffix "%s"'
                       % sim_params.get('suffix', 'time_course'))


def _append_continued_run(previous, continued, suffix, model_name):
    """``previous`` with the rows of ``continued`` appended: the output BNG2.pl writes for a
    ``simulate`` with ``continue=>1`` under a suffix an earlier run of the same action list
    already wrote (#1009).

    BNG2.pl's ``run_network -x`` appends the continued trajectory to the existing file and does
    not repeat its starting point, which is the earlier run's last row, so that row is dropped
    when the continued run reports it. The forward-sensitivity tensors are appended the same
    way: a continued run carries ``dx/dtheta`` from the run before (``carry_sensitivities``), so
    the two are one trajectory's derivatives. Anything that would make the two not one
    trajectory -- different columns, a different sensitivity request, or a continued run that
    starts before the earlier one ended (BNG2.pl refuses a ``t_start`` other than the current
    model time) -- is refused rather than stitched."""
    headers = [previous.headers[i] for i in sorted(previous.headers)]
    if [continued.headers[i] for i in sorted(continued.headers)] != headers:
        raise PybnfError(
            "Model %s: the simulate with suffix '%s' and continue=>1 writes different columns "
            "from the run before it under that suffix, so the two cannot be appended into one "
            "output as BNG2.pl appends them. Give both the same print_functions setting, or "
            "give the continued run its own suffix." % (model_name, suffix))
    indvar = previous.indvar
    rows = np.asarray(continued.data, dtype=float)
    end = float(np.asarray(previous.data, dtype=float)[-1, previous.cols[indvar]])
    start = float(rows[0, continued.cols[indvar]]) if rows.shape[0] else end
    tolerance = 1e-9 * max(1.0, abs(end))
    if start < end - tolerance:
        raise PybnfError(
            "Model %s: the simulate with suffix '%s' and continue=>1 starts at %s = %g, before "
            "the run it continues ended (%g). BNG2.pl appends a continued run to that output "
            "only from the current model time, and refuses any other t_start."
            % (model_name, suffix, indvar, start, end))
    skip = 1 if rows.shape[0] and abs(start - end) <= tolerance else 0
    data = Data.from_columns(
        np.vstack([np.asarray(previous.data, dtype=float), rows[skip:]]), headers,
        indvar=indvar)
    before, after = previous.output_sensitivities, continued.output_sensitivities
    if before is None and after is None:
        return data
    if (before is None or after is None or before.selectors != after.selectors
            or list(before.param_names) != list(after.param_names)
            or list(before.ic_species) != list(after.ic_species)):
        raise PybnfError(
            "Model %s: the simulate with suffix '%s' and continue=>1 carries different forward "
            "sensitivities from the run before it under that suffix, so the two cannot be "
            "appended into one output." % (model_name, suffix))

    def joined(a, b):
        if a is None and b is None:
            return None
        return np.concatenate([a, b[skip:]], axis=0)

    data.output_sensitivities = OutputSensitivities(
        selectors=list(before.selectors), param_names=list(before.param_names),
        ic_species=list(before.ic_species), d_param=joined(before.d_param, after.d_param),
        d_ic=joined(before.d_ic, after.d_ic))
    return data


@dataclass
class _ScanSettings:
    """Resolved settings for one parameter_scan()/bifurcate() action.

    Produced by ``BngsimModel._resolve_scan_settings`` and consumed by the
    per-strategy ``_scan_*`` helpers, so the simulation branches read named
    fields instead of a dozen loose locals.
    """
    param_name: str
    t_start: float
    t_end: float
    suffix: str
    use_ss: int
    ss_method: str
    print_funcs: bool
    method: str
    poplevel: object
    scan_seed: object
    sample_times: object
    reset_conc: bool
    points: object
    concentration_overrides: dict
    timeout: object
    scan_timeout: object
    scan_eval_timeout: object
    # The scan's stop_if, and the step count of each point's simulate, whose output times are
    # where it is checked (None, and the 2-point run, without one; #1005 review).
    stop_if: object = None
    stop_steps: int = 1


@dataclass
class _SensitivityRequest:
    """The forward-sensitivity request that activates a model's gradient path.

    Set by :meth:`BngsimModel.enable_output_sensitivities` (#385/#447); ``None``
    on the scalar path. ``params`` are native model parameter ids routed to
    ``Simulator(sensitivity_params=)`` and ``ic`` are species initial values
    routed to ``Simulator(sensitivity_ic=)`` (the routing lists themselves are
    populated by #448). Native parameter space throughout -- no transform here.
    """
    params: list   # native model parameter ids -> sensitivity_params
    ic: list       # species initial-value names -> sensitivity_ic


def _engine_species_name(model, name):
    """The name bngsim lists for the network species ``name``.

    The network file writes a fixed species with a ``$`` (``$A()``, ``@c::$A()``), and that is
    the name PEtab's mapping table, and so an imported job, uses. bngsim accepts either spelling
    when it sets an amount, but lists the species without the ``$``, and the gradient path
    looks the name up in that list and in the seed rows keyed by it. A name in neither form is
    returned unchanged, for the caller's own refusal."""
    names = model.species_names
    if name in names:
        return name
    bare = name.replace('$', '', 1)
    return bare if bare != name and bare in names else name


def _save_parameters(model):
    """A snapshot of ``model``'s parameters for :func:`_restore_parameters` (BNG
    ``saveParameters``): ``[(name, value, tracks_its_expression)]`` for every parameter the
    model declares.

    bngsim's own synthesized slots (``param_is_internal``: a function's evaluated value, an
    SBML compartment's load size) are left out: they are not parameters a BNGL action sets, and
    BioNetGen's snapshot keeps only ``Constant`` and ``ConstantExpression`` parameters
    (``ParamList::copyConstant``). Whether a derived parameter tracks its defining expression
    is recorded with its value, because a ``setParameter`` on it overrides the expression
    (bngsim #188) and a reset has to lift that override, not pin the value."""
    return [(name, model.get_param(name), bool(tracks))
            for name, internal, tracks in zip(
                model.param_names, model.param_is_internal, model.param_is_expression)
            if not internal]


def _initial_parameter_snapshots(model, action_lines):
    """The parameter snapshots an action loop starts with: the default slot holds the
    parameters the run was given, so a ``resetParameters()`` with no ``saveParameters()``
    before it returns there. Taken only when some unlabelled ``resetParameters()`` could read
    it, so a model that never resets its parameters that way pays nothing per evaluation."""
    for action_line in action_lines:
        line = _collapse_action_line_continuations(action_line).strip()
        if (line and not line.startswith('#') and _is_reset_parameters(line)
                and _snapshot_label(line) is None):
            return {None: _save_parameters(model)}
    return {}


def _restore_parameters(model, snapshot, model_name):
    """Put back a :func:`_save_parameters` snapshot (BNG ``resetParameters``, #830).

    BioNetGen restores the whole constant parameter list, expressions included, so a derived
    parameter reads its primaries again afterwards. Here a primary -- or a derived parameter
    that was already overridden when the snapshot was taken -- gets its saved value back. A
    derived parameter that was tracking its expression is re-attached: once its inputs are
    restored, writing the value the expression then gives lifts an override a later
    ``setParameter`` put on it (bngsim #188). Written before its inputs, the same value would
    pin it instead, so the primaries go first and the derived parameters are rewritten until
    every one tracks again (one that reads another derived one can need a second pass).

    Only what differs from the snapshot is written. A parameter that cannot be put back raises:
    the experiments after it would otherwise run under the wrong value."""
    def current():
        return {name: (value, bool(tracks)) for name, value, tracks in zip(
            model.param_names, (model.get_param(n) for n in model.param_names),
            model.param_is_expression)}

    def write(name, value):
        try:
            model.set_param(name, value)
        except Exception as exc:
            raise PybnfError(
                "Model %s: resetParameters could not restore parameter %s to %r (%s), so the "
                "actions after it would run under a value an earlier action set."
                % (model_name, name, value, exc)) from exc

    now = current()
    derived = []
    for name, value, tracks in snapshot:
        if tracks:
            derived.append((name, value))
        elif now[name] != (value, False):
            write(name, value)
    for _ in range(len(derived)):
        now = current()
        pinned = [(name, value) for name, value in derived if not now[name][1]]
        if not pinned:
            break
        for name, value in pinned:
            write(name, value)
    now = current()
    wrong = [name for name, value, tracks in snapshot if now[name] != (value, tracks)]
    if wrong:
        raise PybnfError(
            "Model %s: resetParameters could not restore parameter(s) %s to their saved values "
            "and definitions, so the actions after it would run under values an earlier action "
            "set." % (model_name, ', '.join(wrong)))


def _attach_codegen(engine_model):
    """Build the model's compiled ODE right-hand side once, for ``engine_model`` and its clones.

    Returns the artifact (a compiled library's path, or the C source under bngsim's
    MIR JIT backend), or ``""`` when codegen is disabled or the build failed.

    bngsim keeps the artifact for the model a ``Simulator`` was built for, and
    ``Model.clone()`` carries it, so the ``Simulator`` of every per-evaluation clone
    inherits it without being asked (ADR-0148). Building the ``Simulator`` here also
    derives the engine model's analytical Jacobian once, which the clones inherit too.
    What this replaced asked for codegen on every construction instead, and since
    lanl/bngsim#803 each such request recomputes bngsim's structural cache key: about
    90 ms per ``Simulator`` at 3,749 reactions and 1.4 s at 58,276. It also went
    through ``bngsim.prepare_codegen`` and ``net_path``, both deprecated there.

    The artifact is read off the ``Simulator``, never off ``engine_model``. Where bngsim
    keeps it for the clones differs between its two engines: today's writes it on the
    model it is given, and the held engine (``Simulator(switches="held")``,
    lanl/bngsim#1781) on a copy of its own, leaving that model's attributes empty. Read
    there, a model that had been compiled looked as if it had not, and every plain run
    asked for the interpreter. The ``Simulator`` has the artifact on both. Its two
    attributes are read without a default, so that a bngsim without them stops here
    rather than running every simulation slower and saying nothing.

    Only a plain run inherits. A plain right-hand side reads parameter values at run
    time, so one artifact serves every clone whatever it overrides. A sensitivity run
    asks for codegen outright instead (:meth:`BngsimModel._codegen_kwargs`), so bngsim
    rebuilds against the model as it stands: a condition that overrides a derived
    parameter must not inherit a sensitivity right-hand side compiled for the base
    condition (lanl/bngsim#708).
    """
    if os.environ.get('PYBNF_NO_CODEGEN') or os.environ.get('BNGSIM_NO_CODEGEN'):
        return ""
    try:
        sim = _runtime.bngsim.Simulator(engine_model, method='ode', codegen=True)
    except Exception as exc:
        logger.warning("Codegen compilation failed (%s); falling back to interpreted ODE RHS (slower)", exc)
        return ""
    return sim._codegen_so_path or sim._codegen_c_source


# One token of a stop condition that bngsim (Python) and run_network (BNGL) read alike.
_STOP_TOKEN = re.compile(
    r'\s*(?:(?P<num>(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)|(?P<name>[A-Za-z_]\w*)'
    r'|(?P<cmp><=|>=|==|!=|<|>)|(?P<op>[-+*/()]))')


def _stop_condition_problem(condition, observables):
    """Why bngsim would read ``condition`` differently from run_network, or ``None``."""
    pos, comparisons = 0, 0
    while condition[pos:].strip():
        match = _STOP_TOKEN.match(condition, pos)
        if match is None:
            return 'uses %r, which bngsim reads as Python' % condition[pos:].strip()[:12]
        pos = match.end()
        if match.group('num') is not None and re.match(r'0\d', match.group('num')):
            return 'writes %s with a leading zero, which Python cannot read' % match.group('num')
        name = match.group('name')
        if name is not None and name not in observables:
            return 'reads %s, which is not an observable' % name
        if match.group('cmp') is not None:
            comparisons += 1
    if comparisons > 1:
        return 'chains comparisons, which Python and BNGL group differently'
    return None


#: What :func:`_stop_condition_at_output_steps` rewrites: arithmetic and comparisons over names,
#: with each constant a real number (checked apart, as ``ast.Constant`` also holds ``None``,
#: ``True`` and ``1j``). ``**`` is left out: it is the one operator here whose value over real
#: numbers can be complex (``(0-1)**0.5``).
_REAL_ARITHMETIC = (ast.Expression, ast.Compare, ast.BinOp, ast.UnaryOp, ast.Name,
                    ast.expr_context, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.FloorDiv,
                    ast.cmpop, ast.USub, ast.UAdd)


def _stop_condition_at_output_steps(condition):
    """``condition`` written as ``(condition) != 0``, which bngsim asks at the output steps alone
    and reads as run_network reads the condition.

    run_network stops a run at an output step, and reads a comparison as 1 or 0 and a number as
    met where it is nonzero, NaN included (``500-Atot`` from Atot = 1000 stops at t = 0).
    bngsim 0.19 also ends an ODE run where a condition of the form ``lhs < rhs`` (``<=``,
    ``>``, ``>=``), or a number, starts to hold between two output steps, with a last row at
    that crossing (lanl/bngsim#2018): ``Atot<500`` stopped at t = 6.93 where BNG2.pl stops at
    7. And since 0.18 bngsim reads a number as met only where it is > 0 (lanl/bngsim#1509). A
    comparison by ``!=`` is asked at the output steps alone and gives a truth value, which
    every bngsim reads as itself, so the handed form stops the run at the first output step at
    which run_network reads the condition as met, wherever numpy can evaluate the condition.
    (run_network can stop rows before that one: :meth:`BngsimModel._settle_after_run`.) The
    result's label keeps the condition as written; bngsim's own warnings and errors quote the
    handed form.

    Only arithmetic and comparisons over names and real numbers are rewritten. Any other
    condition is handed over as written, as on main: one that is not Python, and one that
    holds a tuple (``()``), ``None``, a complex or boolean constant (``1j`` with an observable
    named ``j``), ``**``, a call or ``not``. Each of these can read as something else once
    wrapped: ``(()) != 0``, ``(None) != 0`` and ``((0-1)**0.5) != 0`` are True, where bngsim
    0.18 and later refuse a value that is not a truth value or a real number. (BNG2.pl
    refuses ``**`` in any case, so there is no row of its to match.)

    The condition is wrapped without its redundant outer parentheses, so that a condition at
    Python's nesting limit (200 pairs around ``Atot<500``) is not taken past it. A wrapped form
    Python still cannot read (the nesting is inside the condition) is not handed over: the
    condition is, as written, as on main.
    """
    try:
        tree = ast.parse(condition, mode='eval')
    except SyntaxError:
        return condition
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant):
            real = isinstance(node.value, (int, float)) and not isinstance(node.value, bool)
        else:
            real = isinstance(node, _REAL_ARITHMETIC)
        if not real:
            return condition
    wrapped = '(%s) != 0' % (ast.get_source_segment(condition, tree.body) or condition)
    try:
        ast.parse(wrapped, mode='eval')
    except (SyntaxError, RecursionError, MemoryError):
        return condition
    return wrapped


# The species a setConcentration or addConcentration action names (its first, quoted argument).
_SPECIES_ACTION = re.compile(r'\s*(setConcentration|addConcentration)\s*\(\s*["\']([^"\']+)["\']')

class BngsimModel(NetModel):
    """In-process simulation model using the optional bngsim engine."""

    # Gradient path (#385/#447): None on the scalar path, a _SensitivityRequest
    # once enable_output_sensitivities() activates forward sensitivities. A class
    # attribute (not only an __init__ assignment) so the scalar path stays intact
    # for instances built via object.__new__ (test fakes, pickling).
    _sensitivity_request = None

    # Per-action sensitivity gate (#475): on the gradient path only an action
    # whose output is a SCORED gradient target needs forward sensitivities. An
    # incidental/unscored action -- a stochastic (ssa/nfsim) diagnostic, or a
    # carried-state pre-equilibration parameter_scan (#474) -- carries none, so it
    # runs on the ordinary path and neither computes a wasted sensitivity tensor
    # nor aborts the whole fit at a guard it can never satisfy. ``_scored_suffixes``
    # is the model's scored full-suffix set (set_scored_suffixes, from exp_data);
    # ``_sensitivity_offset`` is this instance's suffix offset (a mutant's suffix,
    # '' for the base) folded onto an action's own suffix to key that set;
    # ``_current_action_suffix`` names the action being prepared. All three are
    # class attributes so an unset (``None``) scored set falls back to the historical
    # all-actions-bearing behavior (any pre-#475 caller of enable_output_sensitivities).
    _scored_suffixes = None
    _sensitivity_offset = ''
    _current_action_suffix = None
    # A condition copy's free-parameter names (:meth:`_fitted_parameter_names`); ``None`` on the
    # base model, whose ``param_set`` is the fit vector itself.
    _free_parameter_names = None
    # ``{condition suffix: (params, ic)}``: the columns each condition's route reads
    # (:meth:`set_experiment_columns`). ``None`` compares a run on the whole request.
    _experiment_columns = None

    # Transient per-scan sensitivity accumulator (#476): a gradient-supporting scan
    # strategy (reset-to-seed parity steady-state or independent dose-response) fills
    # this with the per-dose-point OutputSensitivities during ``_run_parameter_scan``,
    # which then stacks them onto the scan Data and clears it. A class attribute (like
    # ``_current_action_suffix``) so an object.__new__ instance is safe; set and read
    # synchronously within one scan, never pickled.
    _pending_scan_sens = None

    # The ids the ODE right-hand side reads (ADR-0097), parsed from the .net at build time.
    # A class attribute for the same reason as the request above: an instance built via
    # object.__new__ answers "cannot say", which keeps every parameter axis -- the safe
    # direction, since only a stated absence may drop one.
    _net_rhs_symbols = None

    # ``{parameter id: defining expression}`` from the .net parameters block, so a
    # mid-protocol intervention's own ∂x(0)/∂θ can be differentiated through the derived
    # ids it is written over (#532). Empty on an instance built via object.__new__: no
    # definitions known means no chaining, which under-reaches rather than mis-reaches.
    _net_param_definitions = {}

    def __init__(self, name, acts, suffs, mutants, ls=None, nf=None, source_dir=None, protocol=None,
                 save_files=False):
        super().__init__(
            name,
            acts,
            suffs,
            mutants,
            ls=ls,
            nf=nf,
            source_dir=source_dir,
        )
        if not _runtime.BNGSIM_AVAILABLE:
            raise RuntimeError('bngsim is not available')
        self._protocol = protocol or []
        self.save_files = save_files

        self._net_species_initializers = _parse_net_species_initializers(
            self.netfile_lines
        )
        self._net_rhs_symbols = _parse_net_rhs_symbols(self.netfile_lines)
        self._net_param_definitions = _net_param_definitions(self.netfile_lines)
        if nf is not None:
            self._net_path = nf
            self._engine_model = _runtime.bngsim.Model.from_net(nf)
            self._codegen_so = _attach_codegen(self._engine_model)
            self._refuse_unmatched_species(list(acts) + list(self._protocol))
            self._refuse_unreadable_stop_conditions(list(acts) + list(self._protocol))
        elif ls is not None:
            raise ValueError('BngsimModel requires nf so the .net path is stable')
        else:
            raise ValueError('Must provide nf')

    def _refuse_unmatched_species(self, action_lines):
        """Refuse a setConcentration or addConcentration whose species bngsim cannot find.

        BNG2.pl finds the species such an action names as a pattern, so ``A(y,x)`` finds
        ``A(x,y)`` and ``EGF`` finds ``EGF()``. bngsim matches the name exactly. Such an action
        used to be logged as a warning and skipped when it ran, so the model ran from the wrong
        amounts with no error (#1051). Refusing it here, when the bridge is built, sends the
        model to BNG2.pl under ``bngl_backend = auto``, and stops the run under an explicit
        ``bngl_backend = bngsim``.
        """
        names = set(self._engine_model.species_names)
        for line in action_lines:
            text = _collapse_action_line_continuations(str(line)).strip()
            match = _SPECIES_ACTION.match(text)
            if match is None:
                continue
            # bngsim lists a fixed species without the $ the network file writes, and accepts
            # it either way.
            species = match.group(2)
            if species in names or species.replace('$', '', 1) in names:
                continue
            raise PybnfError(
                'Model %s: %s names the species %s, which is not in the network under that name. '
                'BNG2.pl matches it as a pattern, but bngsim needs the name exactly as the '
                'network file writes it. Write the species as it appears in the .net file, or '
                'run the model with bngl_backend = bionetgen.' % (self.name, text, species))

    def _refuse_unreadable_stop_conditions(self, action_lines):
        """Refuse a stop_if that bngsim would not read as run_network reads it.

        run_network evaluates a stop condition as an expression over the model (``^`` a power,
        parameters and functions available). bngsim compiles it as Python and binds only the
        observables, species and ``time`` at each row; a row it cannot evaluate is logged at
        debug level and passed over. So ``Atot<exp(3.45)`` or ``Atot<N0/3`` never fired, and
        the run went on to t_end with no error (#1051). Only a condition over observables,
        numbers, arithmetic and one comparison reads the same in both (BNG2.pl refuses
        ``time``), so anything else is refused here: under ``bngl_backend = auto`` the model
        then runs on BNG2.pl.
        """
        observables = set(self._engine_model.observable_names)
        for line in action_lines:
            text = _collapse_action_line_continuations(str(line)).strip()
            for parse in (_parse_simulate_action, _parse_parameter_scan_action,
                          _parse_bifurcate_action):
                params = parse(text)
                if params is None or params.get('stop_if') is None:
                    continue
                condition = str(params['stop_if']).strip().strip('"').strip("'")
                problem = _stop_condition_problem(condition, observables)
                if problem is not None:
                    raise PybnfError(
                        'Model %s: the stop_if condition "%s" %s. bngsim evaluates a stop '
                        'condition over the observables alone, as Python, and passes over a row '
                        'it cannot evaluate, so the run would not stop where BNG2.pl stops it.'
                        % (self.name, condition, problem),
                        hint='Write the condition over observables and numbers, or run the '
                             'model with bngl_backend = bionetgen.')

    def copy_with_param_set(self, pset):
        """Return a shallow copy with a cloned engine model and new PSet."""
        newmodel = copy.copy(self)  # clones the engine model (__copy__)
        newmodel._protocol = self._protocol
        newmodel.param_set = pset
        return newmodel

    def _resolve_action_seed(self, *, explicit_seed, action_index, suffix, method):
        """Apply the stochastic_seed policy to one stochastic action.

        Returns the seed integer to pass to bngsim, or None to delegate to
        bngsim's own randomization.
        """
        seed_value, overridden, policy = resolve_action_seed(
            self, explicit_seed=explicit_seed, action_index=action_index,
            suffix=suffix, method=method)
        if overridden:
            logger.debug(
                "BngsimModel %s action #%d (suffix=%r): overrode explicit BNGL "
                "seed=%s under stochastic_seed=%s",
                self.name, action_index, suffix, explicit_seed, policy,
            )
        return seed_value

    def enable_output_sensitivities(self, *, params=None, ic=None):
        """Activate the gradient path: request forward sensitivities ∂g/∂θ.

        Routes ``params`` (native model parameter ids) to
        ``Simulator(sensitivity_params=)`` and ``ic`` (species initial-value
        names) to ``Simulator(sensitivity_ic=)`` at every subsequent ODE run,
        carrying the resulting tensor onto each simulated :class:`Data`. The
        routing lists themselves come from #448; this method only stores them.

        Gates on the backend capability (#447): a build without forward output
        sensitivities refuses here with an actionable message rather than letting
        a gradient-based fit start and fail deep in the backend. The version floor
        is unaffected -- scalar (metaheuristic) fits never call this.
        """
        if not _runtime.BNGSIM_HAS_OUTPUT_SENS:
            reason = _runtime.feature_missing_reason('output_sensitivities')
            raise PybnfError(
                "Gradient-based fitting needs forward output sensitivities, which "
                "this bngsim build does not provide (%s). Install a bngsim build "
                "with the 'output_sensitivities' feature, or run a gradient-free "
                "fit." % (reason or 'feature unavailable')
            )
        too_old = _runtime.gradient_floor_problem()
        if too_old:
            raise PybnfError(
                "Gradient-based fitting is not supported here: %s. Upgrade bngsim, or run a "
                "gradient-free fit." % too_old)
        self._sensitivity_request = _SensitivityRequest(
            params=list(params or []), ic=list(ic or []),
        )
        self._experiment_columns = None

    def set_experiment_columns(self, columns):
        """Record ``{condition suffix: (params, ic)}``, the columns each condition's route reads
        (:func:`pybnf.gradient.routing.apply_routings`). The run-time checks compare a run with
        its route on the running condition's columns only (:meth:`_experiment_request`)."""
        self._experiment_columns = dict(columns)

    def _experiment_request(self):
        """``(params, ic)``: the requested columns this instance's condition reads -- its mutant
        suffix is :attr:`_sensitivity_offset` (:func:`pybnf._bngsim_seeding.experiment_columns`)."""
        return experiment_columns(self._sensitivity_request, self._experiment_columns,
                                  self._sensitivity_offset)

    def analytic_sens_rhs_status(self):
        """What this model's forward sensitivities will actually run on (#606).

        Returns a :class:`~pybnf._bngsim_caps.SensRhsStatus`: the tri-state verdict,
        the evidence that reached it, and whatever bngsim said about *why* while the
        Simulator was being built. ``None`` verdict on the scalar path -- there are no
        sensitivities to be on either path of.

        The Simulator built here is the same one an ODE action builds
        (:meth:`_execute_actions`' opening construction, with no action suffix resolved
        yet, which is the sensitivity-bearing case), so the artifact read is about the
        artifact this fit installs. It asks for the whole request rather than the wildtype's
        own columns: one sensitivity right-hand side serves every column, and a wildtype
        whose route reads none requests none (#1002), which would leave nothing to probe.
        """
        if self._sensitivity_request is None:
            return _runtime.SensRhsStatus(
                None, 'this model has no sensitivity request', [], 0)
        req = self._sensitivity_request
        self._current_action_suffix = None
        whole = {}
        if req.params:
            whole['sensitivity_params'] = list(req.params)
        if req.ic:
            whole['sensitivity_ic'] = list(req.ic)
        return _runtime.probe_sens_rhs(
            lambda: _runtime.bngsim.Simulator(
                self._engine_model, method='ode',
                **self._codegen_kwargs(sensitivities=bool(whole)), **whole),
            columns=len(req.params or ()) + len(req.ic or ()))

    def set_scored_suffixes(self, suffixes):
        """Record which output suffixes are scored gradient targets (#475).

        On the gradient path only a SCORED action's output needs forward
        sensitivities; an incidental/unscored action -- a stochastic (ssa/nfsim)
        diagnostic, or a carried-state pre-equilibration ``parameter_scan`` (#474)
        -- runs sensitivity-free so it neither computes a wasted tensor nor aborts
        the fit at a differentiability guard it can never satisfy. ``suffixes`` is
        the model's ``exp_data`` mapping (or any iterable of scored *full*
        suffixes -- a mutant's own suffix is folded in per-instance via
        :attr:`_sensitivity_offset`, so pass the full set once for the base model
        and every mutant copy shares it). Set by the gradient optimizer's
        ``_setup_gradient_path`` before the model scatter, so it rides the pickle
        to the workers alongside the sensitivity request.
        """
        self._scored_suffixes = set(suffixes)

    def _action_bears_sensitivities(self):
        """Whether the action currently being prepared is a scored gradient target.

        The per-action half of the #475 gate: an action carries forward
        sensitivities only on the gradient path (``_sensitivity_request`` active)
        AND when its output suffix (with this instance's mutant offset) is in the
        scored set. The scalar path returns ``False`` -- no action bears
        sensitivities there, so a carried-state scan runs unguarded exactly as
        before. On the gradient path a scored set that is unknown, or a current
        suffix not yet resolved, returns ``True`` (bearing), so any path that
        activates the request without declaring scored suffixes keeps the
        historical all-actions-bearing behavior.
        """
        if self._sensitivity_request is None:
            return False
        scored = self._scored_suffixes
        if scored is None:
            return True
        suffix = self._current_action_suffix
        if suffix is None:
            return True
        return (suffix + self._sensitivity_offset) in scored

    @property
    def has_discrete_events(self):
        """True iff the engine model contains state-jumping discrete events (#461/#536).

        A discrete event reinitialises the integrator state discontinuously, so a
        forward-sensitivity vector carried across it is right only if the solver
        applies the event's own jump at each fire. bngsim originally did not, and
        refused sensitivities on any event-bearing model rather than return stale
        derivatives (bngsim GH #205); the gradient path reads this property as its
        pre-flight differentiability gate
        (:meth:`GradientOptimizer._require_differentiable_dynamics`) so that refusal
        arrives **up front**, with an actionable "use a metaheuristic job_type"
        message, instead of at the first sensitivity-bearing ``simulate()``. bngsim
        now applies the jump and refuses only the subclasses it cannot cross, so on a
        build :data:`~pybnf._bngsim_caps.BNGSIM_HAS_EVENT_SENS` reports (a published
        capability since #558, not a version compare) the gate no longer fires and
        this property only documents the structure.

        Only true state-jumping events are counted (the engine core's ``n_events``).
        Discontinuity triggers -- forcing pulses / piecewise-time dosing schedules --
        break the integrator step but do not jump state, so sensitivities through
        them stay valid and are intentionally not counted. ``False`` when the engine
        model or its event count is unavailable (an older/stub backend), so the gate
        never blocks on a missing signal.
        """
        core = getattr(self._engine_model, '_core', None)
        return bool(getattr(core, 'n_events', 0))

    def backend_ic_sensitivity(self):
        """``{species: {param: d(x(0))/d(param)}}`` the backend will seed the run with (#537).

        The reader for lanl/bngsim#155. ``output_sensitivities(axis='parameter')`` is the
        **total** derivative,

            d_param[p] = (right-hand-side path) + sum_k (d(x_k(0))/dp) * d_ic[x_k]

        so any seeding reported here is *already inside* a parameter's own axis, and the router
        must add an initial-condition term only for a ``(species, param)`` pair reported
        **absent**. A present entry whose value is ``0.0`` means seeded with a coefficient that
        vanishes at this state, which is not the same as absent and must not drop a column the
        fit needs at another point.

        Answered from model structure alone -- no simulation -- so the routing can be built once
        at setup. It is read off a pristine engine loaded from the ``.net`` file
        (:meth:`_seed_template_engine`), not off this model's own engine, which an evaluation
        configures and runs; every run model is then held to the same answer
        (:mod:`pybnf._bngsim_seeding`). ``None`` when the backend cannot say, which the router
        refuses rather than guessing at.
        """
        memo = self._seed_template_memo()
        if memo is not None and 'rows' in memo:
            rows = memo['rows']
        else:
            model = self._seed_template_engine()
            if model is None:
                model = self._engine_model
            try:
                rows = seed_rows(model)
            except Exception:                               # pragma: no cover - defensive
                return None
            if memo is not None:
                memo['rows'] = rows
        return None if rows is None else {s: dict(r) for s, r in rows.items()}

    def backend_live_parameters(self):
        """The derived parameters the backend holds live (``param_is_expression``), read off the
        same pristine engine as :meth:`backend_ic_sensitivity`. The router's second backend
        question (:func:`pybnf.gradient.routing.classify_bound_id`); the ``.net`` seed map names
        species initial conditions only, so on this backend it never changes a route."""
        model = self._seed_template_engine()
        if model is None:
            model = self._engine_model
        return live_parameters(model)

    def _seed_template_engine(self):
        """A pristine engine for this model's ``.net`` file: loaded, never configured, never run.

        One per file per process (:data:`_SEED_TEMPLATES`), keyed on the file's size and
        modification time so a regenerated network is reloaded. ``None`` for an instance with no
        ``.net`` path (a test double built via ``object.__new__``)."""
        entry = self._seed_template_entry()
        return None if entry is None else entry[1]

    def _seed_template_memo(self):
        """Answers read off the pristine engine, kept with it (they cannot change while the
        file does not); ``None`` without a ``.net`` path."""
        entry = self._seed_template_entry()
        return None if entry is None else entry[2]

    def _seed_template_entry(self):
        path = getattr(self, '_net_path', None)
        if not path:
            return None
        try:
            stat = os.stat(path)
            stamp = (stat.st_size, stat.st_mtime_ns)
        except OSError:
            stamp = None
        cached = _SEED_TEMPLATES.get(path)
        if cached is not None and cached[0] == stamp:
            return cached
        entry = (stamp, _runtime.bngsim.Model.from_net(path), {})
        _SEED_TEMPLATES[path] = entry
        return entry

    def _seed_rows_matter(self, per_action=False):
        """Whether the run reads parameter-axis sensitivity columns, so that its
        initial-condition seeding has to be the one the routing was built on.

        ``per_action`` additionally asks whether the action being prepared bears
        sensitivities (#475): an unscored scan's points need no seeding declared, and must not
        be refused for an intervention whose derivative they never use."""
        req = self._sensitivity_request
        if req is None or not req.params:
            return False
        return self._action_bears_sensitivities() if per_action else True

    def _fresh_seed_rows(self, model):
        """``{species: {param: ∂x(0)/∂param}}`` a fresh copy of this network at ``model``'s
        current parameter values would be seeded with -- bngsim's own parameter graph.

        ``model`` itself cannot always say: once a ``save_concentrations()`` has made its
        baseline a captured state, bngsim >= lanl/bngsim#982 no longer seeds from the
        parameters at all, and a scan point is a clone of exactly such a model. So the answer is
        read off a clone of the pristine engine given the same parameter state -- the same
        values, and the same derived parameters overridden -- which is what PyBNF's own
        re-derivation of the initial conditions (:meth:`_sync_species_initial_concentrations`)
        reproduces."""
        template = self._seed_template_engine()
        if template is None:
            raise PybnfError(
                "Model %s: the gradient path needs the network's initial-condition seeding at "
                "this evaluation's parameter values, and this model has no .net file to read "
                "it from." % self.name)
        twin = template.clone()
        twin_live = live_parameters(twin) or frozenset()
        model_live = live_parameters(model) or frozenset()
        internal = getattr(model, 'param_is_internal', None) or [False] * len(model.param_names)
        overridden = []
        for name, is_internal in zip(model.param_names, internal):
            if is_internal:
                continue
            if name in twin_live:
                if name not in model_live:
                    overridden.append(name)
                continue
            value = model.get_param(name)
            if twin.get_param(name) != value:
                twin.set_param(name, value)
        # After the primaries, so each is overridden against the same inputs it was in ``model``.
        for name in overridden:
            twin.set_param(name, model.get_param(name))
        return seed_rows(twin)

    def _route_seed_pairs(self, params):
        """The ``(species, param)`` initial-condition seeds the router decided on for the
        parameter columns ``params``: the pairs this model's seed map lists for them
        (:func:`pybnf.gradient.routing.classify_bound_id`). Only these are compared at run time,
        since a derived parameter an action overrides legitimately changes which other species
        bngsim chains through it."""
        params = tuple(params or ())
        memo = self._seed_template_memo()
        key = ('route pairs', params)
        if memo is not None and key in memo:
            return memo[key]
        _, _, seed_map = self.sensitivity_entity_namespace()
        pairs = set()
        for p in params:
            seeds = seed_map.get(p)
            if isinstance(seeds, str):
                pairs.add((seeds, p))      # the #511 shorthand: one bare species seed
            elif seeds:
                pairs.update((s.key, p) for s in seeds if s.target == IC)
        pairs = frozenset(pairs)
        if memo is not None:
            memo[key] = pairs
        return pairs

    def _check_run_seeding(self, model, assigned, where):
        """Refuse a fresh-start sensitivity run whose seeding is not the routing's
        (:func:`pybnf._bngsim_seeding.check_seeding`). ``assigned`` are species an action gave a
        value of its own since the state the run starts from."""
        if not self._seed_rows_matter():
            return
        params, _ = self._experiment_request()
        if not params:
            return
        expected = self.backend_ic_sensitivity()
        if expected is None:
            return
        check_seeding(model, expected, params,
                      model_name=self.name, where=where, pairs=self._route_seed_pairs(params),
                      exempt_species=assigned)

    def derived_parameter_inputs(self):
        """``{derived parameter: every parameter it reads}``, off the same pristine engine as
        :meth:`backend_ic_sensitivity` (:func:`pybnf._bngsim_seeding.derived_parameter_inputs`)."""
        model = self._seed_template_engine()
        if model is None:
            model = self._engine_model
        return derived_parameter_inputs(model)

    def _check_overridden_derived(self, model, where, also_overridden=()):
        """On a bngsim build that differentiates through an overridden derived parameter,
        refuse a run that overrides one a requested parameter feeds -- a fitted value, a
        condition, a mid-protocol ``setParameter``, or a scan of one
        (:func:`pybnf._bngsim_seeding.check_overridden_derived`). Checked before every
        sensitivity-bearing run, carried or not, because a ``setParameter`` between two runs is
        enough."""
        if not self._seed_rows_matter() or _runtime.sensitivity_follows_derived_overrides():
            return
        params, _ = self._experiment_request()
        if not params:
            return
        check_overridden_derived(model, self.backend_live_parameters(),
                                 self.derived_parameter_inputs(),
                                 params, model_name=self.name,
                                 where=where, also_overridden=also_overridden,
                                 rhs_symbols=self.ode_rhs_symbols())

    def sensitivity_entity_namespace(self):
        """The bind-by-id namespaces the gradient router classifies free parameters against (#448).

        Returns ``(param_values, species_initializers, ic_seed_map)``:

        * ``param_values`` -- the model's ``begin parameters`` namespace mapped to its current
          values (the engine's ``param_names``): the kinetic/global ids a free parameter binds
          to via ``set_param`` and thus routes to ``Simulator(sensitivity_params=)``, plus the
          environment a point-dependent seed derivative is evaluated in (#530);
        * ``species_initializers`` -- the ``(species, initial-expr)`` pairs
          (``_parse_net_species_initializers``); a free parameter that is a species' bare
          initial-value expression binds to ``Simulator(sensitivity_ic=)`` keyed by the
          species (an IC parameter is absent from the ODE RHS, so the parameter axis is zero);
        * ``ic_seed_map`` -- ``{model parameter -> SeedTerms}``, the species initial values
          each parameter seeds and the ``d(IC)/d(parameter)`` of each
          (``_net_species_ic_seed_map``), so the router can route a free parameter a condition
          assigns to that parameter onto those IC axes (a per-condition estimated initial
          condition, ADR-0076, #511/#530); a non-routable seed maps to ``None``.

        This is the only model coupling :mod:`pybnf.gradient.routing` needs, so the routing
        core stays backend-agnostic. No simulation -- all three are known at build time.
        """
        param_values = _model_param_values(self._engine_model)
        species_initializers = list(self._net_species_initializers)
        return (param_values, species_initializers,
                _net_species_ic_seed_map(species_initializers, param_values))

    def ode_rhs_symbols(self):
        """The ids the ODE right-hand side reads (``_parse_net_rhs_symbols``), for the router.

        The gradient router uses this only to *permit* dropping a pure initial-value seed's
        own ``sensitivity_params`` axis: an id absent from this set and seeding nothing but
        species initial conditions has no separate right-hand-side path on that axis, which
        would otherwise duplicate the seeding its ``ic`` axis carries (#537). Absence alone never
        drops an axis (ADR-0097, #535). The SBML
        backend's method documents the same contract. Read off the ``.net``
        reactions/functions blocks at build time -- no simulation.
        """
        return self._net_rhs_symbols

    def scanned_parameters(self):
        """``[(suffix, parameter)]`` for each ``parameter_scan``/``bifurcate`` action, for the
        router, which refuses a scored scan of a differentiated parameter
        (:func:`pybnf.gradient.routing.route_for_model`). Read off the action lines -- no
        simulation."""
        scans = []
        for action_line in self.actions:
            line = _collapse_action_line_continuations(action_line).strip()
            params = _parse_parameter_scan_action(line) or _parse_bifurcate_action(line)
            if params is not None:
                scans.append((params.get('suffix', 'param_scan'),
                              str(params.get('parameter', ''))))
        return scans

    def _sensitivity_request_kwargs(self, method):
        """Simulator kwargs requesting forward sensitivities on the gradient path.

        Returns ``{}`` on the scalar path (request inactive), so the Simulator
        construction is byte-identical to before this feature existed. On the
        gradient path it returns ``sensitivity_params=``/``sensitivity_ic=`` for an
        ODE Simulator.

        A non-ODE method (ssa/psa/nfsim) is non-differentiable -- forward
        sensitivities are deterministic-ODE only (#447). Whether that is an error
        now depends on whether the action's output is a *scored* gradient target
        (#475): a scored non-ODE action still refuses cleanly (a PyBNF-level error,
        not a backend traceback -- its gradient genuinely cannot be supplied),
        while an incidental/unscored non-ODE action (a stochastic diagnostic that
        no data scores) runs sensitivity-free rather than aborting the whole fit.
        ODE actions are always built sensitivity-bearing: the persistent ODE
        Simulator is reused across actions and carries sensitivities through
        carried states (#457), so an unscored ODE action's unused tensor is left
        harmless rather than risk that continuity by toggling it off mid-protocol.
        """
        req = self._sensitivity_request
        if req is None:
            return {}
        if method != 'ode':
            if self._action_bears_sensitivities():
                raise PybnfError(
                    "Model %s: gradient-based fitting requires deterministic ODE "
                    "integration, but a scored simulate() action requests method=%r. "
                    "Forward output sensitivities are available only for the ODE "
                    "backend; run a gradient-free fit for stochastic/network-free "
                    "simulation." % (self.name, method)
                )
            # Incidental/unscored non-ODE action (#475): no sensitivities needed,
            # so build a plain Simulator and let it run on the ordinary path.
            return {}
        kwargs = {}
        params = self._run_sensitivity_params()
        if params:
            kwargs['sensitivity_params'] = params
        ic = self._run_sensitivity_ic()
        if ic:
            kwargs['sensitivity_ic'] = ic
        return kwargs

    def _run_sensitivity_params(self):
        """The parameter columns this instance's runs request.

        The request is the union over every experiment; a run asks only for the columns its own
        condition's route reads (:meth:`set_experiment_columns`), so that a column another
        condition binds -- a parameter this run scans, say, which bngsim cannot also
        differentiate -- is not requested where nothing reads it. Every run of one condition
        asks for the same columns, so a state carried from one action to the next carries
        exactly the columns the next one requests.

        A condition whose route reads no parameter column requests none (#1002): nothing it
        scores moves with a fitted parameter through the model, and the assembly reads no
        tensor for such a route (:func:`pybnf.gradient.assembly._experiment_tensor`). Where
        no record exists, or the record does not name this condition (no scored experiment
        runs under it), the whole request is used, as before."""
        return self._run_columns('params', 0)

    def _run_sensitivity_ic(self):
        """The initial-condition columns this instance's runs request: the peer of
        :meth:`_run_sensitivity_params` on the ``ic`` axis. A condition whose route reads none
        requests none, so a carried scan in it is not refused for an axis another condition
        reads (#1002). Multiple shooting adds every carried state to each condition's record,
        so its segments still request them all."""
        return self._run_columns('ic', 1)

    def _run_columns(self, axis, slot):
        req = self._sensitivity_request
        requested = list(getattr(req, axis, None) or ()) if req is not None else []
        columns = self._experiment_columns
        own = columns.get(self._sensitivity_offset) if columns else None
        if own is not None:
            return [c for c in requested if c in own[slot]]
        return requested

    # --- carried forward-sensitivity seed across a mid-protocol species write (#532) --- #
    #
    # A pre-equilibration leaves the equilibrated ``dx_ss/dθ`` pending on the model core,
    # which the measured phase consumes as its ``∂x(0)/∂θ`` (``carry_sensitivities=True``,
    # ADR-0052). ``Model.set_concentration`` DROPS that whole matrix -- bngsim cannot know an
    # externally supplied amount's θ-derivative, so it refuses to guess -- and the #474
    # protocol writes a species between the two phases (the wash). Without the two helpers
    # below the measured phase then fails outright ("carry_sensitivities=True, but no matching
    # forward-sensitivity seed from a prior phase is available"), which is what made every
    # pre-equilibrated gradient fit with a species intervention unusable.
    #
    # PyBNF is the protocol primitive here, and it *does* know the assignment's derivative, so
    # it supplies what bngsim declines to guess: capture the matrix, do the write, put it back
    # with the written species' row replaced by that assignment's own ∂/∂θ. This is exactly the
    # contract ``set_pending_sensitivity_seed`` documents ("a protocol primitive that restores a
    # species state TOGETHER WITH its θ-derivative"), and the same row-by-row reading bngsim
    # itself applies to a scan's ``on_point`` hook (lanl/bngsim#111).
    #
    # A write with NOTHING pending is the other half (#538). It is not a case with no derivative
    # to preserve -- it is a write whose species has not been advanced yet, so its ``∂x_k(0)/∂θ``
    # is the one bngsim derives from the .net's own initial-condition expression, and
    # ``set_concentration`` retires that row too (lanl/bngsim#113: an assigned amount is no longer
    # described by the expression it superseded). So an amount written over a *fitted* parameter --
    # the equilibration-phase perturbation of a pre-equilibration protocol, ``"A()" = 2*k_deg`` --
    # loses its whole column. There is no matrix to re-install there; the row is *declared* instead
    # (``Model.declare_ic_sensitivity``, the API lanl/bngsim#111 documents for exactly this:
    # "for a hand-assigned θ-dependent IC this declaration is the only way the engine can know
    # ∂x_k(0)/∂θ"). bngsim's own seeding then starts the run from it, so nothing about the run's
    # carried-state arm changes -- a fresh phase stays fresh.

    def _capture_carried_sensitivity_seed(self, model):
        """The pending carry-over ``∂x/∂θ`` and its column names, or ``None``.

        ``None`` on the scalar path and whenever nothing is pending -- no phase has run since
        the last reset, so the species state is still the model's own initial condition and
        what the write supersedes is a *declared* row, not a carried matrix
        (:meth:`_declare_fresh_start_sensitivity_row`). ``None`` leaves the scalar path
        byte-identical.
        """
        if self._sensitivity_request is None:
            return None
        core = getattr(model, '_core', None)
        if core is None or not getattr(core, 'has_pending_sensitivity_seed', False):
            return None
        return (np.array(core.pending_sensitivity_seed(), dtype=float),
                list(core.pending_sensitivity_seed_param_names))

    def _capture_own_sensitivity_row(self, species_name, carried):
        """``{param: ∂x_k(0)/∂θ}`` the backend seeds ``species_name`` with, or ``None`` (#538).

        Read BEFORE a species write at a fresh start (``carried is None``), where the write
        supersedes the parameter-graph row bngsim derives from the .net expression rather than a
        carried matrix. Only an ``addConcentration`` -- a constant shift, which leaves ``d/dθ``
        alone -- needs the old row back; a ``setConcentration`` replaces it outright.

        ``None`` -- nothing to declare -- on the scalar path, on a carried write (which rebuilds
        the pending matrix instead), and when no parameter axis is requested, so every such
        protocol keeps bngsim's own reading unchanged. An empty mapping is the different answer
        "the backend seeds this species from nothing"; it still enables the ``setConcentration``
        arm, which does not read the old row.
        """
        if carried is not None or self._sensitivity_request is None:
            return None
        if not (self._sensitivity_request.params or ()):
            return None
        # The run model's own seeding, which is what the write supersedes -- not the routing's
        # answer about the pristine network (backend_ic_sensitivity).
        return dict((seed_rows(self._engine_model) or {}).get(species_name) or {})

    def _restore_carried_sensitivity_seed(self, model, carried, species_name, expr,
                                          own_row=None):
        """Re-install a captured ``∂x/∂θ`` after writing ``species_name``, with its row rebuilt.

        ``expr`` is the assignment's source text, whose derivative becomes the species' new seed
        row: ``0`` for a literal amount (a wash, a fixed bolus -- the reading
        ``Model.set_concentration`` documents), and the real ``d(expr)/dθ`` for an amount written
        over model parameters. ``expr=None`` means the write did not replace the amount but
        shifted it by a constant (``addConcentration``), whose derivative is the carried row
        unchanged. Every other species keeps the equilibration's row.

        With nothing carried, the same row is *declared* on the model instead (#538) -- see
        :meth:`_declare_fresh_start_sensitivity_row`.

        Refuses when the assignment cannot be differentiated, or when the written species is not
        one the engine names -- a seed row that is guessed rather than known is a silently wrong
        gradient, and this one multiplies the whole measured phase.
        """
        if carried is None:
            return self._declare_fresh_start_sensitivity_row(
                model, species_name, expr, own_row)
        seed, names = carried
        seed = seed.copy()
        if expr is not None:
            try:
                index = list(model.species_names).index(species_name)
            except ValueError:
                raise PybnfError(
                    "Model %s: the intervention setConcentration(%r, ...) writes a species the "
                    "engine does not name, so its forward-sensitivity seed row cannot be placed. "
                    "Run a gradient-free fit for this protocol."
                    % (self.name, species_name)) from None
            seed[index, :] = self._intervention_row(species_name, expr, names, model)
        core = model._core
        core.set_pending_sensitivity_seed(seed, names)
        # The state the next phase starts from is a θ-dependent snapshot, not a fresh initial
        # condition, so keep bngsim's carry-over arm engaged (the write cleared it).
        core.ic_state_dirty = True

    def _declare_fresh_start_sensitivity_row(self, model, species_name, expr, own_row):
        """Declare ``∂x_k(0)/∂θ`` for a species written before any phase has run (#538).

        The fresh-start twin of the carried-seed rebuild above. ``set_concentration`` retires the
        species' parameter-graph seed row (lanl/bngsim#113), which is right for the literal amount
        it documents and wrong for an amount written over a fitted parameter -- the equilibration
        perturbation of a pre-equilibration protocol (``preequilibrate:`` with a species target)
        is exactly that write, and a fixed-duration equilibration carries its effect straight into
        the measured phase. Left alone the fitted parameter's whole column comes back **zero**,
        which no objective can detect.

        Declaring is deliberately narrow: an all-zero row says exactly what bngsim already says,
        so a θ-independent amount is left alone, and an ``addConcentration`` (``expr is None``)
        re-declares the row its constant shift left untouched only when there is a non-trivial one
        to restore. Every protocol whose gradient is right today therefore emits no declaration at
        all -- which is what the returned row (``None`` when nothing was declared) lets a test
        state. The refusals are *not* narrowed with it: they are decided inside
        :meth:`_intervention_row`, before the row's values are known.
        """
        if own_row is None:
            return None
        targets = list(self._sensitivity_request.params or ())
        if expr is None:
            row = {name: value for name, value in own_row.items() if name in targets}
            if not any(row.values()):
                return None
        else:
            row = self._intervention_seed(species_name, expr, targets, model)
            if not row:
                return None
        try:
            model.declare_ic_sensitivity({species_name: row})
        except Exception as exc:
            raise PybnfError(
                "Model %s: the intervention setConcentration(%r, %r) assigns an initial "
                "condition that depends on a fitted parameter, but its forward-sensitivity row "
                "could not be declared to the backend (%s), so that parameter's gradient column "
                "would be silently zero. Run a gradient-free fit for this protocol."
                % (self.name, species_name, expr, exc)) from exc
        return row

    def _intervention_seed(self, species_name, expr, targets, model):
        """``{target: d(expr)/d(target)}`` for the targets the amount reaches, zeros included.

        A target the amount reads (directly or through a derived parameter that still tracks
        its expression) is kept even where its derivative is zero at this point: the seed
        exists, and whether the steady-state refusal applies (:meth:`_require_steady_state_seeding`)
        must not depend on the value one dose happens to give it. A target the amount cannot
        reach is left out, so a wash or a dose in fixed constants declares nothing."""
        row = self._intervention_row(species_name, expr, targets, model)
        reached = _intervention_expression_reads(
            expr, self._net_param_definitions, live_parameters(model)) & set(targets)
        return {p: d for p, d in zip(targets, row) if p in reached}

    def _intervention_row(self, species_name, expr, targets, model):
        """``[d(expr)/d(target)]`` for one intervention amount, refusing rather than guessing.

        Evaluated at ``model``'s parameter values where the intervention runs -- a scanned dose,
        an earlier ``setParameter``, the fitted values -- and through the derived parameters
        ``model`` still holds live (:func:`_intervention_seed_row`). Wraps it with the two
        refusals a guessed row would hide: an amount outside the arithmetic grammar, and an
        amount that reads a parameter this fit varies which no requested sensitivity column
        carries (#538).
        """
        self._refuse_unrouted_intervention_reads(species_name, expr, targets)
        try:
            return _intervention_seed_row(expr, targets, self._net_param_definitions,
                                          _model_param_values(model),
                                          derived=live_parameters(model))
        except NotDifferentiable as exc:
            raise PybnfError(
                "Model %s: the intervention setConcentration(%r, %r) between the "
                "pre-equilibration and the measured phase cannot be differentiated (%s), so "
                "the initial condition it assigns has no known d/dtheta. Write the "
                "intervention amount as arithmetic over model parameters, or run a "
                "gradient-free fit." % (self.name, species_name, expr, exc)) from exc

    def _fitted_parameter_names(self):
        """The configuration's free parameters, by name.

        The base model's ``param_set`` is exactly the fit vector. A condition copy's also holds
        the condition's targets (:func:`_build_mutant_param_set`) -- a constant one is no more
        fitted than any other constant -- so the copy keeps its parent's answer
        (:meth:`_get_mutant_model_bngsim`)."""
        names = getattr(self, '_free_parameter_names', None)
        if names is not None:
            return set(names)
        return set(self.param_set.keys()) if self.param_set is not None else set()

    def _refuse_unrouted_intervention_reads(self, species_name, expr, targets):
        """Refuse an intervention amount that reads a fitted parameter no column carries (#538).

        :func:`_intervention_seed_row` answers such an amount with a clean zero row -- it has no
        column to put the derivative in -- and that zero is indistinguishable, to any objective,
        from a parameter the trajectory genuinely does not depend on. It is the one wrong answer
        this whole seam exists to avoid, so name the parameter and stop instead.
        """
        fitted = self._fitted_parameter_names()
        unrouted = sorted((_intervention_expression_reads(expr, self._net_param_definitions)
                           & fitted) - set(targets))
        if not unrouted:
            return
        raise PybnfError(
            "Model %s: the intervention setConcentration(%r, %r) reads fitted parameter(s) %s, "
            "which no requested forward-sensitivity column carries, so the initial condition it "
            "assigns would contribute exactly zero to their gradient -- a wrong column no "
            "objective can detect. Bind them to model parameters the gradient routes, or run a "
            "gradient-free fit for this protocol."
            % (self.name, species_name, expr, ', '.join(unrouted)))

    def execute(self, folder, filename, timeout, with_mutants=True):
        """Execute all simulation actions in-process using bngsim."""
        from ..pset import FailedSimulationError
        from .._bngsim_failure import write_failure_report

        model = self._engine_model

        # A condition run starts from the engine as this run received it, before its actions
        # changed anything (#869): the base run's setParameter lines -- a pre-equilibration's
        # inline condition, or a hand-written one -- are the base run's own, and a mutant cloned
        # from the engine after the run started under them (and read a relative perturbation's
        # base value from them). The mutant's execute applies its own fit vector and mutation.
        mutants_to_run = []
        if with_mutants:
            # Off-diagonal cross-product pruning (#484): skip building/running a condition
            # mutant entirely when no action pairs with it (its whole column is off-diagonal).
            # A no-op when emit_suffixes is unset.
            mutants_to_run = [
                mut for mut in self.mutants
                if self.emit_suffixes is None
                or any((s[1] + mut.suffix) in self.emit_suffixes for s in self.suffixes)]
        unrun_engine = model.clone() if mutants_to_run else None

        if self.param_set is not None:
            nuisance = getattr(self, '_nuisance_params', ()) or ()
            for pname in self.param_set.keys():
                try:
                    model.set_param(pname, self.param_set[pname])
                except Exception:
                    if pname in nuisance:
                        continue
                    # A free parameter that doesn't map to a model parameter is
                    # dropped here -- the optimizer believes it is varying the
                    # parameter while the model never sees it (a confidently
                    # wrong fit). This is legitimate only in multi-model fits,
                    # where the shared PSet spans parameters from other models,
                    # so surface it as a warning rather than swallowing it.
                    logger.warning(
                        "Model %s: could not set free parameter %s=%s "
                        "(not found in this model)",
                        self.name, pname, self.param_set[pname],
                    )

        # Re-derive species initial concentrations from the just-applied params.
        # A flattened .net materializes species ICs as concrete numbers at load,
        # and set_param touches only the parameter table / rate laws -- so a free
        # parameter that *only* seeds a species IC (e.g. ``S() <- S0``) would be a
        # silent no-op without this sync (#450). No-op (and byte-unchanged) for
        # models with no param-driven species initializers; the scan paths already
        # sync via _prepare_scan_point_model. On the gradient path the sync also answers what
        # the synced state is seeded with, which the save inside it retired on bngsim >=
        # lanl/bngsim#982; it is declared back after the reset (pybnf._bngsim_seeding).
        seed = self._sync_species_initial_concentrations(model)

        model.reset()
        declare_rows(model, seed, model_name=self.name,
                     where='starting the actions from the initial conditions')
        self._pybnf_current_action_info = None
        try:
            ds = self._execute_actions(model, timeout=timeout, seed=seed)
        except PybnfError:
            # Clean PyBNF-level refusal (e.g. a stochastic action on the gradient
            # path) -- surface it as-is, no failure report or generic wrapping.
            raise
        except Exception as exc:
            write_failure_report(
                folder, filename,
                backend='bngsim-net',
                bngsim_version=_runtime.BNGSIM_VERSION,
                model=self,
                exception=exc,
                input_path=getattr(self, '_net_path', None),
                action_info=getattr(self, '_pybnf_current_action_info', None),
            )
            if isinstance(exc, _runtime.bngsim.SimulationTimeout):
                logger.warning(
                    "BngsimModel %s: wall_time_sim=%s exceeded at %.3fs",
                    self.name,
                    getattr(exc, 'timeout', timeout),
                    float(getattr(exc, 'elapsed', 0.0) or 0.0),
                )
                raise FailedSimulationError(str(exc)) from exc
            if self._sensitivity_request is not None:
                # On the gradient path a backend raise (e.g. bngsim rejecting
                # forward sensitivities for a model with discrete events) must
                # surface as an actionable PyBNF-level message, not a raw
                # backend traceback. The original is chained for diagnostics.
                # Lead with the underlying error and keep the non-differentiable-
                # model diagnosis explicitly conditional (#525): this wrapper also
                # catches failures that are nothing to do with the model's
                # constructs, and naming discrete events unconditionally sent a
                # reporter looking at an event-free model.
                raise PybnfError(
                    "Model %s: simulation failed while computing forward output "
                    "sensitivities for gradient-based fitting: %s. If the model uses "
                    "discrete events or other non-differentiable constructs, forward "
                    "sensitivities are unavailable for it; otherwise the failure report "
                    "written under FailedSimLogs/ names the failing action and parameter "
                    "set. A gradient-free job_type (e.g. job_type = de) needs no "
                    "sensitivities." % (self.name, exc)
                ) from exc
            raise

        if self.save_files:
            _write_saved_action_outputs(folder, filename, self.suffixes, ds)

        for mut in mutants_to_run:
            logger.debug('Working on mutant %s', mut.suffix)
            mut_model = self._get_mutant_model_bngsim(mut, unrun_engine)
            # The mutant runs under its own condition suffix, so _execute_actions keys
            # its emit-set lookups by <action suffix><mut.suffix> (the diagonal for the
            # experiments this condition owns). Shares the base model's emit_suffixes via
            # the shallow copy in _get_mutant_model_bngsim (like _sensitivity_offset).
            mut_model._emit_context_suffix = mut.suffix
            mut_data = mut_model.execute(
                folder,
                filename + mut.suffix,
                timeout,
                with_mutants=False,
            )
            for suff in mut_data:
                ds[suff + mut.suffix] = mut_data[suff]
            logger.debug('Finished mutant %s', mut.suffix)

        return ds

    def _execute_actions(self, model, timeout=None, seed=None):
        """Interpret and execute action lines using bngsim.

        ``seed`` is the initial-condition seeding of the state the actions start from, as
        :meth:`_sync_species_initial_concentrations` read it (``None`` off the gradient path).
        Every reset back to a fresh (not carried) snapshot drops bngsim's declarations, and a
        snapshot of a fresh state is seeded from nothing on bngsim >= lanl/bngsim#982, so the
        loop keeps the default snapshot's seeding beside it and declares it again on the way
        back (:mod:`pybnf._bngsim_seeding`). A carried snapshot needs nothing: bngsim hands its
        ``dx/dθ`` on itself (lanl/bngsim#81). A *labelled* snapshot of a fresh state needs
        nothing either, for a different reason: ``restore_concentrations(label)`` leaves a state
        bngsim treats as carried over, so it refuses a sensitivity run from it ("Output
        sensitivities were requested on a carried-over species state") on every supported build
        -- no gradient run ever starts from one.
        """
        ds = {}
        # No action's suffix is resolved yet, so the initial ODE Simulator is
        # built sensitivity-bearing on the gradient path (harmless -- ODE always
        # bears; see _sensitivity_request_kwargs). Each action then sets
        # _current_action_suffix before (re)constructing its own Simulator (#475).
        self._current_action_suffix = None
        state = _SimulateActionState(
            sim=_runtime.bngsim.Simulator(
                model, method='ode',
                **self._codegen_kwargs(), **self._sensitivity_request_kwargs('ode')),
            baseline_seed=seed)

        # Parameter snapshots by label (None: the default slot), for saveParameters /
        # resetParameters. The default slot starts as the parameters this run was given, so a
        # resetParameters() with no save before it returns there. A labelled reset needs its
        # own save first, as in BioNetGen (#830).
        param_snapshots = _initial_parameter_snapshots(model, self.actions)
        # Labelled species snapshots (saveConcentrations("x")) -> whether the state saved was
        # a carried one. bngsim keeps them apart from the default slot, as BioNetGen does, so
        # saving one does not change what a plain resetConcentrations() restores (#830).
        labelled_carried = {}
        labelled_stopped = {}     # ...and whether it was a stop_if run's stop row (#1010)
        # Active setConcentration() expressions waiting to be replayed at the
        # next parameter_scan(). Cleared on resetConcentrations and
        # saveConcentrations. See issue #46.
        concentration_overrides: dict[str, str] = {}

        for action_index, action_line in enumerate(self.actions):
            line = _collapse_action_line_continuations(action_line).strip()
            if not line or line.startswith('#'):
                continue

            self._pybnf_current_action_info = {
                'action_index': action_index,
                'action_line': line,
            }

            sim_params = _parse_simulate_action(line)
            if sim_params is not None:
                # Off-diagonal cross-product pruning (#484): skip a simulate whose
                # (action, condition) pair no consumer reads. _emit_context_suffix is ''
                # for the base run and the mutant's suffix on its copy, so this prunes both.
                # A no-op when emit_suffixes is unset; an unregistered pre-equilibration
                # phase (<name>_preequil) is never pruned (see Model._emit_skip). The
                # preceding resetConcentrations() line still ran, so a kept later action
                # starts clean.
                if self._emit_skip(sim_params.get('suffix', 'time_course')):
                    continue
                plan = self._prepare_simulate_run(
                    state, sim_params, model, action_index, timeout,
                    seed_suffix_prefix='', null_nf_sample_times=True,
                )
                if plan.method == 'ode' and self._action_bears_sensitivities():
                    where = "the simulate action with suffix '%s'" % plan.suffix
                    if not state.carried_state:
                        self._check_run_seeding(model, state.assigned, where=where)
                    # Carried or not: a setParameter between two runs is enough to override.
                    self._check_overridden_derived(model, where)
                self._pybnf_current_action_info.update({
                    'method': plan.method,
                    'suffix': plan.suffix,
                    'seed': plan.run_kwargs.get('seed'),
                    't_start': plan.t_start,
                    't_end': plan.t_end,
                    'n_steps': plan.n_steps,
                })
                result = self._run_prepared_simulate(plan, stop_log_label='stop_if triggered')
                self._settle_after_run(state, plan, result)
                data = self._result_to_data(result, print_functions=plan.print_funcs)
                if plan.suffix in ds and _is_continuation(sim_params):
                    # BNG2.pl appends a continue=>1 run to the output of the same suffix (#1009).
                    data = _append_continued_run(ds[plan.suffix], data, plan.suffix, self.name)
                ds[plan.suffix] = data
                continue

            sp = _parse_set_parameter(line)
            if sp is not None:
                param_name, param_value = sp
                try:
                    model.set_param(param_name, param_value)
                except Exception:
                    logger.warning(
                        "setParameter(%s, %s) failed - param not found",
                        param_name,
                        param_value,
                    )
                continue

            if _is_reset_concentrations(line):
                label = _snapshot_label(line)
                if label is None:
                    model.reset()
                    # The reset target is the seed ICs -- or, once a saveConcentrations() has
                    # redefined it, that snapshot, which is carried if the state it captured was.
                    state.carried_state = state.carried_baseline
                    state.stopped_early = state.stopped_baseline
                    if not state.carried_state:
                        declare_rows(model, state.baseline_seed, model_name=self.name,
                                     where='the action %s' % line)
                    state.assigned = set(state.baseline_assigned)
                else:
                    if label not in labelled_carried:
                        raise PybnfError(
                            "Model %s: the action %s restores species concentrations saved "
                            "under the label '%s', but no saveConcentrations(\"%s\") runs "
                            "before it." % (self.name, line, label, label))
                    model.restore_concentrations(label)
                    state.carried_state = labelled_carried[label]
                    state.stopped_early = labelled_stopped.get(label, False)
                concentration_overrides.clear()
                continue

            if _is_reset_parameters(line):
                label = _snapshot_label(line)
                if label not in param_snapshots:
                    raise PybnfError(
                        "Model %s: the action %s restores parameters saved under the label "
                        "'%s', but no saveParameters(\"%s\") runs before it."
                        % (self.name, line, label, label))
                _restore_parameters(model, param_snapshots[label], self.name)
                continue

            if _is_save_concentrations(line):
                # A saveConcentrations() snapshots the current amounts as the new
                # reset point but does NOT un-pin an active param-dependent
                # setConcentration expression: BNG2.pl keeps it live so a
                # following parameter_scan re-evaluates it per point (the
                # preincubate->wash->dose-scan idiom saves the post-wash state and
                # then titrates the competitor per dose -- issue #474). So the
                # overrides carry THROUGH a save (only resetConcentrations(), which
                # returns to the seed, clears them, above).
                label = _snapshot_label(line)
                # A snapshot of a fresh state is a function of the parameters, because each
                # evaluation re-runs these actions from scratch; read what it is seeded with
                # before the save, which (unlabelled, bngsim >= lanl/bngsim#982) retires it.
                held = (None if label is not None or state.carried_state
                        or not self._seed_rows_matter() else seed_rows(model))
                if label is None:
                    model.save_concentrations()
                    # ...and it becomes the reset target, carried iff the live state is.
                    state.carried_baseline = state.carried_state
                    state.stopped_baseline = state.stopped_early
                    state.baseline_seed = held
                    state.baseline_assigned = set(state.assigned)
                    declare_rows(model, held, model_name=self.name,
                                 where='the action %s' % line)
                else:
                    # A labelled snapshot leaves the default reset target alone (#830).
                    model.save_concentrations(label)
                    labelled_carried[label] = state.carried_state
                    labelled_stopped[label] = state.stopped_early
                continue

            if _is_save_parameters(line):
                param_snapshots[_snapshot_label(line)] = _save_parameters(model)
                continue

            sc_expr = _parse_set_concentration_expr(line)
            if sc_expr is not None:
                species_name, conc_expr = sc_expr
                species_name = _engine_species_name(model, species_name)
                # The write drops this species' dx/dθ, so capture what it drops first and put
                # back this assignment's own row: the carried matrix from a prior phase (#532),
                # or -- with nothing pending -- the .net's own initial-condition seeding, which
                # is declared rather than re-installed (#538). No-op off the gradient path.
                carried = self._capture_carried_sensitivity_seed(model)
                own_row = self._capture_own_sensitivity_row(species_name, carried)
                # A value that could not be computed or set used to be logged as a warning and
                # the action skipped, so the species kept its old amount with no error (#1051).
                try:
                    conc_value = _eval_model_expression(conc_expr, model)
                except ValueError as exc:
                    raise _bngl_failure(
                        exc, 'Model %s: setConcentration("%s", "%s") cannot be evaluated: %s'
                        % (self.name, species_name, conc_expr, exc)) from exc
                try:
                    model.set_concentration(species_name, conc_value)
                except Exception as exc:
                    raise PybnfError(
                        'Model %s: bngsim did not accept setConcentration("%s", "%s"): %s'
                        % (self.name, species_name, conc_expr, exc)) from exc
                concentration_overrides[species_name] = conc_expr
                self._restore_carried_sensitivity_seed(
                    model, carried, species_name, conc_expr, own_row=own_row)
                state.assigned.add(species_name)
                continue

            ac = _parse_add_concentration(line)
            if ac is not None:
                species_name, delta = ac
                species_name = _engine_species_name(model, species_name)
                carried = self._capture_carried_sensitivity_seed(model)
                own_row = self._capture_own_sensitivity_row(species_name, carried)
                applied = False
                try:
                    current = model.get_concentration(species_name)
                    model.set_concentration(species_name, current + delta)
                    applied = True
                except Exception:
                    logger.warning(
                        "addConcentration(%s, %s) failed - species not found",
                        species_name,
                        delta,
                    )
                if applied:
                    # A constant shift of the carried amount: d/dθ is the carried row itself.
                    self._restore_carried_sensitivity_seed(model, carried, species_name, None,
                                                           own_row=own_row)
                    state.assigned.add(species_name)
                continue

            ps_params = _parse_parameter_scan_action(line)
            if ps_params is not None:
                # Off-diagonal cross-product pruning (#484): skip a dose-response scan
                # whose (action, condition) pair no consumer reads (as for simulate above).
                if self._emit_skip(ps_params.get('suffix', 'param_scan')):
                    continue
                ds.update(self._run_parameter_scan(
                    model, ps_params,
                    action_index=action_index,
                    timeout=timeout,
                    concentration_overrides=concentration_overrides,
                    carried_state=state.carried_state,
                    stopped_state=state.stopped_early,
                ))
                continue

            bf_params = _parse_bifurcate_action(line)
            if bf_params is not None:
                ds.update(self._run_parameter_scan(
                    model, bf_params, is_bifurcate=True,
                    action_index=action_index,
                    timeout=timeout,
                    concentration_overrides=concentration_overrides,
                    carried_state=state.carried_state,
                    stopped_state=state.stopped_early,
                ))
                continue

            if line and not re.match(r'\s*(begin|end)\s+actions', line):
                logger.debug("BngsimModel: skipping unknown action: %s", line)

        return ds

    def _run_protocol(self, model, timeout=None):
        """Execute the stored protocol: a sequence of action lines.

        Returns the Result from the last simulate action, or None if the
        protocol contains no simulate actions.
        """
        state = _SimulateActionState(
            sim=_runtime.bngsim.Simulator(
                model, method='ode',
                **self._codegen_kwargs(), **self._sensitivity_request_kwargs('ode')))
        last_result = None

        # Saved parameters and labelled species snapshots, as in _execute_actions.
        param_snapshots = _initial_parameter_snapshots(model, self._protocol)
        labelled_carried = {}
        labelled_stopped = {}     # ...and whether it was a stop_if run's stop row (#1010)

        for action_index, action_line in enumerate(self._protocol):
            line = _collapse_action_line_continuations(action_line).strip()
            if not line or line.startswith('#'):
                continue

            # ── simulate() ──
            sim_params = _parse_simulate_action(line)
            if sim_params is not None:
                plan = self._prepare_simulate_run(
                    state, sim_params, model, action_index, timeout,
                    seed_suffix_prefix='protocol:', null_nf_sample_times=False,
                )
                last_result = self._run_prepared_simulate(
                    plan, stop_log_label='protocol stop_if triggered')
                self._settle_after_run(state, plan, last_result)
                continue

            # ── setConcentration() ──
            sc = _parse_set_concentration(line)
            if sc is not None:
                species_name, conc_value = sc
                try:
                    model.set_concentration(species_name, conc_value)
                except Exception:
                    logger.warning("protocol: setConcentration(%s, %s) failed",
                                   species_name, conc_value)
                continue

            # ── addConcentration() ──
            ac = _parse_add_concentration(line)
            if ac is not None:
                species_name, delta = ac
                try:
                    current = model.get_concentration(species_name)
                    model.set_concentration(species_name, current + delta)
                except Exception:
                    logger.warning("protocol: addConcentration(%s, %s) failed",
                                   species_name, delta)
                continue

            # ── setParameter() ──
            sp = _parse_set_parameter(line)
            if sp is not None:
                param_name, param_value = sp
                try:
                    model.set_param(param_name, param_value)
                except Exception:
                    logger.warning("protocol: setParameter(%s, %s) failed",
                                   param_name, param_value)
                continue

            # ── resetConcentrations() ──
            if _is_reset_concentrations(line):
                label = _snapshot_label(line)
                if label is None:
                    model.reset()
                    # The reset target, which a saveConcentrations() may have redefined to a
                    # carried state (as in _execute_actions).
                    state.carried_state = state.carried_baseline
                    state.stopped_early = state.stopped_baseline
                else:
                    if label not in labelled_carried:
                        raise PybnfError(
                            "Model %s: the protocol action %s restores species concentrations "
                            "saved under the label '%s', but no saveConcentrations(\"%s\") "
                            "runs before it." % (self.name, line, label, label))
                    model.restore_concentrations(label)
                    state.carried_state = labelled_carried[label]
                    state.stopped_early = labelled_stopped.get(label, False)
                continue

            # ── saveConcentrations() ──
            if _is_save_concentrations(line):
                label = _snapshot_label(line)
                if label is None:
                    model.save_concentrations()
                    state.carried_baseline = state.carried_state
                    state.stopped_baseline = state.stopped_early
                else:
                    model.save_concentrations(label)
                    labelled_carried[label] = state.carried_state
                    labelled_stopped[label] = state.stopped_early
                continue

            # ── saveParameters() ──
            if _is_save_parameters(line):
                param_snapshots[_snapshot_label(line)] = _save_parameters(model)
                continue

            # ── resetParameters() ──
            if _is_reset_parameters(line):
                label = _snapshot_label(line)
                if label not in param_snapshots:
                    raise PybnfError(
                        "Model %s: the protocol action %s restores parameters saved under the "
                        "label '%s', but no saveParameters(\"%s\") runs before it."
                        % (self.name, line, label, label))
                _restore_parameters(model, param_snapshots[label], self.name)
                state.sim = _runtime.bngsim.Simulator(
                    model, method=state.method,
                    **self._codegen_kwargs(state.method),
                    **self._sensitivity_request_kwargs(state.method))
                state.carried_state = False   # a fresh simulator carries no state
                state.stopped_early = False
                continue

            logger.debug("protocol: skipping unrecognized command: %s", line)

        return last_result

    def _prepare_simulate_run(self, state, sim_params, model, action_index, timeout,
                              seed_suffix_prefix, null_nf_sample_times):
        """Parse one simulate() action and prepare it to run.

        Shared by :meth:`_execute_actions` and :meth:`_run_protocol`. Reads the
        ``continue=>1`` start time from ``state.current_time`` and recreates the
        simulator in ``state`` when the method (or psa poplevel) changes, then
        returns a :class:`_SimulateRunPlan`. It deliberately does NOT run the
        simulation: ``_execute_actions`` records per-action diagnostic info
        between preparing and running (the protocol path doesn't), so running is
        a separate step (:meth:`_run_prepared_simulate`).

        ``seed_suffix_prefix`` distinguishes the auto-seed namespace of the two
        callers ('' for actions, 'protocol:' for protocol). ``null_nf_sample_times``
        reproduces the per-caller handling of the unsupported NFsim+sample_times
        combination (the actions path warns and drops sample_times; the protocol
        path never reaches NFsim, so it left it untouched).
        """
        method, poplevel = _normalize_action_method(
            sim_params.get('method', 'ode'),
            sim_params.get('poplevel'),
        )

        # Gap 1: continue=>1
        continue_flag = action_flag(sim_params.get('continue', 0), 'continue',
                                    describe_action(self._grid_label(), sim_params))
        if continue_flag and 't_start' not in sim_params:
            t_start = state.current_time
        else:
            t_start = _eval_numeric(str(sim_params.get('t_start', 0)))
            if continue_flag:
                _require_continuation_start(
                    describe_action(self._grid_label(), sim_params), t_start,
                    state.current_time)
        # The output grid by BNG2.pl's rules (grid.py): n_output_steps is n_steps, one step by
        # default, t_end required without sample_times. These used to default to 100 and 100.
        # A sample_times grid starts at t_start and ends at t_end when the action gives one, as
        # run_network's does; it used to start at the first listed time (#872).
        where = describe_action(self._grid_label(), sim_params)
        if null_nf_sample_times and method == 'nf' and 'sample_times' in sim_params \
                and 'n_steps' not in sim_params:
            # The .net bridge's NFsim takes no sample_times (nor does BNG2.pl's); it used to
            # drop them with a warning and run on its own default grid.
            raise grid_refusal(where, 'sample_times not supported in this version of NFsim')
        sample_times, t_end, n_steps = simulate_output_grid(
            sim_params, where, method, t_start=t_start,
            evaluate=lambda value: _eval_numeric(str(value)))
        suffix = sim_params.get('suffix', 'time_course')
        # Gate this action's sensitivity request on whether its output is scored
        # (#475): set before any Simulator (re)construction below reads it.
        self._current_action_suffix = suffix

        # Gap 4: print_functions
        print_funcs = action_flag(sim_params.get('print_functions', 0), 'print_functions',
                                  where)

        # Gap 3: atol, rtol, seed
        run_kwargs = {}
        for key in TOLERANCE_KEYS:
            if key in sim_params:
                run_kwargs[key] = action_tolerance(sim_params[key], key, where)
        explicit_seed = None
        if 'seed' in sim_params:
            explicit_seed = int(_eval_numeric(str(sim_params['seed'])))
        if method in ('ssa', 'psa'):
            seed_value = self._resolve_action_seed(
                explicit_seed=explicit_seed,
                action_index=action_index,
                suffix=seed_suffix_prefix + suffix,
                method=method,
            )
            if seed_value is not None:
                run_kwargs['seed'] = seed_value
        elif explicit_seed is not None:
            run_kwargs['seed'] = explicit_seed

        # steady_state=>1 on a simulate() (ADR-0052, new-era pre-equilibration): integrate
        # to steady state (early-stop on ||dx/dt||) rather than to a fixed endpoint. This
        # wires the simulate path to bngsim's existing ``Simulator.run(steady_state=True)``
        # parity primitive -- the same early-stop the steady-state parameter_scan uses
        # (``_scan_parity_steady_state``) -- so an UNMEASURED equilibration phase relaxes to
        # equilibrium, then a subsequent simulate carries that state over (no
        # resetConcentrations between them). ``t_end`` remains the max-time bound for the
        # run if steady state is not reached within the window. Additive: no existing
        # simulate action emits ``steady_state``; only parameter_scan did (its own path).
        if action_flag(sim_params.get('steady_state', 0), 'steady_state', where):
            run_kwargs['steady_state'] = True

        # Gap 2: stop_if
        stop_if = sim_params.get('stop_if')
        if stop_if is not None:
            stop_if = stop_if.strip().strip('"').strip("'")

        if method == 'psa':
            if state.method != 'psa' or state.poplevel != poplevel:
                state.sim = _runtime.bngsim.Simulator(
                    model,
                    method='psa',
                    poplevel=poplevel,
                    **self._sensitivity_request_kwargs('psa'),
                )
                state.method = 'psa'
                state.poplevel = poplevel
                state.carried_state = False   # a fresh simulator carries no state
                state.stopped_early = False
        elif state.method != method:
            state.sim = _runtime.bngsim.Simulator(
                model, method=method,
                **self._codegen_kwargs(method), **self._sensitivity_request_kwargs(method))
            state.method = method
            state.poplevel = None
            state.carried_state = False       # a fresh simulator carries no state
            state.stopped_early = False

        # Pre-equilibration sensitivity continuity (ADR-0052, GH #210 / #457): on the
        # gradient path, a measurement-phase simulate that continues a carried-over species
        # state (a prior run() on this same persistent simulator, no reset since -- e.g. the
        # steady-state equilibration phase) must seed its forward-sensitivity ICs from that
        # phase's final sensitivity ``dx_ss/dθ`` rather than zero. bngsim does the implicit-
        # function-theorem seeding when ``carry_sensitivities=True``; it *requires*
        # sensitivity_params and *raises* if sensitivities are requested on a carried-over
        # state without the flag (and, conversely, if the flag is set on a fresh run), so the
        # condition below mirrors bngsim's own carried-state notion exactly. The scalar path
        # (no _sensitivity_request) never sets it -- byte-identical pre-equilibration there.
        # carry_sensitivities requires sensitivity_params (an initial-condition column cannot be
        # carried across a stable steady state -- ∂x*/∂x(0) = 0 -- and the backend refuses it),
        # so the parameter axis is what gates the flag; an IC-only request never reaches here.
        req = self._sensitivity_request
        if (req is not None and self._run_sensitivity_params() and method == 'ode'
                and state.carried_state):
            if state.stopped_early:
                raise PybnfError(
                    "Model %s: the simulate action with suffix '%s' continues from the state a "
                    "stop_if run stopped at, on the gradient path. That state is put back at the "
                    "row where the stop condition held, as BNG2.pl leaves it, but bngsim cannot "
                    "put back its dx/dtheta there (it carries the one at the run's t_end), so "
                    "the derivatives of this action would be wrong."
                    % (self._grid_label(), suffix),
                    hint="Run a gradient-free job_type (e.g. job_type = de), or start this "
                         "action from the seed or from a state saved before the stop: a "
                         "resetConcentrations() to a snapshot taken after it brings the "
                         "stopped state back.")
            run_kwargs['carry_sensitivities'] = True

        if stop_if:
            state.sim.add_stop_condition(_stop_condition_at_output_steps(stop_if), label=stop_if)

        run_timeout = _normalize_sim_timeout(timeout, method=method)
        if run_timeout is not None:
            run_kwargs['timeout'] = run_timeout

        return _SimulateRunPlan(
            sim=state.sim, method=method, suffix=suffix, print_funcs=print_funcs,
            sample_times=sample_times, t_start=t_start, t_end=t_end, n_steps=n_steps,
            run_kwargs=run_kwargs, stop_if=stop_if,
        )

    def _grid_label(self):
        """The model name a grid refusal gives (grid.py); a test double built without
        ``__init__`` has none, and is named by its class."""
        return getattr(self, 'name', type(self).__name__)

    def _settle_after_run(self, state, plan, result):
        """Leave the model where BNG2.pl leaves it after a ``simulate`` (#1010): at the time of
        the run's last row, holding that row's state. BNG2.pl reads both back from the last
        row it wrote (BNGAction.pm 757-779).

        That row is the grid's end (``plan.t_end``) unless the run stopped early.

        * ``stop_if``: bngsim cuts its result at the first output row at which the condition
          holds (:func:`_stop_condition_at_output_steps`). Before 0.19 it checks the condition
          only after integrating the whole interval, so it leaves the model at ``t_end``.
          Every species is put back at the cut row
          (``Result.species`` holds every species of a network model,
          :meth:`_put_back_stop_row`) and the clock at its time. run_network can stop one or
          more rows earlier, on a regular grid too: it checks the condition against CVODE's
          internal state, which can be past the output time it writes by up to one of CVODE's
          own steps (lanl/PyBNF#1080). From A = 1000 at kdeg = 0.1 with ``t_end=>20`` and
          ``n_steps=>20``, ``Atot<520`` first holds at t = 6.54 and BNG2.pl's last row is t = 6,
          where the bridge's is 7; ``Atot<500`` first holds at 6.93 and both stop at 7. With
          ``n_steps=>200`` BNG2.pl stops ``Atot<500`` at 6.6, four rows before the bridge's 7.
          With ``sample_times=>[0.5,3.3,6.9,7.25,20]`` and a crossing at 6.93, BNG2.pl stops at
          6.9 where the bridge stops at 7.25. That depends on CVODE's steps and is not
          emulated. A
          stochastic method's ``stop_if`` never reaches here: BNG2.pl stops it between output
          times, and the bridge does not run it (grid.UNREAD_GRID_OPTIONS).
        * ``steady_state``: bngsim stops the run at steady state and holds that state; the
          clock is the last row's time, not ``t_end``.
        """
        end = plan.t_end
        stopped = plan.stopped
        if stopped:
            end = self._put_back_stop_row(plan.sim, result, plan.suffix)
        elif plan.run_kwargs.get('steady_state') and len(result.time):
            end = float(result.time[-1])
        state.current_time = end
        state.carried_state = True   # the simulator now holds an advanced state
        state.stopped_early = stopped

    def _put_back_stop_row(self, sim, result, suffix):
        """Put every species of ``sim``'s model back at the last row of a run cut short by
        ``stop_if``, and the clock at its time; return that time."""
        names = list(result.species_names)
        held = list(getattr(sim, 'species_names', names))
        species = np.asarray(result.species, dtype=float)
        if names != held or species.ndim != 2 or species.shape[1] != len(held) \
                or not len(result.time):
            raise PybnfError(
                "Model %s: the simulate action with suffix '%s' stopped early on stop_if, but "
                "the state it stopped at cannot be put back: its result reports %d species of "
                "the model's %d. BNG2.pl continues from that state; the bngsim bridge would "
                "continue from the run's t_end instead."
                % (self._grid_label(), suffix, len(names), len(held)),
                hint="Run the model with bngl_backend = bionetgen.")
        time = float(result.time[-1])
        if _runtime.BNGSIM_SET_STATE_TAKES_TIME:
            sim.set_state(species[-1], time=time)
        else:
            # bngsim 0.16.0 keeps its clock at t_end; the bridge's clock (the time returned
            # here) starts every later run, so nothing reads it (_bngsim_caps).
            sim.set_state(species[-1])
        return time

    @staticmethod
    def _run_prepared_simulate(plan, stop_log_label):
        """Run a prepared simulate() plan, handling stop_if/StopConditionMet.

        ``stop_log_label`` labels the info-log emitted when a stop condition
        fires ('stop_if triggered' vs 'protocol stop_if triggered'). A result cut
        short by a stop condition sets ``plan.stopped``, for :meth:`_settle_after_run`.
        """
        try:
            if plan.sample_times is not None:
                result = plan.sim.run(
                    t_span=(plan.sample_times[0], plan.sample_times[-1]),
                    n_points=len(plan.sample_times),
                    sample_times=plan.sample_times,
                    **plan.run_kwargs,
                )
            else:
                result = plan.sim.run(
                    t_span=(plan.t_start, plan.t_end),
                    n_points=plan.n_steps + 1,
                    **plan.run_kwargs,
                )
        except Exception as exc:
            if isinstance(exc, _runtime.bngsim.StopConditionMet):
                logger.info("%s: %s", stop_log_label, plan.stop_if)
                result = exc.result
                plan.stopped = True
            else:
                raise

        if plan.stop_if:
            plan.sim.clear_stop_conditions()

        return result

    def _codegen_kwargs(self, method='ode', sensitivities=None):
        """Return codegen keyword args for ODE Simulator construction.

        ``sensitivities`` says whether this construction carries forward
        sensitivities; ``None`` reads it off the model's request, which is right for
        every construction except one that drops the request (an unscored scan).

        A plain run with the artifact attached to the engine model
        (:func:`_attach_codegen`): none. The clone carries the artifact and the
        Simulator inherits it, without recomputing bngsim's codegen cache key.

        A plain run without one -- codegen disabled, or its build failed:
        ``codegen=False``. bngsim then neither retries a failed build on every
        construction (lanl/bngsim#826) nor, since lanl/bngsim#803, compiles a model of
        256 or more species on its own under ``PYBNF_NO_CODEGEN``.

        A sensitivity run: ``codegen=True``, whatever was built, so bngsim builds
        against the model as it stands rather than inheriting whatever the model
        carries. In an evaluation with conditions that is the base condition's own
        sensitivity artifact, which the conditions' models are cloned from, and
        :meth:`analytic_sens_rhs_status` leaves one on the base engine model too. A
        condition that overrides a derived parameter would otherwise run on a chain
        rule compiled for the base condition (lanl/bngsim#708). ``PYBNF_NO_CODEGEN``
        does not change this: a sensitivity right-hand side is compiled or there is
        none. Under ``BNGSIM_NO_CODEGEN``, nothing, and bngsim refuses the run with
        its own explanation.
        """
        if method != 'ode':
            return {}
        if sensitivities is None:
            sensitivities = bool(self._sensitivity_request_kwargs(method))
        if sensitivities:
            return {} if os.environ.get('BNGSIM_NO_CODEGEN') else {'codegen': True}
        return {} if getattr(self, '_codegen_so', '') else {'codegen': False}

    def _make_scan_simulator(self, model, method, poplevel):
        """Construct a fresh simulator for one parameter-scan point."""
        if method == 'psa':
            return _runtime.bngsim.Simulator(
                model,
                method='psa',
                poplevel=poplevel,
                **self._sensitivity_request_kwargs('psa'),
            )
        return _runtime.bngsim.Simulator(
            model, method=method,
            **self._codegen_kwargs(method), **self._sensitivity_request_kwargs(method))

    def _sync_species_initial_concentrations(self, model, per_action=False):
        """Re-evaluate .net species initializers using the model's current params.

        Writes every initializer and saves the result as the reset target, which keeps a later
        ``setParameter`` from moving an initial condition the evaluation already fixed. On the
        gradient path it also returns the initial-condition seeding the synced state has, so the
        caller can declare it after its reset (:func:`pybnf._bngsim_seeding.declare_rows`): the
        save here makes the baseline a captured state, which bngsim >= lanl/bngsim#982 seeds
        from nothing, while the state *is* a function of the parameters, because every
        evaluation re-derives it. The answer is read off a pristine twin
        (:meth:`_fresh_seed_rows`), not off ``model``, whose baseline may already be a captured
        one. ``None`` off the gradient path (``per_action``: see :meth:`_seed_rows_matter`).
        """
        if not self._net_species_initializers:
            return None
        rows = self._fresh_seed_rows(model) if self._seed_rows_matter(per_action) else None

        param_values = {}
        for pname in model.param_names:
            try:
                param_values[pname] = model.get_param(pname)
            except Exception:
                pass

        for species_name, expr_text in self._net_species_initializers:
            # An initial amount that cannot be re-derived, or set, used to be logged at debug
            # level and skipped, which left the species at its value from the previous
            # parameters: a wrong starting state with no error.
            try:
                value = _bngl_value(expr_text, param_values, source='network')
            except ValueError as exc:
                raise _bngl_failure(
                    exc, "Model %s: the initial amount of %s, %r, cannot be evaluated from the "
                    "current parameters: %s" % (self.name, species_name, expr_text, exc)) from exc
            try:
                model.set_concentration(species_name, value)
            except Exception as exc:
                raise PybnfError(
                    "Model %s: bngsim did not accept the initial amount %g for %s: %s"
                    % (self.name, value, species_name, exc)) from exc
        model.save_concentrations()
        return rows

    def _prepare_scan_point_model(
        self, model, param_name, value, concentration_overrides=None,
    ):
        """Clone the base model, apply the scan parameter, and refresh initials.

        ``concentration_overrides`` is the dict of active setConcentration()
        expressions seen since the last reset/save; each is re-evaluated
        against the *cloned* point model's parameter namespace (i.e. after
        the scan parameter has been set), then applied and baked into the
        clone's initial concentrations. See issue #46.
        """
        point_model = model.clone()
        if param_name:
            point_model.set_param(param_name, float(value))
        seed = self._sync_species_initial_concentrations(point_model, per_action=True)
        active_overrides = concentration_overrides or {}
        for species_name, expr in active_overrides.items():
            try:
                point_value = _eval_model_expression(expr, point_model)
            except ValueError as exc:
                raise _bngl_failure(
                    exc, 'Model %s: at a parameter_scan point, setConcentration("%s", "%s") '
                    'cannot be evaluated: %s' % (self.name, species_name, expr, exc)) from exc
            point_model.set_concentration(species_name, point_value)
        if active_overrides:
            point_model.save_concentrations()
        point_model.reset()
        if seed is not None:
            # The point starts fresh from the state just synced, so it is seeded as that state
            # is -- except where an active setConcentration() replaced a species' value, whose
            # seeding is then that expression's own derivative (#538's row).
            targets = list(self._sensitivity_request.params)
            for species_name, expr in active_overrides.items():
                seed[species_name] = self._intervention_seed(species_name, expr, targets,
                                                             point_model)
            where = 'a parameter_scan point (%s = %s)' % (param_name, value)
            declare_rows(point_model, seed, model_name=self.name, where=where)
            self._check_run_seeding(point_model, set(active_overrides), where=where)
            self._check_overridden_derived(point_model, where)
        return point_model

    def _run_ss_scan_threaded(
        self, model, param_name, points, method, poplevel,
        t_start, t_end, print_funcs, concentration_overrides=None,
        max_workers=4, timeout=None,
    ):
        """Run steady-state parameter scan with threaded parallelism.

        Prepares all point models sequentially (species initializer sync is not
        thread-safe), then submits steady_state() calls to a thread pool.
        Falls back to long time-course per point on non-convergence or error.
        """
        n_workers = min(len(points), max_workers)
        obs_names = []
        expr_names = []
        rows = []

        # Prepare models and simulators sequentially (not thread-safe)
        point_models = []
        point_sims = []
        for value in points:
            pm = self._prepare_scan_point_model(
                model, param_name, value,
                concentration_overrides=concentration_overrides,
            )
            ps = self._make_scan_simulator(pm, method, poplevel)
            point_models.append(pm)
            point_sims.append(ps)

        # Run steady_state() in parallel
        def _solve_ss(idx):
            """Returns (idx, ss_result_or_None, exception_or_None)."""
            try:
                ss_result = point_sims[idx].steady_state()
                return (idx, ss_result, None)
            except Exception as exc:
                return (idx, None, exc)

        ss_outcomes = [None] * len(points)
        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
            futures = {pool.submit(_solve_ss, i): i for i in range(len(points))}
            for fut in concurrent.futures.as_completed(futures):
                idx, ss_result, exc = fut.result()
                ss_outcomes[idx] = (ss_result, exc)

        # Process results and handle fallbacks
        for i, value in enumerate(points):
            ss_result, exc = ss_outcomes[i]
            ss_ok = False

            if exc is not None:
                logger.warning(
                    "BngsimModel: steady-state solver failed for %s=%s: %s. "
                    "Falling back to long time-course.",
                    param_name, value, exc,
                )
            elif ss_result.converged:
                point_model = point_models[i]
                for j, name in enumerate(ss_result.species_names):
                    point_model.set_concentration(
                        name, ss_result.concentrations[j],
                    )
                point_model.save_concentrations()
                point_model.reset()
                eval_sim = self._make_scan_simulator(point_model, 'ode', None)
                eval_kwargs = {}
                eval_timeout = _normalize_sim_timeout(timeout, method='ode')
                if eval_timeout is not None:
                    eval_kwargs['timeout'] = eval_timeout
                result = eval_sim.run(t_span=(0, 1e-10), n_points=2, **eval_kwargs)
                ss_ok = True
            else:
                logger.warning(
                    "BngsimModel: steady-state solver did not converge for "
                    "%s=%s (residual=%.2e). Falling back to long time-course.",
                    param_name, value, getattr(ss_result, 'residual', None),
                )

            if not ss_ok:
                fb_model = self._prepare_scan_point_model(
                    model, param_name, value,
                    concentration_overrides=concentration_overrides,
                )
                fb_sim = self._make_scan_simulator(fb_model, method, poplevel)
                fb_kwargs = {}
                fb_timeout = _normalize_sim_timeout(timeout, method=method)
                if fb_timeout is not None:
                    fb_kwargs['timeout'] = fb_timeout
                result = fb_sim.run(t_span=(t_start, t_end), n_points=2, **fb_kwargs)

            row, row_obs, row_expr = self._scan_result_to_row(
                result, value, print_functions=print_funcs,
            )
            if len(obs_names) == 0:
                obs_names = row_obs
                expr_names = row_expr
            rows.append(row)

        return rows, obs_names, expr_names

    def _run_parameter_scan(self, model, ps_params, is_bifurcate=False, action_index=0,
                            timeout=None, concentration_overrides=None, carried_state=False,
                            stopped_state=False):
        """Execute a parameter_scan() or bifurcate() action.

        Resolves the action's settings once, dispatches to the matching scan
        strategy, and assembles the per-point rows into a Data object. See the
        ``_scan_*`` helpers for each strategy.

        ``carried_state`` is True when a preceding ``simulate`` advanced the model
        off its seed state (a pre-equilibration + intervention, e.g. a
        preincubate->wash->dose-scan protocol; issue #474). Such a scan resets
        each point to the *carried* post-intervention state, not the ``.net``
        seed, so it routes to bngsim's native reset_conc-to-snapshot scan
        (:meth:`_scan_carried_state`, lanl/bngsim#11) rather than the
        seed-re-syncing hand-rolled strategies below (which are correct only for a
        fresh-from-seed dose-response, ADR-0046).
        """
        s = self._resolve_scan_settings(
            ps_params, is_bifurcate, action_index, timeout, concentration_overrides,
        )
        # Gate this scan's sensitivity request on whether its output is scored
        # (#475): set before any per-point Simulator below reads it (all scan
        # strategies build their simulators through _sensitivity_request_kwargs,
        # and _scan_carried_state's gate consults _action_bears_sensitivities).
        self._current_action_suffix = s.suffix
        # Reset the per-scan sensitivity accumulator (#476): a gradient-supporting
        # strategy (parity steady-state / independent, both reset-to-seed; and the
        # carried-state scan, #532) fills it with the per-dose-point tensors; every
        # other strategy leaves it None.
        self._pending_scan_sens = None
        if carried_state:
            rows, obs_names, expr_names = self._scan_carried_state(model, s, is_bifurcate,
                                                                   stopped_state)
        elif s.use_ss and s.reset_conc and s.ss_method == _SS_METHOD_NEWTON:
            rows, obs_names, expr_names = self._scan_newton_steady_state(model, s)
        elif s.use_ss and s.reset_conc:
            rows, obs_names, expr_names = self._scan_parity_steady_state(model, s)
        elif s.method == 'protocol':
            rows, obs_names, expr_names = self._scan_protocol(model, s)
        elif not s.reset_conc:
            rows, obs_names, expr_names = self._scan_continuation(model, s)
        else:
            rows, obs_names, expr_names = self._scan_independent(model, s)
        ds = self._assemble_scan_data(rows, obs_names, expr_names, s)
        # Gradient path (#476): stack the per-dose-point forward sensitivities the
        # strategy collected onto the assembled scan Data, so gradient assembly can
        # consume d(dose-response)/dtheta. None on the scalar path (accumulator never
        # filled) or when any point lacked a tensor -> byte-identical scalar Data.
        pending = self._pending_scan_sens
        if pending is not None:
            sens = stack_scan_sensitivities(pending)
            if sens is not None:
                ds[s.suffix].output_sensitivities = sens
        self._pending_scan_sens = None
        return ds

    def _resolve_scan_settings(self, ps_params, is_bifurcate, action_index, timeout,
                               concentration_overrides):
        """Parse a parameter_scan()/bifurcate() action into a `_ScanSettings` bundle.

        Resolves the seed, sample times, steady-state mode, method/poplevel, and
        per-point timeouts once, applying the bifurcate-specific overrides
        (reset_conc=False, ss_method=>"newton" downgrade) and the
        steady_state/method-compatibility fallback warnings.
        """
        concentration_overrides = concentration_overrides or {}
        param_name = ps_params.get('parameter', '')
        t_start = _eval_numeric(str(ps_params.get('t_start', 0)))
        suffix = ps_params.get('suffix', 'param_scan')
        scan_where = describe_action(self._grid_label(), ps_params, kind='parameter_scan')
        use_ss = int(action_flag(ps_params.get('steady_state', 0), 'steady_state', scan_where))
        ss_method = _normalize_ss_method(ps_params.get('ss_method'))
        print_funcs = action_flag(ps_params.get('print_functions', 0), 'print_functions',
                                  scan_where)
        method, poplevel = _normalize_action_method(
            ps_params.get('method', 'ode'),
            ps_params.get('poplevel'),
        )

        # Resolve seed once per scan action; bngsim varies per scan-point in
        # run_batch (base+i), and same-seed-different-θ in per-point fallback
        # produces distinct trajectories per the user's clarification.
        explicit_seed = None
        if 'seed' in ps_params:
            explicit_seed = int(_eval_numeric(str(ps_params['seed'])))
        if method in ('ssa', 'psa'):
            scan_seed = self._resolve_action_seed(
                explicit_seed=explicit_seed,
                action_index=action_index,
                suffix=suffix,
                method=method,
            )
        elif explicit_seed is not None:
            scan_seed = explicit_seed
        else:
            scan_seed = None

        # BNG2.pl runs simulate at each scan point, which requires t_end without sample_times
        # (grid.py); it used to default to 100 here. With sample_times, each point runs on
        # BNG2.pl's times for them, from t_start (#872): it used to start at the first listed
        # time, and to ignore a t_end before the last.
        sample_times, t_end = scan_output_grid(ps_params, describe_action(
            self._grid_label(), ps_params, 'bifurcate' if is_bifurcate else 'parameter_scan'),
            t_start=t_start, evaluate=lambda value: _eval_numeric(str(value)))

        # bifurcate forces reset_conc=False; parameter_scan defaults to True
        if is_bifurcate:
            reset_conc = False
        else:
            reset_conc = action_flag(ps_params.get('reset_conc', 1), 'reset_conc', scan_where)

        # bifurcate is a continuation scan: it carries state between points
        # (reset_conc=False) to trace hysteresis/multistability. Independent
        # per-point Newton (steady_state_batch) finds *a* root and can jump to
        # the wrong branch, destroying the hysteresis signal — so ss_method=>
        # "newton" is rejected here and downgraded to the parity ODE path.
        if is_bifurcate and ss_method == _SS_METHOD_NEWTON:
            logger.warning(
                "BngsimModel: ss_method=>\"newton\" is not supported for "
                "bifurcate continuation scans (it carries state between points "
                "to detect hysteresis, which independent-per-point Newton would "
                "destroy). Downgrading to BNG2.pl-parity integrate-to-steady-state."
            )
            ss_method = _SS_METHOD_PARITY

        if use_ss and method != 'ode':
            logger.warning(
                "BngsimModel: steady_state=>1 is only supported for ODE parameter scans. "
                "Falling back to time-course scan for method=%s.",
                method,
            )
            use_ss = 0

        points = _resolve_scan_points(ps_params)

        scan_timeout = _normalize_sim_timeout(timeout, method=method)
        scan_eval_timeout = _normalize_sim_timeout(timeout, method='ode')

        # BNG2.pl runs simulate at each point with the scan's options, stop_if included: the
        # point stops at the first of its output times at which the condition holds, and its
        # row is that one. So with a stop_if each point runs on its own output grid, the
        # scan's n_steps (or n_output_steps; one step by default) or sample_times, rather than
        # the two points that are enough for its final state. A protocol scan runs the
        # protocol's own simulate actions, whose options BNG2.pl reads instead.
        stop_if = ps_params.get('stop_if')
        if stop_if is not None and method != 'protocol':
            stop_if = str(stop_if).strip().strip('"').strip("'") or None
        else:
            stop_if = None
        step_key = 'n_steps' if 'n_steps' in ps_params else 'n_output_steps'
        stop_steps = (int(_eval_numeric(str(ps_params[step_key])))
                      if step_key in ps_params else 1)

        return _ScanSettings(
            param_name=param_name,
            t_start=t_start,
            t_end=t_end,
            suffix=suffix,
            use_ss=use_ss,
            ss_method=ss_method,
            print_funcs=print_funcs,
            method=method,
            poplevel=poplevel,
            scan_seed=scan_seed,
            sample_times=sample_times,
            reset_conc=reset_conc,
            points=points,
            concentration_overrides=concentration_overrides,
            timeout=timeout,
            scan_timeout=scan_timeout,
            scan_eval_timeout=scan_eval_timeout,
            stop_if=stop_if,
            stop_steps=stop_steps,
        )

    @staticmethod
    def _run_scan_point(sim, s, run):
        """``(result, stopped)`` of one scan point's ``run()`` on ``sim``, under the scan's
        ``stop_if`` when it has one: cut at the first output row at which the condition holds,
        which BNG2.pl's simulate at that point writes last and reads its row from."""
        if not s.stop_if:
            return run(), False
        sim.add_stop_condition(_stop_condition_at_output_steps(s.stop_if), label=s.stop_if)
        try:
            return run(), False
        except _runtime.bngsim.StopConditionMet as exc:
            logger.info('scan stop_if triggered: %s', s.stop_if)
            return exc.result, True
        finally:
            sim.clear_stop_conditions()

    def _scan_carried_state(self, model, s, is_bifurcate, stopped_state=False):
        """Scan invoked with a CARRIED model state -- a ``simulate`` advanced the
        system off its seed before the scan (pre-equilibration + intervention;
        issue #474, the preincubate->wash->dose-scan protocol).

        Uses bngsim's native ``Simulator.parameter_scan``/``bifurcate``
        (lanl/bngsim#11) whose ``reset_conc`` semantics match BNG2.pl: each point
        resets to the state **at scan invocation** (the carried post-intervention
        state -- receptors already loaded during the pre-incubation), assigns the
        scanned parameter, then replays the active ``setConcentration`` overrides
        (species that track the scanned parameter, e.g. the titrated competitor)
        via ``on_point`` -- WITHOUT re-deriving species from the ``.net`` seed
        initializers. Contrast :meth:`_prepare_scan_point_model` (the
        fresh-from-seed dose-response path, ADR-0046), whose seed re-sync would
        discard the pre-equilibrated state.

        Gradient path (#532): a *scored* carried-state scan is differentiable on
        bngsim>=0.12.0 (lanl/bngsim#81), which seeds each point's ``∂x(0)/∂θ`` from
        the ``dx/dθ`` of the snapshot it restores -- the pre-equilibration's -- rather
        than from the model's seed initial conditions, and resolves the ``on_point``
        hook's own rows through it (lanl/bngsim#111). The scan Simulator is therefore
        built sensitivity-bearing here, and each point's tensor is stacked down the dose
        axis exactly as a fresh-from-seed scan's is (#476). An older bngsim, which had
        no correct option to offer and refused, is refused here by name instead
        (:meth:`_require_carried_scan_sensitivities`). An incidental/unscored
        carried-state scan (#475) needs no sensitivities and runs on the ordinary
        sensitivity-free path, as before.
        """
        if s.stop_if:
            # bngsim's native scan checks a stop condition against each point's run and
            # raises out of the whole scan at the first point that stops.
            raise PybnfError(
                "Model %s: the parameter_scan with suffix '%s' has stop_if and starts from a "
                "carried state (a simulate ran before it with no resetConcentrations()). The "
                "bngsim bridge's carried-state scan cannot stop each point on it, as BNG2.pl's "
                "simulate at each point does." % (self._grid_label(), s.suffix),
                hint="Run the model with bngl_backend = bionetgen, or put a "
                     "resetConcentrations() before the scan.")
        bears = self._action_bears_sensitivities()
        if bears and stopped_state:
            raise PybnfError(
                "Model %s: the parameter_scan with suffix '%s' starts each point from the state a "
                "stop_if run stopped at, on the gradient path. That state is put back at the row "
                "where the stop condition held, as BNG2.pl leaves it, but bngsim cannot put back "
                "its dx/dtheta there, so the scan's derivatives would be wrong."
                % (self._grid_label(), s.suffix),
                hint="Run a gradient-free job_type (e.g. job_type = de), or start the scan "
                     "from the seed or from a state saved before the stop: a "
                     "resetConcentrations() to a snapshot taken after it brings the stopped "
                     "state back.")
        if bears:
            self._require_carried_scan_sensitivities(model, s)
            # bngsim writes the scanned parameter itself at each point, so a scan of a derived
            # parameter overrides it where the model cannot show it yet.
            self._check_overridden_derived(
                model, "the parameter_scan with suffix '%s'" % s.suffix,
                also_overridden=(s.param_name,))
        method = s.method
        if method == 'psa':
            sim = _runtime.bngsim.Simulator(model, method='psa', poplevel=s.poplevel)
        else:
            # A scored scan whose condition requests no column (#1002) runs plain.
            sens_kwargs = self._sensitivity_request_kwargs(method) if bears else {}
            sim = _runtime.bngsim.Simulator(
                model, method=method,
                **self._codegen_kwargs(method, sensitivities=bool(sens_kwargs)),
                **sens_kwargs)

        overrides = s.concentration_overrides or {}

        def on_point(point_model, value):
            # Replay the setConcentration expressions active at scan invocation
            # (issue #46) against each point's post-reset state -- re-evaluated
            # with the just-assigned scanned parameter, so a competitor whose
            # amount tracks the scanned dose (setConcentration("cold",
            # "dose*(NA*Vecf)")) is titrated per point. Species NOT named here
            # keep their carried snapshot value (the pre-equilibrated state).
            for species_name, expr in overrides.items():
                # Logged and skipped before #1051, which left the species at its carried value.
                try:
                    value = _eval_model_expression(expr, point_model)
                except ValueError as exc:
                    raise _bngl_failure(
                        exc, 'Model %s: at a parameter_scan point, setConcentration("%s", "%s") '
                        'cannot be evaluated: %s' % (self.name, species_name, expr, exc)) from exc
                try:
                    point_model.set_concentration(species_name, value)
                except Exception as exc:
                    raise PybnfError(
                        'Model %s: at a parameter_scan point, bngsim did not accept '
                        'setConcentration("%s", "%s"): %s'
                        % (self.name, species_name, expr, exc)) from exc

        n_points = len(s.sample_times) if s.sample_times is not None else 2
        scan_kwargs = dict(
            parameter=s.param_name,
            par_scan_vals=list(s.points),
            t_span=(s.t_start, s.t_end),
            n_points=n_points,
            steady_state=bool(s.use_ss),
        )
        if s.scan_seed is not None:
            scan_kwargs['seed'] = s.scan_seed
        if s.scan_timeout is not None:
            scan_kwargs['timeout'] = s.scan_timeout

        # bifurcate is the continuation sibling (reset_conc pinned False, no
        # per-point reset/override -- each point continues from the previous
        # point's end state); parameter_scan resets each point to the invocation
        # snapshot (reset_to=None) and replays overrides via on_point.
        if is_bifurcate:
            results = sim.bifurcate(**scan_kwargs)
        else:
            results = sim.parameter_scan(
                reset_conc=s.reset_conc, reset_to=None, on_point=on_point, **scan_kwargs)
        if not isinstance(results, list):
            results = [results]

        obs_names = []
        expr_names = []
        rows = []
        sens_slices = [] if bears else None
        for value, result in zip(s.points, results):
            row, row_obs, row_expr = self._scan_result_to_row(
                result, value, print_functions=s.print_funcs)
            if len(obs_names) == 0:
                obs_names = row_obs
                expr_names = row_expr
            rows.append(row)
            if sens_slices is not None:
                sens_slices.append(self._scan_point_sensitivities(result, s.print_funcs))
        if sens_slices is not None:
            self._pending_scan_sens = sens_slices
        return rows, obs_names, expr_names

    def _require_carried_scan_sensitivities(self, model, s):
        """Refuse a scored carried-state scan this backend cannot differentiate correctly (#532).

        Each refusal is a case where bngsim would either raise from inside the scan or have no
        derivative to give, and every one of them is decided *before* the scan runs so the fit
        reports why rather than returning a non-finite objective per start:

        * a bngsim older than 0.12.0, which refused every sensitivity-configured scan outright
          (the carry did not exist to offer);
        * a non-ODE scan, non-differentiable for the same reason a non-ODE ``simulate`` is
          (delegated, so the message is the one that path already gives);
        * an initial-condition (``sensitivity_ic``) axis, which has no meaning across the scan
          boundary -- each point starts from a snapshot, not from the model's own ICs;
        * scanning a differentiated parameter, whose carried ``∂x/∂θ`` was accumulated at the
          pre-scan value and cannot be composed with a point that pins the same symbol;
        * a live state carrying no ``dx/dθ`` at all, which means something between the
          equilibration and the scan dropped it.
        """
        if not _runtime.BNGSIM_HAS_SCAN_SENS_CARRY:
            raise PybnfError(
                "Model %s: a scored parameter_scan following a pre-equilibration (a carried, "
                "non-seed model state) needs a bngsim that carries the equilibration's dx/dtheta "
                "into the scan, which this build does not (bngsim %s). Upgrade to "
                "bngsim>=0.12.0 (lanl/bngsim#81), or run a gradient-free fit for a "
                "pre-equilibrated dose-response experiment."
                % (self.name, _runtime.BNGSIM_VERSION or 'unknown'))
        # Non-ODE refuses with the message the simulate() path already gives.
        if not self._sensitivity_request_kwargs(s.method):
            # This run requests no column at all: its condition's route reads none (#1002), so
            # nothing is carried into the scan and nothing it scans is differentiated. It runs
            # plain, and the assembly reads no tensor for that route.
            return
        # The axis this run requests (:meth:`_run_sensitivity_ic`), which is what it carries.
        ic = self._run_sensitivity_ic()
        if ic:
            raise PybnfError(
                "Model %s: a scored parameter_scan following a pre-equilibration cannot carry "
                "an initial-condition sensitivity axis (%s): each dose starts from the carried "
                "post-intervention snapshot, not from the model's initial conditions, so "
                "d(output)/d(initial condition) has no meaning across that boundary. Bind the "
                "free parameter to a model parameter id, or run a gradient-free fit."
                % (self.name, ', '.join(ic)))
        # Decided on the columns this run requests (:meth:`_run_sensitivity_params`): another
        # condition can bind the scanned parameter to a fitted one for a run of its own, and
        # this run then neither reads nor requests its column.
        if s.param_name in self._run_sensitivity_params():
            raise PybnfError(
                "Model %s: a scored parameter_scan following a pre-equilibration cannot scan "
                "'%s', which is also a fitted parameter this run differentiates. The carried "
                "d(state)/d(%s) was accumulated at the pre-scan value, and each dose overwrites "
                "that same symbol. Scan the dose/condition parameter the data sweeps, or run a "
                "gradient-free fit." % (self.name, s.param_name, s.param_name))
        core = getattr(model, '_core', None)
        if core is not None and not getattr(core, 'has_pending_sensitivity_seed', False):
            raise PybnfError(
                "Model %s: a scored parameter_scan following a pre-equilibration found no "
                "carried forward-sensitivity matrix dx/dtheta on the state each dose starts "
                "from, so the doses would be seeded as fresh starts -- wrong, not approximate. "
                "The equilibration phase must run on the gradient path with no "
                "resetConcentrations() between it and the scan." % self.name)

    _NEWTON_SCAN_HINT = (
        "In a BNGL parameter_scan, omit ss_method: the BNG2.pl-parity integrate-to-steady-state "
        "default differentiates this correctly. An edition-2 dose-response with no t_end: field "
        "asks for the Newton solve.")

    @staticmethod
    def _conserved_species(model):
        """The species some conservation law of ``model`` holds, by name.

        A coefficient that is rounding beside its law's largest is no member: bngsim's row
        reduction leaves 1e-17..1e-34 on species it touched in passing."""
        laws = getattr(model, 'conservation_laws', None) or {}
        names = list(model.species_names)
        held = set()
        for row in laws.get('coefficients', ()) or ():
            row = [float(c) for c in row]
            scale = max((abs(c) for c in row), default=0.0)
            held.update(names[j] for j, c in enumerate(row) if abs(c) > 1e-10 * scale)
        return held

    def _require_steady_state_ic_axis(self, model):
        """Refuse a scored Newton scan whose request names an initial-condition column for a
        species a conservation law holds, on every bngsim build (#992).

        A stable steady state forgets its initial conditions except through the conserved
        totals: for ``A <-> B``, ``B* = (A(0) + B(0)) kf/(kf + kr)``, so ``dB*/dB(0)`` is
        ``kf/(kf + kr)``, not 0. bngsim does not compute the initial-condition axis on a
        steady-state result (``SteadyStateResult.output_sensitivities(axis='ic')`` raises), and
        :meth:`_extract_ss_output_sensitivities` can only supply zeros, which are right for a
        species in no conservation law and wrong for one in a law. The request is the union over
        the model's experiments, so a column another experiment reads is refused here too; the
        integrate-to-steady-state default reads bngsim's own axis and is not affected."""
        _, requested = self._experiment_request()
        if not requested:
            return
        hit = sorted(set(requested) & self._conserved_species(model))
        if not hit:
            return
        raise PybnfError(
            "Model %s: a scored parameter_scan with ss_method=>\"newton\" would read the "
            "initial-condition sensitivity of %s, which a conservation law holds. Its steady "
            "state moves with that initial amount through the conserved total, and bngsim does "
            "not compute the initial-condition axis on a Newton steady state, so the column "
            "would be zero where it is not (lanl/PyBNF#992)." % (self.name, ', '.join(hit)),
            hint=[self._NEWTON_SCAN_HINT,
                  "Or run a gradient-free fit."])

    def _require_steady_state_seeding(self, point_model, params):
        """Refuse a scored Newton steady-state scan this bngsim build differentiates wrongly.

        A steady state forgets its initial conditions except through a conserved total: for
        ``A <-> B`` started at ``A0`` the equilibrium is ``B* = A0 kf/(kf + kr)``, so a
        parameter that seeds a species in a conservation law moves the steady state through it.
        A bngsim build without lanl/bngsim#704 returns that column as exactly zero from its
        Newton solve, while the integrate-to-steady-state path, which seeds the ODE
        sensitivities, gets it right. Refused only where it can matter -- a requested parameter
        that seeds a species some conservation law holds -- and only on a build that fails the
        witness (:func:`pybnf._bngsim_caps.steady_state_sensitivity_carries_ic_seeding`).

        Decided on the prepared dose point, whose seeding includes every row PyBNF declared:
        the ``.net`` initializers' and an active ``setConcentration`` intervention's alike
        (``setConcentration("A()","Atot")`` seeds ``A`` from ``Atot`` as surely as
        ``A() Atot`` does).
        """
        if not params or _runtime.steady_state_sensitivity_carries_ic_seeding():
            return
        rows = seed_rows(point_model, params) or {}
        seeded = {(species, p) for species, row in rows.items() for p in row if p in params}
        if not seeded:
            return
        held = self._conserved_species(point_model)
        hit = sorted((species, p) for species, p in seeded if species in held)
        if not hit:
            return
        raise PybnfError(
            "Model %s: a scored parameter_scan with ss_method=>\"newton\" differentiates its "
            "steady state with respect to %s, which set%s the initial amount of %s, a species "
            "in a conservation law. The steady state moves with that through the conserved "
            "total, and this bngsim build's Newton steady-state sensitivity returns that "
            "column as zero (lanl/bngsim#704), so the gradient would be silently wrong."
            % (self.name, ', '.join(sorted({p for _, p in hit})),
               's' if len({p for _, p in hit}) == 1 else '',
               ', '.join(sorted({species for species, _ in hit}))),
            hint=[self._NEWTON_SCAN_HINT,
                  "Or upgrade bngsim to a build with lanl/bngsim#704.",
                  "Or run a gradient-free fit."])

    def _scan_newton_steady_state(self, model, s):
        """steady_state=>1 + ss_method=>"newton"/"kinsol": KINSOL Newton per point.

        Uses the threaded batch path when safe (ODE, no expression-based species
        initializers, >=4 points); otherwise solves each dose-response point
        independently, falling back to a long time-course when the solver fails
        or does not converge.

        Gradient path (#478): the KINSOL algebraic solve returns ``dY_ss/dp``
        exactly (the implicit-function-theorem derivative on the analytical
        Jacobian, not FD), and bngsim>=0.11.35 (lanl/bngsim#12) maps it to
        observable/expression sensitivities on the ``SteadyStateResult`` -- so a
        *scored* Newton scan now collects ``d(dose-response)/dtheta`` per point
        exactly as the parity path does, making ``ss_method=>"newton"`` a genuine
        speed win under a gradient fit rather than the #476 fall-back-to-parity
        refusal. The gradient path runs the points **sequentially** (the KINSOL
        sensitivity solve is not confirmed thread-safe, mirroring how #476
        bypasses ``run_batch``) and reads each point's slice from the
        ``SteadyStateResult`` accessor when KINSOL converges, or -- on the
        non-convergence fallback -- from the CVODE long-time-course ``Result``,
        which is itself sensitivity-bearing; the two are byte-shape-identical so
        they stack down the dose axis together. A build without the accessor
        (bngsim<0.11.35) refuses cleanly with an upgrade hint; an
        incidental/unscored Newton scan runs sensitivity-free unchanged.
        """
        collect_sens = self._action_bears_sensitivities()
        if collect_sens and not _runtime.BNGSIM_HAS_SS_OUTPUT_SENS:
            raise PybnfError(
                "Model %s: a scored parameter_scan with ss_method=>\"newton\"/\"kinsol\" "
                "needs observable-level steady-state forward sensitivities, which this "
                "bngsim build does not provide (%s). Upgrade to bngsim>=0.11.35, omit "
                "ss_method (the BNG2.pl-parity integrate-to-steady-state default IS "
                "differentiable), or run a gradient-free fit."
                % (self.name,
                   _runtime.feature_missing_reason('output_sensitivities')
                   or 'SteadyStateResult.output_sensitivities unavailable'))
        param_name = s.param_name
        points = s.points
        method = s.method
        poplevel = s.poplevel
        t_start = s.t_start
        t_end = s.t_end
        print_funcs = s.print_funcs
        concentration_overrides = s.concentration_overrides
        timeout = s.timeout
        scan_timeout = s.scan_timeout
        scan_eval_timeout = s.scan_eval_timeout
        # Gradient path: ask KINSOL for dY_ss/dp against the fitted params.
        sens_params = self._run_sensitivity_params() if collect_sens else None
        if collect_sens:
            self._require_steady_state_ic_axis(model)
        obs_names = []
        expr_names = []
        rows = []
        # ss_method=>"newton" (opt-in accelerator): KINSOL Newton per
        # independent dose-response point. Use threaded path when safe:
        # ODE method, no expression-based species initializers, and enough
        # points to justify threading. The gradient path (#478) takes the
        # sequential loop instead -- it collects a per-point sensitivity tensor
        # (which the threaded path does not) and keeps the KINSOL sensitivity
        # solve off the thread pool.
        use_threaded_ss = (
            method == 'ode'
            and not self._net_species_initializers
            and len(points) >= 4
            and not collect_sens
        )
        if use_threaded_ss:
            rows, obs_names, expr_names = self._run_ss_scan_threaded(
                model, param_name, points, method, poplevel,
                t_start, t_end, print_funcs,
                concentration_overrides=concentration_overrides,
                timeout=timeout,
            )
        else:
            # Per-dose-point forward-sensitivity slices (#478); None on the scalar
            # path, so the accumulator below is left untouched there.
            sens_slices = []
            for index, value in enumerate(points):
                point_model = self._prepare_scan_point_model(
                    model,
                    param_name,
                    value,
                    concentration_overrides=concentration_overrides,
                )
                if sens_params and index == 0:
                    # Every point is prepared alike, so the first one's seeding answers for all.
                    self._require_steady_state_seeding(point_model,
                                                       self._experiment_request()[0])
                point_sim = self._make_scan_simulator(
                    point_model,
                    method,
                    poplevel,
                )
                ss_ok = False
                point_sens = None
                try:
                    # sens_params is None on the scalar path and a (possibly empty,
                    # IC-only fit) list on the gradient path; ask KINSOL for
                    # dY_ss/dp only when there is at least one parameter to solve.
                    ss_kwargs = {'sensitivity_params': sens_params} if sens_params else {}
                    ss_result = point_sim.steady_state(**ss_kwargs)
                    if ss_result.converged:
                        for i, name in enumerate(ss_result.species_names):
                            point_model.set_concentration(
                                name,
                                ss_result.concentrations[i],
                            )
                        point_model.save_concentrations()
                        point_model.reset()
                        eval_sim = self._make_scan_simulator(point_model, 'ode', None)
                        result = eval_sim.run(
                            t_span=(0, 1e-10), n_points=2,
                            **_with_sim_timeout({}, scan_eval_timeout),
                        )
                        if collect_sens:
                            # ∂g/∂θ at equilibrium comes from the KINSOL solve's
                            # implicit-function-theorem sensitivity -- NOT the tiny
                            # eval run above, whose fresh-IC sensitivities are ~0.
                            point_sens = self._extract_ss_output_sensitivities(
                                ss_result, print_funcs)
                        ss_ok = True
                    else:
                        logger.warning(
                            "BngsimModel: steady-state solver did not converge for "
                            "%s=%s (residual=%.2e). Falling back to long time-course.",
                            param_name, value, getattr(ss_result, 'residual', None),
                        )
                except Exception as exc:
                    logger.warning(
                        "BngsimModel: steady-state solver failed for %s=%s: %s. "
                        "Falling back to long time-course.",
                        param_name, value, exc,
                    )
                if not ss_ok:
                    # Fallback: simulate for a long time and take the final state.
                    # On the gradient path this CVODE run is itself sensitivity-
                    # configured, so its final-row ∂g/∂θ (integrated to t_end, at
                    # equilibrium) is read via the same extractor as the parity
                    # path -- byte-shape-identical to a converged Newton slice.
                    point_model = self._prepare_scan_point_model(
                        model, param_name, value,
                        concentration_overrides=concentration_overrides,
                    )
                    fallback_sim = self._make_scan_simulator(
                        point_model, method, poplevel,
                    )
                    result = fallback_sim.run(
                        t_span=(t_start, t_end), n_points=2,
                        **_with_sim_timeout({}, scan_timeout),
                    )
                    if collect_sens:
                        point_sens = self._scan_point_sensitivities(result, print_funcs)
                row, row_obs, row_expr = self._scan_result_to_row(
                    result, value, print_functions=print_funcs,
                )
                if len(obs_names) == 0:
                    obs_names = row_obs
                    expr_names = row_expr
                rows.append(row)
                sens_slices.append(point_sens)
            if collect_sens:
                self._pending_scan_sens = sens_slices
        return rows, obs_names, expr_names

    def _scan_parity_steady_state(self, model, s):
        """steady_state=>1, ss_method omitted/"integrate": BNG2.pl-parity per point.

        Integrates each independent point to steady state via
        run(steady_state=True) — the run_network -c ||f||2/n early-stop. The
        final integrated row IS the equilibrium for this point.
        """
        param_name = s.param_name
        points = s.points
        t_start = s.t_start
        t_end = s.t_end
        print_funcs = s.print_funcs
        concentration_overrides = s.concentration_overrides
        scan_eval_timeout = s.scan_eval_timeout
        obs_names = []
        expr_names = []
        rows = []
        # Gradient path (#476): each dose point is an independent, reset-to-seed
        # sensitivity-configured ODE run, so ∂obs/∂θ at its equilibrium row is
        # well-posed; collect it per point for stacking down the dose axis.
        sens_slices = []
        for value in points:
            point_model = self._prepare_scan_point_model(
                model, param_name, value,
                concentration_overrides=concentration_overrides,
            )
            point_sim = self._make_scan_simulator(point_model, 'ode', None)
            result = point_sim.run(
                t_span=(t_start, t_end), n_points=_SS_SCAN_N_POINTS,
                steady_state=True,
                **_with_sim_timeout({}, scan_eval_timeout),
            )
            if not int(result.solver_stats.get('steady_state_reached', 0)):
                logger.warning(
                    "BngsimModel: parity steady-state criterion not reached "
                    "for %s=%s within t_end=%s; using final integrated state.",
                    param_name, value, t_end,
                )
            row, row_obs, row_expr = self._scan_result_to_row(
                result, value, print_functions=print_funcs,
            )
            if len(obs_names) == 0:
                obs_names = row_obs
                expr_names = row_expr
            rows.append(row)
            sens_slices.append(self._scan_point_sensitivities(result, print_funcs))
        self._pending_scan_sens = sens_slices
        return rows, obs_names, expr_names

    def _scan_protocol(self, model, s):
        """method=>"protocol": run the begin protocol...end protocol block per point.

        Gradient path (#476): a per-point protocol chains several simulate phases
        (pre-equilibration, interventions) whose forward-sensitivity continuity is
        not yet wired for a scan, so a *scored* protocol scan refuses cleanly; an
        incidental one runs unchanged.
        """
        if self._action_bears_sensitivities():
            raise PybnfError(
                "Model %s: a scored parameter_scan with method=>\"protocol\" cannot be "
                "run on the gradient path -- per-point protocol forward sensitivities "
                "are not yet supported. Run a gradient-free fit." % self.name)
        param_name = s.param_name
        points = s.points
        print_funcs = s.print_funcs
        concentration_overrides = s.concentration_overrides
        timeout = s.timeout
        obs_names = []
        expr_names = []
        rows = []
        if not self._protocol:
            raise ValueError(
                'parameter_scan method=>"protocol" but no '
                'begin protocol...end protocol block found'
            )
        for value in points:
            point_model = self._prepare_scan_point_model(
                model, param_name, value,
                concentration_overrides=concentration_overrides,
            )
            last_result = self._run_protocol(point_model, timeout=timeout)
            if last_result is None:
                raise ValueError(
                    'protocol contains no simulate actions'
                )
            row, row_obs, row_expr = self._scan_result_to_row(
                last_result, value, print_functions=print_funcs,
            )
            if len(obs_names) == 0:
                obs_names = row_obs
                expr_names = row_expr
            rows.append(row)
        return rows, obs_names, expr_names

    def _scan_continuation(self, model, s):
        """bifurcate / reset_conc=>0: carry model state between points.

        When steady_state=>1, each point integrates to the parity steady state
        (run_network -c) carrying the previous point's equilibrium forward — the
        continuation that traces hysteresis. ss_method=>"newton" was already
        downgraded to parity in _resolve_scan_settings for bifurcate.

        Gradient path (#476): each point's initial state is the previous point's
        theta-dependent end state, so a correct sensitivity seed would have to be
        chained from point to point (dx0/dtheta != 0) -- not yet supported. A
        *scored* continuation / bifurcate refuses cleanly here; an incidental one
        runs unchanged.
        """
        if self._action_bears_sensitivities():
            raise PybnfError(
                "Model %s: a scored continuation parameter_scan (reset_conc=>0) or "
                "bifurcate cannot be run on the gradient path -- each point carries a "
                "parameter-dependent seed from the previous point, whose sensitivity "
                "seed-chaining is not yet supported. Use a reset-to-seed dose-response "
                "(reset_conc=>1, the default) or run a gradient-free fit." % self.name)
        param_name = s.param_name
        points = s.points
        method = s.method
        poplevel = s.poplevel
        use_ss = s.use_ss
        sample_times = s.sample_times
        scan_seed = s.scan_seed
        t_start = s.t_start
        t_end = s.t_end
        print_funcs = s.print_funcs
        scan_timeout = s.scan_timeout
        obs_names = []
        expr_names = []
        rows = []
        running_model = model.clone()
        for value in points:
            if param_name:
                running_model.set_param(param_name, float(value))
            self._sync_species_initial_concentrations(running_model, per_action=True)
            point_sim = self._make_scan_simulator(
                running_model,
                method,
                poplevel,
            )
            ss_kwargs = {'steady_state': True} if use_ss else {}
            if sample_times is not None:
                result, stopped = self._run_scan_point(point_sim, s, lambda: point_sim.run(
                    t_span=(sample_times[0], sample_times[-1]),
                    n_points=len(sample_times),
                    sample_times=sample_times,
                    seed=scan_seed,
                    **ss_kwargs,
                    **_with_sim_timeout({}, scan_timeout),
                ))
            else:
                result, stopped = self._run_scan_point(point_sim, s, lambda: point_sim.run(
                    t_span=(t_start, t_end),
                    n_points=(_SS_SCAN_N_POINTS if use_ss
                              else s.stop_steps + 1 if s.stop_if else 2),
                    seed=scan_seed,
                    **ss_kwargs,
                    **_with_sim_timeout({}, scan_timeout),
                ))
            if stopped:
                # The next point continues from where this one stopped, as in BNG2.pl.
                self._put_back_stop_row(point_sim, result, s.suffix)
            row, row_obs, row_expr = self._scan_result_to_row(
                result, value, print_functions=print_funcs,
            )
            if len(obs_names) == 0:
                obs_names = row_obs
                expr_names = row_expr
            rows.append(row)
        return rows, obs_names, expr_names

    def _scan_independent(self, model, s):
        """Default independent per-point scan: run_batch() when safe, else sequential.

        Uses bngsim run_batch() (parallel, parameter-only) when there are no
        expression-based species initializers, no active setConcentration()
        overrides, no sample_times, and >=4 points (issue #46); otherwise
        simulates each point independently. Falls back to the sequential path if
        run_batch() raises (re-raising SimulationTimeout).
        """
        param_name = s.param_name
        points = s.points
        method = s.method
        poplevel = s.poplevel
        t_start = s.t_start
        t_end = s.t_end
        print_funcs = s.print_funcs
        concentration_overrides = s.concentration_overrides
        sample_times = s.sample_times
        scan_seed = s.scan_seed
        scan_timeout = s.scan_timeout
        obs_names = []
        expr_names = []
        rows = []
        # Use run_batch() when safe: no expression-based species
        # initializers, no active setConcentration() overrides (each
        # point needs its own concentration setup, which run_batch's
        # parameter-only API cannot express), no sample_times, enough
        # points. Issue #46. On the gradient path (#476) an ODE scan's per-point
        # simulators are sensitivity-configured (ODE always bears, #457) and
        # run_batch() cannot return forward output sensitivities, so such a scan
        # takes the sequential per-point run() loop -- which both collects the
        # tensor (for a scored scan) and avoids a doomed run_batch()+fallback.
        gradient_ode = self._sensitivity_request is not None and method == 'ode'
        use_batch = (
            not self._net_species_initializers
            and not concentration_overrides
            and sample_times is None
            and len(points) >= 4
            and not gradient_ode
            and not s.stop_if
        )
        if use_batch:
            params = [{param_name: float(v)} for v in points]
            n_workers = min(len(points), 4)
            batch_sim = self._make_scan_simulator(model, method, poplevel)
            try:
                batch_results = batch_sim.run_batch(
                    t_span=(t_start, t_end),
                    n_points=2,
                    params=params,
                    num_processors=n_workers,
                    seed=scan_seed,
                    **_with_sim_timeout({}, scan_timeout),
                )
            except Exception as exc:
                if isinstance(exc, _runtime.bngsim.SimulationTimeout):
                    raise
                logger.warning(
                    "BngsimModel: run_batch() failed; falling back to "
                    "sequential scan.",
                    exc_info=True,
                )
                use_batch = False

        if use_batch:
            for i, value in enumerate(points):
                row, row_obs, row_expr = self._scan_result_to_row(
                    batch_results[i], value, print_functions=print_funcs,
                )
                if len(obs_names) == 0:
                    obs_names = row_obs
                    expr_names = row_expr
                rows.append(row)
        else:
            # Gradient path (#476): each independent, reset-to-seed point is a
            # sensitivity-configured ODE run, so collect ∂obs/∂θ at its final row
            # for stacking down the dose axis (None on the scalar path).
            sens_slices = []
            for value in points:
                point_model = self._prepare_scan_point_model(
                    model,
                    param_name,
                    value,
                    concentration_overrides=concentration_overrides,
                )
                point_sim = self._make_scan_simulator(
                    point_model,
                    method,
                    poplevel,
                )
                if sample_times is not None:
                    result, _stopped = self._run_scan_point(point_sim, s, lambda: point_sim.run(
                        t_span=(sample_times[0], sample_times[-1]),
                        n_points=len(sample_times),
                        sample_times=sample_times,
                        seed=scan_seed,
                        **_with_sim_timeout({}, scan_timeout),
                    ))
                else:
                    result, _stopped = self._run_scan_point(point_sim, s, lambda: point_sim.run(
                        t_span=(t_start, t_end),
                        n_points=s.stop_steps + 1 if s.stop_if else 2,
                        seed=scan_seed,
                        **_with_sim_timeout({}, scan_timeout),
                    ))
                row, row_obs, row_expr = self._scan_result_to_row(
                    result, value, print_functions=print_funcs,
                )
                if len(obs_names) == 0:
                    obs_names = row_obs
                    expr_names = row_expr
                rows.append(row)
                sens_slices.append(self._scan_point_sensitivities(result, print_funcs))
            self._pending_scan_sens = sens_slices
        return rows, obs_names, expr_names

    def _assemble_scan_data(self, rows, obs_names, expr_names, s):
        """Stack the per-point scan rows into a Data object keyed by the scan suffix."""
        if rows:
            arr = np.vstack(rows)
        else:
            arr = np.zeros((0, 1))

        headers = [s.param_name] + obs_names + expr_names
        return {s.suffix: Data.from_columns(arr, headers)}

    @staticmethod
    def _scan_result_to_row(result, scan_value, print_functions=False):
        """Convert the final point of a scan result into one row plus headers."""
        obs_names = list(result.observable_names)
        obs_array = np.asarray(result.observables)
        if obs_array.ndim == 2 and obs_array.shape[0] > 0:
            final_obs = obs_array[-1, :]
        else:
            final_obs = np.array([])

        if print_functions:
            expr_names = list(result.expression_names)
            expr_array = np.asarray(result.expressions)
            if expr_array.ndim == 2 and expr_array.shape[0] > 0 and expr_array.shape[1] > 0:
                final_expr = expr_array[-1, :]
            else:
                final_expr = np.array([])
        else:
            expr_names = []
            final_expr = np.array([])

        row = np.concatenate((
            np.array([scan_value], dtype=float),
            np.asarray(final_obs, dtype=float),
            np.asarray(final_expr, dtype=float),
        ))
        return row, obs_names, expr_names

    @staticmethod
    def _build_data(result, print_functions=False):
        """Convert a bngsim Result to a PyBNF Data object (time + obs + expr).

        The pure scalar-path conversion: no sensitivities. Kept static and
        unchanged so the network-free backend (``nf_model``) can reuse it and so
        the scalar-path :class:`Data` stays byte-identical to before the gradient
        path existed. :meth:`_result_to_data` layers sensitivities on top.
        """
        obs_names = list(result.observable_names)
        n_times = result.n_times
        n_obs = result.n_observables

        if print_functions:
            expr_names = list(result.expression_names)
            expr_array = np.asarray(result.expressions)
            n_expr = len(expr_names)
        else:
            expr_names = []
            expr_array = np.zeros((n_times, 0))
            n_expr = 0

        arr = np.zeros((n_times, 1 + n_obs + n_expr))
        arr[:, 0] = result.time
        obs_array = np.asarray(result.observables)
        arr[:, 1:1 + n_obs] = obs_array
        if n_expr > 0 and expr_array.size > 0:
            arr[:, 1 + n_obs:] = expr_array

        headers = ['time'] + obs_names + expr_names
        return Data.from_columns(arr, headers)

    def _result_to_data(self, result, print_functions=False):
        """Convert a bngsim Result to a PyBNF Data object.

        Scalar path: returns :meth:`_build_data` verbatim (``output_sensitivities``
        stays ``None``). Gradient path (``_sensitivity_request`` active): also
        attaches the native-space forward-sensitivity tensor keyed by the same
        observable/expression selectors as the Data columns (#385/#447). The
        attachment never perturbs the value columns -- it is read off the same
        Result -- so a gradient-path Data's numeric trajectory is whatever bngsim
        integrated; only the scalar path is guaranteed byte-identical to before.
        """
        data = self._build_data(result, print_functions=print_functions)
        if self._sensitivity_request is not None and getattr(
                result, 'has_sensitivities', False) or getattr(
                result, 'has_sensitivities_ic', False):
            data.output_sensitivities = self._extract_output_sensitivities(
                result, print_functions)
        return data

    @staticmethod
    def _differentiable_expression_names(result):
        """The expressions on ``result`` that bngsim can hand back an output sensitivity for.

        bngsim differentiates a global function symbolically (lanl/bngsim#198) and
        **refuses**, per function, any body carrying a non-differentiable construct --
        an ``if()`` conditional, a comparison, ``min``/``max``/``abs``/``floor``, a table
        function. It records the per-function verdict on the Result, and
        ``output_sensitivities`` raises ``ValueError`` if a refused function is among the
        requested selectors. ``has_sensitivities_expressions`` is only "some expression
        block exists", not "every expression is differentiable", so it cannot stand in.

        Asking for a refused selector fails the whole simulation, and a *scored* column
        is almost never one of these functions -- so filter them out. This matters for
        any piecewise model: an epidemic model whose rates switch at ``if(t >= tau)``
        has every one of its functions refused, and before this filter every simulation
        of such a model died with ``ValueError`` on the gradient path, making the fit's
        objective ``inf`` everywhere. Should a scored column genuinely be a refused
        expression, its absence surfaces later as a clean "no sensitivity column"
        gradient error rather than a dead simulation.

        Empty support map (an older bngsim, or a Result loaded from disk) ⇒ no verdicts
        to filter on ⇒ every expression is kept, exactly as before.
        """
        names = list(getattr(result, 'expression_names', None) or [])
        support = getattr(result, '_expression_sens_support', None) or {}
        if not support:
            return names
        return [name for name in names if support.get(name) is None]

    @classmethod
    def _extract_output_sensitivities(cls, result, print_functions):
        """Read the native-space ∂g/∂θ tensor off a sensitivity-bearing Result.

        Selectors mirror the Data columns -- ``observable:<name>`` for every
        observable, plus ``expression:<name>`` for each *differentiable* expression
        (:meth:`_differentiable_expression_names`) when ``print_functions`` is on and
        the backend computed expression sensitivities. The ``parameter`` axis is read
        whenever sensitivity params were requested; the ``ic`` axis whenever IC species
        were.
        """
        selectors = ['observable:%s' % name for name in result.observable_names]
        if print_functions and getattr(result, 'has_sensitivities_expressions', False):
            selectors += ['expression:%s' % name
                          for name in cls._differentiable_expression_names(result)]
        param_names = list(result.sensitivity_params)
        ic_species = list(result.sensitivity_ic_species)
        d_param = None
        if param_names:
            d_param = np.asarray(
                result.output_sensitivities(selectors, axis='parameter'), dtype=float)
        d_ic = None
        if ic_species:
            d_ic = np.asarray(
                result.output_sensitivities(selectors, axis='ic'), dtype=float)
        return OutputSensitivities(
            selectors=selectors, param_names=param_names, ic_species=ic_species,
            d_param=d_param, d_ic=d_ic,
        )

    def _extract_ss_output_sensitivities(self, ss_result, print_functions):
        """Read the observable/expression ∂g/∂θ tensor off a KINSOL ``SteadyStateResult`` (#478).

        The Newton/KINSOL algebraic solve returns ``dY_ss/dp`` **exactly** (the
        implicit-function-theorem derivative on the analytical Jacobian, not FD);
        bngsim>=0.11.35 (lanl/bngsim#12) maps it through the observable/function
        Jacobian and exposes it via ``SteadyStateResult.output_sensitivities``
        with the same ``observable:``/``expression:`` selectors the CVODE
        ``Result`` uses -- so this mirrors :meth:`_extract_output_sensitivities`
        exactly, differing only in two structural ways:

        * A ``SteadyStateResult`` is a single equilibrium point, so its tensor has
          no leading time axis (shape ``(n_selectors, n_params)``). We add a
          singleton row so the layout is ``(1, n_selectors, n_params)`` -- the
          same rank a time-course tensor has, letting
          :func:`~pybnf.data.stack_scan_sensitivities` pick the final row
          (``[-1]``) identically for a converged Newton point and a CVODE
          fallback point.
        * The IC axis is reported as zero, which is right only for a species in no
          conservation law: a stable steady state forgets its initial conditions
          (``∂x*/∂x(0)=0``, #457) except through the conserved totals, which move with
          the initial amounts of the species they hold (``A <-> B``:
          ``dB*/dB(0) = kf/(kf + kr)``). bngsim does not compute the ``ic`` axis on a
          ``SteadyStateResult``, so a request that names one for a conserved species is
          refused before the scan runs (:meth:`_require_steady_state_ic_axis`, #992);
          every column that reaches here is one whose zero is the true value.
        """
        selectors = ['observable:%s' % name for name in ss_result.observable_names]
        if print_functions and getattr(ss_result, 'expression_names', None):
            selectors += ['expression:%s' % name
                          for name in self._differentiable_expression_names(ss_result)]
        param_names = list(ss_result.sensitivity_params)
        d_param = None
        if param_names:
            # (n_selectors, n_params) -> (1, n_selectors, n_params): a singleton
            # equilibrium "row" so the stacker's final-row selection is uniform.
            d_param = np.asarray(
                ss_result.output_sensitivities(selectors, axis='parameter'),
                dtype=float,
            )[np.newaxis, ...]
        # The axis the scan point requested (:meth:`_run_sensitivity_ic`); bngsim does not
        # report it on a steady-state result, so it is read off the request.
        ic_species = self._run_sensitivity_ic()
        d_ic = None
        if ic_species:
            d_ic = np.zeros((1, len(selectors), len(ic_species)), dtype=float)
        return OutputSensitivities(
            selectors=selectors, param_names=param_names, ic_species=ic_species,
            d_param=d_param, d_ic=d_ic,
        )

    def _scan_point_sensitivities(self, result, print_functions):
        """Per-dose-point forward-sensitivity tensor for a reset-to-seed scan point (#476).

        ``None`` on the scalar path (no request) or when the point's ``Result`` carries
        no tensor (a non-ODE / non-sensitivity run); otherwise the full per-point
        :class:`~pybnf.data.OutputSensitivities` (all integrated rows), whose final row
        the scan stacks down the dose axis (:func:`pybnf.data.stack_scan_sensitivities`).
        Reuses :meth:`_extract_output_sensitivities` so the scan tensor's selectors /
        axis labels are byte-identical to the time-course path's.

        A point carrying only, or also, an initial-condition axis is kept. The condition used to
        read ``not has_sensitivities or has_sensitivities_ic``, which dropped exactly the
        tensors #530 meant to admit; a scan whose route read that axis then lost its whole
        tensor, and the assembly reported "no forward-sensitivity tensor" (#992)."""
        if self._sensitivity_request is None or not (
                getattr(result, 'has_sensitivities', False)
                or getattr(result, 'has_sensitivities_ic', False)):
            return None
        return self._extract_output_sensitivities(result, print_functions)

    def _get_mutant_model_bngsim(self, mut, unrun_engine):
        """Create a mutant copy on its own clone of ``unrun_engine``: this model's engine as
        :meth:`execute` received it, before the base run's actions changed any parameter (#869).

        The base value a relative perturbation of a non-free target starts from is read from
        the mutant's clone once this point's free parameters are written into it, so it is the
        model's declared value, not one the base run left -- and a derived target (``kd =
        koff/kon`` with ``kon`` free) is read at this point's ``kon``, not at the value the
        ``.net`` was generated with. The mutant's own execute writes the same values again."""
        mut_model = self._copy_with_engine(unrun_engine)
        base_engine = mut_model.__dict__.get('_engine_model')
        if base_engine is not None and self.param_set is not None:
            # A free parameter this model does not declare belongs to another model of a
            # multi-model fit; execute warns about it when it applies the vector.
            declared = set(base_engine.param_names)
            for pname in self.param_set.keys():
                if pname in declared:
                    base_engine.set_param(pname, self.param_set[pname])
        mut_model.param_set = _build_mutant_param_set(self.param_set, mut, base_engine)
        # A mutant's action output is scored under ``<action suffix><mut.suffix>``
        # in the parent's dataset, so fold its suffix onto each action's own suffix
        # when keying the scored set for the #475 gate (the shallow copy already
        # shares the base model's _scored_suffixes / _sensitivity_request).
        mut_model._sensitivity_offset = mut.suffix
        # The copy's param_set also holds the condition's own targets (a constant ``V = 30``),
        # which are not fitted; keep the configuration's free parameters beside it.
        mut_model._free_parameter_names = self._fitted_parameter_names()
        return mut_model

    def __copy__(self):
        """A shallow copy with its own clone of the engine model.

        Without it, ``copy.copy`` goes through ``__getstate__``/``__setstate__``, the
        pickling hooks for Dask, so every per-evaluation copy re-loaded the ``.net``
        file and rebuilt codegen, for an engine model its caller then replaced with a
        clone anyway. The clone carries the codegen artifact and the derived Jacobian.
        It is taken here rather than left to the callers, so no copy can share an
        engine model, and so a ``set_param`` on one, with the model it came from.
        """
        return self._copy_with_engine(self.__dict__.get('_engine_model'))

    def _copy_with_engine(self, engine):
        """A shallow copy of this model whose engine model is a fresh clone of ``engine``
        (``None`` leaves the copy without one, as for an unpickled template)."""
        new = object.__new__(type(self))
        new.__dict__.update(self.__dict__)
        if engine is not None:
            new._engine_model = engine.clone()
        return new

    def __getstate__(self):
        """Support pickling for Dask workers by dropping the C++ model object."""
        state = self.__dict__.copy()
        state.pop('_engine_model', None)
        state.pop('_codegen_so', None)
        return state

    def __setstate__(self, state):
        """Restore from pickle by re-loading the .net file."""
        self.__dict__.update(state)
        if hasattr(self, '_net_path') and self._net_path:
            self._engine_model = _runtime.bngsim.Model.from_net(self._net_path)
            self._codegen_so = _attach_codegen(self._engine_model)
        else:
            raise RuntimeError("Cannot unpickle BngsimModel: no _net_path")

    def save(self, file_prefix, **kwargs):
        """Still write debug/export files via the NetModel implementation."""
        super().save(file_prefix)
