"""Pure expression / parameter evaluation for the bngsim_model package.

BNGL math the bridges compute themselves (action arguments, the network-free parameters
block, re-derived initial amounts), BNGL parameter-block and .net species-initializer
parsing, and mutant param-set construction. No simulator dependency, so this module is
importable and unit-testable on the bngsim-less CI tier.

All of that math goes through :func:`_bngl_value`, which reads it as BioNetGen does. It used
to go through Python's ``eval``, where ``^`` is bitwise exclusive or: ``10^5`` was 15 and
``10^-12`` was -2, with no error.
"""


import re

import numpy as np

from .._bngl_expr import (BnglArithmeticError, BnglExpressionError, _tokenize,
                          evaluate_expression)
from .._bngl_parameters import parameter_definitions
from ..gradient import derivative
from ..gradient.routing import IC, SeedTerm
from ..printing import PybnfError
from ..pset import FreeParameter, PSet


def _bngl_value(text, symbols=None, source='bngl'):
    """``text`` evaluated as BNGL arithmetic against ``symbols`` (name -> number).

    BNGL, not Python: ``^`` is a power and groups from the left, ``ln`` is the natural
    logarithm, ``_pi()`` and ``_e()`` are the constants, and ``rint`` rounds half up. A name
    BNGL does not have (``log``, ``pow``, ``floor``, ``pi``) is an error, as it is in BNG2.pl.
    ``source`` is ``'bngl'`` for model and action text and ``'network'`` for text read from a
    network file. Each refuses the forms BioNetGen's simulators read differently from BNGL
    (see :func:`pybnf._bngl_expr.evaluate_expression`), such as ``-2^2``. Raises
    :class:`BnglExpressionError`, a ``ValueError``.
    """
    return evaluate_expression(text, dict(symbols or {}), source=source)


def _bngl_failure(exc, message):
    """The error to raise when model math the bridge evaluates during a simulation fails.

    A value that is undefined at this parameter set (a division by zero, a power or function
    outside its domain) is one failed simulation, as an integrator failure is. Anything else
    (an unknown name, a syntax error, a minus sign before a power) is a property of the model
    that every evaluation will hit, so it is a :class:`PybnfError`, which ends the run with
    the reason instead of scoring each job as a failure.
    """
    from ..pset import FailedSimulationError
    if isinstance(exc, BnglArithmeticError):
        return FailedSimulationError(message)
    return PybnfError(message)


#: The BNGL action arguments that are an ODE integrator's error tolerances.
TOLERANCE_KEYS = ('atol', 'rtol')


def action_tolerance(value, key, where):
    """An action's ``atol=>`` or ``rtol=>`` as the number every path integrates with (#1038).

    Read as :func:`_eval_numeric` reads it, so ``atol=>1e-6/10`` means ``1e-7`` on the
    ordinary path, on a multiple-shooting segment and in the load-time check alike; multiple
    shooting used to read it with ``float()`` and drop what that could not parse. Refused
    unless it is a finite number of at least 0, which is what CVODE accepts: what bngsim or
    run_network did with anything else was left to them, and every simulation failing was one
    outcome. ``where`` names the action for the message.
    """
    try:
        number = _eval_numeric(str(value))
    except Exception as exc:     # an unknown name, or arithmetic that fails (1/0): not a number
        raise PybnfError(
            '%s sets %s=>%s, which does not evaluate to a number: %s'
            % (where, key, value, getattr(exc, 'message', exc))) from exc
    if not np.isfinite(number) or number < 0:
        raise PybnfError(
            '%s sets %s=>%s, which is %r. An ODE error tolerance must be a finite number '
            'of at least 0.' % (where, key, value, float(number)))
    return float(number)


def action_flag(value, key, where):
    """An action's on/off setting (``continue``, ``steady_state``, ``print_functions``,
    ``reset_conc``) as the bngsim bridges read it: BNGL arithmetic, on when not zero, so
    ``steady_state=>2-1`` is on, and so is ``0.5``, as it is to BNG2.pl's Perl and to
    :mod:`pybnf.bngsim_model.grid` (``int()`` read it as off). A value that does not evaluate
    to a finite number (``true``, ``1/0``) is refused, naming the setting: it used to be off on
    multiple shooting's segment backend, and ``1/0`` failed every simulation as a property of
    the point on the ordinary path. ``where`` names the action for the message.
    """
    try:
        number = float(_eval_numeric(str(value)))
        if not np.isfinite(number):
            raise ValueError('%r is not finite' % number)
        return number != 0.0
    except Exception as exc:     # an unknown name, 1/0, an infinite value: not a setting
        raise PybnfError(
            '%s sets %s=>%s, which does not evaluate to a number: %s'
            % (where, key, value, getattr(exc, 'message', exc))) from exc


def _eval_numeric(expr_str, extra_ns=None):
    """A numeric action argument (``setParameter``'s value, ``t_end=>...``) as a number.

    Surrounding quotes are removed and the text is read as BNGL arithmetic, which is how
    BNG2.pl reads a quoted value of ``setParameter``, ``setConcentration``,
    ``addConcentration``, ``t_start`` and ``t_end``. An unquoted argument is Perl to BNG2.pl,
    where ``^`` is exclusive or and ``log`` and ``int`` are Perl's functions. So when the model
    loads, :class:`pybnf.pset.BNGLModel` refuses an unquoted ``^``, ``**`` or function call,
    and a quoted ``^`` anywhere BNG2.pl does not evaluate it. What reaches here is either
    plain arithmetic, which Perl and BNGL read alike, or a quoted BNGL expression.
    """
    text = expr_str.strip().strip('"').strip("'")
    try:
        return float(text)
    except (ValueError, TypeError):
        pass
    try:
        return _bngl_value(text, extra_ns)
    except BnglExpressionError as exc:
        # A PybnfError ends the run with the reason. A plain error here was scored as one
        # failed simulation per job, with "unknown error", and the fit went on.
        raise _bngl_failure(
            exc, 'The action argument %s cannot be evaluated: %s' % (expr_str.strip(), exc)
        ) from exc


def _model_param_values(model):
    """Return current model parameter values keyed by name."""
    values = {}
    for pname in model.param_names:
        try:
            values[pname] = model.get_param(pname)
        except Exception:
            pass
    return values


def _eval_model_expression(expr, model):
    """Evaluate a BNGL action expression against current model parameters."""
    return _bngl_value(expr, _model_param_values(model))


def _nominal_param_value(engine_model, name):
    """Current value of a model parameter that is *not* in the fit vector -- a fixed
    ``condition:`` target (ADR-0027) -- read from the engine model's parameter table."""
    if engine_model is not None:
        try:
            return engine_model.get_param(name)
        except Exception:
            pass
    raise PybnfError(
        f"Condition perturbs '{name}', which is neither a free parameter nor a "
        f"parameter of this model. Check the perturbation-target spelling; a species "
        f"initial-amount target must be a pattern (contain '(') used in a "
        f"preequilibration protocol (ADR-0052), not a bare parameter."
    )


def _build_mutant_param_set(param_set, mut, engine_model=None):
    """Apply a MutationSet to a copy of param_set's values and return a new PSet.

    Shared by the net (:class:`BngsimModel`) and network-free
    (:class:`BngsimNfModel`) mutant builders, which differ only in whether they
    also clone an engine model.

    ``param_set`` is the fit vector (free parameters). A ``condition:`` may also
    perturb a **fixed** model parameter -- a first-class condition target (ADR-0027):
    an isoform-ablation ``b2 = 0`` on a parameter held at its nominal, or a knockout /
    seed swap ``MEK1_0 = 0`` on a parameter that only seeds a species' initial
    concentration. Seed any such non-free target from the engine model's current value
    (``engine_model``) so a relative op has a base and an absolute op is well-formed;
    the override then rides ``param_set`` into ``execute``'s ``set_param`` and
    ``_sync_species_initial_concentrations`` (so an IC-seeding param propagates to the
    initial concentration). Without this a non-free condition target raised
    ``KeyError`` -- an edition-2 regression versus the legacy per-variant model files.
    """
    # The original fit-vector snapshot, distinct from ``params`` (which accumulates the
    # mutations + any seeded non-free target below): a parameter-reference perturbation
    # (a per-condition estimated initial condition, ADR-0076) resolves against the fit
    # vector, not an intermediate mutated value, so it reads this snapshot.
    param_values = {p.name: p.value for p in param_set}
    params = dict(param_values)
    for mi in mut:
        if mi.name in params:
            base = params[mi.name]
        elif getattr(mi, 'is_species', False):
            base = None  # mutate() raises the species-inline-only error (ADR-0052)
        else:
            base = _nominal_param_value(engine_model, mi.name)
        params[mi.name] = mi.mutate(base, param_values)
    mut_param_list = [
        FreeParameter(
            pname,
            'var',
            params[pname],
            None,
            value=params[pname],
            bounded=False,
        )
        for pname in params
    ]
    return PSet(mut_param_list)


def _parse_net_species_initializers(net_lines):
    """Extract (species_name, initial_expr) pairs from a BNG .net file."""
    initializers = []
    in_block = False

    for raw_line in net_lines:
        stripped = raw_line.strip()
        if re.match(r'begin\s+species', stripped):
            in_block = True
            continue
        if re.match(r'end\s+species', stripped):
            break
        if not in_block:
            continue

        line = raw_line.split('#', 1)[0].strip()
        if not line:
            continue

        match = re.match(r'\s*\d+\s+(\S+)\s+(.+?)\s*$', line)
        if match:
            initializers.append((match.group(1), match.group(2).strip()))

    return initializers


def _net_species_ic_seed_map(species_initializers, param_names):
    """Map a model parameter to the species initial values it seeds in a .net species block,
    with each ``d(IC)/d(param)``, for the gradient router's per-condition estimated initial
    condition composition (ADR-0076, #511/#530).

    A free parameter a condition assigns to a seeding parameter reaches the trajectory through
    the seeded species' initial-condition sensitivity axis, scaled by that derivative: ``1`` for
    the bare ``species <- p``, ``2`` for ``2*p``, ``-1`` for ``total - p``, and one term per
    species when the parameter seeds several. A parameter whose seeding lies outside the
    arithmetic grammar (:mod:`pybnf.gradient.derivative`) maps to ``None`` -- present but
    non-routable -- so the router refuses rather than emitting a wrong column.
    """
    param_set = set(param_names)
    token = re.compile(r'[A-Za-z_]\w*')
    terms = {}
    blocked = set()
    for species, expr in species_initializers:
        inputs = sorted({t for t in token.findall(expr) if t in param_set})
        if not inputs:
            continue
        try:
            tree = derivative.from_python_expression(expr)
        except derivative.NotDifferentiable:
            blocked.update(inputs)
            continue
        for param in inputs:
            try:
                node = derivative.differentiate(tree, param)
            except derivative.NotDifferentiable:
                blocked.add(param)
                continue
            if not derivative.symbols(node) <= param_set:
                blocked.add(param)  # the per-point environment supplies parameter values only
                continue
            if not derivative.is_constant(node) or node[1] != 0.0:
                terms.setdefault(param, []).append(SeedTerm(IC, species, node))
    seed_map = {param: tuple(seeds) for param, seeds in terms.items()}
    for param in blocked:
        seed_map[param] = None  # one non-routable use blocks the parameter outright
    return seed_map


def _net_blocks(net_lines):
    """``{block name: [content line, ...]}`` for a .net file, comments and blanks stripped."""
    blocks, current = {}, None
    for raw_line in net_lines:
        line = raw_line.split('#', 1)[0].strip()
        if not line:
            continue
        begin = re.match(r'begin\s+(\w+)', line)
        if begin:
            current = begin.group(1)
            blocks.setdefault(current, [])
            continue
        if re.match(r'end\s+\w+', line):
            current = None
            continue
        if current is not None:
            blocks[current].append(line)
    return blocks


_TOKEN = re.compile(r'[A-Za-z_]\w*')


def _net_param_definitions(net_lines):
    """``{parameter id: defining expression}`` for a .net ``begin parameters`` block.

    A BNG ``.net`` keeps a derived parameter's *expression* (``Vecf=dilution*Vecf_default``)
    beside the primitives' plain numbers, so this map is what lets a caller chain through a
    derived id: :func:`_parse_net_rhs_symbols` expands the right-hand side's reads through it,
    and :func:`_intervention_expression_reads` / :func:`_intervention_seed_row` inline it to
    differentiate a mid-protocol intervention. Both the numbered (``1 k_prod 3.0``) and bare
    (``k_prod 3.0``) forms are accepted, as the .net writer emits either.
    """
    definitions = {}
    for line in _net_blocks(net_lines).get('parameters', ()):
        fields = line.split()
        if len(fields) >= 3 and fields[0].isdigit():
            definitions[fields[1]] = ' '.join(fields[2:])
        elif len(fields) >= 2:
            definitions[fields[0]] = ' '.join(fields[1:])
    return definitions


def _intervention_expression_reads(expr, definitions, derived=None):
    """The parameter ids an intervention expression reads, transitively through ``definitions``.

    A cheap over-approximation (bare token matching, as :func:`_parse_net_rhs_symbols` uses):
    its only job is to answer "can a differentiated parameter possibly reach this value?".
    When the answer is no -- the overwhelmingly common case for a wash to ``0`` or a dose
    written in fixed constants -- the intervention's ``∂x(0)/∂θ`` row is exactly zero and no
    expression has to be parsed at all. ``derived``, when given, limits the expansion to the
    derived parameters that still track their expression at this point (an overridden one is a
    number, which reads nothing).
    """
    names = set(_TOKEN.findall(str(expr)))
    worklist = list(names)
    while worklist:
        name = worklist.pop()
        if derived is not None and name not in derived:
            continue
        for ref in _TOKEN.findall(definitions.get(name, '')):
            if ref not in names:
                names.add(ref)
                worklist.append(ref)
    return names


def _is_number(text):
    """Whether a ``.net`` parameter definition is a plain number (a constant, not derived)."""
    try:
        float(str(text).strip())
    except ValueError:
        return False
    return True


def _intervention_seed_row(expr, targets, definitions, param_values, derived=None):
    """``[d(expr)/d(target)]`` for a mid-protocol species assignment, one entry per target.

    The row a ``setConcentration`` intervention contributes to the carried forward-sensitivity
    seed ``∂x(0)/∂θ`` (#532): the species it writes starts the next phase at *this* value, so
    its seed row is this expression's own derivative, not the derivative the equilibration
    accumulated. Derived parameters are inlined first (:func:`derivative.substitute`), so a
    dose written over a derived volume differentiates through it.

    Only *derived* parameters are inlined -- ``derived``, the ones that track their expression
    at this point, or, when not given, those whose ``.net`` definition is not a plain number.
    Every other id stays a symbol and is read from ``param_values``, the values at the point the
    intervention runs: a scanned dose, a ``setParameter`` before it, the fitted values. Inlining
    a constant's ``.net`` number instead differentiated ``Atot*dose`` at the file's ``dose``
    whatever the scan or the protocol had set it to.

    Raises :class:`~pybnf.gradient.derivative.NotDifferentiable` when the expression -- or a
    definition on the path from it to a target -- lies outside the arithmetic grammar, or when
    the derivative reads a symbol ``param_values`` does not define. The caller turns that into
    a refusal; a guessed row would be a silently wrong gradient.
    """
    targets = list(targets)
    if derived is None:
        derived = {name for name, text in definitions.items() if not _is_number(text)}
    if not _intervention_expression_reads(expr, definitions, derived) & set(targets):
        return [0.0] * len(targets)

    def resolve(name):
        if name in targets or name not in derived or name not in definitions:
            return None
        return derivative.from_python_expression(definitions[name])

    tree = derivative.substitute(derivative.from_python_expression(expr), resolve)
    return [derivative.evaluate(derivative.differentiate(tree, target), param_values)
            for target in targets]


def _parse_net_rhs_symbols(net_lines):
    """The parameter ids a .net file's ODE right-hand side reads -- deliberately over-inclusive.

    The gradient router drops a bound id's own ``sensitivity_params`` axis only when the
    right-hand side provably never reads it (ADR-0097); inferring that from the id's *seeding*
    pattern instead silently deletes the right-hand-side half of the derivative of any rate
    constant that also seeds an initial value. This is the net backend's answer, the twin of
    :meth:`BngsimSbmlModelNoTimeout._compute_rhs_symbols`.

    Collected from every reaction's rate-law column and every ``functions`` body, then expanded
    transitively through the ``parameters`` block so a rate law reading a derived constant
    (``kon = (1e7*T)/(NA*Vecf)``) also reaches ``T``, ``NA`` and ``Vecf``. The ``species`` block
    is *not* a source: it sets initial values, whose parameters reach the fit through
    ``_net_species_ic_seed_map`` instead.

    Over-inclusion costs one redundant forward-sensitivity vector; under-inclusion silently
    deletes half a derivative.
    """
    blocks = _net_blocks(net_lines)
    definitions = _net_param_definitions(net_lines)
    names = set()
    for line in blocks.get('reactions', ()):
        fields = line.split()
        if len(fields) >= 4:
            names.update(_TOKEN.findall(' '.join(fields[3:])))
    for line in blocks.get('functions', ()):
        fields = line.split()
        names.update(_TOKEN.findall(' '.join(fields[2:] if fields[0].isdigit() else fields[1:])))
    worklist = list(names)
    while worklist:
        name = worklist.pop()
        for ref in _TOKEN.findall(definitions.get(name, '')):
            if ref not in names:
                names.add(ref)
                worklist.append(ref)
    return frozenset(names)


# A number or a name in a .net expression; the number first, so the e of 1e-9 is no name.
_NET_NUMBER_OR_NAME = re.compile(r'(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|([A-Za-z_]\w*)')
_NET_SPECIES_ROW = re.compile(r'\d+\s+\S+\s+(.+)$')


def _net_names(text):
    """The names a .net expression or line reads, numbers left out."""
    return {m.group(1) for m in _NET_NUMBER_OR_NAME.finditer(text) if m.group(1)}


def initial_state_only_ids(net_lines, ids):
    """The ids among ``ids``, in order, that act on a .net model only through its initial state:
    the id, or a parameter derived from it, appears in a ``species`` initializer, and neither
    appears on any line outside the ``parameters`` and ``species`` blocks (an unfamiliar block
    counts as acting later). A method that carries each particle's state gains nothing by
    changing such an id later.
    """
    blocks = _net_blocks(net_lines)
    reads = {name: _net_names(expr) for name, expr in _net_param_definitions(net_lines).items()}
    seeds = set()
    for line in blocks.get('species', ()):
        row = _NET_SPECIES_ROW.match(line)
        seeds |= _net_names(row.group(1) if row else line)
    acts_later = set()
    for block, lines in blocks.items():
        if block not in ('parameters', 'species'):
            for line in lines:
                acts_later |= _net_names(line)
    found = []
    for name in ids:
        reach = _derived_closure(name, reads)
        if reach & seeds and not reach & acts_later:
            found.append(name)
    return tuple(found)


def _derived_closure(name, reads):
    """``name`` and every parameter whose definition reads it, directly or through another."""
    reach, grew = {name}, True
    while grew:
        new = {p for p, deps in reads.items() if p not in reach and deps & reach}
        reach |= new
        grew = bool(new)
    return reach


def _parse_bngl_param_block(model_lines):
    """Extract BNGL parameter definitions as ordered (name, expression) pairs.

    Read with the one parameters-block reader (:mod:`pybnf._bngl_parameters`) the model
    loader uses for ``model_param_names``, so this backend evaluates exactly the parameters
    the loader advertises: continuations joined, a line index or label read past, and a line
    that defines no parameter refused rather than skipped (#1095). ``model_lines`` are not the
    file's own lines (the loader drops action lines), so a refusal here cannot give a line
    number; the loader refuses the same line first, with its number.
    """
    return [(d.name, d.rhs) for d in parameter_definitions(model_lines, numbered=False)]


def _bngl_expression_reads(expr):
    """The names a BNGL expression reads, in order: every name that is not called as a function
    (``exp`` in ``exp(k)`` is called; ``k`` is read)."""
    tokens = _tokenize(expr)
    return [value for i, (kind, value) in enumerate(tokens)
            if kind == 'name' and tokens[i + 1:i + 2] != [('op', '(')]]


def _bngl_forward_references(param_exprs, given=()):
    """``(name, read)`` for each definition of a BNGL parameters block that reads a name not
    defined above it, in file order.

    ``param_exprs`` are the block's ``(name, expression)`` definitions in file order;
    ``given`` are names defined before the block (the legacy ``__FREE`` tokens, which PyBNF
    writes at its top). BNG2.pl writes a parameter whose definition reads a name it has not
    yet read into the XML as a global function, not a parameter (``ParamList::set``), and so
    does any parameter that reads one of those (#1096). When nothing here is returned, no
    parameter of the block is a function. A definition that cannot be read raises a
    :class:`PybnfError` naming its parameter.
    """
    defined = set(given)
    found = []
    for name, expr in param_exprs:
        try:
            reads = _bngl_expression_reads(expr)
        except BnglExpressionError as exc:
            raise PybnfError(
                f'The parameter {name} = {expr!r} cannot be read: {exc}') from exc
        found.extend((name, read) for read in reads if read not in defined)
        defined.add(name)
    return found


def _evaluate_bngl_params(param_exprs, input_overrides=None):
    """The value of every parameter of a BNGL parameters block, read as BNG2.pl reads it.

    ``param_exprs`` are the block's ``(name, expression)`` definitions in file order
    (:func:`_parse_bngl_param_block`). BNG2.pl reads the whole block before it evaluates
    anything (#1096), so:

    * the last definition of a name is its definition everywhere in the block. In ``kd 5`` /
      ``kx 2*kd`` / ``kd 6``, ``kx`` is 12, as BNG2.pl writes it (with a warning that ``kd``
      changed);
    * a definition may read a name defined below it. In ``kx 2*kd`` / ``kd 5``, ``kx`` is
      10. BNG2.pl writes such a parameter into the XML as a global function of the names it
      reads, which NFsim and RuleMonkey evaluate from the values pushed into them;
    * a parameter whose definition depends on itself, directly or through others, is refused,
      as BNG2.pl refuses it (``kd 5`` / ``kd 2*kd``: "Parameter kd is defined recursively").

    This function used to evaluate from top to bottom. It gave ``kx`` 10 in the first case
    and ``kd`` 10 in the last, with no message, and refused the second.

    ``input_overrides`` (the PSet, keyed by free-parameter name, and the values ``setParameter``,
    a ``parameter_scan`` point or a condition set) take precedence. A definition whose whole
    right-hand side is a key (``k_o k_o__FREE``) takes that key's value, and so does a
    parameter that is a key (one bound by id, or one an action sets). A key that is not a
    parameter of the block (a legacy ``__FREE`` token) is a name the definitions may read
    (``kaf kaf__FREE/(NA*Vo)``).

    Returns ``{name: value}`` for every parameter of the block, in the order of first
    definition. An expression that cannot be evaluated raises the error
    :func:`_bngl_failure` gives, naming the parameter.
    """
    overrides = {} if input_overrides is None else input_overrides
    definitions = {}
    for name, expr in param_exprs:
        definitions[name] = expr            # the last definition wins, as in BNG2.pl

    def failure(name, exc):
        # An unresolved name is a real model or config error. Silently substituting 0.0 turns
        # a missing parameter into a wrong answer (a zeroed rate constant), so fail loudly.
        return _bngl_failure(
            exc, f"BngsimNfModel: could not evaluate param {name} = {definitions[name]!r}: {exc}")

    given = {}                              # the parameters an input sets
    reads = {}                              # the parameters each other definition reads
    for name, expr in definitions.items():
        if expr in overrides:
            given[name] = float(overrides[expr])
        elif name in overrides:
            given[name] = float(overrides[name])
        if name in given:
            reads[name] = ()
            continue
        try:
            reads[name] = tuple(dict.fromkeys(
                r for r in _bngl_expression_reads(expr) if r in definitions))
        except BnglExpressionError as exc:
            raise failure(name, exc) from exc

    # Each parameter after the ones it reads, wherever they are in the block: a depth-first
    # walk with an explicit stack, so a long chain of forward references needs no recursion.
    order = []
    state = {}                              # 1: on the current path; 2: in ``order``
    for root in definitions:
        if root in state:
            continue
        state[root], path, stack = 1, [root], [iter(reads[root])]
        while stack:
            for read in stack[-1]:
                if state.get(read) == 1:
                    cycle = ' -> '.join([*path[path.index(read):], read])
                    raise PybnfError(
                        f'BngsimNfModel: the parameter {read} is defined in terms of itself '
                        f'({cycle}). BNG2.pl refuses such a model.')
                if read not in state:
                    state[read] = 1
                    path.append(read)
                    stack.append(iter(reads[read]))
                    break
            else:
                stack.pop()
                done = path.pop()
                state[done] = 2
                order.append(done)

    names = {k: float(v) for k, v in overrides.items() if k not in definitions}
    for name in order:
        if name in given:
            names[name] = given[name]
            continue
        try:
            names[name] = evaluate_expression(definitions[name], names, source='bngl')
        except BnglExpressionError as exc:
            raise failure(name, exc) from exc
    return {name: names[name] for name in definitions}
