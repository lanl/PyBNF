"""Which ids the parameters table of a PEtab problem may list, checked when it is imported (#956).

PEtab v2 allows a parameterId that names one of two things. It may be a parameter of at least
one model of the problem, or a parameter the problem's own tables introduce: a name in an
``observableFormula`` or ``noiseFormula`` that is not a model entity, a parameter id among the
measurements table's ``observableParameters`` or ``noiseParameters``, or a name in a condition's
``targetValue``. A placeholder and a condition target are neither. libpetab-python builds this
set in ``petab.v2.lint.get_valid_parameters_for_parameter_table``, and its lint refuses any
other row ("Extraneous parameter(s) in parameter table"). Its lint also refuses an SBML
parameter that an event assignment sets (``CheckModelEntityEligibility``), which this check
leaves out of the models' parameters with the rule targets.

The importer used to read such a row and carry on. A fixed row was dropped without a message,
so a typo (``V3`` for ``v3``) left the model file's value in force while the table said
otherwise. An estimated row became a free parameter that the fit could not bind (refused one
step later, at config load) or, for an SBML species, a fit of its initial amount.
:func:`refuse_unlisted_parameter_ids` refuses every such row at import. For each one it says
what the id is in the problem (a species, an observable, a condition target, a placeholder ...)
or, when it is nothing there, which name it may have been meant to be.

The set is built as libpetab-python builds it, with three differences. The models are a
union: PEtab allows a parameter of any model of the problem (libpetab-python 0.11.0 reads one
model only). A mapping-table alias of a model entity is refused wherever the tables use it:
libpetab-python's own mapping table refuses an alias of an entity that already has a valid id,
and the importer would not follow one. And a formula's names are read as written, so a name
that cancels (``A + 0 * scale``) counts; libpetab-python reads the free symbols after sympy has
simplified the expression, and leaves it out. ``time`` is never a parameter. The names are
read without the ``petab`` extra, except a measurements-table override token that is neither
a bare id nor a number, which is read with libpetab-python's parser when the extra is
installed (without it, only enclosing parentheses are dropped); :func:`petab_math_symbols` reads the symbols of a PEtab math
expression as libpetab-python's parser does.
"""

import difflib
import re

from ..printing import PybnfError
from ._bngl import parse_model as parse_bngl_model
from ._sbml import entity_ids as sbml_entity_ids
from ._sbml import parse_model as parse_sbml_model
from .conditions import REF_MARKER

__all__ = ['petab_math_symbols', 'refuse_unlisted_parameter_ids']

#: A number (``2``, ``2.5``, ``.5``, ``3.``, ``1e5``, ``2.5E-3``), or a name with an optional
#: opening parenthesis after it. A name before a parenthesis is a function, not a symbol.
_TOKEN = re.compile(r'(?P<number>(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)'
                    r'|(?P<name>[A-Za-z_]\w*)(?P<call>\s*\()?')

#: Names PEtab math reads as values, not symbols, compared in lower case: the Boolean
#: literals, infinity and not-a-number (libpetab-python refuses ``nan``, ``NaN``, ``Inf`` and
#: ``True`` as reserved names).
_RESERVED = frozenset({'inf', 'nan', 'true', 'false'})

#: PEtab's symbol for the simulation time, never a parameter.
_TIME = 'time'

#: How an SBML element is named in a message, by its tag.
_SBML_KINDS = {'parameter': 'a parameter', 'species': 'a species',
               'compartment': 'a compartment', 'reaction': 'a reaction',
               'functionDefinition': 'a function definition',
               'event': 'an event', 'speciesReference': 'a species reference',
               'modifierSpeciesReference': 'a species reference'}

#: The SBML constructs that set a parameter's value during the simulation, whose targets
#: libpetab-python 0.11.0 refuses in the parameters table: rule targets are not in its valid
#: set, and its lint refuses an event-assignment target (CheckModelEntityEligibility). It
#: allows a parameter an algebraic rule determines, and so does this check.
_SETTERS = ('assignment rule', 'rate rule', 'event assignment')


def petab_math_symbols(text):
    """The symbols of the PEtab math expression ``text``, in order of first appearance.

    A symbol is a name that is not called as a function and is not a literal (``true``,
    ``false``, ``inf``, ``nan``, in any case). ``time`` is a symbol here, as it is to
    libpetab-python's parser. The text is not checked: an expression the parser would refuse
    still yields the names in it."""
    names = {}
    for m in _TOKEN.finditer(text or ''):
        name = m.group('name')
        if name is None or m.group('call') or name.lower() in _RESERVED:
            continue
        names.setdefault(name, None)
    return list(names)


def _override_symbol(token):
    """The parameter id a measurements-table override token names, or None.

    A bare id names itself. Any other token names what libpetab-python's parser reduces it
    to, when that is one symbol: ``(sd)``, ``+sd`` and ``sd + 0`` name ``sd``; ``2*sd``,
    ``-sd`` and a number name none. Without the optional ``petab`` extra only enclosing
    parentheses are dropped."""
    name = token.strip()
    if petab_math_symbols(name) == [name]:
        return name
    try:
        float(name)     # a number names no parameter; sympy would build a huge one exactly
        return None
    except ValueError:
        pass
    try:
        import sympy as sp
        from petab.v2.math import sympify_petab
    except ImportError:
        while name.startswith('(') and name.endswith(')'):
            name = name[1:-1].strip()
        return name if petab_math_symbols(token) == [name] else None
    try:
        expr = sympify_petab(name)
    except Exception:   # a token libpetab-python cannot parse names no parameter
        return None
    return str(expr) if isinstance(expr, sp.Symbol) else None


class _ModelNames:
    """What one model of the problem lets the tables name: ``parameters``, the ids PEtab
    allows in the parameters table; ``formula_names``, the names an observableFormula may
    use as model entities; ``kinds``, every model entity's id with a phrase naming its kind;
    and ``set_by``, each SBML parameter the model sets during the simulation, with the
    constructs that set it."""

    def __init__(self, location, language, text):
        self.location = location
        if language == 'sbml':
            ent = parse_sbml_model(text)
            ids = sbml_entity_ids(text)
            self.set_by = {
                name: [c for c in constructs if c in _SETTERS]
                for name, constructs in (ent.assigned_by or {}).items()
                if any(c in _SETTERS for c in constructs)}
            self.parameters = set(ent.parameter_names) - set(self.set_by)
            # libpetab-python's CheckModelEntityEligibility refuses in the parameters table, even
            # when another table names it, only an SBML parameter whose sole setters are event
            # assignments: it examines only ids its model-level valid set holds, which leaves out
            # rule targets and species.
            self.event_only_parameters = {
                name for name, constructs in self.set_by.items()
                if name in ent.parameter_names and set(constructs) == {'event assignment'}}
            self.formula_names = set(ids)
            self.kinds = {i: _SBML_KINDS.get(tag, f'the id of an SBML {tag} element')
                          for i, tag in ids.items()}
        else:
            ent = parse_bngl_model(text)
            self.set_by = {}
            self.event_only_parameters = set()
            self.parameters = set(ent.parameters)
            self.formula_names = (set(ent.parameters) | set(ent.observable_names)
                                  | set(ent.function_names))
            self.kinds = {name: _a(kind) for name, kind in ent.entity_kinds().items()}


def refuse_unlisted_parameter_ids(parameter_rows, models, model_texts, observable_rows,
                                  measurement_rows, condition_rows, mapping_rows):
    """Refuse every parameters-table row whose id PEtab does not allow there (#956).

    ``models`` is ``read_problem_yaml``'s list and ``model_texts`` maps each model's location
    to its text. The rows are the tables as written: the conditions before the exporter's
    synthesized base condition is dropped, since its ``targetValue`` names the parameters it
    re-pins. Raises ``PybnfError`` listing every such row, each with what its id is in the
    problem, or the closest allowed name when it is nothing there.
    """
    names = [_ModelNames(m['location'], (m['language'] or 'bngl').lower(),
                         model_texts[m['location']]) for m in models]

    placeholders = {}
    for o in observable_rows:
        for column in (o.observable_placeholders, o.noise_placeholders):
            for p in (column or '').split(';'):
                if p.strip():
                    placeholders.setdefault(p.strip(), o.observable_id)
    condition_targets = {}
    for r in condition_rows:
        condition_targets.setdefault(r.target_id, r.condition_id)
    invalid = set(placeholders) | set(condition_targets)

    model_parameters = set().union(*(n.parameters for n in names))
    allowed = model_parameters - invalid
    formula_names = set().union(*(n.formula_names for n in names))
    # A mapping-table alias of a model entity is that entity, not a parameter of the tables.
    # An identity row (petabEntityId == modelEntityId) only annotates the entity; libpetab-python
    # accepts it, so it is no alias.
    aliases = {r.petab_id: r.model_id for r in mapping_rows
               if r.model_id and r.model_id in formula_names and r.petab_id != r.model_id}
    for o in observable_rows:
        for formula in (o.observable_formula, o.noise_formula):
            allowed.update(
                s for s in petab_math_symbols(formula)
                if s not in (o.observable_id, _TIME) and s not in formula_names
                and s not in invalid)
    for r in measurement_rows:
        for t in (*r.observable_parameters, *r.noise_param_tokens):
            name = _override_symbol(t)
            if name is not None and name != _TIME and name not in invalid:
                allowed.add(name)
    for r in condition_rows:
        allowed.update(s for s in petab_math_symbols(r.target_value) if s != _TIME)

    # libpetab-python refuses the alias itself when it reads the mapping table, and its lint
    # (CheckModelEntityEligibility) refuses a parameter only event assignments set, so no other
    # table's use of either makes the row valid. A rule target (also one an event assignment sets
    # too) or a species that another table names is allowed, as libpetab-python allows it.
    event_targets = set().union(*(n.event_only_parameters for n in names))
    allowed -= set(aliases) | event_targets
    errors = [_why(row, names, placeholders, condition_targets, aliases, allowed)
              for row in parameter_rows if row.parameter_id not in allowed]
    if errors:
        raise PybnfError(
            "The PEtab parameters table lists ids that PEtab does not allow there. A parameterId "
            "must name a parameter of a model of the problem, or a parameter the other tables "
            "introduce: a name in an observableFormula or noiseFormula that is not a model "
            "entity, a parameter id in the measurements table's observableParameters or "
            "noiseParameters, or a name in a condition's targetValue. libpetab-python refuses "
            "these rows too: its lint reports most as 'Extraneous parameter(s) in parameter "
            "table'.\n"
            + '\n'.join(f'  - {e}' for e in errors))


def _why(row, names, placeholders, condition_targets, aliases, allowed):
    """One line saying why the row's id is not allowed, and what to write instead."""
    pid = row.parameter_id
    head = f"'{pid}' ({'estimated' if row.estimate else 'fixed'}): "
    if pid in placeholders:
        return head + (
            f"it is a placeholder of the observable '{placeholders[pid]}', whose value for "
            f"each measurement the measurements table gives. List the parameter that the "
            f"observableParameters or noiseParameters column names instead.")
    if pid in condition_targets:
        return head + (
            f"the condition '{condition_targets[pid]}' sets it (its targetId), and PEtab does "
            f"not allow a condition target in the parameters table. To estimate or fix the "
            f"value the condition sets, name another parameter in the condition's targetValue "
            f"and list that one here.")
    if pid == _TIME:
        return head + (
            "'time' is the simulation time in PEtab math, a reserved name, not a parameter. "
            "Remove the row.")
    if pid in aliases:
        target = aliases[pid]
        where = ', '.join(n.location for n in names if target in n.parameters)
        if where:
            return head + (
                f"the mapping table makes it an alias of the parameter '{target}' of {where}. "
                f"PEtab does not allow an alias of an entity whose id is already valid, and "
                f"the importer does not follow one in the parameters table. Write '{target}' "
                f"here instead.")
        kind = next((f"in the model {n.location} '{target}' is {n.kinds[target]}"
                     for n in names if target in n.kinds), f"'{target}' is a model entity")
        return head + (
            f"the mapping table makes it an alias of '{target}', and {kind}, not a parameter. "
            f"PEtab allows only parameters in the parameters table. Remove the row.")
    for n in names:
        if pid in n.set_by:
            setters = ' and '.join(_a(c) for c in n.set_by[pid])
            return head + (
                f"in the model {n.location} it is the target of {setters}, so the model sets "
                f"its value during the simulation, and PEtab allows in the parameters table "
                f"only parameters the model does not set. Remove the row, or remove the "
                f"{'constructs' if len(n.set_by[pid]) > 1 else n.set_by[pid][0]} if '{pid}' "
                f"should be a constant.")
    for n in names:
        if pid in n.kinds:
            return head + (
                f"in the model {n.location} '{pid}' is {n.kinds[pid]}, not a parameter, and "
                f"PEtab allows only parameters in the parameters table. Remove the row, or "
                f"list the parameter you meant.")
    stem = pid[:-len(REF_MARKER)] if pid.endswith(REF_MARKER) else None
    where = ', '.join(n.location for n in names if stem in n.parameters)
    if stem and where:
        return head + (
            f"it is the name PyBNF's PEtab export gives the estimate of the parameter '{stem}' "
            f"of {where} when a condition sets '{stem}', but no condition of this problem names "
            f"it, so no simulation uses its value"
            + (f" (the condition '{condition_targets[stem]}' sets '{stem}' to a value of its "
               f"own)" if stem in condition_targets else "")
            + ". Remove the row.")
    return head + (
        f"it is not a parameter of {_model_list(names)}, and no table introduces it as a "
        f"parameter."
        + _suggestion(pid, names, allowed))


def _a(noun):
    return ('an ' if noun[0] in 'aeiou' else 'a ') + noun


def _model_list(names):
    locations = [n.location for n in names]
    if len(locations) == 1:
        return f'the model {locations[0]}'
    return 'the models ' + ', '.join(locations)


def _suggestion(pid, names, allowed):
    """`` Did you mean 'v3' ...?`` for the allowed id closest to ``pid`` (letter case aside),
    or the models' parameters when none is close."""
    candidates = sorted(allowed)
    by_lower = {}
    for c in candidates:
        by_lower.setdefault(c.lower(), c)
    close = difflib.get_close_matches(pid.lower(), list(by_lower), n=1, cutoff=0.6)
    if close:
        match = by_lower[close[0]]
        where = [n.location for n in names if match in n.parameters]
        what = f'a parameter of {", ".join(where)}' if where else 'a name another table uses'
        return f" Did you mean '{match}' ({what})?"
    params = sorted(set().union(*(n.parameters for n in names)))
    if not params:
        return ''
    shown = ', '.join(params[:12]) + (f', and {len(params) - 12} more' if len(params) > 12 else '')
    return f' The parameters of {_model_list(names)} are {shown}.'
