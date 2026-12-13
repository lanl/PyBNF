"""What a PEtab problem may name in its BNGL models, checked when the problem is imported.

A PEtab problem with a BNGL model is checked here without generating the reaction network.
Generating it can be slow, may never finish for a rule set whose network has no bound, and
BNG2.pl stops it without a message at ``max_iter``. So the problem must follow four rules, and
:func:`check_bngl_references` refuses one that does not, naming each name it cannot accept
and what to write instead:

1. Data are compared only to BNGL observables and functions (what BioNetGen writes to its
   ``.gdat`` file), never to species. An ``observableFormula`` or ``noiseFormula``, or a value
   for one of their placeholders in the measurements table, may not refer to a mapping-table
   alias of a species. A ``Species`` observable whose pattern is the species name gives the
   amount of the species.
2. A species the mapping table names is a seed species of the BNGL model, written exactly as
   BioNetGen writes it (``@c::A(b,s~u)``, ``@c::$B(a)`` for a fixed one). BNG2.pl reads the
   names (:mod:`._bng_species`). A species that only the reaction rules make is refused: it
   can be added to the seed species with an amount of 0.
3. A compartment is not a condition target. BioNetGen cannot change the size of a
   compartment: ``setParameter`` on it aborts. A parameter that gives its size can be set.
4. A parameter defined by an expression of other parameters (``kb 2*kp``) is algebraic.
   BioNetGen computes it again whenever one it refers to changes, and setting it replaces its
   expression. So it is neither a condition target nor an entry of the parameters table.

A mapping-table alias is followed: a condition that sets an alias of a compartment or of a
derived parameter is refused as if it named it. A mapping to a name that is no BNGL entity
other than a species (a parameter, observable, function or compartment) is taken to name a
species, as BNG2.pl would read it, so a misspelt name is refused rather than passed on. A
name that is an entity of an SBML model of the problem is left to that model.
"""

import re

from ..printing import PybnfError
from ._bng_species import (
    SEED_SPECIES_REMEDY,
    locate_bng2,
    seed_species_name,
    seed_species_names,
)
from ._bngl import parse_model as parse_bngl_model
from ._sbml import parse_model as parse_sbml_model

__all__ = ['check_bngl_references']

#: A name in a formula or a placeholder value (over-matches function names, harmlessly: only
#: the names that are species aliases are used).
_SYMBOL = re.compile(r'[A-Za-z_]\w*')


def check_bngl_references(models, model_texts, parameter_rows, observable_rows,
                          measurement_rows, condition_rows, experiment_rows, mapping_rows,
                          model_param=lambda pid: pid):
    """Refuse a PEtab problem that names an entity of a BNGL model in a way PEtab does not
    allow for it (see the module docstring). Does nothing for a problem with no BNGL model.

    ``models`` is ``read_problem_yaml``'s list, ``model_texts`` maps each model's location to
    its text, and the rows are the tables as written. ``model_param`` maps an estimated
    parameterId to the model parameter it fits (``k__REF`` to ``k``, the exporter's surrogate).
    BNG2.pl is run only when the mapping table names a BNGL species.

    Raises ``PybnfError`` listing every problem found.
    """
    bngl = {m['location']: parse_bngl_model(model_texts[m['location']])
            for m in models if (m['language'] or 'bngl').lower() == 'bngl'}
    if not bngl:
        return
    other_names = set()
    for m in models:
        if (m['language'] or 'bngl').lower() == 'sbml':
            ent = parse_sbml_model(model_texts[m['location']])
            other_names |= ent.species_names | ent.parameter_names | ent.compartment_names

    mapping = {r.petab_id: r.model_id for r in mapping_rows if r.model_id}
    species = {pid: mid for pid, mid in mapping.items()
               if _names_a_species(mid, bngl, other_names)}
    models_of = _models_of_conditions(models, measurement_rows, experiment_rows)

    errors = _species_in_measurement_model(
        species, observable_rows, measurement_rows, bngl, parameter_rows, mapping,
        condition_rows, experiment_rows)
    errors += _algebraic_condition_targets(condition_rows, mapping, species, bngl, models_of)
    errors += _derived_parameter_rows(parameter_rows, mapping, bngl, model_param)
    errors += _non_seed_species(species, condition_rows, bngl, model_texts, models_of)
    if errors:
        raise PybnfError('\n'.join(errors))


def _names_a_species(name, bngl, other_names):
    """Whether a mapping to ``name`` names a BNGL species: it is not an entity of an SBML
    model of the problem, nor a parameter, observable, function or compartment of a BNGL
    model. A molecule type name (``X``) counts as a species, since BNG2.pl reads ``X`` as the
    species ``X()``."""
    if name in other_names:
        return False
    return not any(name in ent.parameters or name in ent.observable_names
                   or name in ent.function_names or name in ent.compartment_names
                   for ent in bngl.values())


def _models_of_conditions(models, measurement_rows, experiment_rows):
    """``{conditionId: {model location}}``: the models of the measured experiments that apply
    each condition. A condition no measured experiment applies is absent."""
    locations = {m['model_id']: m['location'] for m in models}
    of_experiment = {}
    for row in measurement_rows:
        loc = models[0]['location'] if len(models) == 1 else locations.get(row.model_id)
        if loc:
            of_experiment.setdefault(row.experiment_id, set()).add(loc)
    of_condition = {}
    for row in experiment_rows:
        if row.condition_id and row.experiment_id in of_experiment:
            of_condition.setdefault(row.condition_id, set()).update(
                of_experiment[row.experiment_id])
    return of_condition


def _bngl_models_of(condition_id, models_of, bngl):
    """The BNGL models a condition applies to, or every BNGL model if no measured
    experiment applies it."""
    locs = models_of.get(condition_id)
    return [loc for loc in bngl if locs is None or loc in locs]


def _species_in_measurement_model(species, observable_rows, measurement_rows, bngl,
                                  parameter_rows, mapping, condition_rows, experiment_rows):
    """Rule 1: a formula or placeholder value that refers to a species alias."""
    if not species:
        return []
    taken = (set(mapping) | {r.parameter_id for r in parameter_rows}
             | {r.observable_id for r in observable_rows}
             | {r.condition_id for r in condition_rows}
             | {r.experiment_id for r in experiment_rows})
    for ent in bngl.values():
        taken |= (set(ent.parameters) | ent.observable_names | ent.function_names
                  | ent.compartment_names | ent.molecule_type_names)

    def error(where, alias):
        name = f'{alias}_amount'
        number = 1
        while name in taken:
            number += 1
            name = f'{alias}_amount{number}'
        return (f"{where} refers to the species '{species[alias]}' (as '{alias}'). Data are "
                f"compared to BNGL observables and functions, not to species. For the amount of "
                f"a species, add a Species observable whose pattern is the species name to the "
                f"model, for example 'Species {name} {species[alias]}', and refer to '{name}' "
                f"instead.")

    errors = []
    for row in observable_rows:
        for column, formula in (('observableFormula', row.observable_formula),
                                ('noiseFormula', row.noise_formula)):
            for alias in sorted(set(_SYMBOL.findall(formula or '')) & set(species)):
                errors.append(error(f"The {column} of observable '{row.observable_id}'", alias))
    found = {}
    for row in measurement_rows:
        for column, tokens in (('observableParameters', row.observable_parameters),
                               ('noiseParameters', row.noise_param_tokens)):
            for token in tokens:
                for alias in set(_SYMBOL.findall(str(token))) & set(species):
                    found[(column, row.observable_id, alias)] = None
    for column, observable_id, alias in sorted(found):
        errors.append(error(f"A value in the {column} of a measurement of observable "
                            f"'{observable_id}'", alias))
    return errors


def _algebraic_condition_targets(condition_rows, mapping, species, bngl, models_of):
    """Rules 3 and 4: a condition target (or the entity an alias names) that is a compartment
    or a derived parameter of a BNGL model the condition applies to."""
    found = {}       # (kind, entity, location, target) -> [conditionId, ...]
    for row in condition_rows:
        target = row.target_id
        if target in species:
            continue
        entity = mapping.get(target, target)
        for loc in _bngl_models_of(row.condition_id, models_of, bngl):
            ent = bngl[loc]
            if entity in ent.compartment_names:
                kind = 'compartment'
            elif entity in ent.parameters and ent.is_derived_parameter(entity):
                kind = 'derived'
            else:
                continue
            ids = found.setdefault((kind, entity, loc, target), [])
            if row.condition_id not in ids:
                ids.append(row.condition_id)
    errors = []
    for (kind, entity, loc, target), ids in found.items():
        setter = (f"Condition '{ids[0]}' sets" if len(ids) == 1
                  else 'Conditions ' + ', '.join(f"'{i}'" for i in ids) + ' set')
        alias = f" (as '{target}')" if target != entity else ''
        if kind == 'compartment':
            errors.append(
                f"{setter} the size of the compartment '{entity}'{alias} of the BNGL model "
                f"{loc}. BioNetGen cannot change the size of a compartment. Give its size by a "
                f"parameter in the compartments block of the model, and set that parameter "
                f"instead.")
        else:
            errors.append(
                f"{setter} '{entity}'{alias}, which the BNGL model {loc} defines by other "
                f"parameters ('{entity} {bngl[loc].parameters[entity]}'). BioNetGen computes such "
                f"a parameter again whenever one it refers to changes, so it is algebraic, and "
                f"PEtab does not allow it as a condition target. Set a parameter it is computed "
                f"from instead, or give '{entity}' a number as its value in the model.")
    return errors


def _derived_parameter_rows(parameter_rows, mapping, bngl, model_param):
    """Rule 4: a parameters-table row, estimated or fixed, for a derived BNGL parameter."""
    errors = []
    for row in parameter_rows:
        name = model_param(row.parameter_id) if row.estimate else row.parameter_id
        entity = mapping.get(name, name)
        for loc, ent in bngl.items():
            if entity in ent.parameters and ent.is_derived_parameter(entity):
                alias = f" (as '{name}')" if name != entity else ''
                errors.append(
                    f"The parameters table lists '{row.parameter_id}' "
                    f"({'estimated' if row.estimate else 'fixed'}), which is the parameter "
                    f"'{entity}'{alias} that the BNGL model {loc} defines by other parameters "
                    f"('{entity} {ent.parameters[entity]}'). BioNetGen computes such a parameter "
                    f"again whenever one it refers to changes, so it is algebraic, and PEtab does "
                    f"not allow it in the parameters table. Estimate or fix a parameter it is "
                    f"computed from instead, or give '{entity}' a number as its value in the "
                    f"model.")
                break
    return errors


def _non_seed_species(species, condition_rows, bngl, model_texts, models_of):
    """Rule 2: a species the mapping table names that is not a seed species, written as
    BioNetGen writes it, of the BNGL models it is used in.

    An alias that conditions set must be a seed species of every BNGL model those conditions
    apply to. Any other alias must be a seed species of at least one BNGL model."""
    if not species:
        return []
    bng2 = locate_bng2(purpose='Importing a PEtab problem whose mapping table names a BNGL '
                               'species')
    seeds = {loc: seed_species_names(model_texts[loc], bng2, loc) for loc in bngl}
    applied_in = {}
    for row in condition_rows:
        if row.target_id in species and row.condition_id in models_of:
            applied_in.setdefault(row.target_id, set()).update(
                _bngl_models_of(row.condition_id, models_of, bngl))
    errors = []
    for alias, name in species.items():
        locs = sorted(applied_in.get(alias, ()))
        if locs:
            missing = [loc for loc in locs if name not in seeds[loc]]
        elif any(name in seeds[loc] for loc in bngl):
            missing = []
        else:
            missing = list(bngl)
        if not missing:
            continue
        where = (f'the BNGL model {missing[0]}' if len(missing) == 1
                 else 'the BNGL models ' + ', '.join(missing))
        error = (f"The mapping table maps '{alias}' to '{name}', which is not a seed species of "
                 f"{where}, written as BioNetGen writes it.")
        similar = sorted({n for loc in missing
                          if (n := seed_species_name(model_texts[loc], name, bng2)) is not None
                          and n != name})
        if similar:
            error += (' BioNetGen writes that seed species as '
                      + ', '.join(f"'{n}'" for n in similar) + '.')
        else:
            error += ' ' + SEED_SPECIES_REMEDY
        errors.append(error)
    return errors
