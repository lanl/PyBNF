"""A parameters-table row whose id PEtab does not allow there is refused at import (#956).

PEtab v2 allows a parameterId that names a parameter of a model of the problem, or a parameter
the other tables introduce (a name in an observableFormula or noiseFormula that is not a model
entity, a parameter id in observableParameters or noiseParameters, a name in a condition's
targetValue). Before #956 the importer dropped a fixed row naming anything else without a
message, so a typo (``V3`` for ``v3``) left the model file's value in force.

The oracle is libpetab-python's own set: ``petab.v2.lint.get_valid_parameters_for_parameter_table``
on the same problem files, so a row the importer refuses is exactly one PEtab's reference
implementation leaves out. Those tests are skipped without the ``petab`` extra; the refusals
themselves do not need it (tested below with the extra blocked).
"""

import builtins
import math
from pathlib import Path

import pytest

from pybnf.petab import import_job
from pybnf.petab._parameter_ids import petab_math_symbols, refuse_unlisted_parameter_ids
from pybnf.petab.conditions import PetabConditionRow
from pybnf.petab.parameters import PetabParameterRow
from pybnf.printing import PybnfError

# The issue's model: A(t) = (v3/k)(1 - exp(-k t)), so v3 = 5, k = 0.5 gives 10(1 - exp(-t/2)).
# X is a molecule type, A an observable of it, Atot a global function.
BNGL = """begin model
begin parameters
  k 0.5
  v3 1
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin observables
  Molecules A X()
end observables
begin functions
  Atot() = 2*A
end functions
begin reaction rules
  0 -> X() v3
  X() -> 0 k
end reaction rules
end model
"""

# The same system in SBML, with a parameter an assignment rule sets (ratio) and one a rate
# rule sets (drift).
SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="v3" value="5" constant="true"/>
      <parameter id="ratio" constant="false"/>
      <parameter id="drift" value="0" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="ratio"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><divide/><ci>v3</ci><ci>k</ci></apply></math></assignmentRule>
      <rateRule variable="drift"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>1</cn></math></rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false"><listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>v3</ci></math></kineticLaw></reaction>
      <reaction id="r2" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>
    </listOfReactions>
  </model>
</sbml>
"""

PARAM_HEAD = ('parameterId\testimate\tlowerBound\tupperBound\tnominalValue\t'
              'priorDistribution\tpriorParameters\n')
K_ROW = 'k\ttrue\t0.01\t10\t\tlog-uniform\t0.01;10\n'


def est(pid):
    return f'{pid}\ttrue\t0.01\t10\t\tlog-uniform\t0.01;10\n'


def fixed(pid, value=5):
    return f'{pid}\tfalse\t\t\t{value}\t\t\n'


def _problem(root, params, *, sbml=False, observable='obsA\tA\t1\tnormal\t\t\n',
             measurement_extra=('', ''), conditions='', experiments='e1\t0\t\n', mapping=None):
    """Write a one-model PEtab v2 problem under ``root``; returns its problem.yaml.

    ``measurement_extra`` is the header suffix and the row suffix of the measurements table
    (for observableParameters / noiseParameters columns)."""
    root.mkdir(parents=True, exist_ok=True)
    model = 'm.xml' if sbml else 'm.bngl'
    (root / model).write_text(SBML if sbml else BNGL)
    (root / 'parameters.tsv').write_text(PARAM_HEAD + params)
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\t'
        'observablePlaceholders\tnoisePlaceholders\n' + observable)
    head_extra, row_extra = measurement_extra
    rows = ''.join(f'obsA\te1\t{t}\t{10 * (1 - math.exp(-0.5 * t)):.12g}{row_extra}\n'
                   for t in range(11))
    (root / 'measurements.tsv').write_text(
        f'observableId\texperimentId\ttime\tmeasurement{head_extra}\n' + rows)
    (root / 'conditions.tsv').write_text('conditionId\ttargetId\ttargetValue\n' + conditions)
    (root / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\n' + experiments)
    yaml = ('format_version: 2.0.0\nparameter_files:\n  - parameters.tsv\n'
            'observable_files:\n  - observables.tsv\nmeasurement_files:\n  - measurements.tsv\n'
            'condition_files:\n  - conditions.tsv\nexperiment_files:\n  - experiments.tsv\n')
    if mapping is not None:
        (root / 'mapping.tsv').write_text('petabEntityId\tmodelEntityId\n' + mapping)
        yaml += 'mapping_files:\n  - mapping.tsv\n'
    yaml += (f'model_files:\n  m:\n    location: {model}\n'
             f'    language: {"sbml" if sbml else "bngl"}\n')
    (root / 'problem.yaml').write_text(yaml)
    return root / 'problem.yaml'


def _libpetab_refused(yaml):
    """The row ids libpetab-python's own set leaves out (the oracle)."""
    pv2 = pytest.importorskip('petab.v2')
    from petab.v2.lint import get_valid_parameters_for_parameter_table
    problem = pv2.Problem.from_yaml(str(yaml))
    return {p.id for p in problem.parameters} - get_valid_parameters_for_parameter_table(problem)


def _import_refused(yaml, out):
    """``(refused ids, message)`` for importing ``yaml``; a refused import writes no file."""
    try:
        import_job(yaml, out)
    except PybnfError as exc:
        assert not any(Path(out).iterdir()), 'a refused import must write nothing'
        lines = [ln for ln in str(exc).splitlines() if ln.startswith('  - ')]
        return {ln.split("'")[1] for ln in lines}, str(exc)
    return set(), None


# ---------------------------------------------------------------------------
# The issue's example
# ---------------------------------------------------------------------------

class TestTheIssueExample:

    def test_a_fixed_typo_is_refused_naming_the_parameter_it_should_be(self, tmp_path):
        yaml = _problem(tmp_path / 'p', K_ROW + fixed('V3'))
        refused, message = _import_refused(yaml, tmp_path / 'out')
        assert refused == {'V3'}
        assert "'V3' (fixed): it is not a parameter of the model m.bngl" in message
        assert "Did you mean 'v3' (a parameter of m.bngl)?" in message

    def test_the_correctly_spelled_row_still_imports_and_fixes_v3(self, tmp_path):
        # The control: v3 fixed at 5 is written into the model copy (#907).
        yaml = _problem(tmp_path / 'p', K_ROW + fixed('v3'))
        out = import_job(yaml, tmp_path / 'out')
        assert '  v3 5  # PEtab parameters.tsv: estimate=false, nominalValue 5 (model file: 1)' \
            in (out / 'm.bngl').read_text().splitlines()

    def test_an_estimated_typo_is_refused_at_import_not_at_config_load(self, tmp_path):
        yaml = _problem(tmp_path / 'p', est('K'))
        refused, message = _import_refused(yaml, tmp_path / 'out')
        assert refused == {'K'}
        assert "Did you mean 'k' (a parameter of m.bngl)?" in message

    def test_a_name_close_to_nothing_lists_the_model_parameters(self, tmp_path):
        yaml = _problem(tmp_path / 'p', K_ROW + fixed('zebra'))
        _, message = _import_refused(yaml, tmp_path / 'out')
        assert "'zebra' (fixed): it is not a parameter of the model m.bngl, and no " \
            "table introduces it as a parameter. The parameters of the model m.bngl are k, v3." in message

    def test_every_bad_row_is_listed_in_one_error(self, tmp_path):
        yaml = _problem(tmp_path / 'p', K_ROW + fixed('V3') + est('A') + fixed('zebra'))
        refused, message = _import_refused(yaml, tmp_path / 'out')
        # A fixed row naming an observable is refused by the #907 check first; here the
        # observable row is estimated, so all three come from the #956 check.
        assert refused == {'V3', 'A', 'zebra'}
        assert "'A' (estimated): in the model m.bngl 'A' is an observable, not a parameter" \
            in message
        assert 'Extraneous parameter(s) in parameter table' in message


# ---------------------------------------------------------------------------
# Each kind of id, against libpetab-python's own set
# ---------------------------------------------------------------------------

#: (case id, problem keyword arguments, ids refused, a phrase of the importer's message)
BNGL_CASES = [
    ('observable', dict(params=K_ROW + est('A')), {'A'}, "'A' is an observable"),
    ('function', dict(params=K_ROW + est('Atot')), {'Atot'}, "'Atot' is a function"),
    ('function an observableFormula uses', dict(
        params=K_ROW + est('Atot'), observable='obsA\tAtot / 2\t1\tnormal\t\t\n'),
     {'Atot'}, "'Atot' is a function"),
    ('the observable a formula names', dict(
        params=K_ROW + est('obsA'), observable='obsA\tA + 0 * obsA\t1\tnormal\t\t\n'),
     {'obsA'}, "'obsA' (estimated): it is not a parameter of the model m.bngl"),
    ('molecule type', dict(params=K_ROW + est('X')), {'X'}, "'X' is a molecule type"),
    ('condition target', dict(params=K_ROW + fixed('v3'), conditions='c1\tv3\t2\n',
                              experiments='e1\t0\tc1\n'),
     {'v3'}, "the condition 'c1' sets it (its targetId)"),
    ('estimated condition target', dict(params=K_ROW, conditions='c1\tk\t2\n',
                                        experiments='e1\t0\tc1\n'),
     {'k'}, "the condition 'c1' sets it (its targetId)"),
    ('observable placeholder', dict(
        params=K_ROW + fixed('observableParameter1_obsA', 1),
        observable='obsA\tobservableParameter1_obsA * A\t1\tnormal\t'
                   'observableParameter1_obsA\t\n',
        measurement_extra=('\tobservableParameters', '\t1')),
     {'observableParameter1_obsA'}, "is a placeholder of the observable 'obsA'"),
    ('noise placeholder', dict(
        params=K_ROW + est('noiseParameter1_obsA'),
        observable='obsA\tA\tnoiseParameter1_obsA\tnormal\t\tnoiseParameter1_obsA\n',
        measurement_extra=('\tnoiseParameters', '\t0.5')),
     {'noiseParameter1_obsA'}, "is a placeholder of the observable 'obsA'"),
    ('condition target named in noiseParameters', dict(
        params=K_ROW, conditions='c1\tk\t2\n', experiments='e1\t0\tc1\n',
        observable='obsA\tA\tnoiseParameter1_obsA\tnormal\t\tnoiseParameter1_obsA\n',
        measurement_extra=('\tnoiseParameters', '\tk')),
     {'k'}, "the condition 'c1' sets it (its targetId)"),
]

#: Rows the importer must accept: what the other tables introduce.
BNGL_ALLOWED = [
    ('a noiseParameters id', dict(
        params=K_ROW + est('sigma_A'),
        observable='obsA\tA\tnoiseParameter1_obsA\tnormal\t\tnoiseParameter1_obsA\n',
        measurement_extra=('\tnoiseParameters', '\tsigma_A'))),
    ('a fixed noiseParameters id', dict(
        params=K_ROW + fixed('sigma_A', 0.5),
        observable='obsA\tA\tnoiseParameter1_obsA\tnormal\t\tnoiseParameter1_obsA\n',
        measurement_extra=('\tnoiseParameters', '\tsigma_A'))),
    ('a condition targetValue id', dict(
        params=K_ROW + est('v3_e1'), conditions='c1\tv3\tv3_e1\n', experiments='e1\t0\tc1\n')),
]

SBML_CASES = [
    ('species', dict(params=K_ROW + est('A')), {'A'}, "'A' is a species"),
    ('compartment', dict(params=K_ROW + est('c')), {'c'}, "'c' is a compartment"),
    ('reaction', dict(params=K_ROW + est('r1')), {'r1'}, "'r1' is a reaction"),
    ('assignment rule target', dict(params=K_ROW + est('ratio')), {'ratio'},
     "it is the target of an assignment rule"),
    ('rate rule target', dict(params=K_ROW + est('drift')), {'drift'},
     "it is the target of a rate rule"),
    ('typo', dict(params=K_ROW + fixed('V3', 1)), {'V3'}, "Did you mean 'v3' (a parameter of m.xml)?"),
]


@pytest.mark.parametrize('kwargs, expected, phrase',
                         [c[1:] for c in BNGL_CASES], ids=[c[0] for c in BNGL_CASES])
def test_a_bngl_row_naming_what_petab_does_not_allow_is_refused(tmp_path, kwargs, expected,
                                                                 phrase):
    yaml = _problem(tmp_path / 'p', **kwargs)
    refused, message = _import_refused(yaml, tmp_path / 'out')
    assert refused == expected
    assert phrase in message
    assert _libpetab_refused(yaml) == expected


@pytest.mark.parametrize('kwargs, expected, phrase',
                         [c[1:] for c in SBML_CASES], ids=[c[0] for c in SBML_CASES])
def test_an_sbml_row_naming_what_petab_does_not_allow_is_refused(tmp_path, kwargs, expected,
                                                                 phrase):
    yaml = _problem(tmp_path / 'p', sbml=True, **kwargs)
    refused, message = _import_refused(yaml, tmp_path / 'out')
    assert refused == expected
    assert phrase in message
    assert _libpetab_refused(yaml) == expected


@pytest.mark.parametrize('kwargs', [c[1] for c in BNGL_ALLOWED], ids=[c[0] for c in BNGL_ALLOWED])
def test_a_row_another_table_introduces_imports(tmp_path, kwargs):
    yaml = _problem(tmp_path / 'p', **kwargs)
    import_job(yaml, tmp_path / 'out')
    assert _libpetab_refused(yaml) == set()


def test_a_fixed_constant_an_observable_formula_uses_imports(tmp_path):
    # `scale` is no model entity, so PEtab reads it as a parameter the observables table
    # introduces, and the importer inlines its fixed value into the formula (ADR-0037).
    pytest.importorskip('petab.v2')
    yaml = _problem(tmp_path / 'p', K_ROW + fixed('scale', 2),
                    observable='obsA\tscale * A\t1\tnormal\t\t\n')
    import_job(yaml, tmp_path / 'out')
    assert _libpetab_refused(yaml) == set()


def test_the_exporters_surrogate_named_in_its_base_condition_imports(tmp_path):
    # The exporter estimates k__REF and pins k to it in cond_wildtype; k__REF is a name in a
    # targetValue, so PEtab allows it (and the importer maps it back to k).
    yaml = _problem(tmp_path / 'p', est('k__REF'), conditions='cond_wildtype\tk\tk__REF\n',
                    experiments='e1\t0\tcond_wildtype\n')
    import_job(yaml, tmp_path / 'out')
    assert _libpetab_refused(yaml) == set()


def test_a_mapping_alias_of_a_parameter_is_refused(tmp_path):
    # libpetab-python refuses the alias itself when it reads the mapping table ("Aliasing of
    # entities that already have a valid identifier is not allowed"); the importer would
    # otherwise drop the fixed row, as it did before #956.
    yaml = _problem(tmp_path / 'p', K_ROW + fixed('v3_alias'), mapping='v3_alias\tv3\n')
    refused, message = _import_refused(yaml, tmp_path / 'out')
    assert refused == {'v3_alias'}
    assert ("the mapping table makes it an alias of the parameter 'v3' of m.bngl" in message
            and "Write 'v3' here instead." in message)


def test_a_mapping_alias_of_an_observable_is_refused_as_that_observable(tmp_path):
    # The alias stands for the observable A, so a formula naming it introduces no parameter.
    yaml = _problem(tmp_path / 'p', K_ROW + est('A_alias'), mapping='A_alias\tA\n',
                    observable='obsA\tA_alias\t1\tnormal\t\t\n')
    refused, message = _import_refused(yaml, tmp_path / 'out')
    assert refused == {'A_alias'}
    assert ("the mapping table makes it an alias of 'A', and in the model m.bngl 'A' is an "
            "observable, not a parameter") in message


@pytest.mark.parametrize('kwargs', [
    pytest.param(dict(observable='obsA\tA * time / time\t1\tnormal\t\t\n'),
                 id='in an observableFormula'),
    pytest.param(dict(conditions='c1\tv3\ttime\n', experiments='e1\t0\tc1\n'),
                 id='in a targetValue'),
])
def test_time_is_refused_as_a_parameter_wherever_the_tables_use_it(tmp_path, kwargs):
    # libpetab-python refuses 'time' as a parameterId before any table check (a reserved
    # keyword), so the oracle here is that rule: no table makes time a parameter.
    yaml = _problem(tmp_path / 'p', K_ROW + est('time'), **kwargs)
    refused, message = _import_refused(yaml, tmp_path / 'out')
    assert refused == {'time'}
    assert "'time' is the simulation time in PEtab math, a reserved name" in message


def test_the_check_needs_no_petab_extra(tmp_path, monkeypatch):
    real_import = builtins.__import__

    def no_petab(name, *args, **kwargs):
        if name == 'petab' or name.startswith('petab.') or name in ('sympy', 'libsbml'):
            raise ImportError(f'simulated missing {name}')
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, '__import__', no_petab)
    yaml = _problem(tmp_path / 'p', K_ROW + fixed('V3'))
    refused, message = _import_refused(yaml, tmp_path / 'out')
    assert refused == {'V3'}
    assert "Did you mean 'v3'" in message


# ---------------------------------------------------------------------------
# Several models, and the function on rows built in memory
# ---------------------------------------------------------------------------

SECOND_BNGL = BNGL.replace('  k 0.5\n  v3 1\n', '  k 0.5\n  v3 1\n  kdeg2 0.1\n')


def _models(*names):
    return [{'model_id': n.split('.')[0], 'location': n, 'language': 'bngl'} for n in names]


def test_a_parameter_of_any_model_is_allowed_and_a_typo_names_the_model():
    models = _models('one.bngl', 'two.bngl')
    texts = {'one.bngl': BNGL, 'two.bngl': SECOND_BNGL}
    rows = [PetabParameterRow('k', True, 0.01, 10), PetabParameterRow('kdeg2', True, 0.01, 1)]
    refuse_unlisted_parameter_ids(rows, models, texts, [], [], [], [])
    rows.append(PetabParameterRow('Kdeg2', False, nominal_value=0.2))
    with pytest.raises(PybnfError) as exc:
        refuse_unlisted_parameter_ids(rows, models, texts, [], [], [], [])
    assert ("'Kdeg2' (fixed): it is not a parameter of the models one.bngl, two.bngl, and no "
            "table introduces it as a parameter. Did you mean 'kdeg2' (a parameter of two.bngl)?") \
        in str(exc.value)


def test_a_condition_target_is_refused_even_when_a_targetvalue_names_it_elsewhere():
    # libpetab-python leaves a condition target out of the model parameters, but adds every
    # targetValue symbol back: k set by c1 and named in c2's targetValue is allowed.
    models = _models('one.bngl')
    rows = [PetabParameterRow('k', True, 0.01, 10)]
    c1 = PetabConditionRow('c1', 'k', '2')
    with pytest.raises(PybnfError, match="the condition 'c1' sets it"):
        refuse_unlisted_parameter_ids(rows, models, {'one.bngl': BNGL}, [], [], [c1], [])
    c2 = PetabConditionRow('c2', 'v3', 'k')
    refuse_unlisted_parameter_ids(rows, models, {'one.bngl': BNGL}, [], [], [c1, c2], [])


# ---------------------------------------------------------------------------
# PEtab math symbols, against libpetab-python's parser
# ---------------------------------------------------------------------------

FORMULAS = [
    'k', 'scale * A + offset', 'exp(k) + log(2, y)', 'pi + e + x', 'time + t',
    'true && w', 'false || f2', 'piecewise(1, x > 2, 0)', 'x^2', 'k__REF * 2', 'abs(-r)',
    '_a + a_1', 'x1e5 + 1e5', '2.5E-3 * b', '3.0 * d', 'log10(m) + ln(n) + sqrt(o)',
    'min(p1, p2) + max(p3,p4)', 'sign (q)', '-(2 * s0)', 'arcsinh(u) / 0', 'E + PI + Pi',
    'observableParameter1_obsA * A + noiseParameter2_obsA',
    # sympy folds 'inf + z' to inf, so inf sits in a piecewise here, where z survives.
    'piecewise(z, w > 0, inf)',
]


@pytest.mark.parametrize('formula', FORMULAS)
def test_petab_math_symbols_are_libpetabs_free_symbols(formula):
    math_mod = pytest.importorskip('petab.v2.math')
    expected = {str(s) for s in math_mod.sympify_petab(formula).free_symbols}
    got = petab_math_symbols(formula)
    assert len(got) == len(set(got))
    assert set(got) == expected
