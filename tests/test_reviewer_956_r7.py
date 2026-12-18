"""Tests from the seventh independent review of the #956 fix.

The check reads a measurements-table override token as libpetab-python's parser reads it
(``_override_symbol``). These tests compare that reading with libpetab-python 0.11.0's, token by
token and through ``import_job``, in ``observableParameters`` as well as ``noiseParameters``.

1. ``_override_symbol`` against ``petab.v2.math.sympify_petab`` on plain, parenthesized,
   numeric, reserved and malformed tokens.
2. Through ``import_job``: the rows the importer refuses are the rows libpetab-python's valid
   set leaves out, for each token in each column, and in cells of two tokens.
3. A parenthesized token never brings back what the check takes out: a placeholder, ``time``,
   a condition target, an SBML parameter only an event sets.
4. What the importer makes of ``(sd)``: in ``observableParameters`` the job loads and uses
   ``sd`` (estimated) or its nominal value (fixed).
5. A token that libpetab-python's parser reduces to one symbol (``+sd``, ``--sd``, ``sd+0``)
   names that symbol, and its row imports.
6. A strict ``xfail``: ``(sd)`` in ``noiseParameters`` passes the check, but the importer
   writes ``sigma = fit (sd)``, a conf that does not load (the same on main).
"""
import os
import re

import pytest

pytest.importorskip('petab.v2')

import sympy as sp  # noqa: E402
from petab.v2.math import sympify_petab  # noqa: E402

from pybnf.petab import import_job  # noqa: E402
from pybnf.petab._parameter_ids import _override_symbol  # noqa: E402
from pybnf.printing import PybnfError  # noqa: E402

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
begin reaction rules
  0 -> X() v3
  X() -> 0 k
end reaction rules
end model
"""
_M = 'xmlns="http://www.w3.org/1998/Math/MathML"'
SBML = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="v3" value="5" constant="true"/>
      <parameter id="pevt" value="1" constant="false"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false"><listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math {_M}><apply><times/><ci>v3</ci><ci>pevt</ci></apply></math></kineticLaw></reaction>
      <reaction id="r2" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math {_M}><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>
    </listOfReactions>
    <listOfEvents><event id="ev" useValuesFromTriggerTime="true"><trigger initialValue="true" persistent="true"><math {_M}><apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>5</cn></apply></math></trigger>
      <listOfEventAssignments><eventAssignment variable="pevt"><math {_M}><cn>2</cn></math></eventAssignment></listOfEventAssignments></event></listOfEvents>
  </model>
</sbml>
"""
EST = '\ttrue\t0.01\t10\t\n'
FIX = '\tfalse\t\t\t7\n'

# observables.tsv rows: one or two placeholders, in the noise or the observable formula
NOISE1 = 'obsA\tA\tnoiseParameter1_obsA\tnormal\t\tnoiseParameter1_obsA\n'
NOISE2 = ('obsA\tA\tnoiseParameter1_obsA + noiseParameter2_obsA * A\tnormal\t\t'
          'noiseParameter1_obsA;noiseParameter2_obsA\n')
OBS1 = 'obsA\tobservableParameter1_obsA * A\t1\tnormal\tobservableParameter1_obsA\t\n'
OBS2 = ('obsA\tobservableParameter1_obsA * A + observableParameter2_obsA\t1\tnormal\t'
        'observableParameter1_obsA;observableParameter2_obsA\t\n')
SHAPES = {('noise', 1): NOISE1, ('noise', 2): NOISE2, ('obs', 1): OBS1, ('obs', 2): OBS2}
COLUMN = {'noise': 'noiseParameters', 'obs': 'observableParameters'}


def _problem(root, column, cell, params, *, tokens=1, model=BNGL, lang='bngl', conditions=''):
    root.mkdir(parents=True)
    name = 'm.xml' if lang == 'sbml' else 'm.bngl'
    (root / name).write_text(model)
    (root / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n' + params)
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\t'
        'observablePlaceholders\tnoisePlaceholders\n' + SHAPES[column, tokens])
    eid = 'e1' if conditions else ''
    (root / 'measurements.tsv').write_text(
        f'observableId\texperimentId\ttime\tmeasurement\t{COLUMN[column]}\n'
        + ''.join(f'obsA\t{eid}\t{t}\t{t}\t{cell}\n' for t in range(1, 5)))
    yaml = ('format_version: 2.0.0\nparameter_files: [parameters.tsv]\n'
            'observable_files: [observables.tsv]\nmeasurement_files: [measurements.tsv]\n')
    if conditions:
        (root / 'conditions.tsv').write_text('conditionId\ttargetId\ttargetValue\n' + conditions)
        (root / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\ne1\t0\tc1\n')
        yaml += 'condition_files: [conditions.tsv]\nexperiment_files: [experiments.tsv]\n'
    yaml += f'model_files:\n  m:\n    location: {name}\n    language: {lang}\n'
    (root / 'problem.yaml').write_text(yaml)
    return root / 'problem.yaml'


def libpetab_refused(yaml):
    """The parameters-table ids libpetab-python's own valid set leaves out."""
    import petab.v2 as pv2
    from petab.v2.lint import get_valid_parameters_for_parameter_table
    problem = pv2.Problem.from_yaml(str(yaml))
    return {p.id for p in problem.parameters} - get_valid_parameters_for_parameter_table(problem)


def lint_messages(yaml):
    import petab.v2 as pv2
    from petab.v2.lint import lint_problem
    problem = pv2.Problem.from_yaml(str(yaml))
    return [str(getattr(r, 'message', r)) for r in lint_problem(problem)]


def importer_refused(yaml, out):
    """The ids the parameters-table check refuses (empty when the import gets past it)."""
    try:
        import_job(yaml, out)
    except PybnfError as exc:
        if 'lists ids that PEtab does not allow' in str(exc):
            return set(re.findall(r"^  - '([^']+)' \((?:estimated|fixed)\)", str(exc), re.M))
    except NotImplementedError:
        pass
    return set()


def _loaded(out):
    from pybnf.parse import load_config
    cwd = os.getcwd()
    os.chdir(out)
    try:
        return load_config('imported.conf')
    finally:
        os.chdir(cwd)


def _conf_lines(out, *starts):
    return [ln for ln in (out / 'imported.conf').read_text().splitlines() if ln.startswith(starts)]


# ---------------------------------------------------------------------------
# 1. _override_symbol against libpetab-python's parser
# ---------------------------------------------------------------------------

def _libpetab_symbol(token):
    """The parameter id libpetab-python reads the token as, None when it reads something else,
    'ERROR' when its parser refuses the token."""
    try:
        expr = sympify_petab(token)
    except Exception:
        return 'ERROR'
    return str(expr) if isinstance(expr, sp.Symbol) else None


AGREE = ['sd', '(sd)', '((sd))', '( sd )', '( ( sd ) )', '(((sd)))', 'sd_1', '_sd', '(k)',
         'time', '(time)', 'Time',
         '1', '(1)', '1.0', '1e5', '(1e5)', '-1', '(-1)',
         'inf', '(inf)', '-inf', 'true', 'false', '(true)',
         '2*sd', '(2*sd)', '-sd', '(-sd)', 'sd*sd', 'sd*1', '1*sd', 'sd/1', 'sd^1', '(sd)^1',
         '(sd)*(1)', '(a)+(b)', '(a)*(b)', 'a+b', 'pow(sd,1)', 'abs(sd)', '(abs(sd))',
         'sd > 0', '!sd', 'sd && true']


@pytest.mark.parametrize('token', AGREE)
def test_an_override_token_is_read_as_libpetab_reads_it(token):
    assert _libpetab_symbol(token) != 'ERROR'
    assert _override_symbol(token) == _libpetab_symbol(token)


@pytest.mark.parametrize('token', ['(sd', 'sd)', '((sd)', '(sd))', '()', '(())', 'sd()',
                                   'sd sd', '(sd)(sd)', '(sd) (x)', ')sd(', 'sd(', '2 sd',
                                   'f(sd)', '(f(sd))', '.5', '3.', '(sd-', '-sd)', ')sd)'])
def test_a_token_libpetab_cannot_parse_names_no_parameter(token):
    # libpetab-python cannot load the measurements table; the check must not read a
    # parameter out of the pieces.
    assert _libpetab_symbol(token) == 'ERROR'
    assert _override_symbol(token) is None


# ---------------------------------------------------------------------------
# 2. Through import_job, in both columns
# ---------------------------------------------------------------------------

CELLS = ['sd', '(sd)', '((sd))', '( sd )', '2*sd', '(2*sd)', '-sd', 'sd*sd', 'sd*1',
         'pow(sd,1)', '(1)', '1', '(k)', 'k', 'inf', '(time)']


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', CELLS)
def test_the_importer_refuses_the_rows_libpetab_leaves_out(tmp_path, column, cell):
    yaml = _problem(tmp_path / 'p', column, cell, 'k' + EST + 'sd' + EST)
    expected = libpetab_refused(yaml)
    assert expected == (set() if _libpetab_symbol(cell) == 'sd' else {'sd'})
    assert importer_refused(yaml, tmp_path / 'out') == expected
    if expected:
        assert not (tmp_path / 'out' / 'imported.conf').exists()


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell, refused', [
    ('(sd);(b)', set()), ('sd;(b)', set()), (' ( sd ) ; ((b)) ', set()),
    ('(sd);2*b', {'b'}), ('2*sd;(b)', {'sd'}), ('(sd);1', {'b'}), ('(sd);(sd)', {'b'}),
    ('(sd);(time)', {'b'}), ('-sd;-b', {'sd', 'b'}),
])
def test_each_token_of_a_cell_is_read_on_its_own(tmp_path, column, cell, refused):
    yaml = _problem(tmp_path / 'p', column, cell, 'k' + EST + 'sd' + EST + 'b' + EST, tokens=2)
    assert libpetab_refused(yaml) == refused
    assert importer_refused(yaml, tmp_path / 'out') == refused


# ---------------------------------------------------------------------------
# 3. Parentheses do not bring back what the check takes out
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('column, cell, row', [
    ('noise', '(noiseParameter1_obsA)', 'noiseParameter1_obsA'),
    ('obs', '(observableParameter1_obsA)', 'observableParameter1_obsA'),
])
def test_a_placeholder_in_parentheses_is_still_a_placeholder(tmp_path, column, cell, row):
    yaml = _problem(tmp_path / 'p', column, cell, 'k' + EST + row + EST)
    assert libpetab_refused(yaml) == {row}
    assert importer_refused(yaml, tmp_path / 'out') == {row}


@pytest.mark.parametrize('column', ['noise', 'obs'])
def test_a_condition_target_in_parentheses_is_still_a_condition_target(tmp_path, column):
    yaml = _problem(tmp_path / 'p', column, '(v3)', 'k' + EST + 'v3' + EST,
                    conditions='c1\tv3\t2\n')
    assert libpetab_refused(yaml) == {'v3'}
    with pytest.raises(PybnfError, match="the condition 'c1' sets it"):
        import_job(yaml, tmp_path / 'out')


@pytest.mark.parametrize('column', ['noise', 'obs'])
def test_an_event_only_parameter_in_parentheses_is_still_refused(tmp_path, column):
    yaml = _problem(tmp_path / 'p', column, '(pevt)', 'k' + EST + 'pevt' + EST,
                    model=SBML, lang='sbml')
    # libpetab-python's valid set holds pevt; its lint (CheckModelEntityEligibility) refuses it
    assert any('pevt' in m for m in lint_messages(yaml))
    with pytest.raises(PybnfError, match="'pevt' \\(estimated\\).*event assignment"):
        import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 4. What the importer makes of (sd) in observableParameters
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('cell', ['(sd)', '((sd))', '( sd )'])
def test_a_parenthesized_observable_parameter_is_fitted_in_the_imported_job(tmp_path, cell):
    yaml = _problem(tmp_path / 'p', 'obs', cell, 'k' + EST + 'sd' + EST)
    assert lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert _conf_lines(tmp_path / 'out', 'observable:') == ['observable: obsA, formula: A*sd']
    assert sorted(v.name for v in _loaded(tmp_path / 'out').variables) == ['k', 'sd']


def test_a_fixed_row_named_through_parentheses_keeps_its_value(tmp_path):
    # The #956 failure was a fixed row dropped without a message. A fixed row that only a
    # parenthesized token names is allowed now; its nominalValue must reach the job.
    yaml = _problem(tmp_path / 'p', 'obs', '(sd);(b)', 'k' + EST + 'sd' + FIX + 'b' + EST,
                    tokens=2)
    assert lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert _conf_lines(tmp_path / 'out', 'observable:') == ['observable: obsA, formula: 7*A + b']
    assert sorted(v.name for v in _loaded(tmp_path / 'out').variables) == ['b', 'k']


# ---------------------------------------------------------------------------
# 5. Findings
# ---------------------------------------------------------------------------

# libpetab-python reads an override token through its PEtab math parser, and what comes back
# for `+sd`, `--sd`, `sd+0` or `sd + sd - sd` is the symbol `sd`. Its valid set then holds
# `sd`, and its full lint is clean; the check reads them the same way.
REDUCED = ['+sd', '(+sd)', '+(sd)', '--sd', '-(-sd)', 'sd+0', '(sd+0)', 'sd + sd - sd']


@pytest.mark.parametrize('token', REDUCED)
def test_a_token_libpetab_reduces_to_one_symbol_names_it(token):
    assert _libpetab_symbol(token) == 'sd'
    assert _override_symbol(token) == 'sd'


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', REDUCED)
def test_a_row_libpetab_allows_through_a_reduced_token_imports(tmp_path, column, cell):
    yaml = _problem(tmp_path / 'p', column, cell, 'k' + EST + 'sd' + EST)
    assert lint_messages(yaml) == []
    assert libpetab_refused(yaml) == set()
    assert importer_refused(yaml, tmp_path / 'out') == set()


# `(sd)` in noiseParameters passes the check, but the importer's noise path does not read it
# as `sd`: it writes `sigma = fit (sd)`, which the conf loader refuses. A fixed `sd` is not
# inlined either. The same on main.
@pytest.mark.xfail(strict=True, reason='the noise path writes the token '
                   'as written, and the conf does not load (as on main)')
@pytest.mark.parametrize('params, line', [
    ('k' + EST + 'sd' + EST, 'noise_model = gaussian, sigma = fit sd'),
    ('k' + EST + 'sd' + FIX, 'noise_model = gaussian, sigma = fix_at 7'),
], ids=['estimated', 'fixed'])
def test_a_parenthesized_noise_parameter_gives_a_job_that_loads(tmp_path, params, line):
    yaml = _problem(tmp_path / 'p', 'noise', '(sd)', params)
    assert lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert _conf_lines(tmp_path / 'out', 'noise_model') == [line]
    _loaded(tmp_path / 'out')


@pytest.mark.parametrize('params, line', [
    ('k' + EST + 'sd' + EST, 'noise_model = gaussian, sigma = fit sd'),
    ('k' + EST + 'sd' + FIX, 'noise_model = gaussian, sigma = fix_at 7'),
], ids=['estimated', 'fixed'])
def test_control_the_bare_noise_parameter_gives_a_job_that_loads(tmp_path, params, line):
    yaml = _problem(tmp_path / 'p', 'noise', 'sd', params)
    import_job(yaml, tmp_path / 'out')
    assert _conf_lines(tmp_path / 'out', 'noise_model') == [line]
    _loaded(tmp_path / 'out')


@pytest.mark.parametrize('token, name', [('sd', 'sd'), ('(sd)', 'sd'), ('( (sd) )', 'sd'),
                                         ('+sd', None), ('2*sd', None), ('(sd', None),
                                         ('1', None)])
def test_without_the_petab_extra_only_parentheses_are_dropped(monkeypatch, token, name):
    # A None entry in sys.modules makes the import raise ImportError.
    monkeypatch.setitem(__import__('sys').modules, 'petab.v2.math', None)
    assert _override_symbol(token) == name
