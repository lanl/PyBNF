"""Tests from the sixth independent review of the #956 fix.

1. The reference shapes that main exported as ``A0 = kr`` (not valid PEtab) and re-imported to
   the original job: each now exports lint-clean as ``A0 = kr__REF``, and its import is refused.
2. Two scans over two fitted parameters: the export re-imports as one-point experiments, and
   the fitter's simulation of the re-imported job equals the original's at each dose.
3. A scan over a fitted parameter beside a time course re-imports to the original job.
4. Branches of the refusal messages: the tail of a long parameter list, a model with no
   parameters, the plural for a parameter that both a rule and an event set, and the export
   refusal naming the unused parameter.
5. A model parameter named ``time`` is allowed as a row, as on main (libpetab-python cannot
   load the problem); an override token in parentheses (strict ``xfail``, see below).
"""
import os
import sys

import pytest

pytest.importorskip('petab.v2')

import pybnf  # noqa: E402
from pybnf.petab import export_job, import_job  # noqa: E402
from pybnf.petab._parameter_ids import refuse_unlisted_parameter_ids  # noqa: E402
from pybnf.petab.parameters import PetabParameterRow  # noqa: E402
from pybnf.printing import PybnfError  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(pybnf.__file__)), 'tests'))
import test_reviewer_956_r2 as r2  # noqa: E402

TC, D, POINT = r2.TC, r2.D, r2.POINT


def _conditions(yaml):
    return {tuple(line.split('\t'))
            for line in (yaml.parent / 'conditions.tsv').read_text().splitlines()[1:]}


def _conf_lines(conf):
    return sorted(ln for ln in conf.read_text().splitlines()
                  if ln.startswith(('condition:', 'experiment:', 'uniform_var')))


# ---------------------------------------------------------------------------
# 1. Reference shapes main round-tripped
# ---------------------------------------------------------------------------

# On main (2181a340) each of these jobs exported `X = kr` (which libpetab-python's lint
# refuses) and import_job read the export back to the same conditions and experiments
# (on main). Now the export is lint-clean and the import of it is
# refused, so a user who exports and re-imports such a job has lost that.
@pytest.mark.parametrize('experiments, files, conditions, row', [
    (['ko, condition: ko, data: ko.exp'], {'ko.exp': TC},
     ['ko, perturbations: kr = 0.5, A0 = kr'], ('cond_ko', 'A0', 'kr__REF')),
    (['ko, condition: ko, data: ko.exp'], {'ko.exp': TC},
     ['ko, perturbations: kr * 2, A0 = kr'], ('cond_ko', 'A0', 'kr__REF')),
    (['pe, preequilibrate: eq, condition: r, data: ko.exp'], {'ko.exp': TC},
     ['eq, perturbations: A0 = kr', 'r, perturbations: kr * 2'], ('cond_eq', 'A0', 'kr__REF')),
], ids=['absolute and reference, one experiment', 'relative and reference, one experiment',
        'reference in a pre-equilibration'])
def test_a_reference_shape_main_round_tripped_is_valid_petab_and_no_longer_imports(
        tmp_path, experiments, files, conditions, row):
    conf = r2._job(tmp_path / 'job', experiments, files, conditions=conditions)
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    assert row in _conditions(yaml)
    with pytest.raises(NotImplementedError, match="targetValue 'kr__REF' for 'A0'"):
        import_job(yaml, tmp_path / 'out')
    assert not (tmp_path / 'out' / 'imported.conf').exists()


# ---------------------------------------------------------------------------
# 2. Two scans over two fitted parameters
# ---------------------------------------------------------------------------

def test_two_scans_over_two_fit_parameters_re_import_with_the_same_values(tmp_path):
    pytest.importorskip('bngsim')
    conf, yaml = r2._export(tmp_path, 'two_scans_kr_kf')
    assert r2.lint_messages(yaml) == []
    original = r2.native(conf, POINT)
    import_job(yaml, tmp_path / 'out')
    imported = tmp_path / 'out' / 'imported.conf'
    lines = _conf_lines(imported)
    # one conditioned experiment per dose, the pins dropped, the two fit parameters back
    assert 'condition: d1_0, perturbations: kr = 0.1' in lines
    assert 'condition: d2_2, perturbations: kf = 0.4' in lines
    assert [ln for ln in lines if ln.startswith('uniform_var')] == [
        'uniform_var = kf 0.05 3', 'uniform_var = kr 0.02 2']
    assert '__REF' not in imported.read_text()
    again = r2.native(imported, POINT)
    for scan in ('d1', 'd2'):
        cols, rows = original[scan]
        for i, row in enumerate(rows):
            name = f'{scan}_{i}'
            cols2, rows2 = again[name + name]
            assert rows2[-1][cols2.index('Obs_B')] == pytest.approx(
                row[cols.index('Obs_B')], rel=1e-5, abs=1e-5)


# ---------------------------------------------------------------------------
# 3. A scan over a fitted parameter beside a time course
# ---------------------------------------------------------------------------

def test_a_scan_over_a_fit_parameter_beside_a_time_course_re_imports_to_the_job(tmp_path):
    pytest.importorskip('bngsim')
    conf = r2._job(tmp_path / 'job', ['wt, data: wt.exp', 'dose, data: dose.exp'],
                   {'wt.exp': TC, 'dose.exp': D('kr')}, objective='sos')
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    imported = tmp_path / 'out' / 'imported.conf'
    assert _conf_lines(imported) == [
        'experiment: dose, method: ode, data: dose.exp',
        'experiment: wt, method: ode, data: wt.exp',
        'uniform_var = kf 0.05 3', 'uniform_var = kr 0.02 2']
    original, again = r2.native(conf, POINT), r2.native(imported, POINT)
    for name in ('wt', 'dose'):
        assert again[name][0] == original[name][0]
        assert [x for row in again[name][1] for x in row] == pytest.approx(
            [x for row in original[name][1] for x in row], rel=1e-6, abs=1e-6)


# ---------------------------------------------------------------------------
# 4. Message branches no test of the change reads
# ---------------------------------------------------------------------------

def _bngl_models():
    return [{'model_id': 'm', 'location': 'm.bngl', 'language': 'bngl'}]


def _refusal(rows, text, language='bngl', location='m.bngl'):
    models = [{'model_id': 'm', 'location': location, 'language': language}]
    with pytest.raises(PybnfError) as exc:
        refuse_unlisted_parameter_ids(rows, models, {location: text}, [], [], [], [])
    return str(exc.value)


def test_a_long_parameter_list_is_cut_at_twelve_and_counted():
    many = r2.BNGL.replace('  v3 1\n', '  v3 1\n' + ''.join(f'  p{i:02d} 1\n' for i in range(14)))
    message = _refusal([PetabParameterRow('zzzzzz', True, 0.01, 10)], many)
    assert message.endswith(
        'The parameters of the model m.bngl are k, p00, p01, p02, p03, p04, p05, p06, p07, '
        'p08, p09, p10, and 4 more.')


def test_a_model_with_no_parameters_gets_no_parameter_list():
    bare = ('begin model\nbegin molecule types\n  X()\nend molecule types\n'
            'begin seed species\n  X() 1\nend seed species\n'
            'begin observables\n  Molecules A X()\nend observables\nend model\n')
    message = _refusal([PetabParameterRow('zz', False, None, None, 5.0)], bare)
    assert message.endswith("'zz' (fixed): it is not a parameter of the model m.bngl, and no "
                            "table introduces it as a parameter.")


_RULE_AND_EVENT = r2.SBML.replace(
    '<listOfReactions>',
    f'<listOfRules><rateRule variable="pevt"><math {r2._M}><cn>1</cn></math></rateRule>'
    '</listOfRules>\n    <listOfReactions>')


def test_a_parameter_a_rule_and_an_event_set_is_told_to_remove_the_constructs():
    message = _refusal([PetabParameterRow('pevt', True, 0.01, 10)], _RULE_AND_EVENT,
                       language='sbml', location='m.xml')
    assert ("'pevt' (estimated): in the model m.xml it is the target of a rate rule and an "
            "event assignment") in message
    assert "or remove the constructs if 'pevt' should be a constant." in message


def test_the_export_refusal_names_the_unused_parameter_not_the_first_surrogate(tmp_path):
    # kf and kr are both in the surrogate set; only kr has no simulation at its fitted value.
    # (The change's tests pass with the message naming sorted(surrogate)[0], here kf.)
    conf = r2._job(tmp_path / 'job', ['a, condition: a, data: a.exp', 'b, condition: b, data: b.exp'],
                   {'a.exp': TC, 'b.exp': TC},
                   conditions=['a, perturbations: kf * 2, kr = 0', 'b, perturbations: kf * 3, kr = 1'])
    with pytest.raises(PybnfError) as exc:
        export_job(conf, tmp_path / 'petab')
    message = str(exc.value)
    assert "Fit parameter(s) ['kr'] cannot be exported" in message
    assert "runs at the fitted value of 'kr'" in message
    assert "(condition 'a' sets it; condition 'b' sets it)" in message
    assert "row 'kr__REF'" in message and "Fix 'kr'" in message
    assert "'kf'" not in message


# ---------------------------------------------------------------------------
# 5. `time` as a model parameter, and an override token in parentheses
# ---------------------------------------------------------------------------

def test_a_model_parameter_named_time_is_still_allowed_as_a_row(tmp_path):
    # The PR text says `time` is never a parameter. The check leaves `time` out of what the
    # tables introduce, but not out of the models' parameters: a row for a model parameter
    # named `time` imports, as on main. libpetab-python refuses the id when it loads the table.
    model = r2.SBML.replace('<parameter id="pevt"',
                            '<parameter id="time" value="1" constant="true"/>\n'
                            '      <parameter id="pevt"')
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'time' + r2.EST, model=model, lang='sbml')
    assert any('`time` is a reserved keyword' in m for m in r2.lint_messages(yaml))
    import_job(yaml, tmp_path / 'out')
    assert 'uniform_var = time 0.01 10' in (tmp_path / 'out' / 'imported.conf').read_text()


@pytest.mark.parametrize('cell', ['(sd)', '((sd))', ' sd '])
def test_an_override_token_in_parentheses_names_its_parameter(tmp_path, cell):
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'sd' + r2.EST,
                       noise='noiseParameter1_obsA', placeholders='noiseParameter1_obsA',
                       noise_cell=cell)
    assert r2.lint_messages(yaml) == []
    assert r2.libpetab_refused(yaml) == set()
    try:
        import_job(yaml, tmp_path / 'out')
    except PybnfError as exc:
        assert 'lists ids that PEtab does not allow' not in str(exc)


@pytest.mark.parametrize('cell', ['2*sd', '-sd', 'sd*sd'])
def test_an_override_expression_names_no_parameter(tmp_path, cell):
    # libpetab-python reads an override token that is not a single symbol as no parameter.
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'sd' + r2.EST,
                       noise='noiseParameter1_obsA', placeholders='noiseParameter1_obsA',
                       noise_cell=cell)
    assert r2.libpetab_refused(yaml) == {'sd'}
    with pytest.raises(PybnfError, match="'sd'"):
        import_job(yaml, tmp_path / 'out')
