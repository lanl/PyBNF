"""Regression and refusal tests for Batch A PR 3 (config directives & structure).

Covers:
* #964 -- condition naming the same target twice refused at load and at PEtab export.
* #953 -- experiment with ``equil_t_end:`` and no ``preequilibrate:`` refused at load and
  at PEtab export.
* #842 -- two ``postprocess`` entries targeting the same suffix refused at load.
* #841 -- duplicate legacy ``model = <file> : ...`` lines for the same model file refused.
* #834 -- legacy model/mutant listing two ``.exp`` files with the same basename across
  different directories refused at load.
* #823 -- ``design_grid`` ignored cleanly (does not extend simulated grid) on ordinary fits,
  and refused when active alongside ``cumulative``, whole-column normalization, or
  column-joint objectives.
"""

import numpy as np
import pytest

from pybnf import config, parse
from pybnf.petab import export as petab_export
from pybnf.printing import PybnfError


_DECAY_SBML = """\
<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="decay">
    <listOfCompartments><compartment id="c" size="1"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="10"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" value="0.5"/>
      <parameter id="L" value="1.0"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A"/></listOfReactants>
        <kineticLaw>
          <math xmlns="http://www.w3.org/1998/Math/MathML">
            <apply><times/><ci>k1</ci><ci>A</ci></apply>
          </math>
        </kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _write_decay_sbml_and_exp(tmp_path, name='decay', exp_name='e1.exp'):
    model_path = tmp_path / f'{name}.xml'
    model_path.write_text(_DECAY_SBML)
    times = np.array([0.0, 1.0, 2.0, 3.0])
    vals = 10.0 * np.exp(-0.5 * times)
    exp_path = tmp_path / exp_name
    exp_path.parent.mkdir(parents=True, exist_ok=True)
    rows = ['# time\tA\tA_SD'] + [f'{t}\t{v:.10f}\t0.5' for t, v in zip(times, vals)]
    exp_path.write_text('\n'.join(rows) + '\n')
    return model_path, exp_path


# =============================================================================
# #964: duplicate target in condition perturbations
# =============================================================================

@pytest.mark.parametrize('perts', [
    'L = 2, L = 7',
    'L = 2, L * 3',
    '"A()" = 1, "A()" = 2',
])
def test_condition_duplicate_target_refused_in_parse(perts):
    with pytest.raises(PybnfError) as exc:
        parse.ploop([f'condition: c, perturbations: {perts}\n'])
    assert 'c' in exc.value.message
    assert ('L' in exc.value.message) or ('A()' in exc.value.message)


def test_condition_duplicate_target_refused_in_direct_config_dict(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    raw = parse.ploop([
        'edition = 2\n',
        f'model: {model_path}\n',
        f'experiment: e1, data: {exp_path}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ])
    raw[('condition', 'dup')] = (None, [('L', '=', '2'), ('L', '=', '7')])
    with pytest.raises(PybnfError) as exc:
        config.Configuration(raw)
    assert 'dup' in exc.value.message
    assert 'L' in exc.value.message


def test_condition_duplicate_target_refused_by_petab_export(tmp_path):
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    conf_path = tmp_path / 'dup.conf'
    conf_path.write_text(
        f'edition = 2\n'
        f'model: {model_path}\n'
        f'condition: c, perturbations: L = 2, L = 7\n'
        f'experiment: e1, condition: c, data: {exp_path}\n'
        f'objective = sos\n'
        f'uniform_var = k1 0.1 2\n'
        f'job_type = de\n'
        f'population_size = 4\n'
        f'max_iterations = 2\n'
    )
    with pytest.raises(PybnfError) as exc:
        petab_export.export_job(conf_path, tmp_path / 'exported')
    assert 'c' in exc.value.message
    assert 'L' in exc.value.message


# =============================================================================
# #953: equil_t_end without preequilibrate
# =============================================================================

def test_equil_t_end_without_preequilibrate_refused_at_load(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        'edition = 2\n',
        f'model: {model_path}\n',
        'condition: on, perturbations: L = 2\n',
        f'experiment: e1, condition: on, equil_t_end: 5, data: {exp_path}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'e1' in exc.value.message
    assert 'equil_t_end' in exc.value.message
    assert 'preequilibrate' in exc.value.message


def test_equil_t_end_without_preequilibrate_refused_at_petab_export():
    with pytest.raises(PybnfError) as exc:
        petab_export._equil_t_end('e1', {'equil_t_end': '5'}, preequilibrate=None)
    assert 'e1' in exc.value.message
    assert 'equil_t_end' in exc.value.message
    assert 'preequilibrate' in exc.value.message


# =============================================================================
# #842: two postprocess entries naming the same suffix
# =============================================================================

def test_duplicate_postprocess_suffix_refused_at_load(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    s1 = tmp_path / 'p1.py'
    s2 = tmp_path / 'p2.py'
    s1.write_text('def postprocess(data):\n    return data\n')
    s2.write_text('def postprocess(data):\n    return data\n')
    lines = [
        'edition = 2\n',
        f'model: {model_path}\n',
        f'experiment: e1, data: {exp_path}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        f'postprocess = {s1} e1\n',
        f'postprocess = {s2} e1\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'e1' in exc.value.message
    assert 'postprocess' in exc.value.message


# =============================================================================
# #841: duplicate legacy model = <file> : <data> lines
# =============================================================================

def test_duplicate_legacy_model_lines_refused_in_parse():
    lines = [
        'model = parabola.bngl : par1.exp\n',
        'model = parabola.bngl : par2.exp\n',
    ]
    with pytest.raises(PybnfError) as exc:
        parse.ploop(lines)
    assert 'parabola.bngl' in exc.value.message


# =============================================================================
# #834: legacy .exp basename collision across directories
# =============================================================================

def test_legacy_same_basename_exp_files_refused_at_load(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, e1 = _write_decay_sbml_and_exp(tmp_path, exp_name='rep1/e1.exp')
    _, e2 = _write_decay_sbml_and_exp(tmp_path, exp_name='rep2/e1.exp')
    lines = [
        f'model = {model_path} : {e1}, {e2}\n',
        'time_course = suffix: e1, time: 3, step: 1\n',
        'objfunc = chi_sq\n',
        'uniform_var = k1 0.1 2\n',
        'fit_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'e1' in exc.value.message
    assert 'rep1/e1.exp' in exc.value.message
    assert 'rep2/e1.exp' in exc.value.message


# =============================================================================
# #823: design_grid ignored on ordinary fits & refused with row-coupled transforms
# =============================================================================

@pytest.mark.parametrize('job_type,extra', [
    ('de', ['max_iterations = 2\n']),
    ('check', []),
    ('profile_likelihood', ['max_iterations = 2\n', 'profile_likelihood_design = 0\n']),
])
def test_design_grid_does_not_extend_simulated_grid_on_non_design_jobs(
    tmp_path, monkeypatch, job_type, extra
):
    """Independent oracle: simulated points equal the exact measured times [0, 1, 2, 3],
    never extended by an ignored design_grid / design_t_end."""
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        'edition = 2\n',
        f'model: {model_path}\n',
        f'experiment: e1, data: {exp_path}\n',
        'objective = sos\n',
        'normalization A = peak\n',
        'uniform_var = k1 0.1 2\n',
        f'job_type = {job_type}\n',
        'population_size = 4\n',
        'design_grid = 13\n',
        'design_t_end = 12\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ] + extra
    conf = config.Configuration(parse.ploop(lines))
    actions = conf.models['decay'].actions
    assert len(actions) == 1
    assert actions[0].explicit_points == pytest.approx([0.0, 1.0, 2.0, 3.0])


@pytest.mark.parametrize('job_type,extra_job', [
    ('design', []),
    ('profile_likelihood', ['profile_likelihood_design = 1\n', 'max_iterations = 2\n']),
])
@pytest.mark.parametrize('transform_lines,expected_word', [
    (['objective = chi_sq\n', 'noise_model A = normal, sigma = fix_at 0.5, cumulative\n'], 'cumulative'),
    (['objective = sos\n', 'normalization A = peak\n'], 'peak'),
    (['profile_objective = kl\n'], 'kl'),
])
def test_active_design_grid_refused_with_row_coupled_transforms(
    tmp_path, monkeypatch, job_type, extra_job, transform_lines, expected_word
):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        'edition = 2\n',
        f'model: {model_path}\n',
        f'experiment: e1, data: {exp_path}\n',
        'uniform_var = k1 0.1 2\n',
        f'job_type = {job_type}\n',
        'population_size = 4\n',
        'design_grid = 13\n',
        'design_t_end = 6\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ] + extra_job + transform_lines
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'design_grid' in exc.value.message
    assert expected_word in exc.value.message
