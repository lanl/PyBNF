"""Independent reviewer tests for Batch A PR 3 (#964, #953, #842, #841, #834, #823).

Covers edge cases, sibling paths, independent numeric oracles, and regressions
for review findings not covered by ``test_batch_a_config_directives.py``.
"""

import numpy as np
import pytest

from pybnf import config, parse, pset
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
# #964 review: legacy mutant sibling & direct PEtab export dict sibling
# =============================================================================

def test_legacy_mutant_duplicate_target_refused(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    _, mut_exp = _write_decay_sbml_and_exp(tmp_path, exp_name='e1m1.exp')
    lines = [
        f'model = {model_path.name} : {exp_path.name}\n',
        'time_course = suffix: e1, time: 3, step: 1\n',
        f'mutant = {model_path.name} m1 k1=0.5 k1=2.0 : {mut_exp.name}\n',
        'objfunc = chi_sq\n',
        'uniform_var = L 0.1 2\n',
        'fit_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError, match=r'k1'):
        config.Configuration(parse.ploop(lines))


def test_petab_read_conditions_refuses_duplicate_target_in_direct_dict(tmp_path):
    model_path, _ = _write_decay_sbml_and_exp(tmp_path)
    registry = {
        model_path.name: petab_export._read_model(model_path.name, model_path, 'sbml'),
    }
    raw_conf = {('condition', 'dup'): (None, [('L', '=', '2'), ('L', '=', '7')])}
    with pytest.raises(PybnfError, match=r'dup.*L|L.*dup'):
        petab_export._read_conditions(raw_conf, [model_path.name], registry)


# =============================================================================
# #953 review: constraint-only experiment, end-to-end export_job, none preequil
# =============================================================================

def test_equil_t_end_without_preequilibrate_refused_on_constraint_only_experiment(
    tmp_path, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    model_path, _ = _write_decay_sbml_and_exp(tmp_path)
    prop = tmp_path / 'c1.prop'
    prop.write_text('A > 1 always weight 10\n')
    lines = [
        'edition = 2\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, t_end: 3, equil_t_end: 5, data: {prop.name}\n',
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


def test_equil_t_end_without_preequilibrate_refused_end_to_end_by_petab_export(tmp_path):
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    conf_path = tmp_path / 'orphan_equil.conf'
    conf_path.write_text(
        f'edition = 2\n'
        f'model: {model_path.name}\n'
        f'condition: on, perturbations: L = 2\n'
        f'experiment: e1, condition: on, equil_t_end: 5, data: {exp_path.name}\n'
        f'objective = sos\n'
        f'uniform_var = k1 0.1 2\n'
        f'job_type = de\n'
        f'population_size = 4\n'
        f'max_iterations = 2\n'
    )
    with pytest.raises(PybnfError) as exc:
        petab_export.export_job(conf_path, tmp_path / 'exported')
    assert 'e1' in exc.value.message
    assert 'equil_t_end' in exc.value.message
    assert 'preequilibrate' in exc.value.message


@pytest.mark.bngsim_sbml
def test_equil_t_end_with_perturbations_none_preequilibrate_is_accepted(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        'edition = 2\n',
        'sbml_backend = bngsim\n',
        f'model: {model_path.name}\n',
        'condition: basal, perturbations: none\n',
        f'experiment: e1, preequilibrate: basal, equil_t_end: 5, data: {exp_path.name}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    assert conf.models['decay'].actions[0].equil_fixed_time == pytest.approx(5.0)


# =============================================================================
# #842 review: same postprocess script twice & repeated suffix on one line
# =============================================================================

@pytest.mark.parametrize('pp_lines_fn', [
    lambda s: [f'postprocess = {s} e1\n', f'postprocess = {s} e1\n'],
    lambda s: [f'postprocess = {s} e1 e1\n'],
])
def test_duplicate_postprocess_same_script_or_same_line_refused(tmp_path, monkeypatch, pp_lines_fn):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    script = tmp_path / 'p1.py'
    script.write_text('def postprocess(data):\n    return data\n')
    lines = [
        'edition = 2\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, data: {exp_path.name}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ] + pp_lines_fn(script)
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'e1' in exc.value.message
    assert 'postprocess' in exc.value.message


# =============================================================================
# #841 review: path-spelling variants & model=/model: mix order dependence
# =============================================================================

def test_duplicate_legacy_model_different_path_spellings_refused_at_load(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        f'model = {model_path.name} : {exp_path.name}\n',
        f'model = ./{model_path.name} : {exp_path.name}\n',
        'time_course = suffix: e1, time: 3, step: 1\n',
        'objfunc = chi_sq\n',
        'uniform_var = k1 0.1 2\n',
        'fit_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError, match=r'decay'):
        config.Configuration(parse.ploop(lines))


def test_mixed_legacy_model_then_modern_model_decl_refused_consistently():
    # Reverse order (`model: decay.xml` then `model = decay.xml : e1.exp`) raises PybnfError.
    with pytest.raises(PybnfError, match=r'decay\.xml'):
        parse.ploop([
            'model: decay.xml\n',
            'model = decay.xml : e1.exp\n',
        ])
    # Swapping the two lines should also raise rather than silently accepting both.
    with pytest.raises(PybnfError, match=r'decay\.xml'):
        parse.ploop([
            'model = decay.xml : e1.exp\n',
            'model: decay.xml\n',
        ])


# =============================================================================
# #834 review: legacy mutant basename collision & edition-2 replicate non-regression
# =============================================================================

def test_legacy_mutant_same_basename_exp_files_refused_at_load(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, e_base = _write_decay_sbml_and_exp(tmp_path, exp_name='e1.exp')
    _, m1 = _write_decay_sbml_and_exp(tmp_path, exp_name='rep1/e1m1.exp')
    _, m2 = _write_decay_sbml_and_exp(tmp_path, exp_name='rep2/e1m1.exp')
    lines = [
        f'model = {model_path.name} : {e_base.name}\n',
        'time_course = suffix: e1, time: 3, step: 1\n',
        f'mutant = {model_path.name} m1 L=2 : {m1}, {m2}\n',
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
    assert 'e1m1' in exc.value.message
    assert 'rep1/e1m1.exp' in exc.value.message
    assert 'rep2/e1m1.exp' in exc.value.message


def test_edition2_replicates_with_same_basename_across_dirs_still_stack(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, r1 = _write_decay_sbml_and_exp(tmp_path, exp_name='rep1/e1.exp')
    _, r2 = _write_decay_sbml_and_exp(tmp_path, exp_name='rep2/e1.exp')
    lines = [
        'edition = 2\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, data: {r1}, {r2}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    assert conf.exp_data['decay']['e1'].data.shape[0] == 8


# =============================================================================
# #823 review: whole-fit / chained normalization, wasserstein, analytic scale,
#              independent scoring oracle, and BPSL constraint interaction
# =============================================================================

@pytest.mark.parametrize('transform_lines,expected_word', [
    (['objective = sos\n', 'normalization = peak\n'], 'peak'),
    (['objective = sos\n', 'normalization e1.A = init\n'], 'init'),
    (['objective = sos\n', 'normalization A = floor 0.05, scale\n'], 'floor'),
    (['profile_objective = wasserstein\n'], 'wasserstein'),
])
def test_active_design_grid_refused_with_additional_row_coupled_forms(
    tmp_path, monkeypatch, transform_lines, expected_word
):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        'edition = 2\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, data: {exp_path.name}\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = design\n',
        'design_grid = 13\n',
        'design_t_end = 6\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ] + transform_lines
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'design_grid' in exc.value.message
    assert expected_word in exc.value.message


def test_active_design_grid_allows_pure_analytic_scale(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    lines = [
        'edition = 2\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, data: {exp_path.name}\n',
        'objective = sos\n',
        'normalization A = scale\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = design\n',
        'design_grid = 13\n',
        'design_t_end = 6\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    pts = conf.models['decay'].actions[0].explicit_points
    assert len(pts) > 4
    assert max(pts) == pytest.approx(6.0)


def test_ignored_design_grid_does_not_corrupt_zero_normalized_sos_oracle(tmp_path, monkeypatch):
    """Independent oracle: with zero (z-score) normalization on an ordinary de fit,
    an ignored design_grid + design_t_end=12 produces the exact analytic normalized SOS
    (0.0 at k1=0.5), whereas extending the grid to t=12 would shift mean/std and corrupt it."""
    monkeypatch.chdir(tmp_path)
    model_path, _ = _write_decay_sbml_and_exp(tmp_path)
    times = np.array([0.0, 1.0, 2.0, 3.0])
    raw_vals = 10.0 * np.exp(-0.5 * times)
    norm_vals = (raw_vals - raw_vals.mean()) / raw_vals.std(ddof=1)
    exp_path = tmp_path / 'norm_e1.exp'
    rows = ['# time\tA'] + [f'{t}\t{v:.10f}' for t, v in zip(times, norm_vals)]
    exp_path.write_text('\n'.join(rows) + '\n')

    lines = [
        'edition = 2\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, data: {exp_path.name}\n',
        'objective = sos\n',
        'normalization = zero\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'design_grid = 13\n',
        'design_t_end = 12\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    ps = pset.PSet([v.set_value(0.5) for v in conf.variables])
    sim_e1 = conf.models['decay'].copy_with_param_set(ps).execute(str(tmp_path / 'out'), 'run', 30)
    sim_e1['e1'].normalize(conf.config['normalization']['e1'])
    score = conf.obj.evaluate_multiple({'decay': sim_e1}, conf.exp_data, ps, show_warnings=False)
    assert score == pytest.approx(0.0, abs=1e-6)


@pytest.mark.bngsim_sbml
def test_active_design_grid_refused_with_trajectory_constraints(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_sbml_and_exp(tmp_path)
    prop_path = tmp_path / 'c1.prop'
    prop_path.write_text('A > 1 always weight 100\n')
    lines = [
        'edition = 2\n',
        'sbml_backend = bngsim\n',
        f'model: {model_path.name}\n',
        f'experiment: e1, data: {exp_path.name}, {prop_path.name}\n',
        'objective = sos\n',
        'uniform_var = k1 0.1 2\n',
        'job_type = profile_likelihood\n',
        'profile_likelihood_design = 1\n',
        'design_grid = 13\n',
        'design_t_end = 12\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError, match=r'design_grid'):
        config.Configuration(parse.ploop(lines))
