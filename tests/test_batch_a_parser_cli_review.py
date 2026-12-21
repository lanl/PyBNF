"""Independent reviewer tests for Batch A PR 1 (parser, CLI, HMC, DREAM proposal, notebook).

Adds independent-oracle, sibling-path, and interaction coverage not in
``tests/test_batch_a_parser_cli.py``, including regressions for defects found
during independent review.
"""

import builtins
import io
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from pybnf import config, parse
from pybnf.algorithms.samplers.dream import DreamAlgorithm
from pybnf.algorithms.samplers.hmc import HMCSampler
from pybnf.noise.source import FormulaSigma
from pybnf.petab import formula as petab_formula
from pybnf.petab.import_ import _write_conf
from pybnf.printing import PybnfError
from pybnf.pybnf import _prepare_run_directories, _resolve_continue_file


_SIMPLE_DECAY_SBML = """\
<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="decay">
    <listOfCompartments><compartment id="c" size="1"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="10"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" value="0.5"/>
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


def _write_decay_problem(tmp_path, k_true=0.5, with_sd=False):
    """Write an SBML exponential-decay model A(t) = 10 * exp(-k_true * t) and exact data."""
    model_path = tmp_path / 'decay.xml'
    model_path.write_text(_SIMPLE_DECAY_SBML)
    times = np.array([0.0, 1.0, 2.0, 3.0])
    vals = 10.0 * np.exp(-k_true * times)
    exp_path = tmp_path / 'decay.exp'
    if with_sd:
        rows = ['# time\tA\tA_SD'] + [f'{t}\t{v:.10f}\t0.5' for t, v in zip(times, vals)]
    else:
        rows = ['# time\tA'] + [f'{t}\t{v:.10f}' for t, v in zip(times, vals)]
    exp_path.write_text('\n'.join(rows) + '\n')
    return model_path, exp_path


def _import_notebook_helper():
    nb_dir = str(Path(__file__).resolve().parent.parent / 'examples' / 'notebooks')
    if nb_dir not in sys.path:
        sys.path.insert(0, nb_dir)
    import pybnf_notebook
    return pybnf_notebook


# =============================================================================
# #1033 & #1055: 1-based line numbers & format hints
# =============================================================================

@pytest.mark.parametrize('line,expected_fragment', [
    ('exponential_var = k\n', "'exponential_var=v x'"),
    ('normal_var = k\n', "'normal_var=v x y'"),
    ('uniform_var = k\n', "'uniform_var=v x y z'"),
    ('var = k\n', "'var=v x' or 'var=v x y'"),
    ('postprocess = \n', "where s1, s2, ... are strings"),
    ('objective = banana, a = bogus\n', "objective = <target>"),
    ('mode: weight = bad\n', "mode: weight = <w>"),
    ('expression = \n', "PEtab-math expression"),
    ('callable = \n', "<module:func>"),
])
def test_specific_key_format_hints_match_grammar(line, expected_fragment):
    with pytest.raises(PybnfError) as exc:
        parse.ploop(['# comment\n', '\n', line])
    assert 'on line 3.' in exc.value.message
    assert 'at line: 3' in exc.value.log_message
    assert 'is not a valid configuration key' not in exc.value.message
    assert expected_fragment in exc.value.message


@pytest.mark.parametrize('bad_line', [
    'max_iterations\t= many\n',
    'noise_model\t= normal, sigma = 4\n',
    'time_course\t=\n',
])
def test_parse_error_on_tab_aligned_key_gives_format_hint(bad_line):
    with pytest.raises(PybnfError) as exc:
        parse.ploop([bad_line])
    assert 'is not a valid configuration key' not in exc.value.message
    assert 'on line 1.' in exc.value.message


# =============================================================================
# #1076: DREAM proposal key parsing, normalization, and validation
# =============================================================================

@pytest.mark.parametrize('raw_proposal,expected', [
    ('DE', 'de'),
    ('Whitened', 'whitened'),
    ('KALMAN', 'kalman'),
])
def test_dream_proposal_is_case_insensitive(tmp_path, monkeypatch, raw_proposal, expected):
    monkeypatch.chdir(tmp_path)
    lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0 0, variance = 1 1\n',
        'uniform_var = g1 -10 10\n',
        'uniform_var = g2 -10 10\n',
        'output_dir = out\n',
        'job_type = dream\n',
        f'proposal = {raw_proposal}\n',
        'population_size = 4\n',
        'max_iterations = 40\n',
        'burn_in = 10\n',
        'sample_every = 1\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    assert conf.config['proposal'] == expected


def test_dream_proposal_kalman_reaches_algorithm_on_linear_gaussian_chi_sq(tmp_path, monkeypatch):
    """End-to-end check that proposal = kalman parsed from a conf reaches DreamAlgorithm
    and enables the output-augmented archive on a linear-Gaussian chi_sq problem."""
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_problem(tmp_path, with_sd=True)
    lines = [
        'edition = 2\n',
        f'model: {model_path}\n',
        f'experiment: e1, data: {exp_path}\n',
        'objective = chi_sq\n',
        'uniform_var = k1 0.1 2\n',
        'output_dir = out\n',
        'job_type = dream\n',
        'proposal = kalman\n',
        'population_size = 4\n',
        'max_iterations = 40\n',
        'burn_in = 10\n',
        'sample_every = 1\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    conf.check_fresh_run()
    alg = DreamAlgorithm(conf)
    assert alg.proposal == 'kalman'
    assert alg._archive_stores_outputs is True


def test_proposal_whitened_also_refused_on_p_dream(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0 0, variance = 1 1\n',
        'uniform_var = g1 -10 10\n',
        'uniform_var = g2 -10 10\n',
        'output_dir = out\n',
        'job_type = p_dream\n',
        'proposal = whitened\n',
        'population_size = 4\n',
        'max_iterations = 40\n',
        'burn_in = 10\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'p_dream' in exc.value.message
    assert 'proposal' in exc.value.message


# =============================================================================
# #1077: HMC max_iterations omission, refusal, PEtab import, and interactions
# =============================================================================

def test_hmc_without_max_iterations_constructs_sampler_with_num_samples_budget(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    lines = [
        'edition = 2\n',
        'objective = banana, a = 1, b = 8\n',
        'job_type = hmc\n',
        'uniform_var = x1 -12 12\n',
        'uniform_var = x2 -12 12\n',
        'population_size = 2\n',
        'num_warmup = 25\n',
        'num_samples = 37\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    conf.check_fresh_run()
    alg = HMCSampler(conf)
    assert alg.max_iterations == 37
    assert alg.diagnostics_every >= 10


def test_hmc_archived_conf_with_max_iterations_still_loads_and_passes_resumed_check(
    tmp_path, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    lines = [
        'edition = 2\n',
        'objective = banana, a = 1, b = 8\n',
        'job_type = hmc\n',
        'uniform_var = x1 -12 12\n',
        'uniform_var = x2 -12 12\n',
        'population_size = 2\n',
        'max_iterations = 500\n',
        'num_warmup = 25\n',
        'num_samples = 37\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    # Archived / resumed check must not reject legacy HMC confs carrying max_iterations.
    conf.check_sampler_run_settings(resumed=True, max_iterations=500)
    with pytest.raises(PybnfError, match='max_iterations'):
        conf.check_fresh_run()


def test_petab_write_conf_omits_max_iterations_only_for_hmc(tmp_path):
    settings = {'population_size': 4, 'max_iterations': 100, 'verbosity': 0}
    for jt, expect_max_iter in [('hmc', False), ('de', True), ('dream', True)]:
        conf_path = tmp_path / f'{jt}.conf'
        _write_conf(
            conf_path,
            model_filenames=['m.xml'],
            job_type=jt,
            objective_directives=['objective = chi_sq'],
            free_param_lines=['uniform_var = k 0.1 10'],
            conditions={},
            experiments=[],
            measurement_models={},
            method='ode',
            method_overrides={},
            settings=settings,
            multi=False,
        )
        text = conf_path.read_text()
        assert ('max_iterations' in text) is expect_max_iter


@pytest.mark.petab
def test_shipped_notebook_03_posterior_exploration_hmc_conf_passes_fresh_run(tmp_path, monkeypatch):
    # The notebook's conf sets output_inference_data = 1, which a fresh run refuses where the
    # file cannot be written (#1130), so the check passes only with the arviz extra installed.
    for module in ('arviz', 'h5netcdf', 'h5py'):
        pytest.importorskip(module)
    monkeypatch.chdir(tmp_path)
    nb_path = Path(__file__).resolve().parent.parent / 'examples' / 'notebooks' / '03_posterior_exploration.ipynb'
    nb_data = json.loads(nb_path.read_text())
    hmc_cells = [
        ''.join(cell['source'])
        for cell in nb_data['cells']
        if cell.get('cell_type') == 'code' and 'job_type' in ''.join(cell['source']) and 'hmc' in ''.join(cell['source'])
    ]
    assert hmc_cells, 'Expected an HMC code cell in 03_posterior_exploration.ipynb'
    exp_file = tmp_path / 'viral.exp'
    exp_file.write_text('# time\tVobs\n0\t100\n1\t50\n')
    # Extract the f-string conf template from the shipped notebook cell and fill placeholders.
    cell_src = hmc_cells[0]
    start = cell_src.index("'''") + 3
    end = cell_src.index("'''", start)
    conf_text = cell_src[start:end].replace('{sigma}', '5.0').replace('{exp_file}', str(exp_file))
    conf = config.Configuration(parse.ploop(conf_text.splitlines(keepends=True)))
    conf.check_fresh_run()


def test_hmc_with_refine_is_refused_at_fresh_run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    lines = [
        'edition = 2\n',
        'objective = banana, a = 1, b = 8\n',
        'job_type = hmc\n',
        'uniform_var = x1 -12 12\n',
        'uniform_var = x2 -12 12\n',
        'population_size = 2\n',
        'num_warmup = 10\n',
        'num_samples = 10\n',
        'refine = 1\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(lines))
    with pytest.raises(PybnfError, match='refine'):
        conf.check_fresh_run()


# =============================================================================
# #1045: missing petab extra names the caller's feature
# =============================================================================

def _block_petab_math(monkeypatch):
    real_import = builtins.__import__

    def fake_import(name, globals=None, locals=None, fromlist=(), level=0):
        if name == 'petab.v2.math' or name.startswith('petab.v2'):
            raise ImportError('simulated missing petab')
        return real_import(name, globals, locals, fromlist, level)

    monkeypatch.setattr(builtins, '__import__', fake_import)


def test_missing_petab_for_formula_free_symbols_names_noise_formula(monkeypatch):
    _block_petab_math(monkeypatch)
    with pytest.raises(PybnfError) as exc:
        petab_formula.formula_free_symbols('s0 + s1')
    assert 'noiseFormula' in exc.value.message
    assert 'observableFormula' not in exc.value.message


def test_missing_petab_for_prediction_formula_does_not_say_observable_formula(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model_path, exp_path = _write_decay_problem(tmp_path)
    lines = [
        'edition = 2\n',
        f'model: {model_path}\n',
        f'experiment: e1, data: {exp_path}\n',
        'noise_model = normal, sigma = prediction_formula s0 + s1*A\n',
        'uniform_var = k1 0.1 2\n',
        'uniform_var = s0 0.01 5\n',
        'uniform_var = s1 0.01 1\n',
        'job_type = de\n',
        'population_size = 4\n',
        'max_iterations = 2\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    _block_petab_math(monkeypatch)
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(lines))
    assert 'pybnf[petab]' in exc.value.message
    assert 'observableFormula' not in exc.value.message


def test_missing_petab_for_formula_sigma_callable_does_not_say_observable_formula(monkeypatch):
    _block_petab_math(monkeypatch)
    fs = FormulaSigma('s0 + s1')
    fs.names = ['s0', 's1']
    with pytest.raises(PybnfError) as exc:
        fs._callable()
    assert 'pybnf[petab]' in exc.value.message
    assert 'observableFormula' not in exc.value.message


# =============================================================================
# #1041: non-interactive stdin prompts
# =============================================================================

def test_none_stdin_refuses_continue_and_overwrite_prompts_cleanly(tmp_path, monkeypatch):
    out = tmp_path / 'run_out'
    (out / 'Results').mkdir(parents=True)
    (out / 'alg_backup.bp').write_bytes(b'backup')
    monkeypatch.setattr(sys, 'stdin', None)

    cfg = type('Config', (), {'config': {'output_dir': str(out), 'fit_type': 'de', 'simulation_dir': ''}})()
    args = type('Args', (), {'resume': None, 'overwrite': False, 'conf_file': str(tmp_path / 'x.conf')})()

    with pytest.raises(PybnfError) as exc1:
        _resolve_continue_file(cfg, args)
    assert str(out) in exc1.value.message
    assert '-r' in exc1.value.message and '-o' in exc1.value.message

    with pytest.raises(PybnfError) as exc2:
        _prepare_run_directories(cfg, args)
    assert str(out) in exc2.value.message
    assert '-o' in exc2.value.message


def test_tty_eof_on_continue_prompt_raises_pybnf_error(tmp_path, monkeypatch):
    out = tmp_path / 'run_out'
    out.mkdir()
    (out / 'alg_backup.bp').write_bytes(b'backup')
    monkeypatch.setattr(sys, 'stdin', type('_Tty', (), {'isatty': staticmethod(lambda: True)})())
    monkeypatch.setattr(builtins, 'input', lambda _prompt: (_ for _ in ()).throw(EOFError()))
    cfg = type('Config', (), {'config': {'output_dir': str(out), 'fit_type': 'de'}})()
    args = type('Args', (), {'resume': None, 'overwrite': False})()
    with pytest.raises(PybnfError) as exc:
        _resolve_continue_file(cfg, args)
    assert str(out) in exc.value.message
    assert '-r' in exc.value.message and '-o' in exc.value.message


def test_closed_stdin_raises_pybnf_error_not_value_error(tmp_path, monkeypatch):
    out = tmp_path / 'run_out'
    (out / 'Results').mkdir(parents=True)
    closed = io.StringIO('')
    closed.close()
    monkeypatch.setattr(sys, 'stdin', closed)
    cfg = type('Config', (), {'config': {'output_dir': str(out), 'simulation_dir': ''}})()
    args = type('Args', (), {'overwrite': False, 'conf_file': str(tmp_path / 'x.conf')})()
    with pytest.raises(PybnfError) as exc:
        _prepare_run_directories(cfg, args)
    assert str(out) in exc.value.message
    assert '-o' in exc.value.message


# =============================================================================
# #1073: notebook helper run_fit refine & bootstrap
# =============================================================================

@pytest.mark.bngsim_sbml
def test_notebook_run_fit_gradient_refine_recovers_analytic_ode_rate(tmp_path):
    """Independent analytic oracle: A(t) = 10 * exp(-0.5 * t) -> TRF refine recovers k1 = 0.5."""
    nb = _import_notebook_helper()
    model_path, exp_path = _write_decay_problem(tmp_path, k_true=0.5)
    conf_text = f"""\
edition = 2
sbml_backend = bngsim
model: {model_path}
experiment: e1, data: {exp_path}
objective = sos
uniform_var = k1 0.1 2.0
random_seed = 42
job_type = de
population_size = 4
max_iterations = 4
refine = 1
refine_method = trf
"""
    alg = nb.run_fit(conf_text, tmp_path / 'out_trf')
    fit = nb.best_fit(alg)
    assert fit['k1'] == pytest.approx(0.5, abs=1e-3)
    assert (Path(alg.res_dir) / 'sorted_params_refine_final.txt').exists()


def test_notebook_run_fit_restores_exp_data_weights_and_sim_dir_after_bootstrap(tmp_path):
    nb = _import_notebook_helper()
    model_path, exp_path = _write_decay_problem(tmp_path, k_true=0.5)
    conf_text = f"""\
edition = 2
model: {model_path}
experiment: e1, data: {exp_path}
objective = sos
uniform_var = k1 0.1 2.0
random_seed = 42
job_type = de
population_size = 6
max_iterations = 5
bootstrap = 2
"""
    out = tmp_path / 'out_boot'
    alg = nb.run_fit(conf_text, out)
    assert alg.bootstrap_number is None
    assert Path(alg.sim_dir) == out / 'Simulations'
    for exps in alg.exp_data.values():
        for data in exps.values():
            # Non-time data column weights must be restored to unit weights (all 1s).
            assert np.all(data.weights[:, 1:] == 1.0)
