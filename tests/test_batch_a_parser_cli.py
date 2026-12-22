"""Regression and refusal tests for Batch A PR 1 (parser, CLI & notebook helper).

Covers:
* #1033 & #1055 -- 1-based line numbers on config parse errors and accurate format hints
  (never "is not a valid configuration key") for every known configuration key.
* #1076 -- ``proposal`` accepted by the conf parser for ``job_type = dream``, validated at
  load, and refused on other job types.
* #1077 -- ``job_type = hmc`` no longer requires ``max_iterations`` (docs example loads as
  written) and refuses ``max_iterations`` when a fresh run starts.
* #1045 -- missing ``petab`` extra for ``objective = expression`` names ``objective = expression``
  rather than ``observableFormula``.
* #1041 -- non-interactive stdin refuses continue/overwrite prompts with a clear ``PybnfError``
  instead of crashing with ``EOFError``.
* #1073 -- ``examples/notebooks/pybnf_notebook.run_fit`` executes ``refine`` and ``bootstrap``
  phases and does not log a ``scheduler_info`` traceback.
"""

import builtins
import logging
import sys
from pathlib import Path

import pytest

from pybnf import config, parse
from pybnf.algorithms.samplers.dream import DreamAlgorithm
from pybnf.petab import formula as petab_formula
from pybnf.printing import PybnfError
from pybnf.pybnf import _prepare_run_directories, _resolve_continue_file


# =============================================================================
# #1033 & #1055: 1-based line numbers & format hints for every known key
# =============================================================================

def test_parse_error_reports_one_based_line_number_for_bad_value():
    lines = [
        'edition = 2\n',
        'model = nope.bngl : nope.exp\n',
        'job_type = fit\n',
        'output_dir = out\n',
        'max_iterations = many\n',
    ]
    with pytest.raises(PybnfError) as exc:
        parse.ploop(lines)
    assert 'on line 5.' in exc.value.message
    assert 'at line: 5' in exc.value.log_message


def test_parse_error_reports_one_based_line_number_for_unknown_key():
    lines = [
        '# comment on line 1\n',
        '\n',
        'edition = 2\n',
        'output_dir = out\n',
        'job_type = de\n',
        'job_typ = de\n',
    ]
    with pytest.raises(PybnfError) as exc:
        parse.ploop(lines)
    assert 'on line 6.' in exc.value.message
    assert 'job_typ is not a valid configuration key.' in exc.value.message


def test_int_key_given_float_reports_one_based_line_number():
    lines = [
        'edition = 2\n',
        'output_dir = out\n',
        'max_iterations = 2.5\n',
    ]
    with pytest.raises(PybnfError) as exc:
        parse.ploop(lines)
    assert 'on line 3.' in exc.value.message
    assert 'at line: 3' in exc.value.log_message


def test_malformed_noise_model_names_format_and_line_number():
    lines = [
        'edition = 2\n',
        'output_dir = out\n',
        '   noise_model = normal, sigma = 4\n',
    ]
    with pytest.raises(PybnfError) as exc:
        parse.ploop(lines)
    assert 'on line 3.' in exc.value.message
    assert 'is not a valid configuration key' not in exc.value.message
    assert 'fix_at' in exc.value.message


def test_every_known_config_key_with_malformed_value_gets_format_hint():
    """No real key accepted by parse.py may fall through to 'is not a valid configuration key'."""
    all_keys = sorted(
        set(parse.numkeys_int)
        | set(parse.numkeys_float)
        | set(parse.multnumkeys)
        | set(parse.multstrkeys)
        | set(parse.strkeylist)
        | set(parse.b_var_def_keys)
        | set(parse.var_def_keys)
        | set(parse.var_def_keys_1or2nums)
        | set(parse.dictkeys)
        | {
            'model', 'noise_model', 'objective', 'mode', 'expression', 'callable',
            'data', 'generate_network', 'mutant', 'condition', 'experiment',
            'observable', 'parameter', 'start_point', 'lwf_parameter_jitter',
            'sbml_atol', 'normalization',
        }
    )
    colon_keys = {'mode', 'condition', 'experiment', 'observable', 'parameter'}
    for key in all_keys:
        # Empty RHS after '=' or ':' is syntactically invalid for every grammar rule.
        bad_line = f'{key}:\n' if key in colon_keys else f'{key} =\n'
        with pytest.raises(PybnfError) as exc:
            parse.ploop([bad_line])
        assert 'is not a valid configuration key' not in exc.value.message, (
            f"Known key {key!r} fell through to invalid-key message: {exc.value.message}"
        )
        assert 'on line 1.' in exc.value.message


# =============================================================================
# #1076: dream proposal key in conf parser & config validation
# =============================================================================

@pytest.mark.parametrize('proposal', ['de', 'whitened', 'kalman'])
def test_dream_proposal_parses_and_reaches_operator(tmp_path, monkeypatch, proposal):
    monkeypatch.chdir(tmp_path)
    conf_lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0 0, variance = 1 1\n',
        'uniform_var = g1 -10 10\n',
        'uniform_var = g2 -10 10\n',
        'output_dir = out\n',
        'job_type = dream\n',
        f'proposal = {proposal}\n',
        'population_size = 4\n',
        'max_iterations = 40\n',
        'burn_in = 10\n',
        'sample_every = 1\n',
        'verbosity = 0\n',
    ]
    conf = config.Configuration(parse.ploop(conf_lines))
    assert conf.config['proposal'] == proposal
    if proposal != 'kalman':
        alg = DreamAlgorithm(conf)
        assert alg.proposal == proposal


def test_dream_proposal_invalid_value_refused_at_load(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    conf_lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0 0, variance = 1 1\n',
        'uniform_var = g1 -10 10\n',
        'uniform_var = g2 -10 10\n',
        'output_dir = out\n',
        'job_type = dream\n',
        'proposal = bogus\n',
        'population_size = 4\n',
        'max_iterations = 40\n',
        'burn_in = 10\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(conf_lines))
    assert 'proposal' in exc.value.message
    assert 'kalman' in exc.value.message


@pytest.mark.parametrize('job_type', ['de', 'mh', 'am', 'pt', 'p_dream', 'hmc'])
def test_proposal_refused_on_non_dream_job_types(tmp_path, monkeypatch, job_type):
    monkeypatch.chdir(tmp_path)
    extra = ['beta_range = 0.5 1\n'] if job_type == 'pt' else []
    max_iter = [] if job_type == 'hmc' else ['max_iterations = 40\n']
    conf_lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0 0, variance = 1 1\n',
        'uniform_var = g1 -10 10\n',
        'uniform_var = g2 -10 10\n',
        'output_dir = out\n',
        f'job_type = {job_type}\n',
        'proposal = kalman\n',
        'population_size = 4\n',
        'verbosity = 0\n',
    ] + max_iter + extra
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(conf_lines))
    assert 'proposal' in exc.value.message
    assert job_type in exc.value.message


# =============================================================================
# #1077: hmc does not require max_iterations and refuses it when set
# =============================================================================

def test_hmc_docs_example_loads_without_max_iterations(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    docs_snippet = """\
edition     = 2
objective   = banana, a = 1, b = 8
job_type    = hmc
uniform_var = x1 -12 12
uniform_var = x2 -12 12
population_size = 4
num_warmup   = 1000
num_samples  = 2000
target_accept = 0.95
"""
    conf = config.Configuration(parse.ploop(docs_snippet.splitlines(keepends=True)))
    conf.check_fresh_run()
    assert conf.config['fit_type'] == 'hmc'
    assert conf.config['num_warmup'] == 1000
    assert conf.config['num_samples'] == 2000


def test_hmc_refuses_max_iterations_on_fresh_run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    lines = [
        'edition = 2\n',
        'objective = banana, a = 1, b = 8\n',
        'job_type = hmc\n',
        'uniform_var = x1 -12 12\n',
        'uniform_var = x2 -12 12\n',
        'population_size = 4\n',
        'max_iterations = 500\n',
        'num_warmup = 100\n',
        'num_samples = 200\n',
    ]
    # Read-back load still succeeds (for archived confs), fresh run refuses it.
    conf = config.Configuration(parse.ploop(lines))
    with pytest.raises(PybnfError) as exc:
        conf.check_fresh_run()
    assert 'max_iterations' in exc.value.message
    assert 'num_warmup' in exc.value.message
    assert 'num_samples' in exc.value.message


# =============================================================================
# #1045: missing petab extra names the caller's feature
# =============================================================================

def test_missing_petab_for_objective_expression_names_feature(tmp_path, monkeypatch):
    real_import = builtins.__import__

    def fake_import(name, globals=None, locals=None, fromlist=(), level=0):
        if name == 'petab.v2.math' or name.startswith('petab.v2'):
            raise ImportError('simulated missing petab')
        return real_import(name, globals, locals, fromlist, level)

    monkeypatch.setattr(builtins, '__import__', fake_import)
    with pytest.raises(PybnfError) as exc:
        petab_formula.compile_objective_expression('x1^2', ['x1'])
    assert 'objective = expression' in exc.value.message
    assert 'observableFormula' not in exc.value.message
    assert 'pybnf[petab]' in exc.value.message

    # Sibling: observableFormula still names observableFormula.
    with pytest.raises(PybnfError) as exc2:
        petab_formula.compile_petab_formula('2*A', ['A'])
    assert 'observableFormula' in exc2.value.message


# =============================================================================
# #1041: non-interactive stdin refuses prompts cleanly instead of EOFError
# =============================================================================

def test_non_tty_continue_prompt_raises_pybnf_error(tmp_path, monkeypatch):
    out = tmp_path / 'run_out'
    out.mkdir()
    (out / 'alg_backup.bp').write_bytes(b'backup')
    monkeypatch.setattr(sys, 'stdin', type('_NonTty', (), {'isatty': staticmethod(lambda: False)})())
    cfg = type('Config', (), {'config': {'output_dir': str(out), 'fit_type': 'de'}})()
    args = type('Args', (), {'resume': None, 'overwrite': False})()
    with pytest.raises(PybnfError) as exc:
        _resolve_continue_file(cfg, args)
    assert str(out) in exc.value.message
    assert '-r' in exc.value.message
    assert '-o' in exc.value.message


def test_non_tty_overwrite_prompt_raises_pybnf_error(tmp_path, monkeypatch):
    out = tmp_path / 'run_out'
    (out / 'Results').mkdir(parents=True)
    monkeypatch.setattr(sys, 'stdin', type('_NonTty', (), {'isatty': staticmethod(lambda: False)})())
    cfg = type('Config', (), {'config': {'output_dir': str(out), 'simulation_dir': ''}})()
    args = type('Args', (), {'overwrite': False, 'conf_file': str(tmp_path / 'x.conf')})()
    with pytest.raises(PybnfError) as exc:
        _prepare_run_directories(cfg, args)
    assert str(out) in exc.value.message
    assert '-o' in exc.value.message


def test_tty_eof_on_overwrite_prompt_raises_pybnf_error(tmp_path, monkeypatch):
    out = tmp_path / 'run_out'
    (out / 'Results').mkdir(parents=True)
    monkeypatch.setattr(sys, 'stdin', type('_Tty', (), {'isatty': staticmethod(lambda: True)})())
    monkeypatch.setattr(builtins, 'input', lambda _prompt: (_ for _ in ()).throw(EOFError()))
    cfg = type('Config', (), {'config': {'output_dir': str(out), 'simulation_dir': ''}})()
    args = type('Args', (), {'overwrite': False, 'conf_file': str(tmp_path / 'x.conf')})()
    with pytest.raises(PybnfError) as exc:
        _prepare_run_directories(cfg, args)
    assert str(out) in exc.value.message
    assert '-o' in exc.value.message


# =============================================================================
# #1073: notebook helper run_fit executes refine and bootstrap cleanly
# =============================================================================

def _import_notebook_helper():
    nb_dir = str(Path(__file__).resolve().parent.parent / 'examples' / 'notebooks')
    if nb_dir not in sys.path:
        sys.path.insert(0, nb_dir)
    import pybnf_notebook
    return pybnf_notebook


def test_notebook_run_fit_runs_refine_and_silences_scheduler_info_error(tmp_path, caplog):
    nb = _import_notebook_helper()
    conf = """\
edition = 2
objective = gaussian, mean = 1 -2, variance = 1 1
uniform_var = g1 -10 10
uniform_var = g2 -10 10
random_seed = 7
job_type = de
population_size = 8
max_iterations = 10
refine = 1
simplex_max_iterations = 20
"""
    with caplog.at_level(logging.ERROR):
        alg = nb.run_fit(conf, tmp_path / 'out_refine')
    res_dir = Path(alg.res_dir)
    assert (res_dir / 'sorted_params_refine_final.txt').exists()
    assert not any('scheduler_info' in rec.getMessage() or (rec.exc_text and 'scheduler_info' in rec.exc_text)
                   for rec in caplog.records)


def test_notebook_run_fit_runs_bootstrap(tmp_path):
    nb = _import_notebook_helper()
    # A fit to data: an analytical objective has no data for a replicate to resample (#1015).
    (tmp_path / 'decay.bngl').write_text("""\
begin model
begin parameters
  k1 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 k1
end reaction rules
end model
""")
    (tmp_path / 'decay.exp').write_text('# time\tAtot\n0\t100\n1\t61\n2\t37\n3\t22\n')
    conf = f"""\
edition = 2
model: {tmp_path / 'decay.bngl'}
experiment: e1, data: {tmp_path / 'decay.exp'}
objective = sos
uniform_var = k1 0.1 2
random_seed = 1
job_type = de
population_size = 6
max_iterations = 5
bootstrap = 2
"""
    alg = nb.run_fit(conf, tmp_path / 'out_boot')
    boot_file = Path(alg.res_dir) / 'bootstrapped_parameter_sets.txt'
    assert boot_file.exists()
    rows = [ln for ln in boot_file.read_text().splitlines() if ln.strip() and not ln.startswith('#')]
    assert len(rows) == 2
