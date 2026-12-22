"""Tests for Batch A PR 4 option refusals: #1072, #1059, #1015, #822, #820, #825, #818, #958."""

import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pybnf.algorithms.optimizers.gntr import GNTRAlgorithm
from pybnf.algorithms.optimizers.gradient_base import _unsupported_scored_output
from pybnf.config import Configuration
from pybnf.data import Data
from pybnf.measurement.time_error import (
    FixedTimeError,
    TruncatedNormalTimeError,
    build_time_error_objective,
)
from pybnf.objective import ChiSquareObjective
from pybnf.parse import load_config
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError


_DECAY_BNGL = """\
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""

_DECAY_BNGL_LEGACY = """\
begin model
begin parameters
  k__FREE 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  A() -> 0 k__FREE
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>2,n_steps=>4,suffix=>"meas"})
end actions
"""

_DECAY_EXP = "# time\tObs_A\tObs_A_SD\n0\t100\t1\n1\t60.65\t1\n2\t36.79\t1\n"


def _write_decay_files(tmp_path, *, legacy=False, exp_text=_DECAY_EXP, bngl_name='decay.bngl',
                       exp_name='meas.exp'):
    (tmp_path / bngl_name).write_text(_DECAY_BNGL_LEGACY if legacy else _DECAY_BNGL)
    (tmp_path / exp_name).write_text(exp_text)
    return tmp_path / bngl_name, tmp_path / exp_name


def _load_conf(tmp_path, lines, monkeypatch=None):
    if monkeypatch is not None:
        monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
    conf_path = tmp_path / 'job.conf'
    conf_path.write_text('\n'.join(lines) + '\n')
    prev = os.getcwd()
    os.chdir(tmp_path)
    try:
        return load_config(str(conf_path))
    finally:
        os.chdir(prev)


# =============================================================================
# #1072: min_objective is refused for every Bayesian sampler
# =============================================================================

_SAMPLER_CASES = [
    ('mh', ['population_size = 3', 'step_size = 0.5']),
    ('pt', ['population_size = 4', 'beta_range = 0.25 1', 'exchange_every = 2']),
    ('dream', ['population_size = 4']),
    ('p_dream', ['population_size = 4']),
    ('am', ['population_size = 3', 'adaptive = 5']),
    ('hmc', ['population_size = 2', 'num_samples = 10', 'num_warmup = 5']),
]


class TestMinObjectiveSamplerRefusal:
    @pytest.mark.parametrize('job_type, extra', _SAMPLER_CASES, ids=[c[0] for c in _SAMPLER_CASES])
    def test_min_objective_refused_for_every_sampler(self, tmp_path, job_type, extra):
        lines = [
            'edition = 2',
            'objective = gaussian, mean = 0 0, variance = 1 1',
            'uniform_var = g1 -10 10',
            'uniform_var = g2 -10 10',
            f'job_type = {job_type}',
            'max_iterations = 50',
            'burn_in = 5',
            'sample_every = 1',
            'min_objective = 0.002',
            f'output_dir = {tmp_path / "out"}',
            *extra,
        ]
        conf = _load_conf(tmp_path, lines)
        with pytest.raises(PybnfError) as exc_info:
            conf.check_fresh_run()
        assert 'min_objective' in exc_info.value.message
        assert job_type in exc_info.value.message
        assert 'optimizer' in exc_info.value.message.lower()

    def test_explicit_minus_inf_min_objective_also_refused_on_sampler(self, tmp_path):
        lines = [
            'edition = 2',
            'objective = gaussian, mean = 0 0, variance = 1 1',
            'uniform_var = g1 -10 10',
            'uniform_var = g2 -10 10',
            'job_type = dream',
            'population_size = 4',
            'max_iterations = 50',
            'burn_in = 5',
            'sample_every = 1',
            'min_objective = -inf',
            f'output_dir = {tmp_path / "out"}',
        ]
        conf = _load_conf(tmp_path, lines)
        with pytest.raises(PybnfError, match='min_objective'):
            conf.check_sampler_run_settings()

    def test_resumed_sampler_with_pickled_min_objective_refused(self, tmp_path):
        lines = [
            'edition = 2',
            'objective = gaussian, mean = 0 0, variance = 1 1',
            'uniform_var = g1 -10 10',
            'uniform_var = g2 -10 10',
            'job_type = dream',
            'population_size = 4',
            'max_iterations = 50',
            'burn_in = 5',
            'sample_every = 1',
            f'output_dir = {tmp_path / "out"}',
        ]
        conf = _load_conf(tmp_path, lines)
        # Simulate a legacy pickled Configuration that lacked _user_min_objective.
        del conf._user_min_objective
        conf.config['min_objective'] = 0.5
        with pytest.raises(PybnfError) as exc_info:
            conf.check_sampler_run_settings(resumed=True, max_iterations=100)
        assert 'resumed' in exc_info.value.message.lower()
        assert 'min_objective' in exc_info.value.message

    def test_sampler_without_min_objective_and_optimizer_with_min_objective_pass(self, tmp_path):
        base = [
            'edition = 2',
            'objective = gaussian, mean = 0 0, variance = 1 1',
            'uniform_var = g1 -10 10',
            'uniform_var = g2 -10 10',
            'population_size = 4',
            'max_iterations = 50',
            'burn_in = 5',
            'sample_every = 1',
            f'output_dir = {tmp_path / "out"}',
        ]
        _load_conf(tmp_path, base + ['job_type = dream']).check_fresh_run()
        _load_conf(tmp_path, base + ['job_type = de', 'min_objective = 0.01']).check_fresh_run()

    def test_docs_note_min_objective_applies_only_to_optimizers(self):
        rst = (Path(__file__).resolve().parents[1] / 'docs' / 'config_keys.rst').read_text()
        idx = rst.index('**min_objective**')
        section = rst[idx:idx + 600]
        assert 'optimizer' in section.lower()
        assert 'sampler' in section.lower()


# =============================================================================
# #1059: from-seed continuation parameter_scan / bifurcate refused before search
# =============================================================================

def _stub_net_model(actions, *, name='m', suffixes=(('parameter_scan', 'tc'),),
                    emit_suffixes=None, mutants=()):
    return SimpleNamespace(
        name=name,
        actions=list(actions),
        suffixes=list(suffixes),
        emit_suffixes=emit_suffixes,
        mutants=list(mutants),
        get_suffixes=lambda: [s[1] for s in suffixes],
        enable_output_sensitivities=lambda *a, **k: None,
    )


class TestContinuationScanPreflightRefusal:
    def test_from_seed_continuation_scan_refused(self):
        model = _stub_net_model([
            'generate_network({overwrite=>1})',
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})',
        ])
        res = _unsupported_scored_output(model, {'m': {'tc': object()}})
        assert res is not None
        assert res[0] == 'tc'
        assert 'reset_conc=>0' in res[1]

    def test_from_seed_bifurcate_refused(self):
        model = _stub_net_model([
            'generate_network({overwrite=>1})',
            'bifurcate({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,suffix=>"tc"})',
        ])
        res = _unsupported_scored_output(model, {'m': {'tc': object()}})
        assert res is not None
        assert res[0] == 'tc'
        assert 'bifurcate' in res[1]

    def test_reset_to_seed_before_continuation_scan_is_refused(self):
        model = _stub_net_model([
            'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})',
            'resetConcentrations()',
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})',
        ])
        res = _unsupported_scored_output(model, {'m': {'tc': object()}})
        assert res is not None and res[0] == 'tc'

    def test_labelled_reset_to_fresh_snapshot_before_continuation_scan_is_refused(self):
        model = _stub_net_model([
            'saveConcentrations("fresh")',
            'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})',
            'resetConcentrations("fresh")',
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})',
        ])
        res = _unsupported_scored_output(model, {'m': {'tc': object()}})
        assert res is not None and res[0] == 'tc'

    def test_carried_state_continuation_scan_is_allowed(self):
        model = _stub_net_model([
            'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})',
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})',
        ])
        assert _unsupported_scored_output(model, {'m': {'tc': object()}}) is None

    def test_carried_snapshot_restored_before_continuation_scan_is_allowed(self):
        model = _stub_net_model([
            'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})',
            'saveConcentrations()',
            'resetConcentrations()',
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})',
        ])
        assert _unsupported_scored_output(model, {'m': {'tc': object()}}) is None

    def test_labelled_carried_snapshot_before_bifurcate_is_allowed(self):
        model = _stub_net_model([
            'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})',
            'saveConcentrations("c1")',
            'resetConcentrations()',
            'resetConcentrations("c1")',
            'bifurcate({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,suffix=>"tc"})',
        ])
        assert _unsupported_scored_output(model, {'m': {'tc': object()}}) is None

    def test_reset_conc_1_and_unscored_continuation_scan_are_allowed(self):
        m_reset = _stub_net_model([
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>1,suffix=>"tc"})',
        ])
        assert _unsupported_scored_output(m_reset, {'m': {'tc': object()}}) is None

        m_unscored = _stub_net_model([
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"other"})',
        ])
        assert _unsupported_scored_output(m_unscored, {'m': {'tc': object()}}) is None

    def test_check_models_raises_for_refine_method(self):
        model = _stub_net_model([
            'parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,'
            'n_scan_pts=>4,t_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})',
        ])
        cfg = SimpleNamespace(
            config={'fit_type': 'de', 'refine': 1, 'refine_method': 'gntr'},
            exp_data={'m': {'tc': object()}},
            constraints=[],
        )
        with pytest.raises(PybnfError, match='reset_conc=>0'):
            GNTRAlgorithm.check_models([model], cfg)


# =============================================================================
# #1015: bootstrap refused for objective = expression and objective = callable
# =============================================================================

def _dummy_callable(params, data=None):
    return float((params['x'] - 1.0) ** 2)


class TestBootstrapExpressionCallableRefusal:
    @pytest.mark.petab
    def test_bootstrap_refused_for_data_bound_expression(self, tmp_path):
        (tmp_path / 'line.exp').write_text('# time\tx\ty\n0\t0.0\t1.0\n1\t1.0\t3.0\n')
        lines = [
            'edition = 2',
            'objective = expression',
            'data = line.exp',
            'expression = 0.5*((y - (m*x + c))/0.5)^2',
            'uniform_var = m -10 10',
            'uniform_var = c -10 10',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            'bootstrap = 4',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='bootstrap.*expression|expression.*bootstrap'):
            _load_conf(tmp_path, lines)

    @pytest.mark.petab
    def test_bootstrap_refused_for_data_free_expression(self, tmp_path):
        lines = [
            'edition = 2',
            'objective = expression',
            'expression = (x - 1)^2',
            'uniform_var = x -5 5',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            'bootstrap = 2',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='expression'):
            _load_conf(tmp_path, lines)
        # Control: bootstrap = 0 loads cleanly.
        lines[-2] = 'bootstrap = 0'
        cfg = _load_conf(tmp_path, lines)
        assert cfg.config['bootstrap'] == 0

    def test_bootstrap_refused_for_callable(self, tmp_path):
        mod_file = tmp_path / 'user_obj.py'
        mod_file.write_text('def score(params, data=None):\n    return (params["x"] - 1.0) ** 2\n')
        lines = [
            'edition = 2',
            'objective = callable',
            f'callable = {mod_file}:score',
            'uniform_var = x -5 5',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            'bootstrap = 3',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='callable'):
            _load_conf(tmp_path, lines)
        # Control: bootstrap = 0 loads cleanly.
        lines[-2] = 'bootstrap = 0'
        cfg = _load_conf(tmp_path, lines)
        assert cfg.config['bootstrap'] == 0


# =============================================================================
# #822: bootstrap refused for column-joint objectives (kl, wasserstein)
# =============================================================================

class TestBootstrapColumnJointRefusal:
    @pytest.mark.parametrize('profile', ['kl', 'wasserstein'])
    def test_edition2_profile_objective_refuses_bootstrap(self, tmp_path, monkeypatch, profile):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            f'profile_objective = {profile}',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            'bootstrap = 3',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='column-joint|bootstrap'):
            _load_conf(tmp_path, lines, monkeypatch)
        # Control: without bootstrap it loads.
        lines[-2] = 'bootstrap = 0'
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        assert cfg.config['bootstrap'] == 0

    def test_edition1_kl_refuses_bootstrap(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, legacy=True)
        lines = [
            'model = decay.bngl : meas.exp',
            'objfunc = kl',
            'fit_type = de',
            'uniform_var = k__FREE 0.05 3.0',
            'population_size = 6',
            'max_iterations = 5',
            'bootstrap = 3',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='column-joint|bootstrap'):
            _load_conf(tmp_path, lines, monkeypatch)

    def test_per_point_objective_allows_bootstrap(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'objective = sos',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            'bootstrap = 3',
            f'output_dir = {tmp_path / "out"}',
        ]
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        assert cfg.config['bootstrap'] == 3


# =============================================================================
# #820: time_error refuses cumulative and scale normalization
# =============================================================================

class TestTimeErrorCumulativeAndScaleRefusal:
    def test_time_error_with_cumulative_refused_at_load(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = gaussian, sigma = fix_at 0.5, time_error = truncated_normal, sigma_t = fix_at 0.5',
            'noise_model Obs_A = gaussian, sigma = fix_at 0.5, cumulative',
            'experiment: meas, data: meas.exp, t_end: 2, n_steps: 20',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='cumulative.*time_error|time_error.*cumulative'):
            _load_conf(tmp_path, lines, monkeypatch)

    @pytest.mark.parametrize('norm_line', [
        'normalization Obs_A = scale',
        'normalization = scale',
    ])
    def test_time_error_with_scale_refused_at_load(self, tmp_path, monkeypatch, norm_line):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = gaussian, sigma = fix_at 0.5, time_error = truncated_normal, sigma_t = fix_at 0.5',
            norm_line,
            'experiment: meas, data: meas.exp, t_end: 2, n_steps: 20',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='scale.*time_error|time_error.*scale'):
            _load_conf(tmp_path, lines, monkeypatch)

    def test_build_time_error_objective_refuses_preattached_cumulative_or_scale(self):
        base_cum = ChiSquareObjective()
        base_cum._cumulative_cols = frozenset({'Obs_A'})
        with pytest.raises(PybnfError, match='cumulative'):
            build_time_error_objective(base_cum, TruncatedNormalTimeError(), FixedTimeError(0.2))

        base_scale = ChiSquareObjective()
        base_scale._analytic_scale = {'meas': frozenset({'Obs_A'})}
        with pytest.raises(PybnfError, match='scale'):
            build_time_error_objective(base_scale, TruncatedNormalTimeError(), FixedTimeError(0.2))


# =============================================================================
# #825: per-observable noise_model refused on non-likelihood objectives
# =============================================================================

class TestPerObservableNoiseNonLikelihoodRefusal:
    @pytest.mark.parametrize('objfunc', ['sos', 'sod', 'norm_sos', 'ave_norm_sos', 'kl', 'direct_pass'])
    def test_legacy_non_likelihood_objfuncs_refuse_per_observable_noise(
            self, tmp_path, monkeypatch, objfunc):
        _write_decay_files(tmp_path, legacy=True)
        lines = [
            'model = decay.bngl : meas.exp',
            f'objfunc = {objfunc}',
            'noise_model Obs_A = laplace, scale = fix_at 0.5',
            'fit_type = de',
            'uniform_var = k__FREE 0.05 3.0',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='Obs_A'):
            _load_conf(tmp_path, lines, monkeypatch)

    def test_edition2_score_refuses_per_observable_noise(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'objective = score',
            'noise_model Obs_A = laplace, scale = fix_at 0.5',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='Obs_A'):
            _load_conf(tmp_path, lines, monkeypatch)

    @pytest.mark.petab
    def test_edition2_expression_refuses_per_observable_noise(self, tmp_path):
        lines = [
            'edition = 2',
            'objective = expression',
            'expression = (k - 1)^2',
            'noise_model Obs_A = laplace, scale = fix_at 0.5',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='Obs_A'):
            _load_conf(tmp_path, lines)

    def test_edition2_sos_still_accepts_and_honours_per_observable_noise_oracle(
            self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'objective = sos',
            'noise_model Obs_A = laplace, scale = fix_at 2.0',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        sim = Data()
        sim.data = sim._read_file_lines(
            ['# time Obs_A\n', '0 100\n', '1 50\n', '2 30\n'], r'\s+')
        exp = cfg.exp_data['decay']['meas']
        got = cfg.obj.evaluate(sim, exp)
        # Independent Laplace NLL oracle (fixed scale omits constant log(2*b) term): sum(|s - y| / b)
        b = 2.0
        residuals = np.abs(np.array([100.0, 50.0, 30.0]) - np.array([100.0, 60.65, 36.79]))
        expected = float(np.sum(residuals / b))
        assert got == pytest.approx(expected, rel=1e-12)


# =============================================================================
# #818: unmatched per-observable noise_model / cumulative names refused at load
# =============================================================================

class TestUnmatchedPerObservableNameRefusal:
    @pytest.mark.parametrize('bad_name', ['ObsA', 'obs_A', 'Obs_A_SD', 'time'])
    def test_unmatched_noise_model_name_refused_at_load(self, tmp_path, monkeypatch, bad_name):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'objective = chi_sq',
            f'noise_model {bad_name} = laplace, scale = fix_at 1.0',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines, monkeypatch)
        assert bad_name in exc_info.value.message
        assert 'Obs_A' in exc_info.value.message

    def test_unmatched_cumulative_name_refused_at_load(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'objective = chi_sq',
            'noise_model obs_A = normal, sigma = fix_at 3, cumulative',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines, monkeypatch)
        assert 'obs_A' in exc_info.value.message
        assert 'Obs_A' in exc_info.value.message

    def test_legacy_unmatched_noise_model_name_refused_at_load(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, legacy=True)
        lines = [
            'model = decay.bngl : meas.exp',
            'objfunc = chi_sq',
            'noise_model ObsA = laplace, scale = fix_at 1.0',
            'fit_type = de',
            'uniform_var = k__FREE 0.05 3.0',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError, match='ObsA'):
            _load_conf(tmp_path, lines, monkeypatch)

    def test_observable_column_rename_matches_post_rename_noise_model(self, tmp_path, monkeypatch):
        exp_text = '# time\tRawCol\tRawCol_SD\n0\t100\t1\n1\t60.65\t1\n2\t36.79\t1\n'
        _write_decay_files(tmp_path, exp_text=exp_text)
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'objective = chi_sq',
            'observable: Obs_A, column: RawCol',
            'noise_model Obs_A = laplace, scale = fix_at 1.0',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        assert 'Obs_A' in cfg.obj.overrides

    def test_petab_export_refuses_unmatched_noise_model_name(self, tmp_path):
        _write_decay_files(tmp_path)
        conf_path = tmp_path / 'job.conf'
        conf_path.write_text('\n'.join([
            'edition = 2',
            'model: decay.bngl',
            'objective = chi_sq',
            'noise_model ObsA = laplace, scale = fix_at 1.0',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
        ]) + '\n')
        with pytest.raises(PybnfError) as exc_info:
            export_job(conf_path, tmp_path / 'petab_out')
        assert 'ObsA' in exc_info.value.message
        assert 'Obs_A' in exc_info.value.message


# =============================================================================
# #958: bidirectional cross-check of measurement_params at load and export
# =============================================================================

def _write_mp(tmp_path, rows, name='mp.tsv'):
    p = tmp_path / name
    p.write_text('column\ttime\tplaceholder\ttoken\n' + '\n'.join(rows) + '\n')
    return p


class TestMeasurementParamsCrossCheck:
    @pytest.mark.parametrize('noise_line', [
        'noise_model = normal, sigma = column_mean',
        'objective = ave_norm_sos',
        'noise_model = normal, sigma = fix_at 1',
    ])
    def test_unused_noise_placeholder_in_measurement_params_refused_at_load(
            self, tmp_path, monkeypatch, noise_line):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t30\n')
        _write_mp(tmp_path, [
            'Obs_A\t0\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t1\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t2\tnoiseParameter1_obs_Obs_A\t1000',
        ])
        lines = [
            'edition = 2',
            'model: decay.bngl',
            noise_line,
            'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines, monkeypatch)
        msg = exc_info.value.message
        assert 'meas' in msg and 'Obs_A' in msg and 'noiseParameter1_obs_Obs_A' in msg

    def test_unused_observable_placeholder_in_measurement_params_refused_at_load(
            self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t36.79\n')
        _write_mp(tmp_path, [
            'Obs_A\t0\tobservableParameter1_obs_Obs_A\t1',
            'Obs_A\t1\tobservableParameter1_obs_Obs_A\t2',
            'Obs_A\t2\tobservableParameter1_obs_Obs_A\t2',
        ])
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = fix_at 1',
            'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines, monkeypatch)
        msg = exc_info.value.message
        assert 'meas' in msg and 'Obs_A' in msg and 'observableParameter1_obs_Obs_A' in msg

    def test_unscored_column_in_measurement_params_refused_at_load(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t36.79\n')
        _write_mp(tmp_path, [
            'GhostCol\t0\tnoiseParameter1_GhostCol\t1',
            'GhostCol\t1\tnoiseParameter1_GhostCol\t1',
            'GhostCol\t2\tnoiseParameter1_GhostCol\t1',
        ])
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = fix_at 1',
            'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines, monkeypatch)
        msg = exc_info.value.message
        assert 'meas' in msg and 'GhostCol' in msg and 'noiseParameter1_GhostCol' in msg

    @pytest.mark.petab
    def test_unbound_noise_placeholder_refused_at_load(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t36.79\n')
        _write_mp(tmp_path, [
            'Obs_A\t0\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t1\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t2\tnoiseParameter1_obs_Obs_A\t1',
        ])
        # Missing measurement_params entirely:
        lines_no_mp = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = formula noiseParameter1_Obs_A',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines_no_mp, monkeypatch)
        msg = exc_info.value.message
        assert 'meas' in msg and 'Obs_A' in msg and 'noiseParameter1_Obs_A' in msg

        # Mismatched placeholder name in mp.tsv:
        lines_mismatch = list(lines_no_mp)
        lines_mismatch[3] = 'experiment: meas, data: meas.exp, measurement_params: mp.tsv'
        with pytest.raises(PybnfError) as exc_info2:
            _load_conf(tmp_path, lines_mismatch, monkeypatch)
        assert 'meas' in exc_info2.value.message and 'Obs_A' in exc_info2.value.message

    @pytest.mark.petab
    def test_unbound_measurement_model_placeholder_refused_at_load(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t36.79\n')
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = fix_at 1',
            'observable: Obs_A, formula: observableParameter1_Obs_A * Obs_A',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        with pytest.raises(PybnfError) as exc_info:
            _load_conf(tmp_path, lines, monkeypatch)
        msg = exc_info.value.message
        assert 'meas' in msg and 'Obs_A' in msg and 'observableParameter1_Obs_A' in msg

    def test_petab_export_refuses_unused_and_unbound_measurement_params(self, tmp_path):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t30\n')
        _write_mp(tmp_path, [
            'Obs_A\t0\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t1\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t2\tnoiseParameter1_obs_Obs_A\t1000',
        ])
        # Forward: sigma = column_mean ignores mp.tsv
        conf_fwd = tmp_path / 'fwd.conf'
        conf_fwd.write_text('\n'.join([
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = column_mean',
            'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
        ]) + '\n')
        with pytest.raises(PybnfError) as exc_fwd:
            export_job(conf_fwd, tmp_path / 'pet_fwd')
        assert 'meas' in exc_fwd.value.message
        assert 'Obs_A' in exc_fwd.value.message
        assert 'noiseParameter1_obs_Obs_A' in exc_fwd.value.message

        # Reverse: sigma = formula noiseParameter1_Obs_A without measurement_params
        conf_rev = tmp_path / 'rev.conf'
        conf_rev.write_text('\n'.join([
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = formula noiseParameter1_Obs_A',
            'experiment: meas, data: meas.exp',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
        ]) + '\n')
        with pytest.raises(PybnfError) as exc_rev:
            export_job(conf_rev, tmp_path / 'pet_rev')
        assert 'meas' in exc_rev.value.message
        assert 'Obs_A' in exc_rev.value.message
        assert 'noiseParameter1_Obs_A' in exc_rev.value.message

    @pytest.mark.petab
    def test_matched_measurement_params_loads_scores_oracle_and_exports(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60.65\n2\t30\n')
        _write_mp(tmp_path, [
            'Obs_A\t0\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t1\tnoiseParameter1_obs_Obs_A\t1',
            'Obs_A\t2\tnoiseParameter1_obs_Obs_A\t1000',
        ])
        lines = [
            'edition = 2',
            'model: decay.bngl',
            'noise_model = normal, sigma = formula noiseParameter1_obs_Obs_A',
            'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
            'uniform_var = k 0.05 3.0',
            'job_type = de',
            'population_size = 6',
            'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}',
        ]
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        sim = Data()
        sim.data = sim._read_file_lines(
            ['# time Obs_A\n', '0 100\n', '1 60.65\n', '2 36.79\n'], r'\s+')
        exp = cfg.exp_data['decay']['meas']
        got = cfg.obj.evaluate(sim, exp)
        # Independent Gaussian NLL oracle (up to 0.5*log(2*pi) constant) with per-row sigmas [1, 1, 1000]:
        s = np.array([100.0, 60.65, 36.79])
        y = np.array([100.0, 60.65, 30.0])
        sig = np.array([1.0, 1.0, 1000.0])
        expected = float(np.sum(0.5 * ((s - y) / sig) ** 2 + np.log(sig)))
        assert got == pytest.approx(expected, rel=1e-12)
        export_job(tmp_path / 'job.conf', tmp_path / 'pet_ok')
