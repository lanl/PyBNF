"""Tests for Batch A PR 4 option refusals: #1072, #1059, #1015, #822, #820, #825, #818, #958."""

import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import trapezoid
from scipy.stats import norm, truncnorm

from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.algorithms.optimizers.gntr import GNTRAlgorithm
from pybnf.algorithms.optimizers.gradient_base import _unsupported_scored_output
from pybnf.algorithms.samplers.adaptive_mcmc import Adaptive_MCMC
from pybnf.config import Configuration
from pybnf.data import Data, sd_companions
from pybnf.measurement.time_error import (
    FixedTimeError,
    TruncatedNormalTimeError,
    build_time_error_objective,
)
from pybnf.objective import ChiSquareObjective
from pybnf.parse import load_config
from pybnf.petab.export import export_job
from pybnf.petab.import_ import import_job
from pybnf.printing import PybnfError
from pybnf.pset import PSet

from .test_batch_a_option_refusals_review import (
    _DATA, _HALF_DECAY, _TIMES, _lint_errors, _load_text, _score, _write_petab)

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

_TWO_OBSERVABLES = _DECAY_BNGL.replace(
    '  Molecules Obs_A A()\n', '  Molecules Obs_A A()\n  Molecules Obs_B A()\n')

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


_SCAN = ('parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,n_scan_pts=>4,'
         't_end=>12,n_steps=>1,%ssuffix=>"tc"})')
_CONTINUED = _SCAN % 'reset_conc=>0,'
_EQUILIBRATE = 'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})'
_STOCHASTIC = 'simulate({method=>"ssa",t_end=>5,n_steps=>5,seed=>1,suffix=>"eq"})'
_SEED_LABEL, _TO_SEED_LABEL = 'saveConcentrations("f")', 'resetConcentrations("f")'

#: name -> (the actions, whether the backend refuses to run them on the gradient path)
_ACTION_LISTS = {
    'continued': ([_CONTINUED], True),
    'reset_each_point': ([_SCAN % ''], False),
    'arithmetic_flag': ([_SCAN % 'reset_conc=>1-1,'], True),
    'carried': ([_EQUILIBRATE, _CONTINUED], False),
    'carried_then_reset': ([_EQUILIBRATE, 'resetConcentrations()', _CONTINUED], True),
    'carried_and_saved': ([_EQUILIBRATE, 'saveConcentrations()', 'resetConcentrations()',
                           _CONTINUED], False),
    'seed_saved': (['saveConcentrations()', _EQUILIBRATE, 'resetConcentrations()', _CONTINUED],
                   True),
    'carried_label': ([_EQUILIBRATE, 'saveConcentrations("c")', 'resetConcentrations()',
                       'resetConcentrations("c")', _CONTINUED], False),
    'seed_label': (['saveConcentrations("f")', _EQUILIBRATE, 'resetConcentrations("f")',
                    _CONTINUED], True),
    'after_set_concentration': (['setConcentration("A()","2")', _CONTINUED], True),
    'after_reset_parameters': ([_EQUILIBRATE, 'resetParameters()', _CONTINUED], False),
    'two_line_action': ([_CONTINUED.replace('par_max', '\\\n    par_max')], True),
    # An advanced state that has no forward sensitivities: after a stochastic run, and after a
    # labelled snapshot of the seed is restored over a run.
    'stochastic': ([_STOCHASTIC, _SCAN % ''], True),
    'stochastic_continued': ([_STOCHASTIC, _CONTINUED], True),
    'stochastic_then_reset': ([_STOCHASTIC, 'resetConcentrations()', _SCAN % ''], False),
    'stochastic_then_ode': ([_STOCHASTIC, _EQUILIBRATE.replace('"eq"', '"eq2"'),
                             'resetConcentrations()', _SCAN % ''], True),
    'seed_label_scan': ([_SEED_LABEL, _EQUILIBRATE, _TO_SEED_LABEL, _SCAN % ''], True),
    'seed_label_then_reset': ([_SEED_LABEL, _EQUILIBRATE, _TO_SEED_LABEL, 'resetConcentrations()',
                               _SCAN % ''], False),
    'seed_label_saved': ([_SEED_LABEL, _EQUILIBRATE, _TO_SEED_LABEL, 'saveConcentrations()',
                          'resetConcentrations()', _SCAN % ''], True),
    'seed_label_without_a_run': ([_SEED_LABEL, _TO_SEED_LABEL, _SCAN % ''], False),
    'seed_label_over_a_restored_run': (
        [_SEED_LABEL, _EQUILIBRATE, 'saveConcentrations("c")', 'resetConcentrations()',
         'resetConcentrations("c")', _TO_SEED_LABEL, _SCAN % ''], True),
}
#: The same, where the only output any consumer reads is the scan's, so the first run is skipped.
_PRUNED = {'stochastic': False, 'carried': True}


@pytest.mark.bngsim
@pytest.mark.skipif(not BNGSIM_HAS_OUTPUT_SENS, reason='needs bngsim output sensitivities')
@pytest.mark.parametrize('case, pruned', [*((case, False) for case in sorted(_ACTION_LISTS)),
                                          *((case, True) for case in sorted(_PRUNED))])
def test_the_check_before_the_search_agrees_with_what_the_backend_runs(tmp_path, case, pruned):
    """#1059: the oracle is the backend, which decides as it runs the actions of a real model."""
    from . import recovery_harness as H
    H.require_bng2pl()
    actions, expected = _ACTION_LISTS[case]
    if pruned:
        expected = _PRUNED[case]
    (tmp_path / 'ab.bngl').write_text(
        _DECAY_BNGL.replace('  k 0.5\n', '  k 0.5\n  A0 100\n').replace('A() 100', 'A() A0')
        + 'begin actions\n  generate_network({overwrite=>1})\n'
        + ''.join(f'  {action}\n' for action in actions) + 'end actions\n')
    (tmp_path / 'tc.exp').write_text(
        '# A0\tObs_A\n' + ''.join(f'{a}\t{a * np.exp(-6.0)}\n' for a in (1, 2, 3, 4)))
    conf = _load_conf(tmp_path, [
        'edition = 2', 'bngl_backend = bngsim', 'model = ab.bngl : tc.exp', 'job_type = de',
        'objective = sos', 'uniform_var = k 0.05 3', 'population_size = 4', 'max_iterations = 2',
        'random_seed = 2', f'output_dir = {tmp_path / "out"}'])
    built = H.build(conf, 'de').model_list[0]
    if pruned:
        built.emit_suffixes = {'tc'}
    refused = _unsupported_scored_output(built, conf.exp_data, conf.constraints) is not None

    model = built.copy_with_param_set(PSet([conf.variables[0].set_value(0.5)]))
    model._scored_suffixes = {'tc'}
    model.enable_output_sensitivities(params=['k'])
    try:
        model.execute(str(tmp_path), 'run', 60)
        backend_refused = False
    except PybnfError as error:
        assert any(reason in error.message for reason in (
            'a scored continuation parameter_scan', 'no carried forward-sensitivity matrix',
            'requested on a carried-over species state')), error.message
        backend_refused = True
    assert refused == backend_refused == expected


def test_a_run_that_cannot_continue_is_named_when_its_output_is_not_scored():
    model = _stub_net_model([_STOCHASTIC, _EQUILIBRATE.replace('"eq"', '"eq2"'), _SCAN % ''])
    output, what = _unsupported_scored_output(model, {'m': {'tc': object()}})
    assert output == 'tc' and "suffix 'eq2'" in what and 'no forward sensitivities' in what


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

_PROP = 'Obs_A < 50 at time=2 weight 1\n'


class TestBootstrapWithNothingToResample:
    """The siblings of #1015 and #822: every other fit whose score reads no resampled point."""

    BASE = ['job_type = de', 'population_size = 6', 'max_iterations = 5']
    CASES = {
        'score': ['edition = 2', 'model: decay.bngl', 'objective = score',
                  'experiment: meas, data: meas.exp', 'uniform_var = k 0.05 3.0', *BASE],
        'analytical_target': ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
                              'uniform_var = g1 -5 5', 'uniform_var = g2 -5 5', *BASE],
        'constraints_only': ['edition = 2', 'model: decay.bngl', 'objective = sos',
                             'experiment: meas, data: meas.prop, t_end: 2, n_steps: 4',
                             'uniform_var = k 0.05 3.0', *BASE],
        'legacy_direct_pass': ['model = decay.bngl : meas.exp', 'objfunc = direct_pass',
                               'uniform_var = k__FREE 0.05 3.0', 'fit_type = de', *BASE[1:]],
        'legacy_constraints_only': ['model = decay.bngl : meas.prop', 'objfunc = sos',
                                    'uniform_var = k__FREE 0.05 3.0', 'fit_type = de', *BASE[1:]],
    }

    @pytest.mark.parametrize('case', sorted(CASES))
    def test_refused_at_load_and_loads_without_bootstrap(self, tmp_path, monkeypatch, case):
        _write_decay_files(tmp_path, legacy=case.startswith('legacy'))
        (tmp_path / 'meas.prop').write_text(_PROP)
        lines = self.CASES[case] + [f'output_dir = {tmp_path / "out"}']
        with pytest.raises(PybnfError, match='bootstrap = 2 is not supported .*same data'):
            _load_conf(tmp_path, lines + ['bootstrap = 2'], monkeypatch)
        assert _load_conf(tmp_path, lines, monkeypatch).config['bootstrap'] == 0

    def test_data_beside_constraints_still_bootstraps(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        (tmp_path / 'meas.prop').write_text(_PROP)
        cfg = _load_conf(tmp_path, [
            'edition = 2', 'model: decay.bngl', 'objective = sos', 'uniform_var = k 0.05 3.0',
            'experiment: meas, data: meas.exp, meas.prop', 'bootstrap = 2', *self.BASE,
            f'output_dir = {tmp_path / "out"}'], monkeypatch)
        assert cfg.config['bootstrap'] == 2 and len(cfg.constraints) == 1

    def test_a_sampler_is_refused_when_it_starts_so_a_finished_run_still_loads(self, tmp_path):
        """``inference_data.from_pybnf`` reads a finished sampler run by loading its .conf."""
        cfg = _load_conf(tmp_path, [
            'edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
            'uniform_var = g1 -5 5', 'uniform_var = g2 -5 5', 'job_type = dream',
            'population_size = 4', 'max_iterations = 50', 'burn_in = 5', 'sample_every = 1',
            'bootstrap = 2', f'output_dir = {tmp_path / "out"}'])
        with pytest.raises(PybnfError, match='bootstrap'):
            cfg.check_fresh_run()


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

    def test_zero_sigma_t_is_the_ordinary_likelihood_and_still_scales(self, tmp_path, monkeypatch):
        """``sigma_t = fix_at 0`` keeps the ordinary per-point objective, which profiles the scale
        over the data points. The expected score is computed here with numpy."""
        _write_decay_files(tmp_path)
        cfg = _load_conf(tmp_path, [
            'edition = 2', 'model: decay.bngl',
            'noise_model = gaussian, sigma = fix_at 0.5, time_error = truncated_normal, '
            'sigma_t = fix_at 0',
            'normalization Obs_A = scale',
            'experiment: meas, data: meas.exp, t_end: 2, n_steps: 2', 'uniform_var = k 0.05 3.0',
            'job_type = de', 'population_size = 6', 'max_iterations = 5',
            f'output_dir = {tmp_path / "out"}'], monkeypatch)
        s, y = np.array([10.0, 30.0, 45.0]), np.array([100.0, 60.65, 36.79])
        sim = Data()
        sim.data = sim._read_file_lines(
            ['# time Obs_A\n'] + [f'{t} {v}\n' for t, v in enumerate(s)], r'\s+')
        predicted = s * np.sum(s * y) / np.sum(s * s)
        got = cfg.obj.evaluate_multiple({'decay': {'meas': sim}}, cfg.exp_data, [])
        assert got == pytest.approx(np.sum((predicted - y) ** 2) / (2 * 0.5 ** 2), rel=1e-10)

    @pytest.mark.parametrize('sigma_t', ['0', '0.2'])
    @pytest.mark.parametrize('setting', [
        'normalization = zero', 'normalization Obs_A = zero', 'normalization meas.Obs_A = zero',
        'normalization = floor 0.03, zero', 'normalization = peak', 'normalization = unit',
        'normalization = floor 0.03', 'normalization Obs_A = peak'])
    def test_a_normalization_by_the_whole_grid_is_refused(self, tmp_path, monkeypatch, setting,
                                                          sigma_t):
        """The simulation was normalized with the maximum, or the mean and standard deviation, of
        the dense grid, and the data with those of the measured points."""
        _write_decay_files(tmp_path)
        lines = self._time_error_lines(
            'gaussian, sigma = fix_at 1', setting,
            'experiment: meas, data: meas.exp, t_end: 4, n_steps: 400')
        lines[2] = lines[2].replace('fix_at 0.2', f'fix_at {sigma_t}')
        with pytest.raises(PybnfError, match='normalization = .*time_error') as refusal:
            _load_conf(tmp_path, lines, monkeypatch)
        named = {name for name in ('init', 'peak', 'unit', 'floor', 'zero') if name in setting}
        assert f"normalization = {' and '.join(sorted(named))} is set for Obs_A" in str(refusal.value)
        lines[2] = 'noise_model = gaussian, sigma = fix_at 1'
        _load_conf(tmp_path, lines, monkeypatch)                    # without a time_error

    def test_init_normalization_is_kept(self, tmp_path, monkeypatch):
        _write_decay_files(tmp_path)
        cfg = _load_conf(tmp_path, self._time_error_lines(
            'gaussian, sigma = fix_at 1', 'normalization = init',
            'experiment: meas, data: meas.exp, t_end: 4, n_steps: 400'), monkeypatch)
        assert cfg.config['normalization']['meas'] == [(('init', 'start'), ['Obs_A'])]
        sim = Data()
        sim.data = sim._read_file_lines(['# time Obs_A\n', '0 50\n', '0.01 40\n'], r'\s+')
        sim.normalize(cfg.config['normalization']['meas'])
        assert list(sim['Obs_A']) == [1, 0.8]

    @staticmethod
    def _time_error_lines(noise, *lines):
        return ['edition = 2', 'model: decay.bngl',
                f'noise_model = {noise}, time_error = truncated_normal, sigma_t = fix_at 0.2',
                *lines, 'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
                'max_iterations = 5']

    @pytest.mark.petab
    @pytest.mark.parametrize('noise, extra', [
        ('gaussian, sigma = column_mean', []),
        ('gaussian, sigma = relative 0.1', []),
        ('gaussian, sigma = formula 2*s1', ['uniform_var = s1 0.1 3']),
        ('gaussian, sigma = prediction_formula 1 + 0.1*Obs_A', []),
        ('neg_bin, dispersion = fix_at 5, location = mean', []),
        ('gaussian, sigma = fix_at 2', ['noise_model Obs_A = gaussian, sigma = column_mean']),
    ])
    def test_a_noise_model_that_time_error_cannot_integrate_is_refused(
            self, tmp_path, monkeypatch, noise, extra):
        """Each of these loaded, and then failed at every evaluation of the fit."""
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t61\n2\t37\n')
        lines = self._time_error_lines(
            noise, *extra, 'experiment: meas, data: meas.exp, t_end: 4, n_steps: 400')
        with pytest.raises(PybnfError, match="time_error.*'Obs_A'"):
            _load_conf(tmp_path, lines, monkeypatch)
        lines[2] = f'noise_model = {noise}'         # the same fit without time_error
        _load_conf(tmp_path, lines, monkeypatch)

    def test_only_the_noise_of_a_measured_column_is_judged(self, tmp_path, monkeypatch):
        """Every column has a noise model of its own, so the whole-fit one is never used. The
        expected score is a numpy quadrature of the marginal likelihood."""
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t100\n1\t60\n2\t37\n')
        cfg = _load_conf(tmp_path, self._time_error_lines(
            'gaussian, sigma = column_mean', 'noise_model Obs_A = gaussian, sigma = fix_at 2',
            'experiment: meas, data: meas.exp, t_end: 4, n_steps: 400'), monkeypatch)
        t = np.linspace(0.0, 4.0, 401)
        a = 100.0 * np.exp(-0.5 * t)
        sim = Data()
        sim.data = sim._read_file_lines(
            ['# time Obs_A\n'] + [f'{x!r} {y!r}\n' for x, y in zip(t.tolist(), a.tolist())], r'\s+')
        expected = 0.0
        for when, y in ((0.0, 100.0), (1.0, 60.0), (2.0, 37.0)):
            clock = truncnorm.pdf(t, -when / 0.2, (4.0 - when) / 0.2, loc=when, scale=0.2)
            expected -= np.log(trapezoid(norm.pdf(y, a, 2.0) * clock, t))
        assert cfg.obj.evaluate(sim, cfg.exp_data['decay']['meas']) == pytest.approx(expected, rel=1e-9)

    @pytest.mark.petab
    def test_cumulative_with_a_per_row_formula_is_refused(self, tmp_path, monkeypatch):
        """The per-row formula took the place of the differencing. A formula that is the same for
        every row is differenced: with c = 2, the counts 10, 30, 45 predict 20, 40, 30."""
        _write_decay_files(tmp_path, exp_text='# time\tCases\n0\t21\n1\t38\n2\t33\n')
        _write_mp(tmp_path, [f'Cases\t{t}\tobservableParameter1_Cases\t2' for t in (0, 1, 2)])
        lines = ['edition = 2', 'model: decay.bngl', 'objective = sos',
                 'noise_model Cases = gaussian, sigma = fix_at 1, cumulative',
                 'observable: Cases, formula: observableParameter1_Cases * Obs_A',
                 'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
                 'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
                 'max_iterations = 5']
        with pytest.raises(PybnfError, match="Cases.*per-measurement.*'cumulative'"):
            _load_conf(tmp_path, lines, monkeypatch)
        lines[4:6] = ['observable: Cases, formula: 2 * Obs_A', 'experiment: meas, data: meas.exp']
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        sim = Data()
        sim.data = sim._read_file_lines(['# time Obs_A\n', '0 10\n', '1 30\n', '2 45\n'], r'\s+')
        got = cfg.obj.evaluate_multiple({'decay': {'meas': sim}}, cfg.exp_data, [])
        assert got == pytest.approx((1 + 4 + 9) / 2, rel=1e-12)

    def test_build_time_error_objective_refuses_preattached_cumulative_or_scale(self):
        base_cum = ChiSquareObjective()
        base_cum._cumulative_cols = frozenset({'Obs_A'})
        with pytest.raises(PybnfError, match='cumulative'):
            build_time_error_objective(base_cum, TruncatedNormalTimeError(), FixedTimeError(0.2))

        base_scale = ChiSquareObjective()
        base_scale._analytic_scale = {'meas': frozenset({'Obs_A'})}
        with pytest.raises(PybnfError, match='scale'):
            build_time_error_objective(base_scale, TruncatedNormalTimeError(), FixedTimeError(0.2))

        base_row = ChiSquareObjective()
        base_row._per_measurement_models = {'Obs_A': object()}
        with pytest.raises(PybnfError, match='Obs_A.*per-measurement'):
            build_time_error_objective(base_row, TruncatedNormalTimeError(), FixedTimeError(0.2))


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
        if bad_name != 'Obs_A_SD':      # that one is told it is the noise of Obs_A
            assert 'has no effect: remove it' in exc_info.value.message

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

    def test_a_drawn_column_without_data_keeps_its_own_noise_model(self, tmp_path, monkeypatch):
        """``output_noise_trajectory`` draws an unscored column from its own noise_model line, so
        that line is not a typo. A name that is neither scored nor drawn still is."""
        _write_decay_files(tmp_path)
        (tmp_path / 'decay.bngl').write_text(_TWO_OBSERVABLES)
        lines = ['edition = 2', 'model: decay.bngl', 'objective = chi_sq',
                 'noise_model Obs_B = neg_bin, dispersion = fix_at 5, location = mean, cumulative',
                 'experiment: meas, data: meas.exp', 'uniform_var = k 0.05 3.0', 'job_type = am',
                 'population_size = 3', 'adaptive = 5', 'max_iterations = 50', 'burn_in = 5',
                 'sample_every = 1', f'output_dir = {tmp_path / "out"}']
        cfg = _load_conf(tmp_path, lines + ['output_noise_trajectory = Obs_B'], monkeypatch)
        family, source, cumulative = Adaptive_MCMC._noise_draw_spec(
            SimpleNamespace(objective=cfg.obj), 'Obs_B')
        assert (type(family).__name__, source.const, cumulative) == ('NegBinomial', 5.0, True)
        with pytest.raises(PybnfError, match="'Obs_B'.*Obs_A"):
            _load_conf(tmp_path, lines, monkeypatch)

    @pytest.mark.petab
    def test_petab_import_of_an_observable_no_row_measures(self, tmp_path, monkeypatch):
        """PEtab allows such an observable (its own linter passes the problem). The imported
        configuration must load, and must not search a parameter with no effect."""
        from petab.v2 import Problem
        from petab.v2.lint import lint_problem
        exp = '# time\tObs_A\tObs_B\n0\t100\t100\n1\t60.65\t60\n2\t36.79\t37\n'
        for name, sigma, extra in (('fixed', 'fix_at 2', []),
                                   ('fitted', 'fit sB', ['uniform_var = sB 0.1 10'])):
            work = tmp_path / name
            work.mkdir()
            _write_decay_files(work, exp_text=exp)
            (work / 'decay.bngl').write_text(_TWO_OBSERVABLES)
            (work / 'job.conf').write_text('\n'.join([
                'edition = 2', 'model: decay.bngl', 'objective = sos',
                'noise_model Obs_A = gaussian, sigma = fix_at 1',
                f'noise_model Obs_B = gaussian, sigma = {sigma}',
                'experiment: meas, data: meas.exp', 'uniform_var = k 0.05 3.0', *extra,
                'job_type = de', 'population_size = 6', 'max_iterations = 5']) + '\n')
            export_job(work / 'job.conf', work / 'pet')
            table, = (work / 'pet').glob('measurement*.tsv')
            table.write_text(''.join(line for line in table.read_text().splitlines(True)
                                     if 'Obs_B' not in line))
            yaml, = (work / 'pet').glob('*.yaml')
            assert list(lint_problem(Problem.from_yaml(yaml))) == []
            if name == 'fitted':
                with pytest.raises(PybnfError, match="estimates sB.*'Obs_B'"):
                    import_job(yaml, work / 'back')
                continue
            import_job(yaml, work / 'back')
            text = (work / 'back' / 'imported.conf').read_text()
            assert 'noise_model Obs_A' in text and 'noise_model Obs_B' not in text
            cfg = _load_conf(work / 'back', text.splitlines(), monkeypatch)
            assert set(cfg.obj.overrides) == {'Obs_A'}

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
        assert 'has no effect: remove it' in exc_info.value.message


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

    @staticmethod
    def _two_experiments(tmp_path, table_columns):
        """``first`` measures both observables and ``second`` only Obs_A. Both name one sidecar."""
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\tObs_B\n0\t100\t99\n1\t61\t60\n2\t37\t38\n')
        (tmp_path / 'decay.bngl').write_text(_TWO_OBSERVABLES)
        (tmp_path / 'second.exp').write_text('# time\tObs_A\n0\t98\n1\t62\n2\t37\n')
        _write_mp(tmp_path, [f'{col}\t{t}\tnoiseParameter1_{col}\t{sigma}'
                             for col in table_columns for t, sigma in ((0, 2), (1, 5), (2, 4))])
        return ['edition = 2', 'model: decay.bngl', 'noise_model = normal, sigma = fix_at 1',
                'noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B',
                'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
                'experiment: second, data: second.exp, measurement_params: mp.tsv',
                'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
                'max_iterations = 5']

    @pytest.mark.petab
    def test_experiments_may_share_a_file(self, tmp_path, monkeypatch):
        """``second`` has no reading of Obs_B, but the values are read: ``meas`` scores it."""
        lines = self._two_experiments(tmp_path, ['Obs_B'])
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        sim = Data()
        sim.data = sim._read_file_lines(
            ['# time Obs_A Obs_B\n', '0 100 100\n', '1 60 60\n', '2 37 36\n'], r'\s+')
        got = cfg.obj.evaluate_multiple(
            {'decay': {'meas': sim, 'second': sim}}, cfg.exp_data, [])
        expected = (0 + 1 + 0 + 4 + 4 + 0) / 2                      # Obs_A, sigma 1
        expected += 0.5 * ((1 / 2) ** 2 + 0 + (2 / 4) ** 2) + np.log(2 * 5 * 4)     # Obs_B
        assert got == pytest.approx(expected, rel=1e-12)

        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        table, = (tmp_path / 'pet').glob('measurement*.tsv')
        header, *rows = [line.split('\t') for line in table.read_text().splitlines()]
        sigma = header.index('noiseParameters')
        assert sorted((row[0], row[sigma]) for row in rows) == [
            *[('obs_Obs_A', '')] * 6, *(('obs_Obs_B', sigma) for sigma in '245')]

    @pytest.mark.petab
    def test_a_column_that_no_experiment_measures_is_refused(self, tmp_path, monkeypatch):
        lines = self._two_experiments(tmp_path, ['Obs_B', 'Obs_b'])
        with pytest.raises(PybnfError, match="'Obs_b'.*no experiment that names this file has data.*Obs_A, Obs_B"):
            _load_conf(tmp_path, lines, monkeypatch)
        with pytest.raises(PybnfError, match="'Obs_b'.*no experiment that names this file has data.*Obs_A, Obs_B"):
            export_job(tmp_path / 'job.conf', tmp_path / 'pet')

    @pytest.mark.petab
    def test_a_value_that_only_an_experiment_with_another_file_could_read_is_refused(
            self, tmp_path, monkeypatch):
        """``second`` does not measure Obs_B, and ``meas`` reads the values of Obs_B from a file of
        its own, so those in the file of ``second`` have no effect."""
        lines = self._two_experiments(tmp_path, ['Obs_B'])
        (tmp_path / 'own.tsv').write_text((tmp_path / 'mp.tsv').read_text())
        for named, refused in (('own.tsv', True), (tmp_path / 'mp.tsv', False)):
            lines[4] = f'experiment: meas, data: meas.exp, measurement_params: {named}'
            if refused:
                match = "'second'.*'Obs_B'.*no experiment that names this file"
                with pytest.raises(PybnfError, match=match):
                    _load_conf(tmp_path, lines, monkeypatch)
                with pytest.raises(PybnfError, match=match):
                    export_job(tmp_path / 'job.conf', tmp_path / 'pet')
            else:                       # the same file, by its absolute path
                _load_conf(tmp_path, lines, monkeypatch)
                export_job(tmp_path / 'job.conf', tmp_path / 'pet')

    def test_a_file_for_an_experiment_without_data_is_refused(self, tmp_path, monkeypatch):
        """Nothing read the file, not even to see whether it exists."""
        _write_decay_files(tmp_path)
        (tmp_path / 'limit.con').write_text('Obs_A < 50 at time=2 weight 1\n')
        lines = ['edition = 2', 'model: decay.bngl', 'objective = sos',
                 'experiment: meas, data: limit.con, t_end: 3, n_steps: 3',
                 'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
                 'max_iterations = 5']
        _load_conf(tmp_path, lines, monkeypatch)
        lines[3] += ', measurement_params: mp.tsv'
        with pytest.raises(PybnfError, match="'meas' has a measurement_params file but no .exp"):
            _load_conf(tmp_path, lines, monkeypatch)

    @pytest.mark.petab
    def test_export_of_a_dose_response_with_values_is_refused(self, tmp_path, monkeypatch):
        """The fit reads the values. The export left the noiseParameters column empty."""
        _write_decay_files(tmp_path, exp_text='# A0\tObs_A\n1\t2\n2\t3\n4\t5\n')
        _write_mp(tmp_path, [f'Obs_A\t{dose}\tnoiseParameter1_Obs_A\t{sigma}'
                             for dose, sigma in ((1, 2), (2, 5), (4, 4))])
        cfg = _load_conf(tmp_path, [
            'edition = 2', 'model: decay.bngl',
            'noise_model = normal, sigma = formula noiseParameter1_Obs_A',
            'experiment: meas, data: meas.exp, type: parameter_scan, t_end: 1, '
            'measurement_params: mp.tsv', 'uniform_var = k 0.05 3.0', 'job_type = de',
            'population_size = 6', 'max_iterations = 5'], monkeypatch)
        sim = Data()
        sim.data = sim._read_file_lines(['# A0 Obs_A\n', '1 1\n', '2 2\n', '4 4\n'], r'\s+')
        assert cfg.obj.evaluate(sim, cfg.exp_data['decay']['meas']) == pytest.approx(
            0.5 * (1 / 2 ** 2 + 1 / 5 ** 2 + 1 / 4 ** 2) + np.log(2 * 5 * 4), rel=1e-12)
        with pytest.raises(NotImplementedError, match="'meas' is a dose-response.*missing"):
            export_job(tmp_path / 'job.conf', tmp_path / 'pet')

    @pytest.mark.petab
    def test_export_of_an_observable_without_a_reading_needs_no_values(self, tmp_path):
        """Obs_B is all NaN in ``second``, so its rows need no sigma. One reading needs one."""
        lines = self._two_experiments(tmp_path, ['Obs_B'])
        lines[5] = 'experiment: second, data: second.exp'
        for reading, refused in (('nan', False), ('60', True)):
            (tmp_path / 'second.exp').write_text(
                f'# time\tObs_A\tObs_B\n0\t98\tnan\n1\t62\t{reading}\n2\t37\tnan\n')
            (tmp_path / 'job.conf').write_text('\n'.join(lines) + '\n')
            if refused:
                with pytest.raises(PybnfError, match="'second'.*'noiseParameter1_Obs_B'"):
                    export_job(tmp_path / 'job.conf', tmp_path / f'pet_{reading}')
            else:
                export_job(tmp_path / 'job.conf', tmp_path / f'pet_{reading}')

    @pytest.mark.petab
    def test_a_column_read_as_noise_needs_no_values(self, tmp_path, monkeypatch):
        """Obs_A_err is the noise of Obs_A. Taken for an observable, it had the whole-fit noise
        model, and the values of its own noiseParameter1_Obs_B were missing."""
        lines = self._two_experiments(tmp_path, ['Obs_B'])[:-5]
        lines[2:] = ['noise_model = normal, sigma = formula noiseParameter1_Obs_B',
                     'noise_model Obs_A = normal, sigma = read_exp_file _err',
                     'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
                     'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
                     'max_iterations = 5']
        (tmp_path / 'meas.exp').write_text(
            '# time\tObs_A\tObs_A_err\tObs_B\n0\t100\t1\t99\n1\t61\t2\t60\n2\t37\t3\t38\n')
        _load_conf(tmp_path, lines, monkeypatch)
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        found = _exported(tmp_path / 'pet')
        assert {name: [float(sigma) for _, _, sigma in rows] for name, rows in found.items()} == {
            'obs_Obs_A': [1, 2, 3], 'obs_Obs_B': [2, 5, 4]}

    @pytest.mark.petab
    @pytest.mark.parametrize('rows', ['same', 'different'])
    @pytest.mark.parametrize('kind', ['observable', 'noise'])
    def test_import_refuses_a_parameter_that_only_an_unused_placeholder_takes(
            self, tmp_path, monkeypatch, kind, rows):
        """PEtab lets an observable declare a placeholder that no formula uses, under any name. The
        import leaves its values out, and names an estimated parameter that then has no effect."""
        first = f'{kind}Parameter1_Xo'
        declared = {'observable': '', 'noise': '', kind: f'{first};spare'}
        observable = ('Xo', f"{first if kind == 'observable' else 2}*Obs_A",
                      first if kind == 'noise' else 1, 'normal', *declared.values())

        def readings(unused):
            for t in (0, 1, 2):
                values = f"{2 if rows == 'same' else 2 + t};{unused}"
                yield ('Xo', t, 100 - 30 * t,
                       *((values, '') if kind == 'observable' else ('', values)))

        k, extra = ('k', 'true', 0.05, 3, 0.5), ('extra', 'true', 1, 5, 2)
        yaml = _write_petab(tmp_path / 'fitted', [observable], [k, extra], readings('extra'))
        with pytest.raises(PybnfError, match=f'extra.*placeholder 2.*{kind}.*no formula'):
            import_job(yaml, tmp_path / 'refused')
        yaml = _write_petab(tmp_path / 'fixed', [observable], [k], readings(7))
        import_job(yaml, tmp_path / 'back')
        text = (tmp_path / 'back' / 'imported.conf').read_text()
        cfg = _load_conf(tmp_path / 'back', text.splitlines(), monkeypatch)
        assert [v.name for v in cfg.variables] == ['k']


# =============================================================================
# A column that ends in _SD is a noise column only next to the column it belongs to
# =============================================================================

class TestObservableThatEndsInSD:
    MODEL = _DECAY_BNGL.replace('Obs_A', 'Spread_SD')
    LINES = ['edition = 2', 'model: decay.bngl', 'experiment: meas, data: meas.exp',
             'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
             'max_iterations = 5']

    def _files(self, tmp_path):
        _write_decay_files(tmp_path, exp_text='# time\tSpread_SD\n0\t4\n1\t2\n2\t1\n')
        (tmp_path / 'decay.bngl').write_text(self.MODEL)

    @pytest.mark.petab
    def test_it_is_exported(self, tmp_path):
        """The exporter skipped it and then found no observable to export."""
        self._files(tmp_path)
        (tmp_path / 'job.conf').write_text('\n'.join(
            [*self.LINES, 'objective = sos', 'noise_model Spread_SD = gaussian, sigma = fix_at 3']) + '\n')
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        observables, = (tmp_path / 'pet').glob('observables*.tsv')
        header, row = [line.split('\t') for line in observables.read_text().splitlines()]
        assert (row[header.index('observableFormula')], row[header.index('noiseFormula')]) == (
            'Spread_SD', '3')
        measurements, = (tmp_path / 'pet').glob('measurements*.tsv')
        header, *rows = [line.split('\t') for line in measurements.read_text().splitlines()]
        assert [float(r[header.index('measurement')]) for r in rows] == [4, 2, 1]

    @pytest.mark.parametrize('normalization', ['normalization = init', 'normalization = init: meas.exp',
                                               'normalization = init: (meas.exp: Spread_SD)'])
    def test_it_is_normalized(self, tmp_path, monkeypatch, normalization):
        """``init`` divides a column by its first value: 10, 6, 1 becomes 1, 0.6, 0.1. Left out,
        the raw simulated values were compared with the data."""
        self._files(tmp_path)
        lines = [*self.LINES, 'objective = sos', normalization]
        if normalization != 'normalization = init':     # the per-file forms are edition 1
            lines = ['model = decay.bngl : meas.exp', 'objfunc = sos', 'fit_type = de',
                     'uniform_var = k__FREE 0.05 3.0', *lines[5:7], normalization]
            (tmp_path / 'decay.bngl').write_text(
                _DECAY_BNGL_LEGACY.replace('Obs_A', 'Spread_SD'))
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        assert cfg.config['normalization']['meas'] == [('init', ['Spread_SD'])]


class TestObservableNamedLikeTheNoiseOfAnother:
    """The data has columns Obs_A and Obs_A_SD, and the job has an output of each name. The
    objective scores both."""

    EXP = '# time\tObs_A\tObs_A_SD\n0\t4\t9\n1\t2\t6\n2\t1\t3\n'
    MODEL = _TWO_OBSERVABLES.replace('Obs_B', 'Obs_A_SD')
    FUNCTION = _DECAY_BNGL.replace(
        'end observables\n',
        'end observables\nbegin functions\n  %sObs_A_SD() = 2*Obs_A\nend functions\n')

    def _load(self, tmp_path, monkeypatch, model, *lines):
        _write_decay_files(tmp_path, exp_text=self.EXP)
        (tmp_path / 'decay.bngl').write_text(model)
        return _load_conf(tmp_path, [*TestObservableThatEndsInSD.LINES, *lines], monkeypatch)

    @pytest.mark.parametrize('model', [MODEL, FUNCTION % '', FUNCTION % 'lab: '],
                             ids=['observable', 'function', 'labelled_function'])
    def test_it_is_normalized(self, tmp_path, monkeypatch, model):
        """Its simulated values were compared with the data as they were."""
        cfg = self._load(tmp_path, monkeypatch, model, 'objective = sos', 'normalization = init')
        assert cfg.config['normalization']['meas'] == [('init', ['Obs_A', 'Obs_A_SD'])]

    @pytest.mark.parametrize('model, lines', [
        (_DECAY_BNGL, []),
        (MODEL, ['noise_model = gaussian, sigma = read_exp_file _SD'])],
        ids=['no_such_output', 'read_as_noise'])
    def test_control_a_noise_column_is_not_normalized(self, tmp_path, monkeypatch, model, lines):
        cfg = self._load(tmp_path, monkeypatch, model, *(lines or ['objective = sos']),
                         'normalization = init')
        assert cfg.config['normalization']['meas'] == [('init', ['Obs_A'])]

    @pytest.mark.parametrize('model, header, lines, points', [
        (MODEL, None, ['objective = sos'], {'Obs_A': 3, 'Obs_A_SD': 3}),
        (FUNCTION % '', None, ['objective = sos'], {'Obs_A': 3, 'Obs_A_SD': 3}),
        (_DECAY_BNGL.replace('Obs_A', 'Spread_SD'), 'Spread_SD\tother', ['objective = sos'],
         {'Spread_SD': 3, 'other': 3}),
        (_DECAY_BNGL, None, ['objective = sos'], {'Obs_A': 3}),
        (_DECAY_BNGL, 'Obs_A\tObs_A_err', ['noise_model = gaussian, sigma = read_exp_file _err'],
         {'Obs_A': 3})], ids=['observable', 'function', 'lone_name', 'noise', 'custom_noise'])
    def test_bootstrap_draws_from_the_observables(self, tmp_path, monkeypatch, model, header,
                                                  lines, points):
        """A replicate draws as many points as were measured, from those points. The data of an
        observable named Obs_A_SD were never drawn, so no replicate used them. The values of a
        noise column with another suffix were drawn, so a replicate had 0 to 6 of 3 points."""
        cfg = self._load(tmp_path, monkeypatch, model, *lines)
        if header:
            exp = self.EXP.replace('Obs_A\tObs_A_SD', header)
            (tmp_path / 'meas.exp').write_text(exp)
            cfg = _load_conf(tmp_path, [*TestObservableThatEndsInSD.LINES, *lines], monkeypatch)
        data = cfg.exp_data['decay']['meas']
        drawn = dict.fromkeys(data.cols, 0)
        for seed in range(200):
            data.gen_bootstrap_weights(np.random.default_rng(seed))
            assert data.weights.sum() == sum(points.values())
            for column, index in data.cols.items():
                drawn[column] += data.weights[:, index].sum()
        # 200 replicates draw each point 200 times on average, with a standard deviation below 15.
        assert {c for c, n in drawn.items() if n} == set(points)
        for column, n_points in points.items():
            assert drawn[column] == pytest.approx(200 * n_points, abs=100)

    @pytest.mark.bngsim
    @pytest.mark.parametrize('second', ['A_SD', 'B'])
    def test_a_species_of_an_sbml_model(self, tmp_path, monkeypatch, second):
        (tmp_path / 'two.xml').write_text(f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="two">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialAmount="4" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
      <species id="{second}" compartment="cell" initialAmount="9" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>
  </model>
</sbml>
""")
        (tmp_path / 'meas.exp').write_text(self.EXP.replace('Obs_A', 'A'))
        cfg = _load_conf(tmp_path, [
            line.replace('decay.bngl', 'two.xml') for line in TestObservableThatEndsInSD.LINES
        ] + ['objective = sos', 'normalization = init'], monkeypatch)
        assert cfg.config['normalization']['meas'] == [
            ('init', ['A', 'A_SD'] if second == 'A_SD' else ['A'])]

    def test_only_the_model_of_the_data_counts(self, tmp_path, monkeypatch):
        """In the data of the first model, which has no such output, the column is noise."""
        _write_decay_files(tmp_path, exp_text=self.EXP)
        (tmp_path / 'two.bngl').write_text(self.MODEL)
        cfg = _load_conf(tmp_path, [
            'edition = 2', 'model: decay.bngl', 'model: two.bngl', 'objective = sos',
            'normalization = init', 'experiment: one, model: decay.bngl, data: meas.exp',
            'experiment: two, model: two.bngl, data: meas.exp', 'uniform_var = k 0.05 3.0',
            'job_type = de', 'population_size = 6', 'max_iterations = 5'], monkeypatch)
        assert cfg.config['normalization'] == {
            'one': [('init', ['Obs_A'])], 'two': [('init', ['Obs_A', 'Obs_A_SD'])]}

    def _export(self, tmp_path, model, *lines):
        _write_decay_files(tmp_path, exp_text=self.EXP)
        (tmp_path / 'decay.bngl').write_text(model)
        (tmp_path / 'job.conf').write_text('\n'.join(
            [*TestObservableThatEndsInSD.LINES, 'objective = sos', *lines]) + '\n')
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        return {name: [reading for reading, _, _ in rows]
                for name, rows in _exported(tmp_path / 'pet').items()}

    @pytest.mark.petab
    @pytest.mark.parametrize('model, lines, name', [
        (MODEL, [], 'obs_Obs_A_SD'), (FUNCTION % '', [], 'func_Obs_A_SD'),
        (_DECAY_BNGL, ['observable: Obs_A_SD, formula: 3*Obs_A'], 'Obs_A_SD'),
        (_DECAY_BNGL, [], None)], ids=['observable', 'function', 'formula', 'no_such_output'])
    def test_it_is_exported(self, tmp_path, model, lines, name):
        """The exporter took it for the noise of Obs_A and left it out."""
        expected = {'obs_Obs_A': [4, 2, 1], **({name: [9, 6, 3]} if name else {})}
        assert self._export(tmp_path, model, *lines) == expected

    @pytest.mark.petab
    def test_a_labelled_function_is_not_left_out_of_an_export(self, tmp_path):
        """The PEtab reader cannot find such a function, so the export is refused (#1084)."""
        with pytest.raises(PybnfError, match="names the function 'Obs_A_SD'"):
            self._export(tmp_path, self.FUNCTION % 'lab: ')

    @pytest.mark.petab
    def test_replicates_with_different_columns_are_read_together(self, tmp_path, monkeypatch):
        """The second replicate alone has a lone Obs_A_SD. The fit stacks the two files and finds
        Obs_A beside it, so it is noise, and the export has to agree."""
        _write_decay_files(tmp_path, exp_text='# time\tObs_A\n0\t4\n1\t2\n2\t1\n')
        (tmp_path / 'second.exp').write_text('# time\tObs_A_SD\n0\t9\n1\t6\n2\t3\n')
        lines = [*TestObservableThatEndsInSD.LINES, 'objective = sos', 'normalization = init']
        lines[2] = 'experiment: meas, data: meas.exp, second.exp'
        cfg = _load_conf(tmp_path, lines, monkeypatch)
        assert cfg.config['normalization']['meas'] == [('init', ['Obs_A'])]
        (tmp_path / 'job.conf').write_text('\n'.join(lines[:-1]) + '\n')
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        assert _exported(tmp_path / 'pet') == {
            'obs_Obs_A': [(4, '', ''), (2, '', ''), (1, '', '')]}


class TestObservableNamedLikeTheNoiseOfTime:
    """``time_SD`` is an observable of the model, and ``time_SD_SD`` is its noise. The independent
    variable has no noise column."""

    LINES = [*TestObservableThatEndsInSD.LINES, 'noise_model = gaussian, sigma = read_exp_file _SD']

    def _files(self, tmp_path):
        _write_decay_files(
            tmp_path, exp_text='# time\ttime_SD\ttime_SD_SD\n0\t4\t1\n1\t2\t2\n2\t1\t3\n')
        (tmp_path / 'decay.bngl').write_text(_DECAY_BNGL.replace('Obs_A', 'time_SD'))

    @pytest.mark.parametrize('columns, companions', [
        (['time', 'A', 'A_SD'], {'A_SD'}), (['time', 'A_SD'], set()),
        (['time', 'time_SD', 'time_SD_SD'], {'time_SD_SD'})])
    def test_companions(self, columns, companions):
        assert sd_companions(columns, 'time') == companions

    def test_it_is_scored_and_normalized(self, tmp_path, monkeypatch):
        self._files(tmp_path)
        cfg = _load_conf(tmp_path, [*self.LINES, 'normalization = init'], monkeypatch)
        assert cfg.config['normalization']['meas'] == [('init', ['time_SD'])]

    @pytest.mark.petab
    def test_it_is_exported(self, tmp_path):
        self._files(tmp_path)
        (tmp_path / 'job.conf').write_text('\n'.join(self.LINES) + '\n')
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        (rows,) = _exported(tmp_path / 'pet').values()
        assert [(reading, float(sigma)) for reading, _, sigma in rows] == [(4, 1), (2, 2), (1, 3)]


def _exported(folder):
    """The (measurement, observableParameters, noiseParameters) of each exported observable."""
    header, *rows = [line.split('\t') for line in
                     (folder / 'measurements.tsv').read_text().splitlines()]
    found = {}
    for row in rows:
        cell = dict(zip(header, row))
        found.setdefault(cell['observableId'], []).append(
            (float(cell['measurement']), cell.get('observableParameters', ''),
             cell.get('noiseParameters', '')))
    return found


# =============================================================================
# PEtab gives the values of a measurement row to the placeholders in their declared order
# =============================================================================

@pytest.mark.petab
class TestPlaceholderOrder:
    """The oracle is the PEtab rule itself: the n-th value of a cell belongs to the n-th name that
    the observable declares. ``_bound`` applies it to the exported tables, and the scores of the
    imported jobs are worked out by hand."""

    #: name -> (observable formula, the number of placeholders)
    _FORMULAS = {
        'higher_number_first': ('observableParameter2_Xo*Obs_A + observableParameter1_Xo', 2),
        'lower_number_first': ('observableParameter1_Xo*Obs_A + observableParameter2_Xo', 2),
        'one_twice': ('observableParameter1_Xo*Obs_A + observableParameter1_Xo', 1),
    }

    @staticmethod
    def _bound(folder, kind):
        """The value of each declared placeholder of ``kind`` in each measurement row."""
        header, row = [line.split('\t') for line in
                       (folder / 'observables.tsv').read_text().splitlines()]
        names = dict(zip(header, row))[f'{kind}Placeholders'].split(';')
        header, *rows = [line.split('\t') for line in
                         (folder / 'measurements.tsv').read_text().splitlines()]
        cells = [dict(zip(header, row))[f'{kind}Parameters'].split(';') for row in rows]
        assert all(len(cell) == len(names) for cell in cells)
        return [{name: float(value) for name, value in zip(names, cell)} for cell in cells]

    def _write(self, folder, *lines, placeholders):
        _write_decay_files(folder, exp_text='# time\tXo\n0\t100\n1\t61\n2\t37\n')
        values = [{name: 10 * n + t for n, name in enumerate(placeholders, start=1)}
                  for t in range(3)]
        _write_mp(folder, [f'Xo\t{t}\t{name}\t{value}'
                           for t, row in enumerate(values) for name, value in row.items()])
        (folder / 'job.conf').write_text('\n'.join([
            'edition = 2', 'model: decay.bngl', *lines, 'uniform_var = k 0.05 3', 'job_type = de',
            'experiment: meas, data: meas.exp, measurement_params: mp.tsv',
            'population_size = 4', 'max_iterations = 2']) + '\n')
        return values

    @pytest.mark.parametrize('case', sorted(_FORMULAS))
    def test_export_of_an_observable_formula(self, tmp_path, case):
        """With the higher number first, the values were swapped, and the file passed the PEtab
        linter. A placeholder that the formula uses twice was refused."""
        formula, count = self._FORMULAS[case]
        values = self._write(tmp_path, 'objective = sos', f'observable: Xo, formula: {formula}',
                             placeholders=[f'observableParameter{n}_Xo' for n in (1, 2)[:count]])
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        assert self._bound(tmp_path / 'pet', 'observable') == values
        problem, = (tmp_path / 'pet').glob('*.yaml')
        assert _lint_errors(problem) == []

    @pytest.mark.parametrize('formula, count', [
        ('noiseParameter2_Xo + noiseParameter1_Xo^2', 2),
        ('noiseParameter1_Xo + noiseParameter1_Xo^2', 1)], ids=['higher_number_first', 'one_twice'])
    def test_export_of_a_noise_formula(self, tmp_path, formula, count):
        values = self._write(
            tmp_path, f'noise_model = gaussian, sigma = formula {formula}',
            'observable: Xo, formula: 2*Obs_A',
            placeholders=[f'noiseParameter{n}_Xo' for n in (1, 2)[:count]])
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        assert self._bound(tmp_path / 'pet', 'noise') == values
        problem, = (tmp_path / 'pet').glob('*.yaml')
        assert _lint_errors(problem) == []

    def test_export_of_an_observable_placeholder_that_only_the_noise_reads(self, tmp_path):
        """Undeclared, it had no value in the exported problem."""
        values = self._write(
            tmp_path, 'noise_model = gaussian, sigma = formula 2*observableParameter1_Xo',
            'observable: Xo, formula: observableParameter2_Xo*Obs_A',
            placeholders=['observableParameter1_Xo', 'observableParameter2_Xo'])
        export_job(tmp_path / 'job.conf', tmp_path / 'pet')
        assert self._bound(tmp_path / 'pet', 'observable') == values
        problem, = (tmp_path / 'pet').glob('*.yaml')
        assert _lint_errors(problem) == []

    _K = ('k', 'true', 0.05, 3, 0.5)

    def _problem(self, folder, observable, cells):
        return _write_petab(folder, [observable], [self._K], [
            ('Xo', f'{t:g}', y, *both) for t, y, both in zip(_TIMES, _DATA, cells)])

    @pytest.mark.parametrize('names', [
        ('noiseParameter2_Xo', 'noiseParameter1_Xo'), ('noiseParameter1_Xo', 'noiseParameter2_Xo'),
        ('spread', 'floor')], ids=['swapped', 'in_order', 'own_names'])
    def test_import_of_a_noise_formula(self, tmp_path, monkeypatch, names):
        """The formula is first + second^2, by declared place. Swapped, the job loaded and scored
        second + first^2."""
        first, second = names
        yaml = self._problem(
            tmp_path / 'petab', ('Xo', '2*Obs_A', f'{first} + {second}^2', 'normal', '',
                                 f'{first};{second}'), [('', '2;3'), ('', '4;3'), ('', '4;1')])
        assert _lint_errors(yaml) == []
        import_job(yaml, tmp_path / 'back')
        monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
        config = _load_text(tmp_path / 'back', 'imported.conf')
        sigma = np.array([2 + 9, 4 + 9, 4 + 1])
        got, expected = [], []
        for factor in (1, 0.9):         # a difference, so that a constant in the score cancels
            got.append(_score(config, {'Obs_A': factor * _HALF_DECAY}, {'k': 0.5}))
            exact = factor * 100 * np.exp(-0.5 * _TIMES)
            expected.append(np.sum((exact - _DATA) ** 2 / (2 * sigma ** 2)))
        assert got[1] - got[0] == pytest.approx(expected[1] - expected[0], rel=1e-9)

    def test_import_leaves_the_exponent_of_a_number_alone(self, tmp_path, monkeypatch):
        """The placeholder is named ``e1``, and the formula also has the numbers ``1.0e1`` and
        ``2e1``."""
        yaml = self._problem(tmp_path / 'petab', ('Xo', '2*Obs_A + 1.0e1*e1 - 2e1', 2, 'normal', 'e1', ''),
                             [('2', ''), ('3', ''), ('4', '')])
        assert _lint_errors(yaml) == []
        import_job(yaml, tmp_path / 'back')
        monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
        config = _load_text(tmp_path / 'back', 'imported.conf')
        prediction = 100 * np.exp(-0.5 * _TIMES) + 10 * np.array([2, 3, 4]) - 20
        assert _score(config, {'Obs_A': _HALF_DECAY}, {'k': 0.5}) == pytest.approx(
            np.sum((prediction - _DATA) ** 2) / (2 * 2 ** 2), rel=1e-9)

    @pytest.mark.parametrize('observable_names, noise_names', [
        ('own;own', ''), ('own', 'own')], ids=['in_one_list', 'in_both_lists'])
    def test_import_refuses_a_name_declared_twice(self, tmp_path, observable_names, noise_names):
        yaml = self._problem(
            tmp_path / 'petab', ('Xo', 'own*Obs_A', 'own' if noise_names else 2, 'normal',
                                 observable_names, noise_names),
            [('2;3' if not noise_names else '2', '3' if noise_names else '')] * 3)
        with pytest.raises(PybnfError, match="Xo.*'own' twice"):
            import_job(yaml, tmp_path / 'back')

    def test_import_refuses_an_undeclared_name_that_another_placeholder_takes(self, tmp_path):
        """``own`` becomes observableParameter1_Xo, which the formula also reads, undeclared."""
        yaml = self._problem(
            tmp_path / 'petab', ('Xo', 'own*Obs_A + observableParameter1_Xo', 2, 'normal', 'own', ''),
            [('2', '')] * 3)
        with pytest.raises(PybnfError, match='reads observableParameter1_Xo.*do not list.*own'):
            import_job(yaml, tmp_path / 'back')


class TestParameterThatARateRuleDrives:
    """bngsim outputs a parameter or compartment that a rate rule drives, as it does a species.
    RoadRunner outputs the species only, so there an ``A_SD`` is the noise column of ``A``."""

    @staticmethod
    def _write(tmp_path, backend, *lines, driven='parameter', model='m.xml'):
        element = {
            'parameter': '<parameter id="A_SD" value="40" constant="false"/>',
            'compartment': '<compartment id="A_SD" size="40" spatialDimensions="3" constant="false"/>',
        }
        sbml = _RATE_RULE_SBML.format(**{kind: xml if kind == driven else ''
                                         for kind, xml in element.items()})
        (tmp_path / 'm.xml').write_text(sbml)
        (tmp_path / 'm.ant').write_text(
            "model m\n  species A; A = 100; k = 0.5; A_SD = 40;\n  A' = -k*A; A_SD' = -k*A_SD;\nend\n")
        times = np.arange(4.0)
        (tmp_path / 'meas.exp').write_text('# time\tA\tA_SD\n' + ''.join(
            f'{t:g}\t{y:.10g}\t{y:.10g}\n' for t, y in zip(times, np.exp(-0.5 * times))))
        return ['edition = 2', f'model: {model}', f'sbml_backend = {backend}',
                'noise_model = gaussian, sigma = fix_at 1', 'experiment: meas, data: meas.exp',
                'uniform_var = k 0.05 3', 'job_type = de', 'population_size = 4',
                'max_iterations = 2', f'output_dir = {tmp_path / "out"}', *lines]

    @pytest.mark.parametrize('driven, model, backend', [
        pytest.param('parameter', 'm.xml', 'bngsim', marks=pytest.mark.bngsim_sbml),
        pytest.param('compartment', 'm.xml', 'bngsim', marks=pytest.mark.bngsim_sbml),
        pytest.param('parameter', 'm.ant', 'bngsim', marks=pytest.mark.bngsim_antimony),
        pytest.param('parameter', 'm.ant', 'roadrunner', marks=pytest.mark.bngsim_antimony)])
    def test_bngsim_scores_it(self, tmp_path, monkeypatch, driven, model, backend):
        """The names must be those that a simulation returns, which is asked here. bngsim
        simulates an Antimony model whatever the ``sbml_backend``."""
        lines = self._write(tmp_path, backend, 'noise_model A_SD = gaussian, sigma = fix_at 3',
                            'normalization = init', driven=driven, model=model)
        config = _load_conf(tmp_path, lines, monkeypatch)
        from . import recovery_harness as H
        simulator, = H.build(config, 'de').model_list
        out = simulator.copy_with_param_set(
            PSet([config.variables[0].set_value(0.5)])).execute(str(tmp_path), 'run', 60)
        assert {'A', 'A_SD'} <= set(out['meas'].cols)
        (_method, columns), = config.config['normalization']['meas']
        assert set(columns) == {'A', 'A_SD'}

    @pytest.mark.roadrunner
    def test_roadrunner_does_not(self, tmp_path, monkeypatch):
        config = _load_conf(tmp_path, self._write(tmp_path, 'roadrunner', 'normalization = init'),
                            monkeypatch)
        assert config.config['normalization']['meas'] == [('init', ['A'])]
        with pytest.raises(PybnfError, match="'A_SD', which does not match any scored column"):
            _load_conf(tmp_path, self._write(
                tmp_path, 'roadrunner', 'noise_model A_SD = gaussian, sigma = fix_at 3'),
                monkeypatch)

    def test_export_refuses_it_for_bngsim_only(self, tmp_path):
        """The export left the column out without a message. It has no form for one (it refuses a
        rate-rule parameter of any other name too)."""
        (tmp_path / 'job.conf').write_text('\n'.join(self._write(tmp_path, 'bngsim')) + '\n')
        with pytest.raises(PybnfError, match="'A_SD' matches no observable"):
            export_job(tmp_path / 'job.conf', tmp_path / 'petab')
        (tmp_path / 'job.conf').write_text('\n'.join(self._write(tmp_path, 'roadrunner')) + '\n')
        export_job(tmp_path / 'job.conf', tmp_path / 'petab')
        rows = (tmp_path / 'petab' / 'measurements.tsv').read_text().splitlines()
        assert {row.split('\t')[0] for row in rows[1:]} == {'obs_A'}


_RATE_RULE_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
<model id="m">
<listOfCompartments><compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
{compartment}</listOfCompartments>
<listOfSpecies><species id="A" compartment="cell" initialConcentration="100"
 hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/></listOfSpecies>
<listOfParameters><parameter id="k" value="0.5" constant="true"/>{parameter}</listOfParameters>
<listOfRules>""" + ''.join(
    f'<rateRule variable="{name}"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/>'
    f'<cn>-1</cn><ci>k</ci><ci>{name}</ci></apply></math></rateRule>' for name in ('A', 'A_SD')
) + '</listOfRules>\n</model></sbml>\n'


def test_an_export_reads_through_a_link_to_a_shared_measurement_params_file(tmp_path):
    """The two experiments share one file, and one names it through a symbolic link."""
    _write_decay_files(tmp_path, exp_text='# time\tObs_A\tTotal\n0\t100\t100\n1\t61\t100\n')
    (tmp_path / 'decay.bngl').write_text(_DECAY_BNGL.replace(
        '  Molecules Obs_A A()\n', '  Molecules Obs_A A()\n  Molecules Total A()\n'))
    (tmp_path / 'a.exp').write_text('# time\tObs_A\n0\t100\n1\t61\n')
    _write_mp(tmp_path, [f'Total\t{t}\tnoiseParameter1_obs_Total\t{s}' for t, s in ((0, 2), (1, 3))])
    (tmp_path / 'link.tsv').symlink_to('mp.tsv')
    (tmp_path / 'job.conf').write_text('\n'.join([
        'edition = 2', 'model: decay.bngl', 'noise_model = gaussian, sigma = fix_at 1',
        'noise_model Total = gaussian, sigma = formula noiseParameter1_obs_Total',
        'experiment: one, data: meas.exp, measurement_params: mp.tsv',
        'experiment: two, data: a.exp, measurement_params: link.tsv',
        'uniform_var = k 0.05 3.0', 'job_type = de', 'population_size = 6',
        'max_iterations = 5']) + '\n')
    export_job(tmp_path / 'job.conf', tmp_path / 'petab')
    header, *rows = [line.split('\t') for line in
                     (tmp_path / 'petab' / 'measurements.tsv').read_text().splitlines()]
    bound = [dict(zip(header, row)) for row in rows]
    assert [row['noiseParameters'] for row in bound if row['observableId'] == 'obs_Total'] == [
        '2', '3']
