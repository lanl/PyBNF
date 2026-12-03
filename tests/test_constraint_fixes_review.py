"""Additional edge-case and sibling-path tests for constraint fixes
(#887, #888, #889, #890, #891, #977, #1048).

Covers independent boundary, crossing, gradient, multi-model, and time-range
scenarios beyond ``tests/test_constraint_fixes.py``.
"""

import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

from pybnf import constraint, data
from pybnf.algorithms import core
from pybnf.algorithms.optimizers.differential_evolution import DifferentialEvolution
from pybnf.algorithms.optimizers.gntr import GNTRAlgorithm
from pybnf.algorithms.optimizers.lbfgs import LBFGSAlgorithm
from pybnf.algorithms.optimizers.profile_likelihood import ProfileLikelihoodAlgorithm
from pybnf.config import Configuration
from pybnf.objective import DirectPassObjective
from pybnf.parse import ploop
from pybnf.printing import DataMismatchError, PybnfError
from pybnf.pset import PSet

from .integration_harness import FakeAsCompleted, FakeClient


_DECAY_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="decay">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""

_DECAY_SBML_2 = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="decay2">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="C" compartment="c" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k2" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="C" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k2</ci><ci>C</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""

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


def _sim(cols, model='m', suffix='tc'):
    headers = list(cols.keys())
    arr = np.column_stack([np.asarray(v, dtype=float) for v in cols.values()])
    return {model: {suffix: data.Data.from_columns(arr, headers)}}


def _cell_raw_sens(col_order, n_rows):
    col_idx = {name: i for i, name in enumerate(col_order)}
    n_param = len(col_order) * n_rows

    def raw_sens(model, suffix, obs, row):
        vec = np.zeros(n_param)
        vec[col_idx[obs] * n_rows + row] = 1.0
        return vec

    return raw_sens, n_param


def _fd_cell_gradient(c, col_dict, col_order, eps=1e-6):
    n_rows = len(next(iter(col_dict.values())))
    n_param = len(col_order) * n_rows
    grad = np.zeros(n_param)
    for ci, name in enumerate(col_order):
        for r in range(n_rows):
            plus = {k: np.array(v, dtype=float, copy=True) for k, v in col_dict.items()}
            minus = {k: np.array(v, dtype=float, copy=True) for k, v in col_dict.items()}
            plus[name][r] += eps
            minus[name][r] -= eps
            grad[ci * n_rows + r] = (c.penalty(_sim(plus)) - c.penalty(_sim(minus))) / (2.0 * eps)
    return grad


def _build_conf(tmp_path, lines, files, skip_bng=False):
    for rel, content in files.items():
        path = Path(tmp_path) / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
    home = os.getcwd()
    os.chdir(tmp_path)
    try:
        parsed = ploop(('\n'.join(lines) + '\n').splitlines(keepends=True))
        if skip_bng:
            with patch.object(Configuration, '_load_simulators'):
                return Configuration(parsed)
        return Configuration(parsed)
    finally:
        os.chdir(home)


def _run_alg(tmp_path, alg_cls, conf):
    home = os.getcwd()
    os.chdir(tmp_path)
    try:
        os.makedirs(conf.config['output_dir'], exist_ok=True)
        alg = alg_cls(conf)
        os.makedirs(alg.sim_dir, exist_ok=True)
        os.makedirs(alg.res_dir, exist_ok=True)
        with patch.object(core, 'as_completed', FakeAsCompleted):
            alg.run(FakeClient())
        return alg
    finally:
        os.chdir(home)


class TestCrossingAndBoundaryEdgeCases:
    def test_crossing_indices_plateaus_inf_and_negatives(self):
        ci = constraint._crossing_indices
        assert ci([], 5.0).tolist() == []
        assert ci([5.0], 5.0).tolist() == [0]
        assert ci([0.0, 5.0, 5.0, 5.0, 10.0], 5.0).tolist() == [1]
        assert ci([0.0, 5.00001, 5.0, 5.00001, 10.0], 5.0).tolist() == [2]
        assert ci([np.nan, 5.0, np.nan], 5.0).tolist() == [1]
        assert ci([0.0, np.inf], 5.0).tolist() == [0]
        assert ci([-np.inf, np.inf], 0.0).tolist() == [0]
        assert ci([-1e-16, 1e-16], 0.0).tolist() == [0]

    def test_negative_time_range_at_and_between(self):
        cols = {'time': [-10.0, -5.0, 0.0, 5.0], 'A': [10.0, 20.0, 30.0, 40.0]}
        sim = _sim(cols)
        raw_sens, n_param = _cell_raw_sens(['A'], 4)

        c_at = constraint.AtConstraint('A', '<', 5.0, 'm', 'tc', 2.0, None, -10.0)
        assert c_at.penalty(sim) == pytest.approx(10.0)
        np.testing.assert_allclose(
            c_at.penalty_gradient(sim, raw_sens, {}, n_param),
            _fd_cell_gradient(c_at, cols, ['A']),
            rtol=1e-5, atol=1e-7,
        )

        c_btw = constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 1.0, None, -10.0, None, -5.0)
        assert c_btw._penalty_intervals(sim) == [{'imin': 0, 'imax': 2, 'require_length': 4, 'once': False}]
        assert c_btw.penalty(sim) == pytest.approx(15.0)

    def test_between_strict_exact_and_last_row_start(self):
        sim = _sim({'time': [0.0, 10.0, 20.0, 30.0], 'A': [1.0, 2.0, 100.0, 100.0]})
        c_se = constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 1.0, None, 5.0, None, 10.0)
        assert c_se._penalty_intervals(sim) == [{'imin': 0, 'imax': 2, 'require_length': 4, 'once': False}]
        assert c_se.penalty(sim) == pytest.approx(0.0)

        c_es = constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 1.0, None, 10.0, None, 15.0)
        assert c_es._penalty_intervals(sim) == [{'imin': 1, 'imax': 2, 'require_length': 4, 'once': False}]
        assert c_es.penalty(sim) == pytest.approx(0.0)

        sim_last = _sim({'time': [0.0, 10.0], 'A': [0.0, 100.0], 'B': [0.0, 5.0], 'C': [1.0, 2.0]})
        c_last = constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 1.0, 'B', 5.0, 'C', 99.0)
        assert c_last._penalty_intervals(sim_last) == [{'imin': 1, 'imax': 2, 'require_length': 2, 'once': False}]
        assert c_last.penalty(sim_last) == pytest.approx(95.0)

    def test_split_at_before_sign_flip_altpenalty_and_length_mismatch(self):
        cols = {
            'time': [0.0, 1.0, 2.0, 3.0, 4.0],
            'A': [10.0, 20.0, 30.0, 40.0, 50.0],
            'B': [1.0, 2.0, 3.0, 4.0, 5.0],
            'X': [-2.0, -3.0, -4.0, -5.0, -6.0],
        }
        sim = _sim(cols)
        raw_sens, n_param = _cell_raw_sens(['A', 'B', 'X'], 5)

        c_lt = constraint.SplitAtConstraint(
            'A', None, 2.0, '<', 'B', None, 4.0, 'm', 'tc', 3.0,
            altpenalty=['X', '>', 0.0], before1=True, before2=True,
        )
        c_gt = constraint.SplitAtConstraint(
            'B', None, 4.0, '>', 'A', None, 2.0, 'm', 'tc', 3.0,
            altpenalty=['X', '>', 0.0], before1=True, before2=True,
        )
        assert c_lt.penalty(sim) == pytest.approx(9.0)
        assert c_gt.penalty(sim) == pytest.approx(9.0)
        g_lt = c_lt.penalty_gradient(sim, raw_sens, {}, n_param)
        g_gt = c_gt.penalty_gradient(sim, raw_sens, {}, n_param)
        fd = _fd_cell_gradient(c_lt, cols, ['A', 'B', 'X'])
        np.testing.assert_allclose(g_lt, fd, rtol=1e-5, atol=1e-7)
        np.testing.assert_allclose(g_gt, g_lt, rtol=1e-12, atol=1e-12)

        sim_diff = {
            'm': {
                'tc': data.Data.from_columns(np.column_stack([[0., 1., 2.], [10., 20., 30.]]), ['time', 'A']),
                'short': data.Data.from_columns(np.column_stack([[0., 1.], [1., 2.]]), ['time', 'B']),
            }
        }
        c_sp = constraint.SplitAtConstraint('A', None, 2.0, '<', 'short.B', None, 1.0, 'm', 'tc', 1.0)
        with pytest.raises(PybnfError, match='different time'):
            c_sp.penalty(sim_diff)
        with pytest.raises(PybnfError, match='different time'):
            c_sp.penalty_gradient(sim_diff, lambda *a: np.zeros(1), {}, 1)


class TestNaNScaleParamAndOptimizers:
    def test_all_nan_with_bound_scale_param_propagates_nan(self):
        sim = _sim({'time': [0.0, 1.0], 'A': [np.nan, np.nan]})
        def raw_sens(*_a):
            return np.zeros(2)
        index = {'k': 0, 's': 1}
        pset_vals = {'k': 0.5, 's': 1.2}

        for c in (
            constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', weight=None, scale=1.0),
            constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', weight=None, pmin=0.05, pmax=0.95, tolerance=1.0),
        ):
            c.bind_scale_param('s')
            assert np.isnan(c.penalty(sim, pset_values=pset_vals))
            g = c.penalty_gradient(sim, raw_sens, index, 2, pset_values=pset_vals)
            assert np.all(np.isnan(g))

    @pytest.mark.bngsim_sbml
    def test_all_nan_constraint_scores_inf_in_lbfgs_and_gntr(self, tmp_path):
        pp_nan = 'import numpy as np\ndef postprocess(d):\n    d.data[:, 1] = np.nan\n    return d\n'
        for job_type, cls in (('lbfgs', LBFGSAlgorithm), ('gntr', GNTRAlgorithm)):
            run_dir = tmp_path / job_type
            run_dir.mkdir()
            conf = _build_conf(
                run_dir,
                [
                    'output_dir = out',
                    'edition = 2',
                    'model: decay.xml',
                    'sbml_backend = bngsim',
                    f'job_type = {job_type}',
                    'objective = sos',
                    'postprocess = pp_nan.py e1',
                    'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                    'uniform_var = k 0.1 2.0',
                    'population_size = 1',
                    'max_iterations = 3',
                    'parallel_count = 1',
                    'verbosity = 0',
                ],
                {
                    'decay.xml': _DECAY_SBML,
                    'c.prop': 'A < 5 at time=2 logit scale 1.0\n',
                    'pp_nan.py': pp_nan,
                },
            )
            alg = _run_alg(run_dir, cls, conf)
            assert np.isinf(alg.trajectory.best_score())


class TestTimeRangeSiblings1048:
    @pytest.mark.parametrize(
        'action, prop, expect_refuse',
        [
            (
                'parameter_scan({method=>"ode",parameter=>"k",par_min=>0.1,par_max=>2.0,n_scan_pts=>5,t_end=>5,suffix=>"ps"})',
                'Obs_A < 10 at k=5\n',
                True,
            ),
            (
                'parameter_scan({method=>"ode",parameter=>"k",par_min=>0.1,par_max=>2.0,n_scan_pts=>5,t_end=>5,suffix=>"ps"})',
                'Obs_A < 10 at 5\n',
                True,
            ),
            (
                'parameter_scan({method=>"ode",parameter=>"k",par_scan_vals=>[0.1,1.0,2.0],t_end=>5,suffix=>"ps"})',
                'Obs_A < 10 at k=5\n',
                True,
            ),
            (
                'simulate({method=>"ode",sample_times=>[0,1,3,5,10],t_end=>5,suffix=>"ps"})',
                'Obs_A < 10 at time=8\n',
                True,
            ),
            (
                'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"ps"})\n'
                'simulate({method=>"ode",t_end=>10,n_steps=>5,suffix=>"ps",continue=>1})',
                'Obs_A < 10 at time=8\n',
                False,
            ),
            (
                'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"ps"})\n'
                'simulate({method=>"ode",t_end=>10,n_steps=>5,suffix=>"ps",continue=>1})',
                'Obs_A < 10 at time=12\n',
                True,
            ),
            (
                'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"ps"})',
                'Obs_A < 10 between 4, ps.time=2\n',
                True,
            ),
        ],
    )
    def test_bngl_actions_scan_sample_times_and_continue_chains(self, tmp_path, action, prop, expect_refuse):
        bngl = _DECAY_BNGL + f'begin actions\ngenerate_network({{overwrite=>1}})\n{action}\nend actions\n'
        lines = [
            'model = m.bngl : ps.prop',
            'fit_type = check',
            'objfunc = sos',
            'output_dir = out',
        ]
        if expect_refuse:
            with pytest.raises(PybnfError):
                _build_conf(tmp_path, lines, {'m.bngl': bngl, 'ps.prop': prop}, skip_bng=True)
        else:
            conf = _build_conf(tmp_path, lines, {'m.bngl': bngl, 'ps.prop': prop}, skip_bng=True)
            assert len(conf.constraints) == 1

    def test_preequilibrate_and_time_error_refuse_out_of_range_at_load(self, tmp_path):
        exp_txt = '# time\tObs_A\n0\t100\n2\t36.8\n5\t8.2\n'
        d1 = tmp_path / 'preeq'
        d1.mkdir()
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                d1,
                [
                    'edition = 2',
                    'model: m.bngl',
                    'job_type = check',
                    'objective = sos',
                    'condition: eq, perturbations: k = 0.1',
                    'experiment: tc, preequilibrate: eq, data: tc.exp, c.prop',
                    'output_dir = out',
                ],
                {'m.bngl': _DECAY_BNGL, 'tc.exp': exp_txt, 'c.prop': 'Obs_A < 10 at time=8\n'},
                skip_bng=True,
            )

        d2 = tmp_path / 'terr'
        d2.mkdir()
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                d2,
                [
                    'edition = 2',
                    'model: m.bngl',
                    'job_type = check',
                    'noise_model = gaussian, sigma = fix_at 1.0, time_error = uniform, sigma_t = fix_at 0.5',
                    'experiment: tc, data: tc.exp, c.prop, t_end: 5, n_steps: 50',
                    'output_dir = out',
                ],
                {'m.bngl': _DECAY_BNGL, 'tc.exp': '# time\tObs_A\n1\t60\n3\t22\n', 'c.prop': 'Obs_A < 10 at time=8\n'},
                skip_bng=True,
            )

    @pytest.mark.bngsim_sbml
    @pytest.mark.parametrize('job_type, alg_cls', [('de', DifferentialEvolution), ('lbfgs', LBFGSAlgorithm)])
    def test_postprocess_shortened_range_stops_worker_and_master_scoring(self, tmp_path, job_type, alg_cls):
        pp_short = 'def postprocess(d):\n    d.data[:, 0] = d.data[:, 0] * 0.5\n    return d\n'
        conf = _build_conf(
            tmp_path,
            [
                'output_dir = out',
                'edition = 2',
                'model: decay.xml',
                'sbml_backend = bngsim',
                f'job_type = {job_type}',
                'objective = sos',
                'postprocess = pp_short.py e1',
                'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = k 0.1 2.0',
                'population_size = 3',
                'max_iterations = 2',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            {
                'decay.xml': _DECAY_SBML,
                'c.prop': 'A < 5 at time=3 logit scale 1.0\n',
                'pp_short.py': pp_short,
            },
        )
        with pytest.raises(DataMismatchError, match=r'time=3'):
            _run_alg(tmp_path, alg_cls, conf)


@pytest.mark.bngsim_sbml
class TestConstraintOnlyGradientSiblings977:
    @pytest.mark.parametrize('job_type, alg_cls', [('lbfgs', LBFGSAlgorithm), ('gntr', GNTRAlgorithm)])
    def test_multimodel_cross_suffix_constraint_only_converges(self, tmp_path, job_type, alg_cls):
        conf = _build_conf(
            tmp_path,
            [
                'output_dir = out',
                'edition = 2',
                'model: decay.xml',
                'model: decay2.xml',
                'sbml_backend = bngsim',
                f'job_type = {job_type}',
                'objective = sos',
                'experiment: e1, data: c1.prop, model: decay.xml, t_end: 4, n_steps: 4',
                'experiment: e2, data: c2.prop, model: decay2.xml, t_end: 4, n_steps: 4',
                'uniform_var = k 0.1 2.0',
                'uniform_var = k2 0.1 2.0',
                'population_size = 1',
                'max_iterations = 25',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            {
                'decay.xml': _DECAY_SBML,
                'decay2.xml': _DECAY_SBML_2,
                'c1.prop': 'A < e2.C at time=2 logit scale 1.0\nA > e2.C at time=2 logit scale 1.0\n',
                'c2.prop': 'C < 5 at time=2 logit scale 1.0\nC > 5 at time=2 logit scale 1.0\n',
            },
        )
        alg = _run_alg(tmp_path, alg_cls, conf)
        best = alg.trajectory.best_fit()
        expected = np.log(2.0) / 2.0
        assert best['k'] == pytest.approx(expected, rel=1e-4, abs=1e-4)
        assert best['k2'] == pytest.approx(expected, rel=1e-4, abs=1e-4)

    def test_conditioned_per_condition_free_param_constraint_only_lbfgs(self, tmp_path):
        conf = _build_conf(
            tmp_path,
            [
                'output_dir = out',
                'edition = 2',
                'model: decay.xml',
                'sbml_backend = bngsim',
                'job_type = lbfgs',
                'objective = sos',
                'condition: c1, perturbations: k = k_cond',
                'experiment: e1, condition: c1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = k_cond 0.1 2.0',
                'population_size = 1',
                'max_iterations = 20',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            {
                'decay.xml': _DECAY_SBML,
                'c.prop': 'A < 5 at time=2 logit scale 1.0\nA > 5 at time=2 logit scale 1.0\n',
            },
        )
        alg = _run_alg(tmp_path, LBFGSAlgorithm, conf)
        assert alg.trajectory.best_fit()['k_cond'] == pytest.approx(np.log(2.0) / 2.0, rel=1e-4, abs=1e-4)

    def test_profile_likelihood_constraint_only_sbml(self, tmp_path):
        target_a2 = 10.0 * np.exp(-1.0)
        conf = _build_conf(
            tmp_path,
            [
                'output_dir = out',
                'edition = 2',
                'model: decay.xml',
                'sbml_backend = bngsim',
                'job_type = profile_likelihood',
                'objective = sos',
                'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = k 0.1 2.0',
                'population_size = 1',
                'max_iterations = 10',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            {
                'decay.xml': _DECAY_SBML,
                'c.prop': (
                    f'A < {target_a2:.6f} at time=2 logit scale 1.0\n'
                    f'A > {target_a2:.6f} at time=2 logit scale 1.0\n'
                ),
            },
        )
        alg = _run_alg(tmp_path, ProfileLikelihoodAlgorithm, conf)
        assert alg.trajectory.best_fit()['k'] == pytest.approx(0.5, rel=1e-3, abs=1e-3)

    def test_gntr_refuses_estimated_qualitative_scale_and_ms_refuses_constraints(self, tmp_path):
        d1 = tmp_path / 'gntr_scale'
        d1.mkdir()
        conf_gntr = _build_conf(
            d1,
            [
                'output_dir = out',
                'edition = 2',
                'model: decay.xml',
                'sbml_backend = bngsim',
                'job_type = gntr',
                'objective = sos',
                'qualitative_scale = fit s',
                'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = k 0.1 2.0',
                'loguniform_var = s 0.2 5.0',
                'population_size = 1',
                'max_iterations = 5',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            {'decay.xml': _DECAY_SBML, 'c.prop': 'A < 5 at time=2 logit scale 1.0\n'},
        )
        with pytest.raises(PybnfError, match='lbfgs'):
            _run_alg(d1, GNTRAlgorithm, conf_gntr)

        d2 = tmp_path / 'ms_con'
        d2.mkdir()
        # Refused as the configuration loads (MultipleShootingAlgorithm.check_loaded_config),
        # before any run starts.
        with pytest.raises(PybnfError, match='constraints'):
            _build_conf(
                d2,
                [
                    'output_dir = out',
                    'edition = 2',
                    'model: decay.xml',
                    'sbml_backend = bngsim',
                    'job_type = ms',
                    'objective = sos',
                    'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                    'uniform_var = k 0.1 2.0',
                    'population_size = 1',
                    'max_iterations = 5',
                    'parallel_count = 1',
                    'verbosity = 0',
                ],
                {'decay.xml': _DECAY_SBML, 'c.prop': 'A < 5 at time=2 logit scale 1.0\n'},
            )


class TestAdditionalAdversarialSiblings:
    def test_split_at_scale_param_gradient_matches_finite_differences(self):
        """SplitAtConstraint with an estimated scale_param differentiates both the model
        readout and the scale parameter across all signs, families, and time orders."""
        ts = np.array([0.0, 1.0, 2.0, 3.0, 4.0])

        def eval_sim(theta):
            a_vals = 10.0 * np.exp(-theta * ts) + 1.0
            b_vals = 6.0 * np.exp(-0.5 * theta * ts) + 0.5
            da = -10.0 * ts * np.exp(-theta * ts)
            db = -3.0 * ts * np.exp(-0.5 * theta * ts)
            return _sim({'time': ts, 'A': a_vals, 'B': b_vals}, suffix='s'), da, db

        th0, s0, eps = 0.7, 1.3, 1e-6
        sim0, da0, db0 = eval_sim(th0)
        sim_p, _, _ = eval_sim(th0 + eps)
        sim_m, _, _ = eval_sim(th0 - eps)

        def raw_sens(_m, _suf, obs, row):
            return np.array([da0[row] if obs == 'A' else db0[row], 0.0])

        for sign in ('<', '<=', '>', '>='):
            for t1, t2 in ((0.0, 4.0), (4.0, 0.0), (1.0, 3.0), (3.0, 1.0), (2.0, 2.0)):
                for family, kwargs in (
                    ('logit', dict(weight=None, scale=1.0)),
                    ('probit', dict(weight=None, pmin=0.05, pmax=0.95, tolerance=1.0)),
                ):
                    con = constraint.SplitAtConstraint(
                        'A', 'time', t1, sign, 'B', 'time', t2, 'm', 's', **kwargs
                    )
                    con.bind_scale_param('s')
                    grad = con.penalty_gradient(
                        sim0, raw_sens, {'theta': 0, 's': 1}, 2,
                        pset_values={'theta': th0, 's': s0},
                    )
                    fd_th = (
                        con.penalty(sim_p, {'theta': th0 + eps, 's': s0})
                        - con.penalty(sim_m, {'theta': th0 - eps, 's': s0})
                    ) / (2.0 * eps)
                    fd_s = (
                        con.penalty(sim0, {'theta': th0, 's': s0 + eps})
                        - con.penalty(sim0, {'theta': th0, 's': s0 - eps})
                    ) / (2.0 * eps)
                    assert np.allclose(grad, [fd_th, fd_s], rtol=1e-5, atol=1e-7), (
                        f'Mismatch for {family} {sign} t1={t1} t2={t2}: {grad} vs {[fd_th, fd_s]}'
                    )

    def test_direct_pass_objective_rejects_nan_constraint_penalty(self):
        """DirectPassObjective.evaluate_multiple returns None when any constraint penalty is
        NaN (all-NaN window or condition column) and sums finite penalties otherwise."""
        dpo = DirectPassObjective()

        sim_ok = _sim({'time': [0.0, 1.0], 'score': [1.5, 2.0], 'A': [8.0, 9.0]}, suffix='s')
        cs_ok = constraint.ConstraintSet('m', 's')
        cs_ok.constraints.append(constraint.AlwaysConstraint('A', '<', 5.0, 'm', 's', weight=2.0))
        assert dpo.evaluate_multiple(sim_ok, {}, PSet([]), [cs_ok]) == pytest.approx(1.5 + 8.0)

        sim_nan_obs = _sim({'time': [0.0, 1.0], 'score': [1.5, 2.0], 'A': [np.nan, np.nan]}, suffix='s')
        assert dpo.evaluate_multiple(sim_nan_obs, {}, PSet([]), [cs_ok]) is None

        sim_nan_cond = _sim(
            {'time': [0.0, 1.0], 'score': [1.5, 2.0], 'A': [8.0, 9.0], 'C': [np.nan, np.nan]},
            suffix='s',
        )
        cs_cond = constraint.ConstraintSet('m', 's')
        cs_cond.constraints.append(
            constraint.AtConstraint('A', '<', 5.0, 'm', 's', weight=2.0, atvar='C', atval=3.0)
        )
        assert dpo.evaluate_multiple(sim_nan_cond, {}, PSet([]), [cs_cond]) is None

    @pytest.mark.bngsim_sbml
    def test_edition1_mutant_and_cross_suffix_between_time_range_checks(self, tmp_path):
        """Edition-1 mutant constraints refuse out-of-range times at load (home and dotted),
        while a cross-suffix between window on distinct suffixes is checked per suffix without
        treating differing values as an inverted single-suffix window."""
        d1 = tmp_path / 'ed1_mut_home'
        d1.mkdir()
        with pytest.raises(PybnfError, match=r'tc_mut.*8|time=8'):
            _build_conf(
                d1,
                [
                    'edition = 1',
                    'output_dir = out',
                    'sbml_backend = bngsim',
                    'fit_type = de',
                    'population_size = 4',
                    'max_iterations = 1',
                    'objfunc = sos',
                    'model = decay.xml : tc.prop',
                    'time_course = model:decay, time:5, step:1, suffix:tc',
                    'mutant = decay _mut k*2 : tc_mut.prop',
                    'uniform_var = k 0.1 2.0',
                ],
                {
                    'decay.xml': _DECAY_SBML,
                    'tc.prop': 'A < 5 at time=2 weight 1\n',
                    'tc_mut.prop': 'A < 5 at time=8 weight 1\n',
                },
            )

        d2 = tmp_path / 'ed1_mut_dotted'
        d2.mkdir()
        with pytest.raises(PybnfError, match=r'tc_mut.*8|time=8'):
            _build_conf(
                d2,
                [
                    'edition = 1',
                    'output_dir = out',
                    'sbml_backend = bngsim',
                    'fit_type = de',
                    'population_size = 4',
                    'max_iterations = 1',
                    'objfunc = sos',
                    'model = decay.xml : tc.prop',
                    'time_course = model:decay, time:5, step:1, suffix:tc',
                    'mutant = decay _mut k*2 : tc_mut.prop',
                    'uniform_var = k 0.1 2.0',
                ],
                {
                    'decay.xml': _DECAY_SBML,
                    'tc.prop': 'tc_mut.A < 5 at tc_mut.time=8 weight 1\n',
                    'tc_mut.prop': 'A < 5 at time=2 weight 1\n',
                },
            )

        d3 = tmp_path / 'cross_suffix_between_ok'
        d3.mkdir()
        _build_conf(
            d3,
            [
                'edition = 2',
                'output_dir = out',
                'sbml_backend = bngsim',
                'job_type = de',
                'population_size = 4',
                'max_iterations = 1',
                'objective = sos',
                'model: decay.xml',
                'experiment: e1, data: e1.prop, t_end: 5, n_steps: 5',
                'experiment: e2, data: e2.prop, t_end: 5, n_steps: 5',
                'uniform_var = k 0.1 2.0',
            ],
            {
                'decay.xml': _DECAY_SBML,
                'e1.prop': 'e1.A < 5 between e1.time=4, e2.time=2 weight 1\n',
                'e2.prop': 'A < 20 at time=1 weight 1\n',
            },
        )

        d4 = tmp_path / 'cross_suffix_between_oor'
        d4.mkdir()
        with pytest.raises(PybnfError, match=r'time=8'):
            _build_conf(
                d4,
                [
                    'edition = 2',
                    'output_dir = out',
                    'sbml_backend = bngsim',
                    'job_type = de',
                    'population_size = 4',
                    'max_iterations = 1',
                    'objective = sos',
                    'model: decay.xml',
                    'experiment: e1, data: e1.prop, t_end: 5, n_steps: 5',
                    'experiment: e2, data: e2.prop, t_end: 5, n_steps: 5',
                    'uniform_var = k 0.1 2.0',
                ],
                {
                    'decay.xml': _DECAY_SBML,
                    'e1.prop': 'e1.A < 5 between e1.time=4, e2.time=8 weight 1\n',
                    'e2.prop': 'A < 20 at time=1 weight 1\n',
                },
            )

    @pytest.mark.bngsim_sbml
    @pytest.mark.parametrize(
        'label,extra_lines',
        [
            (
                'ed1_peak',
                [
                    'edition = 1',
                    'fit_type = de',
                    'objfunc = sos',
                    'model = decay.xml : c.prop',
                    'time_course = model:decay, time:5, step:1, suffix:c',
                    'normalization = peak',
                ],
            ),
            (
                'ed2_scale',
                [
                    'edition = 2',
                    'job_type = de',
                    'objective = sos',
                    'model: decay.xml',
                    'experiment: c, data: c.prop, t_end: 5, n_steps: 5',
                    'normalization = scale',
                ],
            ),
            (
                'ed2_floor',
                [
                    'edition = 2',
                    'job_type = de',
                    'objective = sos',
                    'model: decay.xml',
                    'experiment: c, data: c.prop, t_end: 5, n_steps: 5',
                    'normalization = floor 0.05',
                ],
            ),
        ],
    )
    def test_whole_fit_normalization_refused_without_exp_across_editions(
        self, tmp_path, label, extra_lines
    ):
        d = tmp_path / label
        d.mkdir()
        with pytest.raises(PybnfError, match=r'no measured \.exp'):
            _build_conf(
                d,
                [
                    'output_dir = out',
                    'sbml_backend = bngsim',
                    'population_size = 4',
                    'max_iterations = 1',
                    'uniform_var = k 0.1 2.0',
                ]
                + extra_lines,
                {'decay.xml': _DECAY_SBML, 'c.prop': 'A < 2 at time=5 weight 1\n'},
            )

    @pytest.mark.bngsim_sbml
    def test_multimodel_mixed_exp_and_constraint_only_lbfgs_gradient_matches_fd(self, tmp_path):
        """A two-model fit where model 1 has .exp measurements and model 2 is constraint-only
        routes both models cleanly and assembles gradients matching central finite differences."""
        conf = _build_conf(
            tmp_path,
            [
                'edition = 2',
                'output_dir = out',
                'sbml_backend = bngsim',
                'job_type = lbfgs',
                'population_size = 1',
                'max_iterations = 5',
                'objective = sos',
                'model: m1.xml',
                'model: m2.xml',
                'experiment: e1, model: m1.xml, data: e1.exp',
                'experiment: e2, model: m2.xml, data: e2.prop, t_end: 5, n_steps: 10',
                'uniform_var = k 0.1 2.0',
            ],
            {
                'm1.xml': _DECAY_SBML,
                'm2.xml': _DECAY_SBML,
                'e1.exp': '# time A\n0 10\n2 3.67879441\n',
                'e2.prop': 'A < 2 at time=5 logit scale 0.5\n',
            },
        )
        alg = LBFGSAlgorithm(conf)
        alg._setup_gradient_path()
        assert set(alg._routings.keys()) == {('m1', 'e1'), ('m2', 'e2')}

        def eval_at(k_val):
            p = PSet([v.set_value(k_val) for v in conf.variables])
            simdata = {
                m.name: m.copy_with_param_set(p).execute(str(tmp_path), m.name, None)
                for m in alg.model_list
            }
            score = conf.obj.evaluate_multiple(simdata, conf.exp_data, p, conf.constraints)
            return p, simdata, score

        k0, eps = 0.5, 1e-6
        p0, sd0, s0 = eval_at(k0)
        res = core.Result(p0, sd0, 'r0')
        res.score = s0
        grad_res = alg.gradient_at(res)
        assert not grad_res.least_squares_exact

        _, _, sp = eval_at(k0 + eps)
        _, _, sm = eval_at(k0 - eps)
        fd = (sp - sm) / (2.0 * eps)
        assert grad_res.gradient[0] == pytest.approx(fd, rel=1e-4, abs=1e-6)

