"""Independent review tests for Batch A PR 2 (#808 & #828).

Covers paths the author did not test (passing tests) and reproduces confirmed
regressions / missed sibling paths (marked ``xfail(strict=True)`` so they flip
to XPASS as soon as fixed).
"""

from types import SimpleNamespace

import numpy as np
import pytest

from pybnf import config, parse
from pybnf.algorithms.optimizers.simulated_annealing import SimulatedAnnealing
from pybnf.algorithms.samplers.adaptive_mcmc import Adaptive_MCMC
from pybnf.algorithms.samplers.basic_mcmc import BasicBayesMCMCAlgorithm
from pybnf.algorithms.samplers.dream import DreamAlgorithm
from pybnf.bngsim_model.expressions import _build_mutant_param_set
from pybnf.parameter_record import free_parameter_from_record
from pybnf.petab.parameters import PetabParameterRow, free_parameter_from_row
from pybnf.printing import PybnfError
from pybnf.priors.uniform import Uniform
from pybnf.pset import BNGLModel, FreeParameter, Mutation, MutationSet, PSet


def _make_sampler_conf(tmp_path, job_type, extra=()):
    out_dir = tmp_path / f'out_{job_type}'
    (out_dir / 'Results').mkdir(parents=True, exist_ok=True)
    lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0, variance = 1\n',
        'normal_var = k1 0 1\n',
        f'job_type = {job_type}\n',
        'population_size = 4\n',
        'max_iterations = 20\n',
        f'output_dir = {out_dir}\n',
        'verbosity = 0\n',
        'random_seed = 42\n',
    ] + list(extra)
    if job_type != 'sa':
        lines += ['burn_in = 2\n', 'sample_every = 1\n']
    return config.Configuration(parse.ploop(lines))


def _res(pset, score):
    return SimpleNamespace(pset=pset, score=score, simdata=None, out=None)


# =============================================================================
# Passing review tests: gaps not covered by tests/test_batch_a_prior_bounds.py
# =============================================================================


@pytest.mark.parametrize('prefix', ['log', 'ln'])
@pytest.mark.parametrize('family,args', [
    ('normal', (0.0, 0.0, None)),
    ('normal', (np.nan, 1.0, None)),
    ('laplace', (0.0, -0.5, None)),
    ('cauchy', (0.0, 0.0, None)),
    ('gamma', (0.0, 1.0, None)),
    ('exponential', (0.0, None, None)),
    ('student_t', (0.0, 0.0, 1.0)),
    ('beta', (1.0, 0.0, None)),
])
def test_log_and_ln_prefixed_bad_prior_params_refused(prefix, family, args):
    keyword = f'{prefix}{family}_var'
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', keyword, args[0], args[1], p3=args[2])
    assert 'k' in exc.value.message


@pytest.mark.parametrize('keyword', ['loguniform_var', 'lnuniform_var'])
def test_distinct_theta_bounds_collapsing_in_log_space_refused(keyword):
    """p1 < p2 in theta, yet log10(p1) == log10(p2) / ln(p1) == ln(p2) in float64."""
    p1 = 1e300
    p2 = float(np.nextafter(p1, np.inf))
    assert p1 < p2
    assert np.log10(p1) == np.log10(p2)
    assert np.log(p1) == np.log(p2)
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', keyword, p1, p2)
    assert 'k' in exc.value.message


def test_truncated_lognormal_collapsing_in_log_space_refused():
    p1 = 1e300
    p2 = float(np.nextafter(p1, np.inf))
    assert p1 < p2
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', 'lognormal_var', 0.0, 1.0, lb=p1, ub=p2)
    assert 'k' in exc.value.message


@pytest.mark.parametrize('fields', [
    {'prior': 'beta', 'alpha': '2', 'beta': '2', 'lower': '1', 'upper': 'inf'},
    {'prior': 'beta', 'alpha': '2', 'beta': '2', 'lower': '-inf', 'upper': '0'},
    {'prior': 'gamma', 'shape': '2', 'scale': '1', 'lower': '-inf', 'upper': '0'},
])
def test_record_support_canonicalization_to_zero_width_refused(fields):
    with pytest.raises(PybnfError) as exc:
        free_parameter_from_record('k', fields, 'prior')
    assert 'k' in exc.value.message


@pytest.mark.parametrize('dist,params', [
    ('gamma', (2.0, 1.0)),
    ('log-normal', (0.0, 1.0)),
])
def test_petab_bounds_touching_natural_support_floor_at_zero_refused(dist, params):
    """lowerBound=-5 < upperBound=0 intersects positive support [0, inf) to [0, 0]."""
    row = PetabParameterRow('p', True, lower_bound=-5.0, upper_bound=0.0,
                            prior_distribution=dist, prior_parameters=params)
    with pytest.raises(PybnfError) as exc:
        free_parameter_from_row(row)
    assert 'p' in exc.value.message


def test_equal_initialization_bounds_refused():
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', 'normal_var', 0.0, 1.0,
                      initialization_distribution='bounds',
                      initialization_lb=3.0, initialization_ub=3.0)
    assert 'k' in exc.value.message


def test_basic_mcmc_rejects_nan_proposal_from_finite_state(tmp_path):
    """Author docstring claimed MCMC NaN-rejection coverage without writing a test."""
    alg = BasicBayesMCMCAlgorithm(_make_sampler_conf(tmp_path, 'mh'))
    first = alg.start_run()
    nxt = alg.got_result(_res(first[0], 1.0))
    assert alg.accepted == 1
    assert np.isfinite(alg.ln_current_P[0])
    alg.got_result(_res(nxt[0], np.nan))
    assert alg.accepted == 1
    assert np.isfinite(alg.ln_current_P[0])


def test_dream_single_try_rejects_nan_proposal_from_finite_state(tmp_path):
    alg = DreamAlgorithm(_make_sampler_conf(tmp_path, 'dream'))
    first = alg.start_run()
    for ps in first:
        nxt = alg.got_result(_res(ps, 1.0))
    assert alg.acceptances[0] == 1
    alg.got_result(_res(nxt[0], np.nan))
    assert alg.acceptances[0] == 1
    assert np.isfinite(alg.ln_current_P[0])


# =============================================================================
# Confirmed bugs / regressions (fixed and verified)
# =============================================================================


def test_regression_build_mutant_param_set_broken_by_uniform_require_finite():
    ps = PSet([FreeParameter('k1', 'uniform_var', 0.1, 10.0, value=1.0)])
    mut = MutationSet([Mutation('k1', '*', 2.0)], '_mut')
    mut_ps = _build_mutant_param_set(ps, mut)
    assert mut_ps['k1'] == pytest.approx(2.0)


def test_regression_bngl_get_mutant_model_broken_by_uniform_require_finite():
    model = BNGLModel.__new__(BNGLModel)
    model.param_set = PSet([FreeParameter('k1', 'uniform_var', 0.1, 10.0, value=1.0)])
    model.copy_with_param_set = lambda ps: ps
    mut = MutationSet([Mutation('k1', '*', 2.0)], '_mut')
    mut_ps = model._get_mutant_model(mut)
    assert mut_ps['k1'] == pytest.approx(2.0)


def test_uniform_width_overflow_refused():
    with pytest.raises(PybnfError):
        Uniform(-1e308, 1e308)


@pytest.mark.parametrize('dist', ['uniform', 'log-uniform'])
@pytest.mark.parametrize('lb,ub', [(np.nan, 10.0), (0.5, np.nan), (np.nan, np.nan)])
def test_petab_nan_bounds_with_uniform_prior_refused(dist, lb, ub):
    row = PetabParameterRow('p', True, lower_bound=lb, upper_bound=ub,
                            prior_distribution=dist, prior_parameters=(1.0, 5.0))
    with pytest.raises(PybnfError):
        free_parameter_from_row(row)


@pytest.mark.parametrize('fields', [
    {'initial_value': 'nan'},
    {'initial_value': 'inf'},
    {'parameter_scale': 'log10', 'initial_value': 'nan'},
    {'parameter_scale': 'log10', 'initial_value': 'inf'},
])
def test_parameter_record_non_finite_initial_value_refused(fields):
    with pytest.raises(PybnfError):
        free_parameter_from_record('k', fields, 'prior')


def test_basic_mcmc_iter0_nan_does_not_crash_with_attribute_error(tmp_path):
    alg = BasicBayesMCMCAlgorithm(_make_sampler_conf(tmp_path, 'mh'))
    first = alg.start_run()
    # Should either raise a clear PybnfError or handle gracefully, never AttributeError on None.
    with pytest.raises(PybnfError):
        alg.got_result(_res(first[0], np.nan))


def test_basic_mcmc_minus_inf_to_minus_inf_not_accepted_via_nan_diff(tmp_path):
    alg = BasicBayesMCMCAlgorithm(_make_sampler_conf(tmp_path, 'mh'))
    first = alg.start_run()
    nxt = alg.got_result(_res(first[0], np.inf))
    assert alg.accepted == 1
    alg.got_result(_res(nxt[0], np.inf))
    assert alg.accepted == 1


def test_pt_replica_exchange_rejects_nan_state(tmp_path):
    alg = BasicBayesMCMCAlgorithm(
        _make_sampler_conf(tmp_path, 'pt', ['beta_range = 0.5 1.0\n', 'exchange_every = 2\n']))
    first = alg.start_run()
    for i, ps in enumerate(first):
        alg.current_pset[i] = ps
        alg.ln_current_P[i] = np.nan if i == 0 else -1.0
    alg.replica_exchange()
    assert not np.isnan(alg.ln_current_P[-1])


def test_dream_single_try_minus_inf_to_minus_inf_not_accepted_via_nan_diff(tmp_path):
    alg = DreamAlgorithm(_make_sampler_conf(tmp_path, 'dream'))
    first = alg.start_run()
    for ps in first:
        nxt = alg.got_result(_res(ps, np.inf))
    assert alg.acceptances[0] == 1
    alg.got_result(_res(nxt[0], np.inf))
    assert alg.acceptances[0] == 1


def test_multitry_dream_mt_accept_rejects_nan_reference(tmp_path):
    alg = DreamAlgorithm(_make_sampler_conf(tmp_path, 'dream', ['n_try = 2\n']))
    first = alg.start_run()
    for ps in first:
        trials = alg.got_result(_res(ps, 1.0))
    c0_trials = [p for p in trials if 'run0try' in p.name]
    refs = []
    for t in c0_trials:
        refs.extend(alg.got_result(_res(t, 50.0)))
    assert len(refs) == 1
    alg.got_result(_res(refs[0], np.nan))
    assert alg.acceptances[0] == 1


def test_multitry_dream_mixed_finite_and_nan_trials_handled(tmp_path):
    alg = DreamAlgorithm(_make_sampler_conf(tmp_path, 'dream', ['n_try = 2\n']))
    first = alg.start_run()
    for ps in first:
        trials = alg.got_result(_res(ps, 1.0))
    c0_trials = [p for p in trials if 'run0try' in p.name]
    alg.got_result(_res(c0_trials[0], 1.0))
    refs = alg.got_result(_res(c0_trials[1], np.nan))
    assert isinstance(refs, list)


def test_adaptive_mcmc_rejects_nan_proposals(tmp_path):
    alg = Adaptive_MCMC(_make_sampler_conf(tmp_path, 'am', ['adaptive = 2\n']))
    first = alg.start_run()
    for ps in first:
        nxt = alg.got_result(_res(ps, np.nan))
    acc_after_init = alg.acceptances
    for ps in nxt:
        alg.got_result(_res(ps, np.nan))
    assert alg.acceptances == acc_after_init


def test_adaptive_mcmc_single_nan_during_adaptation_does_not_poison_diff(tmp_path):
    alg = Adaptive_MCMC(_make_sampler_conf(tmp_path, 'am', ['adaptive = 2\n']))
    gen = alg.start_run()
    for _ in range(4):
        next_gen = []
        for ps in gen:
            res = alg.got_result(_res(ps, 1.0))
            if isinstance(res, list):
                next_gen.extend(res)
        gen = next_gen
    assert np.isfinite(alg.diff[0])
    for i, ps in enumerate(gen):
        alg.got_result(_res(ps, np.nan if i == 0 else 1.0))
    assert np.isfinite(alg.diff[0])


def test_simulated_annealing_rejects_nan_score(tmp_path):
    alg = SimulatedAnnealing(
        _make_sampler_conf(tmp_path, 'sa', ['cooling = 0.1\n', 'beta_max = 10.0\n']))
    first = alg.start_run()
    nxt = alg.got_result(_res(first[0], 1.0))
    assert alg.accepted == 1
    alg.got_result(_res(nxt[0], np.nan))
    assert alg.accepted == 1
    assert np.isfinite(alg.current_score[0])
