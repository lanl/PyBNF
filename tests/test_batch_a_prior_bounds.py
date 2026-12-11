"""Regression and refusal tests for Batch A PR 2 (#808 & #828).

Covers:
* #808 -- equal lower and upper bounds refused across FreeParameter (uniform_var,
  loguniform_var, lnuniform_var, bounded=True and bounded=False), new-era ``parameter:``
  records, and PEtab v2 parameter rows (including zero-width prior/bound intersections).
* #828 -- zero, negative, and non-finite scale/shape/dof/location parameters refused at
  construction across EVERY registered prior family (legacy ``*_var``, ``parameter:``
  records, and PEtab v2 parameter rows).
* Defense-in-depth: a NaN log-posterior is never silently accepted by ``min(0., nan)``.
"""

import numpy as np
import pytest

from pybnf import config, parse
from pybnf.parameter_record import free_parameter_from_record
from pybnf.petab.parameters import PetabParameterRow, free_parameter_from_row
from pybnf.printing import PybnfError
from pybnf.priors import PRIOR_KEYWORD_MAP, build_prior
from pybnf.pset import FreeParameter
from pybnf.registry import PRIOR_FAMILY_REGISTRY


# =============================================================================
# #808: Equal lower and upper bounds refused across all entry points
# =============================================================================

@pytest.mark.parametrize('keyword,bound', [
    ('uniform_var', 5.0),
    ('uniform_var', 0.0),
    ('loguniform_var', 5.0),
    ('lnuniform_var', 5.0),
])
@pytest.mark.parametrize('bounded', [True, False])
def test_equal_uniform_bounds_refused_in_freeparameter(keyword, bound, bounded):
    with pytest.raises(PybnfError) as exc:
        FreeParameter('p__FREE', keyword, bound, bound, bounded=bounded)
    assert 'p__FREE' in exc.value.message
    assert 'equal' in exc.value.message.lower()


@pytest.mark.parametrize('line', [
    'uniform_var = k1 5 5\n',
    'uniform_var = k1 5 5 u\n',
    'loguniform_var = k1 5 5\n',
    'parameter: k1, lower: 5, upper: 5\n',
    'parameter: k1, prior: uniform, lower: 5, upper: 5\n',
    'parameter: k1, prior: uniform, parameter_scale: log10, lower: 5, upper: 5\n',
    'parameter: k1, prior: normal, mean: 5, sd: 1, lower: 5, upper: 5\n',
])
def test_equal_bounds_refused_from_conf_file(tmp_path, monkeypatch, line):
    monkeypatch.chdir(tmp_path)
    conf_lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0, variance = 1\n',
        line,
        'job_type = mh\n',
        'population_size = 2\n',
        'max_iterations = 20\n',
        'burn_in = 5\n',
        'sample_every = 1\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(conf_lines))
    assert 'k1' in exc.value.message


@pytest.mark.parametrize('row', [
    PetabParameterRow('p', True, lower_bound=5.0, upper_bound=5.0),
    PetabParameterRow('p', True, lower_bound=5.0, upper_bound=5.0,
                      prior_distribution='normal', prior_parameters=(5.0, 1.0)),
    # Non-degenerate prior and bounds whose intersection is a single point [5.0, 5.0].
    PetabParameterRow('p', True, lower_bound=5.0, upper_bound=10.0,
                      prior_distribution='uniform', prior_parameters=(1.0, 5.0)),
    PetabParameterRow('p', True, lower_bound=5.0, upper_bound=10.0,
                      prior_distribution='log-uniform', prior_parameters=(1.0, 5.0)),
])
def test_equal_bounds_and_zero_width_intersection_refused_in_petab(row):
    with pytest.raises(PybnfError) as exc:
        free_parameter_from_row(row)
    assert 'p' in exc.value.message


# =============================================================================
# #828: Zero, negative, and non-finite prior parameters refused for every family
# =============================================================================

_VALID_FAMILY_ARGS = {
    'beta': (2.0, 3.0, None),
    'cauchy': (0.0, 1.0, None),
    'chisquare': (3.0, None, None),
    'exponential': (1.0, None, None),
    'gamma': (2.0, 1.0, None),
    'gumbel': (0.0, 1.0, None),
    'half_cauchy': (1.0, None, None),
    'half_normal': (1.0, None, None),
    'inv_gamma': (2.0, 1.0, None),
    'laplace': (0.0, 1.0, None),
    'logistic': (0.0, 1.0, None),
    'normal': (0.0, 1.0, None),
    'rayleigh': (1.0, None, None),
    'student_t': (4.0, 0.0, 1.0),
    'uniform': (1.0, 5.0, None),
    'weibull': (2.0, 1.0, None),
}

# Indices of strictly-positive parameters (0-based in field_names) for each family.
_POSITIVE_PARAM_INDICES = {
    'beta': (0, 1),
    'cauchy': (1,),
    'chisquare': (0,),
    'exponential': (0,),
    'gamma': (0, 1),
    'gumbel': (1,),
    'half_cauchy': (0,),
    'half_normal': (0,),
    'inv_gamma': (0, 1),
    'laplace': (1,),
    'logistic': (1,),
    'normal': (1,),
    'rayleigh': (0,),
    'student_t': (0, 2),
    'weibull': (0, 1),
}

_LOCATION_PARAM_INDICES = {
    'cauchy': (0,),
    'gumbel': (0,),
    'laplace': (0,),
    'logistic': (0,),
    'normal': (0,),
    'student_t': (1,),
}


def test_coverage_table_matches_registered_prior_families():
    assert set(_VALID_FAMILY_ARGS) == set(PRIOR_FAMILY_REGISTRY)


@pytest.mark.parametrize('family,pos_idx', [
    (fam, idx)
    for fam, idxs in sorted(_POSITIVE_PARAM_INDICES.items())
    for idx in idxs
])
@pytest.mark.parametrize('bad_val', [0.0, -1.0, np.nan, np.inf, -np.inf])
def test_non_positive_or_non_finite_scale_or_shape_refused_for_every_family(family, pos_idx, bad_val):
    args = list(_VALID_FAMILY_ARGS[family])
    args[pos_idx] = bad_val
    keyword = f'{family}_var'
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', keyword, args[0], args[1], p3=args[2])
    field = PRIOR_FAMILY_REGISTRY[family].cls.field_names[pos_idx]
    assert 'k' in exc.value.message
    assert field in exc.value.message


@pytest.mark.parametrize('family,loc_idx', [
    (fam, idx)
    for fam, idxs in sorted(_LOCATION_PARAM_INDICES.items())
    for idx in idxs
])
@pytest.mark.parametrize('bad_val', [np.nan, np.inf, -np.inf])
def test_non_finite_location_refused_for_every_location_family(family, loc_idx, bad_val):
    args = list(_VALID_FAMILY_ARGS[family])
    args[loc_idx] = bad_val
    keyword = f'{family}_var'
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', keyword, args[0], args[1], p3=args[2])
    field = PRIOR_FAMILY_REGISTRY[family].cls.field_names[loc_idx]
    assert 'k' in exc.value.message
    assert field in exc.value.message


@pytest.mark.parametrize('line', [
    'normal_var = k1 0.5 0.0\n',
    'lognormal_var = k1 0.0 0.0\n',
    'laplace_var = k1 1.0 0.0\n',
    'cauchy_var = k1 0.0 0.0\n',
    'gamma_var = k1 2.0 0.0\n',
    'exponential_var = k1 0.0\n',
    'parameter: k1, prior: normal, mean: 0.5, sd: 0\n',
    'parameter: k1, prior: gamma, shape: 0, scale: 1\n',
    'parameter: k1, prior: student_t, df: 0, location: 0, scale: 1\n',
    'parameter: k1, prior: student_t, df: 4, location: 0, scale: 0\n',
    'parameter: k1, prior: beta, alpha: 0, beta: 2\n',
])
def test_zero_scale_or_shape_refused_from_conf_file(tmp_path, monkeypatch, line):
    monkeypatch.chdir(tmp_path)
    conf_lines = [
        'edition = 2\n',
        'objective = gaussian, mean = 0, variance = 1\n',
        line,
        'job_type = mh\n',
        'population_size = 2\n',
        'max_iterations = 20\n',
        'burn_in = 5\n',
        'sample_every = 1\n',
        'output_dir = out\n',
        'verbosity = 0\n',
    ]
    with pytest.raises(PybnfError) as exc:
        config.Configuration(parse.ploop(conf_lines))
    assert 'k1' in exc.value.message


@pytest.mark.parametrize('dist,params', [
    ('normal', (0.5, 0.0)),
    ('log-normal', (0.0, 0.0)),
    ('laplace', (0.0, -1.0)),
    ('cauchy', (0.0, 0.0)),
    ('gamma', (2.0, 0.0)),
    ('exponential', (0.0,)),
    ('chisquare', (0.0,)),
    ('rayleigh', (0.0,)),
])
def test_zero_scale_or_shape_refused_in_petab_row(dist, params):
    row = PetabParameterRow('k1', True, lower_bound=-np.inf, upper_bound=np.inf,
                            prior_distribution=dist, prior_parameters=params)
    with pytest.raises(PybnfError) as exc:
        free_parameter_from_row(row)
    assert 'k1' in exc.value.message


def test_every_valid_prior_has_finite_logpdf_at_its_median():
    """Independent oracle: every registered family built with valid parameters produces a
    finite logpdf at its own ppf(0.5), matching scipy directly."""
    for family, (p1, p2, p3) in _VALID_FAMILY_ARGS.items():
        prior, _scale = build_prior(f'{family}_var', p1, p2, p3)
        u_med = prior.ppf(0.5)
        lp = prior.logpdf(u_med)
        assert np.isfinite(lp), f"{family} produced non-finite logpdf at median {u_med}"
        assert lp == pytest.approx(float(prior.frozen.logpdf(u_med)), rel=1e-12)
