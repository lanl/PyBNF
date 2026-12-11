"""A bound at a prior's own support truncates nothing (lanl/PyBNF#1090).

ADR-0047 names ``lower: 0, upper: inf`` on a positive-support family the explicit spelling of
the untruncated prior, equivalent to omitting both bounds, and its #711 amendment says a
support wall is not a truncation. ``FreeParameter`` used to decide "truncated" by asking
whether a declared bound was finite, so ``lower: 0`` on a gamma built a ``TruncatedPrior``.
The density was unchanged (the truncated mass is 1), but ``has_bounded_support`` was true:
the start-point optimizers took the parameter as a box and the Latin hypercube seeded it,
where the equivalent omit-both declaration is refused by those optimizers and drawn from its
prior. PEtab writes both declarations as ``0``/``inf`` and reads that back as the untruncated
prior, so an export and import turned the one into the other.

Expected values come from:

* **each family's support, typed by hand** (``[0, inf)`` for the positive families,
  ``[0, 1]`` for beta, the whole line for normal), and the bounds written in each test;
* **the ADR-0047 amendment's rule** for which declared bounds truncate: a bound strictly
  inside the support does; one at or beyond it does not, except on a family whose support is
  a finite interval (beta), where a declared bound closes the finite box it states;
* **scipy.stats densities** built from the same numbers, for the truncated density
  ``pdf(x) / (cdf(hi) - cdf(lo))`` where a wall does lie inside the support.

None comes from PyBNF's own output.
"""
import math

import pytest
from scipy import stats

from pybnf.config import Configuration
from pybnf.petab.parameters import free_parameter_from_row, petab_parameter_row
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter

INF = math.inf

# The families whose support is the half-line [0, inf): family base, p1, p2, the support in
# theta (typed by hand), and the same prior in scipy, from the parametrization each family's
# module documents. Beta, whose support is the finite interval [0, 1], is tested on its own.
_POSITIVE = [
    ('gamma', 2.0, 1.0, (0.0, INF), stats.gamma(2.0, scale=1.0)),
    ('exponential', 1.5, None, (0.0, INF), stats.expon(scale=1.5)),
    ('chisquare', 3.0, None, (0.0, INF), stats.chi2(3.0)),
    ('rayleigh', 1.5, None, (0.0, INF), stats.rayleigh(scale=1.5)),
    ('weibull', 2.0, 1.0, (0.0, INF), stats.weibull_min(2.0, scale=1.0)),
    ('inv_gamma', 3.0, 1.0, (0.0, INF), stats.invgamma(3.0, scale=1.0)),
    ('half_normal', 1.0, None, (0.0, INF), stats.halfnorm(scale=1.0)),
    ('half_cauchy', 1.0, None, (0.0, INF), stats.halfcauchy(scale=1.0)),
]
_IDS = [case[0] for case in _POSITIVE]
# The families the PEtab exporter carries (ADR-0038); the others have no PEtab prior.
_PETAB = ['gamma', 'exponential', 'chisquare', 'rayleigh']

_BOX_OPTIMIZERS = ['cmaes', 'sim', 'powell']


def _points(dist, support):
    """The 10th, 50th and 90th percentiles, kept inside the support."""
    lo, hi = support
    return [x for x in (float(dist.ppf(q)) for q in (0.1, 0.5, 0.9)) if lo < x < hi]


def _assert_untruncated(fp, support, dist):
    lo, hi = support
    assert not fp.has_bounded_support
    assert not fp.has_bounded_initialization
    # The support is still the reflecting wall (#711): that part does not change.
    assert (fp.bounded, fp.lower_bound, fp.upper_bound) == (True, lo, hi)
    for x in _points(dist, support):
        # 1e-12 relative: both sides evaluate the same closed form.
        assert math.exp(fp.prior_logpdf(x)) == pytest.approx(dist.pdf(x), rel=1e-12)


# --------------------------------------------------------------------------- #
# FreeParameter: bounds at (or beyond) the support build the untruncated prior
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('base, p1, p2, support, dist', _POSITIVE, ids=_IDS)
def test_bounds_at_the_support_build_the_untruncated_prior(base, p1, p2, support, dist):
    fp = FreeParameter('k', f'{base}_var', p1, p2, lb=support[0], ub=support[1])
    _assert_untruncated(fp, support, dist)
    # The declared numbers are kept as written, so the exporter writes them back.
    assert (fp.trunc_lb, fp.trunc_ub) == support


@pytest.mark.parametrize('lb', [-INF, -5.0], ids=['minus_inf', 'below_the_floor'])
@pytest.mark.parametrize('base, p1, p2, support, dist', _POSITIVE, ids=_IDS)
def test_lower_bound_below_the_floor_truncates_nothing(base, p1, p2, support, dist, lb):
    # Direct construction and the PEtab importer do not go through the record's graded
    # rule, so a bound below the floor can reach the constructor; it cuts no mass either.
    fp = FreeParameter('k', f'{base}_var', p1, p2, lb=lb, ub=support[1])
    _assert_untruncated(fp, support, dist)


@pytest.mark.parametrize('base, p1, p2, support, dist', _POSITIVE, ids=_IDS)
def test_log_scale_floor_truncates_nothing(base, p1, p2, support, dist):
    # On a log10 scale the u-floor 0 is theta = 10**0 = 1, the floor the record's graded rule
    # measures a written 'lower' against.
    lo, hi = 10.0 ** support[0], 10.0 ** support[1]
    fp = FreeParameter('k', f'log{base}_var', p1, p2, lb=lo, ub=hi)
    assert not fp.has_bounded_support and not fp.has_bounded_initialization
    assert (fp.lower_bound, fp.upper_bound) == (lo, hi)


# --------------------------------------------------------------------------- #
# A wall inside the support still truncates, with the renormalized density
# --------------------------------------------------------------------------- #
_INSIDE = [
    # keyword, p1, p2, lb, ub, scipy prior, and the box the density lives on
    ('gamma_var', 2.0, 1.0, 0.0, 3.0, stats.gamma(2.0, scale=1.0)),
    ('exponential_var', 1.5, None, 0.5, INF, stats.expon(scale=1.5)),
    ('beta_var', 2.0, 3.0, 0.25, 1.0, stats.beta(2.0, 3.0)),
    # The control: 0 is inside a normal's support, so 'lower: 0' is a real wall there.
    ('normal_var', 0.0, 1.0, 0.0, INF, stats.norm(0.0, 1.0)),
]


@pytest.mark.parametrize('keyword, p1, p2, lb, ub, dist', _INSIDE,
                         ids=[f'{c[0]}_{c[3]}_{c[4]}' for c in _INSIDE])
def test_a_wall_inside_the_support_still_truncates(keyword, p1, p2, lb, ub, dist):
    fp = FreeParameter('k', keyword, p1, p2, lb=lb, ub=ub)
    assert fp.has_bounded_support and fp.has_bounded_initialization
    mass = dist.cdf(ub) - dist.cdf(lb)
    assert mass < 1.0          # the wall does cut mass, so the test can tell the two apart
    lo = max(lb, float(dist.ppf(0.0)))
    for x in _points(dist, (lo, ub)):
        # 1e-9 relative: the mass is a difference of two CDFs, a few ulps each.
        assert math.exp(fp.prior_logpdf(x)) == pytest.approx(dist.pdf(x) / mass, rel=1e-9)


# --------------------------------------------------------------------------- #
# The configuration: a record with support bounds is the omit-both record
# --------------------------------------------------------------------------- #
def _record(fields):
    c = object.__new__(Configuration)
    return c._free_parameter_from_record('k', fields, 'prior')


_GAMMA = {'prior': 'gamma', 'shape': '2', 'scale': '1'}


@pytest.mark.parametrize('bounds', [{'lower': '0', 'upper': 'inf'},
                                    {'lower': '-inf', 'upper': 'inf'}],
                         ids=['zero_inf', 'minus_inf_inf'])
@pytest.mark.parametrize('fit_type', _BOX_OPTIMIZERS)
def test_box_optimizer_refuses_support_bounds_and_says_why(fit_type, bounds):
    fp = _record({**_GAMMA, **bounds})
    with pytest.raises(PybnfError, match='bounded prior') as exc:
        object.__new__(Configuration)._check_variable_keyword_combination(fit_type, [fp])
    assert "Parameter(s) k declare 'lower:'/'upper:' at or beyond the prior's own support" \
        in exc.value.message
    assert 'truncates nothing' in exc.value.message


@pytest.mark.parametrize('fit_type', _BOX_OPTIMIZERS)
def test_box_optimizer_refuses_omitted_bounds_without_the_support_note(fit_type):
    # The note is about bounds the record declares; a record without any gets the plain
    # refusal it always got.
    with pytest.raises(PybnfError, match='bounded prior') as exc:
        object.__new__(Configuration)._check_variable_keyword_combination(
            fit_type, [_record(dict(_GAMMA))])
    assert 'truncates nothing' not in exc.value.message


@pytest.mark.parametrize('fit_type', _BOX_OPTIMIZERS)
def test_box_optimizer_accepts_a_wall_inside_the_support(fit_type):
    fp = _record({**_GAMMA, 'lower': '0', 'upper': '3'})
    object.__new__(Configuration)._check_variable_keyword_combination(fit_type, [fp])


@pytest.mark.parametrize('fit_type', ['de', 'dream'])
def test_population_methods_take_either_spelling(fit_type):
    for fields in (dict(_GAMMA), {**_GAMMA, 'lower': '0', 'upper': 'inf'}):
        object.__new__(Configuration)._check_variable_keyword_combination(
            fit_type, [_record(fields)])


# --------------------------------------------------------------------------- #
# PEtab: the record and its exported row build the same free parameter
# --------------------------------------------------------------------------- #
_RECORD_FIELDS = {
    'gamma': {'prior': 'gamma', 'shape': '25', 'scale': '0.01'},
    'exponential': {'prior': 'exponential', 'scale': '0.25'},
    'chisquare': {'prior': 'chisquare', 'dof': '3'},
    'rayleigh': {'prior': 'rayleigh', 'scale': '0.3'},
}


@pytest.mark.parametrize('base', _PETAB)
def test_support_bounds_survive_export_and_import(base):
    fp = _record({**_RECORD_FIELDS[base], 'lower': '0', 'upper': 'inf'})
    row = petab_parameter_row(fp)
    assert (row.lower_bound, row.upper_bound) == (0.0, INF)
    back = free_parameter_from_row(row)
    assert back.type == f'{base}_var'
    for attr in ('has_bounded_support', 'has_bounded_initialization', 'bounded',
                 'lower_bound', 'upper_bound'):
        assert getattr(back, attr) == getattr(fp, attr), attr
    assert Configuration._declaration_kind(back) == Configuration._declaration_kind(fp) \
        == 'unbounded'


@pytest.mark.parametrize('base', _PETAB)
def test_a_wall_inside_the_support_survives_export_and_import(base):
    fp = _record({**_RECORD_FIELDS[base], 'lower': '0', 'upper': '2'})
    back = free_parameter_from_row(petab_parameter_row(fp))
    assert fp.has_bounded_support and back.has_bounded_support
    assert (back.trunc_lb, back.trunc_ub) == (0.0, 2.0)
    assert Configuration._declaration_kind(back) == Configuration._declaration_kind(fp) == 'box'


# --------------------------------------------------------------------------- #
# Beta: a finite support, so a declared bound closes the finite box it states
# --------------------------------------------------------------------------- #
_BETA = stats.beta(2.0, 3.0)


@pytest.mark.parametrize('lb, ub', [(0.0, 1.0), (-5.0, 5.0)], ids=['at_support', 'beyond'])
def test_beta_with_declared_bounds_is_the_finite_box(lb, ub):
    fp = FreeParameter('k', 'beta_var', 2.0, 3.0, lb=lb, ub=ub)
    assert fp.has_bounded_support and fp.has_bounded_initialization
    assert not fp.declared_bounds_cut_nothing
    assert (fp.bounded, fp.lower_bound, fp.upper_bound) == (True, 0.0, 1.0)
    for x in _points(_BETA, (0.0, 1.0)):
        # The box is the whole support, so the retained mass is 1 and the density is scipy's.
        assert math.exp(fp.prior_logpdf(x)) == pytest.approx(_BETA.pdf(x), rel=1e-12)


def test_beta_with_no_bounds_is_still_not_a_box():
    # Unchanged by #1090: the omit-both beta is walled at [0, 1] but is not a box.
    fp = FreeParameter('k', 'beta_var', 2.0, 3.0)
    assert not fp.has_bounded_support and not fp.declared_bounds_cut_nothing
    assert (fp.bounded, fp.lower_bound, fp.upper_bound) == (True, 0.0, 1.0)


def test_log_beta_with_declared_bounds_is_the_finite_box():
    # u-support [0, 1] is theta [10**0, 10**1] = [1, 10].
    fp = FreeParameter('k', 'logbeta_var', 2.0, 3.0, lb=1.0, ub=10.0)
    assert fp.has_bounded_support and (fp.lower_bound, fp.upper_bound) == (1.0, 10.0)


@pytest.mark.parametrize('fit_type', _BOX_OPTIMIZERS)
def test_box_optimizer_accepts_a_beta_record_at_its_support(fit_type):
    fp = _record({'prior': 'beta', 'alpha': '2', 'beta': '3', 'lower': '0', 'upper': '1'})
    object.__new__(Configuration)._check_variable_keyword_combination(fit_type, [fp])


# --------------------------------------------------------------------------- #
# The other refusals that meet support bounds say what the record declared
# --------------------------------------------------------------------------- #
def _profile_refusal(fp):
    from pybnf.algorithms.optimizers.profile_likelihood import ProfileLikelihoodAlgorithm as ProfileLikelihood
    alg = object.__new__(ProfileLikelihood)
    alg.variables = [fp]
    with pytest.raises(PybnfError, match='profile_likelihood needs a bounded box') as exc:
        alg._require_bounded_parameters()
    return exc.value.message


def test_profile_likelihood_refusal_says_support_bounds_truncate_nothing():
    message = _profile_refusal(_record({**_GAMMA, 'lower': '0', 'upper': 'inf'}))
    assert "Parameter(s) k declare 'lower:'/'upper:' at or beyond the prior's own support" \
        in message


def test_profile_likelihood_refusal_has_no_note_without_declared_bounds():
    assert 'truncates nothing' not in _profile_refusal(_record(dict(_GAMMA)))


def test_profile_likelihood_takes_a_wall_inside_the_support():
    from pybnf.algorithms.optimizers.profile_likelihood import ProfileLikelihoodAlgorithm as ProfileLikelihood
    alg = object.__new__(ProfileLikelihood)
    alg.variables = [_record({**_GAMMA, 'lower': '0', 'upper': '3'})]
    alg._require_bounded_parameters()


def test_initialization_bounds_refusal_describes_the_declared_bounds():
    # The record declared bounds, so the refusal describes them in its own numbers, rather
    # than saying it declares none. The half-line [0, inf) has no width to draw over.
    with pytest.raises(PybnfError) as exc:
        FreeParameter('k', 'gamma_var', 2.0, 1.0, lb=0.0, ub=INF,
                      initialization_distribution='bounds')
    assert 'its bounds are lower 0.0, upper inf -- open above' in exc.value.message
    assert 'declares no bounds' not in exc.value.message


@pytest.mark.parametrize('fields, sampled_in', [
    ({'prior': 'normal', 'mean': '0', 'sd': '1', 'lower': '-inf', 'upper': 'inf'}, None),
    ({'prior': 'normal', 'parameter_scale': 'log10', 'mean': '0', 'sd': '1',
      'lower': '0', 'upper': 'inf'}, 'log10'),
    ({'prior': 'normal', 'parameter_scale': 'ln', 'mean': '0', 'sd': '1',
      'lower': '0', 'upper': 'inf'}, 'ln'),
], ids=['normal_-inf_inf', 'log10normal_0_inf', 'lnnormal_0_inf'])
def test_initialization_refusal_of_bounds_open_on_both_sides_asks_for_both(fields, sampled_in):
    # Each record is open on both sides in u: -inf and inf, or (log scale) a lower bound of 0,
    # which is u = -inf. So there is no half-line, and a finite 'upper:' alone is not a box.
    c = object.__new__(Configuration)
    with pytest.raises(PybnfError) as exc:
        c._free_parameter_from_record('k', dict(fields), 'bounds')
    text = exc.value.message
    assert 'open on both sides' in text and 'half-line' not in text
    assert "finite 'lower:' and 'upper:' bounds" in text
    if sampled_in:
        assert f'sampled in {sampled_in}' in text
    # Following the hint (finite positive numbers on both sides) gives a box to draw over.
    fp = c._free_parameter_from_record('k', {**fields, 'lower': '0.5', 'upper': '2'}, 'bounds')
    assert fp.has_bounded_initialization
