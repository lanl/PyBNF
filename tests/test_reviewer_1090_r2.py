"""Second reviewer's tests for the fix of lanl/PyBNF#1090, at its second commit (25f4dc9f): a
bound at a prior's own support is not a truncation, except on beta, whose declared finite
bound still is one.

Written by the second reviewer, not the author. Every expected value comes from one of:

* **each family's support, typed by hand** into ``_FAMILIES`` (``[0, inf)`` for the eight
  positive families, ``[0, 1]`` for beta, the whole line for the six others), and the bounds
  typed into each case.
* **the rule main fdd5f455 used, as the issue quotes it** ("``truncated = np.isfinite(lo_u) or
  np.isfinite(hi_u)``"), retyped here with ``math.isfinite``. The second commit's message says
  that on a finite-support family any declared finite bound truncates "as before #1090", so
  for beta this old rule is the expected value.
* **the rule ADR-0047's #1090 amendment states** for the other families: "A side now truncates
  only where its bound lies strictly inside the support", applied to the hand-typed supports.
* **scipy.stats**, built here from the same numbers: the truncated density
  ``pdf(u) / (cdf(hi) - cdf(lo))``, the inverse CDF ``ppf(cdf(lo) + q * Z)``, the retained
  mass ``cdf(hi) - cdf(lo)``, and a Kolmogorov-Smirnov test of seeded draws.
* **a hand calculation**: a uniform draw over ``[0, 5]`` at quantile ``q`` is ``5 q``;
  ``10 ** u`` and ``exp(u)`` for the log forms.
* **ADR-0118's list of start-point optimizers**, typed by hand.
* **the issue's expectation** that a declaration and its PEtab export and import are the same
  job: where two PyBNF objects are compared with each other, the expected relation (equality)
  is the issue's, not a value PyBNF produced.
* **libpetab-python** (``Problem.from_yaml``, ``Parameter.prior_dist``) reading an exported
  row, compared with the scipy density.
* **each refusal's own words, checked against the declaration it names**: a message that calls
  the region "a half-line", or a hint that names the side to close, is compared with the
  record the test wrote, and the hint is followed to see whether it is enough.
* **ADR-0047's grammar section** ("you cannot say half a thing by leaving one side blank, only
  by writing its infinity") and the record's own warning ("interpreting as open above at the
  ceiling"), for what ``lower: -inf, upper: inf`` says.

None comes from PyBNF's own output.

Adapted by the author after the review, for the third commit of the fix: that commit answers
the two findings on the ``initialization_distribution = bounds`` refusal, so their ``xfail``
markers are removed and the tests are otherwise unchanged. The finding on a beta written
``lower: -inf, upper: inf`` is left as an ``xfail``: main does the same, and the fix keeps
main's behaviour for beta.

The ``xfail`` tests are findings at 25f4dc9f. Each is ``strict=False`` and limited to
``raises=AssertionError``, and every import is at module level, so an import error or any
other exception fails the test instead of hiding behind the marker.
"""
import importlib.util
import math
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from .context import petab as pybnf_petab  # noqa: F401  (puts the repo root on sys.path)
from pybnf.algorithms.optimizers.profile_likelihood import ProfileLikelihoodAlgorithm
from pybnf.config import Configuration
from pybnf.petab.parameters import free_parameter_from_row, petab_parameter_row
from pybnf.printing import PybnfError
from pybnf.priors import PRIOR_KEYWORD_MAP
from pybnf.pset import FreeParameter, support_bounds_note

_REPO = Path(__file__).resolve().parents[1]
INF = math.inf

# stem: (p1, p2, p3, the same prior in scipy, the support in sampling space u typed by hand)
_FAMILIES = {
    'gamma': (2.0, 1.5, None, stats.gamma(2.0, scale=1.5), (0.0, INF)),
    'exponential': (1.5, None, None, stats.expon(scale=1.5), (0.0, INF)),
    'chisquare': (3.0, None, None, stats.chi2(3.0), (0.0, INF)),
    'rayleigh': (1.5, None, None, stats.rayleigh(scale=1.5), (0.0, INF)),
    'weibull': (2.0, 1.2, None, stats.weibull_min(2.0, scale=1.2), (0.0, INF)),
    'inv_gamma': (3.0, 1.0, None, stats.invgamma(3.0, scale=1.0), (0.0, INF)),
    'half_normal': (1.3, None, None, stats.halfnorm(scale=1.3), (0.0, INF)),
    'half_cauchy': (0.7, None, None, stats.halfcauchy(scale=0.7), (0.0, INF)),
    'beta': (2.0, 3.0, None, stats.beta(2.0, 3.0), (0.0, 1.0)),
    'normal': (0.3, 1.1, None, stats.norm(0.3, 1.1), (-INF, INF)),
    'laplace': (0.3, 1.1, None, stats.laplace(0.3, 1.1), (-INF, INF)),
    'cauchy': (0.3, 1.1, None, stats.cauchy(0.3, 1.1), (-INF, INF)),
    'logistic': (0.3, 1.1, None, stats.logistic(0.3, 1.1), (-INF, INF)),
    'gumbel': (0.3, 1.1, None, stats.gumbel_r(0.3, 1.1), (-INF, INF)),
    'student_t': (4.0, 0.3, 1.1, stats.t(4.0, 0.3, 1.1), (-INF, INF)),
}
_POSITIVE = [s for s, c in _FAMILIES.items() if c[4] == (0.0, INF)]

# keyword prefix: (u -> theta, theta -> u)
_SCALES = {
    '': (lambda u: u, lambda t: t),
    'log': (lambda u: 10.0 ** u, math.log10),
    'ln': (math.exp, math.log),
}
# ADR-0118: "start_from_box: ['cmaes', 'gntr', 'lbfgs', 'ms', 'powell', 'sim', 'trf']".
_START_POINT_OPTIMIZERS = ['cmaes', 'gntr', 'lbfgs', 'ms', 'powell', 'sim', 'trf']

_GAMMA = {'prior': 'gamma', 'shape': '2', 'scale': '1.5'}
_NORMAL = {'prior': 'normal', 'mean': '0.3', 'sd': '1.1'}
_LOGNORMAL = {**_NORMAL, 'parameter_scale': 'log10'}
_BETA = {'prior': 'beta', 'alpha': '2', 'beta': '3'}


def _theta(prefix, u):
    """A u-space bound as the theta the constructor takes (an open lower side on a log scale
    is theta 0, ADR-0047: "Open-below is ``lower: 0``")."""
    if u is None:
        return None
    if u == -INF:
        return -INF if prefix == '' else 0.0
    if u == INF:
        return INF
    return _SCALES[prefix][0](u)


def _u(prefix, theta, open_value):
    if theta is None:
        return open_value
    if prefix and theta <= 0.0:
        return -INF
    if theta in (INF, -INF):
        return theta
    return _SCALES[prefix][1](theta)


def _record(fields, name='k', initialization_distribution='prior'):
    c = object.__new__(Configuration)
    return c._free_parameter_from_record(name, dict(fields), initialization_distribution)


def _check(fit_type, variables):
    object.__new__(Configuration)._check_variable_keyword_combination(fit_type, variables)


def _profile_check(variables):
    pl = object.__new__(ProfileLikelihoodAlgorithm)
    pl.variables = list(variables)
    pl._require_bounded_parameters()


# --------------------------------------------------------------------------- #
# 1. The exception is for "a family whose support is a finite interval": which are they?
# --------------------------------------------------------------------------- #
def test_beta_is_the_only_non_uniform_family_with_a_finite_support():
    # Hand-typed from the catalog in docs/priors.rst: of the families that take a truncation
    # (every one but uniform, whose bounds are its parameters), only beta is finite on both
    # sides, on each of its three scales. Every keyword in the registry is built and its
    # support read, so a family added later with a finite support fails here and has to be
    # looked at under the exception.
    finite = set()
    for keyword, (family, _scale) in PRIOR_KEYWORD_MAP.items():
        if not family.has_prior or 'uniform' in keyword:
            continue
        n = len(family.field_names)
        fp = FreeParameter('k', keyword, 2.0, 1.5 if n >= 2 else None, p3=1.1 if n >= 3 else None)
        lo, hi = fp.prior_support()
        if math.isfinite(lo) and math.isfinite(hi):
            finite.add(keyword)
    assert finite == {'beta_var', 'logbeta_var', 'lnbeta_var'}


# --------------------------------------------------------------------------- #
# 2. Beta: exactly main's rule, on every scale, with bounds at, beyond and inside [0, 1]
# --------------------------------------------------------------------------- #
_BETA_LOS = [None, -INF, -1.0, 0.0, 0.2]
_BETA_HIS = [None, INF, 2.0, 1.0, 0.8]


@pytest.mark.parametrize('prefix', list(_SCALES), ids=['linear', 'log10', 'ln'])
@pytest.mark.parametrize('lo_in', _BETA_LOS)
@pytest.mark.parametrize('hi_in', _BETA_HIS)
def test_beta_truncates_exactly_as_before_1090(prefix, lo_in, hi_in):
    p1, p2, _p3, dist, (s_lo, s_hi) = _FAMILIES['beta']
    inv = _SCALES[prefix][0]
    lb, ub = _theta(prefix, lo_in), _theta(prefix, hi_in)
    lo_u, hi_u = _u(prefix, lb, -INF), _u(prefix, ub, INF)

    fp = FreeParameter('k', f'{prefix}beta_var', p1, p2, lb=lb, ub=ub)

    # main fdd5f455's rule, from the issue: a declared bound that is finite in u truncates.
    truncated = math.isfinite(lo_u) or math.isfinite(hi_u)
    assert fp.has_bounded_support is truncated
    assert fp.has_bounded_initialization is truncated
    assert Configuration._declaration_kind(fp) == ('box' if truncated else 'unbounded')
    # The note is for bounds that were written and cut nothing; on a beta that is only the
    # two explicit infinities.
    assert fp.declared_bounds_cut_nothing is ((lb is not None or ub is not None) and not truncated)

    # The box is the declared one cut to [0, 1], whether or not the prior is wrapped (#711).
    e_lo, e_hi = max(lo_u, s_lo), min(hi_u, s_hi)
    assert fp.bounded is True
    # 1e-14: a declared wall is kept as typed, and 10 ** log10(x) is an ulp or two off x.
    assert fp.lower_bound == pytest.approx(inv(e_lo), rel=1e-14, abs=0.0)
    assert fp.upper_bound == pytest.approx(inv(e_hi), rel=1e-14, abs=0.0)

    # The density and inverse CDF are scipy's beta, renormalized over the box.
    c_lo = float(dist.cdf(e_lo))
    mass = float(dist.cdf(e_hi)) - c_lo
    for q in (0.05, 0.5, 0.95):
        u = float(dist.ppf(c_lo + q * mass))
        assert fp.prior_logpdf(inv(u)) == pytest.approx(
            float(dist.logpdf(u)) - math.log(mass), rel=1e-9, abs=1e-9)
        assert fp.prior_quantile_u(q) == pytest.approx(u, rel=1e-9, abs=1e-12)
    for u_out in (e_lo - 0.25, e_hi + 0.25):
        assert fp.prior_logpdf(inv(u_out)) == -INF


@pytest.mark.parametrize('bounds', [{'lower': '0', 'upper': '1'}, {'lower': '0', 'upper': '0.8'}],
                         ids=['0_1', '0_0.8'])
def test_a_beta_box_still_draws_from_the_beta(bounds):
    # The first reviewer's draw test covered beta's support spelling; the adapted file drops
    # beta from it. A box at [0, 1] cuts nothing, so its draws are the beta's (KS against
    # scipy's CDF; one fixed seed, so 1e-4 is a regression bound, not a rate), and the Latin
    # hypercube's quantile map is the (truncated) inverse CDF.
    dist = _FAMILIES['beta'][3]
    hi = float(bounds['upper'])
    fp = _record({**_BETA, **bounds})
    rng = np.random.default_rng(1090)
    draws = np.array([fp.sample_value(rng).value for _ in range(500)])
    z = float(dist.cdf(hi))
    assert stats.kstest(draws, lambda x: dist.cdf(x) / z).pvalue > 1e-4
    assert draws.min() >= 0.0 and draws.max() <= hi
    for q in (0.1, 0.5, 0.9):
        assert fp.value_from_quantile(q).value == pytest.approx(float(dist.ppf(q * z)), rel=1e-9)


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS)
def test_beta_box_and_beta_without_bounds_part_ways_at_the_optimizers(fit_type):
    # docs/priors.rst at 25f4dc9f: "lower: 0, upper: 1 on a beta is the finite box it states";
    # ADR-0047's amendment: "the omit-both beta stays as it was ... not a box".
    _check(fit_type, [_record({**_BETA, 'lower': '0', 'upper': '1'})])
    _profile_check([_record({**_BETA, 'lower': '0', 'upper': '1'})])
    with pytest.raises(PybnfError, match='bounded prior') as exc:
        _check(fit_type, [_record(_BETA)])
    # No bounds were written, so there is nothing for the note to explain.
    assert 'truncates nothing' not in exc.value.message
    with pytest.raises(PybnfError) as exc:
        _profile_check([_record(_BETA)])
    assert 'truncates nothing' not in exc.value.message


def test_no_beta_prior_is_exported_so_no_round_trip_can_change_one():
    # The second commit's message: "No PEtab round trip is at stake: PyBNF does not export a
    # beta prior." The PEtab 2.0 table of prior distributions has no beta either.
    for prefix in _SCALES:
        for lb, ub in ((None, None), (_theta(prefix, 0.0), _theta(prefix, 1.0))):
            with pytest.raises(NotImplementedError):
                petab_parameter_row(FreeParameter('k', f'{prefix}beta_var', 2.0, 3.0, lb=lb, ub=ub))


# --------------------------------------------------------------------------- #
# 3. The new property is true of every declaration it is read for
# --------------------------------------------------------------------------- #
def _cut_cases():
    for stem, (_p1, _p2, _p3, _dist, support) in _FAMILIES.items():
        if stem == 'beta':
            continue        # section 2
        los = [None, -INF, 0.0, 0.5] if support[0] == 0.0 else [None, -INF, -1.0]
        for prefix in ('', 'log'):
            for lo in los:
                for hi in (None, INF, 3.0):
                    yield pytest.param(stem, prefix, lo, hi, id=f'{prefix}{stem}[{lo},{hi}]')


@pytest.mark.parametrize('stem, prefix, lo_in, hi_in', list(_cut_cases()))
def test_declared_bounds_cut_nothing_is_what_scipy_says_of_the_bounds(stem, prefix, lo_in, hi_in):
    p1, p2, p3, dist, _support = _FAMILIES[stem]
    lb, ub = _theta(prefix, lo_in), _theta(prefix, hi_in)
    fp = FreeParameter('k', f'{prefix}{stem}_var', p1, p2, lb=lb, ub=ub, p3=p3)
    # scipy: the prior mass the written bounds keep. 0.5, -1 and 3 are far enough inside
    # every one of these priors that a float shows the loss.
    mass = float(dist.cdf(_u(prefix, ub, INF)) - dist.cdf(_u(prefix, lb, -INF)))
    written = lb is not None or ub is not None
    assert fp.declared_bounds_cut_nothing is (written and mass == 1.0)
    # And a prior is a box exactly when its bounds do cut something.
    assert fp.has_bounded_support is (mass < 1.0)
    note = support_bounds_note([fp])
    if written and mass == 1.0:
        assert 'Parameter(s) k declare' in note
    else:
        assert note == ''


# --------------------------------------------------------------------------- #
# 4. The note's advice, followed
# --------------------------------------------------------------------------- #
_AT_SUPPORT = {
    'gamma_0_inf': ({**_GAMMA, 'lower': '0', 'upper': 'inf'}, '5'),
    'gamma_-inf_inf': ({**_GAMMA, 'lower': '-inf', 'upper': 'inf'}, '5'),
    'loggamma_1_inf': ({**_GAMMA, 'parameter_scale': 'log10', 'lower': '1', 'upper': 'inf'}, '50'),
    'lngamma_1_inf': ({**_GAMMA, 'parameter_scale': 'ln', 'lower': '1', 'upper': 'inf'}, '50'),
    'normal_-inf_inf': ({**_NORMAL, 'lower': '-inf', 'upper': 'inf'}, '5'),
    'lognormal_0_inf': ({**_LOGNORMAL, 'lower': '0', 'upper': 'inf'}, '5'),
    'student_t_-inf_inf': ({'prior': 'student_t', 'df': '4', 'location': '0.3', 'scale': '1.1',
                            'lower': '-inf', 'upper': 'inf'}, '5'),
}


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS + ['profile_likelihood'])
@pytest.mark.parametrize('case', sorted(_AT_SUPPORT))
def test_the_note_is_given_and_its_advice_makes_a_box(fit_type, case):
    fields, finite_upper = _AT_SUPPORT[case]

    def check(v):
        if fit_type == 'profile_likelihood':
            _profile_check([v])
        else:
            _check(fit_type, [v])

    with pytest.raises(PybnfError) as exc:
        check(_record(fields))
    # "A box needs at least one wall inside the support, such as a finite 'upper:'."
    assert "truncates nothing" in exc.value.message
    assert "such as a finite 'upper:'" in exc.value.message
    # Do what it says, and nothing else: the same record with a finite upper bound.
    check(_record({**fields, 'upper': finite_upper}))


# --------------------------------------------------------------------------- #
# 5. initialization_distribution = bounds: what the refusal says of the record
# --------------------------------------------------------------------------- #
def _hint_sides(exc):
    """The sides the refusal's first hint says to close."""
    fix = exc.value.hints[0]
    return {side for side in ('lower', 'upper') if f"'{side}:'" in fix}


def test_initialization_bounds_advice_is_enough_for_a_gamma_at_its_support():
    fields = {**_GAMMA, 'lower': '0', 'upper': 'inf'}
    with pytest.raises(PybnfError) as exc:
        _record(fields, initialization_distribution='bounds')
    assert 'declares no bounds' not in exc.value.message
    # The record's open side is the upper one; closing it is all it takes.
    assert _hint_sides(exc) == {'upper'}
    fp = _record({**fields, 'upper': '5'}, initialization_distribution='bounds')
    # A uniform draw over [0, 5] at quantile q is 5 q.
    assert fp.initial_value_from_quantile(0.25).value == pytest.approx(1.25, rel=1e-12)


# Was a finding at 25f4dc9f (low): the refusal called the whole line "a half-line".
def test_initialization_bounds_refusal_does_not_call_the_whole_line_a_half_line():
    with pytest.raises(PybnfError) as exc:
        _record({**_NORMAL, 'lower': '-inf', 'upper': 'inf'}, initialization_distribution='bounds')
    assert _hint_sides(exc) == {'lower', 'upper'}       # both sides are open, by the record
    assert 'half-line' not in exc.value.log_message
    assert 'declares no bounds' not in exc.value.log_message


# Was a finding at 25f4dc9f (low): the hint named only 'upper:', which is not enough on a
# log scale, where 'lower: 0' is open too.
def test_initialization_bounds_advice_is_enough_for_a_lognormal_at_its_support():
    fields = {**_LOGNORMAL, 'lower': '0', 'upper': 'inf'}
    with pytest.raises(PybnfError) as exc:
        _record(fields, initialization_distribution='bounds')
    # Close exactly the sides the hint names, with finite positive numbers.
    sides = _hint_sides(exc)
    followed = dict(fields)
    if 'lower' in sides:
        followed['lower'] = '0.1'
    if 'upper' in sides:
        followed['upper'] = '5'
    refused_again = None
    try:
        _record(followed, initialization_distribution='bounds')
    except PybnfError as again:
        refused_again = again.message
    assert refused_again is None, refused_again


# --------------------------------------------------------------------------- #
# 6. What 'lower: -inf, upper: inf' says, on a beta
# --------------------------------------------------------------------------- #
@pytest.mark.xfail(strict=False, raises=AssertionError, reason=(
    "Finding (low, a design question; main fdd5f455 does the same): the beta exception's "
    "reason is that 'lower: 0, upper: 1' states a finite box. A beta record that writes "
    "'lower: -inf, upper: inf' states no number, and the record itself warns that it is "
    "'interpreting as open below at the floor' and 'open above at the ceiling'. It is "
    "canonicalized to 0 and 1 and becomes the box all the same: the start-point optimizers "
    "and profile_likelihood take it, and the Latin hypercube seeds it, where the same beta "
    "with no bounds is refused and drawn from its prior. That is #1090's own inconsistency "
    "(a declaration that says 'open' and the omit-both one differ), kept for beta. The docs, "
    "the changelog and the ADR amendment name only 'lower: 0, upper: 1'."))
def test_a_beta_record_with_both_infinities_is_the_beta_with_no_bounds():
    written = _record({**_BETA, 'lower': '-inf', 'upper': 'inf'})
    omitted = _record(_BETA)
    # ADR-0047: an open side is said "by writing its infinity"; both written is both open.
    assert written.has_bounded_support is omitted.has_bounded_support
    assert written.has_bounded_initialization is omitted.has_bounded_initialization


# --------------------------------------------------------------------------- #
# 7. PEtab rows: every family PyBNF exports, every way of writing its bounds
# --------------------------------------------------------------------------- #
# keyword: (p1, p2, the support floor in theta typed by hand)
_EXPORTED = {
    'gamma_var': (2.0, 1.5, 0.0), 'exponential_var': (1.5, None, 0.0),
    'chisquare_var': (3.0, None, 0.0), 'rayleigh_var': (1.5, None, 0.0),
    'normal_var': (0.3, 1.1, -INF), 'laplace_var': (0.3, 1.1, -INF),
    'cauchy_var': (0.3, 1.1, -INF),
    'lognormal_var': (0.3, 1.1, 0.0), 'loglaplace_var': (0.3, 1.1, 0.0),
}


def _row_cases():
    for keyword, (_p1, _p2, floor) in _EXPORTED.items():
        inside = 0.5 if floor == 0.0 else -1.0
        for lb, ub in ((None, None), (floor, INF), (floor, 3.0), (inside, INF), (inside, 3.0)):
            yield pytest.param(keyword, lb, ub, id=f'{keyword}[{lb},{ub}]')


@pytest.mark.parametrize('keyword, lb, ub', list(_row_cases()))
def test_a_parameter_and_its_petab_row_are_the_same_parameter(keyword, lb, ub):
    p1, p2, floor = _EXPORTED[keyword]
    fp = FreeParameter('k', keyword, p1, p2, lb=lb, ub=ub)
    # Hand rule on the hand-typed floor: a box needs a wall inside [floor, inf).
    is_box = (lb is not None and lb > floor) or (ub is not None and ub < INF)
    assert fp.has_bounded_support is is_box

    back = free_parameter_from_row(petab_parameter_row(fp))
    # The issue: "The record and its exported problem describe the same fit".
    assert back.type == fp.type
    for attr in ('has_bounded_support', 'has_bounded_initialization', 'bounded',
                 'lower_bound', 'upper_bound'):
        assert getattr(back, attr) == getattr(fp, attr), attr
    assert Configuration._declaration_kind(back) == Configuration._declaration_kind(fp)
    # Same generator, same start points. Not for a box with two finite walls: a row read by
    # free_parameter_from_row then draws uniformly over the box, which ADR-0047's #1087
    # amendment records as known, and which import_job does not carry into the conf it writes.
    if not (math.isfinite(fp.lower_bound) and math.isfinite(fp.upper_bound)):
        a, b = np.random.default_rng(7), np.random.default_rng(7)
        draws = [fp.sample_initial_value(a).value for _ in range(40)]
        assert draws == pytest.approx(
            [back.sample_initial_value(b).value for _ in range(40)], rel=1e-12)
    for fit_type in ('sim', 'cmaes'):
        outcomes = []
        for v in (fp, back):
            try:
                _check(fit_type, [v])
                outcomes.append('loads')
            except PybnfError:
                outcomes.append('refused')
        assert outcomes == ['loads' if is_box else 'refused'] * 2


# --------------------------------------------------------------------------- #
# 8. Whole jobs
# --------------------------------------------------------------------------- #
_K2_LINE = ('gamma_var   = k2  25    0.01       '
            '# informative: shape 25, scale 0.01 -> mean 0.25, sd 0.05')


def _lesson27_job(tmp_path, declaration, job_type):
    """Lesson 27's informative-prior job with k2 declared as given and the job type swapped."""
    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'tutorial' / '27_priors', job)
    conf = job / 'informative_prior.conf'
    text = conf.read_text()
    assert _K2_LINE in text
    lines = [f'job_type = {job_type}' if line.split('=')[0].strip() == 'job_type' else line
             for line in text.replace(_K2_LINE, declaration).splitlines()]
    conf.write_text('\n'.join(lines) + '\n')
    return conf


@pytest.mark.parametrize('declaration, loads', [
    ('parameter: k2, prior: beta, alpha: 5, beta: 15, lower: 0, upper: 1', True),
    ('parameter: k2, prior: beta, alpha: 5, beta: 15, lower: 0, upper: 0.9', True),
    ('parameter: k2, prior: beta, alpha: 5, beta: 15', False),
    ('parameter: k2, prior: gamma, shape: 25, scale: 0.01, lower: 0, upper: inf', False),
    ('parameter: k2, prior: gamma, shape: 25, scale: 0.01, lower: 0, upper: 3', True),
], ids=['beta_0_1', 'beta_0_0.9', 'beta_none', 'gamma_0_inf', 'gamma_0_3'])
def test_a_simplex_job_loads_or_is_refused_as_the_docs_say(tmp_path, monkeypatch, declaration,
                                                           loads):
    # docs/config_keys.rst at 25f4dc9f: "lower: 0, upper: inf there is the prior with no box,
    # and is refused. (A beta's support is itself finite, so lower: 0, upper: 1 on a beta is a
    # box.)"; a prior "declared with no bounds at all" is refused; a finite box is accepted.
    if importlib.util.find_spec('bngsim') is None:
        pytest.skip('Lesson 27 runs on the bngsim backend')
    from pybnf.parse import load_config
    conf = _lesson27_job(tmp_path, declaration, 'sim')
    monkeypatch.chdir(conf.parent)
    if loads:
        cfg = load_config(str(conf))
        (k2,) = [v for v in cfg.variables if v.name == 'k2']
        assert k2.has_bounded_support
    else:
        with pytest.raises(PybnfError, match='bounded prior') as exc:
            load_config(str(conf))
        wrote_bounds = 'lower:' in declaration
        assert ('truncates nothing' in exc.value.message) is wrote_bounds


@pytest.mark.petab
def test_libpetab_reads_the_exported_support_row_as_the_untruncated_gamma(tmp_path):
    # The reading the fix adopts, from a reader that is not PyBNF: libpetab-python's prior for
    # the row a 'lower: 0, upper: inf' gamma record exports is scipy's gamma(25, scale 0.01),
    # with nothing renormalized.
    if importlib.util.find_spec('bngsim') is None:
        pytest.skip('Lesson 27 runs on the bngsim backend')
    from petab.v2 import Problem
    from pybnf.petab.export import export_job

    conf = _lesson27_job(
        tmp_path, 'parameter: k2, prior: gamma, shape: 25, scale: 0.01, lower: 0, upper: inf', 'de')
    out = export_job(conf, tmp_path / 'out')
    problem = Problem.from_yaml(str(out / 'problem.yaml'))
    k2 = {p.id: p for p in problem.parameter_tables[0].parameters}['k2']
    assert (k2.lb, k2.ub) == (0.0, INF)
    gamma = stats.gamma(25.0, scale=0.01)
    for x in (0.15, 0.25, 0.4):
        assert float(k2.prior_dist.pdf(x)) == pytest.approx(float(gamma.pdf(x)), rel=1e-9)
