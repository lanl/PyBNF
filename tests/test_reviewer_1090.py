"""Reviewer's tests for the fix of lanl/PyBNF#1090 (a bound at a prior's own support built a
truncated prior, so ``lower: 0, upper: inf`` on a gamma was a box where the same prior written
with no bounds was not).

Written by the reviewer, not the author. Every expected value comes from one of:

* **each family's support, typed by hand** into ``_FAMILIES`` (``[0, inf)`` for the eight
  positive families, ``[0, 1]`` for beta, the whole line for the six others), and the bounds
  typed into each case.
* **the rule ADR-0047's #1090 amendment states**: "A side now truncates only where its bound
  lies strictly inside the support: ``lo_u > support_lo_u`` or ``hi_u < support_hi_u``",
  except that on a family whose support is a finite interval (beta) any declared finite
  bound still truncates, applied here to the hand-typed supports; and its grammar section:
  "``lower: <floor>, upper: <ceiling>`` is its explicit spelling; the two are equivalent" (of
  omitting both bounds), for the half-line families.
* **scipy.stats**, built here from the same numbers: the truncated density
  ``pdf(u) / (cdf(hi) - cdf(lo))``, the truncated inverse CDF ``ppf(cdf(lo) + q * Z)``, and a
  Kolmogorov-Smirnov test of seeded draws against the truncated CDF.
* **a hand calculation**: the reflection of a value at one wall (``2 * wall - u``) and in a
  two-wall box (the triangle wave), in sampling space; ``10 ** u`` / ``exp(u)`` for the log
  forms.
* **ADR-0118's list of start-point optimizers**, typed by hand: ``cmaes``, ``gntr``,
  ``lbfgs``, ``ms``, ``powell``, ``sim``, ``trf``.
* **the PEtab 2.0 specification** (parameter table): "A non-truncated prior can be created by
  setting the parameter bounds to match the prior's domain", and **libpetab-python**
  (``Problem.from_yaml``, ``lint_problem``) reading the exported problem.
* **the refusal texts' own claims, checked against the declaration**: a message that says a
  parameter "declares no bounds", or advises adding ``lower:``/``upper:``, is compared with
  the record the test wrote.

None comes from PyBNF's own output.

Adapted after the review, to the second commit of the fix: the beta exception that commit
adds (in answer to this review's finding on beta) is applied to the expected rule and to the
beta cases; the xfail markers of the findings that commit fixes are removed; and the
profile-likelihood test imports the class by its name, ``ProfileLikelihoodAlgorithm``. Its
import of ``ProfileLikelihood`` failed, which the non-strict xfail hid. Where two PyBNF objects are compared with each other
(the record with support bounds against the record with none; the native job against its
re-imported export) the expected relation, equality, is the ADR's or the issue's, not a value
PyBNF produced.
"""
import importlib.util
import math
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from .context import petab as pybnf_petab  # noqa: F401  (puts the repo root on sys.path)
from pybnf.config import Configuration
from pybnf.petab.parameters import free_parameter_from_row, petab_parameter_row
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter, OutOfBoundsException

_REPO = Path(__file__).resolve().parents[1]

INF = math.inf

# stem: (p1, p2, p3, the same prior in scipy from the family module's documented
# parametrization, and the family's support in sampling space u, typed by hand)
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
_UNBOUNDED = [s for s, c in _FAMILIES.items() if c[4] == (-INF, INF)]

# keyword prefix: (u -> theta, theta -> u)
_SCALES = {
    '': (lambda u: u, lambda t: t),
    'log': (lambda u: 10.0 ** u, math.log10),
    'ln': (math.exp, math.log),
}

# The bounds each kind of support is tried with, in sampling space u. None is "not given".
_U_BOUNDS = {
    (0.0, INF): ([None, -INF, -5.0, 0.0, 0.5], [None, INF, 3.0]),
    (0.0, 1.0): ([None, -INF, -1.0, 0.0, 0.2], [None, INF, 2.0, 1.0, 0.8]),
    (-INF, INF): ([None, -INF, -1.0], [None, INF, 2.0]),
}


def _theta(prefix, u):
    """A u-space bound as the theta the constructor takes. An open lower side on a log scale
    is theta 0 (ADR-0047: "Open-below is ``lower: 0``")."""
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


def _sweep_cases():
    for stem, (p1, p2, p3, dist, support) in _FAMILIES.items():
        los, his = _U_BOUNDS[support]
        for prefix in _SCALES:
            for lo in los:
                for hi in his:
                    yield pytest.param(stem, prefix, lo, hi,
                                       id=f'{prefix}{stem}[{lo},{hi}]')


# --------------------------------------------------------------------------- #
# 1. Every family, every scale, bounds at, beyond and inside the support
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('stem, prefix, lo_in, hi_in', list(_sweep_cases()))
def test_only_a_bound_inside_the_support_truncates(stem, prefix, lo_in, hi_in):
    p1, p2, p3, dist, (s_lo, s_hi) = _FAMILIES[stem]
    inv = _SCALES[prefix][0]
    lb, ub = _theta(prefix, lo_in), _theta(prefix, hi_in)
    # u of the theta actually passed: 10 ** u and back is not exact, and the rule is strict.
    lo_u, hi_u = _u(prefix, lb, -INF), _u(prefix, ub, INF)

    fp = FreeParameter('k', f'{prefix}{stem}_var', p1, p2, lb=lb, ub=ub, p3=p3)

    # The amendment's rule, on the hand-typed support: strictly inside truncates, and on a
    # finite support (beta) any declared finite bound does.
    finite_support = math.isfinite(s_lo) and math.isfinite(s_hi)
    truncated = (lo_u > s_lo or hi_u < s_hi
                 or (finite_support and (math.isfinite(lo_u) or math.isfinite(hi_u))))
    assert fp.has_bounded_support is truncated
    assert fp.has_bounded_initialization is truncated
    assert Configuration._declaration_kind(fp) == ('box' if truncated else 'unbounded')
    # The declared numbers are kept (the commit message: "The declared numbers stay in
    # trunc_lb/trunc_ub").
    assert (fp.trunc_lb, fp.trunc_ub) == (lb, ub)

    # The reflecting box is the declared box intersected with the support (#711).
    e_lo, e_hi = max(lo_u, s_lo), min(hi_u, s_hi)
    walled = math.isfinite(e_lo) or math.isfinite(e_hi)
    assert fp.bounded is walled
    if math.isfinite(e_lo):
        # 4 ulp relative: a declared wall is kept as typed; a support wall is 10 ** 0.
        assert fp.lower_bound == pytest.approx(inv(e_lo), rel=4e-16, abs=0.0)
    if math.isfinite(e_hi):
        assert fp.upper_bound == pytest.approx(inv(e_hi), rel=4e-16, abs=0.0)
    else:
        assert fp.upper_bound == INF

    # Density and inverse CDF of the (possibly) truncated prior, from scipy.
    c_lo = float(dist.cdf(e_lo))
    mass = float(dist.cdf(e_hi)) - c_lo
    if not truncated:
        assert mass == 1.0          # the bounds cut nothing, by the family's own CDF
    for q in (0.05, 0.5, 0.95):
        u = float(dist.ppf(c_lo + q * mass))
        if not (e_lo < u < e_hi):
            continue
        try:
            theta = inv(u)
        except OverflowError:       # a heavy tail on a log scale: 10 ** u is not a float
            continue
        # 1e-9: on a log scale theta -> u is a log of a power, a few ulp off u, and the mass
        # is a difference of two CDFs.
        assert fp.prior_logpdf(theta) == pytest.approx(
            float(dist.logpdf(u)) - math.log(mass), rel=1e-9, abs=1e-9)
        assert fp.prior_quantile_u(q) == pytest.approx(u, rel=1e-9, abs=1e-12)

    # Outside the box: no density, refused without reflection, folded with it.
    for wall, u_out in ((e_lo, e_lo - 0.25), (e_hi, e_hi + 0.25)):
        if not math.isfinite(wall):
            continue
        theta = inv(u_out)
        assert fp.prior_logpdf(theta) == -INF
        with pytest.raises(OutOfBoundsException):
            fp.set_value(theta, reflect=False)
        if math.isfinite(e_lo) and math.isfinite(e_hi):
            width = e_hi - e_lo
            travelled = (u_out - e_lo) % (2 * width)
            folded = e_lo + min(travelled, 2 * width - travelled)
        else:
            folded = 2 * wall - u_out
        assert fp.set_value(theta, reflect=True).value == pytest.approx(
            inv(folded), rel=1e-9, abs=1e-12)


@pytest.mark.parametrize('stem', _POSITIVE + ['beta'])
def test_the_smallest_bound_inside_the_support_is_still_a_truncation(stem):
    # "strictly inside the support": 5e-324 is the smallest float above 0. The box it makes
    # cuts no mass a float can show, which is the discontinuity the rule accepts.
    p1, p2, p3, dist, (s_lo, s_hi) = _FAMILIES[stem]
    fp = FreeParameter('k', f'{stem}_var', p1, p2, lb=5e-324, ub=s_hi)
    assert fp.has_bounded_support
    assert fp.lower_bound == 5e-324
    x = float(dist.ppf(0.5))
    assert fp.prior_logpdf(x) == pytest.approx(float(dist.logpdf(x)), rel=1e-12)


# --------------------------------------------------------------------------- #
# 2. Draws: the support spelling samples the family, and as the omit-both spelling does
# --------------------------------------------------------------------------- #
_RECORDS = {
    'gamma': {'prior': 'gamma', 'shape': '2', 'scale': '1.5'},
    'exponential': {'prior': 'exponential', 'scale': '1.5'},
    'chisquare': {'prior': 'chisquare', 'dof': '3'},
    'rayleigh': {'prior': 'rayleigh', 'scale': '1.5'},
    'weibull': {'prior': 'weibull', 'shape': '2', 'scale': '1.2'},
    'inv_gamma': {'prior': 'inv_gamma', 'shape': '3', 'scale': '1'},
    'half_normal': {'prior': 'half_normal', 'scale': '1.3'},
    'half_cauchy': {'prior': 'half_cauchy', 'scale': '0.7'},
    'beta': {'prior': 'beta', 'alpha': '2', 'beta': '3'},
}
# How a record writes each family's own support, and the sloppy form the graded rule
# canonicalizes to it (ADR-0047's table, and its #711 mirror for beta's ceiling).
_SUPPORT_SPELLINGS = {s: [{'lower': '0', 'upper': 'inf'}, {'lower': '-inf', 'upper': 'inf'}]
                      for s in _POSITIVE}
# Beta's support is the finite interval [0, 1], and the fix keeps a declared bound there as
# the finite box it states (the ADR-0047 amendment), so its support spellings are a box.
_BETA_SUPPORT_SPELLINGS = [{'lower': '0', 'upper': '1'}, {'lower': '-inf', 'upper': 'inf'}]


def _record(fields, name='k', initialization_distribution='prior'):
    c = object.__new__(Configuration)
    return c._free_parameter_from_record(name, dict(fields), initialization_distribution)


def _support_cases():
    for stem, spellings in _SUPPORT_SPELLINGS.items():
        for bounds in spellings:
            yield pytest.param(stem, bounds, id=f"{stem}[{bounds['lower']},{bounds['upper']}]")


@pytest.mark.parametrize('stem, bounds', list(_support_cases()))
def test_support_spelling_draws_the_family_and_matches_omit_both(stem, bounds):
    dist = _FAMILIES[stem][3]
    written = _record({**_RECORDS[stem], **bounds})
    omitted = _record(_RECORDS[stem])
    rng_w, rng_o = np.random.default_rng(1090), np.random.default_rng(1090)
    draws_w = np.array([written.sample_value(rng_w).value for _ in range(500)])
    draws_o = np.array([omitted.sample_value(rng_o).value for _ in range(500)])
    # ADR-0047: "the two are equivalent" -- so the same generator gives the same draws.
    assert draws_w.tolist() == draws_o.tolist()
    # And they are draws from the family: KS against scipy's CDF. 1e-4: a fixed seed, so
    # this is a regression bound on one sample, not a rate.
    assert stats.kstest(draws_w, dist.cdf).pvalue > 1e-4
    # The Latin hypercube leaves both to their prior.
    assert not written.has_bounded_initialization and not omitted.has_bounded_initialization


# --------------------------------------------------------------------------- #
# 3. The start-point optimizers' refusal
# --------------------------------------------------------------------------- #
# ADR-0118: "start_from_box: ['cmaes', 'gntr', 'lbfgs', 'ms', 'powell', 'sim', 'trf']".
_START_POINT_OPTIMIZERS = ['cmaes', 'gntr', 'lbfgs', 'ms', 'powell', 'sim', 'trf']
_NOTE = 'truncates nothing'


def _check(fit_type, variables):
    object.__new__(Configuration)._check_variable_keyword_combination(fit_type, variables)


def _retained_mass(fp):
    """The prior mass inside the bounds ``fp`` declares, from scipy."""
    for prefix in ('', 'log', 'ln'):        # 'logistic' is a family, not a log form
        stem = fp.type[len(prefix):-len('_var')]
        if fp.type.startswith(prefix) and stem in _FAMILIES:
            break
    dist = _FAMILIES[stem][3]
    return float(dist.cdf(_u(prefix, fp.trunc_ub, INF)) - dist.cdf(_u(prefix, fp.trunc_lb, -INF)))


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS)
@pytest.mark.parametrize('stem, bounds', list(_support_cases()))
def test_refusal_names_only_parameters_whose_bounds_cut_nothing(fit_type, stem, bounds):
    at_support = _record({**_RECORDS[stem], **bounds}, name='at_support')
    no_bounds = _record(_RECORDS[stem], name='no_bounds')
    legacy = FreeParameter('legacy', f'{stem}_var', *_FAMILIES[stem][:2])
    box = _record({'prior': 'normal', 'mean': '0', 'sd': '1', 'lower': '-1', 'upper': '1'},
                  name='a_box')
    with pytest.raises(PybnfError, match='bounded prior') as exc:
        _check(fit_type, [at_support, no_bounds, legacy, box])
    message = exc.value.message
    note = message[message.index('\nParameter(s) '):]
    assert _NOTE in note
    named = note[len('\nParameter(s) '):note.index(' declare ')].split(', ')
    # The note is about bounds a declaration wrote: it names that record and no other.
    assert named == ['at_support']
    # And what it says of it is true: by scipy, the declared bounds keep all the mass.
    assert _retained_mass(at_support) == 1.0
    # The refusal itself still names every parameter without a box, and not the box.
    head = message[:message.index('\nParameter(s) ')]
    for name in ('at_support', 'no_bounds', 'legacy'):
        assert name in head
    assert 'a_box' not in message


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS)
def test_refusal_has_no_note_when_no_bounds_were_written(fit_type):
    # Three ways to declare a gamma with no bounds: the legacy line, the record, and a PEtab
    # row whose bounds are the domain (the specification's spelling of "not truncated").
    from pybnf.petab.parameters import PetabParameterRow
    row = PetabParameterRow(parameter_id='from_petab', estimate=True, lower_bound=0.0,
                            upper_bound=INF, nominal_value=None,
                            prior_distribution='gamma', prior_parameters=(2.0, 1.5))
    variables = [FreeParameter('legacy', 'gamma_var', 2.0, 1.5),
                 _record(_RECORDS['gamma'], name='record'),
                 free_parameter_from_row(row)]
    with pytest.raises(PybnfError, match='bounded prior') as exc:
        _check(fit_type, variables)
    assert _NOTE not in exc.value.message
    assert 'at or beyond' not in exc.value.message


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS)
@pytest.mark.parametrize('fields', [
    {**_RECORDS['gamma'], 'lower': '1e-12', 'upper': 'inf'},
    {**_RECORDS['gamma'], 'lower': '0', 'upper': '3'},
    {**_RECORDS['beta'], 'lower': '0', 'upper': '0.9'},
    {**_RECORDS['beta'], 'lower': '0.01', 'upper': '1'},
    {'prior': 'normal', 'mean': '0', 'sd': '1', 'lower': '0', 'upper': 'inf'},
    {'prior': 'gamma', 'parameter_scale': 'log10', 'shape': '2', 'scale': '0.2',
     'lower': '1.5', 'upper': 'inf'},
], ids=['gamma_1e-12_inf', 'gamma_0_3', 'beta_0_0.9', 'beta_0.01_1', 'normal_0_inf',
        'loggamma_1.5_inf'])
def test_a_wall_inside_the_support_is_still_accepted(fit_type, fields):
    # ADR-0118, kept by its #1090 amendment: "A half-bounded truncation with its wall inside
    # the support ... is still a box". Each of these cuts mass, by the hand-typed support.
    _check(fit_type, [_record(fields)])


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS)
@pytest.mark.parametrize('fields', [
    {'prior': 'gamma', 'parameter_scale': 'log10', 'shape': '2', 'scale': '0.2',
     'lower': '1', 'upper': 'inf'},
    {'prior': 'gamma', 'parameter_scale': 'ln', 'shape': '2', 'scale': '0.2',
     'lower': '1', 'upper': 'inf'},
    {'prior': 'gamma', 'parameter_scale': 'log10', 'shape': '2', 'scale': '0.2',
     'lower': '-inf', 'upper': 'inf'},
    {'prior': 'normal', 'parameter_scale': 'log10', 'mean': '0', 'sd': '1',
     'lower': '0', 'upper': 'inf'},
    {'prior': 'normal', 'mean': '0', 'sd': '1', 'lower': '-inf', 'upper': 'inf'},
], ids=['loggamma_1_inf', 'lngamma_1_inf', 'loggamma_-inf_inf', 'lognormal_0_inf',
        'normal_-inf_inf'])
def test_support_bounds_on_other_scales_and_families_are_refused_with_the_note(fit_type, fields):
    # On a log scale a gamma's floor u = 0 is theta = 10 ** 0 = exp(0) = 1; a log-normal's
    # and a normal's support has no floor, so 0 (log scale) and -inf are their open sides.
    fp = _record(fields)
    with pytest.raises(PybnfError, match='bounded prior') as exc:
        _check(fit_type, [fp])
    assert _NOTE in exc.value.message
    assert _retained_mass(fp) == 1.0


@pytest.mark.parametrize('fit_type', _START_POINT_OPTIMIZERS)
@pytest.mark.parametrize('bounds', _BETA_SUPPORT_SPELLINGS, ids=['0_1', '-inf_inf'])
def test_beta_record_at_its_support_is_a_box_for_every_optimizer(fit_type, bounds):
    # Was finding 2: the first commit refused this with advice the record had followed. A
    # beta's support [0, 1] is finite, so the box the record states is a box.
    fp = _record({**_RECORDS['beta'], **bounds})
    assert fp.has_bounded_support and not fp.declared_bounds_cut_nothing
    assert (fp.lower_bound, fp.upper_bound) == (0.0, 1.0)
    _check(fit_type, [fp])


# --------------------------------------------------------------------------- #
# 4. The other refusals a support-bounds record now reaches
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('stem, bounds', list(_support_cases()))
def test_profile_likelihood_refusal_says_why_support_bounds_are_not_a_box(stem, bounds):
    # Was finding 1: the refusal advised adding 'lower:'/'upper:' bounds the record has.
    from pybnf.algorithms.optimizers.profile_likelihood import ProfileLikelihoodAlgorithm
    pl = object.__new__(ProfileLikelihoodAlgorithm)
    pl.variables = [_record({**_RECORDS[stem], **bounds})]
    with pytest.raises(PybnfError) as exc:
        pl._require_bounded_parameters()
    assert 'support' in exc.value.message
    assert _NOTE in exc.value.message


@pytest.mark.parametrize('bounds', _BETA_SUPPORT_SPELLINGS, ids=['0_1', '-inf_inf'])
def test_profile_likelihood_takes_a_beta_record_at_its_support(bounds):
    from pybnf.algorithms.optimizers.profile_likelihood import ProfileLikelihoodAlgorithm
    pl = object.__new__(ProfileLikelihoodAlgorithm)
    pl.variables = [_record({**_RECORDS['beta'], **bounds})]
    pl._require_bounded_parameters()


# Was finding 3: the refusal said a record that wrote both bounds "declares no bounds".
@pytest.mark.parametrize('stem', _POSITIVE)
def test_initialization_bounds_refusal_does_not_say_the_record_declares_no_bounds(stem):
    with pytest.raises(PybnfError) as exc:
        _record({**_RECORDS[stem], 'lower': '0', 'upper': 'inf'},
                initialization_distribution='bounds')
    # Refusing is right (docs/config_keys.rst: "a half-bounded one (upper: inf), is
    # refused"); the reason given is what is checked against the record.
    assert 'declares no bounds' not in exc.value.message


def test_initialization_bounds_takes_a_beta_at_its_support():
    # [0, 1] is finite, so 'bounds' has a box to draw over whichever way it is written;
    # the uniform draw at quantile q is q itself (hand calculation: 0 + q * (1 - 0)).
    for fields in (_RECORDS['beta'], {**_RECORDS['beta'], 'lower': '0', 'upper': '1'}):
        fp = _record(fields, initialization_distribution='bounds')
        assert fp.has_bounded_initialization
        assert fp.initial_value_from_quantile(0.25).value == 0.25


# --------------------------------------------------------------------------- #
# 5. PEtab: the record and its export are the same job
# --------------------------------------------------------------------------- #
_PETAB_FAMILIES = ['gamma', 'exponential', 'chisquare', 'rayleigh']   # ADR-0038


@pytest.mark.parametrize('stem', _PETAB_FAMILIES)
@pytest.mark.parametrize('lower', ['0', '-inf'])
def test_row_of_a_support_record_is_the_domain_and_imports_as_declared(stem, lower):
    fp = _record({**_RECORDS[stem], 'lower': lower, 'upper': 'inf'})
    row = petab_parameter_row(fp)
    # The specification's "bounds to match the prior's domain": [0, inf) for these four.
    assert (row.lower_bound, row.upper_bound) == (0.0, INF)
    back = free_parameter_from_row(row)
    assert (back.type, back.p1, back.p2) == (f'{stem}_var', fp.p1, fp.p2)
    for attr in ('has_bounded_support', 'has_bounded_initialization', 'bounded',
                 'lower_bound', 'upper_bound', 'initialization_distribution'):
        assert getattr(back, attr) == getattr(fp, attr), attr
    for fit_type in _START_POINT_OPTIMIZERS:
        for v in (fp, back):
            with pytest.raises(PybnfError, match='bounded prior'):
                _check(fit_type, [v])
    for fit_type in ('de', 'pso', 'ss', 'dream', 'am'):
        _check(fit_type, [fp])
        _check(fit_type, [back])
    # Same generator, same draws: the population a seeded fit starts from.
    a, b = np.random.default_rng(7), np.random.default_rng(7)
    assert [fp.sample_initial_value(a).value for _ in range(50)] == \
        [back.sample_initial_value(b).value for _ in range(50)]


_K2_LINE = ('gamma_var   = k2  25    0.01       '
            '# informative: shape 25, scale 0.01 -> mean 0.25, sd 0.05')
# The issue's reproduction, for each family PEtab carries: the declaration of k2 that
# replaces Lesson 27's, and the line the importer must write for it (the legacy keyword
# with the same numbers -- the form with no bounds).
_JOB_DECLARATIONS = {
    'gamma_0_inf': ('parameter: k2, prior: gamma, shape: 25, scale: 0.01, lower: 0, upper: inf',
                    'gamma_var = k2 25 0.01'),
    'gamma_-inf_inf': ('parameter: k2, prior: gamma, shape: 25, scale: 0.01, '
                       'lower: -inf, upper: inf', 'gamma_var = k2 25 0.01'),
    'exponential_0_inf': ('parameter: k2, prior: exponential, scale: 0.25, lower: 0, upper: inf',
                          'exponential_var = k2 0.25'),
    'chisquare_0_inf': ('parameter: k2, prior: chisquare, dof: 3, lower: 0, upper: inf',
                        'chisquare_var = k2 3'),
    'rayleigh_0_inf': ('parameter: k2, prior: rayleigh, scale: 0.3, lower: 0, upper: inf',
                       'rayleigh_var = k2 0.3'),
}


def _lesson27_job(tmp_path, declaration):
    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'tutorial' / '27_priors', job)
    conf = job / 'informative_prior.conf'
    text = conf.read_text()
    assert _K2_LINE in text
    conf.write_text(text.replace(_K2_LINE, declaration))
    return conf


def _with_job_type(conf, job_type):
    """A copy of ``conf`` beside it, with its job_type line replaced."""
    lines = [f'job_type = {job_type}' if line.split('=')[0].strip() == 'job_type' else line
             for line in conf.read_text().splitlines()]
    out = conf.with_name(f'{job_type}.conf')
    out.write_text('\n'.join(lines) + '\n')
    return out


def _load(conf, monkeypatch):
    from pybnf.parse import load_config
    monkeypatch.chdir(conf.parent)
    return load_config(str(conf))


@pytest.mark.petab
@pytest.mark.parametrize('case', sorted(_JOB_DECLARATIONS))
def test_exported_job_loads_and_is_refused_exactly_as_the_native_one(tmp_path, monkeypatch, case):
    if importlib.util.find_spec('bngsim') is None:
        pytest.skip('Lesson 27 runs on the bngsim backend')
    from petab.v2 import Problem
    from petab.v2.lint import lint_problem
    from pybnf.petab import import_job
    from pybnf.petab.export import export_job

    declaration, imported_line = _JOB_DECLARATIONS[case]
    native = _lesson27_job(tmp_path, declaration)
    out = export_job(native, tmp_path / 'out')

    # libpetab reads the problem, finds nothing wrong, and sees the domain as k2's bounds.
    problem = Problem.from_yaml(str(out / 'problem.yaml'))
    assert not lint_problem(problem).has_errors()
    k2 = {p.id: p for p in problem.parameter_tables[0].parameters}['k2']
    assert (k2.lb, k2.ub) == (0.0, INF)

    imported_dir = Path(import_job(out / 'problem.yaml', tmp_path / 'imported', job_type='de'))
    (imported,) = sorted(imported_dir.glob('*.conf'))
    k2_lines = [' '.join(line.split('#')[0].split()) for line in imported.read_text().splitlines()
                if 'k2' in line.split('#')[0].replace(',', ' ').replace('=', ' ').split()
                and not line.lstrip().startswith('#')]
    assert k2_lines == [imported_line]

    # The issue's table: sim and cmaes loaded the record and refused its export. Both are
    # refused now (ADR-0118's amendment); the population methods and samplers load both.
    for job_type in ('sim', 'cmaes'):
        for conf in (native, imported):
            with pytest.raises(PybnfError, match='bounded prior'):
                _load(_with_job_type(conf, job_type), monkeypatch)
    for job_type in ('de', 'dream'):
        kinds = []
        for conf in (native, imported):
            cfg = _load(_with_job_type(conf, job_type), monkeypatch)
            (v,) = [v for v in cfg.variables if v.name == 'k2']
            kinds.append((Configuration._declaration_kind(v), v.has_bounded_initialization,
                          v.lower_bound, v.upper_bound))
        assert kinds[0] == kinds[1] == ('unbounded', False, 0.0, INF)
