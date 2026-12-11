"""Reviewer's tests for the fix of lanl/PyBNF#1087 (an unbounded prior exported blank PEtab
bounds, which libpetab-python refuses).

Written by the reviewer, not the author. Every expected value comes from one of:

* **the PEtab 2.0 specification**, parameter table
  (https://petab.readthedocs.io/en/latest/v2/documentation_data_format.html). It types the
  cells as ``lowerBound`` "[NUMERIC or ``-inf``]" and ``upperBound`` "[NUMERIC or ``inf``]",
  each "Optional, if ``estimate==false``". On priors it says they "are truncated by the
  ``lowerBound`` and ``upperBound`` if the prior's domain exceeds the parameter bounds", gives
  the truncated density as ``pi(x) / (CDF(upperBound) - CDF(lowerBound))``, and says "A
  non-truncated prior can be created by setting the parameter bounds to match the prior's
  domain (e.g., ``0`` and ``inf`` for ``log-normal``)". Its table of prior distributions gives
  each family's density and its "Domain" column, typed by hand into ``_FAMILIES`` below.
* **closed-form densities and CDFs written here with the ``math`` module only** (no scipy, no
  libpetab, no PyBNF): the normal (``erf``), Laplace, Cauchy (``atan``), exponential and
  Rayleigh CDFs, the gamma CDF at shape 2 and the chi-square CDF at 4 degrees of freedom
  (both ``1 - exp(-t) (1 + t)``), and the log forms through ``log``.
* **libpetab-python**, the installed one: ``ParameterTable.from_tsv``, ``Parameter.prior_dist``,
  ``Problem.from_yaml``, ``lint_problem``, ``default_validation_tasks``, ``Problem.get_priors``
  and ``Problem.sample_parameter_startpoints``.
* **a hand calculation**: the numbers typed into the conf a test writes, and the reflection of
  a value at one wall (``2 * wall - x``; on a log10 scale ``wall**2 / x``).

None comes from PyBNF's own output.
"""
import math
import shutil
from pathlib import Path

import pytest

from .context import petab as pybnf_petab  # noqa: F401  (puts the repo root on sys.path)
from pybnf.petab.export import export_job
from pybnf.petab.parameters import (
    free_parameter_from_row,
    petab_parameter_row,
    read_parameter_table,
    write_parameter_table,
)
from pybnf.pset import FreeParameter

_REPO = Path(__file__).resolve().parents[1]

INF = math.inf
LN10 = math.log(10.0)


# --------------------------------------------------------------------------- #
# Closed forms, typed from the specification's table of prior distributions
# --------------------------------------------------------------------------- #
def _normal(m, s):
    return (lambda x: math.exp(-(x - m) ** 2 / (2 * s * s)) / (s * math.sqrt(2 * math.pi)),
            lambda x: 0.5 * (1.0 + math.erf((x - m) / (s * math.sqrt(2.0)))))


def _laplace(m, b):
    def cdf(x):
        return 0.5 * math.exp((x - m) / b) if x < m else 1.0 - 0.5 * math.exp(-(x - m) / b)
    return (lambda x: math.exp(-abs(x - m) / b) / (2 * b)), cdf


def _cauchy(m, g):
    return (lambda x: 1.0 / (math.pi * g * (1.0 + ((x - m) / g) ** 2)),
            lambda x: 0.5 + math.atan((x - m) / g) / math.pi)


def _gamma_shape2(theta):
    # shape 2: pdf x exp(-x/theta) / theta^2, CDF 1 - exp(-x/theta) (1 + x/theta)
    return (lambda x: x * math.exp(-x / theta) / theta ** 2,
            lambda x: 1.0 - math.exp(-x / theta) * (1.0 + x / theta))


def _exponential(theta):
    return (lambda x: math.exp(-x / theta) / theta), (lambda x: 1.0 - math.exp(-x / theta))


def _chisquare_dof4():
    # 4 degrees of freedom: pdf x exp(-x/2) / 4, CDF 1 - exp(-x/2) (1 + x/2)
    return (lambda x: x * math.exp(-x / 2.0) / 4.0,
            lambda x: 1.0 - math.exp(-x / 2.0) * (1.0 + x / 2.0))


def _rayleigh(s):
    return (lambda x: x / s ** 2 * math.exp(-x * x / (2 * s * s)),
            lambda x: 1.0 - math.exp(-x * x / (2 * s * s)))


def _log_of(pdf_cdf):
    # The specification's log-normal / log-laplace: the base density of log(x), divided by x.
    pdf, cdf = pdf_cdf
    return (lambda x: pdf(math.log(x)) / x), (lambda x: cdf(math.log(x)))


# keyword: (p1, p2, PEtab priorDistribution, (pdf, cdf) over theta, the spec's Domain column).
# The log forms' p1/p2 are PyBNF's log10 location/scale; the specification's are those of the
# natural log, so p * ln 10.
_FAMILIES = {
    'normal_var': (1.0, 0.5, 'normal', _normal(1.0, 0.5), (-INF, INF)),
    'laplace_var': (1.0, 0.5, 'laplace', _laplace(1.0, 0.5), (-INF, INF)),
    'cauchy_var': (1.0, 0.5, 'cauchy', _cauchy(1.0, 0.5), (-INF, INF)),
    # The specification's table prints (-inf, inf) for gamma, beside a density that is only
    # defined for x > 0; the density's own support, (0, inf), is used here.
    'gamma_var': (2.0, 1.0, 'gamma', _gamma_shape2(1.0), (0.0, INF)),
    'exponential_var': (2.0, None, 'exponential', _exponential(2.0), (0.0, INF)),
    'chisquare_var': (4.0, None, 'chisquare', _chisquare_dof4(), (0.0, INF)),
    'rayleigh_var': (1.5, None, 'rayleigh', _rayleigh(1.5), (0.0, INF)),
    'lognormal_var': (0.1, 0.3, 'log-normal', _log_of(_normal(0.1 * LN10, 0.3 * LN10)),
                      (0.0, INF)),
    'loglaplace_var': (0.1, 0.3, 'log-laplace', _log_of(_laplace(0.1 * LN10, 0.3 * LN10)),
                       (0.0, INF)),
}

LO, HI = 0.6, 2.5
# Every way a FreeParameter can state its truncation: nothing, explicit infinities, one wall
# with the other side None or an infinity, a wall at the positive families' floor, both walls.
_SHAPES = {
    'no_bounds': (None, None),
    'explicit_infinities': (-INF, INF),
    'lower_wall_other_none': (LO, None),
    'lower_wall_other_inf': (LO, INF),
    'upper_wall_other_none': (None, HI),
    'upper_wall_other_minus_inf': (-INF, HI),
    'zero_and_upper_wall': (0.0, HI),
    'zero_and_inf': (0.0, INF),
    'both_walls': (LO, HI),
}
_CASES = [(kw, shape) for kw in _FAMILIES for shape in _SHAPES]
_CASE_IDS = [f'{kw}-{shape}' for kw, shape in _CASES]
_POINTS = (0.2, 0.7, 1.0, 1.3, 2.0, 2.4, 3.0)       # all positive: inside every family's domain


def _box(keyword, shape):
    """The declared box intersected with the family's domain: ``(lo, hi)`` in theta."""
    lb, ub = _SHAPES[shape]
    domain_lo = _FAMILIES[keyword][4][0]
    return max(-INF if lb is None else lb, domain_lo), (INF if ub is None else ub)


def _cdf_at(cdf, x, domain_lo):
    if x == INF:
        return 1.0
    if x == -INF or x <= domain_lo:
        return 0.0
    return cdf(x)


def _truncated_density(keyword, shape, x):
    """The specification's ``pi(x) / (CDF(upperBound) - CDF(lowerBound))``, 0 outside."""
    pdf, cdf = _FAMILIES[keyword][3]
    domain_lo = _FAMILIES[keyword][4][0]
    lo, hi = _box(keyword, shape)
    if not lo <= x <= hi:
        return 0.0
    return pdf(x) / (_cdf_at(cdf, hi, domain_lo) - _cdf_at(cdf, lo, domain_lo))


def _native(keyword, shape, name='k'):
    p1, p2 = _FAMILIES[keyword][:2]
    lb, ub = _SHAPES[shape]
    return FreeParameter(name, keyword, p1, p2, lb=lb, ub=ub)


def _theta_density(fp, x):
    """PyBNF's prior density over theta. ``prior_logpdf`` takes theta and returns the density
    over the sampling space (u = log10 theta for a log form), so a log form is moved to theta
    by the change of variables p_theta = p_u / (theta ln 10)."""
    logp = fp.prior_logpdf(x)
    if fp.type.startswith('log'):
        logp -= math.log(x * LN10)
    return math.exp(logp)


def _raw_cells(path):
    """``{parameterId: {column: cell text}}``, read without a TSV library."""
    header, *records = [line.split('\t') for line in path.read_text().splitlines()]
    return {rec[0]: dict(zip(header, rec)) for rec in records}


# --------------------------------------------------------------------------- #
# The cells the exporter writes, against the specification's cell types
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('keyword, shape', _CASES, ids=_CASE_IDS)
def test_bound_cells_are_what_the_specification_allows(tmp_path, keyword, shape):
    # Specification: lowerBound is "[NUMERIC or -inf]" and upperBound "[NUMERIC or inf]",
    # required on an estimated row. So neither cell is empty, 'nan', or the wrong infinity,
    # and lowerBound < upperBound.
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(_native(keyword, shape))], path)
    cells = _raw_cells(path)['k']
    assert cells['estimate'] == 'true'
    lower, upper = cells['lowerBound'], cells['upperBound']
    assert lower != '' and upper != ''
    lo, hi = float(lower), float(upper)
    assert not math.isnan(lo) and not math.isnan(hi)
    assert lo != INF and hi != -INF
    assert lo < hi
    # The bounds state the declared box: where the box has a wall inside the family's
    # domain the cell is that wall; elsewhere it is at or beyond the domain's edge, which
    # the specification reads as no truncation on that side.
    want_lo, want_hi = _box(keyword, shape)
    domain_lo = _FAMILIES[keyword][4][0]
    assert hi == want_hi
    assert lo == want_lo or (want_lo == domain_lo and lo <= domain_lo)


@pytest.mark.parametrize('keyword', sorted(_FAMILIES))
def test_a_prior_with_no_bounds_writes_the_specifications_domain(tmp_path, keyword):
    # Specification: "A non-truncated prior can be created by setting the parameter bounds to
    # match the prior's domain (e.g., 0 and inf for log-normal)". The domains are the table's
    # Domain column, typed into _FAMILIES; the cell text is typed here.
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(_native(keyword, 'no_bounds'))], path)
    cells = _raw_cells(path)['k']
    domain = _FAMILIES[keyword][4]
    assert (cells['lowerBound'], cells['upperBound']) == (
        '-inf' if domain[0] == -INF else '0', 'inf')
    assert cells['priorDistribution'] == _FAMILIES[keyword][2]


# --------------------------------------------------------------------------- #
# The written row means the prior the PyBNF parameter has
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('keyword, shape', _CASES, ids=_CASE_IDS)
def test_native_parameter_has_the_closed_form_truncated_density(keyword, shape):
    # The parameter the row is written from: its own density is the closed form truncated to
    # the declared box. Without this, agreement between the row and libpetab would not show
    # that the row means what the fit uses.
    fp = _native(keyword, shape)
    for x in _POINTS:
        # 1e-9 relative: closed forms on both sides; the truncated mass is a difference of
        # two CDF values of order 0.1 to 1, and a log form's parameters carry a * ln 10.
        assert _theta_density(fp, x) == pytest.approx(
            _truncated_density(keyword, shape, x), rel=1e-9, abs=1e-300), x


@pytest.mark.petab
@pytest.mark.parametrize('keyword, shape', _CASES, ids=_CASE_IDS)
def test_libpetab_reads_the_row_as_the_closed_form_truncated_density(tmp_path, keyword, shape):
    # libpetab-python's reading of the written row (Parameter.prior_dist, which truncates to
    # [lowerBound, upperBound]) against the specification's truncated density, built from the
    # math-module closed forms. Its draws stay inside the declared box.
    from petab.v2.core import ParameterTable
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(_native(keyword, shape))], path)
    (par,) = ParameterTable.from_tsv(path).parameters
    assert par.estimate
    dist = par.prior_dist
    for x in _POINTS:
        assert float(dist.pdf(x)) == pytest.approx(
            _truncated_density(keyword, shape, x), rel=1e-9, abs=1e-300), x
    lo, hi = _box(keyword, shape)
    draws = [float(v) for v in dist.sample(500)]
    assert all(math.isfinite(v) and lo <= v <= hi for v in draws)


# --------------------------------------------------------------------------- #
# The importer reads the written row back to the same parameter
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('keyword, shape', _CASES, ids=_CASE_IDS)
def test_written_row_imports_to_the_same_prior_and_reflecting_box(tmp_path, keyword, shape):
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(_native(keyword, shape))], path)
    (row,) = read_parameter_table(path)
    back = free_parameter_from_row(row)
    p1, p2 = _FAMILIES[keyword][:2]
    assert back.type == keyword
    # 1e-12 relative: a log form's parameters go through * ln 10 and / ln 10.
    assert back.p1 == pytest.approx(p1, rel=1e-12)
    assert (back.p2 is None) if p2 is None else (back.p2 == pytest.approx(p2, rel=1e-12))
    assert back.value is None
    # The density, against the closed form (not against the native parameter's).
    for x in _POINTS:
        assert _theta_density(back, x) == pytest.approx(
            _truncated_density(keyword, shape, x), rel=1e-9, abs=1e-300), x

    # The reflecting box, by hand. A value past one wall folds to 2 * wall - x (on a log10
    # scale, wall**2 / x); a value inside the box is kept; with no wall on a side nothing
    # folds there.
    lo, hi = _box(keyword, shape)
    is_log = keyword.startswith('log')
    assert back.upper_bound == hi
    if lo > 0.0 or not is_log:
        assert back.lower_bound == lo
    # A log form's domain edge, theta = 0, is no wall (it is -inf in log10 theta); a linear
    # positive family's is one, as is any declared wall.
    has_lower_wall = math.isfinite(lo) and (lo > 0.0 or not is_log)
    assert back.bounded == (has_lower_wall or math.isfinite(hi))
    assert back.set_value(1.0).value == 1.0
    if math.isfinite(hi):
        want = HI ** 2 / 3.0 if is_log else 2 * HI - 3.0          # 3.0 is 0.5 past the wall
        if want >= lo:                                            # a single fold lands inside
            assert back.set_value(3.0).value == pytest.approx(want, rel=1e-12)
    else:
        assert back.set_value(3.0e6).value == 3.0e6
    if lo == LO:
        want = LO ** 2 / 0.5 if is_log else 2 * LO - 0.5          # 0.5 is 0.1 below the wall
        assert back.set_value(0.5).value == pytest.approx(want, rel=1e-12)
    elif lo == 0.0 and not is_log:
        assert back.set_value(-0.25).value == pytest.approx(0.25, rel=1e-12)
    elif lo == -INF:
        assert back.set_value(-3.0e6).value == -3.0e6


@pytest.mark.parametrize('keyword', sorted(_FAMILIES))
@pytest.mark.parametrize('shape', ['no_bounds', 'explicit_infinities'])
def test_a_row_with_no_truncation_imports_with_no_truncation(tmp_path, keyword, shape):
    # The changelog's claim, "imports back as the same parameter", for the case the issue is
    # about: no truncation box, no start value, and start points still drawn from the prior
    # (the bounds 0/inf or -inf/inf are not a finite box to draw over).
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(_native(keyword, shape))], path)
    back = free_parameter_from_row(read_parameter_table(path)[0])
    assert (back.trunc_lb, back.trunc_ub) == (None, None)
    assert back.initialization_distribution == 'prior'
    assert (back.initialization_lb, back.initialization_ub) == (None, None)
    assert back.has_bounded_support is False


_HALF_BOUNDED = ['gamma_var', 'exponential_var', 'chisquare_var', 'rayleigh_var']


@pytest.mark.xfail(strict=False, reason=(
    "Finding (low): a gamma/exponential/chisquare/rayleigh prior with an upper wall only "
    "(FreeParameter(..., lb=None, ub=2.5)) exported a blank lowerBound at main 9fd2315c, and "
    "free_parameter_from_row read that row back with initialization_distribution 'prior'. "
    "d421d049 writes lowerBound 0, so _can_initialize_from_bounds now sees the finite box "
    "[0, 2.5] and the re-imported parameter draws its start points uniformly over it "
    "('bounds'), where the native one draws from the truncated prior. The same already "
    "happens at main for a box with two walls, and import_job does not carry the field into "
    "the conf it writes, so only callers of free_parameter_from_row/free_parameters_from_file "
    "see it. Recorded in ADR-0047's #1087 amendment."))
@pytest.mark.parametrize('keyword', _HALF_BOUNDED)
def test_upper_wall_only_row_keeps_prior_initialization(tmp_path, keyword):
    # Expected, by hand: the native parameter is built with the default
    # initialization_distribution ('prior'), and the row has no column that could state
    # another one, so the parameter read back from it starts the same way.
    fp = _native(keyword, 'upper_wall_other_none')
    assert fp.initialization_distribution == 'prior'
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(fp)], path)
    back = free_parameter_from_row(read_parameter_table(path)[0])
    assert back.initialization_distribution == 'prior'


# --------------------------------------------------------------------------- #
# Every route from a conf to the exporter, on a job that also has a uniform prior
# --------------------------------------------------------------------------- #
_K2_LINE = ('gamma_var   = k2  25    0.01       '
            '# informative: shape 25, scale 0.01 -> mean 0.25, sd 0.05')

# id: (the declaration of k2 that replaces Lesson 27's, k2's expected lowerBound, upperBound
# and nominalValue, PEtab priorDistribution and priorParameters (typed by hand from the
# declaration; natural-log parameters for a log form are log10 ones * ln 10), and the lines
# the importer must write for k2).
_ROUTES = {
    'positional_gamma': (
        'gamma_var = k2 25 0.01',
        (0.0, INF, None), 'gamma', (25.0, 0.01),
        ['gamma_var = k2 25 0.01']),
    'positional_normal_with_start_point': (
        'normal_var = k2 0.25 0.05\nstart_point = k2 0.3',
        (-INF, INF, 0.3), 'normal', (0.25, 0.05),
        ['normal_var = k2 0.25 0.05', 'start_point = k2 0.3']),
    'positional_lognormal': (
        'lognormal_var = k2 -0.6 0.1',
        (0.0, INF, None), 'log-normal', (-0.6 * LN10, 0.1 * LN10),
        ['lognormal_var = k2 -0.6 0.1']),
    'positional_cauchy': (
        'cauchy_var = k2 0.25 0.05',
        (-INF, INF, None), 'cauchy', (0.25, 0.05),
        ['cauchy_var = k2 0.25 0.05']),
    'record_without_bounds': (
        'parameter: k2, prior: rayleigh, scale: 0.3',
        (0.0, INF, None), 'rayleigh', (0.3,),
        ['rayleigh_var = k2 0.3']),
    'record_without_bounds_with_initial_value': (
        'parameter: k2, prior: exponential, scale: 0.25, initial_value: 0.3',
        (0.0, INF, 0.3), 'exponential', (0.25,),
        ['exponential_var = k2 0.25', 'start_point = k2 0.3']),
    'record_log_scale_without_bounds': (
        'parameter: k2, prior: laplace, parameter_scale: log10, location: -0.6, scale: 0.1',
        (0.0, INF, None), 'log-laplace', (-0.6 * LN10, 0.1 * LN10),
        ['loglaplace_var = k2 -0.6 0.1']),
    'record_with_explicit_infinities': (
        'parameter: k2, prior: laplace, location: 0.25, scale: 0.0354, lower: -inf, upper: inf',
        (-INF, INF, None), 'laplace', (0.25, 0.0354),
        ['laplace_var = k2 0.25 0.0354']),
    'record_with_floor_and_infinity': (
        'parameter: k2, prior: gamma, shape: 25, scale: 0.01, lower: 0, upper: inf',
        (0.0, INF, None), 'gamma', (25.0, 0.01),
        ['gamma_var = k2 25 0.01']),
    'record_with_lower_wall': (
        'parameter: k2, prior: normal, mean: 0.25, sd: 0.05, lower: 0.1, upper: inf',
        (0.1, INF, None), 'normal', (0.25, 0.05),
        ['parameter: k2, prior: normal, mean: 0.25, sd: 0.05, lower: 0.1, upper: inf']),
    'record_with_upper_wall': (
        'parameter: k2, prior: chisquare, dof: 3, lower: 0, upper: 0.6, initial_value: 0.3',
        (0.0, 0.6, 0.3), 'chisquare', (3.0,),
        ['parameter: k2, prior: chisquare, dof: 3, lower: 0, upper: 0.6',
         'start_point = k2 0.3']),
    'record_log_scale_with_upper_wall': (
        'parameter: k2, prior: normal, parameter_scale: log10, mean: -0.6, sd: 0.1, '
        'lower: 0, upper: 0.6',
        (0.0, 0.6, None), 'log-normal', (-0.6 * LN10, 0.1 * LN10),
        ['parameter: k2, prior: normal, parameter_scale: log10, mean: -0.6, sd: 0.1, '
         'lower: 0, upper: 0.6']),
}


def _lesson27_job(tmp_path, declaration):
    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'tutorial' / '27_priors', job)
    conf = job / 'informative_prior.conf'
    text = conf.read_text()
    assert _K2_LINE in text
    conf.write_text(text.replace(_K2_LINE, declaration))
    return conf


def _declaration_lines(conf_path, name):
    """The imported conf's lines that declare or start ``name``, comments dropped."""
    lines = []
    for line in conf_path.read_text().splitlines():
        line = line.split('#', 1)[0].strip()
        if (line.startswith(('parameter:', 'start_point')) or '_var' in line.split('=')[0]) \
                and name in line.replace(',', ' ').replace('=', ' ').split():
            lines.append(' '.join(line.split()))
    return lines


@pytest.mark.petab
@pytest.mark.parametrize('route', sorted(_ROUTES))
def test_every_declaration_route_exports_loads_and_imports_back(tmp_path, route):
    from petab.v2 import Problem
    from petab.v2.lint import default_validation_tasks, lint_problem
    from pybnf.petab import import_job

    declaration, (lb, ub, nominal), dist, prior_parameters, imported_lines = _ROUTES[route]
    out = export_job(_lesson27_job(tmp_path, declaration), tmp_path / 'out')

    # libpetab reads the problem and finds nothing wrong with it.
    problem = Problem.from_yaml(str(out / 'problem.yaml'))
    report = lint_problem(problem)
    assert not report.has_errors(), [str(i) for i in report]
    assert not [str(i) for i in problem.validate(default_validation_tasks)]

    got = {p.id: p for p in problem.parameter_tables[0].parameters}
    assert set(got) == {'k1', 'k2'}
    k1, k2 = got['k1'], got['k2']
    assert (k2.lb, k2.ub, k2.nominal_value) == (lb, ub, nominal)
    assert str(getattr(k2.prior_distribution, 'value', k2.prior_distribution)) == dist
    # 1e-12 relative: the log forms' parameters are a product with ln 10.
    assert list(k2.prior_parameters) == pytest.approx(list(prior_parameters), rel=1e-12)
    # k1 is the conf's 'uniform_var = k1 0.05 3.0': finite bounds and no prior cell. The
    # specification gives such a row the uniform prior over its bounds once any row has a
    # prior, and requires a proper prior only of a row with an infinite bound, which k2 has.
    assert (k1.lb, k1.ub, k1.prior_distribution) == (0.05, 3.0, None)
    assert problem.has_map_objective
    priors = problem.get_priors()
    assert set(priors) == {'k1', 'k2'}
    assert float(priors['k1'].pdf(1.0)) == pytest.approx(1.0 / (3.0 - 0.05), rel=1e-12)
    starts = problem.sample_parameter_startpoints(n_starts=200)
    assert starts.shape == (200, 2)
    assert all(math.isfinite(v) for v in starts.ravel())
    assert all(0.05 <= v <= 3.0 for v in starts[:, 0])
    assert all(lb <= v <= ub for v in starts[:, 1])

    # PyBNF's importer writes the declaration back; a second export is the same table.
    imported = Path(import_job(out / 'problem.yaml', tmp_path / 'imported', job_type='de'))
    (conf,) = imported.glob('*.conf')
    assert _declaration_lines(conf, 'k2') == imported_lines
    assert _declaration_lines(conf, 'k1') == ['uniform_var = k1 0.05 3']
    again = export_job(conf, tmp_path / 'again')
    assert (again / 'parameters.tsv').read_text() == (out / 'parameters.tsv').read_text()


def test_log_form_with_a_non_positive_start_point_is_not_exported_below_its_bound(tmp_path):
    # Expected, by hand: a log-normal parameter is positive (the specification's Domain for
    # log-normal is (0, inf)), so -0.1 is not a value it can start at. docs/petab.rst says an
    # out-of-box start point "is refused at export rather than written as a bound". Either
    # the export refuses, or the row it writes keeps nominalValue inside its own bounds.
    from pybnf.printing import PybnfError
    conf = _lesson27_job(tmp_path, 'lognormal_var = k2 -0.6 0.1\nstart_point = k2 -0.1')
    try:
        out = export_job(conf, tmp_path / 'out')
    except PybnfError:
        return
    cells = _raw_cells(out / 'parameters.tsv')['k2']
    assert float(cells['lowerBound']) <= float(cells['nominalValue']) <= float(cells['upperBound'])


@pytest.mark.petab
def test_fit_and_mutated_parameter_exports_its_support_on_the_ref_row(tmp_path):
    # Lesson 47's 'ko' condition sets the free parameter kr, so the parameter table carries
    # it as kr__REF. Declared 'gamma_var = kr 4 0.1' (typed here), that row is an untruncated
    # gamma: bounds 0 and inf, priorParameters 4;0.1.
    from petab.v2 import Problem
    from petab.v2.lint import lint_problem
    from pybnf.petab import import_job

    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'tutorial' / '47_condition_perturbations', job)
    conf = job / 'condition_perturbations.conf'
    text = conf.read_text()
    old = 'uniform_var = kr  0.02  2.0'
    assert old in text
    conf.write_text(text.replace(old, 'gamma_var = kr 4 0.1'))
    out = export_job(conf, tmp_path / 'out')

    cells = _raw_cells(out / 'parameters.tsv')
    assert set(cells) == {'kf', 'kr__REF'}
    assert (cells['kr__REF']['lowerBound'], cells['kr__REF']['upperBound']) == ('0', 'inf')
    assert (cells['kr__REF']['priorDistribution'], cells['kr__REF']['priorParameters']) == (
        'gamma', '4;0.1')

    problem = Problem.from_yaml(str(out / 'problem.yaml'))
    report = lint_problem(problem)
    assert not report.has_errors(), [str(i) for i in report]
    ref = {p.id: p for p in problem.parameter_tables[0].parameters}['kr__REF']
    # gamma(shape 4, scale 0.1) at its mode 0.3, by hand: x^3 exp(-x/0.1) / (3! * 0.1^4).
    assert float(ref.prior_dist.pdf(0.3)) == pytest.approx(
        0.3 ** 3 * math.exp(-3.0) / (6.0 * 0.1 ** 4), rel=1e-9)

    imported = Path(import_job(out / 'problem.yaml', tmp_path / 'imported', job_type='de'))
    (iconf,) = imported.glob('*.conf')
    assert _declaration_lines(iconf, 'kr') == ['gamma_var = kr 4 0.1']
