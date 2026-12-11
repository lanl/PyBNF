"""Export of a prior with no truncation bounds to PEtab v2 (lanl/PyBNF#1087).

PEtab v2 requires ``lowerBound`` and ``upperBound`` on every estimated parameter, and
libpetab-python's typed reader (0.10.0 and 0.11.0) refuses a blank one with "Estimated
parameter must have lower and upper bounds set". The exporter used to leave both cells blank
for an untruncated ``normal``/``laplace``/``cauchy``/``gamma``/``exponential``/``chisquare``/
``rayleigh`` prior or a log form, and the open side of a one-sided box blank too. It now
writes the family's natural support there.

Every expected value comes from one of:

* **the support of each distribution, typed by hand**: normal, laplace and cauchy are defined
  on the whole real line; gamma, exponential, chi-square and Rayleigh on ``[0, inf)``; the
  log forms on ``theta > 0``;
* **scipy.stats densities**, an implementation that goes through neither PyBNF nor
  libpetab-python, with each prior's parameters typed from the conf numbers;
* **libpetab-python**: its ``ParameterTable`` reader, ``Problem.from_yaml`` and
  ``lint_problem``.

None comes from PyBNF's own output.
"""
import math
import shutil
from pathlib import Path

import pytest
from scipy import stats

from pybnf.petab.parameters import (
    free_parameter_from_row,
    free_parameters_from_file,
    petab_parameter_row,
    write_parameter_table,
)
from pybnf.pset import FreeParameter

_REPO = Path(__file__).resolve().parents[1]
_LN10 = math.log(10.0)
INF = math.inf

# keyword, p1, p2, PEtab priorDistribution, the family's support in theta (typed by hand),
# and a scipy density of the untruncated prior over theta built from the same numbers. The
# log forms' p1/p2 are PyBNF's log10 location/scale, so their natural-log parameters are
# p * ln 10 and the median is 10**p1.
_UNTRUNCATED = [
    ('normal_var', 0.25, 0.05, 'normal', (-INF, INF), stats.norm(0.25, 0.05)),
    ('laplace_var', 0.25, 0.0354, 'laplace', (-INF, INF), stats.laplace(0.25, 0.0354)),
    ('cauchy_var', 1.0, 2.0, 'cauchy', (-INF, INF), stats.cauchy(1.0, 2.0)),
    ('gamma_var', 25.0, 0.01, 'gamma', (0.0, INF), stats.gamma(25.0, scale=0.01)),
    ('exponential_var', 2.0, None, 'exponential', (0.0, INF), stats.expon(scale=2.0)),
    ('chisquare_var', 3.0, None, 'chisquare', (0.0, INF), stats.chi2(3.0)),
    ('rayleigh_var', 1.5, None, 'rayleigh', (0.0, INF), stats.rayleigh(scale=1.5)),
    ('lognormal_var', -0.6, 0.1, 'log-normal', (0.0, INF),
     stats.lognorm(0.1 * _LN10, scale=10 ** -0.6)),
    ('loglaplace_var', -0.6, 0.1, 'log-laplace', (0.0, INF),
     stats.loglaplace(1.0 / (0.1 * _LN10), scale=10 ** -0.6)),
]
_IDS = [case[0] for case in _UNTRUNCATED]

# One-sided boxes declared with one side left as None, and the bounds PEtab must carry: the
# declared wall, and the support (typed by hand, as above) on the open side.
_ONE_SIDED = [
    ('normal_var', 1.0, 0.5, None, 5.0, (-INF, 5.0), stats.norm(1.0, 0.5)),
    ('normal_var', 1.0, 0.5, 0.5, None, (0.5, INF), stats.norm(1.0, 0.5)),
    ('gamma_var', 2.0, 1.0, None, 5.0, (0.0, 5.0), stats.gamma(2.0, scale=1.0)),
    ('exponential_var', 2.0, None, 1.0, None, (1.0, INF), stats.expon(scale=2.0)),
    ('lognormal_var', 0.0, 0.3, None, 5.0, (0.0, 5.0),
     stats.lognorm(0.3 * _LN10, scale=1.0)),
]
_ONE_SIDED_IDS = ['normal_upper_wall', 'normal_lower_wall', 'gamma_upper_wall',
                  'exponential_lower_wall', 'lognormal_upper_wall']


def _points(support, dist):
    """Interior test points: the 10th, 50th and 90th percentiles of the untruncated prior,
    kept inside ``support``."""
    lo, hi = support
    xs = [float(dist.ppf(q)) for q in (0.1, 0.5, 0.9)]
    return [x for x in xs if lo < x < hi]


# --------------------------------------------------------------------------- #
# The row the exporter builds
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('keyword, p1, p2, dist, support, _ref', _UNTRUNCATED, ids=_IDS)
def test_untruncated_prior_writes_its_support_as_bounds(keyword, p1, p2, dist, support, _ref):
    row = petab_parameter_row(FreeParameter('k', keyword, p1, p2))
    assert row.prior_distribution == dist
    assert (row.lower_bound, row.upper_bound) == support


@pytest.mark.parametrize('keyword, p1, p2, lb, ub, bounds, _ref', _ONE_SIDED,
                         ids=_ONE_SIDED_IDS)
def test_one_sided_box_writes_the_support_on_its_open_side(keyword, p1, p2, lb, ub, bounds,
                                                          _ref):
    fp = FreeParameter('k', keyword, p1, p2, bounded=True, lb=lb, ub=ub)
    row = petab_parameter_row(fp)
    assert (row.lower_bound, row.upper_bound) == bounds


def test_written_table_has_no_blank_bound_cell(tmp_path):
    # Read back without a TSV library, so an empty cell shows as ''. The cell text is what
    # PyBNF's number formatter writes for 0.0 and the infinities: '0', '-inf', 'inf'.
    rows = [petab_parameter_row(FreeParameter(f'k{i}', kw, p1, p2))
            for i, (kw, p1, p2, *_rest) in enumerate(_UNTRUNCATED)]
    path = tmp_path / 'parameters.tsv'
    write_parameter_table(rows, path)
    lines = [line.split('\t') for line in path.read_text().splitlines()]
    header, body = lines[0], lines[1:]
    lo, hi = header.index('lowerBound'), header.index('upperBound')
    got = [(cells[lo], cells[hi]) for cells in body]
    expected = [('-inf', 'inf')] * 3 + [('0', 'inf')] * 6
    assert got == expected


# --------------------------------------------------------------------------- #
# Import round trip: the written bounds read back as no truncation
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('keyword, p1, p2, dist, support, ref', _UNTRUNCATED, ids=_IDS)
def test_written_bounds_import_as_the_same_untruncated_prior(keyword, p1, p2, dist, support,
                                                              ref):
    fp = FreeParameter('k', keyword, p1, p2)
    back = free_parameter_from_row(petab_parameter_row(fp))
    assert back.type == keyword
    assert (back.trunc_lb, back.trunc_ub) == (None, None)
    assert back.bounded == fp.bounded
    # The density over theta against scipy's untruncated density. PyBNF's prior_logpdf
    # takes theta but returns the density over its sampling space (u = log10 theta for a
    # log form), so it is moved to theta by the change of variables p_theta = p_u / (theta ln 10).
    for x in _points(support, ref):
        logp = back.prior_logpdf(x)
        if keyword.startswith('log'):
            logp -= math.log(x * _LN10)
        # 1e-9 relative: the log forms' parameters pass through * ln 10 and / ln 10, a few
        # ulps; the density itself is evaluated in closed form on both sides.
        assert math.exp(logp) == pytest.approx(ref.pdf(x), rel=1e-9)


@pytest.mark.parametrize('keyword, p1, p2, lb, ub, bounds, _ref', _ONE_SIDED,
                         ids=_ONE_SIDED_IDS)
def test_one_sided_box_imports_with_the_same_wall(keyword, p1, p2, lb, ub, bounds, _ref):
    fp = FreeParameter('k', keyword, p1, p2, bounded=True, lb=lb, ub=ub)
    back = free_parameter_from_row(petab_parameter_row(fp))
    assert back.type == keyword and back.bounded
    # The declared wall comes back exactly; the open side comes back as an open side.
    wall_lo, wall_hi = bounds
    if lb is not None:
        assert back.trunc_lb == wall_lo
    if ub is not None:
        assert back.trunc_ub == wall_hi
    assert back.upper_bound == (INF if ub is None else ub)


# --------------------------------------------------------------------------- #
# libpetab-python reads the written table, and its prior is the untruncated one
# --------------------------------------------------------------------------- #
@pytest.mark.petab
def test_libpetab_reads_every_row_and_its_prior_density_is_scipys(tmp_path):
    from petab.v2.core import ParameterTable

    fps = [FreeParameter(f'k{i}', kw, p1, p2)
           for i, (kw, p1, p2, *_rest) in enumerate(_UNTRUNCATED)]
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(fp) for fp in fps], path)
    table = ParameterTable.from_tsv(path)   # refused a blank bound before #1087
    got = {p.id: p for p in table.parameters}
    for i, (_kw, _p1, _p2, _dist, support, ref) in enumerate(_UNTRUNCATED):
        p = got[f'k{i}']
        assert (p.lb, p.ub) == support
        for x in _points(support, ref):
            # libpetab truncates the prior to [lb, ub]; at the support that removes no
            # mass, so the density equals scipy's untruncated one. 1e-9 relative as above.
            assert float(p.prior_dist.pdf(x)) == pytest.approx(ref.pdf(x), rel=1e-9)


@pytest.mark.petab
def test_libpetab_truncates_a_one_sided_prior_at_its_wall_only(tmp_path):
    from petab.v2.core import ParameterTable

    fps = [FreeParameter(f'k{i}', kw, p1, p2, bounded=True, lb=lb, ub=ub)
           for i, (kw, p1, p2, lb, ub, *_rest) in enumerate(_ONE_SIDED)]
    path = tmp_path / 'parameters.tsv'
    write_parameter_table([petab_parameter_row(fp) for fp in fps], path)
    got = {p.id: p for p in ParameterTable.from_tsv(path).parameters}
    for i, (_kw, _p1, _p2, _lb, _ub, bounds, ref) in enumerate(_ONE_SIDED):
        p = got[f'k{i}']
        lo, hi = bounds
        assert (p.lb, p.ub) == bounds
        # The density truncated at the wall: scipy's density divided by the mass inside
        # [lo, hi]. The open side removes no mass (cdf(-inf) = cdf(0) = 0 for these
        # families, cdf(inf) = 1).
        mass = ref.cdf(hi) - ref.cdf(lo)
        for x in _points(bounds, ref):
            assert float(p.prior_dist.pdf(x)) == pytest.approx(ref.pdf(x) / mass, rel=1e-9)


# --------------------------------------------------------------------------- #
# The five shipped examples #1087 lists: export, load, lint, read back
# --------------------------------------------------------------------------- #
# (lesson folder, conf, {free parameter: (keyword, p1, p2, bounds)}), typed from the confs.
_SHIPPED = [
    ('27_priors', 'informative_prior.conf',
     {'k1': ('uniform_var', 0.05, 3.0, (0.05, 3.0)),
      'k2': ('gamma_var', 25.0, 0.01, (0.0, INF))}),
    ('32_prior_gallery', 'gamma_prior.conf',
     {'k1': ('uniform_var', 0.05, 3.0, (0.05, 3.0)),
      'k2': ('gamma_var', 25.0, 0.01, (0.0, INF))}),
    ('32_prior_gallery', 'laplace_prior.conf',
     {'k1': ('uniform_var', 0.05, 3.0, (0.05, 3.0)),
      'k2': ('laplace_var', 0.25, 0.0354, (-INF, INF))}),
    ('32_prior_gallery', 'normal_prior.conf',
     {'k1': ('uniform_var', 0.05, 3.0, (0.05, 3.0)),
      'k2': ('normal_var', 0.25, 0.05, (-INF, INF))}),
    ('44_initialization', 'prior_seeded.conf',
     {'alpha': ('normal_var', 1.2, 0.2, (-INF, INF)),
      'gamma': ('normal_var', 0.8, 0.15, (-INF, INF))}),
]


@pytest.mark.petab
@pytest.mark.parametrize('folder, conf, expected', _SHIPPED,
                         ids=[f'{f}/{c}' for f, c, _ in _SHIPPED])
def test_shipped_example_exports_loads_and_lints_clean(tmp_path, folder, conf, expected):
    from petab.v2 import Problem
    from petab.v2.lint import lint_problem
    from pybnf.petab.export import export_job

    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'tutorial' / folder, job)
    out = export_job(job / conf, tmp_path / 'out')
    problem = Problem.from_yaml(str(out / 'problem.yaml'))   # refused before #1087
    report = lint_problem(problem)
    assert not report.has_errors(), [str(issue) for issue in report]

    got = {p.id: p for p in problem.parameter_tables[0].parameters}
    for name, (_kw, _p1, _p2, bounds) in expected.items():
        assert (got[name].lb, got[name].ub) == bounds

    # PyBNF's importer reads the exported table back to the declared priors, untruncated.
    back = {fp.name: fp for fp in free_parameters_from_file(out / 'parameters.tsv')}
    for name, (kw, p1, p2, _bounds) in expected.items():
        fp = back[name]
        assert fp.type == kw
        assert (fp.p1, fp.p2) == pytest.approx((p1, p2), rel=1e-12)
        if kw != 'uniform_var':
            assert (fp.trunc_lb, fp.trunc_ub) == (None, None)


# --------------------------------------------------------------------------- #
# A log-scaled start point must be positive, at export as when the fit loads
# --------------------------------------------------------------------------- #
# With bounds written, a non-positive start on an untruncated log form would be a
# nominalValue below the row's own lowerBound of 0; the fit refuses the same start point at
# load ("non-positive start point for log-scaled parameter"). Both spellings of a start point
# reach the export: a `start_point` line and a record's `initial_value`.
_LOG_DECLARATIONS = {
    'lognormal_line': ('lognormal_var = k2 -0.6 0.1', 'start_point = k2 {v}'),
    'loglaplace_line': ('loglaplace_var = k2 -0.6 0.1', 'start_point = k2 {v}'),
    'lognormal_record': ('parameter: k2, prior: normal, parameter_scale: log10, mean: -0.6, '
                         'sd: 0.1, initial_value: {v}', ''),
}


def _lesson27_with(tmp_path, declaration, start_line):
    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'tutorial' / '27_priors', job)
    conf = job / 'informative_prior.conf'
    text = conf.read_text()
    old = 'gamma_var   = k2  25    0.01'
    assert old in text
    text = text.replace(old, declaration)
    conf.write_text(text + ('\n' + start_line + '\n' if start_line else ''))
    return conf


@pytest.mark.parametrize('value', ['-0.1', '0'])
@pytest.mark.parametrize('route', sorted(_LOG_DECLARATIONS))
def test_non_positive_log_start_point_is_refused_at_export(tmp_path, route, value):
    from pybnf.petab.export import export_job
    from pybnf.printing import PybnfError

    declaration, start = _LOG_DECLARATIONS[route]
    conf = _lesson27_with(tmp_path, declaration.format(v=value), start.format(v=value))
    with pytest.raises(PybnfError, match="non-positive start point for log-scaled parameter 'k2'"):
        export_job(conf, tmp_path / 'out')
    assert not (tmp_path / 'out' / 'parameters.tsv').exists()


@pytest.mark.parametrize('route', sorted(_LOG_DECLARATIONS))
def test_positive_log_start_point_is_written_inside_the_bounds(tmp_path, route):
    from pybnf.petab.export import export_job

    declaration, start = _LOG_DECLARATIONS[route]
    conf = _lesson27_with(tmp_path, declaration.format(v='0.3'), start.format(v='0.3'))
    out = export_job(conf, tmp_path / 'out')
    lines = [line.split('\t') for line in (out / 'parameters.tsv').read_text().splitlines()]
    header = lines[0]
    k2 = dict(zip(header, next(cells for cells in lines[1:] if cells[0] == 'k2')))
    # Typed by hand: the log form's support [0, inf], and the start point 0.3 inside it.
    assert (k2['lowerBound'], k2['upperBound'], k2['nominalValue']) == ('0', 'inf', '0.3')
