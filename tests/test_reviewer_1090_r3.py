"""Third reviewer's tests for the fix of lanl/PyBNF#1090, at its third commit (346e5218): the
refusal that ``initialization_distribution = bounds`` gives a parameter with no finite box names
every side that is open.

Written by the third reviewer, not the author. Every expected value comes from one of:

* **a hand calculation in sampling space u**. A bound ``theta`` is ``u = theta`` on a linear
  scale, ``log10(theta)`` on log10 and ``ln(theta)`` on ln; a lower bound of 0 on either log
  scale is ``u = -inf``. A side is open when its ``u`` is infinite. The table of cases below
  types the open sides by hand next to each record; nothing computes them.
* **each family's support, typed by hand**: the whole line for normal, laplace, cauchy,
  logistic, gumbel and student_t; ``[0, inf)`` in ``u`` for gamma and the other positive
  families (so ``theta >= 1`` on a log scale, where ``u = 0`` is ``theta = 1``).
* **ADR-0047** (``docs/adr/0047-*.md``): on a log scale "Open-below is ``lower: 0`` (...
  ``Scale.forward(0) = log10(0) = -inf``, so a ``0`` theta-floor is exactly the open-below box
  in sampling space ``u``)"; and its #1090 amendment, "A side now truncates only where its
  bound lies strictly inside the support".
* **docs/config_keys.rst**, ``initialization_distribution``: "there is no such thing as a
  uniform draw over a half-line. The refusal names the parameter and the side that is open.
  Either close that side or leave the key at its ``prior`` default".
* **following the hint**: the sides the refusal's first hint names are closed with finite
  positive numbers typed here, every other field is left as written, and the record is built
  again. The hint is enough when that loads.
* **a hand calculation of a uniform draw in u**: over ``[a, b]`` at quantile ``q`` it is
  ``a + q (b - a)`` on a linear scale and ``a (b / a) ** q`` on a log scale (either base).
* **the refusal's own words, checked against the record the test wrote**: "half-line" is true
  of a region with exactly one open side, "open on both sides" of one with two.

None comes from PyBNF's own output.

Adapted by the author after the review, for the fourth commit of the fix, which answers its
three findings: the ``xfail`` markers are removed and the tests are otherwise unchanged.

The ``xfail`` tests were findings at 346e5218. Each is ``strict=False`` and limited to
``raises=AssertionError``, and every import is at module level, so an import error or any
other exception fails the test instead of hiding behind the marker.
"""
import math

import pytest

from .context import pset as pybnf_pset  # noqa: F401  (puts the repo root on sys.path)
from pybnf.config import Configuration
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter

INF = math.inf

_FIELDS = {
    'normal': {'mean': '0.3', 'sd': '1.1'},
    'laplace': {'location': '0.3', 'scale': '1.1'},
    'cauchy': {'location': '0.3', 'scale': '1.1'},
    'gamma': {'shape': '2', 'scale': '1.5'},
    'exponential': {'scale': '1.5'},
    'beta': {'alpha': '2', 'beta': '3'},
}
_WHOLE_LINE = ['normal', 'laplace', 'cauchy']
_POSITIVE = ['gamma', 'exponential']


def _record(family, scale, lower=None, upper=None, initialization_distribution='bounds'):
    fields = {'prior': family, 'parameter_scale': scale, **_FIELDS[family]}
    if lower is not None:
        fields['lower'], fields['upper'] = lower, upper
    c = object.__new__(Configuration)
    return c._free_parameter_from_record('k', fields, initialization_distribution)


def _refusal(build, *args, **kwargs):
    with pytest.raises(PybnfError) as exc:
        build(*args, **kwargs)
    assert "initialization_distribution = 'bounds'" in exc.value.message
    return exc.value


def _hint_sides(error):
    """The sides the refusal's first hint says to close."""
    return {side for side in ('lower', 'upper') if f"'{side}:'" in error.hints[0]}


def _said_open(error):
    """The sides the refusal's description calls open, read from its words."""
    text = error.message
    if 'open on both sides' in text:
        return {'lower', 'upper'}
    if 'open above' in text:
        return {'upper'}
    if 'open below' in text:
        return {'lower'}
    return set()


# family, scale, lower, upper as written, and the sides that are open in u, typed by hand.
_REFUSED_RECORDS = (
    # A whole-line family: every infinity, and on a log scale a 0, is an open side.
    [(f, 'linear', '-inf', 'inf', {'lower', 'upper'}) for f in _WHOLE_LINE]
    + [(f, 'linear', '-inf', '3', {'lower'}) for f in _WHOLE_LINE]
    + [(f, 'linear', '-2', 'inf', {'upper'}) for f in _WHOLE_LINE]
    + [(f, s, '0', 'inf', {'lower', 'upper'}) for f in _WHOLE_LINE for s in ('log10', 'ln')]
    + [(f, s, '0.1', 'inf', {'upper'}) for f in _WHOLE_LINE for s in ('log10', 'ln')]
    # A positive family: u >= 0, so 'lower: 0' (linear) or 'lower: 1' (log, u = 0) is its
    # closed floor and only the upper side is open.
    + [(f, 'linear', '0', 'inf', {'upper'}) for f in _POSITIVE]
    + [(f, 'linear', '0.5', 'inf', {'upper'}) for f in _POSITIVE]
    + [(f, s, '1', 'inf', {'upper'}) for f in _POSITIVE for s in ('log10', 'ln')]
    + [(f, s, '2', 'inf', {'upper'}) for f in _POSITIVE for s in ('log10', 'ln')]
)
_IDS = [f'{f}-{s}[{lo},{hi}]' for f, s, lo, hi, _open in _REFUSED_RECORDS]


# --------------------------------------------------------------------------- #
# 1. The record path: the description is true and the hint names the open sides
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('family, scale, lower, upper, open_in_u', _REFUSED_RECORDS, ids=_IDS)
def test_refusal_describes_and_names_exactly_the_sides_open_in_u(family, scale, lower, upper,
                                                                 open_in_u):
    error = _refusal(_record, family, scale, lower, upper)
    assert _said_open(error) == open_in_u
    assert _hint_sides(error) == open_in_u
    # "half-line" is a region with one open side, and only that.
    assert ('half-line' in error.message) is (len(open_in_u) == 1)
    assert ('no region to draw over' in error.message) is (len(open_in_u) == 2)
    # The bounds are printed as written, in the parameter's own units.
    assert f'lower {float(lower)!r}, upper {float(upper)!r}' in error.message
    assert 'declares no bounds' not in error.message
    if scale != 'linear' and lower == '0':
        assert f'sampled in {scale}' in error.message


@pytest.mark.parametrize('family, scale, lower, upper, open_in_u', _REFUSED_RECORDS, ids=_IDS)
def test_following_the_hint_gives_a_record_that_loads_and_draws_over_its_box(
        family, scale, lower, upper, open_in_u):
    error = _refusal(_record, family, scale, lower, upper)
    # Close the sides the hint names (not the ones this test knows are open) with finite
    # positive numbers inside every support used here; keep the other side as written.
    sides = _hint_sides(error)
    new_lower = '1.25' if 'lower' in sides else lower
    new_upper = '5' if 'upper' in sides else upper
    fp = _record(family, scale, new_lower, new_upper)
    assert fp.has_bounded_initialization is True

    a, b = float(new_lower), float(new_upper)
    for q in (0.0, 0.25, 0.5, 1.0):
        # Hand calculation: uniform in u over the box.
        expected = a + q * (b - a) if scale == 'linear' else a * (b / a) ** q
        assert fp.initial_value_from_quantile(q).value == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize('scale', ['log10', 'ln'])
def test_both_infinities_on_a_log_scale_are_refused_as_open_on_both_sides(scale):
    # ADR-0047: on a log scale the open lower side is spelled 0; '-inf' is taken as that. Both
    # sides are open in u whichever way the lower one is spelled.
    error = _refusal(_record, 'normal', scale, '-inf', 'inf')
    assert _said_open(error) == {'lower', 'upper'}
    assert _hint_sides(error) == {'lower', 'upper'}
    assert 'half-line' not in error.message


# --------------------------------------------------------------------------- #
# 2. The legacy keyword lines (no bounds to write) and records that write none
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('keyword, p2, open_in_u', [
    ('normal_var', 1.1, {'lower', 'upper'}), ('lognormal_var', 1.1, {'lower', 'upper'}),
    ('lnnormal_var', 1.1, {'lower', 'upper'}), ('laplace_var', 1.1, {'lower', 'upper'}),
    # gamma's own floor (u = 0) closes the lower side, on every scale.
    ('gamma_var', 1.5, {'upper'}), ('loggamma_var', 1.5, {'upper'}),
    ('exponential_var', None, {'upper'}),
])
def test_a_legacy_line_is_told_it_declares_no_bounds(keyword, p2, open_in_u):
    # Config._load_variables builds a two-number line as FreeParameter(name, keyword, p1, p2,
    # initialization_distribution=...): no bounds can be written on it.
    error = _refusal(FreeParameter, 'k', keyword, 2.0, p2, initialization_distribution='bounds')
    assert 'k declares no bounds' in error.message
    assert 'its bounds are' not in error.message
    assert _hint_sides(error) == open_in_u


def test_a_legacy_uniform_line_draws_over_its_two_numbers():
    # uniform_var = k 0.5 4 [b|u]: the two numbers are the box whichever flag is written.
    for flag in (True, False):
        fp = FreeParameter('k', 'uniform_var', 0.5, 4.0, bounded=flag,
                           initialization_distribution='bounds')
        assert fp.initial_value_from_quantile(0.5).value == pytest.approx(2.25, rel=1e-12)
    fp = FreeParameter('k', 'loguniform_var', 0.5, 8.0, initialization_distribution='bounds')
    assert fp.initial_value_from_quantile(0.5).value == pytest.approx(2.0, rel=1e-12)


# --------------------------------------------------------------------------- #
# 3. What is not a refusal is as it was: a finite box loads and is drawn over
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize('family, scale, lower, upper, box', [
    ('normal', 'linear', '-2', '3', (-2.0, 3.0)),
    ('normal', 'log10', '0.1', '3', (0.1, 3.0)),
    ('normal', 'ln', '0.1', '3', (0.1, 3.0)),
    ('gamma', 'linear', '0', '3', (0.0, 3.0)),        # the support floor and a real wall
    ('gamma', 'linear', '0.5', '3', (0.5, 3.0)),
    ('gamma', 'log10', '1', '3', (1.0, 3.0)),         # u in [0, log10 3]
    ('beta', 'linear', '0', '1', (0.0, 1.0)),         # beta keeps its declared box
    ('beta', 'linear', '0.2', '0.8', (0.2, 0.8)),
    ('beta', 'log10', '1', '10', (1.0, 10.0)),        # u in [0, 1]
])
def test_a_finite_box_is_not_refused_and_is_drawn_over_uniformly_in_u(family, scale, lower,
                                                                      upper, box):
    fp = _record(family, scale, lower, upper)
    a, b = box
    for q in (0.0, 0.3, 1.0):
        expected = a + q * (b - a) if scale == 'linear' else a * (b / a) ** q
        assert fp.initial_value_from_quantile(q).value == pytest.approx(expected, rel=1e-12,
                                                                        abs=1e-15)


def test_a_beta_never_meets_this_refusal():
    # Its support [0, 1] is a finite box in u on every scale, with or without written bounds.
    for scale, top in (('linear', 1.0), ('log10', 10.0), ('ln', math.e)):
        fp = _record('beta', scale)
        assert fp.initial_value_from_quantile(1.0).value == pytest.approx(top, rel=1e-12)


# --------------------------------------------------------------------------- #
# 4. Findings at 346e5218
# --------------------------------------------------------------------------- #
# Was a finding at 346e5218 (low); answered by the commit after it.
@pytest.mark.parametrize('scale', ['log10', 'ln'])
def test_a_log_record_open_below_only_is_told_to_close_its_lower_side(scale):
    error = _refusal(_record, 'normal', scale, '0', '3')
    # docs/config_keys.rst: "The refusal names the parameter and the side that is open."
    assert _hint_sides(error) == {'lower'}


@pytest.mark.parametrize('scale', ['log10', 'ln'])
def test_closing_the_lower_side_of_that_record_is_enough(scale):
    # The control for the finding above: the hand-chosen remedy does load.
    fp = _record('normal', scale, '0.1', '3')
    assert fp.initial_value_from_quantile(0.5).value == pytest.approx(math.sqrt(0.3), rel=1e-12)


# Was a finding at 346e5218 (low); answered by the commit after it.
@pytest.mark.parametrize('keyword, lb', [('loggamma_var', 0.0), ('lngamma_var', 0.0),
                                         ('gamma_var', -INF)])
def test_a_positive_family_built_open_below_its_floor_is_a_half_line(keyword, lb):
    # The control: a finite upper bound alone is a box, [floor, 3].
    fp = FreeParameter('k', keyword, 2.0, 1.5, lb=lb, ub=3.0,
                       initialization_distribution='bounds')
    floor = 0.0 if keyword == 'gamma_var' else 1.0
    assert fp.initial_value_from_quantile(0.0).value == pytest.approx(floor, abs=1e-15)
    assert fp.initial_value_from_quantile(1.0).value == pytest.approx(3.0, rel=1e-12)

    error = _refusal(FreeParameter, 'k', keyword, 2.0, 1.5, lb=lb, ub=INF,
                     initialization_distribution='bounds')
    assert 'no region to draw over' not in error.message
    assert _hint_sides(error) == {'upper'}


# Was a finding at 346e5218 (low); answered by the commit after it.
@pytest.mark.parametrize('keyword', ['lognormal_var', 'lnnormal_var', 'loguniform_var'])
def test_explicit_initialization_bounds_open_on_both_sides_get_a_hint_for_both(keyword):
    error = _refusal(FreeParameter, 'k', keyword, 0.5, 4.0,
                     initialization_distribution='bounds',
                     initialization_lb=0.0, initialization_ub=INF)
    assert _said_open(error) == {'lower', 'upper'}          # true, and new in 346e5218
    assert _hint_sides(error) == _said_open(error)


@pytest.mark.parametrize('keyword', ['normal_var', 'lognormal_var', 'uniform_var'])
def test_explicit_initialization_bounds_of_both_infinities_are_open_on_both_sides(keyword):
    # The other caller, where 346e5218's new text is true and the hint agrees with it.
    error = _refusal(FreeParameter, 'k', keyword, 0.5, 4.0,
                     initialization_distribution='bounds',
                     initialization_lb=-INF, initialization_ub=INF)
    assert 'the initialization bounds declared for it are lower -inf, upper inf' in error.message
    assert _said_open(error) == {'lower', 'upper'}
    assert _hint_sides(error) == {'lower', 'upper'}
    assert 'half-line' not in error.message


@pytest.mark.parametrize('ilb, iub, open_side', [(0.0, INF, 'upper'), (-INF, 2.0, 'lower')])
def test_explicit_initialization_bounds_with_one_open_side_keep_the_half_line_text(
        ilb, iub, open_side):
    # Linear scale: 0 is an ordinary number, so (0, inf) is a half-line, as before.
    error = _refusal(FreeParameter, 'k', 'normal_var', 0.3, 1.1,
                     initialization_distribution='bounds',
                     initialization_lb=ilb, initialization_ub=iub)
    assert _said_open(error) == {open_side}
    assert _hint_sides(error) == {open_side}
    assert 'half-line' in error.message
