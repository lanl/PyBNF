"""Independent review (round 4) of lanl/PyBNF#1079 at 1080f886: the stop_if rewrite
``_stop_condition_at_output_steps``, after 730771b2 limited it to "real arithmetic".

What the tests here add to the earlier reviewers' files:

* ``**`` (the load check passes it as two ``*`` tokens). Python gives a *complex* number for
  a negative real constant raised to a fractional real constant, so a condition made only of
  nodes in ``_REAL_ARITHMETIC`` and real constants can still have a value that is not real.
  As written, bngsim 0.18 and later refuse it ("gives complex"), on main too, and BNG2.pl
  refuses every ``**`` condition (muParser error). Wrapped, ``((0-1)**0.5) != 0`` is True.
  Reviewer 3's sweep stops at four tokens and has no complex ``**``, so it does not reach
  this. The fix hands over every condition that holds ``**`` as written, as on main.
* Conditions that the bridge reads as BNG2.pl does only once wrapped and that no earlier
  test runs end to end: a comparison in arithmetic that is negative where it is false, a
  NaN operand of a comparison, a negative constant, whitespace inside the condition, and
  deep parentheses.

Oracles: BNG2.pl 2.9.3's own rows, the closed form A(t) = 1000 exp(-0.1 t), and, for the
sweep, Python's value of the condition as written read by run_network's rule (a value is met
where it is not zero, NaN included; a comparison is 1 or 0).
"""

import ast
import itertools
import math

import numpy as np
import pytest

from pybnf.bngsim_model.net_model import _stop_condition_at_output_steps, _stop_condition_problem

from .test_bngsim_output_grid import _bng2pl, _times
from .test_stop_if_output_steps import needs_bngsim_that_refuses_non_numbers
from .test_stop_state_1010 import MODEL, _both, _exact


def _simulate(condition, options='t_end=>20,n_steps=>20'):
    return 'simulate({method=>"ode",%s,stop_if=>"%s",suffix=>"s"})' % (options, condition)


# ---------------------------------------------------------------------------------------------
# A sweep over conditions with a power
# ---------------------------------------------------------------------------------------------

_BASES = ['(0-1)', '(-8)', '-1', '2', '0', 'Atot', '(Atot-2)', '(2**0.5-3)']
_EXPONENTS = ['0.5', '(1/3)', '2', '-1', '(0-0.5)', 'Atot', '1.5']
_SHAPES = ['%s**%s', 'Atot*%s**%s', '%s**%s*Btot', 'Atot-%s**%s', '%s**%s<Atot', '%s**%s==Btot',
           '(%s**%s)/2', '-%s**%s', '%s**%s//1']
_ENVS = [dict(Atot=np.float64(a), Btot=np.float64(b))
         for a in (0.0, 1.0, 2.0, -3.0, 2.5, np.nan, np.inf) for b in (0.0, 2.0, -1.5)]


def _real_reading(value):
    """run_network's reading of a real value or a truth value, by hand: met where it is not
    zero (NaN is not zero). ``None`` for any other kind of value, which bngsim 0.18 and later
    refuse as written."""
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, float, np.integer, np.floating)):
        return not (float(value) == 0.0)
    return None


def _power_sweep():
    real, other = [], []
    for shape, base, exponent in itertools.product(_SHAPES, _BASES, _EXPONENTS):
        condition = shape % (base, exponent)
        assert _stop_condition_problem(condition, {'Atot', 'Btot'}) is None, condition
        code = compile(ast.parse(condition, mode='eval'), '<c>', 'eval')
        readings = []
        with np.errstate(all='ignore'):
            for env in _ENVS:
                try:
                    value = eval(code, {'__builtins__': {}}, dict(env))   # noqa: S307
                except Exception:   # noqa: BLE001 (raises as written and wrapped alike)
                    continue
                readings.append((env, _real_reading(value)))
        if any(met is None for _env, met in readings):
            other.append(condition)
        elif readings:
            real.append((condition, readings))
    return real, other


@pytest.fixture(scope='module')
def power_sweep():
    return _power_sweep()


def test_the_power_sweep_reaches_complex_values_and_real_ones(power_sweep):
    real, other = power_sweep
    assert {'(0-1)**0.5', 'Atot*(-8)**(1/3)', 'Atot-(0-1)**0.5', '(2**0.5-3)**1.5'} <= set(other)
    assert {'Atot**2', '2**0.5<Atot', '(Atot-2)**0.5', '-1**0.5', '(0-1)**2'} <= {c for c, _ in real}
    assert len(other) > 30 and len(real) > 300


def test_every_power_condition_is_handed_over_as_written(power_sweep):
    """Over real numbers ``**`` can be complex, and BNG2.pl refuses it, so a condition that
    holds ``**`` is handed over as written, as on main, whether its value in the sweep is real
    (``Atot**2``) or complex (``(0-1)**0.5``). (The review proposed rewriting the real-valued
    ones; that rests on bngsim handing numpy scalars, for which ``Atot**0.5`` is NaN rather
    than complex.)"""
    real, other = power_sweep
    conditions = [c for c, _r in real] + other
    assert [c for c in conditions if _stop_condition_at_output_steps(c) != c] == []


def test_a_power_condition_whose_value_is_complex_is_not_made_a_truth_value(power_sweep):
    """A negative real constant to a fractional real power is complex in Python. bngsim 0.18
    and later refuse a complex value as written ("gives complex"), as main does; the handed
    form must not turn it into a truth value. Oracle: Python's value of the condition as
    written, which is complex."""
    _real, other = power_sweep
    made_true = []
    for condition in other:
        handed = _stop_condition_at_output_steps(condition)
        for env in _ENVS:
            try:
                got = eval(handed, {'__builtins__': {}}, dict(env))   # noqa: S307
            except Exception:   # noqa: BLE001
                continue
            if isinstance(got, (bool, np.bool_)):
                made_true.append((condition, handed, got))
                break
    assert not made_true, made_true[:5]


@pytest.mark.bngsim
@needs_bngsim_that_refuses_non_numbers
@pytest.mark.parametrize('condition', ['(0-1)**0.5', 'Atot*(-8)**(1/3)', 'Atot-1000*(-1)**0.5'])
@pytest.mark.parametrize('kind', ['simulate', 'parameter_scan'])
def test_a_complex_valued_condition_is_refused_as_bng2pl_and_main_refuse_it(tmp_path, kind,
                                                                             condition):
    """BNG2.pl 2.9.3 refuses each (run_network: muParser error) and writes no rows. On main
    with bngsim 0.19 the bridge refuses each when the action runs ("gives complex at t=0").
    At 1080f886 the bridge hands ``(condition) != 0``, which is True, and writes one row at
    t = 0 with no error, from both call sites. Oracle: BNG2.pl."""
    if kind == 'simulate':
        action = _simulate(condition)
        output, written = ('simulate', 's'), 'm_s.gdat'
    else:
        action = ('parameter_scan({parameter=>"kdeg",par_scan_vals=>[0.1,0.2],method=>"ode",'
                  't_end=>20,n_steps=>20,stop_if=>"%s",suffix=>"s"})' % condition)
        output, written = ('parameter_scan', 's'), 'm_s.scan'
    code, log = _bng2pl(tmp_path, 'm', MODEL, ['generate_network({overwrite=>1})', action])
    assert (tmp_path / 'm.net').exists()
    assert code != 0 and 'muParser error' in log, log
    assert not (tmp_path / written).exists()

    import pybnf.bngsim_model as bngsim_model
    from pybnf import pset
    model = bngsim_model.BngsimModel('m', [action], [output], [], nf=str(tmp_path / 'm.net'))
    model.param_set = pset.PSet([])
    with pytest.raises(Exception, match='complex'):
        model.execute(str(tmp_path / 'run'), 'm_bngsim', 60)


# ---------------------------------------------------------------------------------------------
# Conditions the bridge reads as BNG2.pl does only once wrapped: BNG2.pl's rows
# ---------------------------------------------------------------------------------------------

def _first_step_below(c):
    """The first whole t at which 1000 exp(-0.1 t) < c, by the closed form."""
    return float(math.floor(10.0 * math.log(1000.0 / c)) + 1)


#: Each: (id, condition, the last row's time by hand).
_BY_HAND = [
    # (A<500) - 1 is -1 while A >= 500: not zero, so met at the first row. bngsim >= 0.18
    # reads a number as met where it is > 0, so as written this ran to t_end (never > 0).
    ('comparison_minus_one', '(Atot<500)-1', 0.0),
    # 1 - (A<500) is 1 until the crossing, and 2*(A<500)-1 is -1: both met at the first row.
    ('twice_comparison_minus_one', '2*(Atot<500)-1', 0.0),
    # B/B is 0/0 = NaN at t = 0, and NaN < 2 is false; at t = 1 it is 1 < 2.
    ('nan_operand_of_a_comparison', 'Btot/Btot<2', 1.0),
    # B/B - 1 is NaN at t = 0: a number that is not zero.
    ('nan_number', 'Btot/Btot-1', 0.0),
    ('negative_constant', '-5', 0.0),
    ('negative_zero', '-0.0', 20.0),
    # Whitespace in the condition (the action parser strips its ends).
    ('spaces', '  Atot   <   500  ', _first_step_below(500)),
    ('fifty_parentheses', '(' * 50 + 'Atot<500' + ')' * 50, _first_step_below(500)),
    # A*B/1000 < 160 with A + B = 1000 holds from t = 0 (B = 0) until A*B rises past 160000
    # (A < 800, t > 2.23) and never after until A < 200: met at the first row.
    ('product_met_at_the_start', 'Atot*Btot/1000<160', 0.0),
    # B - A > 0 where A < 500.
    ('difference_as_a_number_side', 'Btot-Atot>0', _first_step_below(500)),
]


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, last', [c[1:] for c in _BY_HAND], ids=[c[0] for c in _BY_HAND])
def test_the_bridge_stops_where_bng2pl_and_the_hand_calculation_stop(tmp_path, condition, last):
    """Oracle: BNG2.pl's own rows, with the last row's time worked out by hand above, and the
    closed form for the values."""
    assert _first_step_below(500) == 7.0
    bng, out = _both(tmp_path, MODEL, [_simulate(condition)], ['s'])
    times = np.arange(0.0, last + 0.5)
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(out['s']['Atot'], _exact(times)[0], rtol=1e-5)
    np.testing.assert_allclose(out['s']['Btot'], _exact(times)[1], rtol=1e-5, atol=1e-6)


@pytest.mark.parametrize('condition', ['Atot is Btot', 'Atot is not Btot', 'Atot in Btot',
                                       'Atot<5 is Btot'])
def test_an_identity_or_membership_test_reads_the_same_wrapped_as_written(condition):
    """``is``, ``is not``, ``in`` are comparison operators to Python, so with an observable
    named ``is``, ``in`` or ``not`` the rewrite wraps these. The wrapped form must give what
    the condition gives as written (a truth value, or the same error), so the rewrite changes
    nothing bngsim reads. Oracle: Python's value of the condition as written."""
    env = dict(Atot=np.float64(3.0), Btot=np.float64(3.0))
    handed = _stop_condition_at_output_steps(condition)

    def value(text):
        try:
            return eval(text, {'__builtins__': {}}, dict(env))   # noqa: S307
        except TypeError as exc:
            return type(exc)

    written = value(condition)
    assert written is TypeError or isinstance(written, bool)
    assert value(handed) == written
