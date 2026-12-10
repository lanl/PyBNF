"""Independent review (round 5) of lanl/PyBNF#1079 at 84ee6a2c: the stop_if rewrite
``_stop_condition_at_output_steps``, after 84ee6a2c took ``**`` out of what it wraps.

The question of this round: can a condition the load check accepts, and the rewrite still
wraps, have a value that is neither a real number nor a truth value, or read differently
wrapped than run_network reads it? What the tests here add to the earlier reviewers' files:

* A random sweep, deeper than the earlier token sweeps (nested to depth 4, 4,000 conditions),
  over everything the rewrite can still wrap and the two things it must not: ``+ - * / //``,
  unary ``+ -``, one comparison anywhere in the arithmetic (so truth values in arithmetic),
  ``1e400`` (inf), a 30-digit integer, ``**`` and ``()``. Each is evaluated with the values
  bngsim 0.19 binds (numpy float64, checked here against bngsim itself) and again with plain
  Python floats, which bngsim does not bind today but for which Python's arithmetic differs
  (``x/0`` raises, a negative float to a fractional power is complex).
* Conditions no earlier file runs end to end, each against BNG2.pl's rows: a truth value
  times a negative number, unary ``+`` and ``-`` of a number, 0/0 and x/0 from a truth value
  or an observable, an overflow to inf, and a condition whose value changes sign without
  passing through a row at which it is zero.
* The depth at which wrapping itself breaks a condition: Python's tokenizer stops at 200
  nested parentheses and the wrap adds one (a finding of this review, not fixed at 84ee6a2c).

Oracles: BNG2.pl 2.9.3's own rows; the closed form A(t) = 1000 exp(-0.1 t), B = 1000 - A; and,
for the sweep, Python's own value of the condition as written, read by run_network's rule
worked by hand (a truth value as itself; a number met where it is not zero, NaN included).
"""

import ast
import math
import random

import numpy as np
import pytest

from pybnf.bngsim_model.net_model import _stop_condition_at_output_steps, _stop_condition_problem

from .test_stop_state_1010 import MODEL, _both, _exact, _scan_both
from .test_bngsim_output_grid import _times


def _simulate(condition, options='t_end=>20,n_steps=>20'):
    return 'simulate({method=>"ode",%s,stop_if=>"%s",suffix=>"s"})' % (options, condition)


# ---------------------------------------------------------------------------------------------
# A random sweep over what the rewrite wraps, and over ** and () which it must not
# ---------------------------------------------------------------------------------------------

_ATOMS = ['Atot', 'Btot', 'Atot', 'Btot', '0', '1', '2', '3', '0.5', '0.0', '1e308', '1e400',
          '9' * 30, '500']
_BINARY = ['+', '-', '*', '/', '//']
_EXPONENTS = ['0.5', '2', '(1/3)', '(0-0.5)', '1.5', 'Btot']
_COMPARE = ['<', '<=', '>', '>=', '==', '!=']
_VALUES = [0.0, -0.0, 1.0, -1.0, 2.0, 0.5, -3.5, 500.0, 1e308, -1e308, 5e-324,
           float('nan'), float('inf'), float('-inf')]


def _expression(rng, depth, extras):
    """A random expression: arithmetic over the atoms; with ``extras``, sometimes ``**`` or
    an empty tuple."""
    roll = rng.random()
    if depth == 0 or roll < 0.2:
        if extras and rng.random() < 0.03:
            return '()'
        return rng.choice(_ATOMS)
    if roll < 0.32:
        return '%s%s' % (rng.choice('+-'), _expression(rng, depth - 1, extras))
    if roll < 0.5:
        return '(%s)' % _expression(rng, depth - 1, extras)
    if extras and rng.random() < 0.15:
        # An exponent from a short list: a power of two long integers would not finish.
        return '%s**%s' % (_expression(rng, depth - 1, extras), rng.choice(_EXPONENTS))
    return '%s%s%s' % (_expression(rng, depth - 1, extras), rng.choice(_BINARY),
                       _expression(rng, depth - 1, extras))


def _condition(rng, extras):
    """A random condition with at most one comparison (the load check refuses two), at the
    top or inside the arithmetic, where its truth value is an operand."""
    shape = rng.random()
    left = _expression(rng, rng.randint(0, 3), extras)
    if shape < 0.35:
        return left
    compared = '%s%s%s' % (left, rng.choice(_COMPARE), _expression(rng, rng.randint(0, 3), extras))
    if shape < 0.65:
        return compared
    outer = _expression(rng, rng.randint(0, 2), extras)
    if shape < 0.8:
        return '(%s)%s%s' % (compared, rng.choice(_BINARY), outer)
    if shape < 0.95:
        return '%s%s(%s)' % (outer, rng.choice(_BINARY), compared)
    return '%s(%s)' % (rng.choice('+-'), compared)


def _holds(condition, *kinds):
    return any(isinstance(n, kinds) for n in ast.walk(ast.parse(condition, mode='eval')))


def _evaluate(code, env):
    """The value of ``code`` as bngsim evaluates a condition (no builtins), or the type of
    the exception it raises."""
    try:
        return eval(code, {'__builtins__': {}}, dict(env))   # noqa: S307
    except Exception as exc:   # noqa: BLE001
        return type(exc)


def _reading(value):
    """run_network's reading of a value, by hand: a truth value as itself, a real number met
    where it is not zero (NaN is not zero). ``None`` for any other kind of value."""
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, float, np.integer, np.floating)):
        return not (float(value) == 0.0) if not isinstance(value, int) else value != 0
    return None


def _sweep(seed=1079, count=4000):
    rng = random.Random(seed)
    # Four conditions by hand first: a complex value from constants alone, and tuples.
    conditions = ['(0-1)**0.5', 'Atot*(-8)**(1/3)', '()', '(Atot<500)+()']
    while len(conditions) < count:
        condition = _condition(rng, extras=len(conditions) % 4 == 0)
        try:
            ast.parse(condition, mode='eval')
        except SyntaxError:
            continue
        if _stop_condition_problem(condition, {'Atot', 'Btot'}) is None:
            conditions.append(condition)
    return sorted(set(conditions))


def _envs(make):
    rng = random.Random(5)
    pairs = [(a, b) for a in _VALUES for b in (0.0, 2.0, -1.5, float('nan'), float('inf'))]
    pairs += [(rng.choice(_VALUES), rng.choice(_VALUES)) for _ in range(10)]
    return [dict(Atot=make(a), Btot=make(b)) for a, b in pairs]


@pytest.fixture(scope='module')
def sweep():
    return _sweep()


def test_the_sweep_reaches_what_it_is_meant_to(sweep):
    wrapped = [c for c in sweep if _stop_condition_at_output_steps(c) != c]
    assert len(sweep) > 2500 and len(wrapped) > 1800
    assert sum(_holds(c, ast.Pow) for c in sweep) > 150
    assert sum(_holds(c, ast.Tuple) for c in sweep) > 20
    assert sum(_holds(c, ast.FloorDiv) for c in wrapped) > 300
    # A truth value as an operand of arithmetic, in a condition that is wrapped.
    assert sum(isinstance(n, ast.BinOp) and _holds_compare(n)
               for c in wrapped for n in ast.walk(ast.parse(c, mode='eval'))) > 300


def _holds_compare(node):
    return any(isinstance(n, ast.Compare) for n in ast.walk(node))


@pytest.mark.parametrize('make', [np.float64, float], ids=['numpy_float64', 'python_float'])
def test_no_wrapped_condition_has_a_value_that_is_not_real_and_each_reads_as_run_network(
        sweep, make):
    """For every condition the rewrite wraps, at every point: the condition as written is a
    truth value or a real number (so the wrap hides nothing bngsim would refuse), and the
    handed form is a truth value equal to run_network's reading of that value; or the
    condition raises, and the handed form raises the same error. With numpy float64, which
    bngsim binds, and with Python floats. Oracle: Python's value of the condition as
    written, read by the hand rule in ``_reading``."""
    envs = _envs(make)
    not_real, wrong = [], []
    with np.errstate(all='ignore'):
        for condition in sweep:
            handed = _stop_condition_at_output_steps(condition)
            if handed == condition:
                continue
            # The handed form is the condition itself (its outer parentheses may be dropped),
            # compared != 0.
            body = ast.parse(handed, mode='eval').body
            assert isinstance(body, ast.Compare) and len(body.ops) == 1, handed
            assert isinstance(body.ops[0], ast.NotEq), handed
            assert ast.dump(body.comparators[0]) == ast.dump(ast.Constant(0)), handed
            assert ast.dump(body.left) == ast.dump(ast.parse(condition, mode='eval').body), handed
            written, wrapped = compile(condition, '<c>', 'eval'), compile(handed, '<c>', 'eval')
            for env in envs:
                value = _evaluate(written, env)
                got = _evaluate(wrapped, env)
                if isinstance(value, type) and issubclass(value, Exception):
                    if got is not value:
                        wrong.append((condition, env, value, got))
                    continue
                met = _reading(value)
                if met is None:
                    not_real.append((condition, env, value))
                elif not isinstance(got, (bool, np.bool_)) or bool(got) != met:
                    wrong.append((condition, env, value, got))
    assert not not_real, not_real[:5]
    assert not wrong, wrong[:5]


def test_only_a_power_or_a_tuple_keeps_a_sweep_condition_from_being_wrapped(sweep):
    """Every sweep condition of real arithmetic and one comparison is wrapped (handed as
    written, bngsim 0.19 stops it at a crossing between output steps and reads a negative
    number as not met), and every one that holds ``**`` or ``()`` is handed over as written."""
    for condition in sweep:
        outside = _holds(condition, ast.Pow, ast.Tuple)
        assert (_stop_condition_at_output_steps(condition) == condition) == outside, condition


def test_a_power_or_a_tuple_in_the_sweep_does_give_values_that_are_not_real(sweep):
    """The reason the two are left out, shown on the sweep itself: some ``**`` condition is
    complex and some ``()`` condition is a tuple, which wrapped would read as a truth value."""
    envs = _envs(np.float64) + _envs(float)
    kinds = set()
    with np.errstate(all='ignore'):
        for condition in sweep:
            if not _holds(condition, ast.Pow, ast.Tuple):
                continue
            written = compile(condition, '<c>', 'eval')
            for env in envs:
                value = _evaluate(written, env)
                if not isinstance(value, type) and _reading(value) is None:
                    kinds.add(type(value))
    assert {complex, tuple} <= kinds


@pytest.mark.bngsim
def test_bngsim_asks_a_wrapped_condition_at_the_output_steps_alone_and_binds_numpy_values(
        tmp_path, sweep):
    """bngsim 0.19 gives an ODE run a root to stop at between output steps for a condition
    that is an ordering comparison or a number (``root_program``), and none for ``!=``. Asked
    of bngsim's own function: no wrapped sweep condition gets a root, and the plain ones it
    wraps do get one as written. And the values a condition reads during a run are numpy
    float64, not Python floats, which the sweep above assumes for what bngsim binds."""
    stop_in_run = pytest.importorskip('bngsim._stop_in_run')   # bngsim >= 0.19
    columns = {'Atot': (1, 0), 'Btot': (1, 1)}

    def root(text):
        return stop_in_run.root_program(ast.parse(text, mode='eval'), columns)

    assert root('Atot<500') is not None and root('500-Atot') is not None
    wrapped = [c for c in sweep if _stop_condition_at_output_steps(c) != c]
    assert [c for c in wrapped if root(_stop_condition_at_output_steps(c)) is not None] == []

    seen = []
    asked = stop_in_run.InRunStops.__call__

    def spy(self, row, t, state, observables, at_root):
        seen.append((type(observables[0]), at_root, float(t)))
        return asked(self, row, t, state, observables, at_root)

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(stop_in_run.InRunStops, '__call__', spy)
        _bng, out = _both(tmp_path, MODEL, [_simulate('+Btot')], ['s'])
    assert seen and all(kind is np.float64 for kind, _root, _t in seen)
    assert not any(at_root for _kind, at_root, _t in seen)
    assert [t for _kind, _root, t in seen] == [0.0, 1.0]
    np.testing.assert_allclose(_times(out['s']), [0.0, 1.0], atol=1e-12)


# ---------------------------------------------------------------------------------------------
# End to end against BNG2.pl's rows and the closed form
# ---------------------------------------------------------------------------------------------

def _first_step_below(c):
    """The first whole t at which 1000 exp(-0.1 t) < c, by the closed form."""
    return float(math.floor(10.0 * math.log(1000.0 / c)) + 1)


#: Each: (id, condition, the last row's time by hand). A = 1000 exp(-0.1 t), B = 1000 - A.
_BY_HAND = [
    # (A<500) is 0 until t = 7, then 1; times -1 it is -1 there: a number that is not zero.
    # As written, bngsim >= 0.18 reads -1 as not met, and the run went to t_end.
    ('truth_value_times_minus_one', '(Atot<500)*-1', _first_step_below(500)),
    # B is 0 at t = 0 and 95.2 at t = 1. As written, bngsim 0.19 stopped +B at its crossing
    # (t = 1.4e-25) and read -B as never met.
    ('unary_plus_of_a_number', '+Btot', 1.0),
    ('unary_minus_of_a_number', '-Btot', 1.0),
    # (A<500)/B is 0/0 = NaN at t = 0, and NaN is not zero: met at the first row.
    ('truth_value_over_zero', '(Atot<500)/Btot', 0.0),
    # (A-1000)/B is 0/0 at t = 0 as well.
    ('zero_over_zero_of_two_numbers', '(Atot-1000)/Btot', 0.0),
    # A/B is inf at t = 0 (not < 1), and A/B < 1 where A < 500.
    ('infinite_operand_of_a_comparison', 'Atot/Btot<1', _first_step_below(500)),
    # A*1e308*10 overflows to inf, which is never < 0: the run goes to t_end.
    ('overflow_never_met', 'Atot*1e308*10<0', 20.0),
    # B - 2A < 0 until A < 1000/3 (t = 10.99): 0 > B - 2A is met at the first row, and the
    # same number as a condition, B - 2A, is -2000 there: met at the first row as well.
    ('negative_number_at_the_start', 'Btot-2*Atot', 0.0),
    # B - 2A > 0 where A < 333.3: the first whole t is 11.
    ('linear_combination_compared', 'Btot-2*Atot>0', _first_step_below(1000.0 / 3.0)),
    # 199 pairs of parentheses: wrapped, 200, the most Python's tokenizer takes.
    ('parentheses_199_deep', '(' * 199 + 'Atot<500' + ')' * 199, _first_step_below(500)),
]


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, last', [c[1:] for c in _BY_HAND], ids=[c[0] for c in _BY_HAND])
def test_the_bridge_stops_at_the_row_bng2pl_and_the_hand_calculation_give(tmp_path, condition,
                                                                           last):
    """Oracle: BNG2.pl's own rows, the last row's time worked out by hand above, and the
    closed form for the values at every row."""
    assert _first_step_below(500) == 7.0 and _first_step_below(1000.0 / 3.0) == 11.0
    bng, out = _both(tmp_path, MODEL, [_simulate(condition)], ['s'])
    times = np.arange(0.0, last + 0.5)
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(out['s']['Atot'], _exact(times)[0], rtol=1e-5)
    np.testing.assert_allclose(out['s']['Btot'], _exact(times)[1], rtol=1e-5, atol=1e-6)


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, stops', [
    # -B is 0 at t = 0 and negative at t = 1, at either kdeg.
    ('-Btot', [1.0, 1.0]),
    # (A<500)*-1 is -1 from t* = ln(2)/kdeg = 6.93 and 3.47: steps 7 and 4.
    ('(Atot<500)*-1', [7.0, 4.0]),
    # (A<500)/B is 0/0 at t = 0: each point stops at its first row.
    ('(Atot<500)/Btot', [0.0, 0.0]),
], ids=['unary_minus', 'truth_value_times_minus_one', 'zero_over_zero'])
def test_a_scan_point_stops_at_the_row_bng2pl_gives(tmp_path, condition, stops):
    """The same conditions through the other call site (``_run_scan_point``). Oracle:
    BNG2.pl's .scan, and the closed form at each point's stop time (kdeg = 0.1 and 0.2)."""
    bng, model = _scan_both(tmp_path, 't_end=>20,n_steps=>20,stop_if=>"%s"' % condition)
    a = 1000 * np.exp(-np.array([0.1, 0.2]) * np.array(stops))
    np.testing.assert_allclose(bng['Atot'], a, rtol=1e-5)
    out = model.execute(str(tmp_path / 'run'), 'm_bngsim', 60)['s']
    np.testing.assert_allclose(out['Atot'], a, rtol=1e-5)
    np.testing.assert_allclose(out['Btot'], 1000 - a, rtol=1e-5, atol=1e-6)


# ---------------------------------------------------------------------------------------------
# Found by this review: the wrap adds a pair of parentheses to a condition at Python's limit
# ---------------------------------------------------------------------------------------------

@pytest.mark.bngsim
def test_a_condition_at_pythons_parenthesis_limit_still_runs_as_on_bng2pl(tmp_path):
    """Python's tokenizer takes 200 nested parentheses. A condition with exactly 200 parses,
    so the rewrite wraps it; at 84ee6a2c the handed form had 201 and bngsim refused it with a
    SyntaxError, where main runs it. It is now wrapped without its redundant outer
    parentheses. BNG2.pl stops it at t = 7. Oracle: BNG2.pl's rows."""
    condition = '(' * 200 + 'Atot<500' + ')' * 200
    ast.parse(condition, mode='eval')                       # Python reads it as written
    bng, out = _both(tmp_path, MODEL, [_simulate(condition)], ['s'])
    np.testing.assert_allclose(bng['s'][:, 0], np.arange(8.0), atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), np.arange(8.0), atol=1e-12)
