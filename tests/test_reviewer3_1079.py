"""Third reviewer's tests of the ``stop_if`` rewrite for bngsim 0.19 (lanl/PyBNF#1079, at 4e93625c).

Written by a reviewer that did not write the change. ``_stop_condition_at_output_steps`` hands
bngsim ``(condition) != 0``. Commit 4e93625c stopped doing that for a condition that holds a
tuple, because ``(()) != 0`` is True. These tests ask the same question of every other
condition the load check (``_stop_condition_problem``) lets through:

* a sweep of every condition of up to four tokens the load check accepts, each evaluated as
  written by Python and read by the rule run_network follows (worked out by hand, below, and
  checked against BNG2.pl in this review), against what the handed form gives;
* two end-to-end runs against BNG2.pl's own rows and the closed form, on shapes the other
  tests do not run: a ratio that is infinite at t = 0, and a ``sample_times`` grid that does
  not start at 0 with the crossing 0.02 before an output time;
* the conditions the sweep finds that the handed form still reads as something else: ``None``
  and an imaginary literal (``1j``), which the load check accepts where the model has an
  observable named ``None`` or ``j``. At 4e93625c the bridge stopped such a run at t = 0 (or
  ran it to the end) with no error, where main refuses it; they are now handed over as
  written.

Neither oracle goes through the code under test.
"""

import ast
import itertools
import math

import numpy as np
import pytest

from pybnf.bngsim_model.net_model import _stop_condition_at_output_steps, _stop_condition_problem

from .test_bngsim_output_grid import _bng2pl, _bngsim_net, _times
from .test_stop_state_1010 import MODEL, _both
from .test_stop_if_output_steps import needs_bngsim_that_refuses_non_numbers


def _simulate(options, suffix='s'):
    return 'simulate({method=>"ode",%s,suffix=>"%s"})' % (options, suffix)


# ---------------------------------------------------------------------------------------------
# Every short condition the load check accepts
# ---------------------------------------------------------------------------------------------

#: The observables of the sweep's model. ``None`` and ``j`` are legal BNGL observable names
#: (BNG2.pl 2.9.3 runs ``stop_if=>"None"`` as the observable's value); to Python the first is
#: a constant and the second, after a digit, makes an imaginary literal.
_OBSERVABLES = {'Atot', 'Btot', 'None', 'j'}
_TOKENS = ['Atot', 'Btot', 'None', 'j', '0', '1', '2', '(', ')', '+', '-', '*', '/', '<', '==']
#: The values each observable takes in turn. ``None`` is not bound: Python reads it itself.
_ENVS = [dict(Atot=np.float64(a), Btot=np.float64(b), j=np.float64(j))
         for a in (0.0, 1.0, 2.0, -3.0, np.nan, np.inf)
         for b in (0.0, 2.0, np.nan)
         for j in (0.0, 1.0)]


def _run_networks_reading(value):
    """Whether run_network stops on a condition whose value is ``value``, by hand: it holds
    the value as a C double and stops where it is not zero. A comparison is 1 or 0; NaN is not
    zero. (BNG2.pl 2.9.3, A = 1000, B = 0: ``Atot-2000`` and ``(Atot-Atot)/Btot`` stop at
    t = 0, ``0`` and ``-0.0`` run to t_end.) ``None`` for a value that is not a real number."""
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, float, np.integer, np.floating)):
        return not (float(value) == 0.0)
    return None


def _sweep():
    """``(real, other)``: of every accepted condition of up to four tokens that Python can
    parse, those whose value is always a truth value or a real number, and those whose value
    at some point is neither (a tuple, ``None``, a complex number)."""
    real, other = [], []
    for n in range(1, 5):
        for tokens in itertools.product(_TOKENS, repeat=n):
            condition = ''.join(tokens)
            if _stop_condition_problem(condition, _OBSERVABLES) is not None:
                continue
            try:
                code = compile(ast.parse(condition, mode='eval'), '<c>', 'eval')
            except SyntaxError:
                # Not Python: handed over as written, for bngsim to refuse.
                assert _stop_condition_at_output_steps(condition) == condition, condition
                continue
            readings = []
            with np.errstate(all='ignore'):
                for env in _ENVS:
                    try:
                        value = eval(code, {'__builtins__': {}}, dict(env))   # noqa: S307
                    except Exception:   # noqa: BLE001 (a row neither form can evaluate)
                        continue
                    readings.append((env, _run_networks_reading(value)))
            if any(met is None for _env, met in readings):
                other.append(condition)
            elif readings:
                real.append((condition, readings))
    return real, other


@pytest.fixture(scope='module')
def sweep():
    return _sweep()


def test_the_sweep_reaches_the_conditions_it_is_meant_to(sweep):
    real, other = sweep
    conditions = {c for c, _r in real}
    assert len(real) > 1900
    assert {'Atot<2', '-Atot', 'Atot/Btot', '(Atot)', 'Atot-2', '2==Btot', '-(0)'} <= conditions
    assert {'()', '()*2', 'Atot+()', 'None', '1j', 'Atot*0j', '(1j)'} <= set(other)


def test_every_real_valued_condition_is_handed_as_run_networks_reading_of_it(sweep):
    """For a condition whose value is a truth value or a real number, the handed form must be
    a truth value at every point, and the one run_network's rule gives: bngsim reads a truth
    value as itself on 0.17, 0.18 and 0.19, and asks no root of it. Oracle: Python's own value
    of the condition as written, read by the rule above. (A condition that holds ``**`` is
    handed over as written instead: the test below.)"""
    real, _other = sweep
    wrong = []
    with np.errstate(all='ignore'):
        for condition, readings in real:
            if _holds_a_power(condition):
                continue   # handed over as written: the next test
            handed = _stop_condition_at_output_steps(condition)
            for env, met in readings:
                got = eval(handed, {'__builtins__': {}}, dict(env))   # noqa: S307
                if not isinstance(got, (bool, np.bool_)) or bool(got) != met:
                    wrong.append((condition, handed, env, got, met))
                    break
    assert not wrong, wrong[:5]


def _holds_a_power(condition):
    return any(isinstance(n, ast.Pow) for n in ast.walk(ast.parse(condition, mode='eval')))


def test_a_condition_that_holds_a_power_is_handed_over_as_written(sweep):
    """``**`` over real numbers can be complex (``(0-1)**0.5``; review 4 of #1079), and BNG2.pl
    refuses it, so a condition that holds one is handed over as written, as on main, even
    where its value in the sweep is real (``Atot**2``)."""
    real, other = sweep
    powers = [c for c, _r in real if _holds_a_power(c)] + [c for c in other if _holds_a_power(c)]
    assert len(powers) > 10
    assert [c for c in powers if _stop_condition_at_output_steps(c) != c] == []


def _holds_a_tuple(condition):
    return any(isinstance(n, ast.Tuple) for n in ast.walk(ast.parse(condition, mode='eval')))


def test_a_condition_whose_value_is_a_tuple_is_handed_over_as_written(sweep):
    """4e93625c's fix, over every tuple-valued condition of the sweep (38 of them; numpy
    reads ``Atot+()`` as an empty array, not an error), not the
    four its own test names."""
    _real, other = sweep
    tuples = [c for c in other if _holds_a_tuple(c)]
    assert len(tuples) > 30
    assert [c for c in tuples if _stop_condition_at_output_steps(c) != c] == []


def test_a_condition_whose_value_is_not_a_number_is_handed_over_as_written(sweep):
    """``None`` and ``1j`` are made of tokens the load check accepts (with an observable named
    ``None`` or ``j``). As written bngsim 0.18 and 0.19 refuse the value ("gives NoneType",
    "gives complex"), as they refuse a tuple. Wrapped, ``(None) != 0`` and ``(1j) != 0`` are
    True and ``(Atot*0j) != 0`` is False: a truth value, and no error."""
    _real, other = sweep
    rest = [c for c in other if not _holds_a_tuple(c)]
    assert rest
    assert [c for c in rest if _stop_condition_at_output_steps(c) != c] == []


# ---------------------------------------------------------------------------------------------
# Against BNG2.pl's rows and the closed form
# ---------------------------------------------------------------------------------------------

def _a(t):
    return 1000.0 * np.exp(-0.1 * np.asarray(t, dtype=float))


@pytest.mark.bngsim
def test_a_ratio_that_is_infinite_at_the_start_stops_at_the_step_after_its_crossing(tmp_path):
    """A/B is 1000/0 at t = 0: infinite, and not below 5. A/B < 5 where exp(-0.1 t) < 5/6, from
    t = 10 ln(6/5) = 1.823, so the first output step is 2 and the next action starts from
    A(2) = 818.73. Handed as written, bngsim 0.19 stopped at t = 1.823 with A = 833.3. Oracle:
    that hand calculation, and BNG2.pl's rows."""
    crossing = 10.0 * math.log(6.0 / 5.0)
    assert 1.82 < crossing < 1.83
    actions = [_simulate('t_end=>20,n_steps=>20,stop_if=>"Atot/Btot<5"'),
               _simulate('t_end=>2,n_steps=>2', 'x')]
    bng, out = _both(tmp_path, MODEL, actions, ['s', 'x'])
    times = [0.0, 1.0, 2.0]
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(out['s']['Atot'], _a(times), rtol=1e-5)
    after = _a(2.0 + np.arange(3.0))
    np.testing.assert_allclose(bng['x'][:, 1], after, rtol=1e-5)
    np.testing.assert_allclose(out['x']['Atot'], after, rtol=1e-5)
    assert abs(after[0] - 818.7308) < 1e-3


@pytest.mark.bngsim
def test_a_grid_that_does_not_start_at_zero_stops_at_the_sample_time_after_the_crossing(tmp_path):
    """``sample_times=>[1,2,6.95,9,20]``: A < 500 from t = 10 ln 2 = 6.931, 0.02 before the
    sample time 6.95, where A = 1000 exp(-0.695) = 499.07. Handed as written, bngsim 0.19 wrote
    its last row at 6.931 with A = 500. Oracle: the closed form, and BNG2.pl's rows (which
    start at the first sample time's row for t = 0 too)."""
    actions = [_simulate('sample_times=>[1,2,6.95,9,20],stop_if=>"Atot<500"'),
               _simulate('t_end=>2,n_steps=>2', 'x')]
    bng, out = _both(tmp_path, MODEL, actions, ['s', 'x'])
    assert bng['s'][-1, 0] == pytest.approx(6.95, abs=1e-12)
    np.testing.assert_allclose(_times(out['s']), bng['s'][:, 0], atol=1e-12)
    np.testing.assert_allclose(out['s']['Atot'], _a(_times(out['s'])), rtol=1e-5)
    assert out['s']['Atot'][-1] == pytest.approx(1000.0 * math.exp(-0.695), rel=1e-5)
    after = _a(6.95 + np.arange(3.0))
    np.testing.assert_allclose(bng['x'][:, 1], after, rtol=1e-5)
    np.testing.assert_allclose(out['x']['Atot'], after, rtol=1e-5)


def _with_observable(name, amount):
    """MODEL with one more observable, ``name``, that stays at ``amount``."""
    text = MODEL.replace('  B()\nend molecule types', '  B()\n  X()\nend molecule types')
    text = text.replace('  B() 0\nend seed species', '  B() 0\n  X() %s\nend seed species' % amount)
    text = text.replace('  Molecules Btot B()\n', '  Molecules Btot B()\n  Molecules %s X()\n' % name)
    assert text.count('X()') == 3
    return text


@pytest.mark.bngsim
@pytest.mark.parametrize('name, amount, condition', [
    ('None', 0, 'None'),        # BNG2.pl: the observable, 0, never met: 21 rows
    # BNG2.pl refuses these two.
    pytest.param('j', 0, '1j', marks=needs_bngsim_that_refuses_non_numbers),
    pytest.param('j', 0, 'Atot*0j', marks=needs_bngsim_that_refuses_non_numbers),
])
def test_a_condition_python_reads_as_none_or_complex_does_not_run_to_another_result(
        tmp_path, name, amount, condition):
    """With an observable named ``None`` at 0, BNG2.pl reads ``stop_if=>"None"`` as that
    observable and runs to t_end. With one named ``j``, BNG2.pl refuses ``1j`` and
    ``Atot*0j``. On main with bngsim 0.19 the bridge refuses all three when the action runs
    ("gives NoneType", "gives complex"). Wrapped as ``(condition) != 0`` (4e93625c), it
    stopped the first two at t = 0 with one row and ran the third to t_end, with no error. The
    bridge must refuse the condition, or write BNG2.pl's rows. Oracle: BNG2.pl. (bngsim 0.17
    reads ``None`` as the constant, which is false, so that case runs to t_end there too.)"""
    model_text = _with_observable(name, amount)
    action = _simulate('t_end=>20,n_steps=>20,stop_if=>"%s"' % condition)
    code, _log = _bng2pl(tmp_path, 'm', model_text, ['generate_network({overwrite=>1})', action])
    assert (tmp_path / 'm.net').exists()
    try:
        out = _bngsim_net(tmp_path / 'm.net', [action], ['s']).execute(
            str(tmp_path / 'run'), 'm_bngsim', 60)
    except Exception:   # noqa: BLE001 (any refusal that reaches the user is right)
        return
    assert code == 0, 'BNG2.pl refuses %s and the bridge ran it' % condition
    rows = np.loadtxt(tmp_path / 'm_s.gdat', ndmin=2)
    np.testing.assert_allclose(_times(out['s']), rows[:, 0], atol=1e-12)
