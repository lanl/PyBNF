"""Reviewer's tests of ``_stop_condition_at_output_steps`` (the stop_if rewrite for bngsim 0.19).

Written by a reviewer that did not write the change. Each case is one the change's own tests do
not run on both simulators: thresholds other than 500, the mirrored and negated spellings of a
comparison, ``==``, a number condition at each point of a parameter_scan, and the action after
a number condition's stop.

The oracles are BNG2.pl's own rows for the same actions and the closed form of the model:
A() -> B() at kdeg from A = 1000, so A(t) = 1000 exp(-kdeg t) and B = 1000 - A. ``A < c`` first
holds at t* = ln(1000 / c) / kdeg, so on output steps 1 apart run_network's last row is
ceil(t*). Neither goes through the code under test.
"""

import math

import numpy as np
import pytest

from pybnf.bngsim_model.net_model import _stop_condition_at_output_steps

from .test_bngsim_output_grid import _times
from .test_stop_state_1010 import MODEL, _both, _exact, _scan_both

#: (id, condition, c): each condition holds exactly where A < c (B > 1000 - c), written five
#: ways: as is, mirrored, with a sign on each side, over the other observable, and with
#: arithmetic on both sides. Each c puts the crossing in the last 30% of an output step: see
#: ``_first_step_below``.
_THRESHOLDS = [
    ('A_below_910', 'Atot<910', 910.0),
    ('mirrored_370', '370>Atot', 370.0),
    ('negated_450', '-Atot>-450', 450.0),
    ('B_at_least_170', 'Btot>=170', 830.0),
    # 2A - 60 <= (1000 - A)/2 where 2.5 A <= 560.
    ('arithmetic_both_sides_224', '2*Atot-60<=Btot/2', 224.0),
]


def _first_step_below(c, kdeg=0.1, step=1.0):
    """The first output time at which 1000 exp(-kdeg t) < c, by the closed form; refuses a
    threshold a step lands on closer than the simulators' error could tell apart, and one
    BNG2.pl could stop a row early on."""
    crossing = math.log(1000.0 / c) / kdeg
    first = math.ceil(crossing / step) * step
    # run_network asks the condition of CVODE's internal state, which can be past the output
    # time it is writing, so where the crossing is early in a step BNG2.pl can stop a row or
    # more before the first one the condition holds at (``Atot<520``, crossing at 6.54, stops at 6;
    # BngsimModel._settle_after_run). The bridge does not follow that, so these cases keep the
    # crossing late in its step, where BNG2.pl and the closed form agree.
    assert first - crossing < 0.3 * step, 'crossing too early in its step for BNG2.pl'
    for t in (first - step, first):
        assert abs(1000.0 * math.exp(-kdeg * t) - c) > 1e-3 * c, 'threshold too near a step'
    return first


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, c', [t[1:] for t in _THRESHOLDS],
                         ids=[t[0] for t in _THRESHOLDS])
def test_a_crossing_between_output_steps_stops_at_the_next_step(tmp_path, condition, c):
    """Handed over as written, bngsim 0.19 ends each of these at the crossing ln(1000/c)/kdeg,
    a time that is on no output step. Oracle: the closed form's first step past the crossing,
    and BNG2.pl's rows. The values are compared at CVODE's default tolerances (1e-8), far
    inside rtol = 1e-5; A at the steps either side of the crossing is more than 1e-3 c from c
    (checked), so neither simulator's error can move the stop row."""
    last = _first_step_below(c)
    assert last not in (0.0, 20.0)                       # a stop strictly inside the run
    times = np.arange(0.0, last + 0.5)
    action = 'simulate({method=>"ode",t_end=>20,n_steps=>20,stop_if=>"%s",suffix=>"s"})' % condition
    bng, out = _both(tmp_path, MODEL, [action], ['s'])
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    a, b = _exact(times)
    np.testing.assert_allclose(out['s']['Atot'], a, rtol=1e-5)
    np.testing.assert_allclose(out['s']['Btot'], b, rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(bng['s'][:, 1], a, rtol=1e-5)


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, times', [
    # A(0) is the seed value, 1000 exactly: met before the first step.
    ('Atot==1000', np.array([0.0])),
    # A = 500 only at t = 10 ln 2, which is no output step: never met, the run goes to t_end.
    ('Atot==500', np.arange(21.0)),
    # 1/4 where A < 500 and 0 before: a number, nonzero from t = 7.
    ('(Atot<500)/4', np.arange(8.0)),
    # A >= 500 holds until t = 6, so 1 - 1 = 0 there, and 1 - 0 = 1 from t = 7.
    ('1-(Atot>=500)', np.arange(8.0)),
], ids=['equal_at_the_start', 'equal_between_steps', 'comparison_divided', 'comparison_subtracted'])
def test_an_equality_and_a_comparison_in_arithmetic_stop_where_bng2pl_stops(tmp_path, condition,
                                                                            times):
    """``==``, and a comparison inside arithmetic, which run_network reads as a number. Oracle:
    BNG2.pl's rows, and the closed form for which step each first holds at."""
    action = 'simulate({method=>"ode",t_end=>20,n_steps=>20,stop_if=>"%s",suffix=>"s"})' % condition
    bng, out = _both(tmp_path, MODEL, [action], ['s'])
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(out['s']['Atot'], _exact(times)[0], rtol=1e-5)


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, stops', [
    # A - 1000 is 0 at t = 0 and negative at the first step: each point stops at t = 1.
    ('Atot-1000', [1.0, 1.0]),
    # 500 - A is -500 at t = 0: each point stops before its first step, at A = 1000.
    ('500-Atot', [0.0, 0.0]),
    # 4A - B < 250 where A < 250: t* = ln(4)/kdeg = 13.86 and 6.93, so steps 14 and 7.
    ('4*Atot-Btot<250', [14.0, 7.0]),
], ids=['number_below_zero', 'number_met_at_the_start', 'crossing'])
def test_a_scan_point_stops_on_a_number_condition_as_bng2pl_does(tmp_path, condition, stops):
    """The scan's stop condition goes through the other call site (``_run_scan_point``). On
    bngsim 0.19, handed over as written, ``Atot-1000`` ran each point to t_end = 20 and
    ``500-Atot`` and the crossing stopped between steps. Oracle: BNG2.pl's .scan, and the
    closed form at each point's stop time (kdeg = 0.1 and 0.2)."""
    bng, model = _scan_both(tmp_path, 't_end=>20,n_steps=>20,stop_if=>"%s"' % condition)
    a = 1000 * np.exp(-np.array([0.1, 0.2]) * np.array(stops))
    np.testing.assert_allclose(bng['Atot'], a, rtol=1e-5)
    out = model.execute(str(tmp_path / 'run'), 'm_bngsim', 60)['s']
    np.testing.assert_allclose(out['Atot'], a, rtol=1e-5)
    np.testing.assert_allclose(out['Btot'], 1000 - a, rtol=1e-5, atol=1e-6)


@pytest.mark.bngsim
def test_the_action_after_a_number_conditions_stop_starts_from_its_row(tmp_path):
    """``Btot`` is 0 at t = 0 and positive at t = 1, where BNG2.pl stops; the simulate after it
    starts from A(1), so its rows are 1000 exp(-0.1 (1 + t)). Left to run on to a later row the
    next action would start from a different state. Oracle: BNG2.pl's rows and the closed
    form."""
    actions = ['simulate({method=>"ode",t_end=>20,n_steps=>20,stop_if=>"Btot",suffix=>"eq"})',
               'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"x"})']
    bng, out = _both(tmp_path, MODEL, actions, ['eq', 'x'])
    np.testing.assert_allclose(bng['eq'][:, 0], [0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(_times(out['eq']), [0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(bng['x'][:, 0], np.arange(6.0), atol=1e-12)
    np.testing.assert_allclose(_times(out['x']), np.arange(6.0), atol=1e-12)
    a, b = _exact(np.arange(6.0) + 1.0)
    np.testing.assert_allclose(bng['x'][:, 1], a, rtol=1e-5)
    np.testing.assert_allclose(out['x']['Atot'], a, rtol=1e-5)
    np.testing.assert_allclose(out['x']['Btot'], b, rtol=1e-5)


# What run_network's reading of each condition is, written out by hand over (A, B): a
# comparison as it is, a number as "not zero" (NaN is not zero). Not computed from the string.
_BY_HAND = [
    ('Atot<500', lambda a, b: a < 500),
    ('-Atot>-500', lambda a, b: a < 500),
    ('Atot==500', lambda a, b: a == 500),
    ('500-Atot', lambda a, b: math.isnan(a) or a != 500),
    ('Btot', lambda a, b: math.isnan(b) or b != 0),
    ('-Btot', lambda a, b: math.isnan(b) or b != 0),
    ('(Atot<500)*2', lambda a, b: a < 500),
    ('1-(Atot>=500)', lambda a, b: not a >= 500),
    ('Atot*0', lambda a, b: math.isnan(a) or math.isinf(a)),          # inf * 0 is NaN
]


@pytest.mark.parametrize('condition, met', _BY_HAND, ids=[c[0] for c in _BY_HAND])
def test_the_handed_condition_is_a_truth_value_that_is_run_networks_reading(condition, met):
    """bngsim reads a truth value as itself on every version, and a number as > 0 (0.18 on) or
    by its truth (0.17), so the handed condition must give a truth value, never a number, and
    one that is run_network's reading. Oracle: that reading written out by hand."""
    handed = _stop_condition_at_output_steps(condition)
    for a in (0.0, 499.0, 500.0, 501.0, 1000.0, -3.0, np.nan, np.inf, -np.inf):
        for b in (0.0, 1e-300, 500.0, -2.0, np.nan, np.inf):
            with np.errstate(all='ignore'):
                value = eval(handed, {'__builtins__': {}},           # noqa: S307
                             {'Atot': np.float64(a), 'Btot': np.float64(b)})
            assert isinstance(value, (bool, np.bool_)), (condition, a, b, value)
            assert bool(value) == bool(met(a, b)), (condition, a, b)
