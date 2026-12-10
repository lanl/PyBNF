"""The bngsim bridge stops a ``stop_if`` run at the first output step at which run_network reads
the condition as met: a comparison where it holds, a number where it is nonzero.

bngsim 0.19 also ends an ODE run where a condition of the form ``lhs < rhs`` (``<=``, ``>``,
``>=``), or a number, starts to hold between two output steps, with a last row at that crossing
(lanl/bngsim#2018), and since 0.18 it reads a number as met where it is > 0
(lanl/bngsim#1509). The bridge hands bngsim the condition written as ``(condition) != 0``,
which bngsim asks at the output steps alone (``_stop_condition_at_output_steps``).

run_network itself can stop one or more output steps earlier, where CVODE's internal state is
already past the crossing (``BngsimModel._settle_after_run``, lanl/PyBNF#1080); every crossing
run here falls late in a step of 1, where it does not.

The oracles are BNG2.pl's own rows for the same action, and the closed form of the model:
A() -> B() at kdeg = 0.1 from A = 1000, so A(t) = 1000 exp(-0.1 t) and B = 1000 - A.
"""

import ast
import re
from importlib.metadata import PackageNotFoundError, version

import numpy as np
import pytest

from pybnf.bngsim_model.net_model import _stop_condition_at_output_steps

from .test_bngsim_output_grid import _times
from .test_stop_state_1010 import MODEL, _both, _exact


def _bngsim_release():
    """bngsim's (major, minor), or None where it is not installed."""
    try:
        found = re.match(r'(\d+)\.(\d+)', version('bngsim'))
    except PackageNotFoundError:
        return None
    return (int(found.group(1)), int(found.group(2))) if found else None


#: For a test that a condition whose value is not a truth value or a real number (a tuple,
#: ``None``, a complex number) is refused. bngsim 0.18 and later refuse such a value; 0.17
#: reads a condition by its truth value and passes over a row it cannot evaluate, so there
#: the run goes on (or stops) with no error, on main as on this branch.
_BNGSIM_RELEASE = _bngsim_release()
needs_bngsim_that_refuses_non_numbers = pytest.mark.skipif(
    _BNGSIM_RELEASE is not None and _BNGSIM_RELEASE < (0, 18),
    reason='bngsim < 0.18 does not refuse a stop condition whose value is not a number')


#: Conditions over the model's observables that the bridge accepts (``_stop_condition_problem``).
#: BNG2.pl refuses ``!=``; the bridge runs it.
CONDITIONS = [
    'Atot<500', 'Atot<=500', 'Atot>500', 'Atot>=500', 'Atot==500', 'Atot!=500',
    '2*Atot-Btot<3', '500-Atot', 'Atot-1000', '(Atot-1000)/Btot', '(Atot<500)*2', 'Atot/Btot',
]

#: Values an observable can take at an output step, the edges included.
VALUES = [0.0, 1.0, 499.0, 500.0, 501.0, 1000.0, -1.0, np.nan, np.inf, -np.inf]


def _value(expression, atot, btot):
    with np.errstate(all='ignore'):
        return eval(expression, {'__builtins__': {}},   # noqa: S307
                    {'Atot': np.float64(atot), 'Btot': np.float64(btot)})


@pytest.mark.parametrize('condition', CONDITIONS)
def test_the_condition_bngsim_is_handed_holds_where_run_network_reads_it_as_met(condition):
    """run_network reads a comparison as 1 or 0 and a number as met where it is nonzero, NaN
    included: C's truth of a double, which is Python's ``bool`` of a float. (Run on BNG2.pl,
    ``500-Atot`` and ``(Atot-1000)/Btot`` stop at t = 0, ``Atot-1000`` at t = 1.) The condition
    handed to bngsim is a truth value that agrees at every value, and is not of the form bngsim
    finds a crossing of: one comparison by ``!=``."""
    handed = _stop_condition_at_output_steps(condition)
    body = ast.parse(handed, mode='eval').body
    assert isinstance(body, ast.Compare) and len(body.ops) == 1
    assert isinstance(body.ops[0], ast.NotEq)
    for atot in VALUES:
        for btot in VALUES:
            met = _value(handed, atot, btot)
            assert isinstance(met, (bool, np.bool_)), (condition, atot, btot, met)
            assert bool(met) == bool(_value(condition, atot, btot)), (condition, atot, btot)


def test_a_condition_that_is_not_python_is_handed_over_as_written():
    """bngsim refuses it with its own message; the bridge does not hide it."""
    assert _stop_condition_at_output_steps('Atot <> 5') == 'Atot <> 5'


@pytest.mark.parametrize('condition, handed', [
    ('(' * 200 + 'Atot<500' + ')' * 200, '(Atot<500) != 0'),       # redundant parentheses dropped
    ('((Atot<500))*2', '(((Atot<500))*2) != 0'),                    # ...only the outer ones
    ('(' * 200 + 'Atot' + ')' * 200 + '<500', None),                # nested inside: as written
])
def test_a_condition_at_pythons_nesting_limit_is_handed_over_in_a_form_python_reads(
        condition, handed):
    """Python's parser takes 200 nested parentheses, so wrapping a condition that has 200 would
    give one it refuses (review 5 of lanl/PyBNF#1079). The outer ones are dropped before
    wrapping; where the nesting is inside the condition, it is handed over as written, as on
    main. Oracle: Python's parser, and the condition as written."""
    ast.parse(condition, mode='eval')
    got = _stop_condition_at_output_steps(condition)
    assert got == (condition if handed is None else handed)
    ast.parse(got, mode='eval')


@pytest.mark.parametrize('condition', [
    '()', '()*2', '()+()', '(Atot<500)+()',           # a tuple: (()) != 0 is True
    'None', '(None)', '1j', '-1j', 'Atot*0j', 'Atot+2j',  # with an observable named None or j
    'True', 'False', 'Atot()<5', 'not Atot',
    '(0-1)**0.5', 'Atot*(-8)**(1/3)', 'Atot**0.5<3', 'Atot**2<250000',  # ** (BNG2.pl refuses)
])
def test_a_condition_outside_real_arithmetic_is_handed_over_as_written(condition):
    """Each is made of tokens the bridge accepts (given an observable named ``None`` or ``j``),
    or is Python that need not read as a real number or a truth value. Wrapped, ``(()) != 0``,
    ``(None) != 0`` and ``((0-1)**0.5) != 0`` are True and ``(Atot*0j) != 0`` is False, so the
    run would stop or go on with no error. Handed over as written, bngsim 0.18 and later
    refuse the value, as on main. ``**`` is handed over as written whatever its value, since
    over real numbers it can be complex (``Atot**0.5`` is, for a negative Python float)."""
    assert _stop_condition_at_output_steps(condition) == condition


# Each: (id, condition, options, BNG2.pl's output times), with the closed form's reason.
_STOPS = [
    # A < 500 first holds at t = 10 ln 2 = 6.93, between the output steps 6 and 7.
    ('crossing_n_steps', 'Atot<=500', 't_end=>20,n_steps=>20', np.arange(8.0)),
    # ...and between the sample times 6 and 8.
    ('crossing_sample_times', 'Atot<500', 'sample_times=>[0,2,4,6,8,10,20]',
     np.array([0.0, 2, 4, 6, 8])),
    # 500 - A is -500 at t = 0: nonzero, so met before the run.
    ('number_met_at_the_start', '500-Atot', 't_end=>20,n_steps=>20', np.array([0.0])),
    # A - 1000 is 0 at t = 0 and 1000 (exp(-0.1) - 1) = -95.2 at t = 1.
    ('number_met_below_zero', 'Atot-1000', 't_end=>20,n_steps=>20', np.array([0.0, 1.0])),
    # (A - 1000) / B is 0/0 at t = 0: NaN, which is nonzero.
    ('number_nan', '(Atot-1000)/Btot', 't_end=>20,n_steps=>20', np.array([0.0])),
    # (A < 500) * 2 is 2 from the first output step at which A < 500, t = 7.
    ('comparison_in_arithmetic', '(Atot<500)*2', 't_end=>20,n_steps=>20', np.arange(8.0)),
]


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, options, times', [s[1:] for s in _STOPS],
                         ids=[s[0] for s in _STOPS])
def test_a_simulate_stops_at_the_output_step_bng2pl_stops_at(tmp_path, condition, options,
                                                             times):
    """On bngsim 0.19 the crossings stopped at t = 6.93, and ``Atot-1000`` ran to t = 20 and
    ``500-Atot`` stopped at 6.93; BNG2.pl writes the rows listed. Oracle: BNG2.pl's ``.gdat``,
    whose times are checked against the closed form's, and A(t) there."""
    action = 'simulate({method=>"ode",%s,stop_if=>"%s",suffix=>"s"})' % (options, condition)
    bng, out = _both(tmp_path, MODEL, [action], ['s'])
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    a, b = _exact(times)
    # CVODE at BNG2.pl's tolerances (1e-8) leaves a relative error far below 1e-5.
    np.testing.assert_allclose(bng['s'][:, 1], a, rtol=1e-5)
    np.testing.assert_allclose(out['s']['Atot'], a, rtol=1e-5)
    np.testing.assert_allclose(out['s']['Btot'], b, rtol=1e-5, atol=1e-6)
