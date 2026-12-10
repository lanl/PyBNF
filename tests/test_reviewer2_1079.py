"""Second reviewer's tests of the ``stop_if`` rewrite for bngsim 0.19 (lanl/PyBNF#1079, commit 2).

Written by a reviewer that did not write the change. ``_stop_condition_at_output_steps`` hands
bngsim ``(condition) != 0``, so that a run stops at the first output step at which run_network
reads the condition as met. Each case here is one the change's tests and the first reviewer's
do not run:

* a condition that holds only between two output steps (a transient), which must not stop the
  run at all;
* a model whose rate law switches on its state, which bngsim 0.19 runs to its end and cuts
  afterwards, on another code path than the one it stops in the run;
* three stops in one action list, the third a number condition met at the row a stopped run
  left the model at;
* a reversible model with a condition over both observables, a ratio, and one never met;
* output grids finer than the ones the other tests use (bridge against the closed form only:
  on these BNG2.pl stops rows early, lanl/PyBNF#1080);
* the derivative rows of a stopped run and of a scan's stopped points, on the gradient path.

The oracles are closed forms worked out here by hand, and BNG2.pl's own rows for the same
actions wherever BNG2.pl stops at the first output step at which the condition holds. Neither
goes through the code under test.
"""

import math

import numpy as np
import pytest

from .test_bngsim_output_grid import _bngsim_net, _times
from .test_stop_if_output_steps import needs_bngsim_that_refuses_non_numbers
from .test_stop_state_1010 import MODEL, _both, _exact

pytestmark = pytest.mark.bngsim


def _simulate(options, suffix='s'):
    return 'simulate({method=>"ode",%s,suffix=>"%s"})' % (options, suffix)


# ---------------------------------------------------------------------------------------------
# A condition that holds only between two output steps
# ---------------------------------------------------------------------------------------------

#: A -> B -> C at k1 = k2 = 1 from A = 1000: B(t) = 1000 t exp(-t), which rises to 1000/e =
#: 367.88 at t = 1 and falls again.
CHAIN = """begin model
begin parameters
  k1 1
  k2 1
end parameters
begin molecule types
  A()
  B()
  C()
end molecule types
begin seed species
  A() 1000
  B() 0
  C() 0
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
  Molecules Ctot C()
end observables
begin reaction rules
  A() -> B() k1
  B() -> C() k2
end reaction rules
end model
"""


def _chain_b(t):
    t = np.asarray(t, dtype=float)
    return 1000.0 * t * np.exp(-t)


def test_a_condition_that_holds_only_between_output_steps_does_not_stop_the_run(tmp_path):
    """B > 300 holds from t = 0.489 to t = 1.781 (1000 t exp(-t) = 300 there, checked below),
    and at no output step of 0, 2, ..., 10: B(2) = 270.7. run_network asks at output steps, so
    BNG2.pl runs to t = 10 and the next action starts from the state there. Handed the
    condition as written, bngsim 0.19 ended the run at t = 0.489, with two rows, and the next
    action started from that state. Oracle: the closed form, and BNG2.pl's rows."""
    # The hand calculation: B crosses 300 inside the first step, on the way up and down.
    assert _chain_b(0.489) < 300 < _chain_b(0.490) and _chain_b(1.781) > 300 > _chain_b(1.782)
    grid = np.arange(0.0, 10.5, 2.0)
    assert np.all(_chain_b(grid) < 271)                         # never met at an output step
    actions = [_simulate('t_end=>10,n_steps=>5,stop_if=>"Btot>300"'),
               _simulate('t_end=>2,n_steps=>2', 'x')]
    bng, out = _both(tmp_path, CHAIN, actions, ['s', 'x'])
    np.testing.assert_allclose(bng['s'][:, 0], grid, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), grid, atol=1e-12)
    np.testing.assert_allclose(bng['s'][:, 2], _chain_b(grid), rtol=1e-5, atol=1e-6)
    np.testing.assert_allclose(out['s']['Btot'], _chain_b(grid), rtol=1e-5, atol=1e-6)
    # The next action continues from t = 10: B(10 + t).
    after = _chain_b(10.0 + np.arange(3.0))
    np.testing.assert_allclose(bng['x'][:, 2], after, rtol=1e-4)
    np.testing.assert_allclose(out['x']['Btot'], after, rtol=1e-4)


def test_the_same_condition_stops_the_run_where_an_output_step_falls_inside_it(tmp_path):
    """On output steps 1 apart, B(1) = 367.88 > 300: the first step at which it holds. Oracle:
    the closed form, and BNG2.pl's rows."""
    bng, out = _both(tmp_path, CHAIN, [_simulate('t_end=>10,n_steps=>10,stop_if=>"Btot>300"')],
                     ['s'])
    np.testing.assert_allclose(bng['s'][:, 0], [0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), [0.0, 1.0], atol=1e-12)
    np.testing.assert_allclose(out['s']['Btot'], [0.0, 1000.0 / math.e], rtol=1e-5, atol=1e-9)


# ---------------------------------------------------------------------------------------------
# A rate law that switches on the state
# ---------------------------------------------------------------------------------------------

#: MODEL with A lost at kdeg while A > 700 and at 2 kdeg after. bngsim 0.19 asks the stop
#: conditions of such a run only once it has gone to its end.
SWITCH = MODEL.replace(
    'begin reaction rules\n  A() -> B() kdeg',
    'begin functions\n  rate() = if(Atot>700,kdeg,2*kdeg)\nend functions\n'
    'begin reaction rules\n  A() -> B() rate()')

#: A = 1000 exp(-0.1 t) reaches 700 at t1 = 10 ln(10/7) = 3.567.
_T_SWITCH = 10.0 * math.log(10.0 / 7.0)


def _switch_a(t):
    t = np.asarray(t, dtype=float)
    return np.where(t <= _T_SWITCH, 1000.0 * np.exp(-0.1 * t),
                    700.0 * np.exp(-0.2 * (t - _T_SWITCH)))


def test_a_run_whose_rate_law_switches_on_its_state_stops_at_the_output_step(tmp_path):
    """After the switch A = 700 exp(-0.2 (t - t1)), below 400 from t1 + 5 ln(7/4) = 6.365: the
    first output step is 7, and the next action starts from A(7). Oracle: that closed form,
    and BNG2.pl's rows. (The switch itself costs both simulators accuracy: rtol 1e-3.)"""
    assert SWITCH != MODEL
    crossing = _T_SWITCH + 5.0 * math.log(7.0 / 4.0)
    assert 6.3 < crossing < 6.4
    assert _switch_a(6.0) > 400 * 1.05 and _switch_a(7.0) < 400 * 0.9    # far from the threshold
    times = np.arange(8.0)
    actions = [_simulate('t_end=>20,n_steps=>20,stop_if=>"Atot<=400"'),
               _simulate('t_end=>3,n_steps=>3', 'x')]
    bng, out = _both(tmp_path, SWITCH, actions, ['s', 'x'])
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(bng['s'][:, 1], _switch_a(times), rtol=1e-3)
    np.testing.assert_allclose(out['s']['Atot'], _switch_a(times), rtol=1e-3)
    after = _switch_a(7.0 + np.arange(4.0))
    np.testing.assert_allclose(bng['x'][:, 1], after, rtol=1e-3)
    np.testing.assert_allclose(out['x']['Atot'], after, rtol=1e-3)
    np.testing.assert_allclose(out['x']['Btot'], 1000.0 - after, rtol=1e-3)


# ---------------------------------------------------------------------------------------------
# Several stops in one action list
# ---------------------------------------------------------------------------------------------

def test_three_stops_in_a_row_each_start_from_the_row_before_and_read_their_own_condition(
        tmp_path):
    """Each run starts from the row the one before stopped at, at its own t = 0, under its own
    condition alone:

    * ``Atot<700``: 1000 exp(-0.1 t) < 700 from t = 3.57, so row 4, A = 670.32.
    * ``Atot<250``: 670.32 exp(-0.1 t) < 250 from t = 9.86, so row 10, A = 246.60. (Still under
      the first condition, it would stop at its row 0.)
    * ``500-Atot``: 253.4 at its t = 0, a number that is not zero, so row 0. (Read as met where
      it is > 0 it would be met too; ``Atot-500`` below is the number that is < 0.)
    * ``Atot-500``: -253.4 at its t = 0, not zero, so row 0 again.
    * a plain run then decays from 246.60.

    Oracle: those closed forms, and BNG2.pl's rows."""
    a4 = 1000.0 * math.exp(-0.4)
    a14 = a4 * math.exp(-1.0)
    assert 9.8 < 10.0 * math.log(a4 / 250.0) < 9.9
    actions = [_simulate('t_end=>20,n_steps=>20,stop_if=>"Atot<700"', 'a'),
               _simulate('t_end=>20,n_steps=>20,stop_if=>"Atot<250"', 'b'),
               _simulate('t_end=>20,n_steps=>20,stop_if=>"500-Atot"', 'c'),
               _simulate('t_end=>20,n_steps=>20,stop_if=>"Atot-500"', 'd'),
               _simulate('t_end=>3,n_steps=>3', 'e')]
    bng, out = _both(tmp_path, MODEL, actions, list('abcde'))
    expected = {'a': (np.arange(5.0), 1000.0), 'b': (np.arange(11.0), a4),
                'c': (np.array([0.0]), a14), 'd': (np.array([0.0]), a14),
                'e': (np.arange(4.0), a14)}
    for suffix, (times, start) in expected.items():
        a = start * np.exp(-0.1 * times)
        np.testing.assert_allclose(bng[suffix][:, 0], times, atol=1e-12, err_msg=suffix)
        np.testing.assert_allclose(_times(out[suffix]), times, atol=1e-12, err_msg=suffix)
        np.testing.assert_allclose(bng[suffix][:, 1], a, rtol=1e-5, err_msg=suffix)
        np.testing.assert_allclose(out[suffix]['Atot'], a, rtol=1e-5, err_msg=suffix)
        np.testing.assert_allclose(out[suffix]['Btot'], 1000.0 - a, rtol=1e-5, err_msg=suffix)


# ---------------------------------------------------------------------------------------------
# A reversible model: conditions over both observables
# ---------------------------------------------------------------------------------------------

#: A <-> B at 0.1 forward and 0.05 back from A = 1000:
#: A(t) = (1000 / 0.15) (0.05 + 0.1 exp(-0.15 t)), which falls to 333.33.
REVERSIBLE = MODEL.replace('A() -> B() kdeg', 'A() <-> B() kdeg, 0.05')


def _reversible_a(t):
    return (1000.0 / 0.15) * (0.05 + 0.1 * np.exp(-0.15 * np.asarray(t, dtype=float)))


@pytest.mark.parametrize('condition, last', [
    # A < B where A < 500: exp(-0.15 t) < 1/4, t > ln(4)/0.15 = 9.24, so row 10.
    ('Atot-Btot<0', 10.0),
    # B/A >= 1.25 where A <= 444.4: exp(-0.15 t) <= 1/6, t >= ln(6)/0.15 = 11.95, so row 12.
    ('Btot/Atot>=1.25', 12.0),
    # A stays above 333.33: never met, the run goes to t_end.
    ('Atot<333', 40.0),
], ids=['difference', 'ratio', 'never_met'])
def test_a_condition_over_two_observables_stops_at_the_closed_forms_step(tmp_path, condition,
                                                                         last):
    """Oracle: the closed form of the reversible model, and BNG2.pl's rows."""
    assert REVERSIBLE != MODEL
    assert math.ceil(math.log(4.0) / 0.15) == 10 and math.ceil(math.log(6.0) / 0.15) == 12
    assert _reversible_a(40.0) > 333.4
    times = np.arange(0.0, last + 0.5)
    bng, out = _both(tmp_path, REVERSIBLE,
                     [_simulate('t_end=>40,n_steps=>40,stop_if=>"%s"' % condition)], ['s'])
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(bng['s'][:, 1], _reversible_a(times), rtol=1e-5)
    np.testing.assert_allclose(out['s']['Atot'], _reversible_a(times), rtol=1e-5)
    np.testing.assert_allclose(out['s']['Btot'], 1000.0 - _reversible_a(times), rtol=1e-5,
                               atol=1e-6)


# ---------------------------------------------------------------------------------------------
# Finer output grids
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize('n_steps', [40, 100, 200, 2000])
def test_on_a_fine_grid_the_bridge_stops_at_the_first_step_the_closed_form_is_below(tmp_path,
                                                                                    n_steps):
    """A = 1000 exp(-0.1 t) < 500 from t = 10 ln 2 = 6.9315. The bridge's last row is the
    first output step past it (7.0 on steps of 0.5, 0.2 and 0.1; 6.94 on steps of 0.01), with
    A below 500 there and at no row before. Handed the condition as written, bngsim 0.19's
    last row was t = 6.9315, on no step. Oracle: the closed form.

    BNG2.pl is not the oracle here: on the three finer grids it stops rows before the
    condition holds (lanl/PyBNF#1080), at t = 6.6, 6.6 and 6.56. On 40 steps it agrees, and is
    checked."""
    step = 20.0 / n_steps
    last = math.ceil(10.0 * math.log(2.0) / step) * step
    rows = int(round(last / step)) + 1
    times = np.arange(rows) * step
    bng, out = _both(tmp_path, MODEL,
                     [_simulate('t_end=>20,n_steps=>%d,stop_if=>"Atot<500"' % n_steps)], ['s'])
    got = out['s']
    np.testing.assert_allclose(_times(got), times, atol=1e-9)
    np.testing.assert_allclose(got['Atot'], _exact(times)[0], rtol=1e-5)
    assert got['Atot'][-1] < 500 and np.all(np.asarray(got['Atot'][:-1]) >= 500)
    if n_steps == 40:
        np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-9)
    else:
        assert bng['s'][-1, 0] < last and bng['s'][-1, 1] > 500      # lanl/PyBNF#1080


# ---------------------------------------------------------------------------------------------
# The gradient path
# ---------------------------------------------------------------------------------------------

def _with_sensitivities(model):
    model.enable_output_sensitivities(params=['kdeg'])
    return model


@pytest.mark.parametrize('condition, last', [
    ('Atot<500', 7.0),            # a crossing between steps 6 and 7
    ('Atot-1000', 1.0),           # a number: 0 at t = 0, -95.2 at t = 1
    ('500-Atot', 0.0),            # a number that is not zero before the run
], ids=['crossing', 'number_below_zero', 'number_at_the_start'])
def test_a_stopped_runs_derivative_rows_are_the_closed_forms(tmp_path, condition, last):
    """dA/dkdeg at an output time t is -t 1000 exp(-0.1 t): the stop row is an output step,
    which does not move with kdeg. A stop at the crossing itself (t* = ln 2 / kdeg) would give
    a last row whose time moves with kdeg. Oracle: the closed form; the rows are BNG2.pl's."""
    action = _simulate('t_end=>20,n_steps=>20,stop_if=>"%s"' % condition)
    bng, _out = _both(tmp_path, MODEL, [action], ['s'])
    times = np.arange(0.0, last + 0.5)
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)
    out = _with_sensitivities(_bngsim_net(tmp_path / 'm.net', [action], ['s'])).execute(
        str(tmp_path / 'grad'), 'g', 60)['s']
    np.testing.assert_allclose(_times(out), times, atol=1e-12)
    np.testing.assert_allclose(out['Atot'], _exact(times)[0], rtol=1e-5)
    got = out.output_sensitivities.slice_for('observable:Atot')[:, 0]
    np.testing.assert_allclose(got, -times * 1000.0 * np.exp(-0.1 * times), rtol=1e-4,
                               atol=1e-6)


def test_a_scans_stopped_points_and_their_derivatives_are_the_closed_forms(tmp_path):
    """A scan of A0 with ``stop_if=>"Atot<500"``: A0 exp(-0.1 t) < 500 from t = 10 ln(A0/500),
    which is 1.82, 6.93 and 13.86, so the points stop at steps 2, 7 and 14, and each point's
    dA/dkdeg is -t A at its own step. The scan's condition goes through the other call site.
    Oracle: the closed form, and BNG2.pl's .scan for the values."""
    import pybnf.bngsim_model as bngsim_model
    from pybnf import pset
    from pybnf.data import Data

    from .test_bngsim_output_grid import _bng2pl
    doses = np.array([600.0, 1000.0, 2000.0])
    stops = np.ceil(10.0 * np.log(doses / 500.0))
    np.testing.assert_array_equal(stops, [2.0, 7.0, 14.0])
    a = doses * np.exp(-0.1 * stops)
    scan = ('parameter_scan({parameter=>"A0",par_scan_vals=>[600,1000,2000],method=>"ode",'
            't_end=>20,n_steps=>20,stop_if=>"Atot<500",suffix=>"s"})')
    code, log = _bng2pl(tmp_path, 'm', MODEL, ['generate_network({overwrite=>1})', scan])
    assert code == 0, log
    np.testing.assert_allclose(Data(file_name=str(tmp_path / 'm_s.scan'))['Atot'], a, rtol=1e-5)
    model = bngsim_model.BngsimModel('m', [scan], [('parameter_scan', 's')], [],
                                     nf=str(tmp_path / 'm.net'))
    model.param_set = pset.PSet([])
    out = _with_sensitivities(model).execute(str(tmp_path / 'grad'), 'g', 60)['s']
    np.testing.assert_allclose(out['Atot'], a, rtol=1e-5)
    got = out.output_sensitivities.slice_for('observable:Atot')[:, 0]
    np.testing.assert_allclose(got, -stops * a, rtol=1e-4)


# ---------------------------------------------------------------------------------------------
# Found by this review: a condition whose value is a tuple
# ---------------------------------------------------------------------------------------------

@needs_bngsim_that_refuses_non_numbers
@pytest.mark.parametrize('condition', ['()', '()*2', '()+()'])
def test_a_condition_that_is_an_empty_tuple_is_refused_not_met(tmp_path, condition):
    """``()`` is Python's empty tuple, and ``_stop_condition_problem`` lets it through (it is
    made of tokens it accepts). BNG2.pl refuses each of these (a muParser error). Handed as
    written, bngsim 0.18 and 0.19 refuse them too ("is a tuple", "gives tuple at t=0"). Handed
    as ``(()) != 0`` each was True, so the run stopped at t = 0 with one row and no error, and
    the next action started from there. Oracle: BNG2.pl's refusal."""
    from .test_bngsim_output_grid import _bng2pl
    action = _simulate('t_end=>20,n_steps=>20,stop_if=>"%s"' % condition)
    code, _log = _bng2pl(tmp_path, 'm', MODEL, ['generate_network({overwrite=>1})', action])
    assert code != 0                                        # BNG2.pl refuses the condition
    assert (tmp_path / 'm.net').exists()                    # ...after writing the network
    with pytest.raises(Exception, match='tuple'):           # noqa: B017, PT011
        _bngsim_net(tmp_path / 'm.net', [action], ['s']).execute(
            str(tmp_path / 'run'), 'm_bngsim', 60)
