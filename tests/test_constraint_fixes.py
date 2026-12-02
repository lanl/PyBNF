"""Independent-oracle, sibling-path, and refusal tests for constraint fixes
(#887, #888, #889, #890, #891, #977, #1048).

Each test group checks computed penalties, gradients, curvatures, and fit optima against
independent hand-computed or analytic oracles (NumPy formulas, central finite differences,
and closed-form ODE solutions), and verifies that out-of-range times and invalid constraint
parameters fail loudly at load or scoring time.
"""

import logging
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

from pybnf import constraint, data, objective
from pybnf.algorithms import core
from pybnf.algorithms.model_check import ModelCheck
from pybnf.algorithms.optimizers.gntr import GNTRAlgorithm
from pybnf.algorithms.optimizers.lbfgs import LBFGSAlgorithm
from pybnf.algorithms.optimizers.trf import TRFAlgorithm
from pybnf.config import Configuration
from pybnf.parse import ploop
from pybnf.printing import DataMismatchError, PybnfError
from pybnf.pset import PSet

from .integration_harness import FakeAsCompleted, FakeClient


def _run_check_in(run_dir, conf):
    """Run ``ModelCheck`` in ``run_dir``, creating the ``Simulations`` folder ``main()`` creates."""
    home = os.getcwd()
    os.chdir(run_dir)
    try:
        mc = ModelCheck(conf)
        os.makedirs(mc.sim_dir, exist_ok=True)
        mc.run_check()
    finally:
        os.chdir(home)


def _run_alg_in(run_dir, alg_cls, conf):
    """Build and drive an Algorithm inline in ``run_dir`` using the synchronous fake Dask client."""
    home = os.getcwd()
    os.chdir(run_dir)
    try:
        os.makedirs(conf.config['output_dir'], exist_ok=True)
        alg = alg_cls(conf)
        os.makedirs(alg.sim_dir, exist_ok=True)
        os.makedirs(alg.res_dir, exist_ok=True)
        with patch.object(core, 'as_completed', FakeAsCompleted):
            alg.run(FakeClient())
        return alg
    finally:
        os.chdir(home)


def _load_cset(tmp_path, lines, model='m', suffix='tc', **kwargs):
    """Write ``lines`` to a temporary ``.prop`` file and load a ``ConstraintSet``."""
    prop = tmp_path / f'{suffix}.prop'
    prop.write_text('\n'.join(lines) + '\n')
    cs = constraint.ConstraintSet(model, suffix)
    cs.load_constraint_file(str(prop), **kwargs)
    return cs


def _sim_from_dict(col_dict, model='m', suffix='tc'):
    """Build ``{model: {suffix: Data}}`` from an ordered ``{col_name: 1d_array}`` dict."""
    headers = list(col_dict.keys())
    arr = np.column_stack([np.asarray(v, dtype=float) for v in col_dict.values()])
    return {model: {suffix: data.Data.from_columns(arr, headers)}}


def _cell_raw_sens(col_order, n_rows):
    """Sensitivity oracle where each ``(col, row)`` cell is its own independent parameter."""
    col_idx = {name: i for i, name in enumerate(col_order)}
    n_param = len(col_order) * n_rows

    def raw_sens(model, suffix, obs, row):
        vec = np.zeros(n_param)
        vec[col_idx[obs] * n_rows + row] = 1.0
        return vec

    return raw_sens, n_param


def _fd_cell_gradient(c, col_dict, col_order, eps=1e-6, model='m', suffix='tc', pset_values=None):
    """Central finite-difference gradient of ``c.penalty`` w.r.t. every cell in ``col_order``."""
    n_rows = len(next(iter(col_dict.values())))
    n_param = len(col_order) * n_rows
    grad = np.zeros(n_param)
    for ci, name in enumerate(col_order):
        for r in range(n_rows):
            plus = {k: np.array(v, dtype=float, copy=True) for k, v in col_dict.items()}
            minus = {k: np.array(v, dtype=float, copy=True) for k, v in col_dict.items()}
            plus[name][r] += eps
            minus[name][r] -= eps
            fp = c.penalty(_sim_from_dict(plus, model, suffix), pset_values=pset_values)
            fm = c.penalty(_sim_from_dict(minus, model, suffix), pset_values=pset_values)
            grad[ci * n_rows + r] = (fp - fm) / (2.0 * eps)
    return grad


def _build_conf(tmp_path, conf_lines, files=None, skip_bng_check=False):
    """Write fixture files into ``tmp_path`` and load a ``Configuration``."""
    for rel, content in (files or {}).items():
        path = tmp_path / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
    conf_text = '\n'.join(conf_lines) + '\n'
    home = os.getcwd()
    os.chdir(tmp_path)
    try:
        if skip_bng_check:
            with patch.object(Configuration, '_load_simulators'):
                return Configuration(ploop(conf_text.splitlines(keepends=True)))
        return Configuration(ploop(conf_text.splitlines(keepends=True)))
    finally:
        os.chdir(home)


# =============================================================================
# #887: at / between / split-at condition met at first or last row
# =============================================================================


class TestAtFirstAndLastRow887:
    """Conditions met exactly at row 0 (e.g. ``at time=0``, ``between 0, ...``) or at the
    last row must be evaluated consistently across value, gradient, curvature, and check."""

    def test_unit_oracle_table(self, tmp_path):
        t = np.arange(0, 11, 1.0)
        cols = {
            'time': t,
            'A': 20.0 + t,
            'Bup': 6.0 + t,
            'Bdn': 6.0 - t,
            'Bret': np.array([6, 7, 8, 9, 8, 7, 5, 4, 3, 2, 1.0]),
        }
        sim = _sim_from_dict(cols)

        # Independent hand-computed penalties: A(t) = 20 + t.
        cases = [
            ('A < 5 at time=0 weight 1', 15.0, 1),
            ('A < 5 at time=1 weight 1', 16.0, 1),
            ('A < 5 between 0, 3 weight 1', 18.0, 1),
            ('A < 5 between 1, 3 weight 1', 18.0, 1),
            ('A < 5 once between 0, 3 weight 1', 15.0, 1),
            ('A at 0 > A at 3 weight 1', 3.0, 1),
            ('A < 5 at Bup=6 weight 1', 15.0, 1),
            ('A < 5 at Bdn=6 weight 1', 15.0, 1),
            ('A < 5 at Bret=6 weight 1', 15.0, 1),
        ]
        for line, expected_pen, expected_failed in cases:
            cs = _load_cset(tmp_path, [line])
            assert cs.total_penalty(sim) == pytest.approx(expected_pen), line
            assert cs.number_failed(sim) == expected_failed, line

    def test_everytime_and_boundary_touches(self, tmp_path):
        t = np.arange(5, dtype=float)
        cols = {
            'time': t,
            'A': np.array([10.0, 20.0, 30.0, 40.0, 50.0]),
            # Exact hit at row 0 then falling: must trigger row 0 ONCE (not twice).
            'Bfall0': np.array([6.0, 5.0, 4.0, 3.0, 2.0]),
            # Falling to exact hit at last row.
            'Bfall_last': np.array([10.0, 9.0, 8.0, 7.0, 6.0]),
            # Touch from above in interior.
            'Btouch_hi': np.array([8.0, 7.0, 6.0, 7.0, 8.0]),
            # Touch from below in interior: must trigger row 2 ONCE under everytime.
            'Btouch_lo': np.array([4.0, 5.0, 6.0, 5.0, 4.0]),
        }
        sim = _sim_from_dict(cols)

        # Each checks A < 0 at <var>=6 everytime weight 1 -> penalty equals sum of A at hit rows.
        cases = [
            ('A < 0 at Bfall0=6 everytime weight 1', 10.0),
            ('A < 0 at Bfall_last=6 weight 1', 50.0),
            ('A < 0 at Btouch_hi=6 weight 1', 30.0),
            ('A < 0 at Btouch_lo=6 everytime weight 1', 30.0),
        ]
        for line, expected in cases:
            cs = _load_cset(tmp_path, [line])
            assert cs.total_penalty(sim) == pytest.approx(expected), line

    def test_single_row_grid_at_zero(self, tmp_path):
        sim = _sim_from_dict({'time': [0.0], 'A': [12.0]})
        cs = _load_cset(tmp_path, ['A < 5 at time=0 weight 2'])
        assert cs.total_penalty(sim) == pytest.approx(14.0)
        assert cs.number_failed(sim) == 1

    def test_gradient_and_curvature_at_row_zero(self, tmp_path):
        # A[0] = 5.5 is near the boundary (difference = +0.5), where both probit and logit are
        # strictly convex so curvature is strictly positive.
        cols = {'time': np.array([0.0, 1.0, 2.0]), 'A': np.array([5.5, 4.0, 2.0])}
        sim = _sim_from_dict(cols)
        raw_sens, n_param = _cell_raw_sens(['A'], 3)

        for line in (
            'A < 5 at time=0 weight 2',
            'A < 5 at time=0 confidence 0.9 tolerance 2',
            'A < 5 at time=0 logit scale 1.5',
        ):
            cs = _load_cset(tmp_path, [line])
            c = cs.constraints[0]
            g = c.penalty_gradient(sim, raw_sens, {}, n_param)
            fd = _fd_cell_gradient(c, cols, ['A'])
            np.testing.assert_allclose(g, fd, rtol=1e-5, atol=1e-7)
            assert g[0] > 0.0 and g[1] == 0.0 and g[2] == 0.0
            if c.penalty_model != 'static':
                curv = c.penalty_curvature(sim, raw_sens, {}, n_param)
                assert curv[0, 0] > 0.0

    @pytest.mark.bionetgen
    def test_end_to_end_signaling_pulse_check(self, tmp_path, capsys):
        src = Path('examples/tutorial/46_model_checking/signaling_pulse.bngl')
        bngl = src.read_text().replace('R()    0', 'R()    20')
        assert 'R()    20' in bngl
        prop_lines = [
            'Obs_R < 5 at time=0',
            'Obs_R < 5 at time=0.2',
            'Obs_R < 5 between time=0,time=1',
            'Obs_R < 5 between time=0.2,time=1',
            'Obs_R < 5 once between time=0,time=1',
            'Obs_R < 5 once between time=0.2,time=1',
            'Obs_R at time=0 > Obs_R at time=1',
            'Obs_R at time=0.2 > Obs_R at time=1',
        ]
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: signaling_pulse.bngl',
                'bngl_backend = bngsim',
                'job_type = check',
                'objective = sos',
                'experiment: qualitative, data: spec.prop, t_end: 12, n_steps: 60',
            ],
            files={
                'signaling_pulse.bngl': bngl,
                'spec.prop': '\n'.join(prop_lines) + '\n',
            },
        )
        _run_check_in(tmp_path, conf)

        out = capsys.readouterr().out
        assert 'Satisfied 0 out of 8 constraints' in out
        eval_vals = [
            float(line)
            for line in (tmp_path / 'out' / 'Simulations' / 'qualitative_constraint_eval.txt')
            .read_text()
            .splitlines()
        ]
        assert len(eval_vals) == 8
        assert eval_vals[0] == pytest.approx(15.0, abs=1e-6)
        assert all(v > 0.0 for v in eval_vals)


# =============================================================================
# #888: between constraint whose end falls in the first step after start
# =============================================================================


class TestBetweenAdjacentStep888:
    """``between`` and ``once between`` must detect an end crossing in ``(start, start+1]``
    instead of running to the end of the simulation."""

    def test_unit_oracle_table(self, tmp_path):
        t = np.arange(0, 101, 10, dtype=float)
        A = np.where(t <= 30, 0.0, 9.0)
        sim = _sim_from_dict({'time': t, 'A': A})

        cases = [
            ('A < 1 between 10, 20 weight 1', (10.0, 20.0), 0.0),
            ('A < 1 between 10, 30 weight 1', (10.0, 30.0), 0.0),
            ('A > 5 once between 10, 20 weight 1', (10.0, 20.0), 5.0),
            ('A > 5 once between 10, 30 weight 1', (10.0, 30.0), 5.0),
            ('A < 1 between 5, 8 weight 1', (0.0, 0.0), 0.0),
            ('A < 1 between 5, 15 weight 1', (0.0, 10.0), 0.0),
        ]
        for line, expected_window, expected_pen in cases:
            cs = _load_cset(tmp_path, [line])
            iv = cs.constraints[0]._penalty_intervals(sim)[0]
            assert (t[iv['imin']], t[iv['imax'] - 1]) == expected_window, line
            assert cs.total_penalty(sim) == pytest.approx(expected_pen), line

    def test_same_variable_direction_and_self_touch(self, tmp_path):
        t = np.array([0.0, 10.0, 20.0, 30.0])
        # B rises from 0 to 10 in step (0, 1), then falls to 0 in step (1, 2).
        B = np.array([0.0, 10.0, 0.0, 0.0])
        A = np.array([0.0, 7.0, 0.0, 20.0])
        sim = _sim_from_dict({'time': t, 'A': A, 'B': B})

        # Rising past 8 then falling past 5: 5 in step (0,1) occurred BEFORE 8, so end must be step (1,2).
        cs_rev = _load_cset(tmp_path, ['A < 1 between B=8, B=5 weight 1'])
        iv = cs_rev.constraints[0]._penalty_intervals(sim)[0]
        assert (iv['imin'], iv['imax']) == (0, 2)
        assert cs_rev.total_penalty(sim) == pytest.approx(6.0)

        # Same-value strict crossing `between B=5, B=5`: must end at step (1,2), not step (0,1).
        cs_same = _load_cset(tmp_path, ['A < 1 between B=5, B=5 weight 1'])
        iv2 = cs_same.constraints[0]._penalty_intervals(sim)[0]
        assert (iv2['imin'], iv2['imax']) == (0, 2)
        assert cs_same.total_penalty(sim) == pytest.approx(6.0)

        # Falling past 8 then 5 in the SAME step (0, 1): end is row 0.
        sim_fall = _sim_from_dict({
            'time': t,
            'A': np.array([0.0, 7.0, 20.0, 20.0]),
            'B': np.array([10.0, 0.0, 10.0, 10.0]),
        })
        cs_fall = _load_cset(tmp_path, ['A < 1 between B=8, B=5 weight 1'])
        iv3 = cs_fall.constraints[0]._penalty_intervals(sim_fall)[0]
        assert (iv3['imin'], iv3['imax']) == (0, 1)
        assert cs_fall.total_penalty(sim_fall) == pytest.approx(0.0)

    def test_gradient_uses_fixed_adjacent_window(self, tmp_path):
        cols = {
            'time': np.array([0.0, 10.0, 20.0, 30.0]),
            'A': np.array([0.0, 0.2, 0.3, 9.0]),
        }
        sim = _sim_from_dict(cols)
        raw_sens, n_param = _cell_raw_sens(['A'], 4)
        cs = _load_cset(tmp_path, ['A < 1 between 10, 20 logit scale 1.0'])
        c = cs.constraints[0]
        g = c.penalty_gradient(sim, raw_sens, {}, n_param)
        fd = _fd_cell_gradient(c, cols, ['A'])
        np.testing.assert_allclose(g, fd, rtol=1e-5, atol=1e-7)
        # Row 3 (t=30, A=9) is outside [10, 20] and must have zero gradient.
        assert g[3] == 0.0
        assert g[2] > 0.0

    @pytest.mark.bionetgen
    def test_end_to_end_signaling_pulse_coarse_grid(self, tmp_path, capsys):
        src = Path('examples/tutorial/46_model_checking/signaling_pulse.bngl')
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: signaling_pulse.bngl',
                'bngl_backend = bngsim',
                'job_type = check',
                'objective = sos',
                'experiment: qualitative, data: btw.prop, t_end: 12, n_steps: 3',
            ],
            files={
                'signaling_pulse.bngl': src.read_text(),
                'btw.prop': 'Obs_R > 1 between time=4,time=8\n',
            },
        )
        _run_check_in(tmp_path, conf)

        out = capsys.readouterr().out
        assert 'Objective value is 0.0' in out
        assert 'Satisfied 1 out of 1 constraints' in out


# =============================================================================
# #889: altpenalty compared against constant 0
# =============================================================================


class TestAltpenaltyZero889:
    """``altpenalty`` normalized with ``alt1 == 0.0`` (``X > 0``, ``0 < X``, ``X >= 0``,
    ``0 <= X``) must be applied in both penalty and gradient."""

    def test_unit_oracle_table(self, tmp_path):
        lines = [
            'A < 1 at 1 weight 10 altpenalty X > 0',
            'A < 1 at 1 weight 10 altpenalty 0 < X',
            'A < 1 at 1 weight 10 altpenalty X >= 0',
            'A < 1 at 1 weight 10 altpenalty 0 <= X',
            'A < 1 always weight 10 altpenalty X > 0',
            'A < 1 once weight 10 altpenalty X > 0',
            'A < 1 between 0, 1 weight 10 altpenalty X > 0',
            'A < 1 at 1 weight 10 altpenalty X > 0 min 1',
            'A at 0 < A at 1 weight 10 altpenalty X > 0',
        ]
        cs = _load_cset(tmp_path, lines)

        # Primary A < 1 violated (A = 5); split A(0)=6 > A(1)=5 violated (actually A(0) < A(1) violated when A=[6,5])
        sim_neg = _sim_from_dict({'time': [0.0, 1.0], 'A': [6.0, 5.0], 'X': [-3.0, -3.0]})
        sim_pos = _sim_from_dict({'time': [0.0, 1.0], 'A': [6.0, 5.0], 'X': [3.0, 3.0]})

        for line, c in zip(lines, cs.constraints):
            assert c.alt1 == 0.0, line
            # X = -3 -> 10 * max(0, 0 - (-3)) = 30 (min 1 is smaller than 3)
            assert c.penalty(sim_neg) == pytest.approx(30.0), f'X=-3: {line}'
            # X = +3 -> altpenalty holds -> 10 * min_penalty (10 if min 1, else 0)
            expected_pos = 10.0 if 'min 1' in line else 0.0
            assert c.penalty(sim_pos) == pytest.approx(expected_pos), f'X=+3: {line}'

    def test_static_gradient_with_zero_altpenalty(self, tmp_path):
        # Violated primary (A=5 > 1), violated altpenalty (X=-3 < 0): gradient must read X, not A.
        cols_viol = {'time': [0.0, 1.0], 'A': [5.0, 5.0], 'X': [-3.0, -3.0]}
        cols_sat = {'time': [0.0, 1.0], 'A': [5.0, 5.0], 'X': [3.0, 3.0]}
        raw_sens, n_param = _cell_raw_sens(['A', 'X'], 2)

        cs = _load_cset(tmp_path, ['A < 1 at 1 weight 10 altpenalty X > 0'])
        c = cs.constraints[0]

        g_viol = c.penalty_gradient(_sim_from_dict(cols_viol), raw_sens, {}, n_param)
        fd_viol = _fd_cell_gradient(c, cols_viol, ['A', 'X'])
        np.testing.assert_allclose(g_viol, fd_viol, rtol=1e-5, atol=1e-7)
        # d(10 * (0 - X[1])) / dX[1] = -10, d/dA = 0
        assert g_viol[0] == 0.0 and g_viol[1] == 0.0
        assert g_viol[3] == pytest.approx(-10.0)

        g_sat = c.penalty_gradient(_sim_from_dict(cols_sat), raw_sens, {}, n_param)
        np.testing.assert_allclose(g_sat, np.zeros(n_param), atol=1e-12)


# =============================================================================
# #890: NaN in constraint window or in at/between condition variable
# =============================================================================


class TestConstraintNaN890:
    """Partial NaNs in a window are ignored over defined rows; NaNs in condition variables
    never create crossings; all-NaN windows propagate NaN (and None in evaluate_multiple)
    instead of silently scoring 0 as satisfied."""

    def test_partial_nan_and_atvar_nan_oracle(self, tmp_path):
        nan = float('nan')
        t = np.arange(6, dtype=float)

        # Partial NaN in readout: A = [nan, 5, 5, 5, 5, 5] -> worst violation is 5 - 1 = 4.
        sim_partial = _sim_from_dict({'time': t, 'F': np.zeros(6), 'A': [nan, 5, 5, 5, 5, 5]})
        for line in ('A < 1 always', 'A < 1 once', 'A < 1 between 0, 5'):
            cs = _load_cset(tmp_path, [line])
            assert cs.total_penalty(sim_partial) == pytest.approx(4.0), line
            assert cs.number_failed(sim_partial) == 1, line

        # Leading NaN in at-variable F must not trigger a bogus crossing at row 0.
        for a0 in (0.0, 7.0):
            sim_f = _sim_from_dict({
                'time': t,
                'F': [nan, 0.1, 0.2, 0.6, 0.8, 1.0],
                'A': [a0, 5.0, 5.0, 5.0, 5.0, 5.0],
            })
            cs = _load_cset(tmp_path, ['A < 2 at F=0.5'])
            assert cs.total_penalty(sim_f) == pytest.approx(3.0)
            assert cs.number_failed(sim_f) == 1

            # Same check for BetweenConstraint and SplitAtConstraint.
            cs_btw = _load_cset(tmp_path, ['A < 2 between F=0.5, time=4'])
            iv = cs_btw.constraints[0]._penalty_intervals(sim_f)[0]
            assert (iv['imin'], iv['imax']) == (2, 5)
            assert cs_btw.total_penalty(sim_f) == pytest.approx(3.0)

            # SplitAt requires observable on both sides; test with B=2 column.
            sim_f_b = _sim_from_dict({
                'time': t,
                'F': [nan, 0.1, 0.2, 0.6, 0.8, 1.0],
                'A': [a0, 5.0, 5.0, 5.0, 5.0, 5.0],
                'B': np.full(6, 2.0),
            })
            cs_split = _load_cset(tmp_path, ['A at F=0.5 < B at time=4'])
            assert cs_split.total_penalty(sim_f_b) == pytest.approx(3.0)

    def test_partial_nan_gradient_reads_finite_achieving_row(self, tmp_path):
        cols = {
            'time': np.array([0.0, 1.0, 2.0]),
            'A': np.array([np.nan, 3.0, 6.0]),
        }
        sim = _sim_from_dict(cols)
        raw_sens, n_param = _cell_raw_sens(['A'], 3)
        for line in (
            'A < 1 always weight 2',
            'A < 1 always confidence 0.9 tolerance 2',
            'A < 1 always logit scale 1.5',
        ):
            cs = _load_cset(tmp_path, [line])
            c = cs.constraints[0]
            g = c.penalty_gradient(sim, raw_sens, {}, n_param)
            assert np.all(np.isfinite(g)), line
            assert g[0] == 0.0 and g[1] == 0.0 and g[2] > 0.0, line

    def test_all_nan_window_propagates_nan_across_all_families_and_derivatives(self, tmp_path):
        sim = _sim_from_dict({
            'time': [0.0, 1.0],
            'A': [np.nan, np.nan],
            'X': [np.nan, np.nan],
        })
        sim_alt_nan = _sim_from_dict({
            'time': [0.0, 1.0],
            'A': [5.0, 5.0],
            'X': [np.nan, np.nan],
        })
        raw_sens, n_param = _cell_raw_sens(['A', 'X'], 2)

        lines = [
            'A < 1 always weight 2',
            'A < 1 at time=0 weight 2',
            'A < 1 always confidence 0.9',                # probit step function (k=0)
            'A < 1 always confidence 0.9 tolerance 1.0',  # smooth probit (k>0)
            'A < 1 always logit scale 1.0',               # unclipped logit
            'A < 1 always logit scale 1.0 pmin 0.05 pmax 0.95',  # clipped logit
        ]
        for line in lines:
            cs = _load_cset(tmp_path, [line])
            c = cs.constraints[0]
            assert np.isnan(c.penalty(sim)), line
            assert cs.number_failed(sim) == 1, line
            g = c.penalty_gradient(sim, raw_sens, {}, n_param)
            assert np.all(np.isnan(g)), line
            if c.penalty_model != 'static':
                curv = c.penalty_curvature(sim, raw_sens, {}, n_param)
                assert np.all(np.isnan(curv)), line

        # All-NaN altpenalty when primary is violated must also return NaN, not 0.
        cs_alt = _load_cset(tmp_path, ['A < 1 always weight 5 altpenalty X > 0'])
        c_alt = cs_alt.constraints[0]
        assert np.isnan(c_alt.penalty(sim_alt_nan))
        assert cs_alt.number_failed(sim_alt_nan) == 1
        assert np.all(np.isnan(c_alt.penalty_gradient(sim_alt_nan, raw_sens, {}, n_param)))

        # ObjectiveFunction.evaluate_multiple and DirectPassObjective return None on NaN penalty.
        cs_nan = _load_cset(tmp_path, ['A < 1 always weight 1'])
        obj = objective.SumOfSquaresObjective()
        assert obj.evaluate_multiple(sim, {'m': {}}, PSet([]), [cs_nan]) is None

        sim_dp = _sim_from_dict({'time': [0.0, 1.0], 'score': [1.0, 1.0], 'A': [np.nan, np.nan]})
        dp = objective.DirectPassObjective()
        assert dp.evaluate_multiple(sim_dp, {'m': {}}, PSet([]), [cs_nan]) is None

    @pytest.mark.bionetgen
    def test_end_to_end_zero_over_zero_fraction_check(self, tmp_path, capsys):
        bngl = """\
begin model
begin parameters
  kA 10
  kB 1
  kd 0.5
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 0
end seed species
begin observables
  Molecules Aobs A()
  Molecules Bobs B()
end observables
begin functions
  fracA() = Aobs/(Aobs+Bobs)
end functions
begin reaction rules
  0 -> A() kA
  0 -> B() kB
  A() -> 0 kd
  B() -> 0 kd
end reaction rules
end model
generate_network({overwrite=>1})
simulate({suffix=>"p1", method=>"ode", t_end=>10, n_steps=>10, print_functions=>1})
"""
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'model = frac.bngl : p1.prop',
                'output_dir = out_check',
                'fit_type = check',
                'objfunc = sos',
                'parallel_count = 1',
            ],
            files={
                'frac.bngl': bngl,
                'p1.prop': 'fracA < 0.5 always\n',
            },
        )
        _run_check_in(tmp_path, conf)

        out = capsys.readouterr().out
        assert 'Satisfied 0 out of 1 constraints' in out
        eval_val = float((tmp_path / 'out_check' / 'Simulations' / 'p1_constraint_eval.txt').read_text().strip())
        # Exact analytic steady fraction: kA/(kA+kB) = 10/11, violation = 10/11 - 0.5.
        assert eval_val == pytest.approx(10.0 / 11.0 - 0.5, rel=1e-4)


# =============================================================================
# #891: static weight-penalty gradient of SplitAtConstraint
# =============================================================================


class TestSplitAtStaticGradient891:
    """Static penalty gradient of ``SplitAtConstraint`` must slice operand 2 at ``[imin2:imax2]``
    whether ``t2 < t1``, ``t2 > t1``, or ``t2 == t1``."""

    def test_unit_cell_sensitivities_match_finite_differences(self, tmp_path):
        t = np.arange(11.0)
        B = np.full(11, 10.0)
        B[4] = 1.0  # Trap in the middle of [2..6] that used to poison t2 < t1.
        cols = {'time': t, 'A': t.copy(), 'B': B}
        sim = _sim_from_dict(cols)
        raw_sens, n_param = _cell_raw_sens(['A', 'B'], 11)

        # Satisfied cases (all must give exact zero gradient and never raise ValueError).
        for line in (
            'A at 6 < B at 2 weight 1',
            'A at 2 < B at 6 weight 1',
            'A at 6 < B at 6 weight 1',
            'A at 6 < B at 2',
            'B at 2 > A at 6 weight 3',
        ):
            cs = _load_cset(tmp_path, [line])
            c = cs.constraints[0]
            assert c.penalty(sim) == 0.0, line
            g = c.penalty_gradient(sim, raw_sens, {}, n_param)
            np.testing.assert_allclose(g, np.zeros(n_param), atol=1e-12, err_msg=line)

        # Violated cases (t2 < t1 and t2 > t1, both `<` and `>`, and hinge coercion).
        cols_viol = {'time': t, 'A': 2.0 * t, 'B': np.full(11, 3.0)}
        cols_viol['B'][4] = 0.5
        sim_viol = _sim_from_dict(cols_viol)
        for line, kwargs in (
            ('A at 6 < B at 2 weight 5', {}),
            ('A at 2 < B at 6 weight 5', {}),
            ('B at 2 > A at 6 weight 5', {}),
            ('B at 6 > A at 2 weight 5', {}),
            ('A at 2 < B at 6 logit scale 0.2', {'qualitative_loss': 'hinge'}),
        ):
            cs = _load_cset(tmp_path, [line], **kwargs)
            c = cs.constraints[0]
            g = c.penalty_gradient(sim_viol, raw_sens, {}, n_param)
            fd = _fd_cell_gradient(c, cols_viol, ['A', 'B'])
            np.testing.assert_allclose(g, fd, rtol=1e-5, atol=1e-7, err_msg=line)

    @pytest.mark.bngsim
    @pytest.mark.bionetgen
    def test_end_to_end_lbfgs_split_at_both_time_orders(self, tmp_path):
        ab_bngl = """\
begin model
begin parameters
  kA 1
  kB 0.5
  B0 20
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() B0
end seed species
begin observables
  Molecules Obs_A A()
  Molecules Obs_B B()
end observables
begin reaction rules
  0 -> A() kA
  B() -> 0 kB
end reaction rules
end model
"""
        a_exp = '# time\tObs_A\n' + '\n'.join(f'{i}\t{i}' for i in range(11)) + '\n'

        # Case 1 (t2 < t1): A(6) = 6*kA < B(2) = 20*exp(-1) ~= 7.358 is INACTIVE at kA=1 -> optimum kA=1.
        # Case 2 (t2 > t1): A(2) = 2*kA < B(6) = 20*exp(-3) ~= 0.9957 is ACTIVE ->
        #   F(kA) = 0.5 * sum_{t=0..10} t^2 (kA - 1)^2 + (2*kA - 20*e^{-3})
        #   sum t^2 = 385 => dF/dkA = 385*(kA - 1) + 2 = 0 => kA* = 1 - 2/385.
        for sub, prop_line, expected_kA in (
            ('t2_lt_t1', 'tc.Obs_A at time=6 < tc.Obs_B at time=2 weight 100', 1.0),
            ('t2_gt_t1', 'tc.Obs_A at time=2 < tc.Obs_B at time=6 weight 1', 1.0 - 2.0 / 385.0),
        ):
            run_dir = tmp_path / sub
            run_dir.mkdir()
            conf = _build_conf(
                run_dir,
                conf_lines=[
                    'output_dir = out',
                    'edition = 2',
                    'model: ab.bngl',
                    'bngl_backend = bngsim',
                    'job_type = lbfgs',
                    'objective = sos',
                    'experiment: tc, data: a.exp',
                    'experiment: qual, data: split.prop, t_end: 10',
                    'uniform_var = kA 0.2 3.0',
                    'population_size = 1',
                    'max_iterations = 50',
                    'parallel_count = 1',
                    'random_seed = 7',
                    'verbosity = 0',
                ],
                files={
                    'ab.bngl': ab_bngl,
                    'a.exp': a_exp,
                    'split.prop': prop_line + '\n',
                },
            )
            alg = _run_alg_in(run_dir, LBFGSAlgorithm, conf)
            best = alg.trajectory.best_fit()
            assert best['kA'] == pytest.approx(expected_kA, rel=1e-4, abs=1e-5), sub


# =============================================================================
# #1048: constraint time outside simulated range refused at load & scoring time
# =============================================================================


class TestConstraintTimeRangeRefusal1048:
    """A constraint naming an independent-variable time/value outside the simulation's
    range must be refused at load time when known, and with ``DataMismatchError`` at scoring
    time when only known dynamically."""

    _DECAY_BNGL = """\
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""

    _DECAY_SBML_ANT = """\
model decay
  A -> ; k * A
  A = 100
  k = 0.5
end
"""

    @pytest.mark.parametrize('prop_line', [
        'Obs_A > 1000 at time=8',
        'Obs_A > 1000 at 8',
        'Obs_A > 1000 between time=8, time=10',
        'Obs_A > 1000 between time=1, time=8',
        'Obs_A > 1000 once between time=1, time=8',
        'Obs_A > 1000 between Obs_A=50, time=8',
        'Obs_A at time=2 < Obs_A at time=8',
        'Obs_A at time=8 < Obs_A at time=2',
    ])
    def test_load_time_refusal_edition2_bngl_past_t_end(self, tmp_path, prop_line):
        with pytest.raises(PybnfError, match=r'(?s)8.*5|t_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.bngl',
                    'bngl_backend = bngsim',
                    'job_type = check',
                    'objective = sos',
                    'experiment: qual, data: late.prop, t_end: 5, n_steps: 50',
                    'output_dir = out',
                ],
                files={'decay.bngl': self._DECAY_BNGL, 'late.prop': prop_line + '\n'},
                skip_bng_check=True,
            )

    def test_load_time_refusal_before_t_start_and_inverted_between(self, tmp_path):
        # Before t_start
        with pytest.raises(PybnfError, match=r't_end=5|\[2, 5\]'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.bngl',
                    'job_type = check',
                    'objective = sos',
                    'experiment: qual, data: early.prop, t_start: 2, t_end: 5, n_steps: 30',
                    'output_dir = out',
                ],
                files={'decay.bngl': self._DECAY_BNGL, 'early.prop': 'Obs_A > 1 at time=1\n'},
                skip_bng_check=True,
            )

        # Inverted between window (end <= start on time)
        for bad_between in ('Obs_A > 1 between time=4, time=2', 'Obs_A > 1 between time=3, time=3'):
            with pytest.raises(PybnfError, match=r'greater than the start'):
                _build_conf(
                    tmp_path,
                    conf_lines=[
                        'edition = 2',
                        'model: decay.bngl',
                        'job_type = check',
                        'objective = sos',
                        'experiment: qual, data: inv.prop, t_end: 5, n_steps: 50',
                        'output_dir = out',
                    ],
                    files={'decay.bngl': self._DECAY_BNGL, 'inv.prop': bad_between + '\n'},
                    skip_bng_check=True,
                )

    def test_load_time_refusal_mixed_exp_conditioned_cross_suffix_and_edition1(self, tmp_path):
        exp_txt = '# time\tObs_A\n0\t100\n2\t36.8\n5\t8.2\n'

        # Mixed .exp + .prop where .exp ends at 5
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.bngl',
                    'job_type = check',
                    'objective = sos',
                    'experiment: tc, data: tc.exp, late.prop',
                    'output_dir = out',
                ],
                files={
                    'decay.bngl': self._DECAY_BNGL,
                    'tc.exp': exp_txt,
                    'late.prop': 'Obs_A > 10 at time=8\n',
                },
                skip_bng_check=True,
            )

        # Conditioned experiment
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.bngl',
                    'job_type = check',
                    'objective = sos',
                    'condition: fast, perturbations: k = 1.0',
                    'experiment: qual, condition: fast, data: late.prop, t_end: 5',
                    'output_dir = out',
                ],
                files={'decay.bngl': self._DECAY_BNGL, 'late.prop': 'Obs_A > 10 at time=8\n'},
                skip_bng_check=True,
            )

        # Cross-suffix dotted reference
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.bngl',
                    'job_type = check',
                    'objective = sos',
                    'experiment: short, data: tc.exp',
                    'experiment: long, data: x.prop, t_end: 20',
                    'output_dir = out',
                ],
                files={
                    'decay.bngl': self._DECAY_BNGL,
                    'tc.exp': exp_txt,
                    'x.prop': 'short.Obs_A > 10 at short.time=8\n',
                },
                skip_bng_check=True,
            )

        # Edition 1 BNGL with begin actions
        ed1_bngl = self._DECAY_BNGL + 'begin actions\ngenerate_network({overwrite=>1})\nsimulate({method=>"ode",t_end=>5,n_steps=>10,suffix=>"qual"})\nend actions\n'
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'model = ed1.bngl : qual.prop',
                    'fit_type = check',
                    'objfunc = sos',
                    'output_dir = out',
                ],
                files={'ed1.bngl': ed1_bngl, 'qual.prop': 'Obs_A > 10 at time=8\n'},
                skip_bng_check=True,
            )

    @pytest.mark.parametrize(
        'backend',
        [
            pytest.param('roadrunner', marks=pytest.mark.roadrunner),
            pytest.param('bngsim', marks=pytest.mark.bngsim_sbml),
        ],
    )
    def test_load_time_refusal_sbml_backends(self, tmp_path, backend):
        sbml_xml = """\
<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="decay">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialConcentration="100" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.xml',
                    f'sbml_backend = {backend}',
                    'job_type = check',
                    'objective = sos',
                    'experiment: qual, data: late.prop, t_end: 5, n_steps: 10',
                    'output_dir = out',
                ],
                files={'decay.xml': sbml_xml, 'late.prop': 'A > 10 at time=8\n'},
            )

    @pytest.mark.bngsim_antimony
    def test_load_time_refusal_antimony_backend(self, tmp_path):
        pytest.importorskip('antimony')
        with pytest.raises(PybnfError, match=r't_end=5'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: decay.ant',
                    'job_type = check',
                    'objective = sos',
                    'experiment: qual, data: late.prop, t_end: 5, n_steps: 10',
                    'output_dir = out',
                ],
                files={'decay.ant': self._DECAY_SBML_ANT, 'late.prop': 'A > 10 at time=8\n'},
            )

    def test_valid_endpoints_and_observable_conditions_allowed(self, tmp_path):
        # Exact t_start=0, exact t_end=5, and unreachable observable Obs_A=9999 must load cleanly.
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'edition = 2',
                'model: decay.bngl',
                'job_type = check',
                'objective = sos',
                'experiment: qual, data: ok.prop, t_end: 5, n_steps: 10',
                'output_dir = out',
            ],
            files={
                'decay.bngl': self._DECAY_BNGL,
                'ok.prop': (
                    'Obs_A > 50 at time=0\n'
                    'Obs_A > 1 at time=5\n'
                    'Obs_A > 1 between time=0, time=5\n'
                    'Obs_A > 1 at Obs_A=9999\n'
                ),
            },
            skip_bng_check=True,
        )
        assert len(conf.constraints) == 1

    def test_scoring_time_refusal_raises_data_mismatch_error(self, tmp_path):
        sim = _sim_from_dict({'time': np.linspace(0.0, 5.0, 11), 'A': np.full(11, 2.0)})
        for line in (
            'A > 100 at time=8',
            'A > 100 at 8',
            'A > 100 at time=-1',
            'A > 100 between time=8, time=10',
            'A > 100 between time=1, time=8',
            'A > 100 between A=999, time=8',
            'A at time=2 < A at time=8',
            'A > 100 between time=4, time=2',
        ):
            cs = _load_cset(tmp_path, [line])
            with pytest.raises(DataMismatchError):
                cs.total_penalty(sim)

    @pytest.mark.bionetgen
    def test_dynamic_t_end_refused_at_scoring_time_end_to_end(self, tmp_path):
        # stop_if stops the ODE early (Obs_A decays from 100 below 50 around t=1.4), so
        # kept_outputs cannot know the final time at load; scoring must stop with
        # DataMismatchError rather than count the constraint at time=8 as satisfied.
        bngl = """\
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode", t_end=>10, n_steps=>20, stop_if=>"Obs_A<50", suffix=>"qual"})
end actions
"""
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'model = dyn.bngl : qual.prop',
                'bngl_backend = bngsim',
                'fit_type = check',
                'objfunc = sos',
                'output_dir = out',
            ],
            files={'dyn.bngl': bngl, 'qual.prop': 'Obs_A > 1000 at time=8\n'},
        )
        with pytest.raises(DataMismatchError, match=r'time=8'):
            _run_check_in(tmp_path, conf)

    def test_coerce_penalty_model_to_hinge_sets_min_penalty_zero(self, tmp_path):
        # Coercing a logit or probit constraint (min_penalty=None) to hinge must set
        # min_penalty=0.0 so both penalty() and penalty_gradient() work when violated.
        cols = {'time': np.array([0.0, 1.0]), 'A': np.array([5.0, 8.0])}
        sim = _sim_from_dict(cols)
        raw_sens, n_param = _cell_raw_sens(['A'], 2)
        for line, expected_weight in (
            ('A < 3 always logit scale 0.5', 2.0),
            ('A < 3 always confidence 0.9 tolerance 0.8', 2.0),
        ):
            cs = _load_cset(tmp_path, [line], qualitative_loss='hinge')
            c = cs.constraints[0]
            assert c.min_penalty == 0.0
            assert c.penalty(sim) == pytest.approx(expected_weight * 5.0)
            g = c.penalty_gradient(sim, raw_sens, {}, n_param)
            fd = _fd_cell_gradient(c, cols, ['A'])
            np.testing.assert_allclose(g, fd, rtol=1e-5, atol=1e-7)

    def test_constructor_refuses_negative_weight_minpenalty_tolerance(self):
        with pytest.raises(PybnfError, match='weight'):
            constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', weight=-1.0)
        with pytest.raises(PybnfError, match='min penalty'):
            constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', weight=1.0, minpenalty=-2.0)
        with pytest.raises(PybnfError, match='tolerance'):
            constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', weight=None,
                                        pmin=0.05, pmax=0.95, tolerance=-1.0)


# =============================================================================
# #977: constraint-only experiments on the gradient path + qualitative_scale warning
# =============================================================================


@pytest.mark.bngsim
@pytest.mark.bionetgen
class TestConstraintOnlyGradientRouting977:
    """Constraint-only experiments must receive routings and ``set_scored_suffixes`` on the
    gradient path, and ``qualitative_scale = fit s`` must not spam non-model parameter warnings."""

    _LIN_BNGL = """\
begin model
begin parameters
  kA 1
  kB 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  0 -> A() kA
end reaction rules
end model
"""

    def test_lbfgs_constraint_only_converges_to_analytic_optimum(self, tmp_path):
        # A(t) = kA * t. At t = 2, A(2) = 2*kA.
        # Two opposite logit constraints at t=2:
        #   Obs_A < 4 logit scale 1.0  -> log(1 + exp(2*kA - 4))
        #   Obs_A > 4 logit scale 1.0  -> log(1 + exp(4 - 2*kA))
        # By symmetry, the unique global minimizer is 2*kA = 4 => kA* = 2.0, objective = 2*ln(2).
        prop = 'Obs_A < 4 at time=2 logit scale 1.0\nObs_A > 4 at time=2 logit scale 1.0\n'
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: lin.bngl',
                'bngl_backend = bngsim',
                'job_type = lbfgs',
                'objective = sos',
                'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = kA 0.2 5.0',
                'population_size = 1',
                'max_iterations = 30',
                'parallel_count = 1',
                'random_seed = 3',
                'verbosity = 0',
            ],
            files={'lin.bngl': self._LIN_BNGL, 'c.prop': prop},
        )
        alg = _run_alg_in(tmp_path, LBFGSAlgorithm, conf)
        best = alg.trajectory.best_fit()
        assert best['kA'] == pytest.approx(2.0, rel=1e-4, abs=1e-4)
        assert alg.trajectory.best_score() == pytest.approx(2.0 * np.log(2.0), rel=1e-5)

    def test_gntr_constraint_only_converges_to_analytic_optimum(self, tmp_path):
        prop = 'Obs_A < 4 at time=2 logit scale 1.0\nObs_A > 4 at time=2 logit scale 1.0\n'
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: lin.bngl',
                'bngl_backend = bngsim',
                'job_type = gntr',
                'objective = sos',
                'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = kA 0.2 5.0',
                'population_size = 1',
                'max_iterations = 30',
                'parallel_count = 1',
                'random_seed = 3',
                'verbosity = 0',
            ],
            files={'lin.bngl': self._LIN_BNGL, 'c.prop': prop},
        )
        alg = _run_alg_in(tmp_path, GNTRAlgorithm, conf)
        best = alg.trajectory.best_fit()
        assert best['kA'] == pytest.approx(2.0, rel=1e-4, abs=1e-4)

    def test_lbfgs_constraint_only_with_condition_and_estimated_scale_no_warning(self, tmp_path, caplog):
        # Condition sets kB=0 (a distinct conditioned suffix `e1cond`), plus qualitative_scale = fit s.
        prop = 'Obs_A < 4 at time=2 logit scale 1.0\nObs_A > 4 at time=2 logit scale 1.0\n'
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: lin.bngl',
                'bngl_backend = bngsim',
                'job_type = lbfgs',
                'objective = sos',
                'qualitative_scale = fit s',
                'condition: cond, perturbations: kB = 0',
                'experiment: e1, condition: cond, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = kA 0.2 5.0',
                'loguniform_var = s 0.2 5.0',
                'population_size = 1',
                'max_iterations = 20',
                'parallel_count = 1',
                'random_seed = 3',
                'verbosity = 0',
            ],
            files={'lin.bngl': self._LIN_BNGL, 'c.prop': prop},
        )
        with caplog.at_level(logging.WARNING, logger='pybnf.bngsim_model.net_model'):
            alg = _run_alg_in(tmp_path, LBFGSAlgorithm, conf)
        best = alg.trajectory.best_fit()
        assert best['kA'] == pytest.approx(2.0, rel=1e-3, abs=1e-3)
        # No spurious warning about qualitative_scale parameter `s` not found in the model.
        assert not any('could not set free parameter s=' in rec.getMessage() for rec in caplog.records)

    def test_trf_refuses_constraint_only_with_pointer_to_lbfgs(self, tmp_path):
        prop = 'Obs_A < 4 at time=2 logit scale 1.0\n'
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: lin.bngl',
                'bngl_backend = bngsim',
                'job_type = trf',
                'objective = sos',
                'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = kA 0.2 5.0',
                'population_size = 1',
                'max_iterations = 5',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            files={'lin.bngl': self._LIN_BNGL, 'c.prop': prop},
        )
        with pytest.raises(PybnfError, match='exact least-squares residual') as exc_info:
            _run_alg_in(tmp_path, TRFAlgorithm, conf)
        assert any('lbfgs' in h for h in (exc_info.value.hints or ()))

    def test_lbfgs_refuses_stochastic_constraint_only_experiment(self, tmp_path):
        prop = 'Obs_A < 4 at time=2 logit scale 1.0\n'
        conf = _build_conf(
            tmp_path,
            conf_lines=[
                'output_dir = out',
                'edition = 2',
                'model: lin.bngl',
                'bngl_backend = bngsim',
                'job_type = lbfgs',
                'objective = sos',
                'experiment: e1, method: ssa, data: c.prop, t_end: 4, n_steps: 4',
                'uniform_var = kA 0.2 5.0',
                'population_size = 1',
                'max_iterations = 5',
                'parallel_count = 1',
                'verbosity = 0',
            ],
            files={'lin.bngl': self._LIN_BNGL, 'c.prop': prop},
        )
        with pytest.raises(PybnfError):
            _run_alg_in(tmp_path, LBFGSAlgorithm, conf)


# =============================================================================
# Follow-up regression tests for edge cases and sibling interactions
# =============================================================================


class TestConstraintEdgeCasesAndInteractions:
    """Regression coverage for species-IC scans, tight/simultaneous between windows,
    all-NaN condition columns and NaN-bridged crossings, coercion refusals, decreasing
    parameter scans, probability-bound validation, and whole-fit normalization on
    constraint-only fits."""

    _SBML_AB = """\
<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="ab">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="10" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""

    @pytest.mark.parametrize(
        'backend',
        [
            pytest.param('roadrunner', marks=pytest.mark.roadrunner),
            pytest.param('bngsim', marks=pytest.mark.bngsim_sbml),
        ],
    )
    def test_sbml_species_ic_param_scan_uses_suffix_0_indvar(self, tmp_path, backend):
        # Scanning species A names the indvar column `A_0`, while `A` stays an output observable.
        # Valid observable condition `at A=200` must load; out-of-range `at A_0=200` must refuse.
        base_lines = [
            'model = ab.xml : ps.prop',
            f'sbml_backend = {backend}',
            'param_scan = param:A, min:0, max:100, step:20, time:5, suffix:ps',
            'fit_type = check',
            'objfunc = sos',
            'output_dir = out',
        ]
        conf_ok = _build_conf(
            tmp_path / f'ok_{backend}',
            conf_lines=base_lines,
            files={'ab.xml': self._SBML_AB, 'ps.prop': 'B < 10 at A=200\n'},
        )
        assert len(conf_ok.constraints) == 1

        with pytest.raises(PybnfError, match=r'A_0=200') as exc_info:
            _build_conf(
                tmp_path / f'bad_{backend}',
                conf_lines=base_lines,
                files={'ab.xml': self._SBML_AB, 'ps.prop': 'B < 10 at A_0=200\n'},
            )
        assert 't_end=' not in str(exc_info.value)

    def test_between_tight_same_var_and_simultaneous_cross_var_windows(self, tmp_path):
        sim = _sim_from_dict({
            'time': [0.0, 5.0, 10.0, 15.0, 20.0],
            'A': [0.0, 0.0, 100.0, 100.0, 100.0],
        })
        for lo, hi in ((5.0, 5.00004), (4.99996, 5.0), (4.99999, 5.00001)):
            c = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, None, lo, None, hi)
            iv = c._penalty_intervals(sim)[0]
            assert (iv['imin'], iv['imax']) == (1, 2), (lo, hi)
            assert c.penalty(sim) == 0.0, (lo, hi)

        # Cross-variable simultaneous exact hit at row 1 stops at row 1.
        sim_cross = _sim_from_dict({
            'time': [0.0, 5.0, 10.0, 15.0],
            'B': [0.0, 5.0, 10.0, 15.0],
            'C': [0.0, 10.0, 20.0, 30.0],
            'A': [0.0, 0.0, 100.0, 100.0],
        })
        c_cross = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'B', 5.0, 'C', 10.0)
        iv_cross = c_cross._penalty_intervals(sim_cross)[0]
        assert (iv_cross['imin'], iv_cross['imax']) == (1, 2)
        assert c_cross.penalty(sim_cross) == 0.0

        # Cross-variable where `end` hit AT row 0 while `start` strictly crossed AFTER row 0:
        # `end` happened before `start`, so window continues until end of simulation.
        sim_pre = _sim_from_dict({
            'time': [0.0, 5.0, 10.0],
            'B': [0.0, 10.0, 20.0],   # crosses 5 strictly between row 0 and row 1
            'C': [10.0, 20.0, 30.0],  # equals 10 at row 0 (before B crosses 5)
            'A': [0.0, 0.0, 10.0],
        })
        c_pre = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'B', 5.0, 'C', 10.0)
        iv_pre = c_pre._penalty_intervals(sim_pre)[0]
        assert (iv_pre['imin'], iv_pre['imax']) == (0, 3)
        assert c_pre.penalty(sim_pre) == pytest.approx(9.0)

    def test_all_nan_condition_columns_and_nan_bridged_crossings(self, tmp_path):
        sim_all_nan = _sim_from_dict({
            'time': [np.nan, np.nan],
            'A': [100.0, 100.0],
            'B': [np.nan, np.nan],
            'C': [0.0, 10.0],
        })
        raw_sens, n_param = _cell_raw_sens(['A', 'B', 'C'], 2)

        for c in (
            constraint.AtConstraint('A', '<', 1.0, 'm', 'tc', 1.0, None, 0.5),
            constraint.AtConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'B', 0.5),
            constraint.SplitAtConstraint('A', 'C', 5.0, '<', 'A', 'B', 0.5, 'm', 'tc', 1.0),
            constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'C', 5.0, 'B', 0.5),
        ):
            assert np.isnan(c.penalty(sim_all_nan))
            assert np.all(np.isnan(c.penalty_gradient(sim_all_nan, raw_sens, {}, n_param)))
            cs = constraint.ConstraintSet('m', 'tc')
            cs.constraints = [c]
            assert cs.number_failed(sim_all_nan) == 1
            assert objective.SumOfSquaresObjective().evaluate_multiple(
                sim_all_nan, {'m': {}}, PSet([]), [cs]
            ) is None

        # Smooth model curvature also returns all-NaN on all-NaN condition column.
        c_logit = constraint.AtConstraint('A', '<', 1.0, 'm', 'tc', None, 'B', 0.5, scale=1.0)
        assert np.isnan(c_logit.penalty(sim_all_nan))
        assert np.all(np.isnan(c_logit.penalty_curvature(sim_all_nan, raw_sens, {}, n_param)))

        # NaN-bridged crossing: F jumps from 0.0 across 5.0 to 10.0 over an interior NaN row.
        sim_bridge = _sim_from_dict({
            'time': [0.0, 1.0, 2.0],
            'F': [0.0, np.nan, 10.0],
            'A': [8.0, 0.0, 0.0],
        })
        assert constraint._crossing_indices([0.0, np.nan, 10.0], 5.0).tolist() == [0]
        c_bridge = constraint.AtConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'F', 5.0)
        assert c_bridge.penalty(sim_bridge) == pytest.approx(7.0)

    def test_coerce_penalty_model_refuses_altpenalty_and_nonzero_min_penalty(self):
        for target in ('logit', 'probit'):
            c_alt = constraint.AlwaysConstraint(
                'A', '<', 1.0, 'm', 'tc', weight=2.0, altpenalty=['B', '<', 0.0]
            )
            with pytest.raises(PybnfError, match='altpenalty'):
                c_alt.coerce_penalty_model(target)

            c_min = constraint.AlwaysConstraint(
                'A', '<', 1.0, 'm', 'tc', weight=2.0, minpenalty=5.0
            )
            with pytest.raises(PybnfError, match='min penalty'):
                c_min.coerce_penalty_model(target)

    def test_between_decreasing_parameter_scan_refuses_inverted_window(self, tmp_path):
        # Scoring-time refusal on decreasing scan [10, 5, 0]
        sim_dec = _sim_from_dict({'k': [10.0, 5.0, 0.0], 'A': [0.0, 0.0, 100.0]})
        c_inv = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'k', 2.0, 'k', 8.0)
        with pytest.raises(DataMismatchError, match='less than the start'):
            c_inv.penalty(sim_dec)

        # Valid decreasing window [8, 2] works cleanly.
        c_ok = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'k', 8.0, 'k', 2.0)
        iv = c_ok._penalty_intervals(sim_dec)[0]
        assert (iv['imin'], iv['imax']) == (0, 2)
        assert c_ok.penalty(sim_dec) == 0.0

        # Load-time refusal for BNGL decreasing parameter_scan and bifurcate.
        bngl_tpl = """\
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
begin actions
  generate_network({{overwrite=>1}})
  {action}
end actions
"""
        for idx, action in enumerate((
            'parameter_scan({method=>"ode",parameter=>"k",par_scan_vals=>[2.0,1.0,0.1],t_end=>5,suffix=>"ps"})',
            'bifurcate({method=>"ode",parameter=>"k",par_min=>2.0,par_max=>0.1,n_scan_pts=>5,t_end=>5,suffix=>"ps"})',
        )):
            with pytest.raises(PybnfError, match='less than the start'):
                _build_conf(
                    tmp_path / f'dec_{idx}',
                    conf_lines=[
                        'model = m.bngl : ps.prop',
                        'fit_type = check',
                        'objfunc = sos',
                        'output_dir = out',
                    ],
                    files={
                        'm.bngl': bngl_tpl.format(action=action),
                        'ps.prop': 'Obs_A < 1 between k=0.2, k=1.5\n',
                    },
                    skip_bng_check=True,
                )

            # Out-of-range bifurcate / parameter_scan point refused at load time without `t_end=`.
            with pytest.raises(PybnfError, match=r'k=5') as exc_info:
                _build_conf(
                    tmp_path / f'oor_{idx}',
                    conf_lines=[
                        'model = m.bngl : ps.prop',
                        'fit_type = check',
                        'objfunc = sos',
                        'output_dir = out',
                    ],
                    files={
                        'm.bngl': bngl_tpl.format(action=action),
                        'ps.prop': 'Obs_A < 1 at k=5\n',
                    },
                    skip_bng_check=True,
                )
            assert 't_end=' not in str(exc_info.value)

    def test_constructor_validates_nan_probabilities_zero_pmax_and_none_minpenalty(self):
        # Programmatic minpenalty=None with static weight defaults cleanly to 0.0.
        c = constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', weight=1.0, minpenalty=None)
        assert c.min_penalty == 0.0

        for kwargs in (
            dict(weight=None, pmin=float('nan'), pmax=0.95, tolerance=1.0),
            dict(weight=None, pmin=0.05, pmax=float('nan'), tolerance=1.0),
            dict(weight=None, pmin=0.0, pmax=0.0, tolerance=1.0),
            dict(weight=None, scale=1.0, pmin=float('nan'), pmax=0.95),
            dict(weight=None, scale=1.0, pmin=0.05, pmax=float('nan')),
            dict(weight=None, scale=1.0, pmin=0.0, pmax=0.0),
        ):
            with pytest.raises(PybnfError):
                constraint.AlwaysConstraint('A', '<', 5.0, 'm', 'tc', **kwargs)

    @pytest.mark.bngsim_sbml
    def test_whole_fit_normalization_on_constraint_only_fit_is_refused(self, tmp_path):
        with pytest.raises(PybnfError, match=r'normalization.*measured \.exp'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'edition = 2',
                    'model: ab.xml',
                    'sbml_backend = bngsim',
                    'job_type = lbfgs',
                    'objective = sos',
                    'normalization = peak',
                    'experiment: e1, data: c.prop, t_end: 4, n_steps: 4',
                    'uniform_var = k 0.1 2.0',
                    'population_size = 1',
                    'max_iterations = 5',
                    'output_dir = out',
                ],
                files={'ab.xml': self._SBML_AB, 'c.prop': 'A < 5 at time=2 logit scale 1.0\n'},
            )

    def test_isclose_boundary_symmetry_matches_crossing_indices(self, tmp_path):
        """Range guards at load and scoring time must use the same np.isclose argument order
        as _crossing_indices so a near-boundary target is never accepted and then missed."""
        # Lower boundary: lo=10.0, val=9.9999000001 -> np.isclose(val, lo, atol=0.) is True
        # while np.isclose(lo, val, atol=0.) is False.
        val_lo = 9.9999000001
        assert np.isclose(val_lo, 10.0, atol=0.)
        assert not np.isclose(10.0, val_lo, atol=0.)
        sim_lo = _sim_from_dict({'time': [10.0, 20.0], 'A': [100.0, 100.0]})
        c_lo = constraint.AtConstraint('A', '<', 1.0, 'm', 'tc', 1.0, None, val_lo)
        with pytest.raises(DataMismatchError, match=r'outside the simulated range'):
            c_lo.penalty(sim_lo)

        # Negative upper boundary: hi=-10.0, val=-9.9999000001 -> same asymmetry.
        val_hi = -9.9999000001
        assert np.isclose(val_hi, -10.0, atol=0.)
        assert not np.isclose(-10.0, val_hi, atol=0.)
        sim_hi = _sim_from_dict({'k': [-20.0, -10.0], 'A': [100.0, 100.0]})
        c_hi = constraint.AtConstraint('A', '<', 1.0, 'm', 'tc', 1.0, 'k', val_hi)
        with pytest.raises(DataMismatchError, match=r'outside the simulated range'):
            c_hi.penalty(sim_hi)

        # Load-time guard refuses the same asymmetric lower boundary on BNGL t_start=10.
        bngl = """\
begin model
begin parameters
  k 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules Obs_A A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_start=>10,t_end=>20,n_steps=>10,suffix=>"tc"})
end actions
"""
        with pytest.raises(PybnfError, match=r'outside the simulated range'):
            _build_conf(
                tmp_path,
                conf_lines=[
                    'model = m.bngl : tc.prop',
                    'fit_type = check',
                    'objfunc = sos',
                    'output_dir = out',
                ],
                files={'m.bngl': bngl, 'tc.prop': f'Obs_A < 1 at {val_lo}\n'},
                skip_bng_check=True,
            )

    def test_between_tight_window_on_plateau_or_duplicate_times(self):
        """A tight between window on a plateau / duplicated timestamp must not leak to the end."""
        sim_dup = _sim_from_dict({
            'time': [0.0, 10.0, 10.0, 20.0],
            'A': [0.0, 0.0, 0.0, 100.0],
        })
        c_dup = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, None, 10.0, None, 10.00005)
        iv = c_dup._penalty_intervals(sim_dup)[0]
        assert (iv['imin'], iv['imax']) == (1, 2)
        assert c_dup.penalty(sim_dup) == 0.0

        # Plateau at the end of the trajectory falls back to the preceding distinct point.
        sim_end_plateau = _sim_from_dict({
            'time': [0.0, 10.0, 10.0],
            'A': [100.0, 0.0, 100.0],
        })
        c_end = constraint.BetweenConstraint('A', '<', 1.0, 'm', 'tc', 1.0, None, 9.99995, None, 10.0)
        iv_end = c_end._penalty_intervals(sim_end_plateau)[0]
        assert (iv_end['imin'], iv_end['imax']) == (1, 2)
        assert c_end.penalty(sim_end_plateau) == 0.0

    def test_coerce_penalty_model_same_family_is_noop(self):
        """Coercing a constraint to its own family must preserve zero-scale and static fields."""
        c_zero_w = constraint.AlwaysConstraint(
            'A', '<', 1.0, 'm', 'tc', weight=0.0, altpenalty=['B', '<', 0.0], minpenalty=3.0
        )
        c_zero_w.coerce_penalty_model('hinge')
        assert c_zero_w.penalty_model == 'static'
        assert c_zero_w.weight == 0.0
        assert c_zero_w.alt1 == 'B'
        assert c_zero_w.min_penalty == 3.0

        c_step = constraint.AlwaysConstraint(
            'A', '<', 1.0, 'm', 'tc', weight=None, pmin=0.05, pmax=0.95, tolerance=0.0
        )
        c_step.coerce_penalty_model('probit')
        assert c_step.penalty_model == 'likelihood'
        assert c_step.tolerance == 0.0
        assert c_step.pmin == 0.05 and c_step.pmax == 0.95

        c_logit = constraint.AlwaysConstraint(
            'A', '<', 1.0, 'm', 'tc', weight=None, scale=2.5, pmin=0.01, pmax=0.99
        )
        c_logit.coerce_penalty_model('logit')
        assert c_logit.penalty_model == 'logit'
        assert c_logit.scale == 2.5
        assert c_logit.pmin == 0.01 and c_logit.pmax == 0.99

    def test_static_penalty_curvature_propagates_nan_and_checks_length(self):
        """Static get_penalty_curvature must return NaN over all-NaN observable or alt windows."""
        sim_nan_obs = _sim_from_dict({
            'time': [0.0, 1.0],
            'A': [np.nan, np.nan],
            'B': [10.0, 10.0],
        })
        raw_sens, n_param = _cell_raw_sens(['A', 'B'], 2)
        c_static = constraint.AlwaysConstraint('A', '<', 1.0, 'm', 'tc', weight=2.0)
        assert np.isnan(c_static.penalty(sim_nan_obs))
        assert np.all(np.isnan(c_static.penalty_gradient(sim_nan_obs, raw_sens, {}, n_param)))
        assert np.all(np.isnan(c_static.penalty_curvature(sim_nan_obs, raw_sens, {}, n_param)))

        # Violated static constraint with all-NaN altpenalty column also propagates NaN to curvature.
        c_alt_nan = constraint.AlwaysConstraint(
            'B', '<', 1.0, 'm', 'tc', weight=2.0, altpenalty=['A', '<', 0.0]
        )
        assert np.isnan(c_alt_nan.penalty(sim_nan_obs))
        assert np.all(np.isnan(c_alt_nan.penalty_gradient(sim_nan_obs, raw_sens, {}, n_param)))
        assert np.all(np.isnan(c_alt_nan.penalty_curvature(sim_nan_obs, raw_sens, {}, n_param)))

    def test_empty_and_all_nonfinite_sim_outputs_score_nan_not_zero(self):
        """Empty 0-row or all-nonfinite condition columns must return NaN across all constraint
        classes so objective evaluation rejects them as failed rather than scoring 0.0."""
        empty_d = data.Data(arr=np.empty((0, 3)))
        empty_d.cols = {'time': 0, 'A': 1, 'B': 2}
        empty_d.headers = {0: 'time', 1: 'A', 2: 'B'}
        empty_d.indvar = 'time'
        sim_empty = {'m': {'tc': empty_d}}

        sim_all_inf = _sim_from_dict({
            'time': [np.inf, np.inf],
            'A': [10.0, 10.0],
            'B': [np.inf, np.inf],
        })
        raw_sens, n_param = _cell_raw_sens(['A', 'B'], 2)

        for sim in (sim_empty, sim_all_inf):
            for c in (
                constraint.AtConstraint('A', '<', 5.0, 'm', 'tc', 10.0, None, 2.0),
                constraint.AtConstraint('A', '<', 5.0, 'm', 'tc', 10.0, 'B', 2.0),
                constraint.SplitAtConstraint('A', None, 1.0, '<', 'B', None, 2.0, 'm', 'tc', 10.0),
                constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 10.0, None, 1.0, None, 2.0),
            ):
                assert np.isnan(c.penalty(sim))
                assert np.all(np.isnan(c.penalty_gradient(sim, raw_sens, {}, n_param)))
                assert np.all(np.isnan(c.penalty_curvature(sim, raw_sens, {}, n_param)))
                cs = constraint.ConstraintSet('m', 'tc')
                cs.constraints = [c]
                assert objective.SumOfSquaresObjective().evaluate_multiple(
                    sim, {'m': {}}, PSet([]), [cs]
                ) is None

    def test_between_tight_window_ending_at_local_extremum_closes_at_extremum(self):
        """A tight same-variable between window ending at a local peak or trough must close at
        the extremum row rather than running to the end of the simulation."""
        sim_peak = _sim_from_dict({
            'time': [0.0, 1.0, 2.0],
            'C': [0.0, 10.0, 0.0],
            'A': [0.0, 0.0, 100.0],
        })
        c_peak = constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 1.0, 'C', 9.99999, 'C', 10.0)
        iv_peak = c_peak._penalty_intervals(sim_peak)[0]
        assert (iv_peak['imin'], iv_peak['imax']) == (1, 2)
        assert c_peak.penalty(sim_peak) == 0.0

        sim_trough = _sim_from_dict({
            'time': [0.0, 1.0, 2.0],
            'C': [20.0, 10.0, 20.0],
            'A': [0.0, 0.0, 100.0],
        })
        c_trough = constraint.BetweenConstraint('A', '<', 5.0, 'm', 'tc', 1.0, 'C', 10.00001, 'C', 10.0)
        iv_trough = c_trough._penalty_intervals(sim_trough)[0]
        assert (iv_trough['imin'], iv_trough['imax']) == (1, 2)
        assert c_trough.penalty(sim_trough) == 0.0
