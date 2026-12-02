"""Eighth independent review of the ``fix/ms-batch`` branch (at 17a80487).

The seventh round's commit made a knot's offset relative: a coordinate ``u`` holds the state
``10**u - c`` with ``c = KNOT_OFFSET * (that state's scale)``, and a state's scale is read off
the seeding run of the rung being built. So ``c`` now belongs to a rung. The ladder still
carries a knot from one rung to the next as its *coordinate*
(:meth:`~pybnf.transcription.layout.AugmentedLayout.carry_over`, matched by name), and the
next rung decodes it with its own ``c``. Wherever the scale moved between the two rungs, a
coordinate that held the state ``s`` now holds ``s + c_old - c_new``. For a state of ordinary
size that is a relative 1e-12. For a state that is exactly 0 it is the whole value: a small
positive number where the scale fell, a small **negative** one where it rose.

The model here is a receptor activated through a Hill function of a ligand with a fractional
exponent, ``kact L^1.5 / (K^1.5 + L^1.5)``, with a no-ligand control, beside a product that
accumulates at a fitted rate (so the control's largest state, which the ligand's floored scale
follows, moves with the fit). ``L**1.5`` is not a number for ``L < 0``.

Every expected number is a closed form evaluated with numpy, or scipy's least squares on that
closed form; none is PyBNF's own output.

Fail on the branch (FINDINGS):

* a control knot that held ``L = 0`` on the rung before holds ``-4.8e-23`` after the carry
  wherever the fitted rate rose, the next rung cannot be evaluated at its own start, the
  ladder ends ``inner_failed`` and the unsegmented rung never runs
  (``..._after_it_is_carried_to_a_rung_with_another_scale[up]``,
  ``test_ms_runs_every_rung_..._beside_a_zero_ligand_control[18.0]``). The commit before
  (a9454539, an offset that was the same number on every rung) runs all three rungs of the
  same job and reports scipy's optimum;
* where the rate fell the knot holds ``+4.8e-23`` rather than 0 (``[down]``; harmless on this
  model, and what an unseeded autocatalyst regrows from);
* a state's scale takes the wild type's declared value under a condition that lowers it
  (``test_a_knot_under_a_condition_is_scaled_by_what_its_state_reaches_there``).

Pass on the branch (controls): the same carry between two rungs of one scale, and the whole
ladder where the fitted rate falls.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.shooting import seed_stage

from . import recovery_harness as H

needs_sensitivities = pytest.mark.skipif(
    not BNGSIM_HAS_OUTPUT_SENS,
    reason='needs a bngsim build with the output_sensitivities feature')


def _load(tmp_path, *lines):
    """A Configuration loaded through the parser, as ``pybnf -c`` loads one."""
    lines = list(lines)
    for key, value in (('population_size', 1), ('max_iterations', 30)):
        if not any(line.startswith(key + ' ') for line in lines):
            lines.append('%s = %s' % (key, value))
    text = '\n'.join(lines + [
        'output_dir = %s' % (Path(tmp_path) / 'out'), 'verbosity = 0', 'delete_old_files = 1',
        'wall_time_sim = 0', 'parallel_count = 1']) + '\n'
    return config.Configuration(ploop(text.splitlines(keepends=True)))


def _exp_file(path, times, columns):
    names = list(columns)
    Path(path).write_text('#\ttime\t%s\n' % '\t'.join(names) + ''.join(
        '%.15g\t%s\n' % (t, '\t'.join('%.15g' % columns[name][i] for name in names))
        for i, t in enumerate(times)))
    return str(path)


def _seed(alg, specs, n_segments, reported):
    reported = np.asarray(reported, dtype=float)
    stage = seed_stage(specs, n_segments, alg.objective, alg.variables, alg._pset_from_u,
                       reported)
    return stage, stage.layout.initial_point(reported)


# ---------------------------------------------------------------------------
# A ligand that is 0 in the control, read through a fractional power
# ---------------------------------------------------------------------------

_HILL = """begin model
begin parameters
  kact 2
  K    0.5
  h    1.5
  kd   0.5
  kb   2
  L0   0
end parameters
begin molecule types
  L()
  R()
  Rp()
  P()
end molecule types
begin seed species
  L()  L0
  R()  1
  Rp() 0
  P()  0
end seed species
begin observables
  Molecules Ltot L()
  Molecules Rptot Rp()
  Molecules Ptot P()
end observables
begin functions
  act() = kact*Ltot^h/(K^h + Ltot^h)
end functions
begin reaction rules
  R() -> Rp() act()
  Rp() -> R() kd
  0 -> P() kb
end reaction rules
end model
"""

_K, _H, _KD = 0.5, 1.5, 0.5
_T = np.linspace(0.0, 6.0, 25)


def _rp(t, kact, dose, start=0.0, since=0.0):
    """``Rp(t)`` of ``R -> Rp`` at ``a = kact dose^h / (K^h + dose^h)``, ``Rp -> R`` at kd, with
    ``R + Rp = 1``, from ``Rp(since) = start``: a relaxation to ``a / (a + kd)`` at rate
    ``a + kd``. Identically 0 from 0 at no dose."""
    a = kact * dose ** _H / (_K ** _H + dose ** _H)
    plateau = a / (a + _KD)
    return plateau + (start - plateau) * np.exp(-(a + _KD) * (np.asarray(t, dtype=float) - since))


def _hill_job(tmp_path, kb_true, *extra):
    """The dosed experiment (L = 1, by a ``condition:``) and the wild-type control (L = 0),
    each scoring Rp and the product P = kb t; ``(configuration, data, residuals)``."""
    model = Path(tmp_path) / 'hill.bngl'
    model.write_text(_HILL)
    rng = np.random.default_rng(7)
    dosed = {'Rptot': _rp(_T, 2.0, 1.0) + rng.normal(0.0, 0.01, _T.size),
             'Ptot': kb_true * _T + rng.normal(0.0, 0.05, _T.size)}
    ctrl = {'Rptot': np.zeros(_T.size),
            'Ptot': kb_true * _T + rng.normal(0.0, 0.05, _T.size)}

    def residuals(point):
        kact, kb = point
        return np.concatenate([_rp(_T, kact, 1.0) - dosed['Rptot'], kb * _T - dosed['Ptot'],
                               np.zeros(_T.size) - ctrl['Rptot'], kb * _T - ctrl['Ptot']])

    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos',
                 'uniform_var = kact 0.2 10', 'uniform_var = kb 0.1 20',
                 'condition: dose, perturbations: L0 = 1',
                 'experiment: dosed, condition: dose, data: %s'
                 % _exp_file(Path(tmp_path) / 'dosed.exp', _T, dosed),
                 'experiment: ctrl, data: %s' % _exp_file(Path(tmp_path) / 'ctrl.exp', _T, ctrl),
                 *extra)
    return conf, (dosed, ctrl), residuals


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('direction, kb_next', [('same', 10.05), ('down', 2.0), ('up', 18.0)])
def test_a_knot_that_held_zero_holds_zero_after_it_is_carried_to_a_rung_with_another_scale(
        tmp_path, direction, kb_next):
    """The four-segment rung is built at ``kb = 10.05`` and holds ``L = 0.0`` at every knot of
    the control. Its point, with ``kb`` moved to where a rung would move it, is carried into
    the two-segment rung built there, exactly as the ladder carries it.

    L has no reaction and starts at 0 in the control, so it is 0 at every time whatever the
    parameters: the carried knot holds 0. The two-segment rung's own score at the carried point
    is then a closed form. Rp restarts at the knot (t = 3) from the value it had there, with
    ``kact`` unchanged, so it is the unbroken relaxation; P restarts from the carried
    ``10.05 * 3`` and grows at the new rate, ``30.15 + kb (t - 3)``, and is ``kb t`` before
    the knot.

    ``same`` is the control: no scale moved, and the branch passes. ``down`` leaves
    ``+4.8e-23`` at the knot (the score still agrees: ``L**1.5`` of that is nothing). ``up``
    leaves ``-4.8e-23``, and the rung has no score at its own start."""
    del direction
    H.require_bng2pl()
    conf, (dosed, ctrl), _residuals = _hill_job(tmp_path, 18.0)
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()

    kact, kb_first = 3.0, 10.05
    first, u_first = _seed(alg, specs, 4, [kact, kb_first])
    control = next(e for e in first.experiments if e.key[1] == 'ctrl')
    for segment in (1, 2, 3):
        assert first._knot_state(u_first, control, segment)['L()'] == 0.0

    moved = u_first.copy()
    moved[list(first.layout.names).index('kb')] = kb_next
    second, _fresh = _seed(alg, specs, 2, first.layout.reported_of(moved))
    # The ladder carries a knot as the state it holds (MultipleShootingProblem.carried_from);
    # at review time it copied the coordinate (first.layout.carry_over), which is what failed.
    carried = second.carried_from(first, moved)
    control = next(e for e in second.experiments if e.key[1] == 'ctrl')

    held = float(second._knot_state(carried, control, 1)['L()'])
    late = _T >= 3.0
    p_segmented = np.where(late, kb_first * 3.0 + kb_next * (_T - 3.0), kb_next * _T)
    expected = 0.5 * (np.sum((_rp(_T, kact, 1.0) - dosed['Rptot']) ** 2)
                      + np.sum((p_segmented - dosed['Ptot']) ** 2)
                      + np.sum((0.0 - ctrl['Rptot']) ** 2)
                      + np.sum((p_segmented - ctrl['Ptot']) ** 2))
    scored = second.objective_at(carried).value
    assert np.isfinite(scored), (
        'the two-segment rung cannot be evaluated at the point carried into it: the control '
        'knot that held L = 0 now holds %.4g' % held)
    assert scored == pytest.approx(expected, rel=1e-6)
    assert held == 0.0, 'the control knot that held L = 0 holds %.4g after the carry' % held


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('kb_true', [2.0, 18.0])
def test_ms_runs_every_rung_and_reports_scipys_optimum_beside_a_zero_ligand_control(
        tmp_path, monkeypatch, kb_true):
    """The whole ladder from the box centre (``kb = 10.05``), with six outer iterations a rung
    so the four-segment rung stops short and the later rungs have work to do. The oracle is
    scipy's least squares on the closed forms over all 100 residuals.

    At ``kb = 2`` the fitted rate falls and the branch passes. At ``kb = 18`` it rises: the
    carried control knot is negative, the two-segment rung is ``inner_failed`` at its start,
    and the run ends there reporting the four-segment rung's 0.0614 where the optimum is
    0.0548. The commit before this one ran m=4, m=2, m=1 on the same job and reported 0.0548."""
    H.require_bng2pl()
    H.install(monkeypatch)
    conf, _data, residuals = _hill_job(tmp_path, kb_true, 'ms_max_iterations = 6')
    oracle = least_squares(residuals, [2.0, kb_true], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert len(oracle.fun) == 100

    alg = H.build(conf, 'ms')
    H.drive(alg)
    result, = alg.homotopies
    ran = [(stage.name, stage.outer.stop_reason) for stage in result.stages]
    assert [name for name, _stop in ran] == ['m=4', 'm=2', 'm=1'], (
        'the ladder ended %r after %r, at a best objective of %.6g where the optimum is %.6g'
        % (result.stop_reason, ran, alg.trajectory.best_score(), 0.5 * np.sum(oracle.fun ** 2)))
    assert result.stop_reason == 'completed'
    best = H.best_params(alg, ['kact', 'kb'])
    assert [best['kact'], best['kb']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)


# ---------------------------------------------------------------------------
# A state's scale under a condition that lowers it
# ---------------------------------------------------------------------------

_AB = """begin model
begin parameters
  k1 0.5
  k2 0.2
  A0 1e6
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
  B() 0
end seed species
begin observables
  Molecules Atot A()
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B() k1
  B() -> 0 k2
end reaction rules
end model
"""


def _ab(t, k1, k2, a0):
    t = np.asarray(t, dtype=float)
    return (a0 * np.exp(-k1 * t),
            a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t)))


@pytest.mark.bngsim
@needs_sensitivities
def test_a_knot_under_a_condition_is_scaled_by_what_its_state_reaches_there(tmp_path):
    """``A -> B -> 0`` from ``A = 1e6`` as written, and from ``A = 1`` under a ``condition:``.
    In the low-dose experiment A is ``e^(-k1 t)``: it never exceeds 1, and at the knot (t = 4,
    k1 = 0.8) it is 0.0408. A knot holding twice that is a continuity defect of 0.0408, which
    is 4% of the largest value the state ever takes there and 100% of its value at the knot.

    The backend reads the declared value off the model as written (1e6), the scale is the
    larger of that and what the seeding run reaches, and so the doubled knot reads as a scaled
    defect of 4e-8, inside ``ms_feasibility_tol`` (1e-6): a rung would call it continuous. The
    seventh round fixed exactly this for a species declared at 0 (it took the median of the
    other declarations); a species a condition lowers still has it. The seeding run already
    starts at the state's value under the condition, so the trajectory alone says what the
    state reaches."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB)
    t = np.linspace(0.0, 8.0, 17)
    wild = dict(zip(('Atot', 'Btot'), _ab(t, 0.5, 0.2, 1e6)))
    low = dict(zip(('Atot', 'Btot'), _ab(t, 0.5, 0.2, 1.0)))
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos',
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3',
                 'condition: lowdose, perturbations: A0 = 1',
                 'experiment: wt, data: %s' % _exp_file(Path(tmp_path) / 'wt.exp', t, wild),
                 'experiment: low, condition: lowdose, data: %s'
                 % _exp_file(Path(tmp_path) / 'low.exp', t, low))
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    stage, u = _seed(alg, alg._build_specs(), 2, [0.8, 0.3])
    experiment = next(e for e in stage.experiments if e.key[1].startswith('low'))
    a_at_knot = _ab(4.0, 0.8, 0.3, 1.0)[0]
    assert stage._knot_state(u, experiment, 1)['A()'] == pytest.approx(a_at_knot, rel=1e-6)

    index = list(stage.layout.names).index('%s@1/2::A()' % experiment.key[1])
    doubled = u.copy()
    doubled[index] = np.log10(2.0 * 10.0 ** u[index])
    names = list(stage.constraint_names)
    row = names.index('%s@1/2::A()' % experiment.key[1])
    equality = stage.equality_at(doubled)
    # The knot now holds twice the state (to within its offset, which is itself 1e-12 of the
    # scale in question), and the defect is the state the segment before reaches less that.
    held = float(stage._knot_state(doubled, experiment, 1)['A()'])
    assert held == pytest.approx(2.0 * a_at_knot, rel=1e-3)
    assert equality.residual[row] == pytest.approx(a_at_knot - held, rel=1e-5)
    # Against the largest value A takes in this experiment (1, at t = 0), that defect is 4%.
    assert abs(equality.scaled_residual[row]) == pytest.approx(a_at_knot / 1.0, rel=1e-2), (
        'the low-dose knot holding twice its state reads a scaled defect of %.3g (tolerance '
        '%.0e): its scale is %.3g where the state never exceeds 1'
        % (abs(equality.scaled_residual[row]), alg.schedule.feasibility_tol,
           equality.residual[row] / equality.scaled_residual[row]))
