"""Ninth independent review of the ``fix/ms-batch`` branch (at 3d1dfe9b).

The eighth round's commit fixed each experiment's knot offsets for a whole ladder at its first
rung and made a state's scale the largest value its seeding trajectory reaches. These tests
attack that from the sides the eighth round's own tests do not reach. The finding below was
fixed by giving each rung its own offsets and carrying a knot between rungs as the state it
holds (``MultipleShootingProblem.carried_from``); the tests that read the ladder-wide offsets
now read each rung's.

Every expected number is a closed form evaluated with numpy, or scipy's least squares on that
closed form; none is PyBNF's own output.

Failed at 3d1dfe9b (FINDING, since fixed):

* a rung seeded after the fit has left a start whose trajectory was about twenty decades
  larger cannot hold its own states. The offset is 1e-12 of the *first* rung's scale for the
  whole ladder, and a coordinate ``log10(state + c)`` resolves the state only to about
  ``5e-15 c``. Exponential growth ``X' = k X`` over ten time units, started at the centre of
  ``uniform_var = k 0.1 10`` (``X(10) = 8.5e21``): the four-segment rung takes ``k`` to 0.1,
  where ``X`` is of order 1, and the two-segment rung seeded there holds a knot 4e-6 off the
  trajectory it was read from (from a start at 7.05, it holds 0), so it is not feasible at its
  own seed (a scaled defect of 4e-6, and 0.61, against ``ms_feasibility_tol = 1e-6``) and ends
  "stalled" there
  (``test_a_rung_seeded_after_the_fit_left_a_far_larger_start_holds_its_own_states[5.05]``,
  ``[7.05]``). The commit before (17a80487), whose offsets were each rung's own, converges that
  rung on the optimum. The reported fit is still scipy's on this model, because the
  unsegmented rung solves it alone
  (``test_ms_reports_scipys_optimum_from_a_start_that_grows_twenty_decades_too_far`` passes).

Pass on the branch (controls and siblings):

* the same rung after a start four or thirteen decades larger (``[1.05]``, ``[3.05]``);
* the **SBML sibling** of the zero-ligand control (the eighth round's ladder test is ``.net``
  only), with the fitted rate rising and falling;
* a ladder whose states move eight decades below and eleven above the first rung's scale;
* a knot seeded nine decades below, and fifteen above, the scale its offset was fixed at;
* two starts on one set of experiments nine decades apart: each start's offsets are its own;
* two models sharing their parameters.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.shooting import run_multiple_shooting, seed_stage
from pybnf.shooting.problem import KNOT_OFFSET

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


def _ran(result):
    return [(stage.name, stage.outer.stop_reason) for stage in result.stages]


# ---------------------------------------------------------------------------
# The SBML sibling of the zero-ligand control
# ---------------------------------------------------------------------------

_HILL_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="hill">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="L" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="R" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="Rp" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="P" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="kact" value="2" constant="true"/>
      <parameter id="K" value="0.5" constant="true"/>
      <parameter id="h" value="1.5" constant="true"/>
      <parameter id="kd" value="0.5" constant="true"/>
      <parameter id="kb" value="2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="act" reversible="false" fast="false">
        <listOfReactants><speciesReference species="R" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="Rp" stoichiometry="1" constant="true"/></listOfProducts>
        <listOfModifiers><modifierSpeciesReference species="L"/></listOfModifiers>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><divide/>
            <apply><times/><ci>kact</ci><apply><power/><ci>L</ci><ci>h</ci></apply><ci>R</ci></apply>
            <apply><plus/><apply><power/><ci>K</ci><ci>h</ci></apply><apply><power/><ci>L</ci><ci>h</ci></apply></apply>
          </apply></math></kineticLaw>
      </reaction>
      <reaction id="deact" reversible="false" fast="false">
        <listOfReactants><speciesReference species="Rp" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="R" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>kd</ci><ci>Rp</ci></apply></math></kineticLaw>
      </reaction>
      <reaction id="make" reversible="false" fast="false">
        <listOfProducts><speciesReference species="P" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>kb</ci></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""

_K, _HILL, _KD = 0.5, 1.5, 0.5
_T = np.linspace(0.0, 6.0, 25)


def _rp(t, kact, dose):
    """``Rp(t)`` of ``R -> Rp`` at ``a = kact dose^h / (K^h + dose^h)``, ``Rp -> R`` at kd, with
    ``R + Rp = 1`` from ``Rp(0) = 0``: a relaxation to ``a / (a + kd)`` at rate ``a + kd``.
    Identically 0 at no dose."""
    a = kact * dose ** _HILL / (_K ** _HILL + dose ** _HILL)
    return a / (a + _KD) * (1.0 - np.exp(-(a + _KD) * np.asarray(t, dtype=float)))


@pytest.mark.bngsim_sbml
@needs_sensitivities
@pytest.mark.parametrize('kb_true', [2.0, 18.0])
def test_ms_on_the_sbml_backend_runs_every_rung_beside_a_zero_ligand_control(tmp_path, kb_true):
    """The eighth round's ladder, on the bngsim SBML backend: a receptor activated through
    ``L^1.5`` (not a number for ``L < 0``), dosed by a ``condition:`` and with a no-ligand
    control, beside a product ``P = kb t`` whose fitted rate rises (18) or falls (2) from the
    box centre (10.05), so the control's floored scales move between rungs. Six outer
    iterations a rung, so the segmented rungs stop short and the later ones have work to do.

    The oracle is scipy's least squares on the closed forms over all 100 residuals."""
    xml = Path(tmp_path) / 'hill.xml'
    xml.write_text(_HILL_SBML)
    rng = np.random.default_rng(7)
    dosed = {'Rp': _rp(_T, 2.0, 1.0) + rng.normal(0.0, 0.01, _T.size),
             'P': kb_true * _T + rng.normal(0.0, 0.05, _T.size)}
    ctrl = {'Rp': np.zeros(_T.size), 'P': kb_true * _T + rng.normal(0.0, 0.05, _T.size)}

    def residuals(point):
        kact, kb = point
        return np.concatenate([_rp(_T, kact, 1.0) - dosed['Rp'], kb * _T - dosed['P'],
                               np.zeros(_T.size) - ctrl['Rp'], kb * _T - ctrl['P']])

    oracle = least_squares(residuals, [2.0, kb_true], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert len(oracle.fun) == 100
    conf = _load(tmp_path, 'edition = 2', 'sbml_backend = bngsim', 'model: %s' % xml,
                 'job_type = ms', 'objective = sos',
                 'uniform_var = kact 0.2 10', 'uniform_var = kb 0.1 20',
                 'condition: dose, perturbations: L = 1',
                 'experiment: dosed, condition: dose, data: %s'
                 % _exp_file(Path(tmp_path) / 'dosed.exp', _T, dosed),
                 'experiment: ctrl, data: %s' % _exp_file(Path(tmp_path) / 'ctrl.exp', _T, ctrl),
                 'ms_max_iterations = 6')
    alg = H.build(conf, 'ms')
    H.drive(alg)
    result, = alg.homotopies
    assert [name for name, _stop in _ran(result)] == ['m=4', 'm=2', 'm=1'], (
        'the ladder ended %r after %r' % (result.stop_reason, _ran(result)))
    assert result.stop_reason == 'completed'
    best = H.best_params(alg, ['kact', 'kb'])
    assert [best['kact'], best['kb']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)


# ---------------------------------------------------------------------------
# A -> B -> 0 from a fitted amount: scales that move by many decades
# ---------------------------------------------------------------------------

_AB = """begin model
begin parameters
  k1 0.5
  k2 0.2
  A0 %s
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

_TAB = np.linspace(0.5, 8.0, 16)


def _ab(t, k1, k2, a0):
    """``A(t)`` and ``B(t)`` of ``A -> B`` at k1, ``B -> 0`` at k2, from ``A = a0``, ``B = 0``."""
    t = np.asarray(t, dtype=float)
    return (a0 * np.exp(-k1 * t),
            a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t)))


def _wide_job(tmp_path, a0_true, low, high, *extra):
    """A and B measured to 2% of their true values and scored by chi-square, so the objective
    is the same number whatever ``a0_true`` is; ``A0`` is fitted over a log box. Returns
    ``(configuration, residuals of (k1, k2, log10 A0))``."""
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB % '1')
    rng = np.random.default_rng(3)
    a_true, b_true = _ab(_TAB, 0.5, 0.2, a0_true)
    sd_a, sd_b = 0.02 * a_true, 0.02 * b_true
    a = a_true + rng.normal(0.0, 1.0, _TAB.size) * sd_a
    b = b_true + rng.normal(0.0, 1.0, _TAB.size) * sd_b
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = chi_sq',
                 'uniform_var = k1 0.3 3', 'uniform_var = k2 0.01 0.25',
                 'loguniform_var = A0 %g %g' % (low, high),
                 'experiment: wt, data: %s' % _exp_file(
                     Path(tmp_path) / 'wt.exp', _TAB,
                     {'Atot': a, 'Atot_SD': sd_a, 'Btot': b, 'Btot_SD': sd_b}), *extra)

    def residuals(point):
        k1, k2, log_a0 = point
        model_a, model_b = _ab(_TAB, k1, k2, 10.0 ** log_a0)
        return np.concatenate([(model_a - a) / sd_a, (model_b - b) / sd_b])
    return conf, residuals


def _u(alg, k1, k2, a0):
    """A point in the fit's own sampling space and variable order."""
    values = {'k1': k1, 'k2': k2, 'A0': np.log10(a0)}
    return np.array([values[v.name] for v in alg.variables], dtype=float)


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('a0_true, low, high', [
    (1e-10, 1e-12, 1e8),    # the box centre is 1e-2: every state falls eight decades
    (1e7, 1e-16, 1e8),      # the box centre is 1e-4: every state rises eleven
])
def test_a_ladder_whose_states_move_many_decades_reports_scipys_optimum(tmp_path, a0_true, low,
                                                                        high):
    """The first rung is seeded at the box centre and fixes the knot offsets there, at 1e-12 of
    scales eight decades above (or eleven below) where the fit ends. Every later rung decodes
    its knots with those offsets. The ladder still runs its three rungs and reports scipy's
    optimum on the closed form."""
    H.require_bng2pl()
    conf, residuals = _wide_job(tmp_path, a0_true, low, high)
    oracle = least_squares(residuals, [0.5, 0.2, np.log10(a0_true)], xtol=1e-15, ftol=1e-15,
                           gtol=1e-15)
    alg = H.build(conf, 'ms')
    H.drive(alg)
    result, = alg.homotopies
    assert [name for name, _stop in _ran(result)] == ['m=4', 'm=2', 'm=1'], _ran(result)
    assert result.stop_reason == 'completed'
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)
    best = H.best_params(alg, ['k1', 'k2', 'A0'])
    assert [best['k1'], best['k2'], np.log10(best['A0'])] == pytest.approx(list(oracle.x),
                                                                           rel=1e-4)


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('first, second', [(1e6, 1e-3), (1e-9, 1e6)])
def test_a_knot_seeded_far_from_the_scale_its_offset_was_fixed_at_holds_the_closed_form(
        tmp_path, first, second):
    """The four-segment rung is seeded at ``A0 = first``, with offsets from the scales there; the
    two-segment rung is then seeded at ``A0 = second``, nine decades below (or fifteen above). Its knot
    (t = 4) must hold ``A(4)`` and ``B(4)`` of the closed form at the second point, its
    segments must join up, and its own score there must be the closed form's chi-square."""
    H.require_bng2pl()
    conf, residuals = _wide_job(tmp_path, second, 1e-16, 1e8)
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    k1, k2 = 0.7, 0.15

    first_stage = seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u,
                             _u(alg, k1, k2, first))
    # A is largest at the start of the run and B at t = 2.5 of the seeding grid (its peak is at
    # ln(k1/k2) / (k1 - k2) = 2.8): the offsets are 1e-12 of those, at the first point.
    grid = specs[0].grid(4).seed_times()
    assert grid[0] == 0.0
    peaks = [np.max(series) for series in _ab(grid, k1, k2, first)]
    assert first_stage._offsets[specs[0].key] == pytest.approx(KNOT_OFFSET * np.array(peaks),
                                                               rel=1e-6)

    reported = _u(alg, k1, k2, second)
    stage = seed_stage(specs, 2, alg.objective, alg.variables, alg._pset_from_u, reported)
    # Each rung's offsets are its own, from the scales at the point it is seeded at.
    grid2 = specs[0].grid(2).seed_times()
    peaks2 = [np.max(series) for series in _ab(grid2, k1, k2, second)]
    assert stage._offsets[specs[0].key] == pytest.approx(KNOT_OFFSET * np.array(peaks2),
                                                         rel=1e-6)
    u = stage.layout.initial_point(reported)
    experiment, = stage.experiments
    assert experiment.grid.knot_times == (4.0,)
    held = stage._knot_state(u, experiment, 1)
    a_knot, b_knot = _ab(4.0, k1, k2, second)
    assert held['A()'] == pytest.approx(a_knot, rel=1e-6)
    assert held['B()'] == pytest.approx(b_knot, rel=1e-6)
    assert stage.equality_at(u).defect_norm < 1e-6
    closed_form = 0.5 * np.sum(residuals([k1, k2, np.log10(second)]) ** 2)
    assert stage.objective_at(u).value == pytest.approx(closed_form, rel=1e-5)
    assert stage.certify(reported).objective == pytest.approx(closed_form, rel=1e-5)


@pytest.mark.bngsim
@needs_sensitivities
def test_each_start_fixes_its_own_knot_offsets_and_reaches_scipys_optimum(tmp_path):
    """Two starts on one set of experiments, nine decades apart in ``A0``, driven as the fit
    type drives them. The first rung's offsets at each are 1e-12 of the scales at *that*
    start (A's is ``A0`` itself, B's the largest value of the closed form on the seeding
    grid), not the start before's, and each start reports scipy's optimum."""
    H.require_bng2pl()
    conf, residuals = _wide_job(tmp_path, 1.0, 1e-16, 1e8)
    oracle = least_squares(residuals, [0.5, 0.2, 0.0], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    grid = specs[0].grid(4).seed_times()
    for a0_start in (1e5, 1e-4):
        result = run_multiple_shooting(
            specs, alg.objective, alg.variables, alg._pset_from_u, _u(alg, 0.7, 0.15, a0_start),
            schedule=alg.schedule, max_outer=30)
        peaks = [np.max(series) for series in _ab(grid, 0.7, 0.15, a0_start)]
        first = seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u,
                           _u(alg, 0.7, 0.15, a0_start))
        assert first._offsets[specs[0].key] == pytest.approx(KNOT_OFFSET * np.array(peaks),
                                                             rel=1e-6)
        assert [name for name, _stop in _ran(result)] == ['m=4', 'm=2', 'm=1'], _ran(result)
        assert result.best_score == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)


# ---------------------------------------------------------------------------
# Two models sharing their parameters
# ---------------------------------------------------------------------------

@pytest.mark.bngsim
@needs_sensitivities
def test_ms_fits_two_models_that_share_their_parameters_to_scipys_optimum(tmp_path):
    """Two model files with the same reactions and different starting amounts (1 and 3), one
    measured in A on one time grid and the other in B on another, both fitted in ``k1`` and
    ``k2``. One ladder over both models' experiments reports scipy's optimum on the closed
    forms."""
    H.require_bng2pl()
    (Path(tmp_path) / 'ma.bngl').write_text(_AB % '1')
    (Path(tmp_path) / 'mb.bngl').write_text(_AB % '3')
    rng = np.random.default_rng(11)
    t_a, t_b = np.linspace(0.0, 8.0, 17), np.linspace(0.0, 10.0, 11)
    y_a = _ab(t_a, 0.5, 0.2, 1.0)[0] + rng.normal(0.0, 0.01, t_a.size)
    y_b = _ab(t_b, 0.5, 0.2, 3.0)[1] + rng.normal(0.0, 0.02, t_b.size)

    def residuals(point):
        return np.concatenate([_ab(t_a, point[0], point[1], 1.0)[0] - y_a,
                               _ab(t_b, point[0], point[1], 3.0)[1] - y_b])

    oracle = least_squares(residuals, [0.5, 0.2], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model: %s' % (Path(tmp_path) / 'ma.bngl'),
                 'model: %s' % (Path(tmp_path) / 'mb.bngl'), 'job_type = ms', 'objective = sos',
                 'uniform_var = k1 0.3 3', 'uniform_var = k2 0.01 0.25',
                 'experiment: ea, model: ma.bngl, data: %s'
                 % _exp_file(Path(tmp_path) / 'ea.exp', t_a, {'Atot': y_a}),
                 'experiment: eb, model: mb.bngl, data: %s'
                 % _exp_file(Path(tmp_path) / 'eb.exp', t_b, {'Btot': y_b}))
    alg = H.build(conf, 'ms')
    H.drive(alg)
    result, = alg.homotopies
    assert [name for name, _stop in _ran(result)] == ['m=4', 'm=2', 'm=1'], _ran(result)
    best = H.best_params(alg, ['k1', 'k2'])
    assert [best['k1'], best['k2']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)


# ---------------------------------------------------------------------------
# Exponential growth, started far above the data (FINDING)
# ---------------------------------------------------------------------------

_GROWTH = """begin model
begin parameters
  k  0.5
  kp 0.3
end parameters
begin molecule types
  X()
  P()
end molecule types
begin seed species
  X() 1
  P() 0
end seed species
begin observables
  Molecules Xtot X()
  Molecules Ptot P()
end observables
begin reaction rules
  X() -> X() + X() k
  X() -> X() + P() kp
end reaction rules
end model
"""

_TG = np.linspace(0.5, 10.0, 20)


def _growth(t, k, kp):
    """``X' = k X`` from 1 and ``P' = kp X`` from 0: ``e^(k t)`` and ``kp (e^(k t) - 1) / k``."""
    t = np.asarray(t, dtype=float)
    return np.exp(k * t), kp / k * (np.exp(k * t) - 1.0)


def _growth_job(tmp_path, k_high):
    """X and P measured to 2% at ``k = 0.5``, ``kp = 0.3`` and scored by chi-square; ``k`` is
    fitted over ``[0.1, k_high]``, so the single default start is the box centre."""
    model = Path(tmp_path) / 'growth.bngl'
    model.write_text(_GROWTH)
    rng = np.random.default_rng(5)
    x_true, p_true = _growth(_TG, 0.5, 0.3)
    sd_x, sd_p = 0.02 * x_true, 0.02 * p_true
    x = x_true + rng.normal(0.0, 1.0, _TG.size) * sd_x
    p = p_true + rng.normal(0.0, 1.0, _TG.size) * sd_p
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = chi_sq',
                 'uniform_var = k 0.1 %g' % k_high, 'uniform_var = kp 0.05 2',
                 'experiment: g, data: %s' % _exp_file(
                     Path(tmp_path) / 'g.exp', _TG,
                     {'Xtot': x, 'Xtot_SD': sd_x, 'Ptot': p, 'Ptot_SD': sd_p}))

    def residuals(point):
        model_x, model_p = _growth(_TG, point[0], point[1])
        return np.concatenate([(model_x - x) / sd_x, (model_p - p) / sd_p])
    return conf, residuals


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('k_start', [1.05, 3.05, 5.05, 7.05])
def test_a_rung_seeded_after_the_fit_left_a_far_larger_start_holds_its_own_states(tmp_path,
                                                                                  k_start):
    """The four-segment rung is seeded at ``k = k_start`` (the centre of a box whose top is
    ``2 k_start - 0.1``), where ``X(10) = e^(10 k)`` is 3.6e4, 1.8e13, 8.5e21 or 4.1e30. A whole
    run then takes ``k`` and ``kp`` to the bottom of their boxes on that rung (0.1 and 0.05),
    where ``X`` never exceeds ``e`` -- and seeds the two-segment rung there.

    A rung is seeded by reading the trajectory at its knot, so at its own seed its knot holds
    the trajectory's state, its segments join up, and its score is the unsegmented one: here
    ``X(5) = e^0.5`` and ``P(5) = (e^0.5 - 1) / 2``, a defect of nothing, and the closed form's
    chi-square. That holds after the first two starts. After the third the knot is 4e-6 off
    (P's 1e-5) and the rung's scaled defect at its own seed is 4e-6, above
    ``ms_feasibility_tol``; after the fourth the knot holds 0, the defect is 0.61 and the
    rung's score at its seed is 6% off. The offset the knot is decoded with is 1e-12 of the
    scale at the *first* rung (8.5e9 and 4.1e18), and one step of a double near ``log10`` of
    that moves the state by about 3e-5 and 3e4."""
    H.require_bng2pl()
    conf, residuals = _growth_job(tmp_path, 2.0 * k_start - 0.1)
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    names = [v.name for v in alg.variables]

    def point(k, kp):
        return np.array([{'k': k, 'kp': kp}[name] for name in names], dtype=float)

    seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u, point(k_start, 1.025))
    reported = point(0.1, 0.05)
    stage = seed_stage(specs, 2, alg.objective, alg.variables, alg._pset_from_u, reported)
    u = stage.layout.initial_point(reported)
    experiment, = stage.experiments
    assert experiment.grid.knot_times == (5.0,)
    x_knot, p_knot = _growth(5.0, 0.1, 0.05)
    held = stage._knot_state(u, experiment, 1)
    assert held['X()'] == pytest.approx(x_knot, rel=1e-6), (
        'the knot was seeded from X(5) = %.9g and holds %.9g, decoded with an offset of %.3g'
        % (x_knot, held['X()'],
           stage._offsets[experiment.key][list(experiment.state_names).index('X()')]))
    assert held['P()'] == pytest.approx(p_knot, rel=1e-6)
    assert stage.equality_at(u).defect_norm < alg.schedule.feasibility_tol
    closed_form = 0.5 * np.sum(residuals([0.1, 0.05]) ** 2)
    assert stage.objective_at(u).value == pytest.approx(closed_form, rel=1e-5)


@pytest.mark.bngsim
@needs_sensitivities
def test_ms_reports_scipys_optimum_from_a_start_that_grows_twenty_decades_too_far(tmp_path):
    """The whole ladder from the centre of ``uniform_var = k 0.1 10``. The two-segment rung is
    the one the test above shows cannot hold its states; the unsegmented rung after it starts
    from the bottom of the box and solves the fit alone, so the reported fit is scipy's."""
    H.require_bng2pl()
    conf, residuals = _growth_job(tmp_path, 10.0)
    oracle = least_squares(residuals, [0.5, 0.3], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    alg = H.build(conf, 'ms')
    H.drive(alg)
    result, = alg.homotopies
    assert [name for name, _stop in _ran(result)] == ['m=4', 'm=2', 'm=1'], _ran(result)
    best = H.best_params(alg, ['k', 'kp'])
    assert [best['k'], best['kp']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)
