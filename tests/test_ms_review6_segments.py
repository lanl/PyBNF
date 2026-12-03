"""Sixth independent review of the ``fix/ms-batch`` branch (at 83b8e880).

The fifth round's commit rewrote the floor check of ``seed_stage`` to compare each state's two
trajectories (``_require_floor_is_inert``) and widened the gradient path's load-time refusal to
"every action that writes a scored output" (``_unsupported_scored_output``). The tests here ask
what those two still get wrong. Every expected number is a closed form evaluated with numpy,
scipy's ``solve_ivp`` on ODEs written out by hand, scipy's least squares on those, or a central
difference of them; none is PyBNF's own output.

Pass on the branch (coverage the branch did not have):

* the gradient backend's own answer for a scored ``parameter_scan`` with ``reset_conc=>0`` that
  starts from a carried state (a pre-equilibration ``simulate`` before it): its values and its
  gradient match scipy on the hand-written ODEs, chained from dose to dose;
* an SBML parameter set by an ``initialAssignment`` that reads a species keeps its t = 0 value
  in a segment restarted at a knot, so the rungs score the closed form;
* ``noise_profiling = 1`` under ``job_type = ms``: a seeded rung scores numpy's concentrated
  likelihood.

Fail on the branch, and are findings of the review:

* ``_unsupported_scored_output`` refuses, as the fit is built, the scored carried-state scan
  with ``reset_conc=>0`` that the backend differentiates correctly (the first bullet above), so
  a gradient fit that ran on main no longer runs;
* the floor check compares *states* at the floor and six decades lower, so a floor whose effect
  does not depend on its size passes: a scored ratio of two floored states (a phosphorylated
  fraction in a knockout) reads order one where the series is 0, and the kept rung converges,
  with a continuity defect of 1e-8, on a different model;
* the same comparison is made only at the output times, so an unstable zero that regrows to
  its plateau between two samples from either floor is called inert;
* the allowance is ``max(1e-6, 100 rtol)`` of a state's scale, and on a long oscillation the
  two passes differ by the integrator's own global error, which is larger: a zero-dose species
  whose floor moves the trajectory by 1e-12 of its scale (scipy) skips the rung as one "the
  model amplifies".
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.algorithms.optimizers import gradient_base
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.pset import PSet
from pybnf.shooting import problem as shooting_problem
from pybnf.shooting import seed_stage
from pybnf.transcription import StageSkipped

from . import recovery_harness as H

needs_sensitivities = pytest.mark.skipif(
    not BNGSIM_HAS_OUTPUT_SENS,
    reason='needs a bngsim build with the output_sensitivities feature')


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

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


def _exp_file(path, points, columns, indvar='time'):
    names = list(columns)
    Path(path).write_text('#\t%s\t%s\n' % (indvar, '\t'.join(names)) + ''.join(
        '%.15g\t%s\n' % (t, '\t'.join('%.15g' % columns[name][i] for name in names))
        for i, t in enumerate(points)))
    return str(path)


def _ms_specs(conf):
    """The fit type's own experiments for this configuration: its gates, backends and routing."""
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    return alg, alg._build_specs()


def _seed(alg, specs, n_segments, reported):
    reported = np.asarray(reported, dtype=float)
    stage = seed_stage(specs, n_segments, alg.objective, alg.variables, alg._pset_from_u,
                       reported)
    return stage, stage.layout.initial_point(reported)


# ---------------------------------------------------------------------------
# A scored scan that keeps a carried state from dose to dose: the backend is right (passes),
# and the branch refuses it (FINDING)
# ---------------------------------------------------------------------------

_SCAN = """begin model
begin parameters
  k1  0.5
  k2  0.2
  A0  1
  kin 0.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()  A0
end seed species
begin observables
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B()  k1
  B() -> 0    k2
  0 -> A()    kin
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>2,n_steps=>4,suffix=>"pre"})
  parameter_scan({method=>"ode",parameter=>"kin",par_min=>1,par_max=>4,n_scan_pts=>4,\\
t_end=>3,n_steps=>1,reset_conc=>0,suffix=>"dr"})
end actions
"""

_DOSES = np.array([1.0, 2.0, 3.0, 4.0])


def _scan_by_hand(k1, k2):
    """``B`` at the end of each dose, from ``A' = -k1 A + kin``, ``B' = k1 A - k2 B`` written
    out: 2 time units at ``kin = 0`` from ``A = 1, B = 0``, then 3 at each dose in turn, the
    state kept from one dose to the next, which is what ``reset_conc=>0`` means in BNG2.pl."""
    def rhs(_t, y, kin):
        return [-k1 * y[0] + kin, k1 * y[0] - k2 * y[1]]
    state = solve_ivp(rhs, (0.0, 2.0), [1.0, 0.0], args=(0.0,), rtol=1e-12, atol=1e-14).y[:, -1]
    out = []
    for kin in _DOSES:
        state = solve_ivp(rhs, (0.0, 3.0), state, args=(kin,), rtol=1e-12, atol=1e-14).y[:, -1]
        out.append(state[1])
    return np.array(out)


def _scan_conf(tmp_path, *extra):
    model = Path(tmp_path) / 'scan.bngl'
    model.write_text(_SCAN)
    measured = _scan_by_hand(0.5, 0.2) * (1.0 + np.random.default_rng(4).normal(0.0, 0.01, 4))
    exp = _exp_file(Path(tmp_path) / 'dr.exp', _DOSES, {'Btot': measured}, indvar='kin')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model = %s : %s' % (model, exp),
                 'objective = sos', 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3', *extra)
    return conf, measured


@pytest.mark.bngsim
@needs_sensitivities
def test_the_backend_differentiates_a_scored_scan_that_keeps_a_carried_state(tmp_path,
                                                                             monkeypatch):
    """What the bngsim ``.net`` backend does with the job the next test's refusal names, with
    that refusal switched off: a pre-equilibration ``simulate`` and then a scored
    ``parameter_scan`` with ``reset_conc=>0``. Because the scan starts from a carried state it
    is run by ``_scan_carried_state`` (bngsim's native scan, #532), not by
    ``_scan_continuation``, the one that refuses a scored continuation.

    Its values match scipy on the hand-written ODEs, with the state kept from dose to dose, and
    the gradient the fit assembles matches a central difference of scipy's objective. So the
    backend's answer for this job is right, and a gradient fit of it is a valid job."""
    H.require_bng2pl()
    from pybnf.algorithms.core import Result
    monkeypatch.setattr(gradient_base, '_unsupported_scored_output',
                        lambda model, exp_data, constraints=None: None)
    conf, measured = _scan_conf(tmp_path, 'job_type = gntr')
    alg = H.build(conf, 'gntr')
    alg._setup_gradient_path()

    theta = np.array([0.8, 0.3])
    pset = PSet([v.set_value(value) for v, value in zip(alg.variables, theta)])
    folder = Path(tmp_path) / 'at'
    folder.mkdir()
    sims = alg.model_list[0].copy_with_param_set(pset).execute(str(folder), 'p', 60)
    out = sims['dr']
    np.testing.assert_allclose(np.asarray(out.data, dtype=float)[:, out.cols['Btot']],
                               _scan_by_hand(*theta), rtol=1e-6)

    def sos(k1, k2):
        return 0.5 * np.sum((_scan_by_hand(k1, k2) - measured) ** 2)

    h = 1e-5
    by_hand = [(sos(theta[0] + h, theta[1]) - sos(theta[0] - h, theta[1])) / (2 * h),
               (sos(theta[0], theta[1] + h) - sos(theta[0], theta[1] - h)) / (2 * h)]
    gradient = alg.gradient_at(Result(pset, {alg.model_list[0].name: sims}, 'g')).gradient
    np.testing.assert_allclose(gradient, by_hand, rtol=1e-4)


@pytest.mark.bngsim
@needs_sensitivities
def test_a_gradient_fit_of_a_scored_scan_that_keeps_a_carried_state_is_not_refused(
        tmp_path, monkeypatch):
    """FINDING. The same job, as the branch builds it. ``check_models`` now refuses "a
    continuation parameter_scan (reset_conc=>0) or bifurcate" whenever one writes a scored
    output, to bring the backend's own refusal forward. The backend refuses that only on the
    path a scan from the *seed* takes (``_scan_continuation``); a scan from a carried state goes
    to ``_scan_carried_state`` first, which differentiates it (the test above). So the gate
    refuses a job main runs, on every gradient fit type and as a ``refine_method``.

    The fit should run and land on scipy's least-squares optimum of the hand-written ODEs."""
    H.require_bng2pl()
    H.install(monkeypatch)
    conf, measured = _scan_conf(tmp_path, 'job_type = gntr', 'start_point = k1 0.8',
                                'start_point = k2 0.3', 'max_iterations = 60')
    oracle = least_squares(lambda p: _scan_by_hand(*p) - measured, [0.8, 0.3],
                           bounds=([0.05, 0.05], [3.0, 3.0]), xtol=1e-14, ftol=1e-14, gtol=1e-14)
    optimum = 0.5 * np.sum(oracle.fun ** 2)
    try:
        alg = H.build(conf, 'gntr')
    except PybnfError as exc:
        pytest.fail('a scored scan the backend differentiates correctly was refused: %s'
                    % exc.message)
    H.drive(alg)
    assert alg.trajectory.best_score() == pytest.approx(optimum, rel=1e-4, abs=1e-10)


# ---------------------------------------------------------------------------
# FINDING: a floor whose effect does not depend on its size is called inert
# ---------------------------------------------------------------------------

_SWITCH = """begin model
begin parameters
  kp  0.4
  kd  0.2
  S0  1
end parameters
begin molecule types
  S(y~0~P)
end molecule types
begin seed species
  S(y~0)  S0
end seed species
begin observables
  Molecules Stot S(y~0)
  Molecules pStot S(y~P)
end observables
begin reaction rules
  S(y~0) <-> S(y~P)  kp, kd
end reaction rules
end model
"""


def _fraction(t, kp, kd, s0):
    """The phosphorylated fraction of ``S <-> pS`` from all-unphosphorylated: exactly 0 when
    there is no ``S`` at all."""
    t = np.asarray(t, dtype=float)
    if s0 == 0.0:
        return np.zeros_like(t)
    return kp / (kp + kd) * (1.0 - np.exp(-(kp + kd) * t))


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('n_segments', [4, 2])
def test_a_floor_that_a_scored_ratio_amplifies_is_not_kept(tmp_path, n_segments):
    """``S <-> pS``, read out as the phosphorylated fraction ``pS / (S + pS + 1e-20)``, in the
    wild type and in a knockout (``S0 = 0``) whose fraction is 0 for ever. The data are the
    closed form at ``kp = 0.4, kd = 0.2`` and the rung is seeded there, so the series scores 0.

    At a knot the knockout's ``S = pS = 0`` is written as 1e-12 each, and the fraction of the
    restarted segment is 0.5 at the knot and relaxes to ``kp / (kp + kd)``: order one, and the
    same whether the floor is 1e-12 or 1e-18, because a ratio does not know the size of what
    it divides. ``_require_floor_is_inert`` compares the two passes' *states*, which differ by
    1e-12, so the rung is kept: it scores 1.6 where the series scores 0, with a scaled
    continuity defect of 1e-8, and a whole fit started at the answer "converges" its segmented
    rungs at certified scores 160 and 300 times the optimum before the last rung undoes them.
    The third round's check (the seeded segments must score what the certificate scores)
    caught this shape; the trajectory comparison does not."""
    pytest.importorskip('petab', reason='an expression observable formula needs the optional '
                                        'pybnf[petab] extra')
    H.require_bng2pl()
    model = Path(tmp_path) / 'switch.bngl'
    model.write_text(_SWITCH)
    times = np.linspace(0.0, 12.0, 13)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = kp 0.05 3',
                 'uniform_var = kd 0.05 3',
                 'observable: frac, formula: pStot/(Stot + pStot + 1e-20)',
                 'condition: ko, perturbations: S0 = 0',
                 'experiment: wt, data: %s' % _exp_file(
                     tmp_path / 'wt.exp', times, {'frac': _fraction(times, 0.4, 0.2, 1.0)}),
                 'experiment: ko, condition: ko, data: %s' % _exp_file(
                     tmp_path / 'ko.exp', times, {'frac': _fraction(times, 0.4, 0.2, 0.0)}))
    alg, specs = _ms_specs(conf)
    try:
        stage, u = _seed(alg, specs, n_segments, [0.4, 0.2])
    except StageSkipped:
        return                                            # one right answer: the rung is skipped
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.objective == pytest.approx(0.0, abs=1e-10)        # the closed form: 0
    segmented = stage.objective_at(u).value
    assert segmented == pytest.approx(0.0, abs=1e-6), (
        'the rung was kept, and its segments score %.6g where the series scores 0 (certificate '
        '%.3g), at a scaled continuity defect of %.3g'
        % (segmented, certificate.objective, stage.equality_at(u).defect_norm))


_SIS = """begin model
begin parameters
  k    60
  d    5
  X0   1e-6
end parameters
begin molecule types
  X()
  F()
end molecule types
begin seed species
  X()  X0
  F()  1
end seed species
begin observables
  Molecules Xtot X()
end observables
begin reaction rules
  X() + F() -> X() + X()  k
  X() -> F()  d
end reaction rules
end model
"""


def _sis(t, k, x0, d=5.0):
    """``X(t)`` of ``X + F -> 2 X`` at ``k``, ``X -> F`` at ``d``, from ``X = x0``, ``F = 1``:
    ``X' = (k T - d) X - k X^2`` with ``T = 1 + x0``, a logistic. Exactly 0 from ``x0 = 0``."""
    t = np.asarray(t, dtype=float)
    if x0 == 0.0:
        return np.zeros_like(t)
    rate = k * (1.0 + x0) - d
    plateau = rate / k
    return plateau / (1.0 + (plateau / x0 - 1.0) * np.exp(-rate * t))


@pytest.mark.bngsim
@needs_sensitivities
def test_a_floor_that_regrows_between_two_samples_is_not_kept(tmp_path):
    """The third review's unseeded autocatalyst with a turnover (``X -> F``), so the zero state
    is unstable and the plateau is ``1 - d/k``: a seeded experiment and its no-seed control,
    sampled every 2 time units. At ``k = 45`` the floor grows at 40 per time unit, so from the
    knot at t = 6 both 1e-12 and 1e-18 are on the plateau before the next sample at t = 8
    (``1e-18 e^80 >> 1``). The two passes agree at every output time, the check calls the floor
    inert, and the control's last three samples read 0.889 where the series is 0.

    At ``k = 25`` the two passes still differ at a sample and the rung is skipped (asserted
    first, as the control)."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'sis.bngl'
    model.write_text(_SIS)
    times = np.arange(0.0, 13.0, 2.0)
    rng = np.random.default_rng(3)
    dosed = _sis(times, 60.0, 1e-6) + rng.normal(0.0, 0.01, times.size)
    ctrl = rng.normal(0.0, 0.01, times.size)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = k 20 150',
                 'condition: nodose, perturbations: X0 = 0',
                 'experiment: dosed, data: %s' % _exp_file(tmp_path / 'dosed.exp', times,
                                                           {'Xtot': dosed}),
                 'experiment: ctrl, condition: nodose, data: %s'
                 % _exp_file(tmp_path / 'ctrl.exp', times, {'Xtot': ctrl}))
    alg, specs = _ms_specs(conf)

    def series_score(k):
        return 0.5 * (np.sum((_sis(times, k, 1e-6) - dosed) ** 2) + np.sum(ctrl ** 2))

    # The control was that at k = 25 the rung is skipped. Since the knots hold an exact 0
    # (KNOT_OFFSET) there is no floor to regrow, so the control is now that the rung at
    # k = 25 is seeded and scores the series.
    stage25, u25 = _seed(alg, specs, 2, [25.0])
    assert stage25.objective_at(u25).value == pytest.approx(series_score(25.0), rel=1e-3)

    floor = shooting_problem.STATE_FLOOR
    lowered = floor * 1e-6                                # the probe the check used to make
    regrown = [_sis(2.0, 45.0, start) for start in (floor, lowered)]      # knot at 6, sample at 8
    assert regrown[0] == pytest.approx(1.0 - 5.0 / 45.0, rel=1e-9)        # the whole plateau,
    assert regrown[1] == pytest.approx(regrown[0], rel=1e-9)              # from either floor

    try:
        stage, u = _seed(alg, specs, 2, [45.0])
    except StageSkipped:
        return
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.objective == pytest.approx(series_score(45.0), rel=1e-5)
    segmented = stage.objective_at(u).value
    assert segmented == pytest.approx(series_score(45.0), rel=1e-3), (
        'the rung was kept, and its segments score %.6g where the series scores %.6g: the '
        'control regrows X from the floor to %.4g between the knot and the next sample'
        % (segmented, series_score(45.0), regrown[0]))


# ---------------------------------------------------------------------------
# FINDING: on a long oscillation the integrator's own error is read as an amplified floor
# ---------------------------------------------------------------------------

_LV = """begin model
begin parameters
  a    1.0
  b    0.02
  c    1.0
  kon  0.01
  koff 0.1
end parameters
begin molecule types
  X()
  Y()
  I()
  YI()
end molecule types
begin seed species
  X()  40
  Y()  20
  I()  0
  YI() 0
end seed species
begin observables
  Molecules Xtot X()
  Molecules Ytot Y()
end observables
begin reaction rules
  X() -> X() + X()  a
  X() + Y() -> Y() + Y()  b
  Y() -> 0  c
  Y() + I() <-> YI()  kon, koff
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>200,n_steps=>100,suffix=>"tc"})
end actions
"""


def _lv(_t, y, a, c, b=0.02, kon=0.01, koff=0.1):
    """Lotka-Volterra with an inhibitor ``I`` that binds the predator, written out."""
    x, pred, inhibitor, bound = y
    binding = kon * pred * inhibitor - koff * bound
    return [a * x - b * x * pred, b * x * pred - c * pred - binding, -binding, binding]


@pytest.mark.bngsim
@needs_sensitivities
def test_an_inert_floor_is_not_called_amplified_on_a_long_oscillation(tmp_path):
    """Lotka-Volterra over 200 time units (tens of cycles) at bngsim's default tolerances, with
    an inhibitor of the predator that this experiment does not dose: ``I = YI = 0`` for ever,
    so both are floored at the knot at t = 100. Lotka-Volterra is neutrally stable, so the
    floor cannot be amplified: by scipy at ``rtol = 1e-13`` on the hand-written ODEs, restarting
    at the knot with the two at 1e-12 and at 1e-18 moves ``X`` by less than 1e-9 on a
    trajectory that reaches 150.

    ``_require_floor_is_inert`` allows ``max(1e-6, 100 rtol)`` of a state's scale, 1.5e-4 here.
    Its two passes differ by 2.8e-4, which is not the floor: moving a floored state moves
    bngsim's step control, and over a segment that long two step sequences drift apart by the integrator's
    own global error (at ``atol = rtol = 1e-10`` the same rung is kept). The rung is skipped
    with a message saying the model amplifies the floor. Seeded from ten points of the box, 5
    of 20 rungs are skipped over [0, 200] and 12 of 20 over [0, 400]: on a long oscillatory
    record, the case the method is for, a zero-dose species turns ms into gntr."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'lv.bngl'
    model.write_text(_LV)
    times = np.linspace(0.0, 200.0, 101)
    truth = solve_ivp(_lv, (0.0, 200.0), [40.0, 20.0, 0.0, 0.0], t_eval=times, args=(1.0, 1.0),
                      rtol=1e-12, atol=1e-12, method='LSODA')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', times,
                                                       {'Xtot': truth.y[0], 'Ytot': truth.y[1]})),
                 'job_type = ms', 'objective = sos', 'uniform_var = a 0.5 2',
                 'uniform_var = c 0.5 2')
    alg, specs = _ms_specs(conf)
    theta = (1.25, 1.25)                                   # the centre of the box

    # The oracle: the floor's own effect on the segment after the knot, by scipy.
    knot = solve_ivp(_lv, (0.0, 100.0), [40.0, 20.0, 0.0, 0.0], args=theta, rtol=1e-13,
                     atol=1e-15, method='DOP853').y[:, -1]
    sample = np.linspace(100.0, 200.0, 51)
    paths = []
    for floor in (shooting_problem.STATE_FLOOR,
                  shooting_problem.STATE_FLOOR * 1e-6):     # the old check's probe
        start = knot.copy()
        start[2:] = floor
        paths.append(solve_ivp(_lv, (100.0, 200.0), start, t_eval=sample, args=theta,
                               rtol=1e-13, atol=1e-25, method='DOP853').y)
    moved = float(np.max(np.abs(paths[0][:2] - paths[1][:2])))
    reached = float(np.max(paths[0][:2]))
    assert reached > 100.0 and moved < 1e-8               # 1e-10 of the scale: not amplified

    try:
        _seed(alg, specs, 2, theta)
    except StageSkipped as skip:
        pytest.fail('a floor that moves the trajectory by %.3g of %.4g (scipy) was called '
                    'amplified: %s' % (moved, reached, skip.reason))


# ---------------------------------------------------------------------------
# An SBML parameter set by an initial assignment that reads a species (passes)
# ---------------------------------------------------------------------------

_SBML_IA = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="ia">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="2" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" initialConcentration="0.5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.3" constant="true"/>
      <parameter id="kp" value="1.0" constant="true"/>
      <parameter id="Ainit" value="1" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="Ainit"><math xmlns="http://www.w3.org/1998/Math/MathML"><ci>A</ci></math></initialAssignment>
    </listOfInitialAssignments>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw>
      </reaction>
      <reaction id="r2" reversible="false" fast="false">
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <listOfModifiers><modifierSpeciesReference species="A"/></listOfModifiers>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><divide/><apply><times/><ci>kp</ci><ci>A</ci></apply><ci>Ainit</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _ia_closed_form(t, k, kp):
    """``A' = -k A``, ``B' = kp A / A(0)`` from ``A = 2``, ``B = 0.5``."""
    t = np.asarray(t, dtype=float)
    return 2.0 * np.exp(-k * t), 0.5 + kp / k * (1.0 - np.exp(-k * t))


@pytest.mark.bngsim_sbml
@needs_sensitivities
@pytest.mark.parametrize('theta', [(0.3, 1.0), (0.6, 2.0)])
@pytest.mark.parametrize('n_segments', [4, 2])
def test_a_parameter_set_from_a_species_at_t0_keeps_its_value_at_a_knot(tmp_path, theta,
                                                                        n_segments):
    """A knot carries the species alone, and the first round's rate-rule finding was a state
    outside them. This is the neighbouring shape that is *not* a state: a constant parameter
    whose ``initialAssignment`` reads a species (``Ainit = A`` at t = 0, a baseline to normalise
    by), used in a rate law. A segment restarted at a knot writes the knot's ``A`` as the
    engine's start; were ``Ainit`` re-derived from it, ``B`` would grow at ``kp`` again from
    every knot. It is not: the seeded segments score the closed form, as the certificate does."""
    xml = Path(tmp_path) / 'ia.xml'
    xml.write_text(_SBML_IA)
    times = np.linspace(0.0, 12.0, 25)
    a_data, b_data = _ia_closed_form(times, 0.3, 1.0)
    conf = _load(tmp_path, 'edition = 2', 'model: %s' % xml, 'sbml_backend = bngsim',
                 'job_type = ms', 'objective = sos', 'uniform_var = k 0.05 3',
                 'uniform_var = kp 0.05 5',
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        {'A': a_data, 'B': b_data}))
    alg, specs = _ms_specs(conf)
    a, b = _ia_closed_form(times, *theta)
    closed_form = 0.5 * (np.sum((a - a_data) ** 2) + np.sum((b - b_data) ** 2))
    stage, u = _seed(alg, specs, n_segments, list(theta))
    assert stage.certify(stage.layout.reported_of(u)).objective == pytest.approx(
        closed_form, rel=1e-6, abs=1e-12)
    assert stage.objective_at(u).value == pytest.approx(closed_form, rel=1e-6, abs=1e-12)
    assert stage.equality_at(u).defect_norm < 1e-6


# ---------------------------------------------------------------------------
# noise_profiling under ms, against numpy (passes)
# ---------------------------------------------------------------------------

_AB = """begin model
begin parameters
  k1  0.5
  k2  0.2
  A0  1
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()  A0
end seed species
begin observables
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B()  k1
  B() -> 0    k2
end reaction rules
end model
"""


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('n_segments', [4, 2])
def test_a_rung_under_noise_profiling_scores_numpys_concentrated_likelihood(tmp_path,
                                                                            n_segments):
    """``noise_profiling = 1`` replaces the estimated sigma by its maximum-likelihood value over
    the pooled residuals at every evaluation. The fit type's docstring says cutting a series
    into segments pools the same residuals; no earlier round ran it. With the sigma profiled
    out, a Gaussian negative log-likelihood is ``n/2 (ln(mean r^2) + 1)`` up to the
    ``n/2 ln(2 pi)`` PyBNF drops, from the closed form of ``B``; the seeded rung scores that,
    as the certificate does."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB)
    times = np.linspace(0.0, 12.0, 25)

    def b_of_t(k1, k2):
        return k1 / (k2 - k1) * (np.exp(-k1 * times) - np.exp(-k2 * times))

    measured = b_of_t(0.5, 0.2) + np.random.default_rng(1).normal(0.0, 0.02, times.size)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3',
                 'noise_model = normal, sigma = fit sig', 'loguniform_var = sig 1e-3 10',
                 'noise_profiling = 1',
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        {'Btot': measured}))
    alg, specs = _ms_specs(conf)
    assert [v.name for v in alg.variables] == ['k1', 'k2']

    def concentrated(k1, k2):
        residual = b_of_t(k1, k2) - measured
        return 0.5 * times.size * (np.log(np.mean(residual ** 2)) + 1.0)

    theta = (0.8, 0.3)
    stage, u = _seed(alg, specs, n_segments, list(theta))
    assert stage.certify(stage.layout.reported_of(u)).objective == pytest.approx(
        concentrated(*theta), rel=1e-6)
    assert stage.objective_at(u).value == pytest.approx(concentrated(*theta), rel=1e-6)
