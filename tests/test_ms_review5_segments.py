"""Fifth independent review of the ``fix/ms-batch`` branch (at 8be08eb7).

The fourth review's fixes rewrote the two rung-skip decisions of ``seed_stage`` so that they
read the integrator's tolerance (``SegmentBackend.integration_tolerances``) and compare
relatively (``_require_floor_is_inert``). The tests here ask what those decisions still get
wrong, and add coverage of shapes no earlier round ran. Every expected number is a closed form
evaluated with numpy, scipy's ``solve_ivp`` on ODEs written out by hand, scipy's least squares
on a closed form, or a central difference; none is PyBNF's own output.

Pass on the branch (coverage the branch did not have):

* a rule-based model with a fixed species (``$S``), an expression parameter, an expression
  initial amount that a condition moves, an observable-dependent rate law and a scored
  function, under three conditions: the single-shoot certificate and the seeded segments both
  score what scipy's ``solve_ivp`` scores on the hand-written ODEs, and the rung's gradient
  and continuity Jacobian match central differences;
* a cBNGL compartment whose volume is not 1, on the ``.net`` path (the third review ran the
  SBML sibling): a knot keeps its units;
* a bootstrap replicate: with resampled per-point weights, a whole ``job_type = ms`` fit lands
  on scipy's weighted optimum, and writes its reports beside the replicate.

Fail on the branch, and are findings of the review:

* the fourth review's "solver noise inside the tolerance is read as a negative state" is fixed
  on the ``.net`` path and for a scalar ``sbml_atol``, but the SBML backend reports its scalar
  tolerance while a hand-written ``species_atol`` integrates the species at its own, looser
  one, so the same noise still skips the rung there;
* the floor check is relative to the score, and the probe moves the step control by about
  ``rtol`` of the *trajectory*, so where the score is itself at the integrator's noise (data a
  model fits exactly) a floor that cannot matter is "amplified": at ``rtol=>1e-4`` by the
  step control, and at ``atol = rtol = 1e-10`` by the 1e-24 a decaying floor adds;
* the same relative test keeps a rung whose floor the model does amplify whenever the seeded
  score is dominated by something else (a poor start on a large-scale observable), and that
  rung is not feasible at its own iteration zero;
* a single-start run that ``min_objective`` ends says only "stopped";
* a gradient refiner still meets two of its backend's refusals of a scored action only after
  the search.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.printing import PybnfError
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


def _exp_file(path, times, columns):
    names = list(columns)
    Path(path).write_text('#\ttime\t%s\n' % '\t'.join(names) + ''.join(
        '%.15g\t%s\n' % (t, '\t'.join('%.15g' % columns[name][i] for name in names))
        for i, t in enumerate(times)))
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


def _b_of_t(t, k1, k2, a0=1.0):
    """``B(t)`` of ``A -> B`` at ``k1``, ``B -> 0`` at ``k2``, from ``A = a0``, ``B = 0``."""
    t = np.asarray(t, dtype=float)
    return a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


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


# ---------------------------------------------------------------------------
# A fixed species, expressions, a function rate law and conditions, against solve_ivp (passes)
# ---------------------------------------------------------------------------

_SINK = """begin model
begin parameters
  kf    0.02
  kr    0.3
  kcat  0.8
  Km    4
  kdeg  0.15
  L0    20
  R0    10
  scale 2
  kf2   kf*scale
end parameters
begin molecule types
  L(r)
  R(l,s~U~P)
  S()
  E()
end molecule types
begin seed species
  L(r)       L0
  R(l,s~U)   R0
  $S()       3
  E()        R0/2
end seed species
begin observables
  Molecules Bound  L(r!1).R(l!1)
  Molecules Rp     R(s~P)
  Molecules Etot   E()
end observables
begin functions
  mm() = kcat*Etot/(Km + Rp)
  ratio() = Rp/(Bound + 1)
end functions
begin reaction rules
  L(r) + R(l) <-> L(r!1).R(l!1)   kf2, kr
  L(r!1).R(l!1,s~U) -> L(r!1).R(l!1,s~P)  mm()
  R(s~P) -> R(s~U)   kdeg
  E() + S() -> S()   kdeg
end reaction rules
end model
"""

_SINK_TIMES = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0,
                        18.0, 20.0])
_SINK_CONDITIONS = {'wt': {}, 'hiL': {'L0': 60.0}, 'lowR': {'R0': 4.0}}


def _sink_by_hand(kf, kcat, kdeg, L0=20.0, R0=10.0):
    """``Bound``, ``Rp`` and ``ratio`` at the data times, from the model's six ODEs written out
    by hand and integrated by scipy. Species: free ``L``, free receptor unphosphorylated and
    phosphorylated, the two complexes, and ``E``. The fixed ``S`` is the constant 3; ``E``
    starts at ``R0/2``; binding runs at ``kf2 = 2 kf``."""
    kr, km, kf2, s = 0.3, 4.0, 2.0 * kf, 3.0

    def rhs(_t, y):
        lig, ru, rp, lru, lrp, e = y
        mm = kcat * e / (km + (rp + lrp))
        bind_u = kf2 * lig * ru - kr * lru
        bind_p = kf2 * lig * rp - kr * lrp
        phos = mm * lru
        return [-bind_u - bind_p,
                -bind_u + kdeg * rp,
                -bind_p - kdeg * rp,
                bind_u - phos + kdeg * lrp,
                bind_p + phos - kdeg * lrp,
                -kdeg * s * e]
    solution = solve_ivp(rhs, (0.0, _SINK_TIMES[-1]), [L0, R0, 0.0, 0.0, 0.0, R0 / 2.0],
                         t_eval=_SINK_TIMES, method='LSODA', rtol=1e-12, atol=1e-14)
    _lig, _ru, rp, lru, lrp, _e = solution.y
    bound, phosphorylated = lru + lrp, rp + lrp
    return {'Bound': bound, 'Rp': phosphorylated, 'ratio': phosphorylated / (bound + 1.0)}


def _sink(tmp_path, kcat_line='uniform_var = kcat 0.05 5'):
    """``(alg, specs, data)`` for the model above under its three conditions."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'sink.bngl'
    model.write_text(_SINK)
    rng = np.random.default_rng(12)
    data = {}
    for name, kwargs in _SINK_CONDITIONS.items():
        simulated = _sink_by_hand(0.02, 0.8, 0.15, **kwargs)
        data[name] = {column: simulated[column] * (1.0 + rng.normal(0.0, 0.03, _SINK_TIMES.size))
                      for column in simulated}
    conf = _load(
        tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model, 'job_type = ms',
        'objective = sos', 'uniform_var = kf 0.002 0.2', kcat_line, 'uniform_var = kdeg 0.01 1',
        'condition: hiL, perturbations: L0 * 3', 'condition: lowR, perturbations: R0 = 4',
        'experiment: wt, data: %s' % _exp_file(tmp_path / 'wt.exp', _SINK_TIMES, data['wt']),
        'experiment: hi, condition: hiL, data: %s'
        % _exp_file(tmp_path / 'hi.exp', _SINK_TIMES, data['hiL']),
        'experiment: low, condition: lowR, data: %s'
        % _exp_file(tmp_path / 'low.exp', _SINK_TIMES, data['lowR']))
    alg, specs = _ms_specs(conf)
    return alg, specs, data


def _sink_sos(theta, data):
    total = 0.0
    for name, kwargs in _SINK_CONDITIONS.items():
        simulated = _sink_by_hand(*theta, **kwargs)
        total += sum(0.5 * np.sum((simulated[column] - data[name][column]) ** 2)
                     for column in ('Bound', 'Rp', 'ratio'))
    return total


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('theta', [(0.05, 2.0, 0.4), (0.01, 0.3, 0.05)])
@pytest.mark.parametrize('n_segments', [4, 2])
def test_a_rung_of_a_model_with_a_fixed_species_and_conditions_scores_what_scipy_scores(
        tmp_path, theta, n_segments):
    """Every model the branch's tests and the four earlier reviews segment is a chain of
    first-order steps or one autocatalytic step. This one has what a rule-based model usually
    has: a fixed species (``$S``, which a knot carries and must write back as a constant), a
    parameter that is an expression (``kf2 = kf*scale``), an initial amount that is one
    (``E = R0/2``, which the ``lowR`` condition moves), a rate law that reads two observables
    (``mm()``), and a scored column that is a function (``ratio``). Three experiments: the
    model as written, ``L0 * 3``, and ``R0 = 4``.

    The oracle is scipy's ``solve_ivp`` on the six ODEs written out by hand, at ``rtol =
    1e-12``, scored as ``0.5 sum (y - data)^2`` over the three columns of the three
    experiments. At a point away from the optimum, the single-shoot certificate and the rung
    seeded from a continuous run both have to score that, and the seeded rung has to join up."""
    alg, specs, data = _sink(tmp_path)
    assert '$S()' in specs[0].backend.state_names or 'S()' in specs[0].backend.state_names
    by_hand = _sink_sos(theta, data)

    stage, u = _seed(alg, specs, n_segments, theta)
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.accepted
    assert certificate.objective == pytest.approx(by_hand, rel=1e-6)
    assert stage.objective_at(u).value == pytest.approx(by_hand, rel=1e-6)
    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)


@pytest.mark.bngsim
@needs_sensitivities
def test_the_rungs_gradient_and_continuity_jacobian_match_central_differences(tmp_path):
    """The same model, with ``kcat`` on a log scale, at a point where the segments do not join
    up (every knot moved off its seed). The rung's objective gradient and its continuity
    Jacobian, over the three parameters and all 42 knot states -- the fixed species' among
    them, and the ones a condition's chain-rule factor reaches -- against a central difference
    of the rung's own value and residual. A wrong column here costs the segmented rungs their
    convergence and no certificate would show it."""
    alg, specs, _data = _sink(tmp_path, kcat_line='loguniform_var = kcat 0.05 5')
    stage, u0 = _seed(alg, specs, 3, [0.03, np.log10(1.2), 0.2])
    u = u0 + np.random.default_rng(1).normal(0.0, 0.02, u0.size)
    u[:3] = u0[:3] + np.array([0.002, 0.03, 0.01])

    gradient = np.asarray(stage.objective_at(u).gradient, dtype=float)
    equality = stage.equality_at(u)
    jacobian = equality.jacobian.to_dense()
    assert np.max(np.abs(equality.residual)) > 1e-3            # the knots really are off
    fd_gradient, fd_jacobian = np.zeros_like(gradient), np.zeros_like(jacobian)
    for i in range(u.size):
        step = 1e-5 * max(1.0, abs(u[i]))
        up, down = u.copy(), u.copy()
        up[i] += step
        down[i] -= step
        fd_gradient[i] = (stage.objective_at(up).value - stage.objective_at(down).value) / (2 * step)
        fd_jacobian[:, i] = (stage.equality_at(up).residual
                             - stage.equality_at(down).residual) / (2 * step)
    assert gradient == pytest.approx(fd_gradient, rel=1e-3, abs=1e-6 * np.max(np.abs(fd_gradient)))
    assert jacobian == pytest.approx(fd_jacobian, rel=1e-3,
                                     abs=1e-6 * np.max(np.abs(fd_jacobian)))


# ---------------------------------------------------------------------------
# A cBNGL compartment that is not unit volume (passes: the .net sibling of the third review's)
# ---------------------------------------------------------------------------

_CBNGL = """begin model
begin parameters
  kf  0.8
  A0  6
end parameters
begin compartments
  C 3 %(volume)s
end compartments
begin molecule types
  A()
  P()
end molecule types
begin seed species
  @C:A()  A0
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() + A() -> P()  kf
end reaction rules
end model
"""


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('volume', ['1', '2.5'])
@pytest.mark.parametrize('n_segments', [4, 2])
def test_a_net_knot_keeps_its_units_in_a_compartment_that_is_not_unit_volume(tmp_path, volume,
                                                                             n_segments):
    """The third review ran an SBML compartment of 2.5; this is the ``.net`` path's. A knot is
    read off one run's species columns and written into another engine, so a read in one unit
    and a write in the other would restart every segment a factor of the volume off, under a
    certificate that is still right.

    ``A + A -> P`` in a compartment of volume ``V``: BioNetGen divides a bimolecular rate by
    the volume, and the symmetry factor 1/2 cancels the two ``A`` each firing removes, so
    ``dA/dt = -(kf/V) A^2`` and ``A(t) = A0 / (1 + (kf/V) A0 t)``. By hand, at ``kf = 1.7``
    against data generated at ``kf = 0.8``."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'cb.bngl'
    model.write_text(_CBNGL % {'volume': volume})
    times = np.linspace(0.0, 10.0, 21)
    v = float(volume)
    measured = 6.0 / (1.0 + (0.8 / v) * 6.0 * times)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = kf 0.05 3',
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        {'Atot': measured}))
    alg, specs = _ms_specs(conf)
    stage, u = _seed(alg, specs, n_segments, [1.7])

    by_hand = 0.5 * np.sum((6.0 / (1.0 + (1.7 / v) * 6.0 * times) - measured) ** 2)
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.accepted and certificate.objective == pytest.approx(by_hand, rel=1e-5)
    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)
    assert stage.objective_at(u).value == pytest.approx(by_hand, rel=1e-5)


# ---------------------------------------------------------------------------
# A bootstrap replicate (passes: an interaction no round ran end to end)
# ---------------------------------------------------------------------------

@pytest.mark.bngsim
@needs_sensitivities
def test_a_bootstrap_replicate_under_ms_lands_on_scipys_weighted_optimum(tmp_path):
    """``bootstrap`` reuses the algorithm object: each replicate resets it, resamples a weight
    for every data point (some 0, some 2 or 3) and runs the fit again. ``_subset_rows`` hands
    each segment its own rows' weights, and nothing ran a whole replicate through the ladder.

    The oracle is scipy's least squares on ``sqrt(w) (B(t; k1, k2) - y)`` with the closed form
    of ``B``. The replicate's fit has to land there, its seeded rung has to score the weighted
    sum by hand, and its reports have to be the replicate's own."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB)
    times = np.linspace(0.0, 12.0, 25)
    measured = _b_of_t(times, 0.5, 0.2) + np.random.default_rng(8).normal(0.0, 0.03, times.size)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3',
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        {'Btot': measured}),
                 'population_size = 2', 'max_iterations = 60', 'random_seed = 5',
                 'bootstrap = 1')
    alg = H.build(conf, 'ms')
    H.drive(alg)
    unweighted = alg.trajectory.best_score()

    # What pybnf._run_bootstrapping does before a replicate's run.
    alg.reset(bootstrap=0)
    data = alg.exp_data['ab']['tc']
    data.gen_bootstrap_weights(alg.rng)
    weights = np.asarray(data.weights, dtype=float)[:, data.cols['Btot']]
    assert weights.sum() == times.size and (weights == 0).any() and (weights > 1).any()
    H.drive(alg)

    oracle = least_squares(lambda p: np.sqrt(weights) * (_b_of_t(times, *p) - measured),
                           [0.6, 0.25], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    best = H.best_params(alg, ['k1', 'k2'])
    assert [best['k1'], best['k2']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)
    assert alg.trajectory.best_score() != pytest.approx(unweighted, rel=1e-3)
    assert len(alg.homotopies) == 2                       # this replicate's two starts only
    assert (Path(alg.res_dir) / 'continuity_defects.txt').exists()
    assert Path(alg.res_dir).name == 'Results-boot0'

    alg._setup_gradient_path()
    stage, u = _seed(alg, alg._build_specs(), 4, [0.8, 0.35])
    by_hand = 0.5 * np.sum(weights * (_b_of_t(times, 0.8, 0.35) - measured) ** 2)
    assert stage.objective_at(u).value == pytest.approx(by_hand, rel=1e-6)
    assert stage.certify(stage.layout.reported_of(u)).objective == pytest.approx(by_hand,
                                                                                 rel=1e-6)


# ---------------------------------------------------------------------------
# FINDING: the SBML backend reports its scalar tolerance, not a stated species_atol
# ---------------------------------------------------------------------------

_SBML_DECAY = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="dec">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="D" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k3" value="0.3" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="D" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k3</ci><ci>D</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _sbml_decay(tmp_path, model_fields='', *extra):
    xml = Path(tmp_path) / 'd.xml'
    xml.write_text(_SBML_DECAY)
    times = np.linspace(0.0, 12.0, 25)
    conf = _load(tmp_path, 'edition = 2', 'model: %s%s' % (xml, model_fields),
                 'sbml_backend = bngsim', 'job_type = ms', 'objective = sos',
                 'uniform_var = k3 0.05 30',
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        {'D': np.exp(-0.3 * times)}), *extra)
    return _ms_specs(conf)


@pytest.mark.bngsim_sbml
@needs_sensitivities
@pytest.mark.parametrize('n_segments', [2, 3, 4])
def test_solver_noise_inside_a_stated_species_atol_is_not_a_negative_state(tmp_path, n_segments):
    """The fourth review's second finding, on the sibling it was not fixed on. ``D -> 0`` at
    ``k3 = 2``, in SBML, with the species' absolute tolerance stated by hand on the model line
    (``species_atol: D 1e-4``, the documented way to loosen one species). At the knots at
    t = 6, 8 and 9 the closed form is ``e^-12`` to ``e^-18``: positive, and far inside the
    stated tolerance, so the integrator may return anything within 1e-4 of it. It returns
    -7e-7 at t = 6 and -3e-7 at t = 8.

    ``_require_positive_knot`` allows ``10 (atol + rtol |state|)`` at the tolerances
    ``integration_tolerances()`` reports. The ``.net`` backend reports the action's own, and
    the SBML backend reports ``_effective_tolerances``' scalar pair, 1e-8 and 1e-8 here, while
    ``_run_tolerance_kwargs`` hands the integrator the per-species vector ``[1e-4]``. So the
    allowance is 2e-7, the noise is read as a state the trajectory takes below zero, and every
    segmented rung is skipped. With the same 1e-4 stated as the scalar ``sbml_atol`` the
    backend reports it and the rung is kept (asserted first, as the control)."""
    k3 = 2.0
    for knot in (6.0, 8.0, 9.0):
        assert 0.0 < np.exp(-k3 * knot) < 1e-4       # the closed form: positive, inside atol

    control = Path(tmp_path) / 'scalar'
    control.mkdir()
    alg, specs = _sbml_decay(control, '', 'sbml_atol = 1e-4')
    _seed(alg, specs, n_segments, [k3])              # kept: the backend reports 1e-4
    assert specs[0].backend.integration_tolerances()[0] == pytest.approx(1e-4)

    stated = Path(tmp_path) / 'stated'
    stated.mkdir()
    alg, specs = _sbml_decay(stated, ', species_atol: D 1e-4')
    try:
        _seed(alg, specs, n_segments, [k3])
    except StageSkipped as skip:
        backend = specs[0].backend
        lane = next(entry for entry in backend._lanes if entry is not None)
        integrated_at = backend.model._run_tolerance_kwargs(lane[1], lane[0])['atol']
        pytest.fail('solver noise inside species_atol = 1e-4 was read as a negative state (the '
                    'backend reports atol = %g and integrates at %s): %s'
                    % (backend.integration_tolerances()[0], np.asarray(integrated_at).tolist(),
                       skip.reason))


# ---------------------------------------------------------------------------
# FINDING: at a score the integrator's noise sets, an inert floor is "amplified"
# ---------------------------------------------------------------------------

_DECOUPLED = """begin model
begin parameters
  k1  0.5
  k2  0.2
  k3  0.3
end parameters
begin molecule types
  A()
  B()
  D()
end molecule types
begin seed species
  A()  0
  B()  0
  D()  1
end seed species
begin observables
  Molecules Dtot D()
end observables
begin reaction rules
  A() -> B()  k1
  B() -> 0    k2
  D() -> 0    k3
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>12,n_steps=>24,suffix=>"tc",atol=>1e-8,rtol=>%(rtol)s})
end actions
"""


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('n_segments', [4, 2])
def test_an_inert_floor_is_not_called_amplified_where_the_score_is_integrator_noise(
        tmp_path, n_segments):
    """The fourth review's decoupled model (no reaction joins the floored ``A`` and ``B`` to
    the measured ``D``, so the floor cannot change the score), with data the model fits
    exactly: ``D = e^-0.3t`` with no noise, seeded at ``k3 = 0.3``. That is where the second
    rung of any ladder is seeded once the first has converged on synthetic data, and where
    ``refine_method = ms`` starts after a search that found the answer.

    The closed-form score there is exactly 0, so what the rung scores is the integrator's own
    error squared: about 4e-10 at ``rtol=>1e-4``. ``_require_floor_is_inert`` allows the probe
    to move the score by ``100 rtol`` *of the score*, and the probe moves bngsim's step control
    and with it the trajectory by a fraction of ``rtol``, which is a tenth of a score that is
    itself that error squared. The rung is skipped, with a message that the model amplifies a
    state it has no reaction to amplify. (At ``rtol=>1e-6`` the probe changes nothing and the
    rung is kept; asserted first, as the control.)"""
    H.require_bng2pl()
    times = np.linspace(0.0, 12.0, 25)
    measured = np.exp(-0.3 * times)

    def specs_at(rtol):
        folder = Path(tmp_path) / rtol
        folder.mkdir()
        model = folder / 'decoupled.bngl'
        model.write_text(_DECOUPLED % {'rtol': rtol})
        conf = _load(folder, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, _exp_file(folder / 'tc.exp', times,
                                                           {'Dtot': measured})),
                     'job_type = ms', 'objective = sos', 'uniform_var = k3 0.05 3')
        return _ms_specs(conf)

    alg, specs = specs_at('1e-6')
    stage, u = _seed(alg, specs, n_segments, [0.3])                      # the control: kept
    assert stage.objective_at(u).value < (25 * 1e-6) ** 2                # closed form: 0

    alg, specs = specs_at('1e-4')
    try:
        stage, u = _seed(alg, specs, n_segments, [0.3])
    except StageSkipped as skip:
        pytest.fail('a floor no reaction can amplify was called amplified: %s' % skip.reason)
    assert stage.objective_at(u).value < (25 * 1e-4) ** 2                # closed form: 0


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('n_segments', [4, 2])
def test_a_floor_that_only_decays_is_not_called_amplified_on_exact_data(tmp_path, n_segments):
    """The other end of the same defect: tight tolerances. ``A -> B -> 0`` never starts
    (``A = B = 0``) and ``B`` is measured, as it is in a zero-dose control; the data are the
    exact series (``B = 0``, ``D = e^-0.3t``), seeded at ``k3 = 0.3``. A floored ``A`` and
    ``B`` can only decay from 1e-12, so the most the floor can add to the score is
    ``0.5 * 25 * (1e-12)^2 = 1.25e-23``: the model amplifies nothing.

    At ``atol = rtol = 1e-10`` the rung scores 4e-20, the integrator's error squared, and that
    1e-24 is more than a millionth of it. The rung is skipped as one whose model "amplifies"
    the floor. At bngsim's default tolerances the score is 3e-16 and the rung is kept (asserted
    first, as the control)."""
    H.require_bng2pl()
    times = np.linspace(0.0, 12.0, 25)
    columns = {'Btot': np.zeros_like(times), 'Dtot': np.exp(-0.3 * times)}
    floor_at_most = 0.5 * times.size * shooting_problem.STATE_FLOOR ** 2

    def specs_at(name, tolerances):
        folder = Path(tmp_path) / name
        folder.mkdir()
        model = folder / 'decaying.bngl'
        model.write_text(
            _DECOUPLED.replace('  Molecules Dtot D()', '  Molecules Btot B()\n  Molecules Dtot D()')
            .replace(',atol=>1e-8,rtol=>%(rtol)s', tolerances))
        conf = _load(folder, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, _exp_file(folder / 'tc.exp', times, columns)),
                     'job_type = ms', 'objective = sos', 'uniform_var = k3 0.05 3')
        return _ms_specs(conf)

    alg, specs = specs_at('default', '')
    stage, u = _seed(alg, specs, n_segments, [0.3])                      # the control: kept
    assert stage.objective_at(u).value < 1e-12                           # closed form: 0

    alg, specs = specs_at('tight', ',atol=>1e-10,rtol=>1e-10')
    try:
        stage, u = _seed(alg, specs, n_segments, [0.3])
    except StageSkipped as skip:
        pytest.fail('a floor that can add at most %.3g to the score was called amplified: %s'
                    % (floor_at_most, skip.reason))
    assert stage.objective_at(u).value < 1e-12


# ---------------------------------------------------------------------------
# FINDING: an amplified floor is kept when something else dominates the seeded score
# ---------------------------------------------------------------------------

_AUTO = """begin model
begin parameters
  k    10
  k3   0.3
  X0   1e-6
  D0   1e4
end parameters
begin molecule types
  X()
  F()
  D()
end molecule types
begin seed species
  X()  X0
  F()  1
  D()  D0
end seed species
begin observables
  Molecules Xtot X()
  Molecules Dtot D()
end observables
begin reaction rules
  X() + F() -> X() + X()  k
  D() -> 0  k3
end reaction rules
end model
"""


def _logistic(t, k, x0, floor_total=None):
    """``X(t)`` of ``X + F -> 2 X`` from ``X = x0``, ``F = 1``: the logistic with total
    ``T = 1 + x0``."""
    t = np.asarray(t, dtype=float)
    if x0 == 0.0:
        return np.zeros_like(t)
    total = 1.0 + x0 if floor_total is None else floor_total
    return total / (1.0 + (total / x0 - 1.0) * np.exp(-k * total * t))


@pytest.mark.bngsim
@needs_sensitivities
def test_an_amplified_floor_is_not_kept_behind_a_large_misfit(tmp_path):
    """The third review's unseeded autocatalyst, in the shape it takes in a real fit: a dosed
    experiment (``X0 = 1e-6``, a logistic that takes off at t = 1.4) and its zero-dose control
    (``X0 = 0``, so ``X`` is 0 for ever), beside a second observable in molecule counts
    (``D0 = 1e4``, decaying at ``k3``). In the control every knot holds ``X = 0``, written as
    1e-12, and at ``k = 16`` the three-time-unit segment after each knot regrows it to the
    whole pool: the logistic from 1e-12 reaches ``1 / (1 + 1e12 e^-48)``, which is 1 to eight
    digits.

    The fit starts, as ``population_size = 1`` starts it, at the centre of the box, where
    ``k3 = 1.525`` misfits ``Dtot`` by 1.8e8. ``_require_floor_is_inert`` compares the floor's
    effect with the score, so the regrowth -- order one in ``Xtot``, 2.9 units of the
    objective -- is 1.6e-8 of the score and the rung is kept, at bngsim's default tolerances.
    The kept rung contradicts ``seed_stage``'s own contract (every continuity defect is zero at
    the start point): the control's second knot holds 1e-12 where the segment before it ends
    at 1, a scaled defect of 1e6. The same rung seeded where ``k3`` is right is skipped, as it
    should be (asserted first, as the control): whether the floor is amplified is a property
    of the model, and the test reads it off the start point's misfit elsewhere."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'auto.bngl'
    model.write_text(_AUTO)
    rng = np.random.default_rng(7)
    times = np.linspace(0.0, 12.0, 25)
    dosed = {'Xtot': _logistic(times, 10.0, 1e-6) + rng.normal(0.0, 0.01, times.size),
             'Dtot': 1e4 * np.exp(-0.3 * times) * (1.0 + rng.normal(0.0, 0.01, times.size))}
    ctrl = {'Xtot': rng.normal(0.0, 0.01, times.size),
            'Dtot': 1e4 * np.exp(-0.3 * times) * (1.0 + rng.normal(0.0, 0.01, times.size))}
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = k 2 30',
                 'uniform_var = k3 0.05 3', 'condition: nodose, perturbations: X0 = 0',
                 'experiment: dosed, data: %s' % _exp_file(tmp_path / 'dosed.exp', times, dosed),
                 'experiment: ctrl, condition: nodose, data: %s'
                 % _exp_file(tmp_path / 'ctrl.exp', times, ctrl))
    alg, specs = _ms_specs(conf)

    def series_score(k, k3):
        """What the series scores, from the closed forms: ``X`` is 0 in the control."""
        return 0.5 * (np.sum((_logistic(times, k, 1e-6) - dosed['Xtot']) ** 2)
                      + np.sum((1e4 * np.exp(-k3 * times) - dosed['Dtot']) ** 2)
                      + np.sum(ctrl['Xtot'] ** 2)
                      + np.sum((1e4 * np.exp(-k3 * times) - ctrl['Dtot']) ** 2))

    floor = shooting_problem.STATE_FLOOR
    regrown = _logistic(3.0, 16.0, floor, floor_total=1.0 + floor)
    assert regrown == pytest.approx(1.0, rel=1e-8)        # the whole pool, one segment later

    # The control was that where k3 fits, the same floor at the same k is caught. Since the
    # knots hold an exact 0 (KNOT_OFFSET) there is no floor to regrow, so the control is now
    # that the rung is seeded there and is continuous at its own start.
    fitted, u_fitted = _seed(alg, specs, 4, [16.0, 0.3])
    assert fitted.equality_at(u_fitted).defect_norm <= 1e-6

    centre = [16.0, 1.525]                                # where population_size = 1 starts
    assert series_score(*centre) > 1e8
    try:
        stage, u = _seed(alg, specs, 4, centre)
    except StageSkipped:
        return
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.objective == pytest.approx(series_score(*centre), rel=1e-5)
    defect = stage.equality_at(u).defect_norm
    assert defect <= 1e-6, (
        'the rung was kept, and at its own start point the control regrows X from the floor to '
        '%.6g within a segment: a scaled continuity defect of %.3g where seed_stage promises 0'
        % (regrown, defect))


# ---------------------------------------------------------------------------
# FINDING: a single start that min_objective ends says only "stopped"
# ---------------------------------------------------------------------------

@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('starts', [3, 1])
def test_ms_says_that_min_objective_ended_the_run(tmp_path, capsys, starts):
    """``min_objective`` ends a run whose certified fit scores below it; the shared
    propose/score loop then prints "Minimum objective value achieved". ``job_type = ms`` prints
    it from the top of its start loop, before the *next* start, so a run with one start -- the
    default ``population_size = 1`` case, and every ``refine_method = ms`` -- stops in its
    first rung, short of the optimum, and reports "stopped" with no reason.

    scipy's least squares on the closed form of ``B`` gives the optimum the run stopped short
    of, so the stop is the key's and not convergence."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB)
    times = np.linspace(0.0, 12.0, 25)
    measured = _b_of_t(times, 0.5, 0.2) + np.random.default_rng(5).normal(0.0, 0.02, times.size)
    oracle = least_squares(lambda p: _b_of_t(times, *p) - measured, [0.6, 0.25],
                           xtol=1e-15, ftol=1e-15, gtol=1e-15)
    optimum = 0.5 * np.sum(oracle.fun ** 2)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3',
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        {'Btot': measured}),
                 'population_size = %d' % starts, 'max_iterations = 60', 'random_seed = 11',
                 'min_objective = %.17g' % (5.0 * optimum))
    conf.config['verbosity'] = 1
    from pybnf import printing
    previous = printing.verbosity
    printing.verbosity = 1
    try:
        alg = H.build(conf, 'ms')
        capsys.readouterr()
        H.drive(alg)
    finally:
        printing.verbosity = previous
    printed = capsys.readouterr().out

    best = alg.trajectory.best_score()
    assert optimum * (1.0 + 1e-6) < best < 5.0 * optimum      # stopped by the key, short of it
    assert len(alg.homotopies) == 1 and alg.homotopies[0].stop_reason == 'stopped'
    assert 'Minimum objective value achieved' in printed, printed


# ---------------------------------------------------------------------------
# FINDING: two of the gradient backend's refusals of a scored action still come after the search
# ---------------------------------------------------------------------------

_REFUSED_PER_EVALUATION = {
    # A scored output written twice: by an ssa line and then, after a reset, by an ode line. The
    # run keeps the last write, so a de fit scores the ODE series, and check_models resolves the
    # output to that line. The backend refuses any scored-suffix action that is not ODE.
    'suffix_written_by_ssa_then_ode': (
        '  simulate({method=>"ssa",t_end=>12,n_steps=>12,suffix=>"tc"})\n'
        '  resetConcentrations()\n'
        '  simulate({method=>"ode",t_end=>12,n_steps=>12,suffix=>"tc"})\n', 'time'),
    # A scored dose-response that carries its state from point to point. Its method is ode, so
    # check_models passes it; the backend refuses its seed-chained sensitivities.
    'continuation_scan': (
        '  parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,n_scan_pts=>4,'
        't_end=>12,n_steps=>1,reset_conc=>0,suffix=>"tc"})\n', 'A0'),
}


@pytest.mark.bngsim
@pytest.mark.parametrize('case', [
    pytest.param(case, marks=pytest.mark.xfail(
        strict=True, reason='#1059: whether a scored continuation scan starts from a carried '
                            'state is the action list\'s to decide; a check of the scan alone '
                            'refused the carried case, which the backend differentiates'))
    if case == 'continuation_scan' else case
    for case in sorted(_REFUSED_PER_EVALUATION)])
def test_a_gradient_refiner_refuses_before_the_search_what_its_backend_refuses(tmp_path,
                                                                               monkeypatch, case):
    """The fourth review's fifth finding, in the cases the fix leaves. ``check_models`` now
    refuses, before the search, a scored output that a non-ODE run produces. The gradient
    backend has other per-evaluation refusals of a scored action, and ``refine_method = gntr``
    still meets each of them only once the whole ``de`` search has run. For the first case
    either answer would do (the kept output is the ODE one, and ``refine_method = ms`` refines
    that model); what should not happen is the search running first."""
    H.require_bng2pl()
    H.install(monkeypatch)
    actions, indvar = _REFUSED_PER_EVALUATION[case]
    model = Path(tmp_path) / 'two.bngl'
    model.write_text(_AB + 'begin actions\n  generate_network({overwrite=>1})\n' + actions
                     + 'end actions\n')
    if indvar == 'time':
        points = np.linspace(0.0, 12.0, 13)
        values = _b_of_t(points, 0.5, 0.2)
    else:
        points = np.array([1.0, 2.0, 3.0, 4.0])
        values = _b_of_t(12.0, 0.5, 0.2, points)
    exp = Path(tmp_path) / 'tc.exp'
    exp.write_text('#\t%s\tBtot\n' % indvar
                   + ''.join('%.15g\t%.15g\n' % row for row in zip(points, values)))
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model = %s : %s' % (model, exp),
                 'job_type = de', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3', 'population_size = 4', 'max_iterations = 2',
                 'random_seed = 2', 'refine = 1', 'refine_method = gntr')
    try:
        alg = H.build(conf, 'de')
    except PybnfError:
        return                                  # refused before the search: one valid answer
    H.drive(alg)                                # the whole search
    try:
        H.refine(alg, conf)                     # the other valid answer: the refine runs
    except PybnfError as exc:
        pytest.fail('refine_method = gntr was refused only after the search had run: %s'
                    % exc.message)
