"""Fourth independent review of the ``fix/ms-batch`` branch (at 9b0169d4).

The third review's fixes made a rung *skippable*: ``seed_stage`` raises ``StageSkipped`` for a
negative state at a knot, and, when a zero state was written as ``STATE_FLOOR``, for a rung
whose seeded segments do not reproduce the single-shoot score to
``SEED_FIDELITY_RTOL = 1e-6`` (relative) plus ``SEED_FIDELITY_ATOL = 1e-9`` (absolute). The
tests here ask whether those two decisions are made on the model or on the integrator and the
units. Every expected number is a closed form evaluated with numpy, or a scipy fit of that
closed form; none is PyBNF's own output.

Passes on the branch (coverage the branch did not have):

* a whole ``job_type = ms`` fit with a zero-dose control -- a ``condition:`` that sets the dose
  to 0, so two species are exactly 0 at every knot of that experiment -- lands on scipy's
  optimum, and at bngsim's default tolerances every rung of every start runs;
* a rung skipped in the middle of the real 8-4-2-1 ladder: the next rung is offered the same
  point, starts from the knot state the rung before the skip solved, and the run's answer is
  still its best certified iterate, at scipy's optimum.

Fail on the branch, and are findings of the review:

* the fidelity check compares two numerical integrations at a tolerance tighter than either
  is accurate to. On a model whose floored species are joined to the observed one by no
  reaction at all, so that the floor cannot change the score, the rung is skipped once the
  action's ``atol``/``rtol`` are 1e-6 or 1e-4, and the message says the model grew the state;
* solver noise below zero that is inside the action's own ``atol`` (a species that has decayed
  to 3e-8, left at -4e-8 by CVODE at ``atol=>1e-4``) is read as a negative state and the rung
  is skipped;
* the check's absolute tolerance does not know the model's units: the third review's unseeded
  autocatalyst, written in micromolar or nanomolar, regrows from the floor to the whole pool
  after the knot and the rung is kept.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.shooting import problem as shooting_problem
from pybnf.shooting import seed_stage
from pybnf.shooting.problem import _knot_value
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


# ---------------------------------------------------------------------------
# A zero-dose control, fitted end to end (passes: coverage the branch lacked)
# ---------------------------------------------------------------------------

_DOSE = """begin model
begin parameters
  A0  1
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
  A()  A0
  B()  0
  D()  1
end seed species
begin observables
  Molecules Btot B()
  Molecules Dtot D()
end observables
begin reaction rules
  A() -> B()  k1
  B() -> 0    k2
  D() -> 0    k3
end reaction rules
end model
"""


@pytest.mark.bngsim
@needs_sensitivities
def test_ms_fits_a_zero_dose_control_and_runs_every_rung(tmp_path, monkeypatch):
    """Two experiments on one model: ``dosed`` (A0 = 1) and ``ctrl``, under a ``condition:``
    that sets A0 = 0. In the control ``A`` and ``B`` are exactly 0 for ever, so every knot of
    that experiment holds two zeros, which a knot (a log10) stores as ``STATE_FLOOR``; ``D``
    decays at ``k3`` in both. This is the ordinary shape of a dose-response time course with
    its untreated control.

    The oracle is scipy's least squares on the closed forms ``B = A0 k1/(k2-k1) (e^-k1t -
    e^-k2t)`` and ``D = e^-k3t`` over all 100 residuals. The floor adds at most 1e-12 to
    anything, so at bngsim's default tolerances no rung may be lost to it: every start runs
    the whole 4-2-1 ladder."""
    H.require_bng2pl()
    H.install(monkeypatch)
    model = Path(tmp_path) / 'dose.bngl'
    model.write_text(_DOSE)
    rng = np.random.default_rng(21)
    t = np.linspace(0.0, 12.0, 25)
    dosed = {'Btot': _b_of_t(t, 0.5, 0.2) + rng.normal(0.0, 0.02, t.size),
             'Dtot': np.exp(-0.3 * t) + rng.normal(0.0, 0.02, t.size)}
    ctrl = {'Btot': rng.normal(0.0, 0.02, t.size),
            'Dtot': np.exp(-0.3 * t) + rng.normal(0.0, 0.02, t.size)}

    def residuals(point):
        k1, k2, k3 = point
        return np.concatenate([
            _b_of_t(t, k1, k2) - dosed['Btot'], np.exp(-k3 * t) - dosed['Dtot'],
            np.zeros_like(t) - ctrl['Btot'], np.exp(-k3 * t) - ctrl['Dtot']])

    oracle = least_squares(residuals, [0.6, 0.25, 0.25], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert len(oracle.fun) == 100

    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos',
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3', 'uniform_var = k3 0.05 3',
                 'condition: nodose, perturbations: A0 = 0',
                 'experiment: dosed, data: %s' % _exp_file(tmp_path / 'dosed.exp', t, dosed),
                 'experiment: ctrl, condition: nodose, data: %s'
                 % _exp_file(tmp_path / 'ctrl.exp', t, ctrl),
                 'population_size = 3', 'max_iterations = 60', 'random_seed = 11')
    alg = H.build(conf, 'ms')
    H.drive(alg)

    best = H.best_params(alg, ['k1', 'k2', 'k3'])
    assert [best['k1'], best['k2'], best['k3']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-7)
    assert len(alg.homotopies) == 3
    for homotopy in alg.homotopies:
        assert homotopy.skipped == (), homotopy.skipped
        assert [stage.name for stage in homotopy.stages] == ['m=4', 'm=2', 'm=1']


# ---------------------------------------------------------------------------
# A rung skipped in the middle of a ladder (passes: coverage the branch lacked)
# ---------------------------------------------------------------------------

_DOSE_ACTIONS = ('begin actions\n  generate_network({overwrite=>1})\n'
                 '  simulate({method=>"ode",t_end=>12,n_steps=>24,suffix=>"tc"})\nend actions\n')


@pytest.mark.bngsim
@needs_sensitivities
def test_a_rung_skipped_mid_ladder_leaves_the_point_and_the_bookkeeping_alone(tmp_path):
    """The branch's own test of ``StageSkipped`` skips the first of two stages. Here the
    second rung of the real 8-4-2-1 ladder is skipped (the stage callable raises), on the
    dosed model with real segment backends, and the test checks what the skip must not
    disturb: the rung after it is offered exactly the point the skipped one was, it starts
    from the state the rung *before* the skip solved for the knot they share (``tc@1/2`` is a
    knot of ``m = 8`` and of ``m = 2``), the trace puts the skip in its place, and the run's
    answer is still the best certified iterate.

    That answer has an oracle: scipy's least squares on the closed forms of ``B`` and ``D``."""
    from pybnf.shooting.driver import coarsening_stages
    from pybnf.shooting.solver import GaussNewtonSolver
    from pybnf.transcription import PenaltySchedule, run_homotopy

    H.require_bng2pl()
    model = Path(tmp_path) / 'dose.bngl'
    model.write_text(_DOSE + _DOSE_ACTIONS)
    rng = np.random.default_rng(21)
    t = np.linspace(0.0, 12.0, 25)
    measured = {'Btot': _b_of_t(t, 0.5, 0.2) + rng.normal(0.0, 0.02, t.size),
                'Dtot': np.exp(-0.3 * t) + rng.normal(0.0, 0.02, t.size)}
    oracle = least_squares(
        lambda p: np.concatenate([_b_of_t(t, p[0], p[1]) - measured['Btot'],
                                  np.exp(-p[2] * t) - measured['Dtot']]),
        [0.6, 0.25, 0.25], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', t, measured)),
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3', 'uniform_var = k3 0.05 3')
    alg, specs = _ms_specs(conf)
    built = coarsening_stages(specs, (8, 4, 2, 1), alg.objective, alg.variables,
                              alg._pset_from_u)
    offered, starts, certified, problems = {}, {}, [], {}

    def recording(name, build, skip=False):
        def stage(reported):
            offered[name] = np.array(reported, copy=True)
            if skip:
                raise StageSkipped(name, 'skipped by the test')
            problems[name] = build(reported)
            return problems[name]
        return stage

    inner = GaussNewtonSolver(max_iterations=50)

    def solver(subproblem, u, omega):
        starts.setdefault(len(u), np.array(u, copy=True))     # each rung's own start point
        return inner(subproblem, u, omega)

    result = run_homotopy(
        [recording('m=8', built[0]), recording('m=4', built[1], skip=True),
         recording('m=2', built[2]), recording('m=1', built[3])],
        solver, np.array([1.5, 1.5, 1.5]), schedule=PenaltySchedule(), max_outer=30,
        on_iterate=lambda record: certified.append(record.certificate.objective))

    assert [stage.name for stage in result.stages] == ['m=8', 'm=2', 'm=1']
    assert result.skipped == ((1, 'm=4', 'skipped by the test'),)
    names = [entry.split(':')[0] for entry in result.trace().split('   ')]
    assert names == ['m=8', 'm=4', 'm=2', 'm=1'] and 'm=4: skipped' in result.trace()

    first, second = result.stages[0], result.stages[1]
    left_at = first.layout.reported_of(first.outer.final_point)
    assert np.array_equal(offered['m=4'], left_at)
    assert np.array_equal(offered['m=2'], offered['m=4'])
    assert [block.name for block in second.layout.blocks] == ['tc@1/2']
    # The knot carries the state it held: each rung's coordinate is offset by its own scale,
    # so the coordinates differ and the states they decode to agree to rounding.
    key = specs[0].key
    assert _knot_value(second.layout.internal_of(starts[second.layout.size], 'tc@1/2'),
                       problems['m=2']._offsets[key]) == pytest.approx(
        _knot_value(first.layout.internal_of(first.outer.final_point, 'tc@1/2'),
                    problems['m=8']._offsets[key]), rel=1e-12, abs=0.0)

    assert result.stop_reason == 'completed' and result.certified
    assert result.best.certificate.objective == min(certified)
    assert result.best_score == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-7)
    best = alg._pset_from_u(result.best.reported)
    assert [best[name] for name in ('k1', 'k2', 'k3')] == pytest.approx(list(oracle.x), rel=1e-5)


# ---------------------------------------------------------------------------
# FINDING: the fidelity check is tighter than the integrator, so it skips a faithful rung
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
  simulate({method=>"ode",t_end=>12,n_steps=>24,suffix=>"tc",atol=>%(tol)s,rtol=>%(tol)s})
end actions
"""


def _decoupled(tmp_path, tol):
    """``(alg, specs, times, measured)`` for the decoupled model at one action tolerance."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'decoupled.bngl'
    model.write_text(_DECOUPLED % {'tol': tol})
    times = np.linspace(0.0, 12.0, 25)
    measured = np.exp(-0.3 * times) + np.random.default_rng(21).normal(0.0, 0.02, times.size)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', times,
                                                       {'Dtot': measured})),
                 'job_type = ms', 'objective = sos', 'uniform_var = k3 0.05 3')
    alg, specs = _ms_specs(conf)
    return alg, specs, times, measured


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('n_segments', [4, 2])
@pytest.mark.parametrize('tol', ['1e-6', '1e-4'])
def test_a_floor_the_model_cannot_amplify_does_not_cost_the_rung(tmp_path, monkeypatch, tol,
                                                                  n_segments):
    """``A -> B -> 0`` never starts (A = B = 0), and ``D -> 0`` at ``k3`` is what is measured.
    No reaction joins ``A`` or ``B`` to ``D``, so writing them as 1e-12 at a knot cannot change
    ``D`` or the score at all: a rung seeded with the floor is faithful by construction. The
    action sets ``atol`` and ``rtol`` to 1e-6 or 1e-4, as shipped models do.

    The closed form ``0.5 sum (e^-k3 t - y)^2`` says so. With the fidelity check switched off,
    the seeded segments score it to within the integrator's tolerance, and so does the
    single-shoot certificate. Each is a numerical integration, and each misses the closed form
    by more than ``SEED_FIDELITY_RTOL = 1e-6`` (the certificate by 3e-6 at ``tol = 1e-6``), so
    the two differ from each other by more than that too. The branch then skips the rung and
    reports that "the model grows" the floored state, which this model cannot do. A whole
    ``job_type = ms`` run of a zero-dose control at ``tol = 1e-4`` skipped every segmented rung
    of all three starts this way and was one unsegmented solve; the commit before ran them."""
    alg, specs, times, measured = _decoupled(tmp_path, tol)
    k3 = 0.3
    closed = 0.5 * np.sum((np.exp(-k3 * times) - measured) ** 2)
    slack = 100.0 * float(tol)

    # The certificate integrates the closed form to within the action's tolerance.
    unsegmented, u1 = _seed(alg, specs, 1, [k3])
    certificate = unsegmented.certify(unsegmented.layout.reported_of(u1))
    assert certificate.accepted
    assert certificate.objective == pytest.approx(closed, rel=slack)

    # So do the seeded segments: the rung is faithful. Since the sixth review a knot holds
    # log10(state + KNOT_OFFSET), so A and B, exactly 0, sit at log10(KNOT_OFFSET) and decode
    # to an exact 0; there is no floor check left to skip the rung.
    stage, u = _seed(alg, specs, n_segments, [k3])
    experiment = stage.experiments[0]
    for segment in range(1, experiment.grid.n_segments):
        knot = stage._knot_state(u, experiment, segment)
        assert knot['A()'] == 0.0 and knot['B()'] == 0.0              # exactly, at every knot
    assert stage.objective_at(u).value == pytest.approx(closed, rel=slack)

    # The branch's check skips it.
    try:
        _seed(alg, specs, n_segments, [k3])
    except StageSkipped as skip:
        pytest.fail('a rung the floor cannot change was skipped: %s' % skip.reason)


@pytest.mark.bngsim
@needs_sensitivities
def test_solver_noise_inside_the_actions_atol_is_not_a_negative_state(tmp_path):
    """The same model at ``k3 = 2.9`` and ``atol = rtol = 1e-4``. At the knot at t = 6 the
    closed form is ``D = e^-17.4 = 2.8e-8``: positive, and far inside the action's own absolute
    tolerance, so the integrator is entitled to return anything within 1e-4 of it. CVODE
    returns -4.3e-8. ``NEGATIVE_KNOT_TOLERANCE`` is 1e-8 of the state's scale whatever the
    action's ``atol`` is, so the branch reads that as a state the trajectory really takes below
    zero and skips the rung; a species that has decayed away is the ordinary case."""
    alg, specs, _times, _measured = _decoupled(tmp_path, '1e-4')
    k3, knot = 2.9, 6.0
    assert 0.0 < np.exp(-k3 * knot) < 1e-4           # the closed form: positive, below atol
    try:
        _seed(alg, specs, 2, [k3])
    except StageSkipped as skip:
        pytest.fail('solver noise inside atol = 1e-4 was read as a negative state: %s'
                    % skip.reason)


# ---------------------------------------------------------------------------
# FINDING: the fidelity check's absolute tolerance does not know the model's units
# ---------------------------------------------------------------------------

_AUTOCATALYST = """begin model
begin parameters
  k   %(k)r
end parameters
begin molecule types
  X()
  F()
end molecule types
begin seed species
  X()  0
  F()  %(pool)r
end seed species
begin observables
  Molecules Xtot X()
end observables
begin reaction rules
  X() + F() -> X() + X()  k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc",atol=>1e-30,rtol=>1e-10})
end actions
"""


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('pool', [1.0, 1e-3, 1e-6, 1e-9])
def test_an_unseeded_autocatalyst_is_not_kept_in_smaller_units(tmp_path, pool):
    """The third review's ``X + F -> 2 X`` with no ``X`` to start from, with the pool ``F`` on
    four scales and ``k`` scaled so that ``k F = 10`` on each: the same model in molar,
    millimolar, micromolar and nanomolar. ``X`` is 0 for ever, so against flat-zero data the
    series scores exactly 0.

    Restarted at the knot at t = 5 from ``STATE_FLOOR = 1e-12``, ``X`` follows the logistic
    ``X = T / (1 + (T/1e-12 - 1) e^(-k T (t - 5)))`` with ``T = F + 1e-12``, and reaches the
    whole pool before t = 10. That is the closed form of what the two-segment rung scores, and
    the test checks the rung against it whenever the rung is kept.

    The branch skips the rung at ``F = 1`` and ``1e-3``. At ``F = 1e-6`` and ``1e-9`` the same
    regrowth, to the same fraction of the pool, scores 2e-12 and 2e-18, both below
    ``SEED_FIDELITY_ATOL = 1e-9``, and the rung is kept: the fix for the third review's finding
    holds in the units that review wrote it in."""
    H.require_bng2pl()
    k = 10.0 / pool
    model = Path(tmp_path) / 'auto.bngl'
    model.write_text(_AUTOCATALYST % {'k': k, 'pool': pool})
    times = np.arange(0.0, 10.5, 1.0)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, _exp_file(tmp_path / 'tc.exp', times,
                                                       {'Xtot': np.zeros_like(times)})),
                 'job_type = ms', 'objective = sos',
                 'uniform_var = k %r %r' % (0.1 / pool, 20.0 / pool))
    alg, specs = _ms_specs(conf)
    try:
        stage, u = _seed(alg, specs, 2, [k])
    except StageSkipped as skip:
        assert 'knot' in skip.reason
        return

    # What a floor of 1e-12 would regrow to (the defect this test was written for). Since the
    # sixth review the knot holds an exact 0, so the kept rung must score the series' 0.
    floor = shooting_problem.STATE_FLOOR
    total = pool + floor
    after = times[times >= 5.0]
    regrown = total / (1.0 + (total / floor - 1.0) * np.exp(-k * total * (after - 5.0)))
    segmented = stage.objective_at(u).value

    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.accepted and certificate.objective == pytest.approx(0.0, abs=1e-30)
    assert segmented <= 1e-6 * pool ** 2, (
        'the series scores 0 and the kept rung scores %.3g, which is X regrown from the floor '
        'to %.3g of a pool of %g' % (segmented, regrown[-1], pool))
