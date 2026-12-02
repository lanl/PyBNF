"""Seventh independent review of the ``fix/ms-batch`` branch (at a9454539).

The sixth round's commit changed what a knot coordinate means: ``u`` now holds the state
``10**u - KNOT_OFFSET`` (1e-12), so an exact 0 is representable, and the floor-amplification
check is gone. The tests here ask whether every reader of a knot coordinate agrees with that,
and what the offset costs. Every expected number is a closed form evaluated with numpy,
``scipy.linalg.expm`` of the model's rate matrix written out by hand, or scipy's least squares
on a closed form; none is PyBNF's own output, and none is a finite difference of it (a knot
that holds 0 has a chain factor of ``ln(10) * 1e-12``, far below the integrator's noise in any
difference quotient, so only a closed form can check those columns).

Pass on the branch (coverage the branch did not have):

* the decode, the continuity residual, both continuity Jacobian blocks and the objective's
  gradient with respect to a knot, each against the closed form, at states of order one, at
  states of order 1e-9 (a model in molar units at nanomolar levels) and at states that are
  exactly 0;
* the lowest corner of a zero knot's box is a state below zero (``1e-13 - 1e-12``), and the
  ``.net`` backend integrates from it: the segment ends at the closed form;
* a whole ladder on a model that amplifies (a logistic autocatalyst) with a zero-dose control
  lands on scipy's optimum, with every rung run.

Expected to fail on the branch, and marked so (a limitation of the offset, not a wrong result):

* the offset is an absolute 1e-12 in the model's own units, so the same fit written in units
  1e15 times smaller (femtomolar levels in molar units) is no longer the same search: the
  segmented rungs end at the penalty ceiling where the unit-scale fit's rungs converge. The
  reported fit is still scipy's optimum, because the last rung is the ordinary problem.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.shooting import seed_stage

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


# ---------------------------------------------------------------------------
# Every reader of a knot coordinate, against the closed form (passes)
# ---------------------------------------------------------------------------

_LINEAR = """begin model
begin parameters
  k1 0.5
  k2 0.2
  kz 0.7
  A0 %(scale)r
end parameters
begin molecule types
  A()
  B()
  Z()
  W()
end molecule types
begin seed species
  A() A0
  Z() 0
end seed species
begin observables
  Molecules Btot B()
  Molecules Wtot W()
end observables
begin reaction rules
  A() -> B() k1
  B() -> 0 k2
  Z() -> W() kz
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>8,n_steps=>16,atol=>%(atol)r,rtol=>1e-10,suffix=>"tc"})
end actions
"""

_ORDER = ('A()', 'B()', 'Z()', 'W()')
_TIMES = np.linspace(0.0, 8.0, 17)
_KNOTS = (2.0, 4.0, 6.0)


def _rate_matrix(k1, k2, kz):
    """``d/dt (A, B, Z, W)`` of ``A -> B`` at k1, ``B -> 0`` at k2, ``Z -> W`` at kz."""
    return np.array([[-k1, 0.0, 0.0, 0.0],
                     [k1, -k2, 0.0, 0.0],
                     [0.0, 0.0, -kz, 0.0],
                     [0.0, 0.0, kz, 0.0]])


def _linear_stage(tmp_path, scale):
    model = Path(tmp_path) / 'lin.bngl'
    model.write_text(_LINEAR % {'scale': scale, 'atol': scale * 1e-14})
    true = _rate_matrix(0.5, 0.2, 0.7)
    start = np.array([scale, 0.0, 0.0, 0.0])
    b_true = np.array([(expm(true * t) @ start)[1] for t in _TIMES])
    data = {'Btot': b_true * (1.0 + 0.02 * np.sin(5.0 * _TIMES)),
            'Wtot': np.full(_TIMES.size, 0.01 * scale)}
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, _exp_file(Path(tmp_path) / 'tc.exp', _TIMES, data)),
                 'objective = sos', 'job_type = ms', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3', 'uniform_var = kz 0.05 3')
    alg, specs = _ms_specs(conf)
    stage, u = _seed(alg, specs, 4, [0.8, 0.3, 0.6])
    return stage, u, data, start


def _index(stage, knot, state):
    return stage.layout.names.index('tc@%s::%s' % (knot, state))


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('scale', [1.0, 1e-9])
def test_every_reader_of_a_knot_agrees_with_the_closed_form(tmp_path, scale):
    """``A -> B -> 0`` from ``A = scale``, and an unreachable pair ``Z -> W`` that stays at
    exactly 0, cut at t = 2, 4, 6. The model is linear, so with ``M`` its rate matrix the state
    at time t is ``expm(M t) y0`` and ``d(end)/d(start)`` over a span ``dt`` is ``expm(M dt)``.

    With ``s`` a knot's state and ``c = ln(10) (s + 1e-12)`` the chain factor of its coordinate:

    * the decode gives ``s``, and exactly 0.0 for Z and W;
    * the segmented objective is ``0.5 sum (prediction - data)^2`` of the continuous series;
    * with the first knot's states doubled the defect at that knot is ``-s_1``; the model being
      linear, the segment from it ends at ``2 s_2``, so the defect at the second knot is
      ``+s_2``; and the third is untouched, 0;
    * the continuity Jacobian's block of knot j+1 with respect to knot j is
      ``expm(M dt) diag(c_j)``, and with respect to its own knot ``-diag(c_{j+1})``;
    * the objective's gradient with respect to knot j is
      ``c_j * sum_t r(t)^T [expm(M (t - t_j))]_{observed rows}`` over the rows its segment owns.

    The Z and W columns are of order 1e-12 and are checked against the closed form to a
    relative 1e-6: a difference quotient cannot see them."""
    H.require_bng2pl()
    stage, u, data, start = _linear_stage(tmp_path, scale)
    experiment = stage.experiments[0]
    assert tuple(sorted(experiment.state_names)) == tuple(sorted(_ORDER))
    matrix = _rate_matrix(0.8, 0.3, 0.6)
    truth = {knot: expm(matrix * knot) @ start for knot in _KNOTS}
    labels = dict(zip(_KNOTS, ('1/4', '1/2', '3/4')))
    # Each state's knot offset, KNOT_OFFSET of its scale (since the seventh review: it was an
    # absolute 1e-12 when this test was written).
    by_name = dict(zip(experiment.state_names, stage._offsets[experiment.key]))
    offsets = np.array([by_name[state] for state in _ORDER])

    # The decode.
    for segment, knot in enumerate(_KNOTS, start=1):
        decoded = stage._knot_state(u, experiment, segment)
        for i, state in enumerate(_ORDER):
            if state in ('Z()', 'W()'):
                assert decoded[state] == 0.0
            else:
                assert decoded[state] == pytest.approx(truth[knot][i], rel=1e-7)

    # The segmented objective, at the seeded (continuous) point.
    predicted = np.array([expm(matrix * t) @ start for t in _TIMES])
    by_hand = 0.5 * (np.sum((predicted[:, 1] - data['Btot']) ** 2)
                     + np.sum((predicted[:, 3] - data['Wtot']) ** 2))
    local = stage.objective_at(u)
    assert local.value == pytest.approx(by_hand, rel=1e-7)

    # The continuity Jacobian's two blocks, at the seeded point.
    equality = stage.equality_at(u)
    jacobian = equality.jacobian.to_dense()
    names = list(stage.constraint_names)
    step = _KNOTS[1] - _KNOTS[0]
    transition = expm(matrix * step)
    for previous, knot in zip(_KNOTS[:-1], _KNOTS[1:]):
        rows = [names.index('tc@%s::%s' % (labels[knot], state)) for state in _ORDER]
        own = [_index(stage, labels[previous], state) for state in _ORDER]
        nxt = [_index(stage, labels[knot], state) for state in _ORDER]
        chain_own = np.log(10.0) * (truth[previous] + offsets)
        chain_next = np.log(10.0) * (truth[knot] + offsets)
        expected = transition * chain_own[np.newaxis, :]
        got = jacobian[np.ix_(rows, own)]
        assert got == pytest.approx(expected, rel=1e-6, abs=1e-9 * np.abs(expected).max())
        # The zero states' columns on their own scale: of order their offset, and not noise.
        for column, state in enumerate(_ORDER):
            if state in ('Z()', 'W()'):
                assert np.abs(expected[:, column]).max() == pytest.approx(
                    np.log(10.0) * offsets[column], rel=0.8)
                assert got[:, column] == pytest.approx(
                    expected[:, column], rel=1e-6, abs=1e-6 * np.abs(expected[:, column]).max())
        assert jacobian[np.ix_(rows, nxt)] == pytest.approx(-np.diag(chain_next), rel=1e-6)

    # The objective's gradient with respect to each knot, zero states included.
    observed = {1: 'Btot', 3: 'Wtot'}
    segment_end = dict(zip(_KNOTS, _KNOTS[1:] + (np.inf,)))
    for knot in _KNOTS:
        owned = [(row, t) for row, t in enumerate(_TIMES) if knot <= t < segment_end[knot]
                 or (np.isinf(segment_end[knot]) and t == _TIMES[-1])]
        by_state = np.zeros(4)
        for row, t in owned:
            sensitivity = expm(matrix * (t - knot))
            for index, column in observed.items():
                residual = predicted[row, index] - data[column][row]
                by_state += residual * sensitivity[index, :]
        expected = np.log(10.0) * (truth[knot] + offsets) * by_state
        for i, state in enumerate(_ORDER):
            got = local.gradient[_index(stage, labels[knot], state)]
            assert got == pytest.approx(expected[i], rel=1e-5, abs=1e-7 * np.abs(expected).max()
                                        if state in ('A()', 'B()') else 1e-6 * abs(expected[i]))

    # The residual: the first knot's states doubled.
    doubled = u.copy()
    for i, state in enumerate(_ORDER):
        doubled[_index(stage, '1/4', state)] = np.log10(2.0 * truth[2.0][i] + offsets[i])
    residual = stage.equality_at(doubled).residual
    for knot in _KNOTS:
        for i, state in enumerate(_ORDER):
            value = residual[names.index('tc@%s::%s' % (labels[knot], state))]
            expected = {2.0: -truth[2.0][i], 4.0: truth[4.0][i], 6.0: 0.0}[knot]
            assert value == pytest.approx(expected, rel=1e-6, abs=1e-7 * scale)


@pytest.mark.bngsim
@needs_sensitivities
def test_the_lowest_corner_of_a_zero_knots_box_is_a_state_the_backend_integrates(tmp_path):
    """A knot seeded at 0 gets the box ``[-13, ...]``, and ``10**-13 - 1e-12 = -9e-13``: the
    search may hand the backend a start state below zero. With Z and W at the first knot both
    put there, ``Z -> W`` at kz = 0.6 over the 2 time units to the next knot ends at
    ``Z = z0 e^(-1.2)`` and ``W = w0 + z0 (1 - e^(-1.2))``: the segment integrates, and from
    the state it was given. (bngsim refuses nothing here; a backend that clamped a negative
    start to 0, or failed the segment, would show as a defect of the wrong size.)"""
    H.require_bng2pl()
    stage, u, _data, _start = _linear_stage(tmp_path, 1.0)
    experiment = stage.experiments[0]
    lower = stage.layout.lower
    pushed = u.copy()
    # Since the seventh review the offset is KNOT_OFFSET of the state's scale, so the corner is
    # -0.9 of that offset rather than -9e-13; Z and W share one scale (the floored one).
    by_name = dict(zip(experiment.state_names, stage._offsets[experiment.key]))
    assert by_name['Z()'] == by_name['W()']
    offset = by_name['Z()']
    for state in ('Z()', 'W()'):
        index = _index(stage, '1/4', state)
        assert u[index] == pytest.approx(np.log10(offset), abs=1e-12)
        assert lower[index] == pytest.approx(np.log10(offset) - 1.0, abs=1e-12)
        pushed[index] = lower[index]
    low = 0.1 * offset - offset
    assert low == pytest.approx(-0.9 * offset, rel=1e-12)

    assert np.isfinite(stage.objective_at(pushed).value)
    names = list(stage.constraint_names)
    residual = stage.equality_at(pushed).residual
    # The defect at the second knot is (end of the segment from the pushed knot) - 0.
    z_end = residual[names.index('tc@1/2::Z()')]
    w_end = residual[names.index('tc@1/2::W()')]
    assert z_end == pytest.approx(low * np.exp(-1.2), rel=1e-4)
    assert w_end == pytest.approx(low + low * (1.0 - np.exp(-1.2)), rel=1e-4)


# ---------------------------------------------------------------------------
# A whole ladder on a model that amplifies, with a zero-dose control (passes)
# ---------------------------------------------------------------------------

_LOGISTIC = """begin model
begin parameters
  X0  0.01
  kg  0.6
  k3  0.3
end parameters
begin molecule types
  X()
  S()
  D()
end molecule types
begin seed species
  X()  X0
  S()  1
  D()  1
end seed species
begin observables
  Molecules Xtot X()
  Molecules Dtot D()
end observables
begin reaction rules
  X() + S() -> X() + X()  kg
  D() -> 0    k3
end reaction rules
end model
"""


def _logistic(t, kg, x0):
    """``X(t)`` of ``X + S -> 2 X`` at kg from ``X = x0``, ``S = 1``: with ``T = x0 + 1`` the
    total, ``X' = kg X (T - X)``, so ``X = T / (1 + (T - x0)/x0 e^(-kg T t))``; 0 for ever from
    ``x0 = 0``."""
    t = np.asarray(t, dtype=float)
    if x0 == 0.0:
        return np.zeros_like(t)
    total = x0 + 1.0
    return total / (1.0 + (total - x0) / x0 * np.exp(-kg * total * t))


@pytest.mark.bngsim
@needs_sensitivities
def test_ms_fits_an_autocatalyst_with_a_zero_dose_control_to_scipys_optimum(tmp_path,
                                                                             monkeypatch):
    """The model the floor was removed for, fitted end to end: ``X + S -> 2 X`` amplifies any
    seed of X by ``e^(kg dt)`` over a segment, and the control (X0 = 0 by a ``condition:``)
    holds X at exactly 0, so each of its knots holds a 0 the model would regrow from if a
    floor were written in its place. ``D -> 0`` at k3 is scored in both experiments.

    The oracle is scipy's least squares on the closed forms (the logistic above, 0 for the
    control, ``e^(-k3 t)``) over all 124 residuals. The seeded four-segment rung holds an
    exact 0.0 for X at every knot of the control and scores the closed form's sum of squares;
    the whole 4-2-1 ladder then runs from each of two starts, with no rung skipped, and the
    run reports scipy's optimum."""
    H.require_bng2pl()
    H.install(monkeypatch)
    model = Path(tmp_path) / 'logistic.bngl'
    model.write_text(_LOGISTIC)
    rng = np.random.default_rng(5)
    t = np.linspace(0.0, 30.0, 31)
    dosed = {'Xtot': _logistic(t, 0.6, 0.01) + rng.normal(0.0, 0.02, t.size),
             'Dtot': np.exp(-0.3 * t) + rng.normal(0.0, 0.02, t.size)}
    ctrl = {'Xtot': rng.normal(0.0, 0.02, t.size),
            'Dtot': np.exp(-0.3 * t) + rng.normal(0.0, 0.02, t.size)}

    def residuals(point):
        kg, k3 = point
        return np.concatenate([
            _logistic(t, kg, 0.01) - dosed['Xtot'], np.exp(-k3 * t) - dosed['Dtot'],
            np.zeros_like(t) - ctrl['Xtot'], np.exp(-k3 * t) - ctrl['Dtot']])

    oracle = least_squares(residuals, [0.5, 0.25], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert len(oracle.fun) == 124

    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos',
                 'uniform_var = kg 0.05 3', 'uniform_var = k3 0.05 3',
                 'condition: nodose, perturbations: X0 = 0',
                 'experiment: dosed, data: %s' % _exp_file(tmp_path / 'dosed.exp', t, dosed),
                 'experiment: ctrl, condition: nodose, data: %s'
                 % _exp_file(tmp_path / 'ctrl.exp', t, ctrl),
                 'population_size = 2', 'max_iterations = 60', 'random_seed = 11')
    alg = H.build(conf, 'ms')

    # The seeded rung: an exact zero at every knot of the control, and the series' own score.
    alg._setup_gradient_path()
    stage, u = _seed(alg, alg._build_specs(), 4, [0.8, 0.4])
    control = [e for e in stage.experiments if 'ctrl' in e.key[1]]
    assert len(control) == 1
    for segment in (1, 2, 3):
        assert stage._knot_state(u, control[0], segment)['X()'] == 0.0
    assert stage.objective_at(u).value == pytest.approx(
        0.5 * np.sum(residuals([0.8, 0.4]) ** 2), rel=1e-5)
    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)

    H.drive(alg)
    best = H.best_params(alg, ['kg', 'k3'])
    assert [best['kg'], best['k3']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-7)
    assert len(alg.homotopies) == 2
    for result in alg.homotopies:
        assert [s.name for s in result.stages] == ['m=4', 'm=2', 'm=1']
        assert not result.skipped


# ---------------------------------------------------------------------------
# The offset is in the model's own units (FINDING, low: the reported fit is right)
# ---------------------------------------------------------------------------

_AB = """begin model
begin parameters
  k1 0.5
  k2 0.2
  A0 %(scale)r
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
end seed species
begin observables
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B() k1
  B() -> 0 k2
end reaction rules
end model
"""


def _b_of_t(t, k1, k2, a0):
    t = np.asarray(t, dtype=float)
    return a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


def _fit_in_units(tmp_path, monkeypatch, scale):
    """``A -> B -> 0`` from ``A = scale``, ``B`` measured with a standard deviation of 3% of
    ``scale``, fitted by chi-square. Every residual is a ratio to ``scale``, so the fit is the
    same problem in any units: same objective values, same optimum, same search."""
    H.require_bng2pl()
    H.install(monkeypatch)
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB % {'scale': scale})
    t = np.linspace(0.0, 8.0, 17)
    rng = np.random.default_rng(3)
    measured = _b_of_t(t, 0.5, 0.2, scale) * (1.0 + 0.03 * rng.normal(size=t.size))
    sd = np.full(t.size, 0.03 * scale)
    oracle = least_squares(lambda p: (_b_of_t(t, p[0], p[1], scale) - measured) / sd, [1.5, 1.0],
                           bounds=([0.05, 0.05], [3.0, 3.0]), x_scale='jac',
                           xtol=1e-15, ftol=1e-15, gtol=1e-15)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = chi_sq',
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3', 'max_iterations = 50',
                 'experiment: tc, data: %s' % _exp_file(
                     tmp_path / 'tc.exp', t, {'Btot': measured, 'Btot_SD': sd}))
    alg = H.build(conf, 'ms')
    H.drive(alg)
    return alg, oracle


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('scale', [1.0, 1e-9, 1e-15])
def test_ms_reports_scipys_optimum_whatever_units_the_model_is_in(tmp_path, monkeypatch, scale):
    """The reported fit is scipy's weighted least-squares optimum on the closed form at unit
    scale, at nanomolar levels in molar units, and at femtomolar levels: the last rung of the
    ladder is the ordinary problem, which knows nothing of the offset."""
    alg, oracle = _fit_in_units(tmp_path, monkeypatch, scale)
    best = H.best_params(alg, ['k1', 'k2'])
    assert [best['k1'], best['k2']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(oracle.cost, rel=1e-6)


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('scale', [
    1.0, 1e-9,
    pytest.param(1e-15, marks=pytest.mark.xfail(
        strict=True,
        reason='since the seventh review the knot offset and scale floor are relative, and m=2 '
               'converges; m=4 still stalls at optimality 2e-3 because bngsim\'s default '
               'absolute tolerance (a 1e-8 ceiling) leaves sensitivities of order 1e-15 '
               'inaccurate. With atol scaled to the model both rungs converge '
               '(test_the_segmented_rungs_converge_in_femtomolar_units_with_a_scaled_atol), '
               'and an edition-2 BNGL experiment cannot set atol (#971)'))])
def test_the_segmented_rungs_do_not_depend_on_the_models_units(tmp_path, monkeypatch, scale):
    """The same fit in three unit systems. Chi-square with a standard deviation proportional
    to the scale makes the problem identical in each, so what the ladder does should be too:
    at unit scale (and at 1e-9) each of the three rungs converges."""
    alg, _oracle = _fit_in_units(tmp_path, monkeypatch, scale)
    stages = alg.homotopies[0].stages
    assert [s.name for s in stages] == ['m=4', 'm=2', 'm=1']
    assert [s.name for s in stages[:2] if not s.outer.converged] == []


@pytest.mark.bngsim
@needs_sensitivities
def test_the_segmented_rungs_converge_in_femtomolar_units_with_a_scaled_atol(tmp_path,
                                                                             monkeypatch):
    """The 1e-15 case above, through a legacy model line whose action sets ``atol`` to 1e-14 of
    the model's scale: with the integrator's absolute tolerance in the model's units too, the
    m = 4 and m = 2 rungs converge as they do at unit scale, so the transcription itself is
    unit-free. Added with the seventh review's fix."""
    H.require_bng2pl()
    H.install(monkeypatch)
    scale = 1e-15
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text((_AB % {'scale': scale}) + (
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_end=>8,n_steps=>16,suffix=>"tc",atol=>%r})\n'
        'end actions\n' % (scale * 1e-14)))
    t = np.linspace(0.0, 8.0, 17)
    rng = np.random.default_rng(3)
    measured = _b_of_t(t, 0.5, 0.2, scale) * (1.0 + 0.03 * rng.normal(size=t.size))
    sd = np.full(t.size, 0.03 * scale)
    oracle = least_squares(lambda p: (_b_of_t(t, p[0], p[1], scale) - measured) / sd, [1.5, 1.0],
                           bounds=([0.05, 0.05], [3.0, 3.0]), x_scale='jac',
                           xtol=1e-15, ftol=1e-15, gtol=1e-15)
    exp = _exp_file(tmp_path / 'tc.exp', t, {'Btot': measured, 'Btot_SD': sd})
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = chi_sq',
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3', 'max_iterations = 50')
    alg = H.build(conf, 'ms')
    H.drive(alg)
    stages = alg.homotopies[0].stages
    assert [s.name for s in stages[:2] if not s.outer.converged] == []
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)
