"""Tenth independent review of the ``fix/ms-batch`` branch (at 41ea8abf).

The ninth round's commit gave each rung of the ladder its own knot offsets again, carries a
knot between rungs as the state it holds (``MultipleShootingProblem.carried_from``), and ends
a run in which no start certified a fit with an error (``_refuse_no_certified_fit``). These
tests attack both from the sides that commit's own tests do not reach.

Every expected number is a closed form evaluated with numpy, or scipy's least squares on that
closed form; none is PyBNF's own output.

Fails at 41ea8abf (FINDING, predates the branch):

* two models whose scored outputs share a suffix. ``gntr`` fits them; ``ms`` names each knot
  ``<suffix>@<fraction>`` without the model, so the two experiments' blocks collide and the run
  ends, after it has started, on the layout's internal "Duplicate internal variable block name
  'tc@1/4'" (``test_two_models_whose_outputs_share_a_suffix_are_fitted``).

Pass at 41ea8abf (controls and siblings):

* a fit whose start blows up in finite time under single shooting: the first certifications
  are rejected, a later one is accepted, the run is not refused, and the fit is scipy's;
* eight starts over a box most of which blows up inside the first segment: the starts that
  certify nothing do not refuse the run, the one that certifies reports scipy's fit, and the
  per-start table says which is which;
* the same box from its centre alone: refused, with the simulator's reason;
* the **SBML sibling** of the commit's own refusal test (which is ``.net`` only);
* ``refine_method = ms`` after a search that found a fit, on a model ``ms`` cannot evaluate:
  refused under the refiner's name, with the search's fit left in the trajectory;
* a knot carried across a **skipped** rung, between rungs whose offsets differ by nine decades,
  holds the state the last rung that ran held, and the rung it lands on scores the closed form
  of its two segments there;
* a carried state just inside the next rung's box is kept, and one just outside keeps the seed;
* a ladder whose segmented rungs each end holding knots their next rung's trajectory does not
  reach (the fit moves a state's scale twenty-four decades inside one rung) still reports
  scipy's optimum.
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.shooting import seed_stage
from pybnf.shooting.problem import _knot_value
from pybnf.transcription import StageSkipped, run_homotopy
from pybnf.transcription.outer import InnerOutcome

from . import recovery_harness as H

needs_sensitivities = [
    pytest.mark.bngsim,
    pytest.mark.skipif(not BNGSIM_HAS_OUTPUT_SENS,
                       reason='needs a bngsim build with the output_sensitivities feature'),
]


def _end_to_end(fn):
    for mark in needs_sensitivities:
        fn = mark(fn)
    return fn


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


def _fit(conf, monkeypatch, fit_type='ms'):
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, fit_type)
    H.drive(alg)
    return alg


# ---------------------------------------------------------------------------
# A run is refused only when no start certified anything
# ---------------------------------------------------------------------------

_BLOW_UP = """begin model
begin parameters
  b 0.2
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 1
end seed species
begin observables
  Molecules Xtot X()
end observables
begin reaction rules
  X() + X() -> X() + X() + X() b
end reaction rules
end model
"""

_BLOW_T = np.linspace(0.25, 4.0, 16)


def _blow_up(t, b):
    """``X + X -> 3 X`` at ``b`` from ``X(0) = 1``: ``X' = (b / 2) X^2`` (one pair in two per
    unit of ``b``), so ``X(t) = 1 / (1 - b t / 2)``, which leaves every bound at ``t = 2 / b``."""
    return 1.0 / (1.0 - b * np.asarray(t, dtype=float) / 2.0)


def _blow_up_fit(tmp_path, upper, *lines):
    """The configuration, and scipy's fit of the closed form over the part of the box whose
    trajectory is finite over the data (``b < 0.5``)."""
    model = Path(tmp_path) / 'blow.bngl'
    model.write_text(_BLOW_UP)
    rng = np.random.default_rng(2)
    measured = _blow_up(_BLOW_T, 0.2) * (1.0 + 0.01 * rng.normal(size=_BLOW_T.size))
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'experiment: tc, data: %s' % _exp_file(Path(tmp_path) / 'tc.exp', _BLOW_T,
                                                        {'Xtot': measured}),
                 'job_type = ms', 'objective = sos', 'uniform_var = b 0.01 %r' % upper,
                 'random_seed = 4', *lines)
    oracle = least_squares(lambda q: _blow_up(_BLOW_T, q[0]) - measured, [0.2],
                           bounds=([0.01], [0.49]), xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return conf, float(oracle.x[0]), 0.5 * float(np.sum(oracle.fun ** 2))


@_end_to_end
def test_a_start_that_blows_up_under_single_shooting_is_fitted_not_refused(tmp_path,
                                                                             monkeypatch):
    """The default start is the centre of ``uniform_var = b 0.01 2``, b = 1.005, where the
    closed form leaves every bound at t = 2 / b = 1.99, half way through the data: the
    ordinary simulation fails there (``gntr`` from this start ends with the simulator's error).
    The four segments of one time unit each do integrate, and the rung moves b into b < 0.5.
    With one inner iteration per outer one the first outer iterate is still at a b whose
    ordinary simulation fails, so its certification is rejected (and records the simulator's
    failure, which is what the new refusal reports); later iterates certify. The run must not
    be refused for the early rejection, and its fit is scipy's on the closed form."""
    conf, b_fit, optimum = _blow_up_fit(tmp_path, 2.0, 'ms_inner_iterations = 1',
                                        'max_iterations = 60')
    assert 2.0 / 1.005 < _BLOW_T[-1]        # the start's own blow-up is inside the data
    alg = _fit(conf, monkeypatch)
    result, = alg.homotopies
    first = result.stages[0].outer.iterates[0]
    # The closed form says whether an iterate's ordinary simulation exists: 2 / b > 4.
    assert 2.0 / first.reported[0] < _BLOW_T[-1]
    assert not first.certificate.accepted
    for stage in result.stages:
        for iterate in stage.outer.iterates:
            assert bool(iterate.certificate.accepted) == (2.0 / iterate.reported[0]
                                                          > _BLOW_T[-1])
    assert result.best is not None
    assert [stage.name for stage in result.stages] == ['m=4', 'm=2', 'm=1']
    assert alg.trajectory.best_score() == pytest.approx(optimum, rel=1e-5)
    assert alg.trajectory.best_fit()['b'] == pytest.approx(b_fit, rel=1e-5)


@_end_to_end
def test_starts_that_certify_nothing_do_not_refuse_a_run_another_start_fitted(tmp_path,
                                                                                monkeypatch):
    """Over ``uniform_var = b 0.01 10`` a start with b > 2 blows up inside its own first
    segment (t = 2 / b < 1), so nothing at it can be evaluated and it certifies nothing. Eight
    starts: those are listed with no fit, the run is not refused because another start
    certified, and the reported fit is scipy's."""
    conf, b_fit, optimum = _blow_up_fit(tmp_path, 10.0, 'population_size = 8')
    alg = _fit(conf, monkeypatch)
    assert len(alg.homotopies) == 8
    starts = [alg._param_vec(pset)[0] for pset in alg.start_psets]
    nothing = [result.best is None for result in alg.homotopies]
    assert any(nothing) and not all(nothing)
    for b_start, result in zip(starts, alg.homotopies):
        if b_start > 2.0:
            # Closed form: the first segment ends at t = 1 and the state is gone by 2 / b.
            assert result.best is None, b_start
            assert result.stop_reason == 'inner_failed'
    rows = {row.start: row for row in alg.multistart_records()}
    for index, result in enumerate(alg.homotopies, start=1):
        if result.best is None:
            assert rows[index].objective == np.inf
    assert alg.trajectory.best_score() == pytest.approx(optimum, rel=1e-5)
    assert alg.trajectory.best_fit()['b'] == pytest.approx(b_fit, rel=1e-5)


@_end_to_end
def test_one_start_that_blows_up_inside_its_first_segment_is_refused_with_the_reason(
        tmp_path, monkeypatch):
    """The same box from its centre alone, b = 5.005: the state leaves every bound at
    t = 2 / b = 0.3996, inside the first of four segments. No point of the run can be
    evaluated, so there is no fit; the run must end with an error naming that, not with
    "Fitting complete"."""
    conf, _b_fit, _optimum = _blow_up_fit(tmp_path, 10.0)
    assert 2.0 / 5.005 < 1.0
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, 'ms')
    with pytest.raises(PybnfError) as raised:
        H.drive(alg)
    message = str(raised.value)
    assert 'job_type = ms certified no fit' in message
    assert 'Start 1:' in message
    assert 'CVODE' in message or 'non-finite' in message, message
    assert len(alg.trajectory) == 0


_ROOT_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="root">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="L" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="R" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
      <species id="Rp" compartment="c" initialConcentration="0" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="1" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="act" reversible="false" fast="false">
        <listOfReactants><speciesReference species="R" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="Rp" stoichiometry="1" constant="true"/></listOfProducts>
        <listOfModifiers><modifierSpeciesReference species="L"/></listOfModifiers>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>k</ci><apply><power/><ci>L</ci><cn>0.5</cn></apply><ci>R</ci></apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


@_end_to_end
def test_the_sbml_path_also_ends_with_the_simulators_reason(tmp_path, monkeypatch):
    """The SBML sibling of the commit's own refusal test, which is ``.net`` only: ``R -> Rp``
    at ``k L^0.5 R`` with ``L = 0``. The rate is 0 and ``Rp`` stays 0, but the derivative in
    ``L`` is infinite, so no segment's sensitivities can be computed anywhere. ``ms`` must end
    with the reason on this backend too."""
    xml = Path(tmp_path) / 'root.xml'
    xml.write_text(_ROOT_SBML)
    times = np.linspace(0.0, 4.0, 9)
    conf = _load(tmp_path, 'edition = 2', 'sbml_backend = bngsim', 'model: %s' % xml,
                 'experiment: tc, data: %s' % _exp_file(Path(tmp_path) / 'tc.exp', times,
                                                        {'Rp': np.zeros(times.size)}),
                 'job_type = ms', 'objective = sos', 'uniform_var = k 0.1 10')
    H.install(monkeypatch)
    alg = H.build(conf, 'ms')
    with pytest.raises(PybnfError) as raised:
        H.drive(alg)
    message = str(raised.value)
    assert 'job_type = ms certified no fit' in message
    assert 'CVODE' in message or 'sensitivit' in message, message
    assert len(alg.trajectory) == 0


_ROOT_NET = """begin model
begin parameters
  k  1.0
end parameters
begin molecule types
  L()
  R()
  Rp()
end molecule types
begin seed species
  L()  0
  R()  1
end seed species
begin observables
  Molecules Rptot Rp()
  Molecules Ltot L()
end observables
begin functions
  act() = k * Ltot^0.5
end functions
begin reaction rules
  R() -> Rp()  act()
end reaction rules
end model
"""


@_end_to_end
def test_an_ms_refine_that_certifies_nothing_is_refused_and_keeps_the_searchs_fit(
        tmp_path, monkeypatch):
    """``refine = 1, refine_method = ms`` after a search, on the ``k L^0.5`` model at
    ``L = 0``. A search needs no sensitivities: ``Rp`` is identically 0 and so are the data, so
    every point it tries scores exactly 0. The refine cannot evaluate a single point. It must
    say so under the refiner's own name, and the search's fit must still be the trajectory's
    best: the refusal is of the refine, not of the fit already found."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'root.bngl'
    model.write_text(_ROOT_NET)
    times = np.linspace(0.0, 4.0, 9)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'experiment: tc, data: %s' % _exp_file(Path(tmp_path) / 'tc.exp', times,
                                                        {'Rptot': np.zeros(times.size)}),
                 'job_type = de', 'refine = 1', 'refine_method = ms', 'objective = sos',
                 'uniform_var = k 0.1 10', 'population_size = 4', 'max_iterations = 2',
                 'random_seed = 1')
    H.install(monkeypatch)
    search = H.build(conf, 'de')
    H.drive(search)
    found = len(search.trajectory)
    assert found > 0 and search.trajectory.best_score() == 0.0      # the closed form: Rp = 0
    with pytest.raises(PybnfError) as raised:
        H.refine(search, conf)
    message = str(raised.value)
    assert 'refine_method = ms certified no fit' in message
    assert 'job_type = ms' not in message
    assert len(search.trajectory) == found and search.trajectory.best_score() == 0.0


# ---------------------------------------------------------------------------
# What a rung starts from
# ---------------------------------------------------------------------------

_AB = """begin model
begin parameters
  A0  1
  k1  0.5
  k2  0.2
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


def _b_of_t(t, k1, k2, a0):
    """``B(t)`` of ``A -> B`` at k1, ``B -> 0`` at k2, from ``A(0) = a0``, ``B(0) = 0``."""
    return a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


def _ab(tmp_path):
    H.require_bng2pl()
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB)
    times = np.arange(0.0, 8.5, 0.5)
    measured = _b_of_t(times, 0.6, 0.15, 1e-3)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'experiment: tc, data: %s' % _exp_file(Path(tmp_path) / 'tc.exp', times,
                                                        {'Btot': measured}),
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3', 'loguniform_var = A0 1e-6 1e8')
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()

    def point(a0, k1=0.5, k2=0.2):
        values = {'k1': k1, 'k2': k2, 'A0': np.log10(a0)}
        return np.array([values[v.name] for v in alg.variables], dtype=float)

    def stage(m):
        return lambda reported: seed_stage(specs, m, alg.objective, alg.variables,
                                           alg._pset_from_u, reported)
    return alg, times, measured, point, stage


@_end_to_end
def test_a_knot_carried_across_a_skipped_rung_holds_the_state_the_last_rung_held(tmp_path):
    """A ladder 8, 4, 2, 1 whose four-segment rung is skipped. The eight-segment rung is
    seeded at ``A0 = 1e6`` (A's offset 1e-6) and ends at ``A0 = 1e-3`` with its knot at t = 4
    holding ``A = 1.5``, ``B = 0.6`` (inside its box, whose floor is a millionth of each scale);
    the two-segment rung is seeded at ``A0 = 1e-3`` (A's offset 1e-15) and must start holding
    the same states, carried from the last rung that ran. Read with the wrong rung's offset the
    states would be off by the difference of the offsets, 1e-6 and 5e-7: seven parts in ten
    million. The rung's score there is the closed form: the unbroken series from ``A0`` before
    the knot, and the one restarted from (1.5, 0.6) after it."""
    alg, times, measured, point, stage = _ab(tmp_path)
    held = {'A()': 1.5, 'B()': 0.6}
    k1, k2, a0 = 0.5, 0.2, 1e-3
    starts = {}

    def skipped(reported):
        raise StageSkipped('m=4', 'this test skips the rung')

    def solver(subproblem, u0, tolerance):
        problem = subproblem.problem
        starts[problem.name] = (problem, np.array(u0, dtype=float))
        u = np.array(u0, dtype=float)
        if problem.name == 'm=8':
            experiment, = problem.experiments
            names = list(experiment.state_names)
            u[:problem.layout.n_reported] = point(a0)
            u[problem.layout.slice_of('tc@1/2')] = np.log10(
                np.array([held[name] for name in names]) + problem._offsets[experiment.key])
        return InnerOutcome(u, converged=True, n_evaluations=0)

    result = run_homotopy([stage(8), skipped, stage(2), stage(1)], solver, point(1e6),
                          max_outer=1)
    assert [s.name for s in result.stages] == ['m=8', 'm=2', 'm=1']
    assert [name for _position, name, _reason in result.skipped] == ['m=4']

    eight, _ = starts['m=8']
    two, start = starts['m=2']
    experiment, = two.experiments
    names = list(experiment.state_names)
    key = experiment.key
    index = names.index('A()')
    assert eight._offsets[key][index] == pytest.approx(1e-12 * 1e6, rel=1e-9)
    assert two._offsets[key][index] == pytest.approx(1e-12 * a0, rel=1e-9)

    state = two._knot_state(start, experiment, 1)
    assert state['A()'] == pytest.approx(held['A()'], rel=1e-12)
    assert state['B()'] == pytest.approx(held['B()'], rel=1e-12)

    knot = 4.0
    tau = times - knot
    restarted = held['B()'] * np.exp(-k2 * tau) + held['A()'] * k1 / (k2 - k1) * (
        np.exp(-k1 * tau) - np.exp(-k2 * tau))
    segmented = np.where(times >= knot, restarted, _b_of_t(times, k1, k2, a0))
    expected = 0.5 * np.sum((segmented - measured) ** 2)
    assert two.objective_at(start).value == pytest.approx(expected, rel=1e-6)


@_end_to_end
@pytest.mark.parametrize('factor, kept', [(1.0 - 1e-9, True), (1.0 + 1e-9, False)])
def test_a_carried_state_at_the_edge_of_the_next_rungs_box(tmp_path, factor, kept):
    """The two-segment rung seeded at ``A0 = 1e-3`` bounds each knot coordinate six decades
    above its state's scale: a state of ``10**upper - offset``. A carried state a part in a
    billion inside that is kept as it is; one a part in a billion outside keeps the rung's own
    seed, the closed form's ``A0 e^(-k1 4)`` and ``B(4)``, rather than being moved onto the
    bound."""
    alg, _times, _measured, point, stage = _ab(tmp_path)
    k1, k2, a0 = 0.5, 0.2, 1e-3
    first = stage(4)(point(1e6))
    second = stage(2)(point(a0))
    experiment, = second.experiments
    names = list(experiment.state_names)
    key = experiment.key
    block = second.layout.block('tc@1/2')
    upper = 10.0 ** block.upper - second._offsets[key]
    # A's scale is A0 itself (its largest value is its first), so its bound is 1e6 A0.
    assert upper[names.index('A()')] == pytest.approx(1e6 * a0, rel=1e-9)

    target = upper * factor
    left = first.layout.initial_point(point(a0))
    left[first.layout.slice_of('tc@1/2')] = np.log10(target + first._offsets[key])
    carried = second.carried_from(first, left)
    got = _knot_value(carried[second.layout.slice_of('tc@1/2')], second._offsets[key])
    if kept:
        assert got == pytest.approx(target, rel=1e-12)
    else:
        seed = {'A()': a0 * np.exp(-k1 * 4.0), 'B()': _b_of_t(4.0, k1, k2, a0)}
        assert got == pytest.approx([seed[name] for name in names], rel=1e-6)
    assert np.all(carried >= second.layout.lower) and np.all(carried <= second.layout.upper)


_GROWTH = """begin model
begin parameters
  k 0.5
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


@_end_to_end
@pytest.mark.parametrize('k_start', [5.6, 6.8])
def test_a_ladder_whose_rungs_end_holding_stale_knots_still_reports_scipys_fit(
        tmp_path, monkeypatch, k_start):
    """Exponential growth ``X' = k X`` from 1 over ten time units, started where ``X`` reaches
    2e24 (k = 5.6) or 3e29 (k = 6.8), on an 8-4-2-1 ladder. The first rung takes k to the
    bottom of its box, where ``X`` is of order 1, but its scales stay those it was seeded at,
    so its knots are held only to within its own (now enormous) tolerance; some land inside the
    next rung's box and are carried into it, far from the trajectory that rung is seeded on.
    (Observed at 41ea8abf: the four-segment ladder from k = 5.6 starts its two-segment rung
    with ``P(5)`` at 8e5 where the trajectory holds 0.32, a scaled defect of 9e5.) Whatever
    each rung starts from, the fit the run reports must be scipy's on the closed form."""
    model = Path(tmp_path) / 'growth.bngl'
    model.write_text(_GROWTH)
    times = np.linspace(0.5, 10.0, 20)

    def closed(k, kp):
        return np.exp(k * times), kp / k * (np.exp(k * times) - 1.0)

    rng = np.random.default_rng(11)
    x_true, p_true = closed(0.5, 0.3)
    sd_x, sd_p = 0.02 * x_true, 0.02 * p_true
    x = x_true + rng.normal(0.0, 1.0, times.size) * sd_x
    p = p_true + rng.normal(0.0, 1.0, times.size) * sd_p
    exp = Path(tmp_path) / 'g.exp'
    exp.write_text('#\ttime\tXtot\tXtot_SD\tPtot\tPtot_SD\n' + ''.join(
        '%.15g\t%.15g\t%.15g\t%.15g\t%.15g\n' % row
        for row in zip(times, x, sd_x, p, sd_p)))
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = chi_sq', 'max_iterations = 30',
                 'ms_segments = 8', 'uniform_var = k 0.1 10', 'uniform_var = kp 0.05 2',
                 'start_point = k %r' % k_start, 'start_point = kp 1.025',
                 'experiment: g, data: %s' % exp)

    def residuals(q):
        model_x, model_p = closed(q[0], q[1])
        return np.concatenate([(model_x - x) / sd_x, (model_p - p) / sd_p])
    oracle = least_squares(residuals, [0.5, 0.3], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    optimum = 0.5 * np.sum(oracle.fun ** 2)

    alg = _fit(conf, monkeypatch)
    result, = alg.homotopies
    assert [stage.name for stage in result.stages] == ['m=8', 'm=4', 'm=2', 'm=1']
    assert alg.trajectory.best_score() == pytest.approx(optimum, rel=1e-6)
    best = alg.trajectory.best_fit()
    assert best['k'] == pytest.approx(oracle.x[0], rel=1e-5)
    assert best['kp'] == pytest.approx(oracle.x[1], rel=1e-5)


# ---------------------------------------------------------------------------
# FINDING (predates the branch): two models whose scored outputs share a suffix
# ---------------------------------------------------------------------------

def _decay_model(path, a0):
    Path(path).write_text(
        'begin model\nbegin parameters\n  A0  %r\n  k_deg  0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules A_tot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n'
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})\n'
        'end actions\n' % a0)
    return str(path)


@_end_to_end
@pytest.mark.parametrize('fit', ['gntr', 'ms'])
def test_two_models_whose_outputs_share_a_suffix_are_fitted(tmp_path, monkeypatch, fit):
    """Two models, each with a ``simulate`` action of suffix ``tc`` and its own ``tc.exp``:
    ``A -> 0`` at a shared ``k_deg`` from 1 and from 3. The data are ``exp(-0.7 t)`` and
    ``3 exp(-0.7 t)``, so the fit is ``k_deg = 0.7`` at an objective of 0. ``gntr`` finds it.
    ``ms`` names a knot ``<suffix>@<fraction>`` without the model, so the two experiments'
    blocks collide, and the run ends after it has started on the transcription layer's
    "Duplicate internal variable block name 'tc@1/4'" -- a valid configuration refused, with a
    message that names nothing the user wrote. (The same on 292774b0, the branch's base.)"""
    H.require_bng2pl()
    times = np.linspace(0.0, 4.0, 9)
    for name in ('a', 'b'):
        (Path(tmp_path) / name).mkdir()
    one = _exp_file(Path(tmp_path) / 'a' / 'tc.exp', times, {'A_tot': np.exp(-0.7 * times)})
    two = _exp_file(Path(tmp_path) / 'b' / 'tc.exp', times,
                    {'A_tot': 3.0 * np.exp(-0.7 * times)})
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (_decay_model(Path(tmp_path) / 'm1.bngl', 1.0), one),
                 'model = %s : %s' % (_decay_model(Path(tmp_path) / 'm2.bngl', 3.0), two),
                 'job_type = %s' % fit, 'objective = sos', 'uniform_var = k_deg 0.1 10')
    alg = _fit(conf, monkeypatch, fit)
    assert alg.trajectory.best_score() == pytest.approx(0.0, abs=1e-10)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(0.7, rel=1e-5)
