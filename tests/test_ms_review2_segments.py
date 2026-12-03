"""Second independent review of the ``fix/ms-batch`` branch.

Multiple shooting rests on one property: a trajectory cut at its knots and restarted from the
states read off it is the same trajectory, so a rung seeded from a continuous run scores
exactly what the unsegmented fit scores. The branch's own tests check that property on models
whose state is positive, of order one, and scored on a linear scale, and the first review took
it to a clock-dependent ``.net`` model and to an SBML state that is not a species. The tests
here take it to the places neither reached, and check each against a closed form evaluated
with numpy, never against PyBNF's own output:

* an SBML model whose rate reads the clock (in a kinetic law, through an assignment rule, and
  through a ``piecewise`` switch): a knot restart has to keep the knot's own time;
* a scored ``.net`` action whose ``print_functions`` is BNGL arithmetic (``2-1``): the branch
  made multiple shooting's gates read an action's on/off settings as the ordinary path does,
  and the segment backend has a second reader that it left alone;
* a species that is negative at a knot (PyBNF's own PEtab fixtures count time with one): a
  knot is stored as a log10, so it cannot hold the value;
* a species that has fallen more than ``ms_aux_decades`` below its peak at a knot, scored on
  a log scale: the knot is clipped to its box, and the rung still reads as continuous;
* the unsegmented last rung's stopping rule, on the layer alone: a rung that stops against a
  region it cannot evaluate, with a measured gradient eight orders above its tolerance.

The first group passes on the branch. Each of the others fails on it, and is a finding of the
review; the failure message of each says what the branch does instead.
"""

from pathlib import Path

import numpy as np
import pytest

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.shooting import seed_stage
from pybnf.shooting.solver import GaussNewtonSolver
from pybnf.transcription import (
    StageSkipped,
    AugmentedLagrangian,
    AugmentedLayout,
    BlockJacobian,
    EqualityModel,
    ObjectiveModel,
    PenaltySchedule,
    TranscriptionProblem,
)

from . import recovery_harness as H

needs_sensitivities = pytest.mark.skipif(
    not BNGSIM_HAS_OUTPUT_SENS,
    reason='needs a bngsim build with the output_sensitivities feature')


def _load(tmp_path, *lines):
    """A Configuration loaded through the parser, as ``pybnf -c`` loads one."""
    text = '\n'.join(list(lines) + [
        'output_dir = %s' % (Path(tmp_path) / 'out'), 'verbosity = 0', 'delete_old_files = 1',
        'wall_time_sim = 0', 'parallel_count = 1', 'population_size = 1',
        'max_iterations = 30']) + '\n'
    return config.Configuration(ploop(text.splitlines(keepends=True)))


def _exp_file(path, times, values, column):
    Path(path).write_text('#\ttime\t%s\n' % column + ''.join(
        '%.15g\t%.15g\n' % (t, v) for t, v in zip(times, values)))
    return str(path)


def _seeded_stage(conf, n_segments, reported):
    """The ``n_segments`` rung of this configuration's own ms fit, seeded from a continuous
    run at ``reported``: built by the fit type's own gates, backends and routing."""
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    reported = np.asarray(reported, dtype=float)
    stage = seed_stage(specs, n_segments, alg.objective, alg.variables, alg._pset_from_u,
                       reported)
    return stage, stage.layout.initial_point(reported)


def _scores(stage, u):
    """``(segmented objective, single-shoot certificate)`` at the seeded point."""
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.accepted
    return stage.objective_at(u).value, certificate.objective


# ---------------------------------------------------------------------------
# An SBML model whose rate reads the clock
# ---------------------------------------------------------------------------

_TIME = ('<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">'
         'time</csymbol>')
_DECAY = '<apply><exp/><apply><times/><cn>-0.3</cn>%s</apply></apply>' % _TIME   # exp(-0.3 t)

#: ``name -> (kinetic law MathML, extra parameters, rules)`` for ``S -> 0``.
_CLOCK_MODELS = {
    # S' = -k S exp(-0.3 t), the clock in the kinetic law itself
    'kinetic_law': ('<apply><times/><ci>k</ci><ci>S</ci>%s</apply>' % _DECAY, '', ''),
    # the same ODE through p := exp(-0.3 t), an assignment rule (p is not an ODE state)
    'assignment_rule': (
        '<apply><times/><ci>k</ci><ci>p</ci><ci>S</ci></apply>',
        '<parameter id="p" value="1" constant="false"/>',
        '<listOfRules><assignmentRule variable="p">'
        '<math xmlns="http://www.w3.org/1998/Math/MathML">%s</math>'
        '</assignmentRule></listOfRules>' % _DECAY),
    # S' = -k S before t = 2 and -3 k S after: a switch on the clock with no event
    'piecewise': (
        '<apply><times/><ci>k</ci><ci>S</ci><piecewise><piece><cn>1</cn>'
        '<apply><lt/>%s<cn>2</cn></apply></piece><otherwise><cn>3</cn></otherwise>'
        '</piecewise></apply>' % _TIME, '', ''),
}

_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="clock">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.7" constant="true"/>
      %(parameters)s
    </listOfParameters>
    %(rules)s
    <listOfReactions>
      <reaction id="deg" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">%(law)s</math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _clock_solution(name, t, k):
    """``S(t)`` from ``S(0) = 1``, in closed form.

    ``S' = -k exp(-0.3 t) S`` gives ``S = exp(-k (1 - exp(-0.3 t)) / 0.3)``. The switched
    model gives ``exp(-k t)`` up to ``t = 2`` and ``exp(-2 k) exp(-3 k (t - 2))`` after."""
    t = np.asarray(t, dtype=float)
    if name == 'piecewise':
        return np.where(t < 2.0, np.exp(-k * t), np.exp(-2.0 * k) * np.exp(-3.0 * k * (t - 2.0)))
    return np.exp(-k * (1.0 - np.exp(-0.3 * t)) / 0.3)


@pytest.mark.bngsim_sbml
@needs_sensitivities
@pytest.mark.parametrize('name', sorted(_CLOCK_MODELS))
def test_an_sbml_segment_restarted_at_a_knot_keeps_the_knots_time(tmp_path, name):
    """The rate of ``S -> 0`` reads the clock, so a segment restarted at the knot at
    ``t = 2.5`` is the model's own trajectory only if its clock reads 2.5 there. Started at
    0 it would decay ``S`` at the fast early rate again. None of these three models has a
    state besides ``S`` or an event, so the branch's new refusal lets all of them through.

    Evaluated away from the optimum (model at k = 0.5, data generated at 0.9) so the score is
    a number rather than zero. By hand: ``0.5 * sum((S(t; 0.5) - S(t; 0.9))^2)`` over the 21
    data times, from the closed form. The four-segment rung seeded from a continuous run has
    to score that with no defect, and so does the single-shoot certificate. The tolerance is
    the integrator's: ``piecewise`` steps across a kink in the rate with no event to stop at."""
    law, parameters, rules = _CLOCK_MODELS[name]
    xml = Path(tmp_path) / ('%s.xml' % name)
    xml.write_text(_SBML % {'law': law, 'parameters': parameters, 'rules': rules})
    times = np.linspace(0.0, 10.0, 21)
    exp = _exp_file(tmp_path / 'tc.exp', times, _clock_solution(name, times, 0.9), 'S')
    conf = _load(tmp_path, 'edition = 2', 'model: %s' % xml, 'sbml_backend = bngsim',
                 'job_type = ms', 'objective = sos', 'uniform_var = k 0.01 3',
                 'experiment: tc, data: %s' % exp)
    stage, u = _seeded_stage(conf, 4, [0.5])
    assert stage.experiments[0].grid.knot_times == (2.5, 5.0, 7.5)

    by_hand = 0.5 * np.sum((_clock_solution(name, times, 0.5)
                            - _clock_solution(name, times, 0.9)) ** 2)
    segmented, certificate = _scores(stage, u)
    assert certificate == pytest.approx(by_hand, rel=1e-5)
    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)
    assert segmented == pytest.approx(by_hand, rel=1e-5)


# ---------------------------------------------------------------------------
# print_functions given as BNGL arithmetic (.net path)
# ---------------------------------------------------------------------------

def _ab_bngl(path, action, functions=''):
    """``A() -> B()`` at ``k1``, ``B() -> 0`` at ``k2``, from ``A = 1``."""
    Path(path).write_text(
        'begin model\nbegin parameters\n  k1  0.5\n  k2  0.2\nend parameters\n'
        'begin molecule types\n  A()\n  B()\nend molecule types\n'
        'begin seed species\n  A()  1\nend seed species\n'
        'begin observables\n  Molecules Btot B()\nend observables\n'
        + functions +
        'begin reaction rules\n  A() -> B()  k1\n  B() -> 0    k2\nend reaction rules\n'
        'end model\nbegin actions\n  generate_network({overwrite=>1})\n  %s\nend actions\n'
        % action)
    return str(path)


def _b_of_t(t, k1, k2):
    return k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('setting', ['1', '2-1'])
def test_a_segment_reads_print_functions_as_the_ordinary_path_reads_it(tmp_path, setting):
    """The data column is a BNGL function, ``Bscaled() = 2*Btot``, which a run writes only
    under ``print_functions``. The ordinary ``.net`` path reads that setting as BNGL
    arithmetic and then ``int`` (``net_model.py``: ``bool(int(_eval_numeric(...)))``), so
    ``print_functions=>2-1`` is on, and ``job_type = gntr`` fits this model. The branch says
    multiple shooting's on/off settings "are read the same way".

    By hand, at (k1, k2) = (0.8, 0.35) against data generated at (0.5, 0.2):
    ``0.5 * sum((2 B(t; 0.8, 0.35) - 2 B(t; 0.5, 0.2))^2)``, with ``B`` the closed form."""
    H.require_bng2pl()
    model = _ab_bngl(
        tmp_path / 'ab.bngl',
        'simulate({method=>"ode",t_end=>10,n_steps=>20,suffix=>"tc",print_functions=>%s})'
        % setting,
        functions='begin functions\n  Bscaled() = 2*Btot\nend functions\n')
    times = np.linspace(0.0, 10.0, 21)
    exp = _exp_file(tmp_path / 'tc.exp', times, 2.0 * _b_of_t(times, 0.5, 0.2), 'Bscaled')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3')
    stage, u = _seeded_stage(conf, 2, [0.8, 0.35])

    by_hand = 0.5 * np.sum((2.0 * _b_of_t(times, 0.8, 0.35)
                            - 2.0 * _b_of_t(times, 0.5, 0.2)) ** 2)
    segmented, certificate = _scores(stage, u)
    assert certificate == pytest.approx(by_hand, rel=1e-5)
    assert segmented == pytest.approx(by_hand, rel=1e-5)


# ---------------------------------------------------------------------------
# A species that is negative at a knot (.net path)
# ---------------------------------------------------------------------------

_COUNTER_BNGL = """begin model
begin parameters
  v1  0.5
  v2  1
  v3  3
end parameters
begin molecule types
  counter()
end molecule types
begin seed species
  counter()  -10
end seed species
begin observables
  Molecules x counter()
end observables
begin functions
  y() = v1*(x^2) + (v2*x) + v3
end functions
begin reaction rules
  0 -> counter()  1
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>8,n_steps=>8,suffix=>"tc",print_functions=>1})
end actions
"""


def _parabola(t, v1, v2=1.0, v3=3.0):
    """``x' = 1`` from -10, so ``x = t - 10``, and ``y = v1 x^2 + v2 x + v3``."""
    x = np.asarray(t, dtype=float) - 10.0
    return v1 * x * x + v2 * x + v3


@pytest.mark.bngsim
@needs_sensitivities
def test_a_knot_restart_keeps_a_species_that_is_negative(tmp_path):
    """The model of ``tests/petab_fixtures/fixedsigma_v2`` and its siblings: a species that
    counts time upward from -10, read by a function. Over the data, ``x`` runs from -10 to -2.
    A knot stores a state as its log10, so the knot at ``t = 4`` cannot hold ``x = -6``: the
    seed is floored and then clipped into the knot's box, to 1e-5, and the second segment runs
    ``x`` up from about 0 instead of from -6.

    Either outcome is acceptable: multiple shooting refuses the model, naming the species, or
    the two-segment rung seeded from a continuous run scores what the series scores. By
    hand, at v1 = 0.4 against data generated at v1 = 0.5:
    ``0.5 * sum((0.1 x^2)^2)`` over ``x = -10 .. -2``. The certificate is checked against the
    same number, so a failure is the segments' and not the model's."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'counter.bngl'
    model.write_text(_COUNTER_BNGL)
    times = np.arange(0.0, 8.5, 1.0)
    exp = _exp_file(tmp_path / 'tc.exp', times, _parabola(times, 0.5), 'y')
    try:
        conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                     'uniform_var = v1 0.01 10')
        stage, u = _seeded_stage(conf, 2, [0.4])
    except (PybnfError, StageSkipped) as refusal:
        # Refused by name, or (since the third review) the rung skipped by name: a negative
        # state at a knot depends on the point a rung is seeded from, so the ladder goes on.
        assert 'counter' in str(getattr(refusal, 'message', refusal))
        return

    by_hand = 0.5 * np.sum((_parabola(times, 0.4) - _parabola(times, 0.5)) ** 2)
    segmented, certificate = _scores(stage, u)
    assert certificate == pytest.approx(by_hand, rel=1e-5)
    assert segmented == pytest.approx(by_hand, rel=1e-5)


# ---------------------------------------------------------------------------
# A species far below its peak at a knot, scored on a log scale (.net path)
# ---------------------------------------------------------------------------

_LOG_BNGL = """begin model
begin parameters
  k  3
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A()  100
end seed species
begin observables
  Molecules Atot A()
end observables
begin functions
  logA() = ln(Atot)
end functions
begin reaction rules
  A() -> 0  k
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc",print_functions=>1,atol=>1e-30,rtol=>1e-10})
end actions
"""


@pytest.mark.bngsim
@needs_sensitivities
def test_a_knot_far_below_the_states_peak_is_not_moved_to_its_box(tmp_path):
    """``A' = -k A`` from 100, scored as ``ln(A)`` -- a log-scale readout, as a lognormal
    noise model or a PEtab ``ln()`` observable formula is (``examples/tutorial/
    34_petab_observable_formula`` has one). At k = 2.9 the knot at ``t = 5`` is
    ``100 exp(-14.5) = 5.0e-5``. A knot's box is ``ms_aux_decades`` (6) either side of the
    state's largest value, so its floor here is 1e-4 and the seed is clipped up to it: the
    second segment starts with twice the ``A`` the trajectory has, every ``ln(A)`` after the
    knot is high by 0.69, and the scaled continuity defect, 5e-7, is inside
    ``ms_feasibility_tol``, so the rung reads as joined up.

    Either outcome is acceptable: a refusal that names the knot, or a rung seeded from a
    continuous run that scores what the series scores. By hand, against data generated at
    k = 3: ``ln A = ln 100 - k t``, so the score is ``0.5 * sum((0.1 t)^2)`` over
    ``t = 0 .. 10``, which is 1.925. The action integrates on relative error alone, so the
    small values are accurate, and the certificate is checked against the same number."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'decay.bngl'
    model.write_text(_LOG_BNGL)
    times = np.arange(0.0, 10.5, 1.0)
    exp = _exp_file(tmp_path / 'tc.exp', times, np.log(100.0) - 3.0 * times, 'logA')
    try:
        conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                     'uniform_var = k 0.1 10')
        stage, u = _seeded_stage(conf, 2, [2.9])
    except PybnfError as refusal:
        assert 'knot' in str(refusal.message)
        return

    by_hand = 0.5 * np.sum((0.1 * times) ** 2)
    assert by_hand == pytest.approx(1.925)
    segmented, certificate = _scores(stage, u)
    assert certificate == pytest.approx(by_hand, rel=1e-4)
    assert segmented == pytest.approx(by_hand, rel=1e-4)


# ---------------------------------------------------------------------------
# The unsegmented rung's stopping rule, on the layer alone
# ---------------------------------------------------------------------------

class _Walled(TranscriptionProblem):
    """``f(u) = 0.5 (u - 3)^2`` with no constraints, which cannot be evaluated beyond
    ``u = 0.05``: a parameter region where the model does not integrate. Its gradient is
    ``u - 3``, so at the wall it is -2.95."""

    WALL = 0.05
    n_constraints = 0

    def __init__(self):
        self._layout = AugmentedLayout(['u'], [-10.0], [10.0], [])

    @property
    def layout(self):
        return self._layout

    @property
    def name(self):
        return 'm=1'

    def objective_at(self, u):
        if u[0] > self.WALL:
            return ObjectiveModel(np.inf, np.array([np.nan]))
        residual = np.array([u[0] - 3.0])
        return ObjectiveModel(0.5 * residual @ residual, residual, residual=residual,
                              jacobian=np.eye(1), least_squares_exact=True)

    def equality_at(self, u):
        return EqualityModel(np.zeros(0), BlockJacobian((0, 1), []))

    def certify(self, reported):
        return None


def test_an_unsegmented_rung_stopped_short_of_a_minimum_is_not_called_converged():
    """The last rung with multiple shooting's own inner solver, from ``u = 0``. Every trial
    step past the wall fails, the trust region shrinks until the step is negligible, and the
    solve ends at ``u = 0.05`` with the gradient at -2.95. The inner solver reports that as
    having finished (``_met_its_tolerance``: anything but an exhausted budget), and the rung
    takes its word, so the run log reads "last stage m=1 converged" at a point whose measured
    optimality is eight orders above ``ms_final_grad_tol``.

    The oracle is the gradient in closed form: ``|u - 3|`` at the point the rung stopped at.
    A rung may stop there -- there is nowhere to go -- but it may be reported as converged
    only if that number is within the rung's own tolerance."""
    schedule = PenaltySchedule(unconstrained_tol=1e-8)
    result = AugmentedLagrangian(_Walled(), GaussNewtonSolver(max_iterations=50),
                                 schedule=schedule, max_outer=25).run(np.array([0.0]))
    stopped_at = float(result.final_point[0])
    gradient = abs(stopped_at - 3.0)
    assert result.optimality == pytest.approx(gradient, rel=1e-6)   # the layer measured it
    assert result.converged == (gradient <= schedule.unconstrained_tol), (
        'the rung stopped at u = %.6g with |gradient| = %.4g against a tolerance of %.0e '
        'and reported stop_reason = %r, converged = %r'
        % (stopped_at, gradient, schedule.unconstrained_tol, result.stop_reason,
           result.converged))
