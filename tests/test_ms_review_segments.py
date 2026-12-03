"""Independent review of the ``fix/ms-batch`` branch: what a multiple-shooting segment
integrates, checked against closed forms that never go through PyBNF.

A segment after the first starts from a knot. The whole method rests on one property: a
trajectory cut at its knots and restarted from the states read off it is the same
trajectory, so a segmented fit seeded from a continuous run scores exactly what the
unsegmented fit scores (``tests/test_shooting_sbml.py`` checks this on ``S' = -k S``, which
has no state but its one species and no dependence on the clock). The two tests here take
that property to the two places the branch touched and the decay model cannot reach:

* a ``.net`` model whose rate depends on the clock, scored by an action with a nonzero
  ``t_start`` (#911) -- the knots, the grid and the certificate must all be on the action's
  own clock;
* an SBML model whose ODE state is more than its species (a rate rule on a parameter). The
  branch resets a lane's engine before writing a knot, so bngsim >= 0.17.3 will run it; a
  knot writes the species only, so the reset returns every other state variable to its
  value at ``t = 0``.

The oracle in both is the closed-form solution and a sum of squares taken with numpy.
"""

from pathlib import Path

import numpy as np
import pytest

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.shooting import seed_stage

from . import recovery_harness as H

needs_sensitivities = pytest.mark.skipif(
    not BNGSIM_HAS_OUTPUT_SENS,
    reason='needs a bngsim build with the output_sensitivities feature')


def _load(tmp_path, *lines):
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
    """The ``n_segments`` rung of this configuration's own ms fit, seeded at ``reported``:
    built by the fit type's own gates, backends and routing, as a run builds it."""
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    reported = np.asarray(reported, dtype=float)
    stage = seed_stage(specs, n_segments, alg.objective, alg.variables, alg._pset_from_u,
                       reported)
    return stage, stage.layout.initial_point(reported)


def _knot_states(stage, u):
    """``{block name: knot state}`` in the model's own units (an auxiliary variable is the
    log10 of a state)."""
    return {block.name: 10.0 ** stage.layout.internal_of(u, block.name)
            for block in stage.layout.blocks}


# ---------------------------------------------------------------------------
# A clock-dependent rate, from a late t_start (.net path)
# ---------------------------------------------------------------------------

_CLOCK_BNGL = """begin model
begin parameters
  A0     1
  k_deg  0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A()  A0
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  kt() = k_deg*time()
end functions
begin reaction rules
  A() -> 0  kt()
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_start=>1,t_end=>3,n_steps=>8,suffix=>"tc"})
end actions
"""


def _clock_solution(t, k, t0=1.0, a0=1.0):
    """``A' = -k t A`` from ``A(t0) = a0``: ``A(t) = a0 exp(-k (t^2 - t0^2) / 2)``."""
    t = np.asarray(t, dtype=float)
    return a0 * np.exp(-k * (t * t - t0 * t0) / 2.0)


@pytest.mark.bngsim
@needs_sensitivities
def test_segments_of_a_clock_dependent_model_started_late_score_the_closed_form(tmp_path):
    """``A' = -k t A`` integrated from ``t_start = 1``. The rate reads the clock, so a
    segment restarted at a knot is right only if its clock is the knot's time, and segment 0
    only if its clock starts at ``t_start`` -- at 0 it would hold ``A`` flat at first and
    decay it too slowly throughout.

    The fit is evaluated away from its optimum (model at k = 0.7, data generated at 0.9) so
    the score is a number rather than zero. By hand: ``0.5 * sum((A(t; 0.7) - A(t; 0.9))^2)``
    over the nine data times. The four-segment rung seeded from a continuous run has to
    score that, hold knots that are the closed form at 1.5, 2 and 2.5, and have no defect;
    the single-shoot certificate has to score it too."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'clock.bngl'
    model.write_text(_CLOCK_BNGL)
    times = np.linspace(1.0, 3.0, 9)
    exp = _exp_file(tmp_path / 'tc.exp', times, _clock_solution(times, 0.9), 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                 'uniform_var = k_deg 0.1 10')
    stage, u = _seeded_stage(conf, 4, [0.7])

    grid = stage.experiments[0].grid
    assert grid.start == 1.0 and grid.knot_times == (1.5, 2.0, 2.5)
    for (name, state), knot_time in zip(sorted(_knot_states(stage, u).items(),
                                               key=lambda item: grid.block_names.index(item[0])),
                                        grid.knot_times):
        assert state[0] == pytest.approx(_clock_solution(knot_time, 0.7), rel=1e-5), name

    by_hand = 0.5 * np.sum((_clock_solution(times, 0.7) - _clock_solution(times, 0.9)) ** 2)
    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)
    assert stage.objective_at(u).value == pytest.approx(by_hand, rel=1e-5)
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.accepted
    assert certificate.objective == pytest.approx(by_hand, rel=1e-5)


# ---------------------------------------------------------------------------
# An ODE state that is not a species (SBML path)
# ---------------------------------------------------------------------------

_RATE_RULE_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="rr">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialConcentration="100" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="a" value="0.4" constant="true"/>
      <parameter id="p" value="1" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <rateRule variable="p"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><apply><minus/><ci>a</ci></apply><ci>p</ci></apply></math></rateRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="deg" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>p</ci><ci>S</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


def _rate_rule_solution(t, k, a=0.4, s0=100.0):
    """``p' = -a p`` from 1 and ``S' = -k p S`` from ``s0``:
    ``S(t) = s0 exp(-k (1 - exp(-a t)) / a)``."""
    t = np.asarray(t, dtype=float)
    return s0 * np.exp(-k * (1.0 - np.exp(-a * t)) / a)


@pytest.mark.bngsim_sbml
@needs_sensitivities
def test_a_knot_restart_keeps_an_ode_state_that_is_not_a_species(tmp_path):
    """``S' = -k p S`` where ``p`` is a parameter under a rate rule, ``p' = -a p``. The ODE
    state is ``(S, p)``; a knot carries ``S`` alone. A segment restarted at ``t = 5`` is the
    model's own trajectory only if ``p`` is ``exp(-2)`` there. If it is back at 1, the
    segment decays ``S`` 7.4 times too fast and the rung fits a model nobody wrote.

    Either outcome is acceptable: ms refuses the model by name (its state is more than a knot
    carries), or the two-segment rung seeded from a continuous run scores what the series
    scores. By hand, at k = 0.5 against data generated at k = 0.3:
    ``0.5 * sum((S(t; 0.5) - S(t; 0.3))^2)``. The single-shoot certificate is checked against
    the same number, so a failure here is the segments' and not the model's."""
    xml = Path(tmp_path) / 'rr.xml'
    xml.write_text(_RATE_RULE_SBML)
    times = np.linspace(0.0, 10.0, 21)
    exp = _exp_file(tmp_path / 'tc.exp', times, _rate_rule_solution(times, 0.3), 'S')
    try:
        conf = _load(tmp_path, 'edition = 2', 'model: %s' % xml, 'sbml_backend = bngsim',
                     'job_type = ms', 'objective = sos', 'uniform_var = k 0.01 3',
                     'experiment: tc, data: %s' % exp)
        stage, u = _seeded_stage(conf, 2, [0.5])
    except PybnfError as refusal:
        assert 'p' in str(refusal.message) and 'rate' in str(refusal.message).lower()
        return

    by_hand = 0.5 * np.sum((_rate_rule_solution(times, 0.5) - _rate_rule_solution(times, 0.3)) ** 2)
    certificate = stage.certify(stage.layout.reported_of(u))
    assert certificate.accepted
    assert certificate.objective == pytest.approx(by_hand, rel=1e-5)

    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)
    assert stage.objective_at(u).value == pytest.approx(by_hand, rel=1e-5)
