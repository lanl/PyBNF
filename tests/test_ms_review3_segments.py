"""Third independent review of the ``fix/ms-batch`` branch (at bf0de678).

The first two reviews took multiple shooting's one property -- a trajectory cut at its knots
and restarted from the states read off it is the same trajectory, so a seeded rung scores what
the unsegmented fit scores -- to a clock-dependent model, a negative state, and a state far
below its peak. The second review's fixes changed how a knot is seeded: a negative state is
refused, and each knot's box is widened to hold its own seed. The tests here go to the places
that change did not reach, and to option combinations no earlier test runs together. Every
expected number is a closed form evaluated with numpy, or a scipy fit of that closed form;
none is PyBNF's own output.

Pass on the branch (controls, and coverage the branch did not have):

* an SBML compartment whose size is not 1, with species in concentrations and in amounts: a
  knot has to be read and written in the same units;
* a whole ``job_type = ms`` fit on the new-era surface with two conditions, two replicate
  files for one experiment, a missing value, and a fitted noise scale, against scipy.

Fail on the branch, and are findings of the review:

* a knot state below ``STATE_FLOOR`` (1e-12, an absolute number) is moved up to it, so the
  second review's log-scale decay scores 6.41 on its segments against 1.925 again once the
  amounts are in molar units;
* a state that is exactly zero at a knot is restarted at 1e-12, which a model that amplifies
  it (an unseeded autocatalyst, the no-seed control of a growth experiment) turns into a
  different trajectory, while the scaled defect reads 1e-12;
* the new negative-state refusal is decided by where a rung happens to be seeded, so a fit
  whose data and optimum are positive throughout is ended by a start (here the box centre)
  whose trajectory is not; ``gntr`` and the commit before the refusal both return the
  optimum;
* a gradient ``refine_method`` on a network-free model is still met only after the whole
  search, and as an ``AttributeError``, not as a refusal.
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


def _exp_file(path, times, values, column):
    Path(path).write_text('#\ttime\t%s\n' % column + ''.join(
        '%.15g\t%s\n' % (t, 'NaN' if np.isnan(v) else '%.15g' % v)
        for t, v in zip(times, values)))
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


def _b_of_t(t, k1, k2, a0=1.0):
    """``B(t)`` of ``A -> B`` at ``k1``, ``B -> 0`` at ``k2``, from ``A = a0``, ``B = 0``."""
    t = np.asarray(t, dtype=float)
    return a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


# ---------------------------------------------------------------------------
# An SBML compartment whose size is not 1 (passes: a control the branch lacked)
# ---------------------------------------------------------------------------

_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="vol">
    <listOfCompartments><compartment id="c" size="%(size)s" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" %(init_a)s hasOnlySubstanceUnits="%(amounts)s" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="c" %(init_b)s hasOnlySubstanceUnits="%(amounts)s" boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k1" value="0.5" constant="true"/>
      <parameter id="k2" value="0.2" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false" fast="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <listOfProducts><speciesReference species="B" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k1</ci><ci>A</ci>%(volume)s</apply></math></kineticLaw>
      </reaction>
      <reaction id="r2" reversible="false" fast="false">
        <listOfReactants><speciesReference species="B" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k2</ci><ci>B</ci>%(volume)s</apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""


@pytest.mark.bngsim_sbml
@needs_sensitivities
@pytest.mark.parametrize('size', ['1', '2.5'])
@pytest.mark.parametrize('amounts', ['false', 'true'])
def test_an_sbml_knot_keeps_its_units_in_a_compartment_that_is_not_unit_size(tmp_path, size,
                                                                              amounts):
    """Every SBML model the branch's tests and the two earlier reviews segment sits in a
    compartment of size 1, where an amount and a concentration are the same number. A knot is
    read off one run's species columns and written into another engine, so in a compartment
    of 2.5 a read in one unit and a write in the other would restart every segment 2.5 times
    off, with a certificate that is still right.

    ``A -> B -> 0`` with first-order laws. With concentrations the laws are ``k [A] c`` and
    ``k [B] c`` (amount per time), so ``[B]`` follows the closed form whatever ``c`` is; with
    ``hasOnlySubstanceUnits`` the ids are amounts, the laws are ``k A`` and ``k B``, and the
    amount ``B`` follows the same closed form. By hand, at (k1, k2) = (0.8, 0.35) against data
    generated at (0.5, 0.2): ``0.5 * sum((B(t; 0.8, 0.35) - B(t; 0.5, 0.2))^2)``. The
    four-segment rung seeded from a continuous run has to score that with no defect."""
    if amounts == 'true':
        fields = {'init_a': 'initialAmount="1"', 'init_b': 'initialAmount="0"', 'volume': ''}
    else:
        fields = {'init_a': 'initialConcentration="1"', 'init_b': 'initialConcentration="0"',
                  'volume': '<ci>c</ci>'}
    xml = Path(tmp_path) / 'vol.xml'
    xml.write_text(_SBML % dict(size=size, amounts=amounts, **fields))
    times = np.linspace(0.0, 10.0, 21)
    exp = _exp_file(tmp_path / 'tc.exp', times, _b_of_t(times, 0.5, 0.2), 'B')
    conf = _load(tmp_path, 'edition = 2', 'model: %s' % xml, 'sbml_backend = bngsim',
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3', 'experiment: tc, data: %s' % exp)
    stage, u = _seeded_stage(conf, 4, [0.8, 0.35])

    by_hand = 0.5 * np.sum((_b_of_t(times, 0.8, 0.35) - _b_of_t(times, 0.5, 0.2)) ** 2)
    segmented, certificate = _scores(stage, u)
    assert certificate == pytest.approx(by_hand, rel=1e-5)
    assert stage.equality_at(u).defect_norm == pytest.approx(0.0, abs=1e-6)
    assert segmented == pytest.approx(by_hand, rel=1e-5)


# ---------------------------------------------------------------------------
# A whole fit across several options at once (passes: an interaction nothing ran together)
# ---------------------------------------------------------------------------

_AB_NEWERA = """begin model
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
@pytest.mark.parametrize('placement', ['equal_time', 'equal_observations'])
def test_ms_fits_two_conditions_replicates_a_missing_value_and_a_fitted_sigma(
        tmp_path, monkeypatch, placement):
    """One model, two experiments: ``low`` (A0 = 1, two replicate files, 11 times to t = 10)
    and ``hi`` (a ``condition:`` that sets A0 = 3, 17 times to t = 16, one value missing),
    under a Gaussian noise model whose sigma is fitted and shared by all 38 points. The two
    experiments have different horizons, so their knots fall at different times, and the
    replicates put two rows at every time of ``low``.

    The oracle is scipy on the closed form: the negative log-likelihood
    ``0.5 sum(r^2)/s^2 + n ln s`` over the 38 residuals. Its minimum over ``s`` is
    ``s^2 = sum(r^2)/n`` at any (k1, k2), so its minimizer is scipy ``least_squares`` on the
    residuals with that ``s`` (nothing shared with PyBNF). The fit has to land on it, and the
    objective it reports has to be that function at the reported point (PyBNF leaves the
    constant ``0.5 n ln(2 pi)`` out; it is left out here too).

    The reviewer minimized over (k1, k2, s) with Nelder-Mead at ``xatol = 1e-12`` and asserted
    that it succeeded. On CI (Linux, scipy 1.18.1) it ran out of evaluations before meeting
    those tolerances, so the test failed before reaching PyBNF; the author replaced it with
    the profiled form above, which has the same minimizer."""
    H.require_bng2pl()
    H.install(monkeypatch)
    model = Path(tmp_path) / 'ab.bngl'
    model.write_text(_AB_NEWERA)
    rng = np.random.default_rng(8)
    t_low, t_hi = np.linspace(0.0, 10.0, 11), np.linspace(0.0, 16.0, 17)
    low_a = _b_of_t(t_low, 0.5, 0.2) + rng.normal(0.0, 0.03, len(t_low))
    low_b = _b_of_t(t_low, 0.5, 0.2) + rng.normal(0.0, 0.03, len(t_low))
    hi = _b_of_t(t_hi, 0.5, 0.2, 3.0) + rng.normal(0.0, 0.03, len(t_hi))
    hi[5] = np.nan
    files = [_exp_file(tmp_path / name, t, y, 'Btot')
             for name, t, y in (('low_a.exp', t_low, low_a), ('low_b.exp', t_low, low_b),
                                ('hi.exp', t_hi, hi))]

    def residuals(k):
        k1, k2 = k
        found = np.concatenate([
            _b_of_t(t_low, k1, k2) - low_a, _b_of_t(t_low, k1, k2) - low_b,
            (_b_of_t(t_hi, k1, k2, 3.0) - hi)[~np.isnan(hi)]])
        assert len(found) == 38
        return found

    def nll(point):
        k1, k2, sigma = point
        r = residuals((k1, k2))
        return 0.5 * np.sum(r ** 2) / sigma ** 2 + len(r) * np.log(sigma)

    fit = least_squares(residuals, [0.6, 0.25], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert fit.success
    optimum = [fit.x[0], fit.x[1], np.sqrt(np.sum(fit.fun ** 2) / len(fit.fun))]

    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'noise_model = gaussian, sigma = fit sig',
                 'ms_knot_placement = %s' % placement,
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3',
                 'loguniform_var = sig 1e-3 1',
                 'condition: high, perturbations: A0 = 3',
                 'experiment: low, data: %s, %s' % (files[0], files[1]),
                 'experiment: hi, condition: high, data: %s' % files[2],
                 'population_size = 2', 'max_iterations = 60', 'random_seed = 11')
    alg = H.build(conf, 'ms')
    H.drive(alg)

    best = H.best_params(alg, ['k1', 'k2', 'sig'])
    assert [best['k1'], best['k2'], best['sig']] == pytest.approx(optimum, rel=1e-4)
    assert alg.trajectory.best_score() == pytest.approx(nll(optimum), rel=1e-6)
    assert alg.trajectory.best_score() == pytest.approx(
        nll([best['k1'], best['k2'], best['sig']]), rel=1e-6)


# ---------------------------------------------------------------------------
# FINDING: a knot state below the absolute STATE_FLOOR (.net path)
# ---------------------------------------------------------------------------

_LOG_BNGL = """begin model
begin parameters
  k  3
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A()  %(a0)r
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
  simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc",print_functions=>1,atol=>1e-40,rtol=>1e-10})
end actions
"""


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('a0', [1.0, 1e-3, 1e-6])
def test_a_knot_state_below_the_absolute_floor_is_not_moved_up_to_it(tmp_path, a0):
    """The second review's log-scale decay (``A' = -k A`` scored as ``ln A``), with the
    amount on three scales. That review found the knot clipped up to the floor of its box, and
    the branch now widens each knot's box to hold its own seed. The seed is still floored
    first, at ``STATE_FLOOR = 1e-12`` (``problem.py``: ``np.log10(np.maximum(seed,
    STATE_FLOOR))``), and that number is absolute: it does not know the model's units.

    At k = 2.9 the knot at t = 5 holds ``A0 exp(-14.5) = 5.04e-7 A0``. From A0 = 1 or 1e-3
    that is above 1e-12 and the rung is exact. From A0 = 1e-6 (a micromolar amount written in
    molar) it is 5.04e-13: the knot is moved up to 1e-12, the second segment starts with twice
    the ``A`` the trajectory has, every ``ln A`` after the knot is high by 0.68, and the scaled
    defect, 5e-7, is inside ``ms_feasibility_tol``. The rung scores 6.41 against 1.925: the
    numbers the second review reported, by the route its fix left open.

    Either outcome is acceptable: a refusal that names the knot, or a seeded rung that scores
    what the series scores. By hand, against data generated at k = 3:
    ``ln A = ln A0 - k t``, so the score is ``0.5 * sum((0.1 t)^2)`` over ``t = 0 .. 10``,
    1.925 on every scale. The action integrates on relative error alone, so the small values
    are accurate, and the certificate is checked against the same number."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'decay.bngl'
    model.write_text(_LOG_BNGL % {'a0': a0})
    times = np.arange(0.0, 10.5, 1.0)
    exp = _exp_file(tmp_path / 'tc.exp', times, np.log(a0) - 3.0 * times, 'logA')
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
    knot = 10.0 ** stage.layout.internal_of(u, stage.experiments[0].grid.block_names[0])[0]
    assert segmented == pytest.approx(by_hand, rel=1e-4), (
        'the knot at t = 5 holds %.3e on the trajectory and the rung starts it at %.3e; the '
        'scaled defect reads %.2e' % (a0 * np.exp(-14.5), knot,
                                      stage.equality_at(u).defect_norm))


# ---------------------------------------------------------------------------
# FINDING: a state that is exactly zero at a knot, in a model that amplifies it (.net path)
# ---------------------------------------------------------------------------

_AUTOCATALYST = """begin model
begin parameters
  k   5
end parameters
begin molecule types
  X()
  F()
end molecule types
begin seed species
  X()  0
  F()  1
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
  simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc"})
end actions
"""


@pytest.mark.bngsim
@needs_sensitivities
@pytest.mark.parametrize('k', [1.0, 10.0])
def test_a_species_that_is_zero_at_a_knot_restarts_at_zero(tmp_path, k):
    """``X + F -> 2 X`` with no ``X`` to start from: the no-seed control of a growth, infection
    or aggregation experiment. ``X' = k X F`` from ``X = 0`` is ``X = 0`` for ever, whatever
    ``k`` is, so against flat-zero data the series scores exactly 0 at every ``k``. That is
    the closed form, and the certificate agrees.

    A knot stores ``log10`` of the state, so the 0 at the knot at t = 5 is written as
    ``STATE_FLOOR = 1e-12``. The segment after it then grows ``X`` as ``1e-12 exp(k (t - 5))``
    until ``F`` runs out: at k = 10 it reaches 1 by t = 8 and the two-segment rung scores 1.42,
    with a scaled continuity defect of 1e-12. At k = 1 the growth is still invisible at t = 10,
    which is the control case here.

    Either outcome is acceptable: a refusal that names the knot, or a seeded rung that scores
    what the series scores."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'auto.bngl'
    model.write_text(_AUTOCATALYST)
    times = np.arange(0.0, 10.5, 1.0)
    exp = _exp_file(tmp_path / 'tc.exp', times, np.zeros_like(times), 'Xtot')
    try:
        conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                     'uniform_var = k 0.1 20')
        stage, u = _seeded_stage(conf, 2, [k])
    except (PybnfError, StageSkipped) as refusal:
        # Refused, or (as the branch now does) the rung skipped, naming the knot.
        assert 'knot' in str(getattr(refusal, 'message', refusal))
        return

    segmented, certificate = _scores(stage, u)
    assert certificate == pytest.approx(0.0, abs=1e-12)
    assert segmented == pytest.approx(0.0, abs=1e-9), (
        'the series scores 0 and the rung seeded from it scores %.6g, with a scaled defect of '
        '%.2e' % (segmented, stage.equality_at(u).defect_norm))


# ---------------------------------------------------------------------------
# FINDING: the negative-state refusal is decided by where a rung is seeded (.net path)
# ---------------------------------------------------------------------------

_RAMP = """begin model
begin parameters
  a  2
  b  0.1
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X()  1
end seed species
begin observables
  Molecules Xtot X()
end observables
begin functions
  rate() = a - b*time()
end functions
begin reaction rules
  0 -> X()  rate()
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>10,n_steps=>20,suffix=>"tc"})
end actions
"""


def _ramp(t, a, b):
    """``X' = a - b t`` from 1: ``X = 1 + a t - b t^2 / 2``."""
    t = np.asarray(t, dtype=float)
    return 1.0 + a * t - 0.5 * b * t * t


@pytest.mark.bngsim
@needs_sensitivities
def test_a_start_whose_trajectory_goes_negative_does_not_end_a_fit_whose_answer_is_positive(
        tmp_path, monkeypatch):
    """The data are ``X = 1 + 2 t - 0.05 t^2`` plus noise: between 1 and 16 over the whole
    record, and so is the model at the least-squares optimum. Whether ``X`` is negative at a
    knot depends on the point: at the centre of the box (a, b) = (2.55, 1.005), where a fit's
    first start is placed, ``X(7.5) = -8.14``.

    The branch refuses a negative knot state when a rung is seeded, with a ``PybnfError``,
    which ends the run: every seed of this job stops at its first start, and with a narrower
    box (b up to 0.6) the run ends after 1, 5 or 6 of its 8 starts, by seed, with no
    ``sorted_params_final.txt``. ``job_type = gntr`` fits the same configuration, and so did
    this branch one commit before the refusal (58e31799). A state the transcription cannot
    hold at one point is a property of that point; the fit that was asked for has an answer.

    The oracle is scipy's least squares on the closed form."""
    H.require_bng2pl()
    H.install(monkeypatch)
    model = Path(tmp_path) / 'ramp.bngl'
    model.write_text(_RAMP)
    times = np.linspace(0.0, 10.0, 21)
    measured = _ramp(times, 2.0, 0.1) + np.random.default_rng(4).normal(0.0, 0.1, len(times))
    assert measured.min() > 0.5
    exp = _exp_file(tmp_path / 'tc.exp', times, measured, 'Xtot')
    oracle = least_squares(lambda p: _ramp(times, *p) - measured, [1.0, 0.5],
                           xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert _ramp(times, *oracle.x).min() > 0.5          # the answer is positive throughout
    assert _ramp(7.5, 2.55, 1.005) < -8.0               # the box centre is not

    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                 'uniform_var = a 0.1 5', 'uniform_var = b 0.01 2',
                 'population_size = 4', 'max_iterations = 50', 'random_seed = 1')
    alg = H.build(conf, 'ms')
    H.drive(alg)

    best = H.best_params(alg, ['a', 'b'])
    assert [best['a'], best['b']] == pytest.approx(list(oracle.x), rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(0.5 * np.sum(oracle.fun ** 2), rel=1e-6)


# ---------------------------------------------------------------------------
# FINDING: a gradient refiner on a network-free model is still met only after the search
# ---------------------------------------------------------------------------

_NF = """begin model
begin parameters
  k1  0.5
  k2  0.2
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()  2000
end seed species
begin observables
  Molecules Btot B()
end observables
begin reaction rules
  A() -> B()  k1
  B() -> 0    k2
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"nf",t_end=>10,n_steps=>10,suffix=>"tc"})
end actions
"""


@pytest.mark.bngsim
@pytest.mark.bngsim_nfsim
@pytest.mark.parametrize('refiner', ['gntr', 'trf', 'lbfgs'])
def test_a_gradient_refiner_refuses_a_network_free_model_before_the_search(tmp_path, refiner):
    """The branch added ``check_models`` so that a gradient ``refine_method`` refuses the
    search's own models as soon as they are set up, rather than after the search. Its test is
    ``hasattr(model, 'enable_output_sensitivities')``, which a network-free bngsim model
    passes: it inherits the hook and has no sensitivities to give. So a ``job_type = de`` fit
    of a network-free model with ``refine_method = gntr`` (or trf, lbfgs) still runs its
    whole search and then ends in "Sorry, an unknown error occurred: AttributeError:
    'BngsimNfModel' object has no attribute 'set_scored_suffixes'". ``refine_method = ms`` is
    refused as the configuration loads, by its own check.

    Loading the configuration and building the search is where the refusal has to come: this
    test runs no search."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'ab_nf.bngl'
    model.write_text(_NF)
    times = np.linspace(0.0, 10.0, 11)
    exp = _exp_file(tmp_path / 'tc.exp', times, _b_of_t(times, 0.5, 0.2, 2000.0), 'Btot')
    with pytest.raises(PybnfError) as refusal:
        conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                     'model = %s : %s' % (model, exp), 'job_type = de', 'objective = sos',
                     'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3',
                     'population_size = 4', 'max_iterations = 2',
                     'refine = 1', 'refine_method = %s' % refiner)
        H.build(conf, 'de')
    assert 'refine_method = %s' % refiner in str(refusal.value.message)
