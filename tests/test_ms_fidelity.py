"""Multiple shooting scores the fit it was asked for, or refuses it.

``job_type = ms`` cuts each time course into segments and certifies every iterate through
the ordinary single-shoot path, so the number it reports means what any other fit's means.
Each test here pins one way it used to report a different fit with no message, or stop short
of the one it was given, and checks the answer against something that does not go through
PyBNF's own fitting code: a closed form, numpy by hand, or scipy.

* #911 -- a scored ``.net`` action's ``t_start`` was replaced by 0;
* #912 -- a ``postprocess`` script was skipped;
* #913 -- the unsegmented last rung stopped after one inner solve at a tolerance of 0.1;
* #914 -- a rung seeded feasible was ended as "stalled" at its own start point;
* #915 -- an ``ms_penalty`` of 1 or less, which never tightens the schedule, was accepted;
* #959 -- a column-mean sigma was taken over each segment's rows instead of the series';
* #1038 -- an action's ``atol``/``rtol`` that was not a plain number was dropped, and no path
  refused a negative or non-finite one;
* #1049 -- the per-measurement binding table was dropped from every segment;

and what fixing and reviewing them turned up: ``ind_var_rounding = 1`` (a nearest-row match
ms cannot reproduce); ``steady_state=>1`` on a scored ``.net`` action (an early stop a
segment never makes), read as BNGL arithmetic; bngsim >= 0.17.3, which refuses a sensitivity
run from a knot written over an advanced state, so every segment after the first failed; an
SBML state a knot does not carry (a rate-ruled parameter, an event); ms's gates firing only
after the search under ``refine_method = ms``; the last rung's tolerance on data of small
magnitude; ``t_start:`` dropped from an experiment with data; a column-joint objective under
a gradient fit; and a fraction given for a whole-number key.
"""

import os
import re
import types
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares, minimize_scalar

from pybnf import config
from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.algorithms.optimizers.multiple_shooting import MultipleShootingAlgorithm as MS
from pybnf.bngsim_model.expressions import action_tolerance
from pybnf.data import Data
from pybnf.objective import AveNormSumOfSquaresObjective
from pybnf.parse import ploop
from pybnf.printing import PybnfError
from pybnf.pset import TimeCourse
from pybnf.shooting.problem import SegmentData, _subset_rows

from . import recovery_harness as H

FIXTURES = Path(__file__).resolve().parent / 'bngl_files'

needs_sensitivities = [
    pytest.mark.bngsim,
    pytest.mark.skipif(not BNGSIM_HAS_OUTPUT_SENS,
                       reason='needs a bngsim build with the output_sensitivities feature'),
]


def _end_to_end(fn):
    for mark in needs_sensitivities:
        fn = mark(fn)
    return fn


# ---------------------------------------------------------------------------
# Models and configurations
# ---------------------------------------------------------------------------

def _decay_bngl(path, action=None, a0=1.0):
    """``A() -> 0`` at ``k_deg``, from ``A0``; with an actions block when ``action`` is given."""
    text = ('begin model\nbegin parameters\n  A0  %r\n  k_deg  0.5\nend parameters\n'
            'begin molecule types\n  A()\nend molecule types\n'
            'begin seed species\n  A()  A0\nend seed species\n'
            'begin observables\n  Molecules A_tot A()\nend observables\n'
            'begin reaction rules\n  A() -> 0  k_deg\nend reaction rules\nend model\n' % a0)
    if action is not None:
        text += ('begin actions\n  generate_network({overwrite=>1})\n  %s\nend actions\n'
                 % action)
    Path(path).write_text(text)
    return str(path)


def _ab_bngl(path, a0):
    """``A() -> B()`` at ``k1``, ``B() -> 0`` at ``k2``; ``B(t)`` has a closed form."""
    Path(path).write_text(
        'begin model\nbegin parameters\n  A0  %r\n  k1  0.5\n  k2  0.2\nend parameters\n'
        'begin molecule types\n  A()\n  B()\nend molecule types\n'
        'begin seed species\n  A()  A0\nend seed species\n'
        'begin observables\n  Molecules Btot B()\nend observables\n'
        'begin reaction rules\n  A() -> B()  k1\n  B() -> 0    k2\nend reaction rules\n'
        'end model\n' % a0)
    return str(path)


def _b_of_t(t, k1, k2, a0=1.0):
    return a0 * k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


def _exp_file(path, times, values, column):
    Path(path).write_text('#\ttime\t%s\n' % column + ''.join(
        '%.15g\t%.15g\n' % (t, v) for t, v in zip(times, values)))
    return str(path)


def _load(tmp_path, *lines):
    """A Configuration loaded through the parser, as ``pybnf -c`` loads one."""
    lines = list(lines)
    for key, value in (('population_size', 1), ('max_iterations', 5)):
        if not any(line.startswith(key + ' ') for line in lines):
            lines.append('%s = %s' % (key, value))
    text = '\n'.join(lines + [
        'output_dir = %s' % (Path(tmp_path) / 'out'), 'verbosity = 0',
        'delete_old_files = 1', 'wall_time_sim = 0', 'parallel_count = 1']) + '\n'
    return config.Configuration(ploop(text.splitlines(keepends=True)))


def _fit(conf, monkeypatch):
    H.require_bng2pl()
    H.install(monkeypatch)
    alg = H.build(conf, 'ms')
    H.drive(alg)
    return alg


# ---------------------------------------------------------------------------
# #911: the scored action's t_start
# ---------------------------------------------------------------------------

@_end_to_end
def test_ms_integrates_from_the_scored_actions_t_start(tmp_path, monkeypatch):
    """The data are exp(-1.5 (t - 1)) on [1, 3], from a model whose scored action starts at
    t_start = 1 with A = 1: the answer is k = 1.5 at objective 0. Integrated from t = 0
    instead, A(1) = exp(-k) and the best fit was k = 0.542 at 0.117 (#911)."""
    model = _decay_bngl(tmp_path / 'dec.bngl', action=(
        'simulate({method=>"ode",t_start=>1,t_end=>3,n_steps=>4,suffix=>"tc"})'))
    times = np.array([1.0, 1.5, 2.0, 2.5, 3.0])
    exp = _exp_file(tmp_path / 'tc.exp', times, np.exp(-1.5 * (times - 1.0)), 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
                 'uniform_var = k_deg 0.1 10', 'population_size = 1', 'max_iterations = 30',
                 'random_seed = 7')
    alg = _fit(conf, monkeypatch)
    assert H.best_params(alg, ['k_deg'])['k_deg'] == pytest.approx(1.5, rel=1e-5)
    assert alg.trajectory.best_score() < 1e-10


def test_a_net_start_time_is_read_as_the_ordinary_path_reads_it():
    from pybnf.algorithms.optimizers.multiple_shooting import _net_start_time
    model = types.SimpleNamespace(name='m')
    assert _net_start_time(model, {'suffix': 'tc'}, 'tc') == 0.0
    assert _net_start_time(model, {'t_start': '"0.5*4"'}, 'tc') == pytest.approx(2.0)
    with pytest.raises(PybnfError, match='t_start=>nope'):
        _net_start_time(model, {'t_start': 'nope'}, 'tc')


def test_an_sbml_time_course_that_starts_late_is_refused():
    """The ordinary bngsim SBML path integrates from 0 whatever t_start says (#884), so a
    segmented fit could not be scored against the model the unsegmented one runs."""
    action = TimeCourse({'time': '10', 't_start': '2'})
    with pytest.raises(PybnfError, match='t_start = 2'):
        MS._require_simple_time_course(None, types.SimpleNamespace(), action, 'tc')
    MS._require_simple_time_course(None, types.SimpleNamespace(),
                                   TimeCourse({'time': '10'}), 'tc')     # does not raise


def test_a_net_action_that_stops_at_steady_state_is_refused():
    """The .net peer of the SBML gate's steady_state refusal: the ordinary run stops once
    the state settles, and a segment never does."""
    with pytest.raises(PybnfError, match='steady_state=>1'):
        MS._require_simple_net_action(None, {'steady_state': '1', 'suffix': 'tc'}, 'tc')
    MS._require_simple_net_action(None, {'steady_state': '0', 'suffix': 'tc'}, 'tc')


# ---------------------------------------------------------------------------
# Refused as the configuration loads: #912, #915, ind_var_rounding
# ---------------------------------------------------------------------------

def _postprocessed(tmp_path, *extra):
    model = _decay_bngl(tmp_path / 'decay.bngl')
    times = np.linspace(0.0, 4.0, 21)
    exp = _exp_file(tmp_path / 'decay.exp', times, 2.0 * np.exp(-1.5 * times), 'A_tot')
    script = Path(tmp_path) / 'double.py'
    script.write_text('def postprocess(data):\n'
                      '    data.data[:, data.cols["A_tot"]] *= 2\n    return data\n')
    return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'objective = sos', 'uniform_var = k_deg 0.01 5',
                 'postprocess = %s decay' % script,
                 'experiment: decay, data: %s' % exp, *extra)


def test_a_postprocess_script_is_refused_for_ms(tmp_path):
    """#912: ms scored the raw simulation and reported k = 0.82 where the fit with the
    script applied is k = 1.5. A script is handed the whole series, so it is refused."""
    with pytest.raises(PybnfError, match='postprocess script on decay') as err:
        _postprocessed(tmp_path, 'job_type = ms')
    assert 'job_type = ms' in str(err.value.message)


def test_a_postprocess_script_is_refused_for_an_ms_refine_before_the_search(tmp_path):
    """The refiner is built only after the search, so the refusal has to come at load."""
    with pytest.raises(PybnfError, match='refine_method = ms'):
        _postprocessed(tmp_path, 'job_type = de', 'population_size = 4', 'refine = 1',
                       'refine_method = ms')
    _postprocessed(tmp_path, 'job_type = gntr')        # the script is no problem there


@pytest.mark.parametrize('line, key', [
    ('ms_penalty = 1', 'ms_penalty'),
    ('ms_penalty = 0.1', 'ms_penalty'),
    ('ms_penalty = inf', 'ms_penalty'),
    ('ms_penalty_growth = 1', 'ms_penalty_growth'),
    ('ms_parallel_segments = 0', 'ms_parallel_segments'),
    ('ms_coarsening = 1', 'ms_coarsening'),
    ('ms_segments = 0', 'ms_segments'),
    ('ms_inner_iterations = 0', 'ms_inner_iterations'),
    ('ms_aux_decades = 0', 'ms_aux_decades'),
    ('ms_optimality_tol = 0', 'ms_optimality_tol'),
    ('ms_final_grad_tol = 0', 'ms_final_grad_tol'),
    ('ms_final_grad_tol = 1e-11', 'ms_final_grad_tol'),
    ('ms_max_penalty = 5', 'ms_max_penalty'),
])
def test_an_ms_setting_out_of_range_is_refused_at_load(tmp_path, line, key):
    """#915 and its neighbours: a value the schedule or the ladder cannot use is refused by
    name, where it used to stall every rung (a penalty of 1 or less), be clamped to 1 without
    a word (ms_parallel_segments), or fail only once the run started."""
    model = _decay_bngl(tmp_path / 'decay.bngl')
    exp = _exp_file(tmp_path / 'd.exp', [0.0, 1.0, 2.0], [1.0, 0.6, 0.4], 'A_tot')
    with pytest.raises(PybnfError, match=key):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
              'job_type = ms', 'objective = sos', 'uniform_var = k_deg 0.01 5',
              'experiment: d, data: %s' % exp, line)


def test_a_penalty_just_above_one_loads(tmp_path):
    model = _decay_bngl(tmp_path / 'decay.bngl')
    exp = _exp_file(tmp_path / 'd.exp', [0.0, 1.0, 2.0], [1.0, 0.6, 0.4], 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = k_deg 0.01 5',
                 'experiment: d, data: %s' % exp, 'ms_penalty = 1.5',
                 'ms_final_grad_tol = 1e-9')
    assert conf.config['ms_penalty'] == 1.5
    assert conf.config['ms_final_grad_tol'] == 1e-9


def test_nearest_row_matching_is_refused_for_ms(tmp_path):
    """Under ind_var_rounding = 1 the ordinary path scores a datum at t = 0.4 against the
    nearest row of the action's grid, t = 0; a segment is simulated at t = 0.4 itself. On
    an integer grid with data at 0.4, 1.4, 2.4 the ordinary fit is k = 2.077 and ms's was
    k = 1.5, with an objective the ordinary path cannot reproduce."""
    model = _decay_bngl(tmp_path / 'r.bngl', action=(
        'simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc"})'))
    exp = _exp_file(tmp_path / 'tc.exp', [0.4, 1.4, 2.4],
                    np.exp(-1.5 * np.array([0.4, 1.4, 2.4])), 'A_tot')
    with pytest.raises(PybnfError, match='ind_var_rounding = 1'):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
              'model = %s : %s' % (model, exp), 'job_type = ms', 'objective = sos',
              'ind_var_rounding = 1', 'uniform_var = k_deg 0.1 10')


# ---------------------------------------------------------------------------
# #959: a column mean is the whole series'
# ---------------------------------------------------------------------------

def _decay_series():
    t = np.arange(11.0)
    measured = 70.0 * np.exp(-0.5 * t) + 30.0 * np.exp(-0.1 * t)
    return t, measured


def test_a_segment_answers_for_the_whole_series_column_mean():
    t, measured = _decay_series()
    whole = Data.from_columns(np.column_stack([t, measured]), ['time', 'Atot'])
    piece = _subset_rows(whole, [8, 9, 10])
    assert isinstance(piece, SegmentData)
    assert np.allclose(piece['Atot'], measured[8:])
    assert piece.column_mean('Atot') == pytest.approx(np.mean(measured), rel=1e-15)


def test_segments_of_a_continuous_trajectory_score_what_the_series_scores():
    """At a trajectory that joins up, the segmented ave_norm_sos is the series' own, by hand:
    sum((sim - data) / mean(data))**2 over every point. Each segment used to divide by its
    own rows' mean, and four segments of this decay scored 0.386 against the series' 0.161."""
    t, measured = _decay_series()
    simulated = 100.0 * np.exp(-0.3 * t)
    exp = Data.from_columns(np.column_stack([t, measured]), ['time', 'Atot'])
    sim = Data.from_columns(np.column_stack([t, simulated]), ['time', 'Atot'])
    by_hand = np.sum(((simulated - measured) / np.mean(measured)) ** 2)
    objective = AveNormSumOfSquaresObjective()
    pieces = [[0, 1, 2], [3, 4], [5, 6, 7], [8, 9, 10]]
    segmented = sum(objective.evaluate(_subset_rows(sim, rows), _subset_rows(exp, rows))
                    for rows in pieces)
    assert segmented == pytest.approx(by_hand, rel=1e-12)


@_end_to_end
def test_every_rung_of_an_ave_norm_sos_fit_lands_on_the_series_optimum(tmp_path, monkeypatch):
    """The oracle is scipy on the closed form 100 exp(-k t) with the series' mean as the
    divisor: k = 0.29001. The 4- and 2-segment rungs used to converge to k = 0.254 and
    0.260, the optima of the per-segment weighting (#959)."""
    t, measured = _decay_series()
    measured = np.round(measured, 4)
    mean = np.mean(measured)
    oracle = minimize_scalar(
        lambda k: 0.5 * np.sum(((100.0 * np.exp(-k * t) - measured) / mean) ** 2),
        bounds=(0.01, 3.0), method='bounded', options={'xatol': 1e-12})
    model = _decay_bngl(tmp_path / 'decay.bngl', a0=100.0)
    exp = _exp_file(tmp_path / 'tc.exp', t, measured, 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = ave_norm_sos', 'experiment: tc, data: %s' % exp,
                 'uniform_var = k_deg 0.01 3', 'start_point = k_deg 0.8',
                 'population_size = 1', 'max_iterations = 30')
    alg = _fit(conf, monkeypatch)
    stages = alg.homotopies[0].stages
    assert [stage.name for stage in stages] == ['m=4', 'm=2', 'm=1']
    for stage in stages:
        assert stage.outer.best.score == pytest.approx(oracle.fun, rel=1e-6), stage.name
    assert H.best_params(alg, ['k_deg'])['k_deg'] == pytest.approx(oracle.x, rel=1e-5)


# ---------------------------------------------------------------------------
# #1049: the per-measurement binding table follows the rows
# ---------------------------------------------------------------------------

def test_a_segment_keeps_its_own_rows_of_the_binding_table():
    data = Data.from_columns(np.array([[0., 1.], [1., 2.], [2., 3.]]), ['time', 'y'])
    data.measurement_params = {'y': {'scale': ['s1', 's2', 's3'], 'offset': ['0', '1', None]}}
    piece = _subset_rows(data, [1, 2])
    assert piece.measurement_params == {'y': {'scale': ['s2', 's3'], 'offset': ['1', None]}}
    assert data.measurement_params['y']['scale'] == ['s1', 's2', 's3']     # untouched


@_end_to_end
def test_ms_fits_a_row_varying_noise_formula(tmp_path, monkeypatch):
    """A noise formula whose sigma is bound per data row (1 before t = 5, 2 from then on).
    Under ms every segment lost the table and the fit stopped asking for one the experiment
    declared (#1049). Zero-noise data, so the truth is the oracle."""
    pytest.importorskip('petab', reason='a noise formula needs the optional pybnf[petab] extra')
    H.require_bng2pl()
    true_k, true_s0 = 0.3, 100.0
    times = np.linspace(0.0, 10.0, 21)
    exp = _exp_file(tmp_path / 'decay.exp', times, true_s0 * np.exp(-true_k * times), 'Stot')
    model = H.strip_actions_block(FIXTURES / 'e2e_ode_decay.bngl',
                                  Path(tmp_path) / 'e2e_ode_decay.bngl')
    binding = {'Stot': {'noiseParameter1_Stot':
                        {float(t): ('1.0' if t < 5.0 else '2.0') for t in times}}}
    conf = H.make_newera_config(
        tmp_path, model, exp,
        {'k': ('uniform_var', 1e-2, 3.0), 'S0': ('uniform_var', 20.0, 400.0)},
        'decay', 'ms', objective='chi_sq', population_size=1, max_iterations=20,
        noise_models={'Stot': 'gaussian, sigma = formula noiseParameter1_Stot'},
        measurement_params=binding)
    alg = _fit(conf, monkeypatch)
    best = H.best_params(alg, ['k', 'S0'])
    assert best['k'] == pytest.approx(true_k, rel=1e-4)
    assert best['S0'] == pytest.approx(true_s0, rel=1e-4)


# ---------------------------------------------------------------------------
# #1038: an action's ODE tolerances
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('text, value', [
    ('1e-8', 1e-8), ('"1e-6/10"', 1e-7), ("'2*5e-9'", 1e-8), ('0', 0.0)])
def test_an_action_tolerance_is_read_as_bngl_arithmetic(text, value):
    assert action_tolerance(text, 'atol', 'here') == pytest.approx(value, rel=1e-12)


@pytest.mark.parametrize('text, why', [
    ('-1e-8', 'at least 0'), ('"1/0"', 'does not evaluate'), ('inf', 'finite'),
    ('abc', 'does not evaluate')])
def test_an_action_tolerance_that_no_integrator_accepts_is_refused(text, why):
    with pytest.raises(PybnfError, match=why):
        action_tolerance(text, 'atol', 'here')


@pytest.mark.parametrize('backend', ['bngsim', 'bionetgen'])
@pytest.mark.parametrize('action', [
    'simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc",atol=>-1e-8})',
    'simulate_ode({t_end=>3,n_steps=>3,suffix=>"tc",rtol=>"1/0"})',
    '1 simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc",atol=>-1})',
    'parameter_scan({parameter=>"k_deg",par_min=>0.1,par_max=>1,n_scan_pts=>3,'
    't_end=>3,suffix=>"tc",rtol=>-1e-6})',
])
def test_a_bad_action_tolerance_is_refused_as_the_configuration_loads(tmp_path, backend,
                                                                      action):
    """Every backend, every fit type: the value is the integrator's, not the fit's."""
    model = _decay_bngl(tmp_path / 'm.bngl', action=action)
    exp = _exp_file(tmp_path / 'tc.exp', [0.0, 1.0, 2.0, 3.0], [1.0, 0.6, 0.4, 0.2],
                    'A_tot')
    with pytest.raises(PybnfError, match=r'(atol|rtol)=>'):
        _load(tmp_path, 'edition = 2', 'bngl_backend = %s' % backend,
              'model = %s : %s' % (model, exp), 'job_type = de', 'objective = sos',
              'population_size = 4', 'max_iterations = 2', 'uniform_var = k_deg 0.1 10')


@pytest.mark.bngsim
def test_an_ms_segment_integrates_at_an_expression_tolerance():
    """ms read atol=>"1e-6/10" with float() and dropped it; the ordinary path ran at 1e-7."""
    from pybnf.bngsim_model import BngsimModel
    from pybnf.bngsim_model.parsing import _parse_simulate_action
    from pybnf.pset import MutationSet
    from pybnf.shooting import NetSegmentBackend
    action = ('simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc",'
              'atol=>"1e-6/10",rtol=>"2e-9"})')
    net = FIXTURES / 'e2e_ode_decay.net'
    model = BngsimModel(net.stem, [action], [('simulate', 'tc')], [], nf=str(net))
    backend = NetSegmentBackend(model, _parse_simulate_action(action), MutationSet(), 'tc')
    kwargs = backend._run_kwargs()
    assert kwargs['atol'] == pytest.approx(1e-7, rel=1e-12)
    assert kwargs['rtol'] == pytest.approx(2e-9, rel=1e-12)


# ---------------------------------------------------------------------------
# #913, #914: where a rung stops
# ---------------------------------------------------------------------------

NOISY_B = [0, 0.353672973, 0.5055614025, 0.5414317706, 0.5188698423, 0.474050717,
           0.4140536731, 0.3609666855, 0.3126692081, 0.2545221202, 0.2112265192,
           0.1803098551, 0.1488497702]


@_end_to_end
def test_the_unsegmented_rung_solves_to_the_runs_own_tolerance(tmp_path, monkeypatch):
    """#913: with ms_segments = 1 the only rung stopped after one inner solve at a gradient
    tolerance of 0.1, at objective 4.78e-4 against an optimum of 5.90e-5. The oracle is
    scipy's least squares on the closed form of B(t)."""
    times = np.arange(13.0)
    data = np.array(NOISY_B)
    fit = least_squares(lambda u: _b_of_t(times, 10 ** u[0], 10 ** u[1]) - data,
                        [-0.4, -0.6], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    oracle_k1, oracle_k2 = 10 ** fit.x
    oracle_obj = 0.5 * np.sum(fit.fun ** 2)
    model = _ab_bngl(tmp_path / 'ab.bngl', 1.0)
    exp = _exp_file(tmp_path / 'b.exp', times, data, 'Btot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'ms_segments = 1',
                 'loguniform_var = k1 0.01 10', 'loguniform_var = k2 0.01 10',
                 'experiment: tc, data: %s' % exp, 'population_size = 1',
                 'max_iterations = 50')
    alg = _fit(conf, monkeypatch)
    homotopy = alg.homotopies[0]
    assert homotopy.stages[-1].outer.stop_reason in ('converged', 'solver_stopped')
    assert 'last stage m=1 ' in homotopy.summary()
    assert alg.trajectory.best_score() == pytest.approx(oracle_obj, rel=1e-6)
    best = H.best_params(alg, ['k1', 'k2'])
    assert best['k1'] == pytest.approx(oracle_k1, rel=1e-4)
    assert best['k2'] == pytest.approx(oracle_k2, rel=1e-4)


@_end_to_end
def test_a_rung_seeded_feasible_with_a_small_gradient_still_moves(tmp_path, monkeypatch):
    """#914: on molar-scale data the gradient at the box centre is below the rungs' early
    inner tolerances, every inner solve returned its start, and the run reported the start
    (k1 = k2 = 0.316, objective 8.2e-7) as its fit. The data are exact at k1 = 0.5,
    k2 = 0.2, so the truth is the oracle."""
    times = np.arange(1.0, 11.0)
    model = _ab_bngl(tmp_path / 'ab.bngl', 0.003)
    exp = _exp_file(tmp_path / 'ab.exp', times, _b_of_t(times, 0.5, 0.2, a0=0.003), 'Btot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'loguniform_var = k1 0.01 10',
                 'loguniform_var = k2 0.01 10', 'experiment: ab, data: %s' % exp,
                 'population_size = 1', 'max_iterations = 25')
    alg = _fit(conf, monkeypatch)
    best = H.best_params(alg, ['k1', 'k2'])
    assert best['k1'] == pytest.approx(0.5, rel=1e-4)
    assert best['k2'] == pytest.approx(0.2, rel=1e-4)
    assert alg.trajectory.best_score() < 1e-14


# ---------------------------------------------------------------------------
# bngsim >= 0.17.3: a knot is a literal start state
# ---------------------------------------------------------------------------

@pytest.mark.bngsim
@pytest.mark.skipif(not BNGSIM_HAS_OUTPUT_SENS,
                    reason='needs a bngsim build with the output_sensitivities feature')
def test_consecutive_knots_on_one_lane_restart_from_literal_states():
    """Three segments on one lane: the model's own start, then two knots, each written over
    the state the previous segment advanced. bngsim >= 0.17.3 refuses a sensitivity run from
    a state an earlier run advanced, so each knot failed. A knot is fixed data: for
    S(t) = z exp(-k dt), dS/dz = exp(-k dt) and dS/dk = -z dt exp(-k dt), with no term
    through z."""
    from pybnf.bngsim_model import BngsimModel
    from pybnf.bngsim_model.parsing import _parse_simulate_action
    from pybnf.pset import FreeParameter, MutationSet, PSet
    from pybnf.shooting import NetSegmentBackend, trace_from_data
    action = 'simulate({method=>"ode",t_start=>0,t_end=>10,n_steps=>10,suffix=>"tc"})'
    net = FIXTURES / 'e2e_ode_decay.net'
    model = BngsimModel(net.stem, [action], [('simulate', 'tc')], [], nf=str(net))
    k = 0.3
    pset = PSet([FreeParameter('k', 'uniform_var', 0.0, 1e6, value=k),
                 FreeParameter('S0', 'uniform_var', 0.0, 1e6, value=100.0)])
    model.param_set = pset
    model.enable_output_sensitivities(params=['k'], ic=['S()'])
    backend = NetSegmentBackend(model, _parse_simulate_action(action), MutationSet(), 'tc')

    backend.simulate(pset, np.linspace(0.0, 3.0, 4), None)
    for start, z in ((3.0, 40.0), (6.0, 25.0)):
        span = 3.0
        trace = trace_from_data(
            backend.simulate(pset, np.linspace(start, start + span, 4), {'S()': z}),
            backend.state_names)
        decay = np.exp(-k * span)
        assert trace.end_state[0] == pytest.approx(z * decay, rel=1e-5)
        assert trace.d_end_ic[0, 0] == pytest.approx(decay, rel=1e-5)
        assert trace.d_end_param[0, 0] == pytest.approx(-z * span * decay, rel=1e-5)


# ---------------------------------------------------------------------------
# Found by the first independent review
# ---------------------------------------------------------------------------

@_end_to_end
def test_a_start_on_smaller_data_is_moved_as_gntr_would_move_it(tmp_path, monkeypatch):
    """#914 a decade further down (A0 = 3e-4): the gradient at the box centre is below
    ms_optimality_tol, so every rung met its test where it started and the run returned the
    start, now labelled converged. The last rung is the ordinary problem and is solved to
    gntr's own tolerance, so it moves. The oracle is the closed form at the start: k1 = k2 =
    10**-0.5, where B(t) = A0 k t exp(-k t)."""
    a0, times = 3e-4, np.arange(1.0, 11.0)
    data = _b_of_t(times, 0.5, 0.2, a0=a0)
    k = 10 ** -0.5
    at_start = 0.5 * np.sum((a0 * k * times * np.exp(-k * times) - data) ** 2)
    model = _ab_bngl(tmp_path / 'ab.bngl', a0)
    exp = _exp_file(tmp_path / 'ab.exp', times, data, 'Btot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'loguniform_var = k1 0.01 10',
                 'loguniform_var = k2 0.01 10', 'experiment: ab, data: %s' % exp,
                 'population_size = 1', 'max_iterations = 25')
    alg = _fit(conf, monkeypatch)
    assert alg.trajectory.best_score() < 1e-2 * at_start
    assert alg.multistart_records()[0].stop_reason.startswith('completed, last stage m=1 ')


def _refined_by_ms(tmp_path, action, *extra):
    model = _decay_bngl(tmp_path / 'm.bngl', action=action)
    exp = _exp_file(tmp_path / 'tc.exp', [0.0, 1.0, 2.0, 3.0],
                    np.exp(-0.5 * np.array([0.0, 1.0, 2.0, 3.0])), 'A_tot')
    return _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = de', 'objective = sos',
                 'population_size = 4', 'max_iterations = 2', 'refine = 1',
                 'refine_method = ms', 'uniform_var = k_deg 0.1 10', *extra)


@pytest.mark.parametrize('action, extra, why', [
    ('simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc",steady_state=>1})', (),
     'steady_state=>1'),
    ('simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc",stop_if=>"A_tot<0.1"})', (),
     'stop_if'),
    ('simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc"})', ('ms_knots = 7',),
     'knot'),
    ('simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc"})',
     ('ms_max_iterations = 0',), 'ms_max_iterations'),
])
def test_an_ms_refine_is_refused_before_the_search(tmp_path, action, extra, why):
    """The refiner is built only once the search has finished, so its gates used to fire
    after the whole search; each is now asked as the configuration loads, by the key that
    chose ms."""
    with pytest.raises(PybnfError, match=why) as err:
        _refined_by_ms(tmp_path, action, *extra)
    if why != 'knot':
        assert 'refine_method = ms' in str(err.value.message)


def test_an_action_flag_is_read_as_bngl_arithmetic():
    """steady_state=>2-1 is on for the ordinary path (BNGL arithmetic, then int); ms read it
    with float(), took it as off, and fitted a run the ordinary path stops early."""
    with pytest.raises(PybnfError, match='steady_state=>1'):
        MS._require_simple_net_action(None, {'steady_state': '2-1', 'suffix': 'tc'}, 'tc')
    with pytest.raises(PybnfError, match='continues from a previous'):
        MS._require_simple_net_action(None, {'continue': '"0.5*2"', 'suffix': 'tc'}, 'tc')


_EVENT_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="ev">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="S" compartment="c" initialConcentration="100" hasOnlySubstanceUnits="false"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5" constant="true"/></listOfParameters>
    <listOfReactions>
      <reaction id="deg" reversible="false" fast="false">
        <listOfReactants><speciesReference species="S" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k</ci><ci>S</ci></apply></math></kineticLaw>
      </reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="dose" useValuesFromTriggerTime="true">
        <trigger initialValue="false" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><geq/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>5</cn></apply></math></trigger>
        <listOfEventAssignments><eventAssignment variable="S"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>100</cn></math></eventAssignment></listOfEventAssignments>
      </event>
    </listOfEvents>
  </model>
</sbml>
"""


@pytest.mark.bngsim_sbml
def test_an_sbml_model_with_events_is_refused_for_ms(tmp_path):
    """A knot carries the species; an event's trigger state does not cross it, so a segment
    that starts after the trigger time cannot be the model's own trajectory."""
    xml = Path(tmp_path) / 'ev.xml'
    xml.write_text(_EVENT_SBML)
    exp = _exp_file(tmp_path / 'tc.exp', np.linspace(0, 10, 11), np.ones(11), 'S')
    with pytest.raises(PybnfError, match='1 event'):
        _load(tmp_path, 'edition = 2', 'model: %s' % xml, 'sbml_backend = bngsim',
              'job_type = ms', 'objective = sos', 'uniform_var = k 0.01 3',
              'experiment: tc, data: %s' % exp)


def test_t_start_on_an_experiment_with_data_is_refused(tmp_path):
    """Its simulation starts at t = 0 and outputs at the data's times, so the field was
    dropped and every fit type scored the model run from 0."""
    model = _decay_bngl(tmp_path / 'decay.bngl')
    times = np.array([1.0, 2.0, 3.0])
    exp = _exp_file(tmp_path / 'tc.exp', times, np.exp(-1.5 * (times - 1.0)), 'A_tot')
    with pytest.raises(PybnfError, match='t_start: 1'):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
              'job_type = de', 'objective = sos', 'uniform_var = k_deg 0.1 10',
              'experiment: tc, data: %s, t_start: 1' % exp)


@pytest.mark.parametrize('fit, extra', [
    ('gntr', ()), ('ms', ()), ('de', ('refine = 1', 'refine_method = lbfgs'))])
def test_a_column_joint_objective_is_refused_for_a_gradient_fit(tmp_path, fit, extra):
    """kl and wasserstein compare whole columns' distributions, with no per-point residual
    to differentiate; a gradient fit ended with "an unknown error" at its first gradient."""
    model = _decay_bngl(tmp_path / 'decay.bngl')
    exp = _exp_file(tmp_path / 'tc.exp', [0.0, 1.0, 2.0], [1.0, 0.6, 0.4], 'A_tot')
    with pytest.raises(PybnfError, match='column-joint'):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
              'job_type = %s' % fit, 'profile_objective = kl', 'uniform_var = k_deg 0.1 10',
              'experiment: tc, data: %s' % exp, *extra)


def test_a_fraction_for_a_whole_number_key_is_refused_by_name():
    with pytest.raises(PybnfError, match='population_size takes a whole number; got 2.5'):
        ploop(['population_size = 2.5\n'])


# ---------------------------------------------------------------------------
# Found by the second independent review
# ---------------------------------------------------------------------------

def test_time_error_is_refused_for_an_ms_refine_before_the_search(tmp_path):
    model = _decay_bngl(tmp_path / 'decay.bngl')
    times = np.linspace(0.0, 4.0, 9)
    exp = _exp_file(tmp_path / 'tc.exp', times, np.exp(-0.5 * times), 'A_tot')
    with pytest.raises(PybnfError, match='refine_method = ms'):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
              'job_type = de', 'population_size = 4', 'refine = 1', 'refine_method = ms',
              'noise_model = gaussian, sigma = fix_at 0.02, time_error = truncated_normal, '
              'sigma_t = fix_at 0.3', 'uniform_var = k_deg 0.1 10',
              'experiment: tc, data: %s, t_end: 6' % exp)


@pytest.mark.bngsim
def test_a_gradient_refiner_refuses_a_model_sent_to_bng2pl_before_the_search(tmp_path,
                                                                              monkeypatch):
    """bngl_backend = auto sends a model whose action the bngsim bridge does not take to
    BNG2.pl, which has no forward sensitivities. The refiner is handed the search's own
    models, and used to refuse them only once it was built, after the whole search."""
    H.require_bng2pl()
    model = _decay_bngl(tmp_path / 'm.bngl', action=(
        'simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc",max_sim_steps=>100000})'))
    exp = _exp_file(tmp_path / 'tc.exp', [0.0, 1.0, 2.0, 3.0],
                    np.exp(-0.5 * np.array([0.0, 1.0, 2.0, 3.0])), 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'model = %s : %s' % (model, exp), 'job_type = de',
                 'objective = sos', 'population_size = 4', 'max_iterations = 2',
                 'refine = 1', 'refine_method = ms', 'uniform_var = k_deg 0.1 10')
    with pytest.raises(PybnfError, match=r'refine_method = ms\) requires the bngsim'):
        H.build(conf, 'de')


def test_t_start_zero_on_an_experiment_with_data_states_the_default(tmp_path):
    model = _decay_bngl(tmp_path / 'decay.bngl')
    exp = _exp_file(tmp_path / 'tc.exp', [0.0, 1.0, 2.0], [1.0, 0.6, 0.4], 'A_tot')
    _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
          'job_type = de', 'objective = sos', 'uniform_var = k_deg 0.1 10',
          'experiment: tc, data: %s, t_start: 0' % exp)


def test_a_dose_response_under_ms_is_refused_as_one(tmp_path):
    model = _decay_bngl(tmp_path / 'decay.bngl')
    exp = _exp_file(tmp_path / 'dr.exp', [0.1, 0.5, 1.0], [0.9, 0.6, 0.4], 'A_tot')
    Path(exp).write_text(Path(exp).read_text().replace('time', 'k_deg'))
    with pytest.raises(PybnfError, match='parameter scan'):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
              'job_type = ms', 'objective = sos', 'uniform_var = A0 0.1 10',
              'experiment: dr, data: %s' % exp)


@pytest.mark.parametrize('text, on', [('1', True), ('0', False), ('2-1', True),
                                      ('"0.5*2"', True), ('0.5', True), ('-1', True)])
def test_an_action_flag_reads_bngl_arithmetic(text, on):
    from pybnf.bngsim_model.expressions import action_flag
    assert action_flag(text, 'steady_state', 'here') is on


@pytest.mark.parametrize('text', ['true', '1/0', '', 'inf'])
def test_an_action_flag_that_is_not_a_number_is_refused(text):
    """'true' and an empty value were off on the segment backend; 1/0 failed every
    simulation on the ordinary path as a property of the point."""
    from pybnf.bngsim_model.expressions import action_flag
    with pytest.raises(PybnfError, match='steady_state=>'):
        action_flag(text, 'steady_state', 'here')


# ---------------------------------------------------------------------------
# Found by the third independent review
# ---------------------------------------------------------------------------

_NF_AB = """begin model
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
  %s
end actions
"""


@pytest.mark.bngsim
@pytest.mark.bngsim_nfsim
def test_a_gradient_fit_of_a_network_free_model_is_refused_by_name(tmp_path):
    """A network-free model inherits the sensitivity hook and has no sensitivities; a gradient
    fit of it ended in an AttributeError, on main as on the branch."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'nf.bngl'
    model.write_text(_NF_AB % 'simulate({method=>"nf",t_end=>10,n_steps=>10,suffix=>"tc"})')
    times = np.linspace(0.0, 10.0, 11)
    exp = _exp_file(tmp_path / 'tc.exp', times, _b_of_t(times, 0.5, 0.2, 2000.0), 'Btot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = gntr', 'objective = sos',
                 'uniform_var = k1 0.05 3', 'uniform_var = k2 0.05 3')
    with pytest.raises(PybnfError, match='job_type = gntr.*network-free'):
        H.build(conf, 'gntr')


@pytest.mark.bngsim
@pytest.mark.bngsim_nfsim
def test_a_network_free_action_reads_its_numbers_as_bngl_arithmetic(tmp_path, monkeypatch):
    """The network-free bridge read t_end, n_steps and print_functions with float(), so
    t_end=>"5*2" and print_functions=>2-1, which the .net bridge and BNG2.pl read as 10 and
    on, failed. The run must output at t = 0..10 and score the function column."""
    H.require_bng2pl()
    H.install(monkeypatch)
    model = Path(tmp_path) / 'nf.bngl'
    model.write_text((_NF_AB % 'simulate({method=>"nf",t_end=>"5*2",n_steps=>"2*5",'
                      'suffix=>"tc",print_functions=>2-1})').replace(
        'begin reaction rules', 'begin functions\n  Bhalf() = Btot/2\nend functions\n'
                                'begin reaction rules'))
    times = np.linspace(0.0, 10.0, 11)
    exp = _exp_file(tmp_path / 'tc.exp', times, _b_of_t(times, 0.5, 0.2, 1000.0), 'Bhalf')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = de', 'objective = sos',
                 'population_size = 4', 'max_iterations = 1', 'random_seed = 3',
                 'uniform_var = k1 0.45 0.55', 'uniform_var = k2 0.18 0.22')
    alg = H.build(conf, 'de')
    H.drive(alg)
    # Stochastic, so the score is not zero; it is finite only if every row was simulated.
    assert np.isfinite(alg.trajectory.best_score())


# ---------------------------------------------------------------------------
# Found by the fourth independent review
# ---------------------------------------------------------------------------

@pytest.mark.bngsim
def test_a_gradient_refiner_refuses_a_scored_stochastic_run_before_the_search(tmp_path):
    """A scored method=>"ssa" has no forward sensitivities; the backend refused it per
    evaluation, which for a refine_method came after the whole search (as on main)."""
    H.require_bng2pl()
    model = _decay_bngl(tmp_path / 'm.bngl', action=(
        'simulate({method=>"ssa",t_end=>3,n_steps=>3,suffix=>"tc"})'))
    exp = _exp_file(tmp_path / 'tc.exp', [0.0, 1.0, 2.0, 3.0], [1.0, 0.6, 0.4, 0.2], 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (model, exp), 'job_type = de', 'objective = sos',
                 'population_size = 4', 'max_iterations = 2', 'refine = 1',
                 'refine_method = gntr', 'uniform_var = k_deg 0.1 10')
    with pytest.raises(PybnfError, match=r"refine_method = gntr.*method 'ssa'"):
        H.build(conf, 'de')


@_end_to_end
def test_ms_stops_once_min_objective_is_reached(tmp_path, monkeypatch):
    """Every fit type on the propose/score loop stops at min_objective; ms drives its own
    search and ran every start to convergence instead."""
    t = np.arange(0.0, 10.01, 0.5)
    model = _ab_bngl(tmp_path / 'ab.bngl', 1.0)
    exp = _exp_file(tmp_path / 'ab.exp', t, _b_of_t(t, 0.5, 0.2), 'Btot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.01 3',
                 'uniform_var = k2 0.01 3', 'experiment: ab, data: %s' % exp,
                 'population_size = 3', 'max_iterations = 25', 'min_objective = 1e6')
    alg = _fit(conf, monkeypatch)
    assert len(alg.homotopies) == 1
    assert alg.homotopies[0].stop_reason == 'stopped'


def test_the_lwf_segment_reads_a_fractional_flag_as_on():
    """The Liu-West filter's segment integrator read steady_state=>0.5 as off with int(),
    where every other bngsim path now reads a setting as on when it is not zero."""
    from pybnf.bngsim_model.segment import _field_in_force
    assert _field_in_force('m', 'simulate(...)', 'steady_state', '0.5') is True
    assert _field_in_force('m', 'simulate(...)', 'steady_state', '0') is False


@pytest.mark.parametrize('text, on', [('1-1', False), ('2-1', True), ('"0.5*2"', True),
                                      ('0', False), ('1', True)])
def test_an_output_key_reads_a_continue_flag_as_the_run_reads_it(text, on):
    """continue=>1-1 was keyed as a continuation of the run before it, whatever the
    expression evaluated to, while the run read it as off."""
    from pybnf.bngsim_model.expressions import action_flag
    from pybnf.output_keys import _truthy
    assert _truthy(text) is on
    assert action_flag(text, 'continue', 'here') is on


# ---------------------------------------------------------------------------
# Found by the seventh independent review
# ---------------------------------------------------------------------------

_PRODUCT = """begin model
begin parameters
  A0  1e6
  kp  1e-9
  kc  0.3
end parameters
begin molecule types
  A()
  C()
end molecule types
begin seed species
  A()  A0
end seed species
begin observables
  Molecules Ctot C()
end observables
begin reaction rules
  A() -> A() + C()  kp
  C() -> 0  kc
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ode",t_end=>10,n_steps=>10,suffix=>"tc"})
end actions
"""


@pytest.mark.bngsim
@needs_sensitivities[0]
@needs_sensitivities[1]
def test_a_species_declared_at_zero_is_scaled_by_what_it_reaches(tmp_path):
    """C is declared at 0 and reaches kp A0 / kc (1 - e^(-kc t)), at most 2.9e-3 by t = 10,
    beside A at 1e6. It used to inherit the median of the positive declarations, 1e6, as its
    continuity scale, so a knot holding 100 times C read as a scaled defect of 2.5e-7: feasible.
    Its scale is now what the seeding run says it reaches (the closed form), and the same knot
    reads as a defect of order one."""
    H.require_bng2pl()
    path = Path(tmp_path) / 'product.bngl'
    path.write_text(_PRODUCT)
    times = np.arange(0.0, 10.5, 1.0)
    reach = 1e-9 * 1e6 / 0.3 * (1.0 - np.exp(-0.3 * times))
    exp = _exp_file(tmp_path / 'tc.exp', times, reach, 'Ctot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s' % (path, exp), 'job_type = ms', 'objective = sos',
                 'uniform_var = kc 0.05 3')
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    from pybnf.shooting import seed_stage
    stage = seed_stage(specs, 2, alg.objective, alg.variables, alg._pset_from_u, [0.3])
    u = stage.layout.initial_point([0.3])
    experiment = stage.experiments[0]
    scale = dict(zip(experiment.state_names, stage._scales[experiment.key]))
    assert scale['C()'] == pytest.approx(np.max(reach), rel=1e-4)
    assert scale['A()'] == pytest.approx(1e6, rel=1e-9)
    block = experiment.grid.block_names[0]
    index = stage.layout.names.index('%s::C()' % block)
    tampered = u.copy()
    tampered[index] = np.log10(100.0 * 10.0 ** u[index])
    assert stage.equality_at(tampered).defect_norm > 1.0


# ---------------------------------------------------------------------------
# A knot carried between rungs is carried as the state it holds
# ---------------------------------------------------------------------------

@_end_to_end
@pytest.mark.parametrize('held_a, carried_a', [(1e-8, 'carried'), (-1e-14, 'seeded')])
def test_a_knot_is_carried_to_the_next_rung_as_the_state_it_holds(tmp_path, held_a, carried_a):
    """Each rung offsets a knot coordinate by 1e-12 of the scale it is seeded at, so the same
    coordinate is a different state on two rungs. The four-segment rung is seeded at
    ``A0 = 1e6`` (A's offset 1e-6) and the two-segment rung at ``A0 = 1e-3`` (1e-15). The four-
    segment rung's knot at t = 4 is made to hold ``A = held_a``, ``B = 1e-6``; carried into
    the two-segment rung it must hold the same states. Carried as a coordinate it held A at
    about 1e-6 (a hundred times 1e-8) and B at 1.5e-6 instead. (An exact 0 carried where the
    trajectory is 0 on both rungs is the eighth review's zero-ligand test.)

    ``-1e-14`` is a state the second rung's coordinate cannot hold (it is below minus its
    offset), so that coordinate keeps the second rung's own seed, the closed form's
    ``A0 e^(-k1 4)``; B is still carried. The second rung's score at the carried point is the
    closed form of the two segments: the unbroken series from ``A0`` before the knot, and the
    one restarted from the carried states after it."""
    H.require_bng2pl()
    from pybnf.shooting import seed_stage
    from pybnf.shooting.problem import _knot_coordinate, _knot_value
    model = _ab_bngl(Path(tmp_path) / 'ab.bngl', 1.0)
    times = np.arange(0.0, 8.5, 0.5)
    k1, k2, a0 = 0.5, 0.2, 1e-3
    measured = _b_of_t(times, 0.6, 0.15, a0)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times, measured,
                                                        'Btot'),
                 'job_type = ms', 'objective = sos', 'uniform_var = k1 0.05 3',
                 'uniform_var = k2 0.05 3', 'loguniform_var = A0 1e-6 1e8')
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()

    def point(value):
        values = {'k1': k1, 'k2': k2, 'A0': np.log10(value)}
        return np.array([values[v.name] for v in alg.variables], dtype=float)

    first = seed_stage(specs, 4, alg.objective, alg.variables, alg._pset_from_u, point(1e6))
    second = seed_stage(specs, 2, alg.objective, alg.variables, alg._pset_from_u, point(a0))
    experiment, = second.experiments
    knot, = experiment.grid.knot_times
    block, = experiment.grid.block_names
    assert knot == 4.0 and block in first.layout.block_names
    names = list(experiment.state_names)
    key = experiment.key
    # The offsets are each rung's own: A's scale is A0 at the point each is seeded at.
    assert first._offsets[key][names.index('A()')] == pytest.approx(1e-12 * 1e6, rel=1e-9)
    assert second._offsets[key][names.index('A()')] == pytest.approx(1e-12 * a0, rel=1e-9)

    held = {'A()': held_a, 'B()': 1e-6}
    left = first.layout.initial_point(point(a0))
    values = np.array([held[name] for name in names])
    with np.errstate(invalid='ignore'):
        coordinate = np.log10(values + first._offsets[key])
    left[first.layout.slice_of(block)] = coordinate
    # What the first rung holds: 1e-8 to within the 2e-22 its offset of 1e-6 resolves.
    holds = dict(zip(names, _knot_value(coordinate, first._offsets[key])))
    assert holds['A()'] == pytest.approx(held_a, rel=1e-6)
    assert holds['B()'] == pytest.approx(1e-6, rel=1e-12)

    carried = second.carried_from(first, left)
    state = dict(zip(names, second._knot_state(carried, experiment, 1).values()))
    a_knot = a0 * np.exp(-k1 * knot)
    assert state['B()'] == pytest.approx(holds['B()'], rel=1e-12)
    if carried_a == 'carried':
        expected_a = held_a
        assert state['A()'] == pytest.approx(holds['A()'], rel=1e-12)
    else:
        expected_a = a_knot
        seed = second.layout.block(block).initial[names.index('A()')]
        assert carried[second.layout.slice_of(block)][names.index('A()')] == seed
        assert seed == pytest.approx(_knot_coordinate(a_knot, second._offsets[key])[
            names.index('A()')], abs=1e-7)
        assert state['A()'] == pytest.approx(a_knot, rel=1e-6)

    late = times >= knot
    tau = times - knot
    restarted = 1e-6 * np.exp(-k2 * tau) + expected_a * k1 / (k2 - k1) * (
        np.exp(-k1 * tau) - np.exp(-k2 * tau))
    b_segmented = np.where(late, restarted, _b_of_t(times, k1, k2, a0))
    expected = 0.5 * np.sum((b_segmented - measured) ** 2)
    assert second.objective_at(carried).value == pytest.approx(expected, rel=1e-6)


@_end_to_end
def test_a_rung_after_a_start_twenty_decades_too_large_converges(tmp_path, monkeypatch):
    """Exponential growth ``X' = k X`` from 1 over ten time units, fitted over
    ``uniform_var = k 0.1 10``: the default start is the centre, k = 5.05, where X reaches
    8.5e21. The four-segment rung moves k to the bottom of the box, where X is of order 1.
    With one offset for the whole ladder (1e-12 of 8.5e21), the two-segment rung seeded there
    held X(5) only to within 4e-6 and ended "stalled" where it was seeded, at an objective of
    3.8e4; with its own offset it is feasible at its seed and converges on the fit, as it did
    before. The fit is scipy's least squares on the closed form."""
    model = Path(tmp_path) / 'growth.bngl'
    model.write_text(
        'begin model\nbegin parameters\n  k 0.5\n  kp 0.3\nend parameters\n'
        'begin molecule types\n  X()\n  P()\nend molecule types\n'
        'begin seed species\n  X() 1\n  P() 0\nend seed species\n'
        'begin observables\n  Molecules Xtot X()\n  Molecules Ptot P()\nend observables\n'
        'begin reaction rules\n  X() -> X() + X() k\n  X() -> X() + P() kp\n'
        'end reaction rules\nend model\n')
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
                 'uniform_var = k 0.1 10', 'uniform_var = kp 0.05 2',
                 'experiment: g, data: %s' % exp)

    def residuals(q):
        model_x, model_p = closed(q[0], q[1])
        return np.concatenate([(model_x - x) / sd_x, (model_p - p) / sd_p])
    oracle = least_squares(residuals, [0.5, 0.3], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    optimum = 0.5 * np.sum(oracle.fun ** 2)

    alg = _fit(conf, monkeypatch)
    result, = alg.homotopies
    stages = {stage.name: stage for stage in result.stages}
    assert list(stages) == ['m=4', 'm=2', 'm=1']
    two = stages['m=2'].outer
    assert two.stop_reason == 'converged', result.trace()
    assert two.best_score == pytest.approx(optimum, rel=1e-4), result.trace()
    assert alg.trajectory.best_score() == pytest.approx(optimum, rel=1e-6)


# ---------------------------------------------------------------------------
# A run that certifies no fit says why
# ---------------------------------------------------------------------------

_ROOT_LAW = """begin model
begin parameters
  k  1.0
end parameters
begin molecule types
  L()
  R()
  Rp()
end molecule types
begin seed species
  L()  k
  R()  1
end seed species
begin observables
  Molecules Rptot Rp()
  Molecules Ltot L()
end observables
begin functions
  act() = (Ltot - k)^0.5
end functions
begin reaction rules
  R() -> Rp()  act()
end reaction rules
end model
"""


@_end_to_end
@pytest.mark.parametrize('fit', ['ms', 'gntr'])
def test_a_fit_whose_sensitivities_fail_everywhere_ends_with_the_simulators_reason(
        tmp_path, monkeypatch, fit):
    """``(L - k)^0.5`` with ``L`` seeded at ``k``: the rate law is 0, but its derivatives in k
    and in L are both infinite, and L's sensitivity to k is 1, so the forward sensitivities
    cannot be computed at any parameter point. ``gntr`` ends with the simulator's message. (The model was
    ``k L^0.5`` at ``L = 0`` until #1119. bngsim 0.20.0 reads an infinite slope times a zero
    sensitivity as 0 (lanl/bngsim#1939), so its sensitivities in k are computed, and ``gntr``
    fit it.) ``ms`` scores each failed segment as a failed point, and used to
    end with no fit, "Fitting complete" and an exit status of 0, the message dropped; it now
    ends as gntr does, naming the start and the simulator's reason."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'root.bngl'
    model.write_text(_ROOT_LAW)
    times = np.linspace(0.0, 4.0, 9)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'model: %s' % model,
                 'experiment: tc, data: %s' % _exp_file(tmp_path / 'tc.exp', times,
                                                        np.zeros(times.size), 'Rptot'),
                 'job_type = %s' % fit, 'objective = sos', 'uniform_var = k 0.1 10')
    H.install(monkeypatch)
    alg = H.build(conf, fit)
    with pytest.raises(PybnfError) as raised:
        H.drive(alg)
    message = str(raised.value)
    assert 'CVODE' in message or 'sensitivit' in message, message
    if fit == 'ms':
        assert 'job_type = ms certified no fit' in message
        assert 'Start 1:' in message and 'could not be evaluated' in message
        assert len(alg.trajectory) == 0


# ---------------------------------------------------------------------------
# Two models that score an experiment under the same suffix
# ---------------------------------------------------------------------------

def test_an_experiment_suffix_two_models_share_is_qualified_by_its_model():
    """The suffix alone names an experiment's knots unless two models share it; then both
    are qualified by their model. A qualified name that still reads as another experiment's
    is refused, naming the experiments."""
    from pybnf.algorithms.optimizers.multiple_shooting import _experiment_labels
    assert _experiment_labels([('m1', 'tc'), ('m1', 'dose'), ('m2', 'tc')]) == {
        ('m1', 'tc'): 'm1.tc', ('m1', 'dose'): 'dose', ('m2', 'tc'): 'm2.tc'}
    with pytest.raises(PybnfError, match=r"experiment 'tc' of model 'm1' and experiment "
                                         r"'m1\.tc' of model 'x' all read as 'm1\.tc'"):
        _experiment_labels([('m1', 'tc'), ('m2', 'tc'), ('x', 'm1.tc')])
    with pytest.raises(PybnfError, match="already contains '@'"):
        _experiment_labels([('m@1', 'tc'), ('m2', 'tc')])


def _decay_tc(path, a0):
    """``A() -> 0`` at ``k_deg`` from ``A0``, scored by a ``simulate`` action of suffix tc."""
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
def test_each_of_two_models_sharing_a_suffix_holds_its_own_state_at_its_knot(tmp_path):
    """Two decays sharing ``k_deg`` and the suffix tc, from ``A0 = 1`` and ``A0 = 1000``. At
    ``k_deg = 0.4`` the two-segment rung's knot (t = 2) of each must hold that model's own
    ``A0 e^(-0.8)``, not the other's, under its own name, and the rung's score at its seed is
    the closed form of both series."""
    H.require_bng2pl()
    from pybnf.shooting import seed_stage
    times = np.linspace(0.0, 4.0, 9)
    files = {}
    for name, a0 in (('m1', 1.0), ('m2', 1000.0)):
        (Path(tmp_path) / name).mkdir()
        files[name] = (_decay_tc(Path(tmp_path) / ('%s.bngl' % name), a0),
                       _exp_file(Path(tmp_path) / name / 'tc.exp', times,
                                 a0 * np.exp(-0.7 * times), 'A_tot'), a0)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 *['model = %s : %s' % files[name][:2] for name in ('m1', 'm2')],
                 'job_type = ms', 'objective = sos', 'uniform_var = k_deg 0.1 10')
    alg = H.build(conf, 'ms')
    alg._setup_gradient_path()
    specs = alg._build_specs()
    stage = seed_stage(specs, 2, alg.objective, alg.variables, alg._pset_from_u, [0.4])
    u = stage.layout.initial_point([0.4])
    assert sorted(stage.layout.block_names) == ['m1.tc@1/2', 'm2.tc@1/2']
    expected = 0.0
    for experiment in stage.experiments:
        a0 = files[experiment.key[0]][2]
        assert experiment.grid.block_names == ('%s.tc@1/2' % experiment.key[0],)
        assert experiment.grid.knot_times == (2.0,)
        held = stage._knot_state(u, experiment, 1)['A()']
        assert held == pytest.approx(a0 * np.exp(-0.8), rel=1e-6)
        expected += 0.5 * np.sum((a0 * np.exp(-0.4 * times) - a0 * np.exp(-0.7 * times)) ** 2)
    assert stage.equality_at(u).defect_norm < 1e-6
    assert stage.objective_at(u).value == pytest.approx(expected, rel=1e-6)


# ---------------------------------------------------------------------------
# Checks made before a refine's search see what the refiner will see
# ---------------------------------------------------------------------------

_SSA_THEN_ODE = """begin model
begin parameters
  A0  100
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
begin reaction rules
  A() -> 0  k_deg
end reaction rules
end model
begin actions
  generate_network({overwrite=>1})
  simulate({method=>"ssa",t_start=>0,t_end=>4,n_steps=>4,suffix=>"q"})
  resetConcentrations()
  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})
end actions
"""


@_end_to_end
@pytest.mark.parametrize('read, refused', [('q', True), ('tc', False)])
def test_an_output_a_constraint_reads_by_name_is_judged_before_a_gradient_fit(
        tmp_path, monkeypatch, read, refused):
    """A constraint on the ODE experiment tc that reads another output by name
    (``q.A_tot < 50 at q.time=2``) makes q a scored output of a gradient fit (#977). q is an
    ``ssa`` run, which has no forward sensitivities, so a gradient fit is refused, naming q,
    before it simulates anything; the backend used to refuse it only at the first evaluation,
    which under a refine came after the whole search. Reading tc itself is the control: tc is
    an ODE run and the check passes it."""
    H.require_bng2pl()
    model = Path(tmp_path) / 'm.bngl'
    model.write_text(_SSA_THEN_ODE)
    times = np.linspace(0.0, 4.0, 9)
    tc = _exp_file(tmp_path / 'tc.exp', times, 100.0 * np.exp(-0.7 * times), 'A_tot')
    prop = Path(tmp_path) / 'tc.prop'
    prop.write_text('%s.A_tot < 50 at %s.time=2 weight 1\n' % (read, read))
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim',
                 'model = %s : %s, %s' % (model, tc, prop), 'objective = sos',
                 'uniform_var = k_deg 0.1 10', 'job_type = gntr')
    H.install(monkeypatch)
    if refused:
        # Refused as the fit sets its models up, before anything is simulated.
        with pytest.raises(PybnfError, match=r"cannot differentiate the scored output 'q'.*"
                                             r"'ssa'"):
            H.build(conf, 'gntr')
    else:
        alg = H.build(conf, 'gntr')
        type(alg).check_models(alg.model_list, alg.config)


@_end_to_end
def test_ms_knots_outside_one_of_two_models_sharing_a_suffix_name_that_model(tmp_path):
    """Two models score tc, one over t in [0, 4] and one over [0, 2]; ``ms_knots = 3`` lies
    outside the second's horizon. The refusal, made as the configuration loads, names the
    experiment as its knots are named, ``m2.tc``, so it says which model's tc is too short."""
    H.require_bng2pl()
    files = []
    for name, t_end in (('m1', 4), ('m2', 2)):
        (Path(tmp_path) / name).mkdir()
        times = np.linspace(0.0, t_end, 2 * t_end + 1)
        text = Path(_decay_tc(Path(tmp_path) / ('%s.bngl' % name), 1.0)).read_text()
        Path(tmp_path, '%s.bngl' % name).write_text(
            text.replace('t_end=>4,n_steps=>8', 't_end=>%d,n_steps=>%d' % (t_end, 2 * t_end)))
        files.append('model = %s : %s' % (Path(tmp_path) / ('%s.bngl' % name), _exp_file(
            Path(tmp_path) / name / 'tc.exp', times, np.exp(-0.7 * times), 'A_tot')))
    with pytest.raises(PybnfError, match=r"m2\.tc"):
        _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', *files, 'job_type = ms',
              'objective = sos', 'uniform_var = k_deg 0.1 10', 'ms_knots = 3')


# ---------------------------------------------------------------------------
# A knot is never a rounding error from a measurement
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('placement', ['equal_time', 'explicit'])
def test_no_segment_starts_a_rounding_error_before_its_first_output(placement):
    """Decimal time grids as a data file spells them (``float('0.9')``), 13 step sizes by 4 to
    40 intervals, cut into 2 to 9 segments. ``0.75 * 1.2`` is ``0.8999999999999999``: an
    equal-time knot one unit in the last place below the datum at 0.9, so the segment starting
    there had to integrate to a first output a rounding error away, which CVODE refuses at
    every point, and the whole rung could not be evaluated. Every knot must now be a
    measurement time or clearly apart from every one, and no segment's output grid may hold
    two times closer than a millionth of the horizon. Explicit knots written the same way
    (``float('0.9')`` beside a datum computed as ``3 * 0.3``) must be placed alike."""
    from pybnf.shooting.grid import SegmentGrid
    for step in (0.1, 0.2, 0.3, 0.05, 0.15, 0.25, 0.7, 1.1, 0.01, 0.03, 0.06, 0.07, 0.6):
        for n in range(4, 41):
            if placement == 'equal_time':
                times = np.array([float('%.12g' % (i * step)) for i in range(n + 1)])
            else:
                times = np.array([i * step for i in range(n + 1)])    # unrounded products
            span = times[-1] - times[0]
            for m in range(2, 10):
                if placement == 'equal_time':
                    grid = SegmentGrid(times, m)
                else:
                    knots = [float('%.12g' % (times[0] + span * j / m)) for j in range(1, m)]
                    grid = SegmentGrid(times, m, placement='explicit', knots=knots)
                for knot in grid.knot_times:
                    gap = np.min(np.abs(times - knot))
                    assert gap == 0.0 or gap > 1e-6 * span, (step, n, m, knot, gap)
                for segment in range(m):
                    pts, _rows = grid.sample_times(segment)
                    assert np.min(np.diff(pts)) > 1e-6 * span, (step, n, m, segment, pts)


# ---------------------------------------------------------------------------
# Every fit type: a datum is scored against its own row, at any time base
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('t0', [0.0, 1e3, 1e4, 1e5, 1e6, 2e7])
def test_each_datum_is_scored_against_its_own_simulated_row(t0):
    """Simulated rows every 0.1 from ``t0``, data at the same times. The objective's row match
    is shared by every fit type, the gradient assembly and the pointwise likelihood. Its
    tolerance is relative to the time, so from ``t0 = 1e4`` the row before a datum's own is
    also within it, and the first such row was taken: at 1e4 the rows were
    [0, 0, 1, ..., 11], at 1e5 eleven data read row 0, and every fit reported a wrong best fit.
    The oracle is the index: datum i is row i, and the sum of squares (PyBNF's ``sos``,
    with no factor of 1/2) is numpy's over the pairs."""
    from pybnf.objective import SumOfSquaresObjective
    n = 13
    times = t0 + 0.1 * np.arange(n)
    simulated = np.exp(-3.0 * (times - t0))
    measured = simulated + 0.01 * np.cos(np.arange(n))
    sim = Data.from_columns(np.column_stack([times, simulated]), ['time', 'Atot'])
    exp = Data.from_columns(np.column_stack([times, measured]), ['time', 'Atot'])
    objective = SumOfSquaresObjective()
    rows = [objective._sim_row_for(sim, exp, 'time', i) for i in range(n)]
    assert rows == list(range(n))
    assert objective.evaluate(sim, exp) == pytest.approx(
        np.sum((simulated - measured) ** 2), rel=1e-12)


def test_a_datum_no_row_is_near_is_still_refused():
    """The nearest row is taken only among those within the tolerance; a datum none is near
    (2.05 on a grid of whole numbers) is refused as before, not paired with a neighbour."""
    from pybnf.objective import SumOfSquaresObjective
    times = np.arange(5.0)
    sim = Data.from_columns(np.column_stack([times, times]), ['time', 'Atot'])
    exp = Data.from_columns(np.array([[2.05, 1.0]]), ['time', 'Atot'])
    with pytest.raises(PybnfError, match=r'time=2\.05'):
        SumOfSquaresObjective()._sim_row_for(sim, exp, 'time', 0)


@pytest.mark.parametrize('t0', [0.0, 1e2, 1e5, 1e7])
@pytest.mark.parametrize('step', [1.0, 0.1])
def test_a_datum_on_a_row_names_that_row_at_any_time_base(t0, step):
    """``matching_row`` is the one rule the objective and the load-time check share. A datum on
    a row, written as a data file spells it, names that row (index arithmetic), as does a row a
    step grid computes a rounding error away. From t = 1e4 times the step the relative
    tolerance also covers the neighbouring rows, and the nearest is the datum's own. (A datum
    between two rows is matched to one of them there: #1062.)"""
    from decimal import Decimal
    from pybnf.objective import matching_row
    n = 10
    rows = np.array([float(Decimal(repr(t0)) + i * Decimal(repr(step))) for i in range(n + 1)])
    computed = t0 + step * np.arange(n + 1)            # a grid's own arithmetic
    for i in range(n + 1):
        assert matching_row(rows, rows[i]) == i
        assert matching_row(computed, rows[i]) == i


def test_a_dose_printed_to_six_digits_names_its_row():
    """A scan's doses read back at the precision BNG2.pl prints them (six significant digits)
    still name their own rows; distinct doses 1e-6 apart in relative terms are distinct rows."""
    from pybnf.objective import matching_row
    doses = np.logspace(-3, 3, 41)
    printed = np.array([float('%.6g' % d) for d in doses])
    assert [matching_row(doses, d) for d in printed] == list(range(41))
    assert matching_row(np.array([0.0, 1.0]), 0.0) == 0
    assert matching_row(np.array([2.0, 2.0, 3.0]), 2.0) == 0      # a repeated row: the first


@pytest.mark.parametrize('t0', ['0', '10000', '20000000', '1000000000'])
@pytest.mark.parametrize('step', ['0.1', '0.2', '0.05'])
def test_an_equal_time_knot_on_a_measurement_is_placed_on_it_far_from_zero(t0, step):
    """24 data intervals cut into 2, 3, 4, 6, 8 and 12 segments: every equal-time knot is, in
    exact decimal arithmetic, a measurement time, so it must be that measurement's float. From
    t = 2e7 a billionth of the span is below a unit in the last place of the time, and knots
    one ulp off were left where they fell."""
    from decimal import Decimal
    from pybnf.shooting.grid import SegmentGrid
    n = 24
    exact = [Decimal(t0) + i * Decimal(step) for i in range(n + 1)]
    times = np.array([float(t) for t in exact])
    for m in (2, 3, 4, 6, 8, 12):
        grid = SegmentGrid(times, m)
        expected = tuple(float(exact[j * n // m]) for j in range(1, m))
        assert grid.knot_times == expected, (t0, step, m)


@pytest.mark.parametrize('bad', [np.inf, -np.inf, np.nan], ids=['inf', '-inf', 'nan'])
@pytest.mark.parametrize('m', [1, 2, 4])
def test_a_segment_grid_refuses_a_measurement_whose_time_is_not_finite(bad, m):
    """A segment ends at a finite time, and the horizon is the last measurement. A datum at
    ``time = inf`` (a steady state) made the horizon inf: the equal-time knots came out NaN
    (after a numpy warning) and the rung was refused under a message about knot order, and the
    one-segment rung reached the simulator with an infinite sample time. Each segment count
    now refuses it by name, with no numpy warning first."""
    import re
    import warnings
    from pybnf.shooting.grid import SegmentGrid
    times = np.array([0.0, 0.5, 1.0, 1.5, 2.0, bad])
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        with pytest.raises(PybnfError, match=r"cannot cut experiment 'tc' into segments: it has "
                                             r"a measurement at time = %s, "
                                             % re.escape('%g' % bad)):
            SegmentGrid(times, m, label='tc', start=0.0)


def _two_experiment_bngl(path, base_start):
    """``A() -> 0`` at ``k_deg`` from ``A0``: a time course ``tc`` over [0, 4], then, from the
    seed again, a run ``base`` from ``t_start = base_start``."""
    _decay_bngl(path)
    text = Path(path).read_text()
    Path(path).write_text(text + (
        'begin actions\n  generate_network({overwrite=>1})\n'
        '  simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,suffix=>"tc"})\n'
        '  resetConcentrations()\n'
        '  simulate({method=>"ode",t_start=>%r,t_end=>%r,n_steps=>2,suffix=>"base"})\n'
        'end actions\n' % (base_start, base_start + 2.0)))
    return str(path)


_REFINED_BY_MS = ('job_type = gntr', 'refine = 1', 'refine_method = ms')


@_end_to_end
def test_ms_reads_a_steady_state_datum_at_the_last_row(tmp_path, monkeypatch):
    """A time course with one datum at ``time = inf``, 0.2 above the curve at ``t_end``. Every
    fit type scores a steady state against the last row (ADR-0086), and ms now reads each
    datum at the row the objective scores it against, so it reaches scipy's fit of the closed
    form with that datum read at t = 4. It used to be refused, after a numpy warning, under a
    message about knot order."""
    H.require_bng2pl()
    model = _decay_bngl(Path(tmp_path) / 'decay.bngl',
                        action='simulate({method=>"ode",t_start=>0,t_end=>4,n_steps=>8,'
                               'suffix=>"tc"})')
    times = 0.5 * np.arange(9)
    values = np.exp(-0.7 * times) + 0.01 * np.random.default_rng(5).standard_normal(9)
    at_infinity = float(np.exp(-0.7 * 4.0)) + 0.2
    exp = _exp_file(Path(tmp_path) / 'tc.exp', times, values, 'A_tot')
    Path(exp).write_text(Path(exp).read_text() + 'inf\t%.15g\n' % at_infinity)
    read_at, observed = np.append(times, 4.0), np.append(values, at_infinity)
    best = least_squares(lambda k: np.exp(-k[0] * read_at) - observed, [0.7], xtol=1e-14,
                         ftol=1e-14, gtol=1e-14)
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'objective = sos',
                 'uniform_var = k_deg 0.1 10', 'job_type = ms',
                 'model = %s : %s' % (model, exp))
    alg = _fit(conf, monkeypatch)
    assert alg.trajectory.best_fit()['k_deg'] == pytest.approx(best.x[0], rel=1e-5)
    assert alg.trajectory.best_score() == pytest.approx(best.cost, rel=1e-5)


def _typed(times):
    """A data set whose time column is ``times`` and whose values number the rows."""
    arr = [np.asarray(times, dtype=float), np.arange(float(len(times)))]
    return Data.from_columns(np.column_stack(arr), ['time', 'A_tot'])


@pytest.mark.parametrize('t0, step, n', [(0.0, 1 / 60, 1440), (1e4, 0.1, 50), (1 / 3, 0.5, 8),
                                         (1234.5612, 0.5, 8)])
def test_each_datum_is_put_at_the_row_the_objective_scores_it_against(t0, step, n):
    """``_at_matched_rows`` on rows ``t0 + k * step``, the data typed as a file writes them:
    with six significant digits (``'%g'``), and with all of them. Each datum is put exactly at
    the row index arithmetic names (on a late time base the relative tolerance also covers the
    row before, and the nearest is the datum's own). The original data are left as they were."""
    from pybnf.algorithms.optimizers.multiple_shooting import _at_matched_rows
    rows = np.linspace(t0, t0 + n * step, n + 1)
    for spelling in ('%g', '%.17g'):
        typed = np.array([float(spelling % t) for t in rows])
        data = _typed(typed)
        seen = []
        data.bind_to(seen.append)
        matched = _at_matched_rows(data, rows, None, 'tc')
        assert np.array_equal(np.asarray(matched.data)[:, 0], rows), spelling
        assert np.array_equal(np.asarray(matched.data)[:, 1], np.arange(float(n + 1)))
        assert np.array_equal(np.asarray(data.data)[:, 0], typed)        # untouched
        assert not seen                                                  # nor notified


def test_a_matched_copy_keeps_the_weights_and_the_per_measurement_table():
    """Bootstrap weights and the per-measurement binding table are per data row, and scoring
    reads them from the data it is handed; the matched copy carries them, row for row."""
    from pybnf.algorithms.optimizers.multiple_shooting import _at_matched_rows
    data = _typed([0.0, 0.5, 1.0])
    data.weights = np.array([[1.0, 2.0], [1.0, 0.0], [1.0, 3.0]])
    data.measurement_params = {'A_tot': {'s': ['a', 'b', 'c']}}
    matched = _at_matched_rows(data, [0.0, 0.5, 1.0], None, 'tc')
    assert np.array_equal(matched.weights, data.weights)
    assert matched.measurement_params == data.measurement_params


def test_a_steady_state_datum_is_put_at_the_last_row_and_one_with_no_row_is_refused():
    """The objective's two other cases. A datum at ``t = inf`` is scored against the last row
    (ADR-0086). A datum no row is close to has nothing to be scored against: refused, naming
    it and the rows, as the objective would refuse it at its first evaluation."""
    from pybnf.algorithms.optimizers.multiple_shooting import _at_matched_rows
    rows = np.array([0.0, 1.0, 2.0])
    matched = _at_matched_rows(_typed([0.0, np.inf, 2.0]), rows, None, 'tc')
    assert np.array_equal(np.asarray(matched.data)[:, 0], [0.0, 2.0, 2.0])
    for bad in (0.25, -1.0, -np.inf, np.nan):
        with pytest.raises(PybnfError, match=r'suffix "tc": the data has time = %s, where the '
                                             r'action writes no row' % re.escape('%.15g' % bad)):
            _at_matched_rows(_typed([0.0, bad, 2.0]), rows, None, 'tc')


@_end_to_end
@pytest.mark.parametrize('action, start', [
    ('t_start=>0,t_end=>4,n_steps=>8', 0.0),
    ('t_start=>1/3,t_end=>1/3+4,n_steps=>8', 1 / 3),
    ('t_start=>0.1*3,t_end=>2+2,n_steps=>7', 0.1 * 3),
    ('t_start=>1234.5612,t_end=>1238.5612,n_output_steps=>8', 1234.5612),
    ('t_start=>0,t_end=>4,sample_times=>[0.5,1,2.25,3]', 0.0),
], ids=['steps', 'third', 'expressions', 'output-steps', 'sample-times'])
def test_ms_reads_its_rows_where_the_bridge_writes_them(tmp_path, action, start):
    """The rows ms reads a datum at (``_net_rows``) are the rows the ordinary bngsim ``.net``
    path writes for the same action, which is what every other fit type scores: compared with
    the time column of a real simulation, to within a unit in the last place, and the first row
    is the action's start exactly."""
    from pybnf.algorithms.optimizers.multiple_shooting import _net_rows, _net_start_time
    H.require_bng2pl()
    model_path = _decay_bngl(Path(tmp_path) / 'decay.bngl',
                             action='simulate({method=>"ode",%s,suffix=>"tc"})' % action)
    exp = _exp_file(Path(tmp_path) / 'tc.exp', [start], [1.0], 'A_tot')
    conf = _load(tmp_path, 'edition = 2', 'bngl_backend = bngsim', 'objective = sos',
                 'uniform_var = k_deg 0.1 10', 'job_type = de',
                 'model = %s : %s' % (model_path, exp))
    alg = H.build(conf, 'de')
    model = alg.model_list[0]
    sim_params, _mutant = MS._resolve_net_action(None, model, 'tc')
    assert _net_start_time(model, sim_params, 'tc') == start
    rows = _net_rows(model, sim_params, start)
    folder = Path(tmp_path) / 'sim'
    folder.mkdir()
    home = os.getcwd()
    try:
        written = model.copy_with_param_set(alg.random_pset()).execute(str(folder), 'x', 0)['tc']
    finally:
        os.chdir(home)
    times = np.asarray(written['time'], dtype=float)
    assert times.shape == rows.shape, (times, rows)
    assert rows[0] == start
    assert np.all(np.abs(rows - times) <= np.spacing(np.maximum(np.abs(times), 1.0))), (
        rows - times)


@_end_to_end
@pytest.mark.parametrize('base_start', [0.0, 1.0])
@pytest.mark.parametrize('lines', [('job_type = ms',), _REFINED_BY_MS],
                         ids=['job_type-ms', 'refine_method-ms'])
def test_ms_refuses_an_experiment_measured_only_at_its_start_as_it_loads(tmp_path, lines,
                                                                        base_start):
    """Beside an ordinary time course, an experiment whose one datum is at the time its run
    starts (``t_start`` 0, and 1, which the ``.net`` path integrates from since #911). Its
    horizon is empty at every segment count. Refused as the configuration loads, naming the
    experiment and its start; it used to be refused only when the run, or the refiner after
    the search, built the one-segment grid. ``gntr`` loads the same job (control)."""
    H.require_bng2pl()
    model = _two_experiment_bngl(Path(tmp_path) / 'decay.bngl', base_start)
    times = 0.5 * np.arange(9)
    tc = _exp_file(Path(tmp_path) / 'tc.exp', times, 2.0 * np.exp(-0.7 * times), 'A_tot')
    base = _exp_file(Path(tmp_path) / 'base.exp', [base_start], [2.0], 'A_tot')
    common = ('edition = 2', 'bngl_backend = bngsim', 'objective = sos',
              'uniform_var = k_deg 0.1 10', 'uniform_var = A0 0.5 5',
              'model = %s : %s, %s' % (model, tc, base))
    _load(tmp_path, *common, 'job_type = gntr')                                # control
    with pytest.raises(PybnfError, match=r"experiment 'base' spans \[%g, %g\]: its last "
                                         r"measurement is not after the time its simulation "
                                         r"starts" % (base_start, base_start)) as caught:
        _load(tmp_path, *common, *lines)
    assert any('measured only at its start time' in hint for hint in caught.value.hints)
