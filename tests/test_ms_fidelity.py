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

and two that reviewing those turned up: ``ind_var_rounding = 1`` (a nearest-row match ms
cannot reproduce) and ``steady_state=>1`` on a scored ``.net`` action (an early stop a
segment never makes); and bngsim >= 0.17.3, which refuses a sensitivity run from a knot
written over an advanced state, so every segment after the first failed.
"""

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
                 'experiment: d, data: %s' % exp, 'ms_penalty = 1.5')
    assert conf.config['ms_penalty'] == 1.5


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
    assert homotopy.stages[-1].outer.converged
    assert 'last stage m=1 converged' in homotopy.summary()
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
