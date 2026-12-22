"""A noise or objective setting that the fit would not use is refused when the job loads.

Each of these loaded without a message, and the fit then ran to the end as if the setting were
not there:

* #818 -- a per-observable ``noise_model`` or ``cumulative`` line that names no data column.
* #825 -- a per-observable ``noise_model`` line under an objective that has no noise model.
* #820 -- ``cumulative``, ``normalization ... = scale``, or an observable formula with per-row
  values, together with ``time_error``.
* #822, #1015 -- ``bootstrap`` with an objective that does not read the resampled data.
* #958 -- a ``measurement_params`` file that does not agree with the noise and observable
  formulas.

Every refusal is tested beside the nearest job that must still load. The oracles for those
(scipy's Laplace density, and sums written out in numpy) do not go through PyBNF's scoring. No
simulator runs: a synthetic trajectory is handed to the loaded objective.
"""

import numpy as np
import pytest
from scipy import stats

from .context import config, objective, parse, printing
from pybnf.data import Data
from pybnf.measurement.time_error import MarginalizedTimeObjective
from pybnf.noise.load_checks import refuse_unmatched_noise_names
from pybnf.petab import export_job, import_job
from pybnf.registry import OBJFUNC_REGISTRY

MODEL = """\
begin model
begin parameters
  k %s
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Obs_A A()
  Molecules Obs_B A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
%s"""
ACTIONS = ('generate_network({overwrite=>1})\n'
           'simulate({method=>"ode",suffix=>"d",t_start=>0,t_end=>3,n_steps=>3})\n')

TIMES = np.array([0., 1., 2., 3.])
OBS_A = np.array([100., 61., 36., 23.])
OBS_B = np.array([90., 50., 40., 30.])
PRED = 100 * np.exp(-0.5 * TIMES)

E2 = ['edition = 2', 'model: m.bngl', 'job_type = de', 'uniform_var = k 0.05 3',
      'population_size = 4', 'max_iterations = 2', 'verbosity = 0']
E1 = ['model = legacy.bngl : d.exp', 'fit_type = de', 'uniform_var = k__FREE 0.05 3',
      'population_size = 4', 'max_iterations = 2', 'verbosity = 0']
# An analytical objective has no model, and a target reads the index in a parameter's name.
NO_MODEL = [ln.replace('= k ', '= k1 ') for ln in E2 if not ln.startswith('model')]
DATA = ['experiment: d, data: d.exp']
TIME_ERROR = ['noise_model = normal, sigma = fix_at 2, time_error = truncated_normal, '
              'sigma_t = fix_at 0.5', 'experiment: d, data: d.exp, t_end: 5, n_steps: 50']


def _table(header, *columns):
    return '\n'.join(['# ' + '\t'.join(header)]
                     + ['\t'.join(repr(float(v)) for v in row) for row in zip(*columns)]) + '\n'


def _sidecar(*bindings):
    """A measurement_params file giving ``(column, placeholder, values)`` at every time."""
    rows = ['column\ttime\tplaceholder\ttoken']
    rows += [f'{column}\t{t}\t{placeholder}\t{v}'
             for column, placeholder, values in bindings for t, v in zip(TIMES, values)]
    return '\n'.join(rows) + '\n'


@pytest.fixture
def job(tmp_path, monkeypatch):
    """``job(lines, **files)`` writes the job into a directory of its own and loads it."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'm.bngl').write_text(MODEL % ('0.5', ''))
    (tmp_path / 'legacy.bngl').write_text(MODEL % ('k__FREE', ACTIONS))
    (tmp_path / 'd.exp').write_text(_table(['time', 'Obs_A', 'Obs_B', 'Obs_A_SD', 'Obs_B_SD'],
                                           TIMES, OBS_A, OBS_B, np.full(4, 2.), np.full(4, 4.)))

    def load(lines, **files):
        for name, text in files.items():
            (tmp_path / name.replace('__', '.')).write_text(text)
        (tmp_path / 'fit.conf').write_text('\n'.join(lines) + '\n')
        return config.Configuration(parse.ploop(
            (tmp_path / 'fit.conf').read_text().splitlines(keepends=True)))
    return load


def _refusal(job, lines, **files):
    with pytest.raises(printing.PybnfError) as info:
        job(lines, **files)
    return info.value.message


def _score(conf, suffix='d', **pset):
    """The loaded objective's score of the exact curve 100 exp(-0.5 t), for both observables."""
    (model,) = conf.exp_data
    sim = {model: {suffix: Data.from_columns(np.column_stack([TIMES, PRED, PRED]),
                                             ['time', 'Obs_A', 'Obs_B'])}}

    class P:
        def __init__(self, name, value):
            self.name, self.value = name, value
    return conf.obj.evaluate_multiple(sim, conf.exp_data, [P(*kv) for kv in pset.items()])


CHI_SQ_A = np.sum((PRED - OBS_A) ** 2 / (2 * 2. ** 2))
CHI_SQ_B = np.sum((PRED - OBS_B) ** 2 / (2 * 4. ** 2))


# =============================================================================================
# #818: a per-observable line that names no data column
# =============================================================================================

@pytest.mark.parametrize('name', ['ObsA', 'obs_A'])
def test_a_noise_model_line_that_names_no_data_column_is_refused(job, name):
    message = _refusal(job, E2 + DATA + ['objective = chi_sq', 'uniform_var = b 0.1 10',
                                         f'noise_model {name} = laplace, scale = fit b'])
    assert f'names {name} (did you mean Obs_A?)' in message
    assert 'The scored data columns are: Obs_A, Obs_B.' in message


def test_a_cumulative_line_that_names_no_data_column_is_refused(job):
    message = _refusal(job, E2 + DATA + ['objective = chi_sq',
                                         'noise_model obs_A = normal, sigma = fix_at 3, cumulative'])
    assert 'names obs_A (did you mean Obs_A?)' in message and 'cumulative' in message


def test_the_check_applies_to_edition_1_too(job):
    message = _refusal(job, E1 + ['objfunc = chi_sq', 'noise_model ObsA = normal, sigma = fix_at 1'])
    assert 'names ObsA (did you mean Obs_A?)' in message


def test_the_independent_variable_is_not_an_observable(job):
    message = _refusal(job, E2 + DATA + ['objective = chi_sq',
                                         'noise_model time = normal, sigma = fix_at 1'])
    assert 'names time, which matches no scored data column' in message


def test_a_line_for_an_sd_column_that_is_no_observable_is_refused_when_it_is_scored(job):
    """Nothing reads Obs_A_SD under ``objective = sos``, so it could be an observable of the
    model. Only the simulated outputs show that it is not, and the first score refuses it with
    an error that ends the run."""
    conf = job(E2 + DATA + ['objective = sos', 'noise_model Obs_A_SD = normal, sigma = fix_at 3'])
    with pytest.raises(printing.DataMismatchError, match='noise_model line for Obs_A_SD'):
        _score(conf)


def test_a_line_that_names_a_data_column_sets_its_noise(job):
    """The same job as the refused one with the name right: the score depends on b, as scipy's
    Laplace density says."""
    conf = job(E2 + DATA + ['objective = chi_sq', 'uniform_var = b 0.1 10',
                            'noise_model Obs_A = laplace, scale = fit b'])
    for b in (0.5, 2., 5.):
        laplace = -np.sum(stats.laplace.logpdf(OBS_A, PRED, b))
        assert _score(conf, b=b) == pytest.approx(laplace + CHI_SQ_B)


def test_a_line_may_name_a_column_that_only_one_experiment_measures(job):
    only_a = _table(['time', 'Obs_A', 'Obs_A_SD'], TIMES, OBS_A, np.full(4, 2.))
    conf = job(E2 + ['objective = chi_sq', 'experiment: d, data: d.exp', 'experiment: e, data: e.exp',
                     'noise_model Obs_B = normal, sigma = fix_at 1'], e__exp=only_a)
    assert set(conf.obj.overrides) == {'Obs_B'}


def test_a_renamed_column_is_matched_by_its_new_name(job):
    data = _table(['time', 'measured', 'measured_SD'], TIMES, OBS_A, np.full(4, 2.))
    lines = E2 + ['objective = chi_sq', 'experiment: d, data: r.exp',
                  'observable: Obs_A, column: measured']
    job(lines + ['noise_model Obs_A = normal, sigma = fix_at 1'], r__exp=data)
    message = _refusal(job, lines + ['noise_model measured = normal, sigma = fix_at 1'], r__exp=data)
    assert 'names measured' in message and 'The scored data columns are: Obs_A.' in message


def test_a_job_with_no_data_says_so():
    with pytest.raises(printing.PybnfError) as info:
        refuse_unmatched_noise_names({'Obs_A': ['noise_model']}, set())
    assert 'This job has no experimental data columns.' in info.value.message


# =============================================================================================
# #825: an objective with no noise model
# =============================================================================================

@pytest.mark.parametrize('objfunc', ['sos', 'sod', 'norm_sos', 'ave_norm_sos', 'kl', 'direct_pass'])
def test_a_legacy_objective_without_a_noise_model_refuses_the_line(job, objfunc):
    message = _refusal(job, E1 + [f'objfunc = {objfunc}',
                                  'noise_model Obs_A = laplace, scale = fix_at 0.001'])
    assert f"noise_model line for Obs_A, but 'objfunc = {objfunc}' has no noise model" in message


@pytest.mark.parametrize('lines', [
    ['objective = score'],
    ['objective = expression', 'expression = k1^2'],
    ['objective = gaussian, mean = 0, variance = 1'],
], ids=['score', 'expression', 'target'])
def test_an_objective_that_computes_its_own_score_refuses_the_line(job, lines):
    base = E2 if lines[0] == 'objective = score' else NO_MODEL
    message = _refusal(job, base + lines + ['noise_model Obs_A = laplace, scale = fix_at 1'])
    assert 'has no noise model for it to replace' in message


def test_every_registered_objective_applies_the_line_or_is_refused(job):
    """No registered objective may drop the line: one added later is covered."""
    for objfunc, entry in sorted(OBJFUNC_REGISTRY.items()):
        lines = E1 + [f'objfunc = {objfunc}', 'noise_model Obs_A = laplace, scale = fix_at 0.001',
                      'neg_bin_r = 10', 'uniform_var = sigma__FREE 1 2', 'uniform_var = r__FREE 1 2',
                      'uniform_var = b__FREE 1 2']
        model = (MODEL % ('k__FREE', ACTIONS)).replace(
            '  k k__FREE\n', '  k k__FREE\n  p1 sigma__FREE\n  p2 r__FREE\n  p3 b__FREE\n')
        if issubclass(entry.cls, objective.LikelihoodObjective):
            assert set(job(lines, legacy__bngl=model).obj.overrides) == {'Obs_A'}, objfunc
        else:
            assert 'has no noise model' in _refusal(job, lines, legacy__bngl=model), objfunc


def test_the_edition_2_sos_token_still_takes_the_line(job):
    """``objective = sos`` is a Gaussian with sigma = 1, so the line replaces it for Obs_A."""
    conf = job(E2 + DATA + ['objective = sos', 'noise_model Obs_A = laplace, scale = fix_at 0.001'])
    assert _score(conf) == pytest.approx(np.sum(np.abs(PRED - OBS_A)) / 0.001
                                         + np.sum((PRED - OBS_B) ** 2) / 2)


# =============================================================================================
# #820: settings a time_error fit does not apply
# =============================================================================================

@pytest.mark.parametrize('lines, phrase', [
    (['noise_model Obs_A = normal, sigma = fix_at 2, cumulative'], "'cumulative'"),
    (['normalization Obs_A = scale'], "'normalization ... = scale'"),
], ids=['cumulative', 'scale'])
def test_time_error_refuses_a_transform_it_does_not_apply(job, lines, phrase):
    message = _refusal(job, E2 + TIME_ERROR + lines)
    assert phrase in message and 'Obs_A' in message
    assert 'is not supported with time_error' in message


def test_time_error_refuses_an_observable_formula_with_per_row_values(job):
    pytest.importorskip('petab')
    message = _refusal(
        job, E2 + [TIME_ERROR[0], 'experiment: d, data: y.exp, t_end: 5, n_steps: 50, '
                                  'measurement_params: mp.tsv',
                   'observable: y, formula: observableParameter1_y * Obs_A'],
        y__exp=_table(['time', 'y'], TIMES, OBS_A),
        mp__tsv=_sidecar(('y', 'observableParameter1_y', [1, 2, 1, 2])))
    assert 'per-row values (y) is not supported with time_error' in message


def test_time_error_alone_still_loads(job):
    assert isinstance(job(E2 + TIME_ERROR).obj, MarginalizedTimeObjective)


def test_a_zero_time_error_is_the_ordinary_likelihood_and_applies_cumulative(job):
    conf = job(E2 + ['noise_model = normal, sigma = fix_at 2, time_error = truncated_normal, '
                     'sigma_t = fix_at 0', TIME_ERROR[1],
                     'noise_model Obs_A = normal, sigma = fix_at 2, cumulative'])
    increments = np.concatenate([PRED[:1], np.diff(PRED)])
    assert _score(conf) == pytest.approx(np.sum((increments - OBS_A) ** 2) / 8
                                         + np.sum((PRED - OBS_B) ** 2) / 8)


# =============================================================================================
# #822, #1015: bootstrap with an objective that does not read the resampled data
# =============================================================================================

@pytest.mark.parametrize('name', ['kl', 'wasserstein'])
def test_bootstrap_is_refused_with_a_column_joint_objective(job, name):
    lines = E2 + ['experiment: d, data: d.exp', f'profile_objective = {name}']
    job(lines)
    message = _refusal(job, lines + ['bootstrap = 3'])
    assert "'bootstrap = 3'" in message
    assert f"'profile_objective = {name}' does not read those weights" in message


def test_bootstrap_is_refused_with_the_legacy_kl(job):
    message = _refusal(job, E1 + ['objfunc = kl', 'bootstrap = 3'])
    assert "'objfunc = kl' does not read those weights" in message


def _nll(params, data):
    return 0.0


@pytest.mark.parametrize('lines, name', [
    (['objective = expression', 'expression = 0.5*(y - k1*x)^2', 'data = line.exp'], 'expression'),
    (['objective = expression', 'expression = k1^2'], 'expression'),
    (['objective = callable', f'callable = {__name__}:_nll'], 'callable'),
    (['objective = gaussian, mean = 0, variance = 1'], 'gaussian'),
], ids=['expression_with_data', 'expression', 'callable', 'target'])
def test_bootstrap_is_refused_with_an_objective_that_computes_its_own_score(job, lines, name):
    line = _table(['time', 'x', 'y'], TIMES, TIMES, 2 * TIMES)
    job(NO_MODEL + lines, line__exp=line)
    message = _refusal(job, NO_MODEL + lines + ['bootstrap = 4'], line__exp=line)
    assert f"'objective = {name}' does not read those weights" in message


def test_bootstrap_is_refused_with_constraints_and_no_data(job):
    lines = E2 + ['objective = chi_sq', 'experiment: d, data: d.con, t_end: 3, n_steps: 3']
    job(lines, d__con='Obs_A < 50 at time=2 weight 1\n')
    with pytest.raises(printing.PybnfError) as info:
        job(lines + ['bootstrap = 3'], d__con='Obs_A < 50 at time=2 weight 1\n')
    assert 'no experimental data points, only constraints' in info.value.message
    assert info.value.log_message.endswith('in a job with no experimental data')


def test_bootstrap_still_loads_with_a_per_point_objective(job):
    for lines in (E2 + DATA + ['objective = chi_sq'], E2 + TIME_ERROR, E1 + ['objfunc = sos']):
        assert job(lines + ['bootstrap = 3']).config['bootstrap'] == 3


def _objectives():
    built = {code: entry.cls for code, entry in OBJFUNC_REGISTRY.items() if code != 'direct_pass'}
    built['wasserstein'] = objective.WassersteinObjective
    return sorted(built.items())


@pytest.mark.parametrize('name, cls', _objectives(), ids=[name for name, _cls in _objectives()])
def test_reads_point_weights_says_what_the_score_does(name, cls):
    """The flag the refusal reads, against the score itself: reweighting the points changes it
    exactly when the flag is set. A new objective that inherits the wrong flag fails here."""
    obj = cls.from_config({'ind_var_rounding': 0, 'neg_bin_r': 10.0})
    exp = Data.from_columns(np.column_stack([TIMES, OBS_A, np.full(4, 2.)]),
                            ['time', 'Obs_A', 'Obs_A_SD'])
    sim = Data.from_columns(np.column_stack([TIMES, PRED + 1]), ['time', 'Obs_A'])
    obj._pset_values = {'sigma__FREE': 2., 'b__FREE': 2., 'r__FREE': 10.}
    exp.weights = np.ones(exp.data.shape)
    unit = obj.evaluate(sim, exp)
    exp.weights = np.tile([[3.], [0.], [1.], [0.]], (1, exp.data.shape[1]))
    assert (obj.evaluate(sim, exp) != unit) == obj.reads_point_weights


# =============================================================================================
# #958: a measurement_params file that does not agree with the formulas
# =============================================================================================

SIGMAS = [1, 1, 1, 1000]
ONE_COLUMN = _table(['time', 'Obs_A'], TIMES, OBS_A)
WITH_FILE = ['experiment: d, data: a.exp, measurement_params: mp.tsv']


@pytest.mark.parametrize('noise', [
    'noise_model = normal, sigma = column_mean', 'objective = ave_norm_sos',
    'noise_model = normal, sigma = fix_at 1', 'objective = sos', 'profile_objective = kl'])
def test_per_row_values_that_no_formula_reads_are_refused(job, noise):
    message = _refusal(job, E2 + WITH_FILE + [noise], a__exp=ONE_COLUMN,
                       mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS)))
    assert "Experiment 'd'" in message
    assert 'gives values that nothing reads: noiseParameter1_Obs_A for column Obs_A' in message


@pytest.mark.parametrize('files', [
    {'mp__tsv': _sidecar(('Obs_A', 'noiseParameter1_obs_A', SIGMAS))}, {}],
    ids=['another_name', 'no_file'])
def test_a_formula_that_names_a_value_the_file_does_not_give_is_refused(job, files):
    pytest.importorskip('petab')
    experiment = WITH_FILE if files else ['experiment: d, data: a.exp']
    message = _refusal(job, E2 + experiment + ['noise_model = normal, sigma = formula '
                                               'noiseParameter1_Obs_A'], a__exp=ONE_COLUMN, **files)
    which = 'the measurement_params file does not give' if files else 'no measurement_params file gives'
    assert f'{which}: noiseParameter1_Obs_A for column Obs_A' in message


def test_a_file_for_a_column_the_experiment_does_not_measure_is_refused(job):
    pytest.importorskip('petab')
    message = _refusal(
        job, E2 + WITH_FILE + ['noise_model = normal, sigma = formula noiseParameter1_Obs_A'],
        a__exp=ONE_COLUMN, mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS),
                                            ('Obs_X', 'noiseParameter1_Obs_X', SIGMAS)))
    assert 'Obs_X (did you mean Obs_A?) is not a scored data column (those are: Obs_A)' in message


def test_an_observable_formula_that_names_a_missing_value_is_refused(job):
    pytest.importorskip('petab')
    message = _refusal(job, E2 + ['objective = sos', 'experiment: d, data: y.exp',
                                  'observable: y, formula: observableParameter1_y * Obs_A'],
                       y__exp=_table(['time', 'y'], TIMES, OBS_A))
    assert 'no measurement_params file gives: observableParameter1_y for column y' in message


def test_a_shared_file_with_a_value_that_no_experiment_reads_is_refused(job):
    """Sharing excuses a value only if another experiment that names the file reads it. Here e2
    reads the values of Obs_B from another file, so those in mp.tsv are read by nobody."""
    pytest.importorskip('petab')
    both = _table(['time', 'Obs_A', 'Obs_B'], TIMES, OBS_A, OBS_B)
    a, b = (('Obs_A', 'noiseParameter1_Obs_A', SIGMAS), ('Obs_B', 'noiseParameter1_Obs_B', SIGMAS))
    lines = E2 + ['noise_model Obs_A = normal, sigma = formula noiseParameter1_Obs_A',
                  'noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B',
                  'objective = sos', 'experiment: d, data: a.exp, measurement_params: mp.tsv',
                  'experiment: e2, data: ab.exp, measurement_params: mp2.tsv']
    files = {'a__exp': ONE_COLUMN, 'ab__exp': both, 'mp2__tsv': _sidecar(a, b)}
    job(lines, mp__tsv=_sidecar(a), **files)
    message = _refusal(job, lines, mp__tsv=_sidecar(a, b), **files)
    assert "Experiment 'd'" in message and 'noiseParameter1_Obs_B for column Obs_B' in message


def test_a_shared_file_may_be_named_by_two_paths(job, tmp_path):
    pytest.importorskip('petab')
    a, b = (('Obs_A', 'noiseParameter1_Obs_A', SIGMAS), ('Obs_B', 'noiseParameter1_Obs_B', SIGMAS))
    job(E2 + ['noise_model Obs_A = normal, sigma = formula noiseParameter1_Obs_A',
              'noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B',
              'objective = sos', 'experiment: d, data: a.exp, measurement_params: mp.tsv',
              f'experiment: e2, data: ab.exp, measurement_params: {tmp_path / "mp.tsv"}'],
        a__exp=ONE_COLUMN, mp__tsv=_sidecar(a, b),
        ab__exp=_table(['time', 'Obs_A', 'Obs_B'], TIMES, OBS_A, OBS_B))
    export_job(tmp_path / 'fit.conf', tmp_path / 'out')


def test_the_advice_names_no_formula_where_the_objective_takes_none(job):
    message = _refusal(job, E2 + WITH_FILE + ['profile_objective = kl'], a__exp=ONE_COLUMN,
                       mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS)))
    assert 'Remove from the file' in message and 'sigma = formula' not in message


def test_a_file_on_an_experiment_with_no_exp_data_is_refused(job):
    message = _refusal(job, E2 + ['objective = sos', 'experiment: d, data: d.con, t_end: 3, '
                                  'n_steps: 3, measurement_params: mp.tsv'],
                       d__con='Obs_A < 50 at time=2 weight 1\n',
                       mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS)))
    assert "Experiment 'd' has a measurement_params file but no .exp data" in message


def test_per_row_values_that_a_formula_names_are_scored(job):
    """The refused file, read: the score is the sum of squares over each row's own sigma."""
    pytest.importorskip('petab')
    conf = job(E2 + WITH_FILE + ['noise_model = normal, sigma = formula noiseParameter1_Obs_A'],
               a__exp=ONE_COLUMN, mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS)))
    sigma = np.array(SIGMAS, dtype=float)
    # A formula sigma counts as estimated, so its ln(sigma) term is part of the score.
    assert _score(conf) == pytest.approx(
        np.sum((PRED - OBS_A) ** 2 / (2 * sigma ** 2) + np.log(sigma)))


# =============================================================================================
# The PEtab exporter and importer, which do not go through the loaded configuration
# =============================================================================================

def test_export_refuses_what_the_fit_refuses(job, tmp_path):
    lines = E2 + WITH_FILE + ['objective = sos']
    files = {'a__exp': ONE_COLUMN,
             'mp__tsv': _sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS))}
    _refusal(job, lines, **files)
    with pytest.raises(printing.PybnfError, match='gives values that nothing reads'):
        export_job(tmp_path / 'fit.conf', tmp_path / 'out1')
    _refusal(job, E2 + DATA + ['objective = sos', 'noise_model ObsA = normal, sigma = fix_at 1'])
    with pytest.raises(printing.PybnfError, match='names ObsA'):
        export_job(tmp_path / 'fit.conf', tmp_path / 'out2')


def test_export_accepts_a_file_that_two_experiments_share(job, tmp_path):
    """As the fit does. e1 measures one of the file's two columns, and e2 both of them."""
    pytest.importorskip('petab')
    job(E2 + ['noise_model = normal, sigma = fix_at 1',
              'noise_model Obs_A = normal, sigma = formula noiseParameter1_Obs_A',
              'noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B',
              'experiment: e1, data: a.exp, measurement_params: mp.tsv',
              'experiment: e2, data: ab.exp, measurement_params: mp.tsv'],
        a__exp=ONE_COLUMN, ab__exp=_table(['time', 'Obs_A', 'Obs_B'], TIMES, OBS_A, OBS_B),
        mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS),
                         ('Obs_B', 'noiseParameter1_Obs_B', [7, 7, 7, 7])))
    export_job(tmp_path / 'fit.conf', tmp_path / 'out')
    rows = [line.split('\t') for line in
            (tmp_path / 'out' / 'measurements.tsv').read_text().splitlines()]
    noise = rows[0].index('noiseParameters')
    written = {}
    for row in rows[1:]:
        written.setdefault(row[0], []).append(float(row[noise]))
    assert written == {'obs_Obs_A': SIGMAS + SIGMAS, 'obs_Obs_B': [7, 7, 7, 7]}


def test_export_refuses_the_per_row_values_of_a_dose_response(job, tmp_path):
    """The fit reads them, row by row, and the exporter writes them for a time course only. It
    left the noiseParameters column empty under a noiseFormula that names the placeholder."""
    pytest.importorskip('petab')
    doses = _table(['dose', 'Obs_A'], TIMES, OBS_A)
    conf = job(E2 + ['experiment: d, data: s.exp, type: parameter_scan, t_end: 1, '
                     'measurement_params: mp.tsv',
                     'noise_model = normal, sigma = formula noiseParameter1_Obs_A'],
               m__bngl=(MODEL % ('0.5\n  dose 1', '')).replace('A() 100', 'A() dose'), s__exp=doses,
               mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS)))
    (data,) = next(iter(conf.exp_data.values())).values()
    assert data.measurement_params == {'Obs_A': {'noiseParameter1_Obs_A': [str(v) for v in SIGMAS]}}
    with pytest.raises(NotImplementedError, match="Experiment 'd' is a dose-response with a "
                                                  'measurement_params file'):
        export_job(tmp_path / 'fit.conf', tmp_path / 'out')


def _problem(directory, sd_b_estimated):
    """A PEtab problem whose observable o_b, with a noise parameter of its own, is not measured."""
    directory.mkdir()
    (directory / 'm.bngl').write_text(MODEL % ('0.5', ''))
    tables = {
        'parameters': [['parameterId', 'estimate', 'lowerBound', 'upperBound', 'nominalValue'],
                       ['k', 'true', '0.05', '3', '0.5'], ['sd_a', 'true', '0.1', '10', '1'],
                       ['sd_b', str(sd_b_estimated).lower(), '0.1', '10', '1']],
        'observables': [['observableId', 'observableFormula', 'noiseFormula', 'noiseDistribution'],
                        ['o_a', 'Obs_A', 'sd_a', 'normal'], ['o_b', 'Obs_B', 'sd_b', 'normal']],
        'measurements': [['observableId', 'experimentId', 'time', 'measurement'],
                         ['o_a', 'e1', '0', '100'], ['o_a', 'e1', '1', '60'],
                         ['o_a', 'e1', '2', '35']],
        'experiments': [['experimentId', 'time', 'conditionId'], ['e1', '0', '']]}
    for name, rows in tables.items():
        (directory / f'{name}.tsv').write_text('\n'.join('\t'.join(r) for r in rows) + '\n')
    (directory / 'problem.yaml').write_text(
        'format_version: 2.0.0\nmodel_files:\n  m:\n    location: m.bngl\n    language: bngl\n'
        + ''.join(f'{name[:-1]}_files: [{name}.tsv]\n' for name in tables))
    return directory / 'problem.yaml'


def test_import_writes_no_line_for_an_observable_with_no_measurements(tmp_path, monkeypatch):
    """PEtab allows such an observable. Its line would name no data column, and be refused."""
    out = import_job(_problem(tmp_path / 'p', sd_b_estimated=False), tmp_path / 'imp')
    text = (out / 'imported.conf').read_text()
    assert 'noise_model Obs_A = gaussian, sigma = fit sd_a' in text
    assert 'Obs_B' not in text
    monkeypatch.chdir(out)
    conf = parse.load_config('imported.conf')
    assert sorted(v.name for v in conf.variables) == ['k', 'sd_a']


def test_import_refuses_a_noise_parameter_that_no_measurement_can_determine(tmp_path):
    with pytest.raises(printing.PybnfError) as info:
        import_job(_problem(tmp_path / 'p', sd_b_estimated=True), tmp_path / 'imp')
    assert "estimates sd_b, which only the noiseFormula of observable 'o_b' uses" in info.value.message
