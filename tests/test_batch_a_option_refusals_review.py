"""Independent review of the batch A option refusals (#820, #818, #958).

Every expected score here is worked out with numpy and scipy from the closed-form decay
100*exp(-k*t). Every PEtab problem is written by hand, not by PyBNF's exporter.

Four groups of tests each show a defect that the review found in the first version of the
refusals, and that is now fixed:

* ``TestTimeErrorWithAPerRowFormula``: a wrong score, in released versions as well.
* ``TestObservableNamedLikeANoiseColumn``, ``TestImportOfAnUnusedPlaceholder`` and
  ``TestImportOfAParameterThatAConditionUses``: valid jobs that were refused.

The remaining tests are controls. They show that the refusals leave valid jobs alone.
"""

import os

import numpy as np
import pytest
from scipy import stats
from scipy.integrate import trapezoid

from pybnf.config import Configuration
from pybnf.data import Data
from pybnf.parse import load_config
from pybnf.petab.import_ import import_job
from pybnf.printing import PybnfError


_BNGL = """\
begin model
begin parameters
  k 0.5
  A0 100
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
  B() 0
end seed species
begin observables
  Molecules Obs_A A()
  Molecules Obs_B B()
end observables
begin reaction rules
  A() -> B() k
end reaction rules
end model
"""

_TIMES = np.array([0.0, 1.0, 2.0])
_DATA = np.array([100.0, 60.65, 36.79])
_SIM_TIMES = np.linspace(0.0, 4.0, 401)
#: A simulated trajectory of half the data's size, so that a per-row factor of 2 matters.
_HALF_DECAY = 50.0 * np.exp(-0.5 * _SIM_TIMES)

_BASE = ['edition = 2', 'model: decay.bngl', 'uniform_var = k 0.05 3', 'job_type = de',
         'population_size = 6', 'max_iterations = 5']
_TIME_ERROR = ('noise_model = gaussian, sigma = fix_at 2, '
               'time_error = truncated_normal, sigma_t = fix_at 0.2')


def _exp(column):
    rows = ''.join(f'{t:g}\t{y:g}\n' for t, y in zip(_TIMES, _DATA))
    return f'# time\t{column}\n{rows}'


def _load(folder, lines, monkeypatch, files=None):
    """Load a configuration without BNG2.pl, bngsim or a simulation."""
    monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
    (folder / 'decay.bngl').write_text(_BNGL)
    for name, text in (files or {}).items():
        (folder / name).write_text(text)
    (folder / 'job.conf').write_text('\n'.join([*_BASE, *lines, 'output_dir = out']) + '\n')
    return _load_text(folder, 'job.conf')


def _load_text(folder, name):
    previous = os.getcwd()
    os.chdir(folder)
    try:
        return load_config(name)
    finally:
        os.chdir(previous)


def _score(config, columns, values):
    """Score hand-made trajectories with the objective that the configuration built."""
    sim = Data()
    names = ['time', *columns]
    sim.cols = {name: i for i, name in enumerate(names)}
    sim.headers = dict(enumerate(names))
    sim.indvar = 'time'
    sim.data = np.column_stack([_SIM_TIMES, *columns.values()])
    (model, experiments), = config.exp_data.items()
    (suffix, exp), = experiments.items()
    config.obj._pset_values = dict(values)
    simulated = {model: {suffix: sim}}
    if config.obj.measurement:
        config.obj.measurement.apply(simulated, config.obj._pset_values)
    return config.obj.evaluate(simulated[model][suffix], exp, data_key=suffix)


def _marginal_gaussian(prediction, sigma, sigma_t, weights=(1.0, 1.0, 1.0)):
    """-log of each reading's Gaussian density averaged over its latent sampling time."""
    first, last = _SIM_TIMES[0], _SIM_TIMES[-1]
    total = 0.0
    for t, y, weight in zip(_TIMES, _DATA, weights):
        density_of_time = stats.truncnorm.pdf(
            _SIM_TIMES, (first - t) / sigma_t, (last - t) / sigma_t, loc=t, scale=sigma_t)
        density_of_value = stats.norm.pdf(y, prediction, sigma)
        total -= weight * np.log(trapezoid(density_of_value * density_of_time, _SIM_TIMES))
    return total


class TestTimeErrorWithAPerRowFormula:
    """#820 and #958: ``time_error`` reads the raw simulated column, so a per-row observable
    formula is a third setting it ignores, next to ``cumulative`` and ``normalization = scale``."""

    _FORMULA = 'observable: Obs_A, formula: observableParameter1_Obs_A * Obs_A'
    _FILES = {
        'x.exp': _exp('Obs_A'),
        'mp.tsv': 'column\ttime\tplaceholder\ttoken\n' + ''.join(
            f'Obs_A\t{t:g}\tobservableParameter1_Obs_A\t2\n' for t in _TIMES),
    }
    _EXPERIMENT = 'experiment: meas, data: x.exp, t_end: 4, n_steps: 400'

    @pytest.mark.petab
    def test_per_row_factor_is_refused_or_applied(self, tmp_path, monkeypatch):
        """The job loaded, and scored the trajectory without its factor of 2.

        The score was 369.164, the marginal likelihood of the raw column. The correct value is
        8.348. A refusal at load is as good as the correct score, so either passes."""
        ignored = _marginal_gaussian(_HALF_DECAY, 2.0, 0.2)
        applied = _marginal_gaussian(2.0 * _HALF_DECAY, 2.0, 0.2)
        assert ignored == pytest.approx(369.164, abs=1e-3)
        assert applied == pytest.approx(8.348, abs=1e-3)
        try:
            config = _load(tmp_path, [_TIME_ERROR, self._FORMULA,
                                      f'{self._EXPERIMENT}, measurement_params: mp.tsv'],
                           monkeypatch, self._FILES)
        except PybnfError as error:
            assert 'time_error' in error.message
            return
        assert _score(config, {'Obs_A': _HALF_DECAY}, {'k': 0.5}) == pytest.approx(applied, rel=1e-6)

    @pytest.mark.petab
    def test_control_per_row_factor_without_time_error(self, tmp_path, monkeypatch):
        config = _load(tmp_path, ['noise_model = gaussian, sigma = fix_at 2', self._FORMULA,
                                  f'{self._EXPERIMENT}, measurement_params: mp.tsv'],
                       monkeypatch, self._FILES)
        expected = np.sum((100.0 * np.exp(-0.5 * _TIMES) - _DATA) ** 2) / (2 * 2.0 ** 2)
        assert _score(config, {'Obs_A': _HALF_DECAY}, {'k': 0.5}) == pytest.approx(
            expected, rel=1e-6)

    @pytest.mark.petab
    def test_control_fitted_scale_in_a_formula_with_time_error(self, tmp_path, monkeypatch):
        """The way out that the new ``normalization = scale`` refusal offers does work."""
        config = _load(tmp_path, [_TIME_ERROR, 'observable: X, formula: c*Obs_A',
                                  'uniform_var = c 0.1 10', self._EXPERIMENT],
                       monkeypatch, {'x.exp': _exp('X')})
        assert _score(config, {'Obs_A': _HALF_DECAY}, {'k': 0.5, 'c': 2.0}) == pytest.approx(
            _marginal_gaussian(2.0 * _HALF_DECAY, 2.0, 0.2), rel=1e-6)

    def test_control_bootstrap_weights_reach_the_time_error_score(self, tmp_path, monkeypatch):
        """``time_error`` is not in the bootstrap refusal, and must not be: it reads weights."""
        config = _load(tmp_path, [_TIME_ERROR, self._EXPERIMENT, 'bootstrap = 2'],
                       monkeypatch, {'x.exp': _exp('Obs_A')})
        (experiments,) = config.exp_data.values()
        (exp,) = experiments.values()
        weights = (0.0, 1.0, 2.0)
        exp.weights = np.ones_like(exp.data)
        exp.weights[:, exp.cols['Obs_A']] = weights
        full = 2.0 * _HALF_DECAY
        assert _score(config, {'Obs_A': full}, {'k': 0.5}) == pytest.approx(
            _marginal_gaussian(full, 2.0, 0.2, weights), rel=1e-6)


class TestObservableNamedLikeANoiseColumn:
    """#818 and #958: a column that ends in ``_SD`` is a noise column only next to the column it
    belongs to. The objective scores ``Obs_SD`` here, because the data has no column ``Obs``."""

    _OBSERVABLE = 'observable: Obs_SD, formula: 2*Obs_A'

    @pytest.mark.petab
    def test_noise_model_for_an_observable_that_ends_in_sd(self, tmp_path, monkeypatch):
        """It was refused with "does not match any scored column ... (available columns: (none))"."""
        config = _load(tmp_path, ['objective = sos', self._OBSERVABLE,
                                  'noise_model Obs_SD = gaussian, sigma = fix_at 2',
                                  'experiment: meas, data: x.exp, t_end: 4, n_steps: 400'],
                       monkeypatch, {'x.exp': _exp('Obs_SD')})
        slow = 50.0 * np.exp(-0.3 * _SIM_TIMES)
        expected = np.sum((100.0 * np.exp(-0.3 * _TIMES) - _DATA) ** 2) / (2 * 2.0 ** 2)
        assert _score(config, {'Obs_A': slow}, {'k': 0.3}) == pytest.approx(expected, rel=1e-6)

    @pytest.mark.petab
    def test_measurement_params_for_an_observable_that_ends_in_sd(self, tmp_path, monkeypatch):
        """It was refused, because 'Obs_SD' was "not a scored observable column"."""
        table = 'column\ttime\tplaceholder\ttoken\n' + ''.join(
            f'Obs_SD\t{t:g}\tnoiseParameter1_Obs_SD\t{s}\n' for t, s in zip(_TIMES, (1, 2, 4)))
        config = _load(tmp_path, [
            'noise_model = gaussian, sigma = formula noiseParameter1_Obs_SD', self._OBSERVABLE,
            'experiment: meas, data: x.exp, t_end: 4, n_steps: 400, measurement_params: mp.tsv',
        ], monkeypatch, {'x.exp': _exp('Obs_SD'), 'mp.tsv': table})
        slow = 50.0 * np.exp(-0.3 * _SIM_TIMES)
        sigma = np.array([1.0, 2.0, 4.0])
        residual = (100.0 * np.exp(-0.3 * _TIMES) - _DATA) / sigma
        # A sigma that changes from row to row keeps its log term.
        expected = 0.5 * np.sum(residual ** 2) + np.sum(np.log(sigma))
        assert _score(config, {'Obs_A': slow}, {'k': 0.3}) == pytest.approx(expected, rel=1e-6)

    @pytest.mark.parametrize('line', ['noise_model Obs_A_SD = gaussian, sigma = fix_at 2',
                                      'noise_model Obs_AA = gaussian, sigma = fix_at 2'])
    def test_control_a_real_noise_column_or_a_typo_is_refused(self, tmp_path, monkeypatch, line):
        exp = '# time\tObs_A\tObs_A_SD\n0\t100\t1\n1\t60.65\t1\n2\t36.79\t1\n'
        with pytest.raises(PybnfError, match='Obs_A'):
            _load(tmp_path, ['objective = sos', line, 'experiment: meas, data: x.exp'],
                  monkeypatch, {'x.exp': exp})


@pytest.mark.petab
def test_control_an_unmeasured_series_needs_no_measurement_params(tmp_path, monkeypatch):
    """#958: experiment ``second`` has no reading of Obs_B, so its rows need no sigma token."""
    exp = '# time\tObs_A\tObs_B\n0\t100\t{}\n1\t60.65\t{}\n2\t36.79\t{}\n'
    table = 'column\ttime\tplaceholder\ttoken\n' + ''.join(
        f'Obs_B\t{t:g}\tnoiseParameter1_Obs_B\t2\n' for t in _TIMES)
    lines = ['noise_model = gaussian, sigma = fix_at 1',
             'noise_model Obs_B = gaussian, sigma = formula noiseParameter1_Obs_B',
             'experiment: first, data: first.exp, measurement_params: mp.tsv',
             'experiment: second, data: second.exp']
    files = {'first.exp': exp.format(1, 39, 63), 'mp.tsv': table}
    _load(tmp_path, lines, monkeypatch, {**files, 'second.exp': exp.format(*['nan'] * 3)})
    with pytest.raises(PybnfError, match='second.*noiseParameter1_Obs_B'):
        _load(tmp_path, lines, monkeypatch, {**files, 'second.exp': exp.format('nan', 39, 'nan')})


def _table(header, rows):
    return '\n'.join('\t'.join(map(str, row)) for row in [header, *rows]) + '\n'


def _write_petab(folder, observables, parameters, readings, conditions=None):
    """Write a PEtab v2 problem by hand. ``readings`` are (observable, time, value, observable
    overrides, noise overrides)."""
    folder.mkdir()
    (folder / 'decay.bngl').write_text(_BNGL)
    experiment = 'e1' if conditions else ''
    files = {
        'observables': _table(
            ['observableId', 'observableFormula', 'noiseFormula', 'noiseDistribution',
             'observablePlaceholders', 'noisePlaceholders'], observables),
        'parameters': _table(
            ['parameterId', 'estimate', 'lowerBound', 'upperBound', 'nominalValue'], parameters),
        'measurements': _table(
            ['observableId', 'experimentId', 'time', 'measurement', 'observableParameters',
             'noiseParameters'],
            [(obs, experiment, *rest) for obs, *rest in readings]),
    }
    if conditions:
        files['conditions'] = _table(['conditionId', 'targetId', 'targetValue'], conditions)
        files['experiments'] = _table(['experimentId', 'time', 'conditionId'], [('e1', 0, 'c1')])
    text = 'format_version: 2.0.0\n'
    for kind, body in files.items():
        (folder / f'{kind}.tsv').write_text(body)
        text += f'{kind[:-1]}_files:\n  - {kind}.tsv\n'
    text += 'model_files:\n  decay:\n    location: decay.bngl\n    language: bngl\n'
    (folder / 'problem.yaml').write_text(text)
    return folder / 'problem.yaml'


def _lint_errors(yaml):
    from petab.v2 import Problem
    from petab.v2.lint import lint_problem
    return [issue for issue in lint_problem(Problem.from_yaml(yaml))
            if issue.level.name in ('ERROR', 'CRITICAL')]


@pytest.mark.petab
class TestImportOfAnUnusedPlaceholder:
    """#958: PEtab lets an observable declare a placeholder that its formula does not use. libpetab
    only warns that it has no effect. An import must still give a configuration that loads."""

    @pytest.mark.parametrize('kind', ['observable', 'noise'])
    def test_imported_configuration_loads(self, tmp_path, monkeypatch, kind):
        """The import succeeded, and loading imported.conf was refused with "Unused
        measurement_params placeholder"."""
        if kind == 'observable':
            observables = [('Xo', 'observableParameter1_Xo*Obs_A', 1, 'normal',
                            'observableParameter1_Xo;observableParameter2_Xo', '')]
            overrides = [('2;7', ''), ('3;7', ''), ('4;7', '')]
        else:
            observables = [('Xo', '2*Obs_A', 'noiseParameter1_Xo', 'normal', '',
                            'noiseParameter1_Xo;noiseParameter2_Xo')]
            overrides = [('', '1;7'), ('', '2;7'), ('', '3;7')]
        yaml = _write_petab(
            tmp_path / 'petab', observables, [('k', 'true', 0.05, 3, 0.5)],
            [('Xo', f'{t:g}', y, *both) for t, y, both in zip(_TIMES, _DATA, overrides)])
        assert _lint_errors(yaml) == []
        import_job(yaml, tmp_path / 'back')
        monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
        config = _load_text(tmp_path / 'back', 'imported.conf')
        assert [v.name for v in config.variables] == ['k']


@pytest.mark.petab
class TestImportOfAParameterThatAConditionUses:
    """#818: the import refuses an estimated parameter that only an unmeasured observable's noise
    uses. A condition's ``targetValue`` is another use, and there the data does inform it."""

    @staticmethod
    def _problem(folder, conditions):
        return _write_petab(
            folder,
            [('Xo', '2*Obs_A', 1, 'normal', '', ''), ('Yo', '2*Obs_B', 'a_init', 'normal', '', '')],
            [('k', 'true', 0.05, 3, 0.5), ('a_init', 'true', 1, 1000, 100)],
            [('Xo', f'{t:g}', y, '', '') for t, y in zip(_TIMES, _DATA)], conditions)

    def test_parameter_that_sets_the_initial_amount(self, tmp_path, monkeypatch):
        """It was refused with "The data cannot inform a_init". Condition c1 sets the initial
        amount A0 to a_init, and every reading of Xo is proportional to A0."""
        yaml = self._problem(tmp_path / 'petab', [('c1', 'A0', 'a_init')])
        assert _lint_errors(yaml) == []
        import_job(yaml, tmp_path / 'back')
        monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
        config = _load_text(tmp_path / 'back', 'imported.conf')
        assert {v.name for v in config.variables} == {'k', 'a_init'}

    @pytest.mark.parametrize('other_use', ['formula', 'row_token'])
    def test_control_parameter_that_a_measured_observable_uses(self, tmp_path, monkeypatch,
                                                               other_use):
        """The import keeps ``shared``: it is in the formula, or in a row, of what is measured."""
        if other_use == 'formula':
            measured = ('Xo', 'shared*Obs_A', 1, 'normal', '', '')
            tokens = ['', '', '']
            extra = []
        else:
            measured = ('Xo', '2*Obs_A', 'noiseParameter1_Xo', 'normal', '', 'noiseParameter1_Xo')
            extra = ['other']
            tokens = ['shared', 'shared', 'other']
        yaml = _write_petab(
            tmp_path / 'petab', [measured, ('Yo', '2*Obs_B', 'shared', 'normal', '', '')],
            [('k', 'true', 0.05, 3, 0.5),
             *((name, 'true', 0.1, 10, 1) for name in ['shared', *extra])],
            [('Xo', f'{t:g}', y, '', token) for t, y, token in zip(_TIMES, _DATA, tokens)])
        assert _lint_errors(yaml) == []
        import_job(yaml, tmp_path / 'back')
        monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
        config = _load_text(tmp_path / 'back', 'imported.conf')
        assert {v.name for v in config.variables} == {'k', 'shared', *extra}

    def test_control_parameter_that_nothing_else_uses(self, tmp_path):
        yaml = self._problem(tmp_path / 'petab', [('c1', 'A0', '100')])
        with pytest.raises(PybnfError, match='a_init'):
            import_job(yaml, tmp_path / 'back')


@pytest.mark.petab
def test_control_the_noise_of_a_dose_response_is_imported(tmp_path, monkeypatch):
    """#818: the import leaves out the noise of an unmeasured observable. An observable that only
    a dose response measures is measured, so its sigma of 3 must survive the import."""
    doses, readings = np.array([1.0, 2.0, 4.0]), np.array([1.0, 2.5, 7.0])
    folder = tmp_path / 'petab'
    _write_petab(
        folder, [('Ao', 'Obs_A', 1, 'normal', '', ''), ('Bo', 'Obs_B', 3, 'normal', '', '')],
        [('k', 'true', 0.05, 3, 0.5)], [('Ao', f'{t:g}', y, '', '') for t, y in zip(_TIMES, _DATA)],
        [('c0', 'A0', 100), *((f'c{i}', 'A0', dose) for i, dose in enumerate(doses, start=1))])
    (folder / 'experiments.tsv').write_text(_table(
        ['experimentId', 'time', 'conditionId'],
        [('e1', 0, 'c0'), ('dr_1', 0, 'c1'), ('dr_2', 0, 'c2'), ('dr_3', 0, 'c3')]))
    with (folder / 'measurements.tsv').open('a') as table:
        for i, y in enumerate(readings, start=1):
            table.write(f'Bo\tdr_{i}\t5\t{y}\t\t\n')
    assert _lint_errors(folder / 'problem.yaml') == []
    import_job(folder / 'problem.yaml', tmp_path / 'back')
    monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
    config = _load_text(tmp_path / 'back', 'imported.conf')

    (experiments,) = config.exp_data.values()
    (suffix, exp), = [(name, data) for name, data in experiments.items() if 'Obs_B' in data.cols]
    sim = Data()
    sim.cols = {exp.indvar: 0, 'Obs_B': 1}
    sim.headers = {0: exp.indvar, 1: 'Obs_B'}
    sim.indvar = exp.indvar
    sim.data = np.column_stack([doses, doses])
    config.obj._pset_values = {'k': 0.5}
    expected = np.sum((doses - readings) ** 2) / (2 * 3.0 ** 2)
    assert config.obj.evaluate(sim, exp, data_key=suffix) == pytest.approx(expected, rel=1e-9)
