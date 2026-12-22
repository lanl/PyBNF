"""Second independent review of the batch A option refusals (#820, #818, #958, #1059).

Every expected score is worked out here with numpy and scipy from the closed-form decay
100*exp(-k*t). Every PEtab problem is written by hand, not by PyBNF's exporter.

A docstring that says what went wrong names a defect that the review found, and that is now fixed.
The others are controls, or cover a line that the other tests do not.
"""

import re

import numpy as np
import pytest
from scipy import stats
from scipy.integrate import trapezoid

from pybnf._bngsim_caps import BNGSIM_HAS_OUTPUT_SENS
from pybnf.algorithms.optimizers.gradient_base import _unsupported_scored_output
from pybnf.config import Configuration
from pybnf.data import Data
from pybnf.petab.export import export_job
from pybnf.petab.import_ import import_job
from pybnf.printing import PybnfError
from pybnf.pset import PSet

from .test_batch_a_option_refusals_review import (
    _BNGL, _DATA, _HALF_DECAY, _SIM_TIMES, _TIMES, _exp, _lint_errors, _load, _load_text,
    _marginal_gaussian, _score, _write_petab)


def _simulation(times, columns):
    sim = Data()
    names = ['time', *columns]
    sim.cols = {name: i for i, name in enumerate(names)}
    sim.headers = dict(enumerate(names))
    sim.indvar = 'time'
    sim.data = np.column_stack([times, *columns.values()])
    return sim


def _output_times(config):
    """The times that the loaded configuration asks the simulator for."""
    (model,) = config.models.values()
    (line,) = [action for action in model.actions if 'suffix=>"meas"' in action]
    listed = re.search(r'sample_times=>\[([^]]*)\]', line)
    if listed:
        return np.array([float(t) for t in listed.group(1).split(',')])
    start, end, steps = (float(re.search(rf'{key}=>([-+.\deE]+)', line).group(1))
                         for key in ('t_start', 't_end', 'n_steps'))
    return np.linspace(start, end, int(steps) + 1)


def _gaussian_cost(prediction, reading, sigma):
    return np.sum((np.asarray(prediction) - np.asarray(reading)) ** 2) / (2 * sigma ** 2)


class TestCumulativeWithAZeroTimeError:
    """#820: a ``time_error`` experiment is simulated on a dense grid even when its ``sigma_t`` is
    0. The ordinary objective then differences a cumulative count between neighbouring grid
    rows, not between the times of the data."""

    _READINGS = np.array([0.0, 39.0, 24.0])      # counts per interval
    _EXPERIMENT = 'experiment: meas, data: x.exp, t_end: 4, n_steps: 40'

    @pytest.mark.parametrize('clause', [
        '', ', time_error = truncated_normal, sigma_t = fix_at 0'], ids=['control', 'sigma_t_0'])
    def test_counts_per_interval(self, tmp_path, monkeypatch, clause):
        """With sigma_t = 0 the job loaded, and a prediction for an interval of length 1 was the
        increase over the last 0.1. A fit to exact data returned k = 0.75 for a true 0.5."""
        exp = '# time\tObs_B\n' + ''.join(
            f'{t:g}\t{y:g}\n' for t, y in zip(_TIMES, self._READINGS))
        lines = [f'noise_model = gaussian, sigma = fix_at 2{clause}',
                 'noise_model Obs_B = gaussian, sigma = fix_at 2, cumulative',
                 self._EXPERIMENT if clause else 'experiment: meas, data: x.exp']
        try:
            config = _load(tmp_path, lines, monkeypatch, {'x.exp': exp})
        except PybnfError as error:
            assert clause and 'cumulative' in str(error.args)
            return

        def total(times):
            return 100 * (1 - np.exp(-0.7 * times))
        times = _output_times(config)
        sim = _simulation(times, {'Obs_A': 100 - total(times), 'Obs_B': total(times)})
        got = config.obj.evaluate_multiple({'decay': {'meas': sim}}, config.exp_data, [])
        expected = _gaussian_cost(np.diff(total(_TIMES), prepend=0.0), self._READINGS, 2)
        assert got == pytest.approx(expected, rel=1e-9)


class TestSimulatedColumnNamedLikeTheNoiseOfAnother:
    """#818: the objective scores every data column that the simulation provides, so ``Obs_A_SD``
    is scored next to ``Obs_A`` when the job has an observable of that name."""

    _SECOND = np.array([100.0, 60.0, 30.0])
    _EXP = '# time\tObs_A\tObs_A_SD\n' + ''.join(
        f'{t:g}\t{y:g}\t{z:g}\n' for t, y, z in zip(_TIMES, _DATA, _SECOND))

    @pytest.mark.petab
    @pytest.mark.parametrize('source', ['model', 'formula'])
    def test_its_noise_model_is_used(self, tmp_path, monkeypatch, source):
        """The first refusal of unmatched names refused this job with "'Obs_A_SD' ... does not
        match any scored column"."""
        files = {'x.exp': self._EXP}
        lines = ['objective = sos', 'noise_model Obs_A = gaussian, sigma = fix_at 2',
                 'noise_model Obs_A_SD = gaussian, sigma = fix_at 3',
                 'experiment: meas, data: x.exp']
        first, second = 2 * _HALF_DECAY, 2 * _HALF_DECAY
        if source == 'model':
            files['decay.bngl'] = _BNGL.replace('Molecules Obs_B', 'Molecules Obs_A_SD')
            columns = {'Obs_A': first, 'Obs_A_SD': second}
        else:
            lines.append('observable: Obs_A_SD, formula: 2*Obs_B')
            columns = {'Obs_A': first, 'Obs_B': second / 2}
        config = _load(tmp_path, lines, monkeypatch, files)
        exact = 100 * np.exp(-0.5 * _TIMES)
        expected = _gaussian_cost(exact, _DATA, 2) + _gaussian_cost(exact, self._SECOND, 3)
        assert _score(config, columns, {'k': 0.5}) == pytest.approx(expected, rel=1e-9)

    def test_control_a_real_noise_column_is_still_read_as_noise(self, tmp_path, monkeypatch):
        config = _load(
            tmp_path, ['noise_model = gaussian, sigma = read_exp_file _SD',
                       'experiment: meas, data: x.exp'], monkeypatch, {'x.exp': self._EXP})
        expected = np.sum(((100 * np.exp(-0.5 * _TIMES) - _DATA) / self._SECOND) ** 2) / 2
        got = _score(config, {'Obs_A': 2 * _HALF_DECAY}, {'k': 0.5})
        assert got == pytest.approx(expected, rel=1e-9)


class TestTimeErrorNoiseCheck:
    _TIMING = 'time_error = truncated_normal, sigma_t = fix_at 0.2'
    _EXPERIMENT = 'experiment: meas, data: x.exp, t_end: 4, n_steps: 400'

    @pytest.mark.parametrize('noise', [
        'neg_bin, dispersion = fix_at 5, location = mean', 'gaussian, sigma = column_mean'])
    def test_a_column_without_a_reading_is_not_judged(self, tmp_path, monkeypatch, noise):
        """Obs_B has no reading, so its noise model is never evaluated. The job was refused with
        "'Obs_B' is scored with ..."."""
        exp = '# time\tObs_A\tObs_B\n' + ''.join(
            f'{t:g}\t{y:g}\tnan\n' for t, y in zip(_TIMES, _DATA))
        config = _load(tmp_path, [
            f'noise_model = gaussian, sigma = fix_at 2, {self._TIMING}', f'noise_model Obs_B = {noise}',
            self._EXPERIMENT], monkeypatch, {'x.exp': exp})
        got = _score(config, {'Obs_A': 2 * _HALF_DECAY, 'Obs_B': _HALF_DECAY}, {'k': 0.5})
        assert got == pytest.approx(_marginal_gaussian(2 * _HALF_DECAY, 2, 0.2), rel=1e-9)

    @pytest.mark.parametrize('noise, density', [
        ('student_t, sigma = fix_at 2, df = fix_at 4',
         lambda y, mu: stats.t.pdf(y, 4, loc=mu, scale=2)),
        ('laplace, scale = fix_at 2', lambda y, mu: stats.laplace.pdf(y, loc=mu, scale=2)),
        ('gaussian, sigma = fit s1', lambda y, mu: stats.norm.pdf(y, mu, 1.7)),
    ], ids=['student_t', 'laplace', 'fitted'])
    def test_control_what_the_message_allows_is_scored(self, tmp_path, monkeypatch, noise, density):
        """The families and sources that the message and the documentation allow do score, and
        differ between them by the integral worked out here."""
        config = _load(tmp_path, [
            f'noise_model = {noise}, {self._TIMING}', self._EXPERIMENT,
            *(['uniform_var = s1 0.1 10'] if 's1' in noise else [])],
            monkeypatch, {'x.exp': _exp('Obs_A')})

        def by_hand(prediction):
            cost = 0.0
            for t, y in zip(_TIMES, _DATA):
                timing = stats.truncnorm.pdf(_SIM_TIMES, -t / 0.2, (4 - t) / 0.2, loc=t, scale=0.2)
                cost -= np.log(trapezoid(density(y, prediction) * timing, _SIM_TIMES))
            return cost
        near, far = 2 * _HALF_DECAY, 1.9 * _HALF_DECAY
        got = [_score(config, {'Obs_A': p}, {'k': 0.5, 's1': 1.7}) for p in (near, far)]
        assert got[1] - got[0] == pytest.approx(by_hand(far) - by_hand(near), rel=1e-8)


def _imported(yaml, folder, monkeypatch):
    import_job(yaml, folder)
    monkeypatch.setattr(Configuration, '_load_simulators', lambda self: None)
    return _load_text(folder, 'imported.conf')


@pytest.mark.petab
class TestPlaceholdersOfAnImportedObservable:
    """#958. In every problem Obs_A is simulated as 50*exp(-k*t)."""

    _K = ('k', 'true', 0.05, 3, 0.5)
    _AT_DATA = 50 * np.exp(-0.5 * _TIMES)

    def _problem(self, folder, observable, overrides, *parameters):
        yaml = _write_petab(folder, [observable], [self._K, *parameters], [
            ('Xo', f'{t:g}', y, *both) for t, y, both in zip(_TIMES, _DATA, overrides)])
        assert _lint_errors(yaml) == []
        return yaml

    def _check(self, config, prediction, sigma=2, **values):
        got = _score(config, {'Obs_A': _HALF_DECAY}, {'k': 0.5, **values})
        assert got == pytest.approx(_gaussian_cost(prediction, _DATA, sigma), rel=1e-9)

    def test_an_export_of_the_import_loads(self, tmp_path, monkeypatch):
        """The first placeholder is unused, so the import drops it and keeps the name
        observableParameter2_Xo. The exporter then declares that name alone, with one value per
        row. The import of that valid problem gave a job that did not load."""
        yaml = self._problem(
            tmp_path / 'petab',
            ('Xo', 'observableParameter2_Xo*Obs_A', 2, 'normal',
             'observableParameter1_Xo;observableParameter2_Xo', ''),
            [('7;2', ''), ('8;3', ''), ('9;4', '')])
        prediction = np.array([2, 3, 4]) * self._AT_DATA
        self._check(_imported(yaml, tmp_path / 'first', monkeypatch), prediction)
        export_job(tmp_path / 'first' / 'imported.conf', tmp_path / 'again')
        again, = (tmp_path / 'again').glob('*.yaml')
        assert _lint_errors(again) == []
        self._check(_imported(again, tmp_path / 'second', monkeypatch), prediction)

    @pytest.mark.parametrize('tokens', ['same', 'different'])
    def test_values_follow_the_declared_order(self, tmp_path, monkeypatch, tokens):
        """The values were given to the placeholders by the number in their name, not by the order
        in which the problem declares them."""
        yaml = self._problem(
            tmp_path / 'petab',
            ('Xo', 'observableParameter1_Xo*Obs_A + observableParameter2_Xo', 2, 'normal',
             'observableParameter2_Xo;observableParameter1_Xo', ''),
            [('2;5', ''), ('2;5', ''), ('2;5' if tokens == 'same' else '3;5', '')])
        try:
            config = _imported(yaml, tmp_path / 'back', monkeypatch)
        except PybnfError as error:
            assert 'observableParameter' in str(error.args)
            return
        offset = np.array([2, 2, 2 if tokens == 'same' else 3])
        self._check(config, 5 * self._AT_DATA + offset)

    @pytest.mark.parametrize('use', ['observable', 'noise'])
    def test_a_parameter_with_another_use_is_kept(self, tmp_path, monkeypatch, use):
        """``shared`` also fills the unused second placeholder, but a formula reads it."""
        observable = (
            'Xo', f"observableParameter1_Xo*Obs_A{'*shared' if use == 'observable' else ''}",
            'shared' if use == 'noise' else 2, 'normal',
            'observableParameter1_Xo;observableParameter2_Xo', '')
        yaml = self._problem(
            tmp_path / 'petab', observable, [('2;shared', ''), ('3;shared', ''), ('4;shared', '')],
            ('shared', 'true', 0.1, 10, 1))
        config = _imported(yaml, tmp_path / 'back', monkeypatch)
        assert {v.name for v in config.variables} == {'k', 'shared'}
        prediction = np.array([2, 3, 4]) * self._AT_DATA
        costs = []
        for shared in (1.5, 2.5):
            got = _score(config, {'Obs_A': _HALF_DECAY}, {'k': 0.5, 'shared': shared})
            costs.append((got, _gaussian_cost(prediction * shared, _DATA, 2) if use == 'observable'
                          else _gaussian_cost(prediction, _DATA, shared) + 3 * np.log(shared)))
        (got_1, hand_1), (got_2, hand_2) = costs
        assert got_2 - got_1 == pytest.approx(hand_2 - hand_1, rel=1e-9)

    def test_a_fixed_parameter_may_fill_an_unused_placeholder(self, tmp_path, monkeypatch):
        yaml = self._problem(
            tmp_path / 'petab',
            ('Xo', 'observableParameter1_Xo*Obs_A', 2, 'normal',
             'observableParameter1_Xo;observableParameter2_Xo', ''),
            [('2;held', ''), ('3;held', ''), ('4;held', '')], ('held', 'false', '', '', 7))
        config = _imported(yaml, tmp_path / 'back', monkeypatch)
        assert [v.name for v in config.variables] == ['k']
        self._check(config, np.array([2, 3, 4]) * self._AT_DATA)

    def test_a_parameter_that_fills_a_single_unused_noise_placeholder_is_refused(self, tmp_path):
        yaml = self._problem(
            tmp_path / 'petab', ('Xo', '2*Obs_A', 2, 'normal', '', 'noiseParameter1_Xo'),
            [('', 'extra')] * 3, ('extra', 'true', 0.1, 10, 1))
        with pytest.raises(PybnfError, match='extra.*placeholder 1'):
            import_job(yaml, tmp_path / 'back')

    @pytest.mark.parametrize('kind', ['observable', 'noise', 'only_noise'])
    def test_a_placeholder_with_a_name_of_its_own_is_not_taken_for_unused(
            self, tmp_path, monkeypatch, kind):
        """PEtab lets a placeholder have any name. The import may refuse one that a formula uses,
        by its name. It must not drop the values."""
        if kind == 'observable':
            observable = ('Xo', 'own*Obs_A', 2, 'normal', 'own;spare', '')
            overrides = [('2;7', ''), ('3;7', ''), ('4;7', '')]
        elif kind == 'noise':
            observable = ('Xo', '2*Obs_A', 'own', 'normal', '', 'own;spare')
            overrides = [('', '2;7'), ('', '3;7'), ('', '4;7')]
        else:
            observable = ('Xo', '2*Obs_A', 'own', 'normal', '', 'own')
            overrides = [('', '2'), ('', '3'), ('', '4')]
        yaml = self._problem(tmp_path / 'petab', observable, overrides)
        values = np.array([2, 3, 4])
        try:
            config = _imported(yaml, tmp_path / 'back', monkeypatch)
        except PybnfError as error:
            assert kind != 'only_noise' and re.search(r'\bown\b', str(error.args))
            return
        if kind == 'observable':
            self._check(config, values * self._AT_DATA)
        else:
            costs = [(_score(config, {'Obs_A': scale * _HALF_DECAY}, {'k': 0.5}),
                      np.sum((2 * scale * self._AT_DATA - _DATA) ** 2 / (2 * values ** 2)))
                     for scale in (1, 0.9)]
            assert costs[1][0] - costs[0][0] == pytest.approx(costs[1][1] - costs[0][1], rel=1e-9)


_SCAN = ('parameter_scan({method=>"ode",parameter=>"A0",par_min=>1,par_max=>4,n_scan_pts=>4,'
         't_end=>12,n_steps=>1,%ssuffix=>"tc"})')
_SCORED_RUN = 'simulate({method=>"ode",t_end=>3,n_steps=>3,suffix=>"tc"})'
_ODE = 'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"eq"})'
_SSA = 'simulate({method=>"ssa",t_end=>5,n_steps=>5,seed=>1,suffix=>"ssa"})'
_RESET = 'resetConcentrations()'

#: name -> (the actions, whether the backend refuses them). The committed list has the scored
#: scan as its last action; these score a simulate, or have more actions after the scored one.
_LISTS = {
    'run_after_ssa': ([_SSA, _SCORED_RUN], True),
    'run_after_ssa_and_reset': ([_SSA, _RESET, _SCORED_RUN], False),
    'run_after_seed_label': (['saveConcentrations("f")', _ODE, 'resetConcentrations("f")',
                              _SCORED_RUN], True),
    'run_after_run': ([_ODE, _SCORED_RUN], False),
    'ssa_after_scan': ([_SCAN % '', _SSA], False),
    'ssa_and_ode_after_scan': ([_SCAN % '', _SSA, _ODE], True),
    'ode_after_scan': ([_SCAN % '', _ODE], False),
    'scan_after_scan': ([_SCAN.replace('"tc"', '"other"') % '', _SCAN % ''], False),
}


@pytest.mark.bngsim
@pytest.mark.skipif(not BNGSIM_HAS_OUTPUT_SENS, reason='needs bngsim output sensitivities')
@pytest.mark.parametrize('case', sorted(_LISTS))
def test_preflight_agrees_with_the_backend_wherever_the_scored_action_is(tmp_path, case):
    """#1059: the oracle is the backend, which runs the actions of a real model."""
    from . import recovery_harness as H
    H.require_bng2pl()
    actions, expected = _LISTS[case]
    scan = any('parameter_scan' in action and '"tc"' in action for action in actions)
    points = (1, 2, 3, 4) if scan else (0, 1, 2, 3)
    (tmp_path / 'decay.bngl').write_text(
        _BNGL + 'begin actions\n  generate_network({overwrite=>1})\n'
        + ''.join(f'  {action}\n' for action in actions) + 'end actions\n')
    (tmp_path / 'tc.exp').write_text(
        f"# {'A0' if scan else 'time'}\tObs_A\n" + ''.join(f'{x}\t1\n' for x in points))
    (tmp_path / 'job.conf').write_text('\n'.join([
        'edition = 2', 'bngl_backend = bngsim', 'model = decay.bngl : tc.exp', 'job_type = de',
        'objective = sos', 'uniform_var = k 0.05 3', 'population_size = 4', 'max_iterations = 2',
        'random_seed = 2', f"output_dir = {tmp_path / 'out'}"]) + '\n')
    config = _load_text(tmp_path, 'job.conf')
    built = H.build(config, 'de').model_list[0]
    refused = _unsupported_scored_output(built, config.exp_data, config.constraints)

    model = built.copy_with_param_set(PSet([config.variables[0].set_value(0.5)]))
    model._scored_suffixes = {'tc'}
    model.enable_output_sensitivities(params=['k'])
    try:
        model.execute(str(tmp_path), 'run', 60)
        backend_refuses = False
    except PybnfError:
        backend_refuses = True
    assert (refused is not None, backend_refuses) == (expected, expected)
    if refused:
        named = ("a list of actions whose simulate with suffix 'eq'"
                 if case == 'ssa_and_ode_after_scan' else 'a simulate that starts from')
        assert refused[0] == 'tc' and refused[1].startswith(named)
