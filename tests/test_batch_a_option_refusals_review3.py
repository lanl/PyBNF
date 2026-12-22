"""Third independent review of the batch A option refusals (#820, #818, #958).

Written against 02e43a0a, where the controls and the last test passed and the others failed. The
defects they show are fixed. The docstrings say whether the code before the change (204093a8) has
them too.
"""

import re

import numpy as np
import pytest

from pybnf.data import Data
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError
from pybnf.pset import PSet

from .test_batch_a_option_refusals_review import _BNGL, _load, _load_text

_K = 0.5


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


class TestPeakOfADenseGrid:
    """#820: a ``time_error`` experiment is simulated past its last data point. The data are
    normalized by their own maximum, and the simulation by the maximum of that longer curve."""

    @pytest.mark.parametrize('clause', [
        '', ', time_error = truncated_normal, sigma_t = fix_at 0',
        ', time_error = truncated_normal, sigma_t = fix_at 0.05'],
        ids=['control', 'sigma_t_0', 'sigma_t_0.05'])
    @pytest.mark.parametrize('method', ['peak', 'unit'])
    def test_exact_data_are_fitted_best_by_the_true_rate(self, tmp_path, monkeypatch, method,
                                                         clause):
        """Before the change too: Obs_B grows as 100*(1 - exp(-k*t)), so its maximum is at the
        last time. For exact data of k = 0.5 a fit returned 0.68 (sigma_t 0) or 0.70 (0.05)."""
        times = np.arange(5.0)

        def grown(k, at):
            return 100 * (1 - np.exp(-k * at))
        readings = grown(_K, times) / grown(_K, times).max()     # starts at 0: 'unit' is 'peak'
        exp = '# time\tObs_B\n' + ''.join(f'{t:g}\t{y:.12g}\n' for t, y in zip(times, readings))
        try:
            config = _load(tmp_path, [
                f'noise_model = gaussian, sigma = fix_at 0.02{clause}', f'normalization = {method}',
                'experiment: meas, data: x.exp' + (', t_end: 12, n_steps: 480' if clause else '')],
                monkeypatch, {'x.exp': exp})
        except PybnfError as error:
            assert clause and method in str(error.args) and 'time_error' in str(error.args)
            return
        at = _output_times(config)

        def cost(k):
            sim = Data()
            sim.cols, sim.headers = {'time': 0, 'Obs_B': 1}, {0: 'time', 1: 'Obs_B'}
            sim.indvar = 'time'
            sim.data = np.column_stack([at, grown(k, at)])
            sim.normalize(config.config['normalization']['meas'])
            return config.obj.evaluate_multiple({'decay': {'meas': sim}}, config.exp_data, [])
        assert cost(_K) < cost(0.7)


_TIMES_MINUS_K = ('<math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><cn>-1</cn>'
                  '<ci>k</ci><ci>{}</ci></apply></math>')
_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
<model id="m">
<listOfCompartments><compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
</listOfCompartments>
<listOfSpecies><species id="A" compartment="cell" initialConcentration="100"
 hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/></listOfSpecies>
<listOfParameters><parameter id="k" value="0.5" constant="true"/>
<parameter id="A_SD" value="40" constant="false"/></listOfParameters>
<listOfRules>""" + ''.join(
    f'<rateRule variable="{name}">{_TIMES_MINUS_K.format(name)}</rateRule>'
    for name in ('A', 'A_SD')) + '</listOfRules>\n</model></sbml>\n'


@pytest.mark.bngsim_sbml
class TestParameterThatARateRuleDrives:
    """#818: bngsim writes such a parameter of an SBML model as an output column, as it does a
    species. The objective scores it next to ``A``."""

    def _config(self, tmp_path, *lines):
        times = np.arange(4.0)
        decay = np.exp(-_K * times)
        (tmp_path / 'm.xml').write_text(_SBML)
        (tmp_path / 'x.exp').write_text('# time\tA\tA_SD\n' + ''.join(
            f'{t:g}\t{y:.10g}\t{y:.10g}\n' for t, y in zip(times, decay)))
        (tmp_path / 'job.conf').write_text('\n'.join([
            'edition = 2', 'model: m.xml', 'sbml_backend = bngsim',
            'noise_model = gaussian, sigma = fix_at 1', 'experiment: meas, data: x.exp',
            'uniform_var = k 0.05 3', 'job_type = de', 'population_size = 4',
            'max_iterations = 2', f"output_dir = {tmp_path / 'out'}", *lines]) + '\n')
        return _load_text(tmp_path, 'job.conf')

    def test_its_noise_model_loads(self, tmp_path):
        """Before the change it loads and is scored. It was refused with "'A_SD' ... does not match
        any scored column ... the line has no effect: remove it"."""
        config = self._config(tmp_path, 'noise_model A_SD = gaussian, sigma = fix_at 3')
        assert set(config.obj.overrides) == {'A_SD'}

    def test_every_scored_column_is_normalized(self, tmp_path):
        """Before the change too: the raw A_SD, 40 at the start, was compared with data that
        start at 1. A fit to exact data returned k = 2.97 for a true 0.5."""
        from . import recovery_harness as H
        config = self._config(tmp_path, 'normalization = init')
        model, = H.build(config, 'de').model_list
        out = model.copy_with_param_set(
            PSet([config.variables[0].set_value(_K)])).execute(str(tmp_path), 'run', 60)
        simulated = set(out['meas'].cols) & {'A', 'A_SD'}
        (_method, columns), = config.config['normalization']['meas']
        assert set(columns) == simulated


@pytest.mark.petab
def test_two_names_of_one_measurement_params_file(tmp_path, monkeypatch):
    """#958, not before the change: two experiments share a file, and one of them names it through
    a symbolic link. It was refused with "no experiment that names this file has data"."""
    rows = 'column\ttime\tplaceholder\ttoken\n' + ''.join(
        f'Obs_B\t{t}\tnoiseParameter1_Obs_B\t{s}\n' for t, s in ((0, 2), (1, 3), (2, 4)))
    (tmp_path / 'link.tsv').symlink_to('mp.tsv')
    config = _load(tmp_path, [
        'noise_model = gaussian, sigma = fix_at 1',
        'noise_model Obs_B = gaussian, sigma = formula noiseParameter1_Obs_B',
        'experiment: one, data: both.exp, measurement_params: mp.tsv',
        'experiment: two, data: a.exp, measurement_params: link.tsv'], monkeypatch, {
            'mp.tsv': rows, 'a.exp': '# time\tObs_A\n0\t100\n1\t61\n2\t37\n',
            'both.exp': '# time\tObs_A\tObs_B\n0\t100\t0\n1\t61\t39\n2\t37\t63\n'})
    assert set(config.exp_data['decay']) == {'one', 'two'}


@pytest.mark.petab
def test_placeholder_ten_comes_after_placeholder_two(tmp_path):
    """The declared order is that of the numbers, not of the text. No other test has a number
    above 9, so sorting the names as text passed them all and swapped the two values.

    The oracle is the PEtab rule: the n-th value of a cell belongs to the n-th declared name."""
    names = ('observableParameter2_Xo', 'observableParameter10_Xo')
    values = [dict(zip(names, (20 + t, 100 + t))) for t in range(3)]
    (tmp_path / 'decay.bngl').write_text(_BNGL)
    (tmp_path / 'x.exp').write_text('# time\tXo\n0\t100\n1\t61\n2\t37\n')
    (tmp_path / 'mp.tsv').write_text('column\ttime\tplaceholder\ttoken\n' + ''.join(
        f'Xo\t{t}\t{name}\t{value}\n'
        for t, row in enumerate(values) for name, value in row.items()))
    (tmp_path / 'job.conf').write_text('\n'.join([
        'edition = 2', 'model: decay.bngl', 'objective = sos',
        f'observable: Xo, formula: {names[1]}*Obs_A + {names[0]}', 'uniform_var = k 0.05 3',
        'job_type = de', 'population_size = 4', 'max_iterations = 2',
        'experiment: meas, data: x.exp, measurement_params: mp.tsv']) + '\n')
    export_job(tmp_path / 'job.conf', tmp_path / 'petab')

    def table(name):
        header, *rows = [line.split('\t') for line in
                         (tmp_path / 'petab' / name).read_text().splitlines()]
        return [dict(zip(header, row)) for row in rows]

    (observable,) = table('observables.tsv')
    declared = observable['observablePlaceholders'].split(';')
    assert [dict(zip(declared, map(float, row['observableParameters'].split(';'))))
            for row in table('measurements.tsv')] == values
