"""Fourth independent review of the batch A option refusals (#820, #818).

Written against 73bee7ef, where the two cases with a ``time_error`` failed, as they do on the code
before the change (204093a8), and the others passed. The defect they show is fixed.
The last test came with the review of that fix.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from pybnf.algorithms import core
from pybnf.algorithms.base import Algorithm
from pybnf.data import Data
from pybnf.objective import ObjectiveCalculator
from pybnf.printing import PybnfError
from pybnf.pset import PSet

from .test_batch_a_option_refusals_review import _BNGL, _load, _load_text
from .test_batch_a_option_refusals_review3 import _output_times

_MEAN_RATE = _BNGL.replace('begin reaction rules', """begin functions
  rate() = Obs_B/time()
end functions
begin reaction rules""")


@pytest.mark.parametrize('clause', [
    '', ', time_error = truncated_normal, sigma_t = fix_at 0',
    ', time_error = truncated_normal, sigma_t = fix_at 0.05'],
    ids=['control', 'sigma_t_0', 'sigma_t_0.05'])
def test_init_of_a_function_that_is_undefined_at_the_start(tmp_path, monkeypatch, clause):
    """``normalization = init`` divides by the first row that has a value. ``rate`` is 0/0 at t = 0,
    so that row is t = 1 on the data grid and t = 0.01 on the dense grid of a ``time_error``.

    With sigma_t 0 a fit of exact data for k = 0.5 returned k = 0.2765 without a message. With
    sigma_t 0.05 every evaluation failed, and the run ended normally with an infinite objective.
    Either a true score or a ``PybnfError`` that names ``rate`` is right."""
    times = np.arange(1.0, 5.0)

    def rate(k, at):
        with np.errstate(invalid='ignore'):
            return 100 * (1 - np.exp(-k * at)) / at
    readings = rate(0.5, times) / rate(0.5, times[0])
    exp = '# time\trate\n' + ''.join(f'{t:g}\t{y:.12g}\n' for t, y in zip(times, readings))
    config = _load(tmp_path, [
        f'noise_model = gaussian, sigma = fix_at 0.02{clause}', 'normalization = init',
        'experiment: meas, data: x.exp' + (', t_end: 6, n_steps: 600' if clause else '')],
        monkeypatch, {'x.exp': exp, 'decay.bngl': _MEAN_RATE})
    at = np.union1d([0.0], _output_times(config))        # a run always writes its first row

    def cost(k):
        sim = Data()
        sim.cols, sim.headers = {'time': 0, 'rate': 1}, {0: 'time', 1: 'rate'}
        sim.indvar = 'time'
        sim.data = np.column_stack([at, rate(k, at)])
        sim.normalize(config.config['normalization']['meas'])
        return config.obj.evaluate_multiple({'decay': {'meas': sim}}, config.exp_data, [])
    try:
        true, other = cost(0.5), cost(0.2765)
    except PybnfError as error:
        assert clause and 'rate' in str(error.args)
        return
    assert true is not None and np.isfinite(true) and true < other


_MATH = '<math xmlns="http://www.w3.org/1998/Math/MathML">{}</math>'
_EVENT_SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
<model id="m">
<listOfCompartments><compartment id="cell" size="1" spatialDimensions="3" constant="true"/>
{compartment}</listOfCompartments>
<listOfSpecies><species id="A" compartment="cell" initialConcentration="100"
 hasOnlySubstanceUnits="false" boundaryCondition="true" constant="false"/></listOfSpecies>
<listOfParameters><parameter id="k" value="0.5" constant="true"/>{parameter}</listOfParameters>
<listOfRules><rateRule variable="A">""" + _MATH.format(
    '<apply><times/><cn>-1</cn><ci>k</ci><ci>A</ci></apply>') + """</rateRule></listOfRules>
<listOfEvents><event useValuesFromTriggerTime="true">
<trigger initialValue="true" persistent="true">""" + _MATH.format(
    '<apply><gt/><csymbol encoding="text" '
    'definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>0.5</cn></apply>'
) + """</trigger><listOfEventAssignments><eventAssignment variable="A_SD">""" + _MATH.format(
    '<cn>5</cn>') + """</eventAssignment></listOfEventAssignments></event></listOfEvents>
</model></sbml>
"""


@pytest.mark.bngsim_sbml
@pytest.mark.parametrize('kind, element', [
    ('parameter', '<parameter id="A_SD" value="2" constant="false"/>'),
    ('compartment', '<compartment id="A_SD" size="2" spatialDimensions="3" constant="false"/>')])
def test_what_only_an_event_assigns_is_not_an_output(tmp_path, kind, element):
    """bngsim counts it among its states but does not write it, so an ``A_SD`` of that kind is the
    noise column of ``A``. No other test tells it from what a rate rule drives, which is written."""
    from . import recovery_harness as H
    (tmp_path / 'm.xml').write_text(_EVENT_SBML.format(
        **{'parameter': '', 'compartment': '', kind: element}))
    (tmp_path / 'x.exp').write_text('# time\tA\tA_SD\n0\t1\t2\n1\t0.6\t2\n2\t0.4\t2\n')
    (tmp_path / 'job.conf').write_text('\n'.join([
        'edition = 2', 'model: m.xml', 'sbml_backend = bngsim', 'normalization = init',
        'noise_model = gaussian, sigma = fix_at 1', 'experiment: meas, data: x.exp',
        'uniform_var = k 0.05 3', 'job_type = de', 'population_size = 4', 'max_iterations = 2',
        f"output_dir = {tmp_path / 'out'}"]) + '\n')
    config = _load_text(tmp_path, 'job.conf')
    model, = H.build(config, 'de').model_list
    out = model.copy_with_param_set(
        PSet([config.variables[0].set_value(0.5)])).execute(str(tmp_path), 'run', 60)
    assert set(out['meas'].cols) == {'time', 'A'}
    assert config.config['normalization']['meas'] == [('init', ['A'])]


@pytest.mark.parametrize('sigma_t', ['0', '0.05'])
@pytest.mark.parametrize('scored_by', ['worker', 'scheduler'])
def test_init_without_an_initial_value_ends_the_run(tmp_path, monkeypatch, scored_by, sigma_t):
    """Both places that normalize and score a simulation record most errors as one failed parameter
    set. This one has to pass through, or every parameter set fails and the run ends normally with
    an infinite objective. The scheduler scores gradient, smoothing and model-parallel fits."""
    time_error = f'time_error = truncated_normal, sigma_t = fix_at {sigma_t}'
    config = _load(tmp_path, [
        f'noise_model = gaussian, sigma = fix_at 1, {time_error}', 'normalization = init',
        'experiment: meas, data: x.exp, t_end: 6, n_steps: 600'],
        monkeypatch, {'x.exp': '# time\trate\n1\t1\n2\t0.8\n', 'decay.bngl': _MEAN_RATE})
    at = np.linspace(0, 6, 601)
    sim = Data()
    sim.cols, sim.headers, sim.indvar = {'time': 0, 'rate': 1}, {0: 'time', 1: 'rate'}, 'time'
    sim.data = np.column_stack([at, np.append(np.nan, np.exp(-at[1:]))])
    simdata, settings = {'decay': {'meas': sim}}, config.config['normalization']
    if scored_by == 'worker':
        calculator = ObjectiveCalculator(config.obj, config.exp_data, config.constraints)
        job = core.Job([], PSet([]), 'sim_1', str(tmp_path), None,
                       core._ResolvedFuture(calculator), settings, {})
        monkeypatch.setattr(job, '_run_models', lambda: simdata)
        score = job.run_simulation
    else:
        fit = SimpleNamespace(config=config, objective=config.obj, exp_data=config.exp_data)

        def score():
            return Algorithm.score_result(fit, core.Result(PSet([]), simdata, 'sim_1'))
    with pytest.raises(PybnfError, match="'rate' has no value at the start"):
        score()
