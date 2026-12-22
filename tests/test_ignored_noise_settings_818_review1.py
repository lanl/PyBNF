"""Review tests for the refusals of #818, #820, #822, #825, #958 and #1015.

The largest risk of a new load-time refusal is that it rejects a job that is correct. The first
part scores such jobs and compares each with a sum written out in numpy or scipy. The second part
covers a per-observable line that is still accepted and never used, and a refusal whose advice
does not work. No simulator runs: a synthetic curve is handed to the loaded objective.
"""

import numpy as np
import pytest
from scipy import stats

from .context import config, parse, printing
from pybnf.data import Data
from pybnf.petab import export_job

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
SIGMA_A = np.array([1., 1., 1., 1000.])
SIGMA_B = np.array([2., 2., 4., 4.])
NOT_MEASURED = np.full(4, np.nan)

FIT = ['job_type = de', 'population_size = 4', 'max_iterations = 2', 'verbosity = 0']
E2 = ['edition = 2', 'model: m.bngl', 'uniform_var = k 0.05 3'] + FIT


def _table(header, *columns):
    return '\n'.join(['# ' + '\t'.join(header)]
                     + ['\t'.join(repr(float(v)) for v in row) for row in zip(*columns)]) + '\n'


def _sidecar(*bindings):
    """A measurement_params file giving ``(column, placeholder, values)`` at every time."""
    rows = ['column\ttime\tplaceholder\ttoken']
    rows += [f'{column}\t{t}\t{placeholder}\t{v}'
             for column, placeholder, values in bindings for t, v in zip(TIMES, values)]
    return '\n'.join(rows) + '\n'


def _per_row(residual_of, sigma):
    """The Gaussian score with an estimated-type sigma: its ln(sigma) term is kept."""
    return np.sum((PRED - residual_of) ** 2 / (2 * sigma ** 2) + np.log(sigma))


@pytest.fixture
def job(tmp_path, monkeypatch):
    """``job(lines, **files)`` writes the job into a directory of its own and loads it."""
    monkeypatch.chdir(tmp_path)
    files = {'m.bngl': MODEL % ('0.5', ''), 'n.bngl': MODEL % ('0.5', ''),
             'legacy.bngl': MODEL % ('k__FREE', ACTIONS),
             'a.exp': _table(['time', 'Obs_A'], TIMES, OBS_A),
             'b.exp': _table(['time', 'Obs_B'], TIMES, OBS_B),
             'ab.exp': _table(['time', 'Obs_A', 'Obs_B'], TIMES, OBS_A, OBS_B),
             'd.exp': _table(['time', 'Obs_A', 'Obs_B', 'Obs_A_SD', 'Obs_B_SD'], TIMES, OBS_A,
                             OBS_B, np.full(4, 2.), np.full(4, 4.)),
             'dmut.exp': _table(['time', 'Obs_B', 'Obs_B_SD'], TIMES, OBS_B, np.full(4, 4.))}
    for name, text in files.items():
        (tmp_path / name).write_text(text)

    def load(lines, **more):
        for name, text in more.items():
            (tmp_path / name.replace('__', '.')).write_text(text)
        (tmp_path / 'fit.conf').write_text('\n'.join(lines) + '\n')
        return config.Configuration(parse.ploop(
            (tmp_path / 'fit.conf').read_text().splitlines(keepends=True)))
    return load


def _score(conf):
    """The loaded objective's score of the exact curve 100 exp(-0.5 t) for every data set."""
    curve = np.column_stack([TIMES, PRED, PRED])
    sim = {model: {suffix: Data.from_columns(curve.copy(), ['time', 'Obs_A', 'Obs_B'])
                   for suffix in by_suffix} for model, by_suffix in conf.exp_data.items()}
    return conf.obj.evaluate_multiple(sim, conf.exp_data, [])


# =============================================================================================
# Correct jobs must still load, and score what they say
# =============================================================================================

def test_a_column_left_blank_in_one_experiment_needs_no_per_row_values_there(job, tmp_path):
    """Two experiments share a column layout, and e1 did not measure Obs_B: its column is all
    nan. Nothing in e1 is scored with Obs_B's per-row sigma, so e1 needs no values for it."""
    pytest.importorskip('petab')
    lines = E2 + ['noise_model = normal, sigma = fix_at 1',
                  'noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B',
                  'experiment: e1, data: blank.exp',
                  'experiment: e2, data: ab.exp, measurement_params: mp.tsv']
    conf = job(lines, blank__exp=_table(['time', 'Obs_A', 'Obs_B'], TIMES, OBS_A, NOT_MEASURED),
               mp__tsv=_sidecar(('Obs_B', 'noiseParameter1_Obs_B', SIGMA_B)))
    assert _score(conf) == pytest.approx(
        2 * np.sum((PRED - OBS_A) ** 2) / 2 + _per_row(OBS_B, SIGMA_B), rel=1e-12)
    export_job(tmp_path / 'fit.conf', tmp_path / 'petab')


def test_two_experiments_may_share_one_measurement_params_file(job):
    """The file gives Obs_A and Obs_B their per-row sigmas. e2 measures both and e1 only Obs_A,
    so every value in the file is read by the fit."""
    pytest.importorskip('petab')
    conf = job(E2 + ['noise_model = normal, sigma = fix_at 1',
                     'noise_model Obs_A = normal, sigma = formula noiseParameter1_Obs_A',
                     'noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B',
                     'experiment: e1, data: a.exp, measurement_params: mp.tsv',
                     'experiment: e2, data: ab.exp, measurement_params: mp.tsv'],
               mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMA_A),
                                ('Obs_B', 'noiseParameter1_Obs_B', SIGMA_B)))
    assert _score(conf) == pytest.approx(
        2 * _per_row(OBS_A, SIGMA_A) + _per_row(OBS_B, SIGMA_B), rel=1e-12)


def test_a_line_for_a_column_that_only_a_mutant_measures_is_applied(job):
    """Edition 1. The wild type measures Obs_A, and only the mutant's file has Obs_B."""
    conf = job(['model = legacy.bngl : d.exp', 'mutant = legacy mut k=0.1 : dmut.exp',
                'uniform_var = k__FREE 0.05 3', 'objfunc = chi_sq', 'bootstrap = 2',
                'noise_model Obs_B = laplace, scale = fix_at 3', 'fit_type = de'] + FIT[1:],
               d__exp=_table(['time', 'Obs_A', 'Obs_A_SD'], TIMES, OBS_A, np.full(4, 2.)))
    # A fixed scale leaves the normalizer ln(2b) out of the score.
    laplace = -np.sum(stats.laplace.logpdf(OBS_B, PRED, 3.)) - 4 * np.log(6.)
    assert _score(conf) == pytest.approx(np.sum((PRED - OBS_A) ** 2) / 8 + laplace, rel=1e-12)


def test_a_line_for_a_column_of_the_second_model_is_applied(job):
    """Two models, each with an experiment of its own, and a bootstrap over both."""
    conf = job(['edition = 2', 'model: m.bngl, n.bngl', 'uniform_var = k 0.05 3',
                'objective = sos', 'bootstrap = 2',
                'noise_model Obs_B = normal, sigma = fix_at 3',
                'experiment: d, model: m.bngl, data: a.exp',
                'experiment: e, model: n.bngl, data: b.exp'] + FIT)
    assert _score(conf) == pytest.approx(
        np.sum((PRED - OBS_A) ** 2) / 2 + np.sum((PRED - OBS_B) ** 2) / 18, rel=1e-12)


# =============================================================================================
# Still accepted and never used, and advice that does not work
# =============================================================================================

def test_a_line_that_names_a_noise_column_is_refused(job):
    """chi_sq reads Obs_A_SD as the noise of Obs_A and never scores it, so a noise model for it
    does nothing, and its parameter b is searched without effect: #818 with another name."""
    with pytest.raises(printing.PybnfError, match='Obs_A_SD'):
        job(E2 + ['objective = chi_sq', 'experiment: d, data: d.exp', 'uniform_var = b 0.1 10',
                  'noise_model Obs_A_SD = laplace, scale = fit b'])


def test_a_file_keyed_by_the_header_of_a_renamed_column_gets_advice_that_works(job):
    """The file must use the new name, Obs_A. A noise_model line for the old name, which the
    refusal suggested, is itself refused."""
    pytest.importorskip('petab')
    with pytest.raises(printing.PybnfError) as info:
        job(E2 + ['noise_model = normal, sigma = fix_at 1',
                  'noise_model Obs_A = normal, sigma = formula noiseParameter1_Obs_A',
                  'observable: Obs_A, column: measured',
                  'experiment: e, data: r.exp, measurement_params: mp.tsv'],
            r__exp=_table(['time', 'measured'], TIMES, OBS_A),
            mp__tsv=_sidecar(('measured', 'noiseParameter1_Obs_A', SIGMA_A)))
    assert 'measured is not a scored data column' in info.value.message
    assert 'noise_model measured' not in info.value.message
