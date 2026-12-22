"""Second review of the refusals of #818 and #958: the checks on noise columns, shared files and
blank columns.

An ``<observable>_SD`` column is not always noise. A model may output ``Obs_A_SD`` itself, and then
the fit scores the column like any other. Each score is compared with a sum written out in numpy.
No simulator runs: a synthetic curve is handed to the loaded objective.
"""

import numpy as np
import pytest

from .context import config, parse, printing
from pybnf.data import Data
from pybnf.petab import export_job, import_job

MODEL = """\
begin model
begin parameters
  k 0.5
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Obs_A A()
  Molecules %s A()
end observables
begin reaction rules
  A() -> 0 k
end reaction rules
end model
"""
TIMES = np.array([0., 1., 2., 3.])
OBS_A = np.array([100., 61., 36., 23.])
SECOND = np.array([90., 50., 40., 30.])
PRED = 100 * np.exp(-0.5 * TIMES)
SIGMAS = [2., 2., 4., 4.]
BLANK = np.full(4, np.nan)

E2 = ['edition = 2', 'model: m.bngl', 'job_type = de', 'uniform_var = k 0.05 3',
      'population_size = 4', 'max_iterations = 2', 'verbosity = 0',
      'noise_model = normal, sigma = fix_at 1']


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
    """``job(lines, second=..., **files)`` writes the job into a directory of its own and loads
    it. ``second`` names the model's second observable."""
    monkeypatch.chdir(tmp_path)

    def load(lines, second='Obs_B', **files):
        (tmp_path / 'm.bngl').write_text(MODEL % second)
        for name, text in files.items():
            (tmp_path / name.replace('__', '.')).write_text(text)
        (tmp_path / 'fit.conf').write_text('\n'.join(lines) + '\n')
        return config.Configuration(parse.ploop(
            (tmp_path / 'fit.conf').read_text().splitlines(keepends=True)))
    return load


def _score(conf, second='Obs_B'):
    """The loaded objective's score of the exact curve 100 exp(-0.5 t) for every data set."""
    curve = np.column_stack([TIMES, PRED, PRED])
    sim = {model: {suffix: Data.from_columns(curve.copy(), ['time', 'Obs_A', second])
                   for suffix in by_suffix} for model, by_suffix in conf.exp_data.items()}
    return conf.obj.evaluate_multiple(sim, conf.exp_data, [])


def test_a_line_for_an_observable_of_the_model_named_like_a_noise_column_is_applied(job):
    """The model outputs both Obs_A and Obs_A_SD, both are measured, and no noise model reads
    Obs_A_SD. The fit scores it with the noise its own line gives."""
    conf = job(E2 + ['noise_model Obs_A_SD = normal, sigma = fix_at 3', 'experiment: d, data: d.exp'],
               second='Obs_A_SD', d__exp=_table(['time', 'Obs_A', 'Obs_A_SD'], TIMES, OBS_A, SECOND))
    by_hand = np.sum((PRED - OBS_A) ** 2) / 2 + np.sum((PRED - SECOND) ** 2) / (2 * 3. ** 2)
    assert _score(conf, 'Obs_A_SD') == pytest.approx(by_hand, rel=1e-12)


def test_an_imported_problem_with_an_observable_named_like_a_noise_column_loads(job, tmp_path,
                                                                                monkeypatch):
    """The PEtab import writes a noise_model line for every observable, so the job it writes for
    a problem that measures Obs_A and Obs_A_SD must be one that the fit accepts."""
    pytest.importorskip('petab')
    job(E2 + ['noise_model Obs_B = normal, sigma = fix_at 3', 'experiment: d, data: d.exp'],
        d__exp=_table(['time', 'Obs_A', 'Obs_B'], TIMES, OBS_A, SECOND))
    export_job(tmp_path / 'fit.conf', tmp_path / 'petab')
    for path in (tmp_path / 'petab').iterdir():
        path.write_text(path.read_text().replace('Obs_B', 'Obs_A_SD'))
    import_job(tmp_path / 'petab' / 'problem.yaml', tmp_path / 'imported')
    monkeypatch.chdir(tmp_path / 'imported')
    conf = parse.load_config('imported.conf')
    by_hand = np.sum((PRED - OBS_A) ** 2) / 2 + np.sum((PRED - SECOND) ** 2) / (2 * 3. ** 2)
    assert _score(conf, 'Obs_A_SD') == pytest.approx(by_hand, rel=1e-12)


def test_a_column_measured_in_one_replicate_only_still_needs_its_per_row_values(job, tmp_path):
    """Obs_B is blank in the first file and has a single point in the second. That point is
    scored, so the experiment is not one that needs no values for Obs_B."""
    pytest.importorskip('petab')
    header = ['time', 'Obs_A', 'Obs_B']
    lines = E2 + ['noise_model Obs_B = normal, sigma = formula noiseParameter1_Obs_B']
    files = {'blank__exp': _table(header, TIMES, OBS_A, BLANK),
             'one__exp': _table(header, TIMES, OBS_A, [np.nan, 50., np.nan, np.nan]),
             'mp__tsv': _sidecar(('Obs_B', 'noiseParameter1_Obs_B', SIGMAS))}
    conf = job(lines + ['experiment: d, data: blank.exp, one.exp, measurement_params: mp.tsv'], **files)
    assert _score(conf) == pytest.approx(
        2 * np.sum((PRED - OBS_A) ** 2) / 2 + (PRED[1] - 50.) ** 2 / (2 * 2. ** 2) + np.log(2.),
        rel=1e-12)
    without = lines + ['experiment: d, data: blank.exp, one.exp']
    with pytest.raises(printing.PybnfError, match='noiseParameter1_Obs_B for column Obs_B'):
        job(without, **files)
    with pytest.raises(printing.PybnfError, match='noiseParameter1_Obs_B for column Obs_B'):
        export_job(tmp_path / 'fit.conf', tmp_path / 'petab')


def test_a_shared_file_whose_column_has_no_formula_gets_no_advice_to_rename_it(job):
    """e2 measures and scores Obs_B, but no formula reads its values in the file. The name is
    right, so the message must not take it for a misspelled Obs_A."""
    with pytest.raises(printing.PybnfError) as info:
        job(E2 + ['noise_model Obs_A = normal, sigma = formula noiseParameter1_Obs_A',
                  'experiment: e1, data: a.exp, measurement_params: mp.tsv',
                  'experiment: e2, data: b.exp, measurement_params: mp.tsv'],
            a__exp=_table(['time', 'Obs_A'], TIMES, OBS_A),
            b__exp=_table(['time', 'Obs_B'], TIMES, SECOND),
            mp__tsv=_sidecar(('Obs_A', 'noiseParameter1_Obs_A', SIGMAS),
                             ('Obs_B', 'noiseParameter1_Obs_B', SIGMAS)))
    assert 'noiseParameter1_Obs_B for column Obs_B' in info.value.message
    assert 'did you mean Obs_A' not in info.value.message
