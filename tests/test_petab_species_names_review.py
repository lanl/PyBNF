"""Review tests for the species names in the PEtab mapping table (not written by the author).

The author's tests check the exported name against the network file. These check what the
name is for: that a fit of the re-imported job still sets the same species, and keeps it
fixed, on both BNGL backends. The oracle is an analytic solution, not either simulator.

The model: a fixed species ``$I(b,a)`` (components typed out of BioNetGen's order) that the
rule ``A(s~u) + I(a,b) -> A(s~p)`` consumes. A condition sets its amount to 2 after an
equilibration at 0. Because the species is fixed, its amount stays 2, so

    A_u(t) = A0 * exp(-k * 2 * t).

If the exported name did not reach the species, A_u would stay at A0. If the name reached
the species but the ``$`` (written into the mapping table, and so into the imported
condition) made a backend treat it as a different, unfixed species, I would be used up and
A_u would level off near A0 - 2.
"""

import math
import os
import re
import subprocess
import sys
import types
from pathlib import Path

import pytest

from pybnf.parse import ploop
from pybnf.petab import _bng_species
from pybnf.petab.export import export_job
from pybnf.petab.import_ import import_job

pytestmark = pytest.mark.bionetgen

K, A0, DOSE = 0.3, 100.0, 2.0
TIMES = (0.0, 0.5, 1.0, 2.0, 4.0)

MODEL = """begin model
begin parameters
  k   0.3
  A0  100
end parameters
begin molecule types
  A(s~u~p)
  I(a,b)
end molecule types
begin seed species
  A(s~u)   A0
  $I(b,a)  0
end seed species
begin observables
  Molecules A_u A(s~u)
end observables
begin reaction rules
  A(s~u) + I(a,b) -> A(s~p)  k
end reaction rules
end model
"""

JOB = """edition = 2
job_type = de
objective = sos
model: m.bngl
condition: rest, perturbations: A0 = 100
condition: dose, perturbations: "I(b,a)" = 2
experiment: e1, preequilibrate: rest, condition: dose, data: e.exp
uniform_var = k 0.01 10
"""


def _analytic(t):
    return A0 * math.exp(-K * DOSE * t)


def _bng2():
    path = Path(os.environ.get('BNGPATH', '')) / 'BNG2.pl'
    if not os.environ.get('BNGPATH') or not path.is_file():
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    return str(path)


def _tsv_rows(path):
    import csv
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


@pytest.fixture(scope='module')
def round_trip(tmp_path_factory):
    """Export the job, then import the exported problem. Returns (exported dir, imported dir)."""
    _bng2()
    src = tmp_path_factory.mktemp('species_review')
    (src / 'm.bngl').write_text(MODEL)
    (src / 'e.exp').write_text('# time A_u\n' + ''.join(f'{t}\t{_analytic(t)!r}\n' for t in TIMES))
    (src / 'job.conf').write_text(JOB)
    exported = src / 'petab'
    export_job(src / 'job.conf', exported)
    imported = Path(import_job(exported / 'problem.yaml', src / 'imported'))
    return exported, imported


def test_the_fixed_species_is_exported_under_the_network_files_name(round_trip, tmp_path):
    exported, _imported = round_trip
    rows = [(r['petabEntityId'], r['modelEntityId']) for r in _tsv_rows(exported / 'mapping.tsv')]
    assert rows == [('species_I_a_b', '$I(a,b)')]
    # The network file BNG2.pl generates for the exported model, read directly.
    (tmp_path / 'net.bngl').write_text(
        (exported / 'm.bngl').read_text() + '\ngenerate_network({overwrite=>1})\n')
    subprocess.run([_bng2(), 'net.bngl'], cwd=tmp_path, check=True, capture_output=True)
    net = (tmp_path / 'net.net').read_text()
    species = net.split('begin species')[1].split('end species')[0]
    assert [line.split()[1] for line in species.strip().splitlines()] == ['A(s~u)', '$I(a,b)', 'A(s~p)']


def _simulated_A_u(imported, backend, monkeypatch):
    """Simulate the imported job at k = K on ``backend`` and return {time: A_u}."""
    from pybnf import algorithms, config as config_mod
    from pybnf.pset import PSet
    conf_text = (imported / 'imported.conf').read_text()
    assert '"$I(a,b)" = 2' in conf_text       # the network name, $ included, is what a fit is given
    job = imported / f'{backend}.conf'
    job.write_text(conf_text + f'\nbngl_backend = {backend}\n')
    monkeypatch.chdir(imported)
    conf = config_mod.Configuration(ploop(job.read_text().splitlines(keepends=True)))
    os.makedirs(conf.config['output_dir'], exist_ok=True)
    alg = algorithms.DifferentialEvolution(conf)
    monkeypatch.chdir(imported)
    pset = PSet([v.set_value(K) for v in alg.variables])
    (model,) = alg.model_list
    folder = imported / f'sim_{backend}'
    folder.mkdir(exist_ok=True)
    sims = model.copy_with_param_set(pset).execute(str(folder), 'x', 120)
    monkeypatch.chdir(imported)
    data = sims['e1']     # bngsim also returns the equilibration phase, under its own suffix
    t_col, a_col = data.cols['time'], data.cols['A_u']
    return {float(row[t_col]): float(row[a_col]) for row in data.data}


@pytest.mark.parametrize('backend', ['bionetgen', 'bngsim'])
def test_a_fit_of_the_imported_job_sets_the_fixed_species_and_keeps_it_fixed(
        round_trip, backend, monkeypatch):
    if backend == 'bngsim':
        pytest.importorskip('bngsim')
    _exported, imported = round_trip
    simulated = _simulated_A_u(imported, backend, monkeypatch)
    for t in TIMES:
        # Not set: 100 at every time. Set but not fixed: about 98 from t = 2 on.
        assert simulated[t] == pytest.approx(_analytic(t), rel=1e-4), (backend, t, simulated)


def test_exporting_the_imported_job_gives_the_same_mapping_and_conditions(round_trip, tmp_path):
    exported, imported = round_trip
    again = tmp_path / 'again'
    export_job(imported / 'imported.conf', again)
    for table in ('mapping.tsv', 'conditions.tsv', 'experiments.tsv'):
        assert (again / table).read_text() == (exported / table).read_text(), table


def test_on_windows_the_lookup_runs_bng2pl_through_perl(monkeypatch):
    # Windows cannot execute BNG2.pl by its #! line, so pset.py, config.py and
    # algorithms/base.py all prefix the command with 'perl' when os.name == 'nt'. The lookup is
    # a fifth place that runs BNG2.pl. Only the module's view of os.name is changed here, and
    # the command is recorded, then run as given (perl is on PATH wherever BNG2.pl runs).
    bng2 = _bng2()
    monkeypatch.setattr(_bng_species, 'os', types.SimpleNamespace(
        name='nt', path=os.path, environ=os.environ))
    commands = []
    real_run = subprocess.run

    def recording_run(cmd, *args, **kwargs):
        commands.append(list(cmd))
        return real_run(cmd, *args, **kwargs)

    monkeypatch.setattr(_bng_species.subprocess, 'run', recording_run)
    names = _bng_species.network_species_names(MODEL, ['I(b,a)'], bng2, 'm.bngl')
    assert names == {'I(b,a)': '$I(a,b)'}
    assert commands and all(cmd[0] == 'perl' for cmd in commands), commands


@pytest.mark.bngsim
def test_a_gradient_fit_of_the_imported_job_sets_the_fixed_species(round_trip, tmp_path):
    # Review finding, fixed: the imported condition names the species "$I(a,b)", as the network
    # file does, and bngsim lists it as "I(a,b)". The gradient path looked the $ name up in
    # that list and refused the job. The data are the analytic curve at k = K, so the fit must
    # find k = K with an objective of zero; a species left unset would leave A_u at A0.
    _exported, imported = round_trip
    for path in imported.iterdir():
        if path.is_file():
            (tmp_path / path.name).write_text(path.read_text())
    recipe = re.sub(r'(?m)^(job_type|population_size|max_iterations|verbosity|output_dir|'
                    r'bngl_backend)\b.*\n', '', (imported / 'imported.conf').read_text())
    (tmp_path / 'fit.conf').write_text(
        recipe + '\njob_type = trf\nbngl_backend = bngsim\npopulation_size = 2\n'
        'max_iterations = 20\nverbosity = 1\nrandom_seed = 3\noutput_dir = out\n')
    run = subprocess.run([sys.executable, '-m', 'pybnf', '-c', 'fit.conf', '-o'], cwd=tmp_path,
                         capture_output=True, text=True, timeout=600)
    assert run.returncode == 0, run.stdout[-3000:] + run.stderr[-3000:]
    best = (tmp_path / 'out' / 'Results' / 'sorted_params_final.txt').read_text().splitlines()
    header, first = best[0].lstrip('#').split(), best[1].split()
    row = dict(zip(header, first))
    assert float(row['k']) == pytest.approx(K, rel=1e-4)
    assert float(row['Obj']) == pytest.approx(0.0, abs=1e-6)
