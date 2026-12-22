"""Independent review of #1130 (output_inference_data refusals and the run-end write).

Written by a reviewer that did not write the change (AGENTS.md). Every run here goes through
pybnf.main, as ``pybnf -c x.conf`` does. The oracles do not go through the code under test:
the draws a written file must hold are read back from disk with numpy, and what a run that
ends with no draw must say is the #921 error that the same run gives without the key.

The last two tests reproduced findings of this review: the write used to be made at the end
of run(), where it pre-empted the no-draw error and, on failure, skipped the refine without a
record and left the _end copies of an unfinished run.
"""
import importlib.util
import json
import re

import numpy as np
import pytest

from pybnf import inference_data
from pybnf import pybnf as pybnf_main

from . import lwf_harness as L
from .test_sampler_load_refusals_review5 import CountdownBudget

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0.5 1, variance = 1 1',
         'uniform_var = g1 -10 10', 'loguniform_var = g2 0.01 100',
         'random_seed = 3', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']
_WINDOW = ['max_iterations = 30', 'burn_in = 10', 'sample_every = 2']
_EXTRA = {'mh': ['population_size = 3', 'step_size = 0.5'],
          'pt': ['population_size = 4', 'beta_range = 0.25 1', 'exchange_every = 3'],
          'dream': ['population_size = 4'], 'p_dream': ['population_size = 4'],
          'am': ['population_size = 3', 'adaptive = 6']}
_CAN_WRITE = all(importlib.util.find_spec(m) is not None for m in ('arviz', 'h5netcdf', 'h5py'))


def _run(monkeypatch, tmp_path, lines):
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    return L.run_main(monkeypatch, tmp_path, tmp_path / 'x.conf', overwrite=True)


def _phases(tmp_path):
    record = tmp_path / 'out' / 'Results' / 'method_chain.json'
    if not record.exists():
        return None
    return [p['phase'] for p in json.loads(record.read_text())['phases']]


def _draws_on_disk(results):
    """Each chain's draws of g1 and g2, read with numpy from the files the sampler wrote."""
    runs = results / 'A_MCMC' / 'Runs'
    if runs.is_dir():
        chains = []
        for path in sorted(runs.glob('params_*.txt'), key=lambda p: int(p.stem.split('_')[1])):
            names = open(path).readline().lstrip('#').split()
            rows = np.loadtxt(path, skiprows=1, ndmin=2)
            chains.append({n: rows[:, names.index(n)] for n in ('g1', 'g2')})
        return chains
    header = open(results / 'samples.txt').readline().lstrip('#').strip().split('\t')
    by_chain = {}
    for line in open(results / 'samples.txt'):
        if line.startswith('#') or not line.strip():
            continue
        fields = line.rstrip('\n').split('\t')
        chain = int(re.search(r'run(\d+)', fields[0]).group(1))
        by_chain.setdefault(chain, []).append([float(fields[header.index(n)]) for n in ('g1', 'g2')])
    assert len({len(v) for v in by_chain.values()}) == 1      # a fresh run's chains are even
    return [{'g1': np.array(v)[:, 0], 'g2': np.array(v)[:, 1]}
            for _, v in sorted(by_chain.items())]


@pytest.mark.skipif(not _CAN_WRITE, reason='needs the optional arviz extra')
@pytest.mark.parametrize('job_type', sorted(_EXTRA))
def test_every_sampler_writes_the_draws_it_left_on_disk(tmp_path, monkeypatch, capsys, job_type):
    import arviz as az
    code = _run(monkeypatch, tmp_path, _HEAD + ['job_type = %s' % job_type] + _WINDOW
                + _EXTRA[job_type] + ['output_inference_data = 1'])
    assert code == 0, capsys.readouterr().out
    results = tmp_path / 'out' / 'Results'
    idata = az.from_netcdf(str(results / 'inference_data.nc'))
    chains = _draws_on_disk(results)
    assert idata.posterior['g1'].shape == (len(chains), len(chains[0]['g1']))
    for c, draws in enumerate(chains):
        np.testing.assert_array_equal(idata.posterior['g1'].values[c], draws['g1'])
        np.testing.assert_allclose(idata.posterior['log10_g2'].values[c], np.log10(draws['g2']),
                                   rtol=1e-15)
    # The write comes after the teardown and still finds everything it reads.
    assert not (tmp_path / 'out' / 'Simulations').exists()


@pytest.mark.parametrize('job_type', ['dream', 'am'])
def test_a_run_with_no_draw_ends_with_the_no_draw_error_not_a_write_error(
        tmp_path, monkeypatch, capsys, job_type):
    """A wall-time budget spent after 30 checks (at least 3 chains, so within 10 iterations)
    stops the run before iteration 20, the first that could record a draw. (min_objective did
    this until #1072 refused it for a sampler.) Without the key this run ends with the #921 error
    and records its fit phase; with it, it must end the same way. The test write is stubbed, so
    the result does not depend on whether arviz is installed."""
    monkeypatch.setattr(inference_data, 'check_can_write', lambda: None)
    monkeypatch.setattr(pybnf_main.FitBudget, 'from_config',
                        classmethod(lambda cls, conf, started_at=None, **kw: CountdownBudget(30)))
    lines = (_HEAD + ['job_type = %s' % job_type, 'max_iterations = 40', 'burn_in = 20',
                      'sample_every = 1'] + _EXTRA[job_type][:1]
             + (['adaptive = 6'] if job_type == 'am' else []))
    assert _run(monkeypatch, tmp_path / '.', lines + ['output_inference_data = 0']) == 1
    without = capsys.readouterr().out
    assert 'before any iteration recorded a draw' in without      # the control
    assert _run(monkeypatch, tmp_path, lines + ['output_inference_data = 1']) == 1
    said = capsys.readouterr().out
    assert 'before any iteration recorded a draw' in said, said
    assert 'including its samples, are written' not in said
    assert _phases(tmp_path) == ['fit']
    assert not list((tmp_path / 'out' / 'Results').glob('*_end*'))


def test_a_failed_write_ends_the_run_and_records_the_refine_it_stopped(
        tmp_path, monkeypatch, capsys):
    """The file is written once the sampling ends, before the refine. A failure there ends the
    run with exit code 1 and the cause on the console, records the refine as not run and why,
    and leaves none of the _end copies that cleanup() makes for an unfinished run."""
    monkeypatch.setattr(inference_data, 'check_can_write', lambda: None)

    def full_disk(*args, **kwargs):
        raise OSError(28, 'No space left on device')
    monkeypatch.setattr(inference_data, 'from_pybnf', full_disk)
    code = _run(monkeypatch, tmp_path, _HEAD + ['job_type = dream', 'population_size = 4'] + _WINDOW
                + ['output_inference_data = 1', 'refine = 1', 'simplex_max_iterations = 5',
                   'simplex_step = 2'])
    said = capsys.readouterr().out
    assert code == 1 and 'No space left on device' in said
    assert 'a refine or bootstrap the run asked for has not run' in said
    results = tmp_path / 'out' / 'Results'
    record = json.loads((results / 'method_chain.json').read_text())['phases']
    assert [(p['phase'], p['status']) for p in record] == [('fit', 'completed'),
                                                          ('refine', 'skipped')]
    assert record[1]['reason'] == 'writing Results/inference_data.nc failed'
    assert not (results / 'sorted_params_refine_final.txt').exists()
    assert not list(results.glob('*_end*'))
    assert not list(results.glob('inference_data*'))
    # The sampler's own results are there, as the message says.
    assert (results / 'samples.txt').exists()
