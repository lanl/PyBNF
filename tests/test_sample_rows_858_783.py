"""samples.txt rows name the chain and iteration that record them (#858), and the pt barrier
has no dead retry or abort paths left (#783).

A row's Name used to be the name of the proposal that created its state. Under pt a replica
exchange moves states between replicas, so a max-beta replica recorded draws under the hot
replica's ``run<N>``, and the bridge to ArviZ, which reads the chain from that label, split the
one posterior chain into several and cut them all to the shortest. A state held through
rejections, or exchanged in, also carried the iteration it was proposed at, not the one that
recorded it.

The oracles do not go through the naming code: the recording iterations and the sampled
replica are worked out by hand from the run's settings, the posterior is the standard normal
the objective defines, and the InferenceData's draws are compared with samples.txt read back by
numpy.
"""
import importlib.util
import json
import pickle
import re

import numpy as np
import pytest

from . import lwf_harness as L
from .context import config, parse
from pybnf import algorithms, inference_data, pset

_CAN_WRITE = all(importlib.util.find_spec(m) is not None for m in ('arviz', 'h5netcdf', 'h5py'))
_needs_writer = pytest.mark.skipif(
    not _CAN_WRITE, reason='needs the optional arviz extra (pip install pybnf[arviz])')

_PT = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1', 'job_type = pt',
       'uniform_var = g1 -6 6', 'uniform_var = g2 -6 6', 'population_size = 4',
       'beta = 0.1 0.3 0.6 1.0', 'exchange_every = 5', 'max_iterations = 400',
       'burn_in = 40', 'sample_every = 1', 'step_size = 0.8', 'output_inference_data = 1',
       'parallel_count = 1', 'random_seed = 11', 'output_dir = out', 'verbosity = 0']


def _rows(path):
    with open(path) as f:
        return [line.rstrip('\n').split('\t') for line in f
                if line.strip() and not line.startswith('#')]


@_needs_writer
def test_a_pt_run_is_one_chain_of_every_draw_in_recording_order(tmp_path, monkeypatch):
    """The reproduction of #858. One replica per beta, so only replica 3 (beta = 1) records
    draws, one per iteration after burn_in. Every row is named for replica 3 and the iteration
    recording it, and inference_data.nc is that one chain with all 360 draws, equal to
    samples.txt. Before the fix, rows of states exchanged into replica 3 carried the label of
    the hot replica that proposed them, and the file held four short chains."""
    import arviz as az
    conf = tmp_path / 'pt.conf'
    conf.write_text('\n'.join(_PT) + '\n')
    assert L.run_main(monkeypatch, tmp_path, conf, overwrite=True) == 0
    with open(tmp_path / 'out' / 'alg_finished.bp', 'rb') as f:
        alg, _ = pickle.load(f)
    assert alg.exchange_accepted > 0          # the case under test happened
    results = tmp_path / 'out' / 'Results'
    rows = _rows(results / 'samples.txt')
    assert [r[0] for r in rows] == ['iter%drun3' % n for n in range(41, 401)]
    drawn = np.array([[float(v) for v in r[2:]] for r in rows])

    idata = az.from_netcdf(results / 'inference_data.nc')
    assert dict(idata.posterior.sizes) == {'chain': 1, 'draw': 360}
    np.testing.assert_array_equal(idata.posterior['g1'].values[0], drawn[:, 0])
    np.testing.assert_array_equal(idata.posterior['g2'].values[0], drawn[:, 1])
    # The posterior the objective defines is N(0, 1) in each coordinate (the box at +-6 cuts
    # off nothing that matters). A loose check: 360 correlated draws, some 60 effective.
    assert np.all(np.abs(drawn.mean(axis=0)) < 0.5)
    assert np.all(np.abs(drawn.std(axis=0, ddof=1) - 1.0) < 0.35)


def _algorithm(tmp_path, monkeypatch, job_type, replace=()):
    """The algorithm of ``_PT``'s settings under ``job_type``, with each of ``replace``'s lines
    in place of the line setting the same key."""
    keys = {line.split('=')[0].strip() for line in replace}
    lines = [line for line in _PT
             if not line.startswith(('job_type', 'beta ', 'exchange_every', 'output_inference_data'))
             and line.split('=')[0].strip() not in keys] + list(replace)
    lines.append('job_type = %s' % job_type)
    if job_type == 'pt':
        lines += ['beta = 0.1 0.3 0.6 1.0', 'exchange_every = 5']
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'out' / 'Results' / 'Histograms').mkdir(parents=True)
    cfg = config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))
    alg = {'mh': algorithms.BasicBayesMCMCAlgorithm, 'pt': algorithms.BasicBayesMCMCAlgorithm,
           'dream': algorithms.DreamAlgorithm}[job_type](cfg)
    alg.start_run()
    return alg


@pytest.mark.parametrize('job_type', ['mh', 'pt', 'dream'])
def test_a_row_is_named_by_the_chain_recording_it_not_the_one_that_proposed_it(
        tmp_path, monkeypatch, job_type):
    """Chain 3 takes chain 0's point -- as a pt exchange or a dream outlier reset gives it -- and
    records it on its iteration 9. The row is ``iter9run3``, not the ``iter4run0`` the point
    was proposed under."""
    alg = _algorithm(tmp_path, monkeypatch, job_type)
    for i in range(alg.num_parallel):
        alg.current_pset[i] = pset.PSet([v.set_value(0.25 * (i + 1)) for v in alg.variables])
        alg.current_pset[i].name = 'iter4run%d' % i
        alg.ln_current_P[i] = -float(i)
    alg._copy_current_point(0, 3)
    alg.iteration[3] = 9
    alg.sample_pset(alg.current_pset[3], alg.ln_current_P[3], 3)
    name, ln_p, *values = _rows(alg.samples_file)[-1]
    assert name == 'iter9run3'
    assert float(ln_p) == 0.0 and [float(v) for v in values] == [0.25, 0.25]


def test_a_samples_file_naming_a_chain_that_records_nothing_is_refused(tmp_path):
    """A pt samples.txt written before #858 labels some of replica 3's draws with the replicas
    that proposed them. diagnostics_meta.json says only replica 3 records draws, so the bridge
    refuses the file, naming the stray chains, rather than build four short chains from one.
    Without the sidecar there is nothing to check against, and the file reads as labelled."""
    results = tmp_path / 'Results'
    results.mkdir()
    lines = ['# Name\tLn_probability\tg1\n']
    for n in range(1, 7):
        lines.append('iter%drun%d\t-1.0\t%g\n' % (n, 0 if n == 3 else 3, 0.1 * n))
    (results / 'samples.txt').write_text(''.join(lines))
    variables = [pset.FreeParameter('g1', 'uniform_var', -6.0, 6.0)]
    built = inference_data.from_pybnf(results, variables=variables)
    assert dict(built.posterior.sizes) == {'chain': 2, 'draw': 1}   # what main built
    (results / 'diagnostics_meta.json').write_text(json.dumps({
        'schema': 'pybnf-diagnostics-meta/1', 'chains_compared': 1, 'chain_replicas': [3],
        'chain_betas': [1.0], 'num_parallel': 4}))
    with pytest.raises(ValueError) as info:
        inference_data.from_pybnf(results, variables=variables)
    message = str(info.value)
    assert 'has draws labelled with chain 0, but the run recorded draws only from chain 3' \
        in message
    assert '#858' in message


def test_an_exchange_proposes_a_move_inside_the_box_for_every_chain(tmp_path, monkeypatch):
    """#783: a proposal cannot fail, because a step out of the box is folded back in, so the
    exchange barrier always resumes every chain. A box 0.001 wide against a step of 50 puts
    every raw step about four orders of magnitude out of the box; each chain still gets a
    proposal, inside the box, named for its own barrier iteration."""
    alg = _algorithm(tmp_path, monkeypatch, 'pt', ['uniform_var = g1 0 0.001',
                                                   'uniform_var = g2 0 0.001', 'step_size = 50'])
    assert alg.step_size == 50.0
    for i in range(alg.num_parallel):
        alg.current_pset[i] = pset.PSet([v.set_value(0.0005) for v in alg.variables])
        alg.ln_current_P[i] = -1.0
    alg.iteration = [5] * alg.num_parallel
    for _ in range(50):
        proposed = alg.replica_exchange()
        assert [p.name for p in proposed] == ['iter5run%d' % j for j in range(alg.num_parallel)]
        for p in proposed:
            assert all(0.0 <= x.value <= 0.001 for x in p)
    assert alg.iteration == [5] * alg.num_parallel     # resuming opens no iteration (#710)
