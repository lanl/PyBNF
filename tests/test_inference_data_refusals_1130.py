"""output_inference_data = 1 never lets a run end without the file it asked for (#1130).

Before #1130 a run that set the key but could not write ``Results/inference_data.nc`` went
ahead and ended without it: a missing arviz was one line of output, any other failure to write
it went only to the log, and a job type that is not a sampler ignored the key without a word.
Now a run refuses the key when it starts if its job type does not write the file or a test
write fails, and a write that still fails at the end of a run ends it with an error.

The oracles are independent of the new check: which job types write the file is read from the
class the run-end writer accepts (``BayesianAlgorithm``), and a written file is compared with
``samples.txt`` read back by numpy.
"""
import importlib.util
import os
import pickle
from types import SimpleNamespace

import numpy as np
import pytest

from . import integration_harness as H
from .context import config, parse, printing
from pybnf import inference_data
from pybnf.algorithms.samplers.base import BayesianAlgorithm
from pybnf.registry import FIT_TYPE_REGISTRY

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'population_size = 4', 'random_seed = 1', 'verbosity = 0', 'output_dir = out']
_WINDOW = ['max_iterations = 40', 'burn_in = 20', 'adaptive = 5', 'sample_every = 1']

_CAN_WRITE = all(importlib.util.find_spec(m) is not None for m in ('arviz', 'h5netcdf', 'h5py'))
_needs_writer = pytest.mark.skipif(
    not _CAN_WRITE, reason='needs the optional arviz extra (pip install pybnf[arviz])')


def _configuration(tmp_path, monkeypatch, lines):
    monkeypatch.chdir(tmp_path)
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


class _Stub:
    """Just what check_inference_data_output reads."""

    def __init__(self, fit_type, flag=1):
        self.config = {'fit_type': fit_type, 'output_inference_data': flag}


def _check(fit_type, flag=1, resumed=False):
    config.Configuration.check_inference_data_output(_Stub(fit_type, flag), resumed=resumed)


def _write_fails(monkeypatch, error):
    def fail():
        raise error
    monkeypatch.setattr(inference_data, 'check_can_write', fail)


# ---------------------------------------------------------------------------------------------
# When a run starts
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize('fit_type', sorted(FIT_TYPE_REGISTRY))
def test_a_job_type_is_refused_exactly_when_the_run_end_would_not_write_the_file(
        fit_type, monkeypatch):
    monkeypatch.setattr(inference_data, 'check_can_write', lambda: None)
    writes = issubclass(FIT_TYPE_REGISTRY[fit_type].cls, BayesianAlgorithm)
    if writes:
        _check(fit_type)
        return
    with pytest.raises(printing.PybnfError) as info:
        _check(fit_type)
    assert f'job_type = {fit_type}' in info.value.message
    assert 'Only the samplers' in info.value.message
    for sampler in ('am', 'dream', 'hmc', 'mh', 'p_dream', 'pt'):
        assert sampler in info.value.message


def test_the_samplers_that_write_the_file_are_the_documented_six():
    # The job types the docs list (config_keys.rst names am, dream, p_dream, pt and mh; hmc
    # calls the writer from its own run), read independently of the registry's family field.
    writers = {t for t, e in FIT_TYPE_REGISTRY.items() if issubclass(e.cls, BayesianAlgorithm)}
    assert writers == {'am', 'dream', 'hmc', 'mh', 'p_dream', 'pt'}


@pytest.mark.parametrize('error, named', [
    (ImportError("The ArviZ InferenceData bridge needs the optional 'arviz' extra. "
                 "Install it with:  pip install pybnf[arviz]"), 'arviz'),
    (ImportError("No module named 'h5py', backend not available."), 'h5py'),
    (ValueError("cannot write NetCDF files with format='NETCDF4' because none of the suitable "
                "backend libraries (netCDF4, h5netcdf) are installed"), 'h5netcdf'),
])
def test_a_sampler_is_refused_when_the_test_write_fails_and_the_cause_is_named(
        error, named, monkeypatch):
    _write_fails(monkeypatch, error)
    with pytest.raises(printing.PybnfError) as info:
        _check('dream')
    message = info.value.message
    assert type(error).__name__ in message and named in message
    assert 'This config file sets' in message
    assert 'pip install pybnf[arviz]' in message
    assert 'remove output_inference_data' in message


def test_a_resumed_run_is_checked_for_the_write_but_not_for_its_job_type(monkeypatch):
    _write_fails(monkeypatch, ImportError('no arviz'))
    # A non-sampler run resumed with -r was valid when it started; it is not refused.
    _check('de', resumed=True)
    with pytest.raises(printing.PybnfError) as info:
        _check('am', resumed=True)
    assert 'The run being resumed was started with' in info.value.message
    assert 'remove output_inference_data' not in info.value.message


@pytest.mark.parametrize('fit_type', ['am', 'de'])
def test_a_run_that_does_not_ask_for_the_file_is_not_checked(fit_type, monkeypatch):
    _write_fails(monkeypatch, AssertionError('the test write must not be attempted'))
    _check(fit_type, flag=0)
    _check(fit_type, flag=0, resumed=True)


def test_the_check_agrees_with_what_this_environment_can_write():
    # No stand-in: the real test write, on whatever is installed. Where arviz is missing the
    # run must be refused; where the whole extra is present it must not be.
    if importlib.util.find_spec('arviz') is None:
        with pytest.raises(printing.PybnfError) as info:
            _check('am')
        assert 'pip install pybnf[arviz]' in info.value.message
    elif _CAN_WRITE:
        _check('am')
    else:
        pytest.skip('arviz is installed without the rest of its extra')


def test_check_fresh_run_makes_the_check(tmp_path, monkeypatch):
    with pytest.raises(printing.PybnfError) as info:
        _configuration(tmp_path, monkeypatch, _HEAD + [
            'job_type = de', 'max_iterations = 5', 'output_inference_data = 1']).check_fresh_run()
    assert 'job_type = de would ignore the setting' in info.value.message
    _write_fails(monkeypatch, ImportError('no arviz'))
    with pytest.raises(printing.PybnfError) as info:
        _configuration(tmp_path, monkeypatch, _HEAD + ['job_type = dream'] + _WINDOW + [
            'output_inference_data = 1']).check_fresh_run()
    assert 'a test write of that file failed: ImportError: no arviz' in info.value.message
    # Without the key a sampler starts as before.
    _configuration(tmp_path, monkeypatch, _HEAD + ['job_type = dream'] + _WINDOW
                   ).check_fresh_run()


# ---------------------------------------------------------------------------------------------
# At the end of a run
# ---------------------------------------------------------------------------------------------

def _am(tmp_path, monkeypatch, **overrides):
    H.install(monkeypatch)
    tgt, exp = H.write_target(tmp_path, H.gaussian_spec([0.3, -0.7], [1.0, 1.0]))
    kw = dict(burn_in=40, sample_every=2, rhat_threshold=0, output_hist_every=10 ** 9,
              hist_bins=10, population_size=3, max_iterations=80, adaptive=20, num_bins=10,
              credible_intervals=[68, 95], step_size=0.6, output_inference_data=1)
    kw.update(overrides)
    conf = H.make_config(tmp_path, 'am', tgt, exp, 2, **kw)
    from pybnf.algorithms.samplers.adaptive_mcmc import Adaptive_MCMC
    return Adaptive_MCMC(conf)


def test_a_failed_write_at_the_end_of_a_run_ends_it_after_everything_else_is_written(
        tmp_path, monkeypatch):
    def broken(*args, **kwargs):
        raise OSError(28, 'No space left on device')
    monkeypatch.setattr(inference_data, 'from_pybnf', broken)
    alg = _am(tmp_path, monkeypatch, backup_every=5)
    with pytest.raises(printing.PybnfError) as info:
        H.drive(alg)
    message = info.value.message
    assert 'No space left on device' in message and 'inference_data.nc' in message
    assert 'from_pybnf' in message
    out = tmp_path / 'out'
    # The rest of the run was written first, and the backup marked finished, so a later -r
    # does not take this finished run for an interrupted one.
    assert (out / 'alg_finished.bp').exists() and not (out / 'alg_backup.bp').exists()
    assert list((out / 'Results').glob('*credible*'))
    assert not (out / 'Results' / 'inference_data.nc').exists()


@_needs_writer
def test_a_run_that_can_write_the_file_writes_the_draws_it_recorded(tmp_path, monkeypatch):
    import arviz as az
    alg = _am(tmp_path, monkeypatch)
    alg.config.check_fresh_run()
    H.drive(alg)
    results = tmp_path / 'out' / 'Results'
    idata = az.from_netcdf(str(results / 'inference_data.nc'))
    # am records its draws per chain in A_MCMC/Runs/params_<chain>.txt; read them with numpy.
    files = sorted((results / 'A_MCMC' / 'Runs').glob('params_*.txt'),
                   key=lambda p: int(p.stem.split('_')[1]))
    assert files
    for chain, path in enumerate(files):
        with open(path) as f:
            names = f.readline().split()        # a header row of parameter names
        rows = np.loadtxt(path, ndmin=2, skiprows=1)
        for name in ('p1', 'p2'):
            column = rows[:, names.index(name)]
            np.testing.assert_array_equal(idata.posterior[name].values[chain], column)


def test_a_resumed_sampler_run_that_cannot_write_the_file_stops_before_it_continues(
        tmp_path, monkeypatch):
    from pybnf.pybnf import _load_resumed_algorithm
    alg = _am(tmp_path, monkeypatch, output_inference_data=0, backup_every=5)
    H.drive(alg)
    finished = tmp_path / 'out' / 'alg_finished.bp'
    # Give the pickled run the key, as a run started with it would have.
    with open(finished, 'rb') as f:
        backed_up, pending = pickle.load(f)
    backed_up.config.config['output_inference_data'] = 1
    with open(finished, 'wb') as f:
        pickle.dump((backed_up, pending), f)
    _write_fails(monkeypatch, ImportError('no arviz'))
    with pytest.raises(printing.PybnfError) as info:
        _load_resumed_algorithm(finished, SimpleNamespace(resume=20))
    assert 'The run being resumed was started with' in info.value.message
    assert os.path.exists(finished)
