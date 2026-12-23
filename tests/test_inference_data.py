"""Tests for the ArviZ InferenceData bridge (pybnf.inference_data, ADR-0055, #438).

The bridge is a pure format mapping from a finished MCMC run's saved samples onto
an arviz.InferenceData, so the oracles here are exact: the posterior values are the
samples.txt columns (log parameters mapped to sampling space), the chain/draw shape
is recovered from the `iter<draw>run<chain>` names, and sample_stats.lp is the
Ln_probability column. arviz is an optional extra, so the whole module skips when
it is absent.
"""

import json
import sys

import numpy as np
import pytest

az = pytest.importorskip('arviz')

from pybnf import inference_data
from pybnf.inference_data import from_pybnf
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter

pytestmark = pytest.mark.arviz


def _linear(*names):
    """Linear-scale free parameters named ``names``. A synthetic run here has no ``.conf`` to
    recover its scales from, and ``from_pybnf`` raises when it cannot recover them (#990), so a
    test that is not about scale recovery states them."""
    return [FreeParameter(n, 'uniform_var', -1e9, 1e9, value=0.0) for n in names]


def _write_samples(path, param_names, rows):
    """Write a synthetic samples.txt. `rows` is a list of (name, lp, values)."""
    with open(path, 'w') as f:
        f.write('# Name\tLn_probability\t' + '\t'.join(param_names) + '\n')
        for name, lp, vals in rows:
            f.write('%s\t%r\t%s\n' % (name, lp, '\t'.join(repr(v) for v in vals)))


@pytest.fixture
def two_chain_samples(tmp_path):
    """Two chains x two draws, params (a linear, k log-scaled), known values."""
    results = tmp_path / 'Results'
    results.mkdir()
    rows = [
        ('iter1000run0', -5.0, [3.0, 0.1]),
        ('iter1100run0', -4.5, [3.2, 0.12]),
        ('iter1000run1', -6.0, [2.8, 0.09]),
        ('iter1100run1', -5.5, [2.9, 0.11]),
    ]
    _write_samples(results / 'samples.txt', ['a', 'k'], rows)
    return results, rows


def test_basic_shape_and_lp(two_chain_samples, caplog):
    """Linear parameters keep their names and values; the chain/draw shape is recovered;
    lp is wired from the Ln_probability column."""
    results, rows = two_chain_samples
    idata = from_pybnf(results, variables=_linear('a', 'k'))

    assert set(idata.posterior.data_vars) == {'a', 'k'}  # linear -> bare names
    assert idata.posterior.sizes['chain'] == 2
    assert idata.posterior.sizes['draw'] == 2

    # Posterior values are the raw columns (linear parameters).
    np.testing.assert_allclose(idata.posterior['a'].values, [[3.0, 3.2], [2.8, 2.9]])
    np.testing.assert_allclose(idata.posterior['k'].values, [[0.1, 0.12], [0.09, 0.11]])
    # lp is the Ln_probability column, chain x draw.
    np.testing.assert_allclose(idata.sample_stats['lp'].values, [[-5.0, -4.5], [-6.0, -5.5]])


def test_sampling_space_with_variables(two_chain_samples):
    """A log parameter passed via `variables` is renamed `log10_<name>` and emitted
    in sampling space (log10 of the natural column); a linear one is untouched."""
    results, rows = two_chain_samples
    variables = [
        FreeParameter('a', 'uniform_var', 0, 10, value=3.0),
        FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=0.1),
    ]
    idata = from_pybnf(results, variables=variables)

    assert set(idata.posterior.data_vars) == {'a', 'log10_k'}
    np.testing.assert_allclose(idata.posterior['a'].values, [[3.0, 3.2], [2.8, 2.9]])
    np.testing.assert_allclose(idata.posterior['log10_k'].values,
                               np.log10([[0.1, 0.12], [0.09, 0.11]]))


def test_chain_count_from_run_indices(tmp_path):
    """The number of chains is the number of distinct run<c> indices."""
    results = tmp_path / 'Results'
    results.mkdir()
    rows = []
    for c in range(3):
        for d in range(4):
            rows.append(('iter%drun%d' % (1000 + 100 * d, c), -1.0 * c, [float(c) + d]))
    _write_samples(results / 'samples.txt', ['x'], rows)

    idata = from_pybnf(results, variables=_linear('x'))
    assert idata.posterior.sizes['chain'] == 3
    assert idata.posterior.sizes['draw'] == 4


def test_ragged_chains_truncated_to_min(tmp_path, caplog):
    """Unequal-length chains are truncated to the shortest for a rectangular array,
    keeping each chain's earliest draws (ordered by iteration)."""
    results = tmp_path / 'Results'
    results.mkdir()
    rows = [
        ('iter1000run0', -1.0, [1.0]),
        ('iter1100run0', -1.0, [2.0]),
        ('iter1200run0', -1.0, [3.0]),  # chain 0 has 3 draws
        ('iter1000run1', -1.0, [10.0]),
        ('iter1100run1', -1.0, [20.0]),  # chain 1 has 2 draws
    ]
    _write_samples(results / 'samples.txt', ['x'], rows)

    idata = from_pybnf(results, variables=_linear('x'))
    assert idata.posterior.sizes['draw'] == 2  # truncated to the shorter chain
    # Earliest two draws of chain 0 kept (iteration order), chain 1 intact.
    np.testing.assert_allclose(idata.posterior['x'].values, [[1.0, 2.0], [10.0, 20.0]])


def test_draws_ordered_by_iteration(tmp_path):
    """Rows are ordered into draws by their iteration number, not file order."""
    results = tmp_path / 'Results'
    results.mkdir()
    rows = [  # deliberately out of order in the file
        ('iter1200run0', -1.0, [3.0]),
        ('iter1000run0', -1.0, [1.0]),
        ('iter1100run0', -1.0, [2.0]),
    ]
    _write_samples(results / 'samples.txt', ['x'], rows)

    idata = from_pybnf(results, variables=_linear('x'))
    np.testing.assert_allclose(idata.posterior['x'].values, [[1.0, 2.0, 3.0]])


def test_source_path_variants(two_chain_samples, tmp_path):
    """source accepts a Results/ dir, the samples.txt file, and an output dir
    containing Results/."""
    results, _ = two_chain_samples
    from_pybnf(results, variables=_linear('a', 'k'))                       # Results/ dir
    from_pybnf(results / 'samples.txt', variables=_linear('a', 'k'))       # the file itself
    from_pybnf(tmp_path, variables=_linear('a', 'k'))                       # output dir -> Results/samples.txt


def test_diagnostics_copied_into_attrs(two_chain_samples):
    """PyBNF's own final R-hat/ESS (diagnostics.txt) ride along in attrs, so the
    object keeps the authoritative dense-chain numbers next to ArviZ's thinned ones."""
    results, _ = two_chain_samples
    with open(results / 'diagnostics.txt', 'w') as f:
        f.write('# iteration\ttotal_evaluations\trhat_a\tbulk_ess_a\ttail_ess_a\trhat_k\tbulk_ess_k\ttail_ess_k\n')
        f.write('1000\t40000\t1.01\t250.0\t300.0\t1.05\t120.0\t150.0\n')
        f.write('2000\t80000\t1.00\t500.0\t600.0\t1.02\t240.0\t280.0\n')

    idata = from_pybnf(results, variables=_linear('a', 'k'))
    attrs = idata.posterior.attrs
    assert attrs['inference_library'] == 'pybnf'
    assert attrs['pybnf_max_rhat'] == pytest.approx(1.02)       # max over params, last row
    assert attrs['pybnf_min_bulk_ess'] == pytest.approx(240.0)  # min over params, last row
    assert attrs['pybnf_min_tail_ess'] == pytest.approx(280.0)


def test_conf_autodiscovery_recovers_scale(two_chain_samples, monkeypatch):
    """The standalone path auto-discovers a .conf in Results/ and uses its variables
    to put log parameters in sampling space (here the load is stubbed; the wiring is
    what's under test)."""
    results, _ = two_chain_samples
    (results / 'run.conf').write_text('# placeholder conf\n')

    class _FakeConfig:
        variables = [
            FreeParameter('a', 'uniform_var', 0, 10, value=3.0),
            FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=0.1),
        ]

    monkeypatch.setattr('pybnf.parse.load_config', lambda path: _FakeConfig(), raising=True)
    idata = from_pybnf(results)
    assert set(idata.posterior.data_vars) == {'a', 'log10_k'}


@pytest.mark.parametrize('failure', [
    PybnfError('Model file sir1.bngl was not found.'),
    PermissionError(13, 'Permission denied'),
], ids=['model_moved', 'unreadable'])
def test_a_conf_that_does_not_load_raises_naming_the_cause(two_chain_samples, monkeypatch,
                                                           failure):
    """If the discovered conf cannot be loaded, the scales are unknown and the bridge raises,
    naming the conf and the cause and saying how to supply them. It used to fall back to
    natural space with a log warning, which gave a log parameter's draws in natural units
    under its bare name (#990)."""
    results, _ = two_chain_samples
    (results / 'run.conf').write_text('# unloadable conf\n')

    def _boom(path):
        raise failure

    monkeypatch.setattr('pybnf.parse.load_config', _boom, raising=True)
    with pytest.raises(PybnfError) as info:
        from_pybnf(results)
    assert info.value.log_message.startswith(
        'Could not load %s to recover the parameter scales: ' % (results / 'run.conf'))
    assert ('Model file sir1.bngl was not found.' if isinstance(failure, PybnfError)
            else 'Permission denied') in info.value.log_message
    assert 'Pass config= ' in info.value.message and 'or variables= ' in info.value.message
    assert info.value.__cause__ is failure


def test_a_configuration_object_supplies_the_scales(two_chain_samples):
    """``config=`` takes a loaded Configuration, as an in-process run hands it over, and its
    variables give the scales without a reload."""
    from pybnf.config import Configuration
    results, _ = two_chain_samples
    cfg = object.__new__(Configuration)
    cfg.variables = [FreeParameter('a', 'uniform_var', 0, 10, value=3.0),
                     FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=0.1)]
    idata = from_pybnf(results, config=cfg)
    assert set(idata.posterior.data_vars) == {'a', 'log10_k'}
    np.testing.assert_allclose(idata.posterior['log10_k'].values,
                               np.log10([[0.1, 0.12], [0.09, 0.11]]))


def test_no_conf_and_no_scales_raises(two_chain_samples):
    """Without a .conf in Results/ and with neither config nor variables, nothing says which
    parameters are log-scaled, so the bridge raises instead of guessing natural space."""
    results, _ = two_chain_samples
    with pytest.raises(PybnfError) as info:
        from_pybnf(results)
    assert info.value.log_message == ('No .conf in %s to recover the parameter scales from'
                                      % results)
    assert 'Pass config= ' in info.value.message


def test_a_sampled_parameter_the_config_does_not_declare_raises(two_chain_samples):
    """The draws of a parameter the configuration does not declare have no known scale; they
    used to be emitted in natural space with a log warning (#990)."""
    results, _ = two_chain_samples
    with pytest.raises(PybnfError) as info:
        from_pybnf(results, variables=_linear('a'))
    assert info.value.log_message == ('The configuration declares no free parameter k, which %s '
                                      'holds draws of' % (results / 'samples.txt'))


def test_empty_samples_raises(tmp_path):
    """A header-only samples.txt (a run that recorded no post-burn-in draws) raises
    a clear error rather than producing an empty object."""
    results = tmp_path / 'Results'
    results.mkdir()
    _write_samples(results / 'samples.txt', ['x'], [])
    with pytest.raises(ValueError, match='No samples'):
        from_pybnf(results)


def test_missing_source_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        from_pybnf(tmp_path / 'does_not_exist')


def test_missing_arviz_raises_with_hint(two_chain_samples, monkeypatch):
    """When the optional arviz extra is absent, the bridge raises ImportError with an
    install hint -- before touching the filesystem."""
    results, _ = two_chain_samples
    monkeypatch.setitem(sys.modules, 'arviz', None)  # make `import arviz` fail
    with pytest.raises(ImportError, match=r'pybnf\[arviz\]'):
        from_pybnf(results)


class _StubConfig:
    def __init__(self, d):
        self.config = d


def _bayesian_stub(res_dir, output_flag, variables=None):
    """A BayesianAlgorithm instance with __init__ bypassed, carrying just the three
    attributes _emit_inference_data reads -- enough to exercise the run() hook's
    guard + delegation without standing up a full fit."""
    from pybnf.algorithms.samplers.adaptive_mcmc import Adaptive_MCMC
    algo = object.__new__(Adaptive_MCMC)
    algo.res_dir = str(res_dir)
    algo.variables = variables or []
    algo.config = _StubConfig({'output_inference_data': output_flag})
    return algo


def test_run_hook_emits_netcdf_when_enabled(two_chain_samples):
    """`output_inference_data = 1` makes the run-end hook write inference_data.nc."""
    pytest.importorskip('h5netcdf')
    pytest.importorskip('h5py')     # h5netcdf's write needs it
    results, _ = two_chain_samples
    variables = [
        FreeParameter('a', 'uniform_var', 0, 10, value=3.0),
        FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=0.1),
    ]
    algo = _bayesian_stub(results, 1, variables)
    algo._emit_inference_data()

    out = results / 'inference_data.nc'
    assert out.is_file()
    reloaded = az.from_netcdf(str(out))
    assert set(reloaded.posterior.data_vars) == {'a', 'log10_k'}  # live variables used


def test_run_hook_noop_when_disabled(two_chain_samples):
    """The hook is a no-op (no file) when the key is unset."""
    results, _ = two_chain_samples
    _bayesian_stub(results, 0)._emit_inference_data()
    assert not (results / 'inference_data.nc').exists()


def test_netcdf_roundtrip(two_chain_samples, tmp_path):
    """The object writes to netCDF and reloads with posterior + sample_stats intact
    (the auto-emit path's on-disk artifact)."""
    pytest.importorskip('h5netcdf')
    pytest.importorskip('h5py')     # h5netcdf's write needs it
    results, _ = two_chain_samples
    idata = from_pybnf(results, variables=_linear('a', 'k'))
    out = tmp_path / 'inference_data.nc'
    idata.to_netcdf(str(out))
    reloaded = az.from_netcdf(str(out))
    np.testing.assert_allclose(reloaded.posterior['a'].values, idata.posterior['a'].values)
    np.testing.assert_allclose(reloaded.sample_stats['lp'].values, idata.sample_stats['lp'].values)


# --------------------------------------------------------------------------- #
# The log_likelihood group: LOO/WAIC (ADR-0056, #438 item 4)
# --------------------------------------------------------------------------- #

def _group_names(idata):
    """Group names across both arviz lines (0.x InferenceData.groups() method;
    1.x DataTree.groups tuple of '/path' strings)."""
    g = idata.groups
    g = g() if callable(g) else g
    return {str(x).strip('/').split('/')[-1] for x in g}


def _write_loglik(path, obs_ids, rows):
    with open(path, 'w') as f:
        f.write('# ' + '\t'.join(obs_ids) + '\n')
        for r in rows:
            f.write('\t'.join('%.17g' % v for v in r) + '\n')


@pytest.fixture
def samples_with_loglik(tmp_path):
    """Two chains x two draws + a 3-observation sidecar whose rows are in the file order
    sample_pset writes (interleaved by draw then chain) -- so row i of the sidecar aligns
    with samples row i."""
    results = tmp_path / 'Results'
    results.mkdir()
    rows = [
        ('iter1000run0', -5.0, [3.0, 0.1]),
        ('iter1000run1', -6.0, [2.8, 0.09]),
        ('iter1100run0', -4.5, [3.2, 0.12]),
        ('iter1100run1', -5.5, [2.9, 0.11]),
    ]
    _write_samples(results / 'samples.txt', ['a', 'k'], rows)
    obs_ids = ['m/s/o@x=0', 'm/s/o@x=1', 'm/s/o@x=2']
    ll_rows = [[-1.0, -2.0, -3.0], [-1.1, -2.1, -3.1], [-1.2, -2.2, -3.2], [-1.3, -2.3, -3.3]]
    _write_loglik(results / 'log_likelihood.txt', obs_ids, ll_rows)
    return results, obs_ids, ll_rows


def test_loglik_group_present_with_labels(samples_with_loglik):
    """A sidecar yields a log_likelihood group: var 'y' over the labelled obs_id axis,
    dims chain x draw x obs (the shape az.loo / az.waic / az.compare consume)."""
    results, obs_ids, _ = samples_with_loglik
    idata = from_pybnf(results, variables=_linear('a', 'k'))
    assert 'log_likelihood' in _group_names(idata)
    ll = idata.log_likelihood['y']
    assert dict(ll.sizes) == {'chain': 2, 'draw': 2, 'obs_id': 3}
    assert [str(x) for x in idata.log_likelihood.coords['obs_id'].values] == obs_ids


def test_loo_and_compare_run_on_bridged_group(tmp_path):
    """az.loo / az.compare compute on the bridged group -- the actual #438 item 4
    payoff. Needs enough draws for PSIS tail diagnostics, so this builds a larger
    synthetic run than the structural fixtures (whose tiny shape is for alignment)."""
    rng = np.random.default_rng(0)

    def build(sub, loc):
        results = tmp_path / sub / 'Results'
        results.mkdir(parents=True)
        rows, ll_rows = [], []
        for it in range(60):
            for c in range(4):
                rows.append(('iter%drun%d' % (it, c), -float(rng.normal(50, 2)),
                             [float(rng.normal(1, 0.1)), float(rng.normal(2, 0.1))]))
                ll_rows.append(list(rng.normal(loc, 0.5, 5)))
        _write_samples(results / 'samples.txt', ['a', 'k'], rows)
        _write_loglik(results / 'log_likelihood.txt',
                      ['o%d' % i for i in range(5)], ll_rows)
        return from_pybnf(results, variables=_linear('a', 'k'))

    m1, m2 = build('m1', -2.0), build('m2', -2.4)
    az.loo(m1)                       # PSIS-LOO computes
    assert len(az.compare({'m1': m1, 'm2': m2})) == 2  # model comparison ranks both


def test_loglik_row_alignment(samples_with_loglik):
    """The sidecar's i-th row maps to samples' i-th row, then reshapes by the recovered
    (chain, draw). chain0/draw@iter1100 is sidecar row 2 -> [-1.2, -2.2, -3.2]."""
    results, _, ll_rows = samples_with_loglik
    y = from_pybnf(results, variables=_linear('a', 'k')).log_likelihood['y']
    # chain order = sorted run indices [0,1]; draw order = sorted iters [1000,1100].
    np.testing.assert_allclose(y.values[0, 0, :], ll_rows[0])  # run0 @ iter1000
    np.testing.assert_allclose(y.values[1, 0, :], ll_rows[1])  # run1 @ iter1000
    np.testing.assert_allclose(y.values[0, 1, :], ll_rows[2])  # run0 @ iter1100
    np.testing.assert_allclose(y.values[1, 1, :], ll_rows[3])  # run1 @ iter1100


def test_loglik_absent_when_no_sidecar(two_chain_samples):
    """No sidecar (no output_inference_data, or a non-likelihood objfunc) -> no group,
    so the bridge still works for every other run -- the group is purely additive."""
    results, _ = two_chain_samples
    assert 'log_likelihood' not in _group_names(from_pybnf(results, variables=_linear('a', 'k')))


def test_loglik_width_mismatch_omits_group(samples_with_loglik, caplog):
    """A corrupt sidecar row (wrong width) drops the whole group with a warning rather
    than building a misaligned array -- and the posterior is unaffected."""
    results, obs_ids, ll_rows = samples_with_loglik
    ll_rows[2] = [-1.2, -2.2]  # 2 values where 3 are expected
    _write_loglik(results / 'log_likelihood.txt', obs_ids, ll_rows)
    idata = from_pybnf(results, variables=_linear('a', 'k'))
    assert 'log_likelihood' not in _group_names(idata)
    assert 'omitting the log_likelihood group' in caplog.text
    assert dict(idata.posterior.sizes) == {'chain': 2, 'draw': 2}  # posterior still whole


def test_loglik_netcdf_roundtrip(samples_with_loglik, tmp_path):
    """The log_likelihood group survives the netCDF round-trip the auto-emit path uses."""
    pytest.importorskip('h5netcdf')
    pytest.importorskip('h5py')     # h5netcdf's write needs it
    results, _, _ = samples_with_loglik
    idata = from_pybnf(results, variables=_linear('a', 'k'))
    out = tmp_path / 'idata.nc'
    idata.to_netcdf(str(out))
    reloaded = az.from_netcdf(str(out))
    assert 'log_likelihood' in _group_names(reloaded)
    np.testing.assert_allclose(reloaded.log_likelihood['y'].values,
                               idata.log_likelihood['y'].values)


# --------------------------------------------------------------------------- #
# The sampler writes the sidecar (the record path that feeds the bridge above)
# --------------------------------------------------------------------------- #

def _mk_data(lines):
    from pybnf import data
    d = data.Data()
    d.data = d._read_file_lines(lines, r'\s+')
    return d


class _LPParam:
    def __init__(self, name, value):
        self.name, self.value = name, value


class _StubPSet:
    def __init__(self, name, vals):
        self.name, self._vals = name, vals

    def values_to_string(self):
        return '\t'.join('%g' % v for v in self._vals)


class _StubRes:
    def __init__(self, simdata, pset):
        self.simdata, self.pset = simdata, pset


def test_sampler_writes_aligned_sidecar_that_bridges(tmp_path):
    """End-to-end of the record path: driving a real BayesianAlgorithm's accept-cache
    (record_pointwise_loglik) + sample write (sample_pset) over two chains writes
    log_likelihood.txt row-aligned with samples.txt, and from_pybnf turns it into a
    working log_likelihood group. Exercises the actual chi_sq objective + sampler I/O."""
    from pybnf.algorithms.samplers.adaptive_mcmc import Adaptive_MCMC
    from pybnf import objective

    results = tmp_path / 'Results'
    results.mkdir()
    exp = _mk_data(['# x  o  o_SD\n', ' 0 3 0.5\n', ' 1 5 0.5\n'])  # 2 observations

    algo = object.__new__(Adaptive_MCMC)
    algo.samples_file = str(results / 'samples.txt')
    algo.log_likelihood_file = str(results / 'log_likelihood.txt')
    algo.objective = objective.ChiSquareObjective()
    algo.exp_data = {'m': {'s': exp}}
    algo.all_constraints = []
    algo._record_loglik = True
    algo._loglik_ids = None
    algo._loglik_header_written = False
    algo.current_pointwise_loglik = [None, None]
    with open(algo.samples_file, 'w') as f:
        f.write('# Name\tLn_probability\tk\n')

    for it in (1000, 1100):
        algo.iteration = [it, it]    # the row is named by the recording chain's iteration (#858)
        for c in (0, 1):
            sim = _mk_data(['# x  o\n', ' 0 %g\n' % (3 + 0.1 * c), ' 1 %g\n' % (5 + 0.1 * it / 1000)])
            algo.record_pointwise_loglik(_StubRes({'m': {'s': sim}}, [_LPParam('k', 1.0)]), c)
            algo.sample_pset(_StubPSet('iter%drun%d' % (it, c), [1.0]), -5.0, c)

    # Both files carry one data row per sample, so they are row-aligned (4 rows each).
    n_samples = sum(1 for ln in open(algo.samples_file) if not ln.startswith('#'))
    n_loglik = sum(1 for ln in open(algo.log_likelihood_file) if not ln.startswith('#'))
    assert n_samples == n_loglik == 4

    idata = from_pybnf(results, variables=_linear('k'))
    assert 'log_likelihood' in _group_names(idata)
    assert dict(idata.log_likelihood['y'].sizes) == {'chain': 2, 'draw': 2, 'obs_id': 2}
    assert [str(x) for x in idata.log_likelihood.coords['obs_id'].values] == ['m/s/o@x=0', 'm/s/o@x=1']


def test_sampler_no_sidecar_when_objfunc_not_a_likelihood(tmp_path):
    """The no-op gate: with a non-likelihood objfunc (here sum-of-squares) the recorder
    never fires, so no sidecar is written and the bridge omits the group."""
    from pybnf.algorithms.samplers.adaptive_mcmc import Adaptive_MCMC
    from pybnf import objective

    results = tmp_path / 'Results'
    results.mkdir()
    algo = object.__new__(Adaptive_MCMC)
    algo.log_likelihood_file = str(results / 'log_likelihood.txt')
    algo.objective = objective.SumOfSquaresObjective()
    algo.exp_data = {'m': {'s': _mk_data(['# x  o\n', ' 0 3\n'])}}
    # _record_loglik is what __init__ computes; here a non-likelihood objfunc => False.
    algo._record_loglik = bool(0) and algo.objective.supports_pointwise_log_likelihood
    res = _StubRes({'m': {'s': _mk_data(['# x  o\n', ' 0 3\n'])}}, [_LPParam('k', 1.0)])
    algo.current_pointwise_loglik = [None]
    algo._loglik_ids = None
    algo.record_pointwise_loglik(res, 0)  # a no-op
    assert algo.current_pointwise_loglik[0] is None
    assert not (results / 'log_likelihood.txt').exists()


# --------------------------------------------------------------------------- #
# Adaptive_MCMC (am): draws live in A_MCMC/Runs/params_<chain>.txt, not samples.txt
# --------------------------------------------------------------------------- #
# The `am` sampler records each chain's draws to a per-chain
# Results/A_MCMC/Runs/params_<chain>.txt file (one row per recorded iteration, in
# order), which is the authoritative posterior. Any samples.txt it also writes reuses
# the accepted pset's *proposal* name for every draw, so its iter<draw>run<chain>
# labels collide on rejection and cannot be reshaped -- and a run that converges during
# the adaptive phase writes no post-burn-in samples.txt rows at all. The bridge reads
# the params files and reshapes them to (chain, draw, param); am records no per-draw
# log-posterior, so the sample_stats.lp group is omitted.

def _write_am_params(path, param_names, rows):
    """Write one am per-chain params_<c>.txt: a header row of tab-joined parameter
    NAMES (as Adaptive_MCMC.write_out_params writes) followed by whitespace-separated
    numeric draw rows (np.savetxt default). `rows` may be empty (a header-only chain)."""
    with open(path, 'w') as f:
        f.write('\t'.join(param_names) + '\n')
        arr = np.asarray(rows, dtype=float)
        if arr.size:
            np.savetxt(f, arr)


@pytest.fixture
def am_run(tmp_path):
    """A synthetic am output dir: two per-chain params files under Results/A_MCMC/Runs,
    params (a linear, k log-scaled), three draws per chain with known values."""
    runs = tmp_path / 'Results' / 'A_MCMC' / 'Runs'
    runs.mkdir(parents=True)
    chain0 = [[3.0, 0.1], [3.2, 0.12], [3.1, 0.11]]
    chain1 = [[2.8, 0.09], [2.9, 0.11], [2.7, 0.08]]
    _write_am_params(runs / 'params_0.txt', ['a', 'k'], chain0)
    _write_am_params(runs / 'params_1.txt', ['a', 'k'], chain1)
    return tmp_path / 'Results', chain0, chain1


def test_am_discovers_params_and_shapes_posterior(am_run):
    """from_pybnf finds the per-chain params files, reshapes them to (chain, draw,
    param) with values straight from the files, and -- am having no lp -- emits no
    sample_stats group."""
    results, c0, c1 = am_run
    idata = from_pybnf(results, variables=_linear('a', 'k'))

    assert set(idata.posterior.data_vars) == {'a', 'k'}  # linear -> bare names
    assert idata.posterior.sizes['chain'] == 2           # one chain per params file
    assert idata.posterior.sizes['draw'] == 3            # one draw per file row
    np.testing.assert_allclose(idata.posterior['a'].values,
                               [[r[0] for r in c0], [r[0] for r in c1]])
    np.testing.assert_allclose(idata.posterior['k'].values,
                               [[r[1] for r in c0], [r[1] for r in c1]])
    assert 'sample_stats' not in _group_names(idata)     # am records no per-draw lp


def test_am_sampling_space_with_variables(am_run):
    """A log parameter passed via `variables` is renamed log10_<name> and emitted in
    sampling space, exactly as for samples.txt-based samplers."""
    results, c0, c1 = am_run
    variables = [
        FreeParameter('a', 'uniform_var', 0, 10, value=3.0),
        FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=0.1),
    ]
    idata = from_pybnf(results, variables=variables)
    assert set(idata.posterior.data_vars) == {'a', 'log10_k'}
    np.testing.assert_allclose(idata.posterior['log10_k'].values,
                               np.log10([[r[1] for r in c0], [r[1] for r in c1]]))


def test_am_params_preferred_over_stray_samples_txt(am_run):
    """am also writes a samples.txt whose iter<draw>run<chain> labels are unreliable
    (here degenerate to header-only, the convergence-during-adaptive case that made the
    classic path raise). With params files present the bridge must use them, so the
    posterior is the 3-draw per-chain record rather than the empty samples.txt."""
    results, _, _ = am_run
    _write_samples(results / 'samples.txt', ['a', 'k'], [])  # header only
    idata = from_pybnf(results, variables=_linear('a', 'k'))
    assert idata.posterior.sizes['draw'] == 3
    assert idata.posterior.sizes['chain'] == 2


def test_am_ragged_chains_truncated_to_min(tmp_path):
    """Unequal-length per-chain params files are truncated to the shortest for a
    rectangular array, keeping each chain's earliest draws (file order)."""
    runs = tmp_path / 'Results' / 'A_MCMC' / 'Runs'
    runs.mkdir(parents=True)
    _write_am_params(runs / 'params_0.txt', ['x'], [[1.0], [2.0], [3.0]])  # 3 draws
    _write_am_params(runs / 'params_1.txt', ['x'], [[10.0], [20.0]])       # 2 draws
    idata = from_pybnf(tmp_path / 'Results', variables=_linear('x'))
    assert idata.posterior.sizes['draw'] == 2
    np.testing.assert_allclose(idata.posterior['x'].values, [[1.0, 2.0], [10.0, 20.0]])


def test_am_chain_axis_from_file_index(tmp_path):
    """The chain axis is ordered by the params_<c> file index (params_10 sorts after
    params_2, not lexicographically)."""
    runs = tmp_path / 'Results' / 'A_MCMC' / 'Runs'
    runs.mkdir(parents=True)
    for c in (0, 2, 10):
        _write_am_params(runs / ('params_%d.txt' % c), ['x'],
                         [[float(c)], [float(c) + 0.5], [float(c) + 0.9]])
    idata = from_pybnf(tmp_path / 'Results', variables=_linear('x'))
    assert idata.posterior.sizes['chain'] == 3
    np.testing.assert_allclose(idata.posterior['x'].values[:, 0], [0.0, 2.0, 10.0])


def test_am_run_hook_emits_netcdf(am_run):
    """`output_inference_data = 1` makes the run-end hook write inference_data.nc for an
    am run (the whole point: am used to silently fail this). The live variables put the
    log parameter in sampling space; the reloaded object has posterior but no
    sample_stats."""
    pytest.importorskip('h5netcdf')
    pytest.importorskip('h5py')     # h5netcdf's write needs it
    results, _, _ = am_run
    variables = [
        FreeParameter('a', 'uniform_var', 0, 10, value=3.0),
        FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=0.1),
    ]
    algo = _bayesian_stub(results, 1, variables)
    algo._emit_inference_data()

    out = results / 'inference_data.nc'
    assert out.is_file()
    reloaded = az.from_netcdf(str(out))
    assert set(reloaded.posterior.data_vars) == {'a', 'log10_k'}
    assert 'sample_stats' not in _group_names(reloaded)


def test_am_all_chains_empty_raises(tmp_path):
    """Header-only params files (a run that recorded no draws) raise a clear error
    rather than producing an empty object."""
    runs = tmp_path / 'Results' / 'A_MCMC' / 'Runs'
    runs.mkdir(parents=True)
    _write_am_params(runs / 'params_0.txt', ['x'], [])
    _write_am_params(runs / 'params_1.txt', ['x'], [])
    with pytest.raises(ValueError, match='No draws found'):
        from_pybnf(tmp_path / 'Results')


# --------------------------------------------------------------------------- #
# diagnostics_meta.json: run-level provenance of diagnostics.txt (#782)
# --------------------------------------------------------------------------- #
class TestDiagnosticsMetaSidecar:
    """Which replicas PyBNF's R-hat compared is what separates a between-chain
    R-hat from a split of a single chain, and under ``pt`` at the default
    ``reps_per_beta = 1`` it is the latter. It rides in a sidecar rather than in
    ``diagnostics.txt`` because that table is append-only across a ``--resume``
    and is parsed positionally/by-name by this module and by users.
    """

    HEADER = ('# iteration\ttotal_evaluations\trhat_a\tbulk_ess_a\ttail_ess_a\n')

    def _results(self, tmp_path, meta=None):
        res = tmp_path / 'Results'
        res.mkdir(parents=True, exist_ok=True)
        (res / 'diagnostics.txt').write_text(self.HEADER + '100\t400\t1.0303\t180.00\t160.00\n')
        if meta is not None:
            (res / 'diagnostics_meta.json').write_text(json.dumps(meta))
        return res

    def test_sidecar_fields_reach_the_attrs(self, tmp_path):
        res = self._results(tmp_path, {
            'schema': 'pybnf-diagnostics-meta/1',
            'chains_compared': 1, 'chain_replicas': [3], 'chain_betas': [1.0],
            'num_parallel': 4, 'statistic': 'rank-normalized split-R-hat',
        })
        attrs = inference_data._read_diagnostics_attrs(res)
        assert attrs['pybnf_diagnostics_chains'] == 1
        assert attrs['pybnf_diagnostics_replicas'] == [3]
        assert attrs['pybnf_diagnostics_betas'] == [1.0]
        # The table's own numbers still come through unchanged.
        assert attrs['pybnf_max_rhat'] == 1.0303

    def test_absent_sidecar_is_not_an_error(self, tmp_path):
        """A run made before the sidecar existed, or one whose diagnostics never
        fired. The table's attrs must still be returned."""
        attrs = inference_data._read_diagnostics_attrs(self._results(tmp_path))
        assert attrs['pybnf_max_rhat'] == 1.0303
        assert 'pybnf_diagnostics_chains' not in attrs

    def test_unrecognized_schema_is_ignored(self, tmp_path):
        """A major-version bump means the fields may mean something else, so a
        reader pinned to /1 must decline rather than guess -- while still
        returning what it did understand."""
        res = self._results(tmp_path, {'schema': 'pybnf-diagnostics-meta/2',
                                       'chains_compared': 99})
        attrs = inference_data._read_diagnostics_attrs(res)
        assert 'pybnf_diagnostics_chains' not in attrs
        assert attrs['pybnf_max_rhat'] == 1.0303

    def test_unknown_field_in_a_v1_sidecar_is_harmless(self, tmp_path):
        """Adding a field is backward compatible and does not bump the schema, so
        a reader must ignore what it does not know rather than bail."""
        res = self._results(tmp_path, {'schema': 'pybnf-diagnostics-meta/1',
                                       'chains_compared': 2, 'something_new': 'x'})
        assert inference_data._read_diagnostics_attrs(res)['pybnf_diagnostics_chains'] == 2

    def test_corrupt_sidecar_does_not_break_the_table(self, tmp_path):
        res = self._results(tmp_path)
        (res / 'diagnostics_meta.json').write_text('{not json')
        attrs = inference_data._read_diagnostics_attrs(res)
        assert attrs['pybnf_max_rhat'] == 1.0303
        assert 'pybnf_diagnostics_chains' not in attrs

    def test_untempered_run_names_every_replica(self, tmp_path):
        """No beta ladder -> chain_betas is null, and every replica is compared."""
        res = self._results(tmp_path, {'schema': 'pybnf-diagnostics-meta/1',
                                       'chains_compared': 4, 'chain_replicas': [0, 1, 2, 3],
                                       'chain_betas': None, 'num_parallel': 4})
        attrs = inference_data._read_diagnostics_attrs(res)
        assert attrs['pybnf_diagnostics_chains'] == 4
        assert attrs['pybnf_diagnostics_replicas'] == [0, 1, 2, 3]
        assert 'pybnf_diagnostics_betas' not in attrs
