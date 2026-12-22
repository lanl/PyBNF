"""Independent review of the fix for #857 (filed again as #1133): a pt replica exchange moves a
chain's records with its point.

The author's tests use stand-in records built from x and y. Here:

* a real model (SBML through bngsim), a real BPSL constraint and the real chi_sq per-point
  likelihood, checked row by row against numpy: A(t) = A0 exp(-k t), so each row's
  log-likelihoods and the constraint A(2) < 36 follow from the samples.txt row beside it,
  without going through PyBNF. The constraint report and inference_data.nc's log_likelihood
  group are checked against the same oracle;
* reps_per_beta = 2, where an exchange pairs chains of different groups, with an exchange
  at every iteration;
* a pt run interrupted part-way and resumed with -r 0.

The last test was a strict xfail for the sibling DREAM case (#861): an outlier reset copied the
donor's point but not its records. Author edit: the fix now covers #861 too, so the marker is
removed.
"""
import importlib.util
import pickle
import re

import numpy as np
import pytest

from . import lwf_harness as L

_HAVE_SBML = all(importlib.util.find_spec(m) is not None for m in ('bngsim', 'libsbml'))
_HAVE_ARVIZ = importlib.util.find_spec('arviz') is not None
# output_inference_data = 1, which the per-point likelihood needs, needs arviz too.
_REAL = pytest.mark.skipif(not (_HAVE_SBML and _HAVE_ARVIZ),
                           reason='needs bngsim, libsbml and arviz')
_THRESHOLD = 36.0


def _write_decay_model(folder):
    """dA/dt = -k A, A(0) = A0, as SBML, with 21 noisy points of A (sd 3) and one constraint."""
    import libsbml
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    m.setId('decay')
    c = m.createCompartment()
    c.setId('cell'), c.setSize(1), c.setConstant(True)
    for pid, val in (('k', 0.5), ('A0', 100.0)):
        p = m.createParameter()
        p.setId(pid), p.setValue(val), p.setConstant(True)
    s = m.createSpecies()
    s.setId('A'), s.setCompartment('cell'), s.setInitialAmount(100.0)
    s.setHasOnlySubstanceUnits(True), s.setBoundaryCondition(False), s.setConstant(False)
    ia = m.createInitialAssignment()
    ia.setSymbol('A'), ia.setMath(libsbml.parseL3Formula('A0'))
    r = m.createReaction()
    r.setId('decay'), r.setReversible(False)
    sr = r.createReactant()
    sr.setSpecies('A'), sr.setStoichiometry(1), sr.setConstant(True)
    r.createKineticLaw().setMath(libsbml.parseL3Formula('k*A'))
    (folder / 'decay.xml').write_text(libsbml.writeSBMLToString(doc))
    t = np.arange(0, 10.5, 0.5)
    y = 100 * np.exp(-0.5 * t) + np.random.default_rng(0).normal(0, 3, t.size)
    (folder / 'decay.exp').write_text('# time\tA\tA_SD\n' + ''.join(
        '%g\t%.9g\t3\n' % (ti, yi) for ti, yi in zip(t, y)))
    (folder / 'decay.prop').write_text('A < %g at time=2 weight 0.01\n' % _THRESHOLD)
    return t, y


def _decay_conf(job_type, extra=(), burn_in=20):
    return ['edition = 2', 'model: decay.xml', 'sbml_backend = bngsim',
            'experiment: timecourse, data: decay.exp',
            'experiment: qualitative, data: decay.prop, t_end: 10',
            'objective = chi_sq', 'job_type = %s' % job_type,
            'loguniform_var = k 0.05 3.0', 'loguniform_var = A0 20 400',
            'population_size = 4', 'max_iterations = 300', 'burn_in = %d' % burn_in,
            'sample_every = 1', 'random_seed = 3', 'output_dir = out', 'verbosity = 0',
            'output_inference_data = 1'] + list(extra)


def _run(monkeypatch, folder, lines, *flags, overwrite=True):
    folder.mkdir(exist_ok=True)
    (folder / 'fit.conf').write_text('\n'.join(lines) + '\n')
    return L.run_main(monkeypatch, folder, folder / 'fit.conf', *flags, overwrite=overwrite)


def _samples(results):
    with open(results / 'samples.txt') as f:
        header = f.readline().lstrip('#').split()
        rows = [line.rstrip('\n').split('\t') for line in f if line.strip()]
    names = [r[0] for r in rows]
    k = np.array([float(r[header.index('k')]) for r in rows])
    a0 = np.array([float(r[header.index('A0')]) for r in rows])
    return names, k, a0


def _oracle(k, a0, t, y):
    """Per-point gaussian log-density with sd 3, and whether A(2) < threshold, by numpy."""
    pred = a0[:, None] * np.exp(-k[:, None] * t[None, :])
    loglik = -0.5 * ((y - pred) / 3.0) ** 2 - np.log(3.0 * np.sqrt(2 * np.pi))
    return loglik, (a0 * np.exp(-2 * k) < _THRESHOLD).astype(float)


@_REAL
def test_pt_records_of_a_real_model_match_their_draws(tmp_path, monkeypatch):
    t, y = _write_decay_model(tmp_path)
    assert _run(monkeypatch, tmp_path, _decay_conf('pt', [
        'beta_range = 0.05 1', 'exchange_every = 2', 'step_size = 0.08'])) == 0
    results = tmp_path / 'out' / 'Results'
    names, k, a0 = _samples(results)
    # Every row is the cold chain's (run3), named by the chain that recorded it (#858).
    assert all(n.endswith('run3') for n in names)
    # The case under test happened: replica exchanges moved points proposed by other chains
    # into the cold chain's slot. Before #858 the rows carrying another chain's name were
    # the witness; now the count of accepted exchanges is.
    with open(tmp_path / 'out' / 'alg_finished.bp', 'rb') as f:
        alg, _ = pickle.load(f)
    assert alg.exchange_accepted > 20
    loglik_true, sat_true = _oracle(k, a0, t, y)
    assert 0.1 < sat_true.mean() < 0.9        # the constraint tells draws apart
    loglik = np.loadtxt(results / 'log_likelihood.txt', comments='#', ndmin=2)
    sat = np.loadtxt(results / 'constraint_samples.txt', ndmin=2)[:, 0]
    assert loglik.shape == loglik_true.shape and sat.shape == sat_true.shape
    wrong = np.flatnonzero(~np.all(np.isclose(loglik, loglik_true, rtol=1e-5, atol=1e-5), 1))
    assert wrong.size == 0, '%d of %d log_likelihood.txt rows are of another draw' % (
        wrong.size, len(k))
    assert np.array_equal(sat, sat_true), '%d of %d constraint_samples.txt rows are wrong' % (
        int(np.sum(sat != sat_true)), len(k))
    # The report a user reads is made from that file.
    report = (results / 'constraint_satisfaction_final.txt').read_text().splitlines()[1]
    n_sat, n_total = map(int, report.split('\t')[2:4])
    assert (n_sat, n_total) == (int(sat_true.sum()), len(k))


@_REAL
def test_pt_inference_data_pairs_each_draw_with_its_own_log_likelihood(tmp_path, monkeypatch):
    """What LOO and WAIC read: inference_data.nc's log_likelihood beside its posterior.
    (Which draws the file keeps is #858; each kept draw must carry its own row.)"""
    import arviz as az
    t, y = _write_decay_model(tmp_path)
    assert _run(monkeypatch, tmp_path, _decay_conf('pt', [
        'beta_range = 0.05 1', 'exchange_every = 2', 'step_size = 0.08'])) == 0
    idata = az.from_netcdf(str(tmp_path / 'out' / 'Results' / 'inference_data.nc'))
    k = 10 ** idata.posterior['log10_k'].values.ravel()
    a0 = 10 ** idata.posterior['log10_A0'].values.ravel()
    stored = idata.log_likelihood['y'].values.reshape(len(k), -1)
    loglik_true, _ = _oracle(k, a0, t, y)
    assert np.allclose(stored, loglik_true, rtol=1e-5, atol=1e-5)


# Stand-in records (objective = expression has neither constraints nor a likelihood) -------

class _Constraint:
    source_line = 'stand-in'

    def penalty(self, simdata):
        return 0


@pytest.fixture
def stand_in_records(monkeypatch):
    """Each chain records, when it accepts a point, that point's own x and y."""
    from pybnf.algorithms.samplers import base
    start_run = base.BayesianAlgorithm.start_run

    def start(self, setup_samples=True):
        self.all_constraints = [_Constraint()]
        self._record_loglik = True
        return start_run(self, setup_samples)

    def constraints(self, simdata, chain):
        p = self.current_pset[chain]
        self.current_constraint_satisfied[chain] = [p['x'], p['y']]

    def loglik(self, res, chain):
        self._loglik_ids = self._loglik_ids or ['x', 'y']
        self.current_pointwise_loglik[chain] = [res.pset['x'], res.pset['y']]

    monkeypatch.setattr(base.BayesianAlgorithm, 'start_run', start)
    monkeypatch.setattr(base.BayesianAlgorithm, 'evaluate_constraints', constraints)
    monkeypatch.setattr(base.BayesianAlgorithm, 'record_pointwise_loglik', loglik)


def _expression_conf(extra, max_iterations=200):
    return ['edition = 2', 'objective = expression',
            'expression = 0.5*((x - 1)/0.5)^2 + 0.5*((y - 3)/0.5)^2', 'job_type = pt',
            'uniform_var = x -5 5', 'uniform_var = y -5 10',
            'max_iterations = %d' % max_iterations, 'burn_in = 20', 'sample_every = 1',
            'random_seed = 2', 'output_dir = out', 'verbosity = 0'] + list(extra)


def _misaligned(results):
    """Rows of the two record files that are not of the samples.txt row beside them."""
    def data(name):
        with open(results / name) as f:
            return [list(map(float, line.split('\t')[-2:]))
                    for line in f if line.strip() and not line.startswith('#')]
    with open(results / 'samples.txt') as f:
        header = f.readline().lstrip('#').split()
        drawn = np.array([[float(r.split('\t')[header.index('x')]),
                           float(r.split('\t')[header.index('y')])] for r in f if r.strip()])
    out = {}
    for name in ('constraint_samples.txt', 'log_likelihood.txt'):
        rec = np.array(data(name))
        assert rec.shape == drawn.shape, name
        out[name] = int(np.sum(~np.all(np.isclose(rec, drawn), axis=1)))
    return out, len(drawn)


@pytest.mark.petab      # objective = expression compiles its math with the petab extra
def test_records_follow_points_across_groups_with_two_reps_per_beta(
        tmp_path, monkeypatch, stand_in_records):
    """reps_per_beta = 2: two max-beta chains, and exchanges between chains of different
    groups, one at every iteration."""
    assert _run(monkeypatch, tmp_path, _expression_conf(
        ['population_size = 6', 'reps_per_beta = 2', 'beta_range = 0.3 1',
         'exchange_every = 1'])) == 0
    with open(tmp_path / 'out' / 'alg_finished.bp', 'rb') as f:
        alg, _ = pickle.load(f)
    assert alg.exchange_accepted > 50
    results = tmp_path / 'out' / 'Results'
    names = [line.split('\t')[0] for line in open(results / 'samples.txt')
             if not line.startswith('#')]
    # Each row is named by the max-beta chain that recorded it (#858); the exchanges above
    # are what moved points proposed by other chains into those slots.
    assert {int(re.search(r'run(\d+)', n).group(1)) for n in names} == {2, 5}
    wrong, n = _misaligned(results)
    assert n > 100 and wrong == {'constraint_samples.txt': 0, 'log_likelihood.txt': 0}


@pytest.mark.petab
def test_records_follow_points_in_a_pt_run_interrupted_and_resumed(
        tmp_path, monkeypatch, stand_in_records):
    from pybnf.algorithms import base
    record = base.Algorithm._record_result_and_decide
    seen = [0]

    def interrupted(self, res):
        seen[0] += 1
        if seen[0] == 4 * 90 + 2:
            raise KeyboardInterrupt
        return record(self, res)
    lines = _expression_conf(['population_size = 4', 'beta_range = 0.3 1',
                              'exchange_every = 2', 'backup_every = 5'])
    with monkeypatch.context() as m:
        m.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
        assert _run(m, tmp_path, lines) == 1
    assert (tmp_path / 'out' / 'alg_backup.bp').exists()
    assert _run(monkeypatch, tmp_path, lines, '-r', '0', overwrite=False) == 0
    wrong, n = _misaligned(tmp_path / 'out' / 'Results')
    assert n > 100 and wrong == {'constraint_samples.txt': 0, 'log_likelihood.txt': 0}


# The DREAM sibling (#861) ------------------------------------------------------------------

@_REAL
def test_dream_outlier_reset_records_match_their_draws(tmp_path, monkeypatch):
    """The outlier test is made to name the worst chain at each check (every 10 iterations,
    burn-in only), so resets happen; everything else is the real run."""
    from pybnf.algorithms.samplers import dream
    monkeypatch.setattr(dream.DreamAlgorithm, '_detect_outliers_iqr',
                        lambda self, mean_ln_p: np.array([int(np.argmin(mean_ln_p))]))
    t, y = _write_decay_model(tmp_path)
    assert _run(monkeypatch, tmp_path, _decay_conf('dream', burn_in=60)) == 0
    results = tmp_path / 'out' / 'Results'
    _, k, a0 = _samples(results)
    loglik_true, sat_true = _oracle(k, a0, t, y)
    loglik = np.loadtxt(results / 'log_likelihood.txt', comments='#', ndmin=2)
    sat = np.loadtxt(results / 'constraint_samples.txt', ndmin=2)[:, 0]
    wrong_ll = int(np.sum(~np.all(np.isclose(loglik, loglik_true, rtol=1e-5, atol=1e-5), 1)))
    wrong_sat = int(np.sum(sat != sat_true))
    assert (wrong_ll, wrong_sat) == (0, 0), (
        '%d log_likelihood.txt and %d constraint_samples.txt rows of %d are of another draw'
        % (wrong_ll, wrong_sat, len(k)))
