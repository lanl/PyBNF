"""Independent review, round 1, of the sampler-row fixes (#859, #764, #858, #783).

Written by a reviewer that did not write the change. Each test drives a real sampler object
through ``start_run`` / ``got_result`` with results built here, so a run of several hundred
iterations costs no simulation and no dask round trip, and the paths the author's end-to-end
tests reach only by luck are reached on purpose: a proposal that leaves the box (``am``'s
``_reject_at_boundary``, including a generation in which every chain's does), results that
arrive in a shuffled order, a ``dream`` outlier reset, and a ``pt`` ladder with two replicas at
the largest beta.

The oracles do not go through the code under test:

* the "simulation" is a closed form of the parameters, ``y(t) = v1 + v2 t + v3 t^2``, and the
  score is a closed-form Gaussian, so a trajectory row, a noise row and a score row are each
  recomputed with numpy from the parameter row beside them;
* the rows a file must hold, and the name of each ``samples.txt`` row, are counted by hand
  from ``burn_in``, ``adaptive``, ``sample_every`` and ``max_iterations``;
* the InferenceData is compared with ``samples.txt`` read back by numpy.
"""
import importlib.util
import re

import numpy as np
import pytest

from .context import algorithms, config, data, parse
from pybnf import inference_data
from pybnf.algorithms.samplers import adaptive_mcmc

_CAN_READ = importlib.util.find_spec('arviz') is not None
_needs_arviz = pytest.mark.skipif(
    not _CAN_READ, reason='needs the optional arviz extra (pip install pybnf[arviz])')

PARABOLA = 'bngl_files/parabola.bngl'
TIMES = np.arange(5.0)
CENTRE, WIDTH = 0.15, 0.3          # the Gaussian the fake objective scores, close to a wall
BOX = (0.0, 1.0)


def _series(points):
    """The closed form the fake backend "simulates", one row per point."""
    points = np.atleast_2d(points)
    return points[:, [0]] + points[:, [1]] * TIMES + points[:, [2]] * TIMES ** 2


def _minus_ln_likelihood(points):
    return 0.5 * (((np.atleast_2d(points) - CENTRE) / WIDTH) ** 2).sum(axis=1)


def _am(tmp_path, chains, *, burn_in, adaptive, sample_every, max_iterations, noise, **extra):
    overrides = dict({'output_trajectory': ['y']}, **extra)
    if noise:
        overrides.update({'output_noise_trajectory': ['y'], 'objfunc': 'neg_bin',
                          'neg_bin_r': 20.0})
    base = {
        'population_size': chains, 'max_iterations': max_iterations, 'step_size': 0.25,
        'output_hist_every': 100000, 'sample_every': sample_every, 'burn_in': burn_in,
        'adaptive': adaptive, 'credible_intervals': [68, 95],
        'output_dir': str(tmp_path) + '/', 'models': {PARABOLA},
        'exp_data': {'bngl_files/par1.exp'}, 'initialization': 'lh',
        PARABOLA: ['bngl_files/par1.exp'], 'fit_type': 'am', 'random_seed': 5,
        ('uniform_var', 'v1__FREE'): list(BOX), ('uniform_var', 'v2__FREE'): list(BOX),
        ('uniform_var', 'v3__FREE'): list(BOX),
    }
    base.update(overrides)
    return algorithms.Adaptive_MCMC(config.Configuration(base))


def _parabola_result(pset, master=False):
    """A scored Result of the parabola model's one experiment, ``par1``: column ``y`` is the
    closed form of the proposed point and the score its closed-form -ln likelihood. The data
    is on ``out``, where a worker that scored it leaves it, or with ``master`` on ``simdata``,
    where it stays when the master scores (``local_objective_eval = 1``, ``smoothing > 1``)."""
    point = [pset[v] for v in ('v1__FREE', 'v2__FREE', 'v3__FREE')]
    d = data.Data()
    d.data = d._read_file_lines(['# time y\n'] + [
        '%r %r\n' % (float(t), float(y)) for t, y in zip(TIMES, _series(point)[0])], r'\s+')
    sim = {'parabola': {'par1': d}}
    res = algorithms.Result(pset, sim if master else None, pset.name)
    if not master:
        res.out = sim
    res.score = float(_minus_ln_likelihood(point)[0])
    return res


def _drive(alg, make_result, order_seed):
    """Run ``alg`` to its stop, handing back one result at a time in a shuffled order, as
    workers finishing out of turn do. Returns how many results it took."""
    order = np.random.default_rng(order_seed)
    queue, count = list(alg.start_run()), 0
    while queue:
        pset = queue.pop(int(order.integers(len(queue))))
        proposals = alg._record_result_and_decide(make_result(pset))
        count += 1
        if isinstance(proposals, str):
            assert proposals == 'STOP'
            return count
        queue.extend(proposals)
    raise AssertionError('the job pool ran dry before the sampler stopped')


@pytest.mark.parametrize('chains, sample_every, burn_in, adaptive, max_iterations, master', [
    (1, 1, 20, 40, 260, False),   # one chain: every boundary rejection is a whole generation
    (3, 1, 20, 40, 260, False),   # burn_in + adaptive a multiple of sample_every (the default)
    (3, 4, 20, 41, 263, False),   # ... and not a multiple
    (2, 7, 0, 30, 240, False),    # no burn-in
    (2, 3, 20, 40, 260, True),    # scored on the master: the data is on res.simdata
])
def test_am_rows_pair_with_parameter_rows_through_boundary_rejections(
        tmp_path, monkeypatch, chains, sample_every, burn_in, adaptive, max_iterations, master):
    """Row j of a chain's trajectory file, and of its noise file, is the closed form of row j
    of its post-adaptive parameter rows, and the score written at that iteration is the
    closed-form posterior of the same row (#859).

    The target sits against a wall of a unit box, so many proposals leave the box and are
    rejected without a result (``_reject_at_boundary``); with one chain each of those is a
    generation that ends inside the barrier's loop. The noise draw is replaced by its mean so
    that the noise row is exact, not a count around it: what is under test is which prediction
    and which chain the row is drawn for."""
    monkeypatch.setattr(adaptive_mcmc, 'draw_count', lambda rng, mean, r: mean)
    am = _am(tmp_path, chains, burn_in=burn_in, adaptive=adaptive, sample_every=sample_every,
             max_iterations=max_iterations, noise=True)
    results = _drive(am, lambda pset: _parabola_result(pset, master), order_seed=chains)
    assert am.iteration == [max_iterations] * chains
    assert am.boundary_rejections > 20                    # the path under test was taken
    assert results == am.total_evaluations < chains * max_iterations

    recorded = [n for n in range(burn_in + adaptive + 1, max_iterations + 1)
                if n % sample_every == 0]                 # counted by hand
    ln_prior = 3 * np.log(1.0 / (BOX[1] - BOX[0]))
    runs = tmp_path / 'Results' / 'A_MCMC' / 'Runs'
    kept = []
    for chain in range(chains):
        points = np.loadtxt(runs / ('params_%d.txt' % chain), skiprows=1, ndmin=2)[adaptive:]
        assert len(points) == len(recorded)
        assert np.all((points >= BOX[0]) & (points <= BOX[1]))
        assert len(np.unique(points, axis=0)) > 5         # the chain moved, so a shift shows
        for name in ('traj_par1y_chain_%d.txt', 'traj_noise_par1y_chain_%d.txt'):
            rows = np.loadtxt(runs / (name % chain), ndmin=2)
            assert rows.shape == (len(recorded), len(TIMES)), name % chain
            np.testing.assert_allclose(rows, _series(points), rtol=1e-12, atol=1e-12,
                                       err_msg=name % chain)
        scores = np.loadtxt(runs / ('scores_%d.txt' % chain))
        assert len(scores) == max_iterations              # one per iteration, from the first
        np.testing.assert_allclose(scores[np.array(recorded) - 1],
                                   ln_prior - _minus_ln_likelihood(points), rtol=1e-12)
        kept.append(points)
    combined = np.loadtxt(runs / 'combined_params.txt', skiprows=1, ndmin=2)
    np.testing.assert_array_equal(combined, np.concatenate(kept))
    if chains > 1:        # one chain writes no combined trajectory file
        for name in ('combined_traj_par1y.txt', 'combined_traj_noise_par1y.txt'):
            np.testing.assert_allclose(np.loadtxt(runs / name, ndmin=2), _series(combined),
                                       rtol=1e-12, atol=1e-12, err_msg=name)


# ---------------------------------------------------------------------------------------------
# samples.txt names (#858)
# ---------------------------------------------------------------------------------------------

_GAUSSIAN = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
             'parallel_count = 1', 'random_seed = 11', 'output_dir = out', 'verbosity = 0']
_CLASSES = {'mh': 'BasicBayesMCMCAlgorithm', 'pt': 'BasicBayesMCMCAlgorithm',
            'dream': 'DreamAlgorithm', 'p_dream': 'PDreamAlgorithm', 'am': 'Adaptive_MCMC'}


def _sampler(tmp_path, monkeypatch, job_type, lines, half_width=6.0):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'out' / 'Results' / 'Histograms').mkdir(parents=True)
    lines = _GAUSSIAN + ['job_type = %s' % job_type,
                         'uniform_var = g1 %g %g' % (-half_width, half_width),
                         'uniform_var = g2 %g %g' % (-half_width, half_width)] + list(lines)
    cfg = config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))
    return getattr(algorithms, _CLASSES[job_type])(cfg)


def _gaussian_result(pset):
    """-ln of a standard normal in each coordinate, up to its constant, by hand."""
    res = algorithms.Result(pset, {}, pset.name)
    res.out = {}
    res.score = 0.5 * sum(p.value ** 2 for p in pset)
    return res


def _samples(tmp_path):
    with open(tmp_path / 'out' / 'Results' / 'samples.txt') as f:
        rows = [line.rstrip('\n').split('\t') for line in f
                if line.strip() and not line.startswith('#')]
    names = [r[0] for r in rows]
    values = np.array([[float(v) for v in r[1:]] for r in rows])      # ln P, g1, g2
    return names, values


def _by_chain(names, values):
    """``{chain: (iterations, rows)}`` in file order, read with a pattern written here."""
    chains = {}
    for name, row in zip(names, values):
        iteration, chain = re.fullmatch(r'iter(\d+)run(\d+)', name).groups()
        its, rows = chains.setdefault(int(chain), ([], []))
        its.append(int(iteration))
        rows.append(row)
    return {c: (its, np.array(rows)) for c, (its, rows) in chains.items()}


def _check_against_inference_data(tmp_path, alg, chains, half_width=6.0):
    """The bridge's chains are the recorded chains, whole and in recording order, and the
    recorded ln probability is the closed-form posterior of the row's point."""
    built = inference_data.from_pybnf(tmp_path / 'out' / 'Results', variables=alg.variables)
    draws = {len(its) for its, _ in chains.values()}
    assert len(draws) == 1
    assert dict(built.posterior.sizes) == {'chain': len(chains), 'draw': draws.pop()}
    ln_prior = 2 * np.log(1.0 / (2 * half_width))
    for position, chain in enumerate(sorted(chains)):
        _, rows = chains[chain]
        np.testing.assert_array_equal(built.posterior['g1'].values[position], rows[:, 1])
        np.testing.assert_array_equal(built.posterior['g2'].values[position], rows[:, 2])
        np.testing.assert_array_equal(built.sample_stats['lp'].values[position], rows[:, 0])
        np.testing.assert_allclose(rows[:, 0], ln_prior - 0.5 * (rows[:, 1:] ** 2).sum(axis=1),
                                   rtol=1e-12)


@_needs_arviz
@pytest.mark.parametrize('job_type, lines, sampled, burn_in, sample_every, max_iterations', [
    # two replicas at the largest beta (slots 1 and 3 of two ladders of two)
    ('pt', ['population_size = 4', 'reps_per_beta = 2', 'beta = 0.3 1.0', 'exchange_every = 5',
            'step_size = 0.8'], [1, 3], 40, 3, 400),
    # an exchange at every iteration, three betas
    ('pt', ['population_size = 6', 'reps_per_beta = 2', 'beta = 0.1 0.5 1.0',
            'exchange_every = 1', 'step_size = 0.8'], [2, 5], 10, 1, 300),
    ('mh', ['population_size = 3', 'step_size = 0.8'], [0, 1, 2], 40, 3, 300),
    ('p_dream', ['population_size = 5'], [0, 1, 2, 3, 4], 100, 2, 300),
    ('dream', ['population_size = 5', 'n_try = 3'], [0, 1, 2, 3, 4], 50, 2, 200),
])
def test_every_recording_chain_writes_one_row_per_recording_iteration(
        tmp_path, monkeypatch, job_type, lines, sampled, burn_in, sample_every, max_iterations):
    """A row is named ``iter<n>run<c>`` for the chain ``c`` recording it and the iteration
    ``n`` it is recorded on: each recording chain has exactly the iterations after burn_in
    that sample_every divides, in order, and no other chain has any (#858). The bridge builds
    those chains, with every draw."""
    alg = _sampler(tmp_path, monkeypatch, job_type, lines + [
        'burn_in = %d' % burn_in, 'sample_every = %d' % sample_every,
        'max_iterations = %d' % max_iterations])
    _drive(alg, _gaussian_result, order_seed=3)
    if job_type == 'pt':
        assert alg.exchange_accepted > 20             # states moved between replicas
    expected = [n for n in range(burn_in + 1, max_iterations + 1) if n % sample_every == 0]
    chains = _by_chain(*_samples(tmp_path))
    assert sorted(chains) == sampled
    for chain, (iterations, _) in chains.items():
        assert iterations == expected, chain
    _check_against_inference_data(tmp_path, alg, chains)


@_needs_arviz
def test_dream_rows_after_an_outlier_reset_carry_the_recording_chain(tmp_path, monkeypatch):
    """A dream outlier reset gives a chain a copy of a donor's point, which carried the
    donor's name; a row the chain recorded before it accepted a move of its own was labelled
    with the donor's chain (#858). A box 40 times the posterior's width starts some chains far
    out, so resets happen, the last of them on the final burn-in check. Every chain still
    records exactly its own iterations, and the bridge reads five whole chains."""
    burn_in, sample_every, max_iterations = 60, 1, 200
    alg = _sampler(tmp_path, monkeypatch, 'dream', [
        'population_size = 5', 'burn_in = %d' % burn_in, 'sample_every = %d' % sample_every,
        'max_iterations = %d' % max_iterations], half_width=40.0)
    resets = []
    copy_point = alg._copy_current_point

    def counted(source, target):
        resets.append((alg.iteration[target], source, target))
        copy_point(source, target)

    monkeypatch.setattr(alg, '_copy_current_point', counted)
    _drive(alg, _gaussian_result, order_seed=4)
    assert resets, 'no outlier reset happened, so the case under test did not arise'
    expected = list(range(burn_in + 1, max_iterations + 1))
    chains = _by_chain(*_samples(tmp_path))
    assert sorted(chains) == [0, 1, 2, 3, 4]
    for chain, (iterations, _) in chains.items():
        assert iterations == expected, chain
    _check_against_inference_data(tmp_path, alg, chains, half_width=40.0)
