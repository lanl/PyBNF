"""Independent review, round 2, of the sampler-row fixes (#859, #764, #858, #783): of the commit
that made ``Adaptive_MCMC.check_appended_files`` run the checks every sampler makes (#933)
before its own refusal of a backup made before #859.

Written by a reviewer that did not write the change. Two things the author's tests leave open:

* The backup a user can really resume across this fix is one made by ``main`` as it stood
  before the fix (after #933, so it records its file lengths) during burn-in or the adaptive
  window, when no trajectory file exists yet. A backup older than #933, which the fixture this
  commit changed imitates, is always refused in practice: an am run's first checkpoint already
  holds score rows. The author's test of the main-made backup
  (``test_a_backup_made_before_859_is_refused_once_its_trajectories_hold_rows``) calls the
  write methods by hand on the resumed object. Here the backup is written by ``backup()`` at a
  real checkpoint in the adaptive window, resumed, and run on through the barrier to its end.
  Every proposal is rejected until each chain's first rows are out, so those rows can only come
  from the buffers ``prepare_resume`` reshaped, and they must be the trajectory of the point
  each chain held at the checkpoint.
* Which backups are refused, and for which reason, as a table written out by hand from the two
  rules (#933: no record of file lengths and a file holds rows; #859: one-row windows and a
  trajectory file holds rows), with the rule every sampler shares given first.

The oracles do not go through the code under test: the "simulation" is the closed form
``y(t) = v1 + v2 t + v3 t^2`` of the parameters, so a trajectory row is recomputed with numpy
from the parameter row beside it and from the point captured before the backup was written; the
rows a file must hold are counted by hand from ``burn_in``, ``adaptive``, ``sample_every`` and
``max_iterations``; and the outcome of each resume is read from the table, not from the code.

The layout ``_as_saved_by_main`` gives is the one ``main`` at 24193c1b pickles
(``factor = [0] * chains``, ``arr_length = 1``, ``scores`` of shape (chains, 1),
``parameter_index`` (chains, 1, parameters), each trajectory buffer (chains, 1, times) with a
second copy in ``output_run_all``). During the review it was checked against a backup written by
that tree itself, which this commit resumed (no trajectory rows yet) or refused (rows) as the
table below says.
"""
import pickle
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from .context import algorithms, config, data
from pybnf.printing import PybnfError

PARABOLA = 'bngl_files/parabola.bngl'
TIMES = np.arange(5.0)
CENTRE, WIDTH, BOX = 0.4, 0.3, (0.0, 1.0)
CHAINS, BURN_IN, ADAPTIVE, SAMPLE_EVERY, MAX_ITERATIONS = 3, 6, 6, 3, 45
VALID_RANGE = BURN_IN + ADAPTIVE
#: The iterations whose point and trajectory are written, counted by hand: 15, 18, ..., 45.
RECORDED = [n for n in range(VALID_RANGE + 1, MAX_ITERATIONS + 1) if n % SAMPLE_EVERY == 0]


def _series(points):
    points = np.atleast_2d(points)
    return points[:, [0]] + points[:, [1]] * TIMES + points[:, [2]] * TIMES ** 2


def _minus_ln_likelihood(points):
    return 0.5 * (((np.atleast_2d(points) - CENTRE) / WIDTH) ** 2).sum(axis=1)


def _am(tmp_path):
    return algorithms.Adaptive_MCMC(config.Configuration({
        'population_size': CHAINS, 'max_iterations': MAX_ITERATIONS, 'step_size': 0.25,
        'output_hist_every': 100000, 'sample_every': SAMPLE_EVERY, 'burn_in': BURN_IN,
        'adaptive': ADAPTIVE, 'credible_intervals': [68, 95],
        'output_dir': str(tmp_path / 'out') + '/', 'models': {PARABOLA},
        'exp_data': {'bngl_files/par1.exp'}, 'initialization': 'lh',
        PARABOLA: ['bngl_files/par1.exp'], 'fit_type': 'am', 'random_seed': 5,
        'output_trajectory': ['y'],
        ('uniform_var', 'v1__FREE'): list(BOX), ('uniform_var', 'v2__FREE'): list(BOX),
        ('uniform_var', 'v3__FREE'): list(BOX)}))


def _result(pset, hopeless=False):
    """A scored Result of the parabola model's one experiment: column ``y`` is the closed form
    of the proposed point. ``hopeless`` gives it a score no chain accepts (the acceptance
    probability is exp(-1e9)), so the chain stays where it is."""
    point = [pset[v] for v in ('v1__FREE', 'v2__FREE', 'v3__FREE')]
    d = data.Data()
    d.data = d._read_file_lines(['# time y\n'] + [
        '%r %r\n' % (float(t), float(y)) for t, y in zip(TIMES, _series(point)[0])], r'\s+')
    res = algorithms.Result(pset, None, pset.name)
    res.out = {'parabola': {'par1': d}}
    res.score = 1e9 if hopeless else float(_minus_ln_likelihood(point)[0])
    return res


def _drive(alg, queue, until=None, hopeless=False):
    """Hand results back until every chain has finished iteration ``until`` (the jobs still out
    are returned) or, with no ``until``, until the sampler stops ('STOP' is returned)."""
    queue = list(queue)
    while queue:
        if until is not None and min(alg.iteration) >= until:
            return queue
        proposals = alg._record_result_and_decide(_result(queue.pop(0), hopeless))
        if isinstance(proposals, str):
            assert proposals == 'STOP' and until is None
            return 'STOP'
        queue.extend(proposals)
    raise AssertionError('the job pool ran dry before the sampler got there')


def _as_saved_by_main(am):
    """Give ``am`` the buffers a backup written by ``main`` before #859 holds, keeping what is
    in them."""
    n = len(am.variables)
    am.factor, am.arr_length = [0] * am.num_parallel, 1
    am.scores = np.array(am.scores, dtype=float).reshape(am.num_parallel, 1)
    am.parameter_index = np.array(am.parameter_index, dtype=float).reshape(am.num_parallel, 1, n)
    am.output_run_current = {key: np.array(rows).reshape(am.num_parallel, 1, -1)
                             for key, rows in am.output_run_current.items()}
    am.output_run_all = {key: np.zeros_like(rows) for key, rows in am.output_run_current.items()}
    am.output_run_noise_all = {}


def _runs(tmp_path):
    return tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs'


def _files(folder):
    return {str(p.relative_to(folder)): p.read_bytes()
            for p in sorted(folder.rglob('*')) if p.is_file()}


@pytest.mark.bionetgen
def test_a_backup_main_made_before_sampling_resumes_with_the_trajectory_it_held(tmp_path):
    """A backup with main's one-row windows, taken in the adaptive window: no trajectory file
    yet, file lengths recorded. Resumed, with every proposal rejected until each chain's first
    rows are out, each chain's first trajectory rows are the closed form of the point it held
    at the checkpoint -- the trajectory that was in the backup's (chains, 1, times) buffer --
    and its first post-adaptive parameter rows are that point. Then, run to the end, row j of
    each trajectory file is the closed form of row j of the post-adaptive parameter rows, with
    one row per recorded iteration and no all-zero row."""
    from pybnf.pybnf import _load_resumed_algorithm
    am = _am(tmp_path)
    pending = _drive(am, am.start_run(), until=VALID_RANGE - 1)
    assert max(am.iteration) < RECORDED[0]
    runs = _runs(tmp_path)
    assert not list(runs.glob('traj_*'))
    held = np.array(am.current_param_set, dtype=float)       # each chain's point, read here
    assert len(np.unique(held, axis=0)) == CHAINS            # so a row of another chain shows
    _as_saved_by_main(am)
    am.backup(pending)

    alg, pending, _config = _load_resumed_algorithm(tmp_path / 'out' / 'alg_backup.bp',
                                                    SimpleNamespace(resume=0))
    assert 'factor' not in vars(alg) and 'output_run_all' not in vars(alg)
    pending = _drive(alg, pending, until=RECORDED[0] + 1, hopeless=True)
    for chain in range(CHAINS):
        rows = np.loadtxt(runs / ('traj_par1y_chain_%d.txt' % chain), ndmin=2)
        points = np.loadtxt(runs / ('params_%d.txt' % chain), skiprows=1, ndmin=2)
        assert 1 <= len(rows) <= 2 and rows.shape[1] == len(TIMES)
        np.testing.assert_allclose(rows, np.tile(_series(held[chain]), (len(rows), 1)),
                                   rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(points[-len(rows):],
                                   np.tile(held[chain], (len(rows), 1)), rtol=1e-12)

    assert _drive(alg, pending) == 'STOP'
    assert alg.iteration == [MAX_ITERATIONS] * CHAINS
    for chain in range(CHAINS):
        points = np.loadtxt(runs / ('params_%d.txt' % chain), skiprows=1,
                            ndmin=2)[-len(RECORDED):]
        rows = np.loadtxt(runs / ('traj_par1y_chain_%d.txt' % chain), ndmin=2)
        assert rows.shape == (len(RECORDED), len(TIMES))
        assert not (rows == 0).all(axis=1).any()
        np.testing.assert_allclose(rows, _series(points), rtol=1e-12, atol=1e-12)
        assert len(np.unique(points, axis=0)) > 3            # the chain moved, so a shift shows
        scores = np.loadtxt(runs / ('scores_%d.txt' % chain))
        assert len(scores) == MAX_ITERATIONS                 # one per iteration, none twice
        # ln prior of a unit box is 0, so the score row is the closed-form ln likelihood
        np.testing.assert_allclose(scores[np.array(RECORDED) - 1],
                                   -_minus_ln_likelihood(points), rtol=1e-12)


_NO_RECORD = 'Backup has no record of the length of '
_BEFORE_859 = 'Backup predates the fix of the am trajectory rows (#859), and traj_par1y_chain_0.txt'
_SHORTER = ' is shorter than at the checkpoint being resumed'


@pytest.mark.bionetgen
@pytest.mark.parametrize('lengths_recorded, one_row_windows, trajectory_rows, cut, refusal', [
    # A backup this PyBNF made: resumed wherever it stopped.
    (True, False, False, False, None),
    (True, False, True, False, None),
    # One main made before #859: resumed until its trajectory files hold rows, then refused.
    (True, True, False, False, None),
    (True, True, True, False, _BEFORE_859),
    # One older than #933. Its score files hold rows from the first checkpoint on, so it is
    # refused either way, and for the reason that covers every file it wrote, which comes
    # first even where the #859 reason holds too.
    (False, True, False, False, _NO_RECORD),
    (False, True, True, False, _NO_RECORD),
    # A file cut short since the checkpoint: again the check every sampler makes comes first.
    (True, True, True, True, _SHORTER),
    (True, False, True, True, _SHORTER),
])
def test_which_am_backups_are_refused_and_why(tmp_path, lengths_recorded, one_row_windows,
                                              trajectory_rows, cut, refusal):
    """The table above, written from the two rules and not read off the code. A refusal changes
    no file; a backup that is not refused continues with buffers of the shape this class
    uses."""
    from pybnf.pybnf import _load_resumed_algorithm, _continue_resumed_algorithm
    am = _am(tmp_path)
    stop = RECORDED[1] if trajectory_rows else VALID_RANGE - 1
    pending = _drive(am, am.start_run(), until=stop)
    runs = _runs(tmp_path)
    written = sorted(p.name for p in runs.glob('traj_*') if p.stat().st_size)
    assert written == (['traj_par1y_chain_%d.txt' % c for c in range(CHAINS)]
                       if trajectory_rows else [])
    assert all((runs / ('scores_%d.txt' % c)).stat().st_size for c in range(CHAINS))
    if one_row_windows:
        _as_saved_by_main(am)
    am.backup(pending)
    backup = tmp_path / 'out' / 'alg_backup.bp'
    if not lengths_recorded:
        del am._appended_file_sizes
        with open(backup, 'wb') as f:
            pickle.dump((am, pending), f)
    if cut:
        scores = runs / 'scores_0.txt'
        scores.write_text(''.join(scores.read_text().splitlines(keepends=True)[:-1]))
    before = _files(tmp_path / 'out')

    if refusal is None:
        alg, _pending, _config = _load_resumed_algorithm(backup, SimpleNamespace(resume=0),
                                                         continue_now=False)
        assert _files(tmp_path / 'out') == before
        _continue_resumed_algorithm(alg, SimpleNamespace(resume=0), _pending)
        assert 'factor' not in vars(alg)
        assert alg.scores.shape == (CHAINS,)
        assert alg.parameter_index.shape == (CHAINS, len(alg.variables))
        assert {k: v.shape for k, v in alg.output_run_current.items()} == {
            'par1y': (CHAINS, len(TIMES))}
        return
    with pytest.raises(PybnfError) as info:
        _load_resumed_algorithm(backup, SimpleNamespace(resume=0), continue_now=False)
    assert refusal in info.value.log_message, info.value.log_message
    with open(backup, 'rb') as f:                    # and at the gate main passes next
        alg, _pending = pickle.load(f)
    with pytest.raises(PybnfError) as info:
        _continue_resumed_algorithm(alg, SimpleNamespace(resume=0), _pending)
    assert refusal in info.value.log_message, info.value.log_message
    assert _files(tmp_path / 'out') == before
    assert Path(backup).is_file()
