"""Independent review (third) of #933, of e62d041a, which removed the #990 note that a run
resumed from an am backup made before #990 printed about experiments recorded for the first
time. The claim: such a backup is also older than #933, so it is refused when its files hold
rows, and with no rows every experiment's files start together. Cases the author's test, which
uses the parabola model's single experiment, does not reach:

* The note's own case: an edition-1 mutant, which a backup made before #990 did not record,
  beside an experiment whose file already holds rows. Refused at both gates a resume passes
  through, ``_load_resumed_algorithm`` and ``_continue_resumed_algorithm``, before
  ``prepare_resume`` runs, and changing no file.
* With no rows, the mutant's file and the other experiment's start at the same iteration and
  line up row for row. The oracle is the values fed in by hand, not the code's own output.
* A real am run's first checkpoint already holds rows (every chain's scores_*.txt), so a backup
  saved by an older PyBNF is refused wherever its run stopped: the no-rows case of the second
  point arises only from a backup made by hand.
"""
import pickle
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pybnf import algorithms, data
from pybnf.printing import PybnfError

from . import lwf_harness as L

_BNGL = Path(__file__).parent / 'bngl_files'
_MAX_ITERATIONS, _BURN_IN, _ADAPTIVE = 12, 2, 2


def _parabola_with_mutant(tmp_path, monkeypatch):
    """An edition-1 am over the parabola model and a mutant ``_mutant``: experiments ``par1``
    and ``par1_mutant``, both recording ``y``. One chain."""
    from pybnf.parse import load_config
    for name in ('parabola.bngl', 'par1.exp', 'par1_mutant.exp'):
        shutil.copy(_BNGL / name, tmp_path / name)
    (tmp_path / 'am.conf').write_text('\n'.join([
        'model = parabola.bngl : par1.exp',
        'mutant = parabola _mutant v2__FREE+2 : par1_mutant.exp',
        'fit_type = am', 'objfunc = chi_sq', 'output_dir = out',
        'uniform_var = v1__FREE 0 10', 'uniform_var = v2__FREE 0 10',
        'uniform_var = v3__FREE 0 10', 'output_trajectory = y', 'population_size = 1',
        'max_iterations = %d' % _MAX_ITERATIONS, 'burn_in = %d' % _BURN_IN,
        'adaptive = %d' % _ADAPTIVE, 'sample_every = 1', 'backup_every = 1']) + '\n')
    monkeypatch.chdir(tmp_path)
    am = algorithms.Adaptive_MCMC(load_config(str(tmp_path / 'am.conf')))
    assert am.trajectory_suffixes == {'parabola': ['par1', 'par1_mutant']}
    return am


def _as_made_before_990(am):
    """What a backup made before #990, and so before #933 and #859, held: trajectory buffers
    keyed by the action suffixes of ``time_length`` (kept as ``self.time``, 21 output times for
    par1), none for the mutant, no ``trajectory_suffixes`` and no record of file lengths; and
    the one-row windows #859 removed, with a window index ``factor``, score and point buffers
    one row deep, and a second trajectory buffer ``output_run_all``."""
    del am.trajectory_suffixes
    am.time = {'par1': 20}
    am.factor, am.arr_length = [0], 1
    am.scores = np.zeros((1, 1))
    am.parameter_index = np.zeros((1, 1, len(am.variables)))
    am.output_run_current = {'par1y': np.zeros((1, 1, 21))}
    am.output_run_all = {'par1y': np.zeros((1, 1, 21))}
    am.output_run_noise_all = {}
    assert '_appended_file_sizes' not in vars(am)


def _files(folder):
    return {str(p.relative_to(folder)): p.read_bytes()
            for p in sorted(folder.rglob('*')) if p.is_file()}


@pytest.mark.bionetgen
@pytest.mark.parametrize('gate', ['load', 'continue'])
def test_the_case_the_990_note_was_for_is_refused_before_prepare_resume(tmp_path, monkeypatch,
                                                                        capsys, gate):
    """par1's file holds the rows a run made before #990 wrote; par1_mutant has none, because
    that run did not record it. This is the case the note described. Refused through either
    gate, with ``prepare_resume`` not reached (``trajectory_suffixes`` still unresolved) and no
    file changed. ``main`` passes both gates: it loads with ``continue_now=False`` and calls
    ``_continue_resumed_algorithm`` once the cluster is up."""
    from pybnf.pybnf import _load_resumed_algorithm, _continue_resumed_algorithm
    am = _parabola_with_mutant(tmp_path, monkeypatch)
    pending = am.start_run()
    _as_made_before_990(am)
    runs = tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs'
    np.savetxt(runs / 'traj_par1y_chain_0.txt', np.tile(np.arange(21.0), (5, 1)))
    backup = tmp_path / 'out' / 'alg_backup.bp'
    with open(backup, 'wb') as f:
        pickle.dump((am, pending), f)
    before = _files(tmp_path / 'out')
    capsys.readouterr()
    with pytest.raises(PybnfError) as info:
        if gate == 'load':
            _load_resumed_algorithm(backup, SimpleNamespace(resume=0), continue_now=False)
        else:
            with open(backup, 'rb') as f:
                alg, _pending = pickle.load(f)
            try:
                _continue_resumed_algorithm(alg, SimpleNamespace(resume=0), _pending)
            finally:
                assert 'trajectory_suffixes' not in vars(alg)    # prepare_resume did not run
    assert info.value.log_message == (
        'Backup has no record of the length of %s at its checkpoint'
        % Path('out', 'Results', 'A_MCMC', 'Runs', 'traj_par1y_chain_0.txt'))
    assert ('did not record the length of traj_par1y_chain_0.txt at its last checkpoint'
            in info.value.message)
    assert 'Note:' not in capsys.readouterr().out
    assert _files(tmp_path / 'out') == before


def _y(value):
    d = data.Data()
    d.data = d._read_file_lines(['# time y\n'] + ['%d %r\n' % (t, value) for t in range(21)],
                                r'\s+')
    return d


@pytest.mark.bionetgen
def test_with_no_rows_the_newly_recorded_experiment_starts_with_the_others(tmp_path,
                                                                          monkeypatch):
    """Resumed with no rows yet, the run records par1_mutant, which the backup did not, from
    the same iteration as par1. The n-th simulation gives y = n in par1 and y = n + 1000 in
    par1_mutant, so the two files line up row for row exactly when each mutant row is its par1
    row plus 1000. One row per iteration count after burn_in + adaptive up to max_iterations,
    at sample_every = 1, and no all-zero row at the top: the backup predates #859, and its
    trajectory files are empty, so it is moved to the buffers that fix uses (#859)."""
    from pybnf.pybnf import _load_resumed_algorithm
    am = _parabola_with_mutant(tmp_path, monkeypatch)
    pending = am.start_run()
    _as_made_before_990(am)
    backup = tmp_path / 'out' / 'alg_backup.bp'
    with open(backup, 'wb') as f:
        pickle.dump((am, pending), f)
    alg, pending, _config = _load_resumed_algorithm(backup, SimpleNamespace(resume=0))
    assert alg.trajectory_suffixes == {'parabola': ['par1', 'par1_mutant']}

    n, psets = 0, list(pending)
    while psets != 'STOP':
        assert psets, 'the chain stopped asking for simulations before the run ended'
        following = []
        for ps in psets:
            n += 1
            res = algorithms.Result(ps, None, ps.name)
            res.out = {'parabola': {'par1': _y(float(n)), 'par1_mutant': _y(n + 1000.0)}}
            res.score = 1.0
            following = alg.got_result(res)
        psets = following
    runs = tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs'
    par1 = np.loadtxt(runs / 'traj_par1y_chain_0.txt', ndmin=2)
    mutant = np.loadtxt(runs / 'traj_par1_mutanty_chain_0.txt', ndmin=2)
    rows = len(range(_BURN_IN + _ADAPTIVE + 1, _MAX_ITERATIONS + 1))
    assert 'factor' not in vars(alg) and 'output_run_all' not in vars(alg)
    assert par1.shape == mutant.shape == (rows, 21)
    np.testing.assert_array_equal(mutant, par1 + 1000)
    assert set(par1[:, 0]) <= set(range(1, n + 1))
    assert (par1 == par1[:, :1]).all()


def _expression_am(backup_every):
    return ['edition = 2', 'objective = expression',
            'expression = 0.5*((x - 1)/0.5)^2 + 0.5*((y - 3)/0.5)^2', 'job_type = am',
            'uniform_var = x -5 5', 'uniform_var = y -5 10', 'max_iterations = 60',
            'burn_in = 30', 'adaptive = 10', 'sample_every = 2', 'population_size = 4',
            'random_seed = 1', 'output_dir = out', 'backup_every = %d' % backup_every,
            'verbosity = 0']


@pytest.mark.petab   # objective = expression compiles its math with the petab extra
def test_an_older_am_backup_is_refused_even_from_the_runs_first_checkpoint(tmp_path,
                                                                          monkeypatch, capsys):
    """The run loop's first checkpoint comes once every chain has reported (backup_every *
    population_size results), and by then each chain has written its scores_*.txt row. So a
    backup saved there by a PyBNF older than #933 is refused, and no real am backup from an
    older PyBNF reaches ``prepare_resume``. Through ``main``: stopped as it takes the result
    after its first checkpoint, the backup's length record is removed, and ``-r 0`` is
    refused, changing nothing."""
    from pybnf.algorithms import base
    (tmp_path / 'fit.conf').write_text('\n'.join(_expression_am(1)) + '\n')
    record = base.Algorithm._record_result_and_decide
    seen = [0]

    def interrupted(self, res):
        seen[0] += 1
        if seen[0] == 5:                     # the first checkpoint was taken before this one
            raise KeyboardInterrupt
        return record(self, res)
    with monkeypatch.context() as m:
        m.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
        assert L.run_main(m, tmp_path, tmp_path / 'fit.conf') == 1
    backup = tmp_path / 'out' / 'alg_backup.bp'
    with open(backup, 'rb') as f:
        alg, pending = pickle.load(f)
    # The first checkpoint: some chain has finished one iteration (chains need not be level,
    # since a proposal that leaves the box is rejected without waiting for a simulation).
    assert min(alg.iteration) == 1, alg.iteration
    del alg._appended_file_sizes                      # as a backup saved before #933
    with open(backup, 'wb') as f:
        pickle.dump((alg, pending), f)
    before = _files(tmp_path / 'out')
    capsys.readouterr()
    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'fit.conf', '-r', '0',
                      overwrite=False) == 1
    said = capsys.readouterr().out
    assert ('did not record the length of scores_0.txt, scores_1.txt, scores_2.txt and '
            'scores_3.txt at its last checkpoint') in said
    assert _files(tmp_path / 'out') == before
