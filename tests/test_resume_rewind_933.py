"""A sampler run resumed with -r records each iteration once (#933).

A resumed run starts again from its last checkpoint. The rows the first run appended after that
checkpoint used to stay in samples.txt and the files kept beside it, and the resumed run then
appended its own rows for the same iterations, so those iterations were counted twice. Each
checkpoint now records how long those files are, and a resume cuts them back to it.

The oracle does not go through the rewind: a run of M iterations resumed with -r N must end with
as many rows in each file as one uninterrupted run of M + N iterations.
"""
import os
import pickle
from pathlib import Path

import pytest

from . import lwf_harness as L
from .context import printing

# Every test here runs objective = expression, which compiles its math with the optional petab
# extra; the dependency-floors CI leg has no petab.
pytestmark = pytest.mark.petab

_EXTRA = {'mh': ['step_size = 0.5'], 'pt': ['beta_range = 0.5 1', 'exchange_every = 3'],
          'dream': [], 'p_dream': [], 'am': ['adaptive = 10']}


def _conf(job_type, max_iterations, backup_every=7):
    return ['edition = 2', 'objective = expression',
            'expression = 0.5*((x - 1)/0.5)^2 + 0.5*((y - 3)/0.5)^2',
            'job_type = %s' % job_type, 'uniform_var = x -5 5', 'uniform_var = y -5 10',
            'max_iterations = %d' % max_iterations, 'burn_in = 30', 'sample_every = 2',
            'population_size = 4', 'random_seed = 1', 'output_dir = out',
            'backup_every = %d' % backup_every, 'verbosity = 0'] + _EXTRA[job_type]


def _run(monkeypatch, folder, lines, *flags, overwrite=True):
    folder.mkdir(exist_ok=True)
    (folder / 'fit.conf').write_text('\n'.join(lines) + '\n')
    return L.run_main(monkeypatch, folder, folder / 'fit.conf', *flags, overwrite=overwrite)


def _rows(folder):
    """Data rows in every file a sampler appends to, by file name."""
    results = folder / 'out' / 'Results'
    files = [results / 'samples.txt', results / 'diagnostics.txt']
    files += sorted((results / 'A_MCMC' / 'Runs').glob('*.txt'))
    counts = {}
    for path in files:
        if path.is_file():
            with open(path) as f:
                counts[path.name] = sum(1 for line in f if line.strip() and not line.startswith('#'))
    return counts


@pytest.mark.parametrize('job_type', sorted(_EXTRA))
def test_a_finished_run_resumed_with_more_iterations_records_each_once(
        tmp_path, monkeypatch, job_type):
    resumed, straight = tmp_path / 'resumed', tmp_path / 'straight'
    assert _run(monkeypatch, resumed, _conf(job_type, 100)) == 0
    assert _run(monkeypatch, resumed, _conf(job_type, 100), '-r', '40', overwrite=False) == 0
    assert _run(monkeypatch, straight, _conf(job_type, 140)) == 0
    expected = _rows(straight)
    assert expected['samples.txt'] > 0
    assert _rows(resumed) == expected


@pytest.mark.parametrize('job_type', ['mh', 'am'])
def test_an_interrupted_run_resumed_records_each_iteration_once(tmp_path, monkeypatch, job_type):
    """An interruption after the last checkpoint leaves rows past it, as a finished run does.
    Renaming the finished backup back to alg_backup.bp is that state: resumed, the run must
    end where an uninterrupted one does."""
    resumed, straight = tmp_path / 'resumed', tmp_path / 'straight'
    assert _run(monkeypatch, resumed, _conf(job_type, 100)) == 0
    out = resumed / 'out'
    os.replace(out / 'alg_finished.bp', out / 'alg_backup.bp')
    assert _run(monkeypatch, resumed, _conf(job_type, 100), '-r', '0', overwrite=False) == 0
    assert _run(monkeypatch, straight, _conf(job_type, 100)) == 0
    assert _rows(resumed) == _rows(straight)


def _finished(tmp_path, monkeypatch, job_type='mh'):
    assert _run(monkeypatch, tmp_path, _conf(job_type, 100)) == 0
    path = tmp_path / 'out' / 'alg_finished.bp'
    with open(path, 'rb') as f:
        alg, _ = pickle.load(f)
    return alg, path


def test_a_file_shorter_than_at_the_checkpoint_is_refused(tmp_path, monkeypatch):
    alg, _ = _finished(tmp_path, monkeypatch)
    samples = Path(alg.samples_file)
    samples.write_text(samples.read_text()[:alg._appended_file_sizes[str(samples)] - 10])
    with pytest.raises(printing.PybnfError) as info:
        alg.rewind_appended_files()
    assert 'samples.txt' in info.value.message and 'bytes now' in info.value.message


def test_a_file_gone_since_the_checkpoint_is_refused(tmp_path, monkeypatch):
    alg, _ = _finished(tmp_path, monkeypatch)
    os.remove(alg.samples_file)
    with pytest.raises(printing.PybnfError) as info:
        alg.rewind_appended_files()
    assert 'samples.txt is missing' in info.value.message


def test_a_file_made_after_the_checkpoint_is_removed(tmp_path, monkeypatch):
    alg, _ = _finished(tmp_path, monkeypatch, 'am')
    late = Path(alg.config.config['output_dir']) / 'Results' / 'A_MCMC' / 'Runs' / 'late.txt'
    late.write_text('1\n')
    alg.rewind_appended_files()
    assert not late.exists()


def test_a_backup_without_the_lengths_is_refused_when_its_files_hold_rows(tmp_path, monkeypatch):
    """A backup saved before #933 cannot say where its checkpoint was in the files."""
    alg, _ = _finished(tmp_path, monkeypatch)
    del alg._appended_file_sizes
    with pytest.raises(printing.PybnfError) as info:
        alg.rewind_appended_files()
    assert 'older PyBNF' in info.value.message and 'samples.txt' in info.value.message
    # The rows to remove by hand are those after the checkpoint, so it is located.
    iterations = sorted(set(alg.iteration))
    assert len(iterations) > 1
    assert ('the chains were on iterations %s and %d.' % (', '.join(map(str, iterations[:-1])),
                                                          iterations[-1])) in info.value.message


def test_a_backup_without_the_lengths_resumes_when_no_file_has_a_row(tmp_path, monkeypatch):
    alg, _ = _finished(tmp_path, monkeypatch)
    del alg._appended_file_sizes
    for path in alg._appended_files():
        if os.path.exists(path):
            os.remove(path)
    alg.rewind_appended_files()


@pytest.mark.parametrize('job_type', ['mh', 'am'])
def test_a_backup_without_the_lengths_resumes_when_its_files_hold_only_headers(
        tmp_path, monkeypatch, job_type):
    """A run saved just after it started, by an older PyBNF, has written headers and no rows.
    am's params_<chain>.txt opens with a line of names that is not marked by #."""
    alg, _ = _finished(tmp_path, monkeypatch, job_type)
    del alg._appended_file_sizes
    headers = 0
    for path in alg._appended_files():
        if not os.path.exists(path):
            continue
        with open(path) as f:
            lines = f.readlines()
        if Path(path).name.startswith('params_'):
            keep = lines[:1]
        else:
            keep = [line for line in lines if line.startswith('#')]
        headers += len(keep)
        with open(path, 'w') as f:
            f.writelines(keep)
    assert headers > 0
    alg.rewind_appended_files()


def test_a_refused_resume_leaves_the_files_as_they_were(tmp_path, monkeypatch, capsys):
    """The run's own refusals come before the rewind, so a resume refused for its settings
    does not cut the files."""
    alg, path = _finished(tmp_path, monkeypatch)
    # A burn_in past the resumed run's end: it could record no draw, and is refused (#921).
    alg.config.config['burn_in'] = 1000
    with open(path, 'wb') as f:
        pickle.dump((alg, []), f)
    sizes = {p: os.path.getsize(p) for p in alg._appended_files() if os.path.exists(p)}
    assert sizes != alg._appended_file_sizes      # rows past the checkpoint, to be cut
    code = _run(monkeypatch, tmp_path, _conf('mh', 100), '-r', '10', overwrite=False)
    assert code == 1 and 'burn_in' in capsys.readouterr().out
    assert {p: os.path.getsize(p) for p in sizes} == sizes


def test_the_checks_at_load_change_nothing(tmp_path, monkeypatch):
    """check_appended_files refuses what the rewind would; it cuts nothing itself."""
    alg, _ = _finished(tmp_path, monkeypatch)
    before = Path(alg.samples_file).read_bytes()
    alg.check_appended_files()
    assert Path(alg.samples_file).read_bytes() == before
    alg.rewind_appended_files()
    assert len(Path(alg.samples_file).read_bytes()) < len(before)


# An optimizer's bootstrap (#933, found in review) ---------------------------------------------

_LINE = [(0, 1), (1, 3), (2, 5), (3, 7)]


def _bootstrap_conf(folder):
    data = folder / 'line.exp'
    data.write_text('# x\ty\n' + ''.join('%d\t%d\n' % row for row in _LINE))
    return ['edition = 2', 'objective = expression', 'expression = 0.5*(y - (m*x + b))^2',
            'data = %s' % data, 'job_type = de', 'uniform_var = m -5 5', 'uniform_var = b -5 5',
            'population_size = 5', 'max_iterations = 3', 'bootstrap = 3', 'backup_every = 1',
            'output_dir = out', 'random_seed = 1', 'verbosity = 0']


def _bootstrap_rows(folder):
    return (folder / 'out' / 'Results' / 'bootstrapped_parameter_sets.txt').read_text().splitlines()


def test_a_bootstrap_resumed_between_replicates_writes_each_replicate_once(tmp_path, monkeypatch):
    """Stopped at replicate 1's first result, before replicate 1 has made a checkpoint, the
    run's backup is replicate 0's last one, made before replicate 0's row was written. The
    resumed run finishes replicate 0 again and writes its row: before the fix, a second time,
    with a second header. The oracle is an uninterrupted run with the same seed."""
    from pybnf.algorithms import base
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    straight.mkdir()
    assert _run(monkeypatch, straight, _bootstrap_conf(straight)) == 0
    expected = _bootstrap_rows(straight)
    assert [row.split()[0] for row in expected[1:]] == ['bootstrap_run_%d' % i for i in range(3)]

    record = base.Algorithm._record_result_and_decide

    def interrupted(self, res):
        if self.bootstrap_number == 1:
            raise KeyboardInterrupt
        return record(self, res)
    resumed.mkdir()
    with monkeypatch.context() as m:
        m.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
        assert _run(m, resumed, _bootstrap_conf(resumed)) == 1
    assert [row.split()[0] for row in _bootstrap_rows(resumed)[1:]] == ['bootstrap_run_0']
    assert _run(monkeypatch, resumed, _bootstrap_conf(resumed), '-r', '0', overwrite=False) == 0
    assert _bootstrap_rows(resumed) == expected


def test_an_older_bootstrap_backup_resumes_when_no_row_is_past_its_replicate(tmp_path,
                                                                            monkeypatch):
    """A backup saved before #933 records no lengths, but a replicate's checkpoint always comes
    after the rows of the replicates before it. Saved partway through replicate 2, with rows 0
    and 1 written, it resumes to the uninterrupted run's file (found in review)."""
    from pybnf.algorithms import base
    straight, resumed = tmp_path / 'straight', tmp_path / 'resumed'
    straight.mkdir()
    assert _run(monkeypatch, straight, _bootstrap_conf(straight)) == 0
    record = base.Algorithm._record_result_and_decide
    seen = {'n': 0}

    def interrupted(self, res):
        if self.bootstrap_number == 2:
            seen['n'] += 1
            if seen['n'] == 8:
                raise KeyboardInterrupt
        return record(self, res)
    resumed.mkdir()
    with monkeypatch.context() as m:
        m.setattr(base.Algorithm, '_record_result_and_decide', interrupted)
        assert _run(m, resumed, _bootstrap_conf(resumed)) == 1
    backup = resumed / 'out' / 'alg_backup.bp'
    with open(backup, 'rb') as f:
        alg, pending = pickle.load(f)
    assert alg.bootstrap_number == 2
    del alg._appended_file_sizes                      # as a backup saved before #933
    with open(backup, 'wb') as f:
        pickle.dump((alg, pending), f)
    assert _run(monkeypatch, resumed, _bootstrap_conf(resumed), '-r', '0', overwrite=False) == 0
    assert _bootstrap_rows(resumed) == _bootstrap_rows(straight)


def test_an_older_bootstrap_backup_is_refused_when_a_row_is_past_its_replicate(tmp_path,
                                                                             monkeypatch):
    """Rows of the backup's own replicate or a later one were written after its checkpoint."""
    assert _run(monkeypatch, tmp_path, _bootstrap_conf(tmp_path)) == 0
    finished = tmp_path / 'out' / 'alg_finished.bp'
    with open(finished, 'rb') as f:
        alg, _ = pickle.load(f)
    del alg._appended_file_sizes
    alg.bootstrap_number = 1                           # rows 1 and 2 are past it
    with pytest.raises(printing.PybnfError) as info:
        alg.check_appended_files()
    assert 'older PyBNF' in info.value.message
    assert 'bootstrapped_parameter_sets.txt' in info.value.message
