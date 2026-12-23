"""Independent review of the iterations ``-r N`` adds.

``test_resume_added_iterations`` checks which iterations an extended run reaches. These check
what it wrote, against the same run made in one piece, which goes through no resume code. They
also check a refused extension, and a checkpoint with two equal candidates.
"""
import pytest

from .test_resume_added_iterations import _conf, _last_iteration, _numbers, _run


def _written(folder, job_type):
    """The results that hold the run's draws or parameter sets, with rows in a fixed order."""
    results = folder / 'out' / 'Results'
    if job_type in ('de', 'cmaes'):
        return {'final': (results / 'sorted_params_final.txt').read_text()}
    files = {'samples.txt': sorted((results / 'samples.txt').read_text().splitlines())}
    files.update((p.name, p.read_text()) for p in (results / 'A_MCMC' / 'Runs').glob('*.txt'))
    return files


@pytest.mark.parametrize('job_type', ['mh', 'pt', 'am', 'dream', 'de', 'cmaes'])
def test_a_run_extended_twice_and_stopped_writes_what_one_run_writes(
        tmp_path, monkeypatch, job_type):
    """12 iterations, ``-r 2`` to its end, ``-r 2`` stopped by Ctrl-C at its third result, and
    ``-r``: the draws (for am also its per-chain and combined files) or the final table are those
    of a run of 16, to the last digit. None of the extensions writes a checkpoint of its own."""
    parts, whole = tmp_path / 'parts', tmp_path / 'whole'
    lines = _conf(job_type, 12)
    assert _run(monkeypatch, parts, lines)[0] == 0
    code, ran, checkpoints = _run(monkeypatch, parts, lines, '-r', '2')
    assert code == 0 and checkpoints == 0
    third = sorted(ran, key=_numbers)[2]
    code, _, checkpoints = _run(monkeypatch, parts, lines, '-r', '2', interrupt=third)
    assert code == 1 and checkpoints == 0
    assert _run(monkeypatch, parts, lines, '-r')[0] == 0
    assert _run(monkeypatch, whole, _conf(job_type, 16))[0] == 0
    assert _written(parts, job_type) == _written(whole, job_type)


@pytest.mark.parametrize('job_type', ['mh', 'am'])
def test_a_refused_extension_leaves_the_draws_of_the_finished_run(tmp_path, monkeypatch, job_type):
    """The run is finished, with draws after its last checkpoint. ``-r 2`` cannot save the
    extended run, says so, and does not start: the draws of the finished run are to be there."""
    lines = _conf(job_type, 12)
    assert _run(monkeypatch, tmp_path, lines)[0] == 0
    before = _written(tmp_path, job_type)
    (tmp_path / 'out' / 'alg_backup_temp.bp').mkdir()        # opening it raises an OSError
    code, ran, _ = _run(monkeypatch, tmp_path, lines, '-r', '2')
    assert code == 1 and ran == []
    assert _written(tmp_path, job_type) == before


def test_two_pending_candidates_with_equal_values_are_both_resumed(tmp_path, monkeypatch):
    """With this seed two candidates of the last ``de`` generation have the same values. The
    checkpoint before it is to hold all 10, or that generation never ends and ``-r 8`` stops
    there, short of its 8 iterations, with exit code 0."""
    lines = [line for line in _conf('de', 12, 'uniform_var = z -5 10', 'random_seed = 7',
                                    backup_every=1, population_size=10)
             if line != 'random_seed = 1']
    target = {'x': 1, 'y': 2, 'z': 3}

    def score(pset):
        return sum((pset[name] - value) ** 2 for name, value in target.items())
    code, ran, _ = _run(monkeypatch, tmp_path, lines, score=score)
    assert code == 0 and _last_iteration(tmp_path, ran) == 11
    code, ran, _ = _run(monkeypatch, tmp_path, lines, '-r', '8', score=score)
    assert code == 0
    assert sorted(set(_numbers(name)[0] for name in ran)) == list(range(11, 20))
    assert len(ran) == 9 * 10
