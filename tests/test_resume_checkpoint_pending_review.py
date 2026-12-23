"""Independent review of the PSets a checkpoint keeps: all of them, each once, in the order they went
out. Results come back in the order the jobs were submitted, so a run stopped after a checkpoint and
finished with ``-r`` is to write what the same run writes when nothing stops it, also for the methods
whose next proposal depends on which result came last."""
import pytest

from pybnf.algorithms.base import Algorithm
from pybnf.algorithms.optimizers import cmaes

from .test_resume_added_iterations import _conf, _rosenbrock, _run


def _in_turn(name):
    return 0            # the sort in _run is stable, so the results keep their order


def _stopped_and_whole(tmp_path, monkeypatch, lines, score):
    """The final tables of a run stopped at the result of its seventh-last job (the last ones are
    still out when ade and pso stop) and resumed, and of one run."""
    code, ran, checkpoints = _run(monkeypatch, tmp_path / 'whole', lines, score=score, order=_in_turn)
    assert code == 0 and checkpoints > 0
    code, _, checkpoints = _run(monkeypatch, tmp_path / 'parts', lines, score=score, order=_in_turn,
                                interrupt=ran[-7])
    assert code == 1 and checkpoints > 0
    assert _run(monkeypatch, tmp_path / 'parts', lines, '-r', score=score, order=_in_turn)[0] == 0
    return [(tmp_path / part / 'out' / 'Results' / 'sorted_params_final.txt').read_text()
            for part in ('parts', 'whole')]


@pytest.mark.parametrize('job_type', ['ade', 'pso', 'sa'])
def test_a_resumed_run_submits_the_pending_psets_in_their_order(tmp_path, monkeypatch, job_type):
    parts, whole = _stopped_and_whole(
        tmp_path, monkeypatch, _conf(job_type, 8, backup_every=5), _rosenbrock)
    assert parts == whole


def test_every_repeated_draw_of_a_cmaes_candidate_is_resumed(tmp_path, monkeypatch):
    """For a stochastic model, cmaes simulates one candidate several times: PSets with equal values
    and other replicate offsets. Three draws here, as once the noise has called for them."""
    monkeypatch.setattr(Algorithm, '_replicates_would_differ', lambda self: True)
    monkeypatch.setattr(cmaes.RankChangeNoise, 'evaluations', lambda self: 3)

    def score(pset):
        return _rosenbrock(pset) + pset.replicate_offset
    lines = _conf('cmaes', 4, 'best_fit_candidates = 1', backup_every=1)
    parts, whole = _stopped_and_whole(tmp_path, monkeypatch, lines, score)
    assert parts == whole
