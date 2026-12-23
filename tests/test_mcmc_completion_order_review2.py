"""Independent review, round 2, of the mh and pt completion-order fix: the refusal of a pt backup
whose chains are out of step (``BasicBayesMCMCAlgorithm._check_chains_in_step``).

Written by a reviewer that did not write the change. The oracles do not go through the check:

* a refusal is wrong if the run it would stop finishes, so the check is asked after every result of
  runs that do finish: they record every row, listed here by hand, and reach the last iteration;
* what a release did to a run is taken from v1.8.2: its ``add_iterations``, copied in the first
  review, and its backups, which hold no file lengths (#933).

The last test reproduces a finding of this review.

Author edit: adopted into tests/. The last test was a strict xfail when it was written; it passes
with the fix.
"""
import pytest

from . import test_mcmc_completion_order as T
from .test_mcmc_completion_order_review import _add_iterations_before_the_fix, _count_simulations

# objective = expression compiles its math with the optional petab extra; the dependency-floors
# CI leg has no petab.
pytestmark = pytest.mark.petab


@pytest.mark.parametrize('exchange_every, reps, ahead, behind', [
    (1, 1, 3, 0), (4, 2, 0, 3), (12, 1, 1, 2), (24, 2, 3, 1), (50, 1, 0, 2)])
def test_no_state_of_a_run_that_finishes_is_refused(
        tmp_path, monkeypatch, exchange_every, reps, ahead, behind):
    """A 24-iteration run extended by ``exchange_every`` (12 at most) and then by 5. A checkpoint can
    be made after any result, so every state the runs pass through could be resumed. Simulations at
    x above 1.6 fail."""
    from pybnf.algorithms.samplers.basic_mcmc import BasicBayesMCMCAlgorithm as Sampler
    lines = T._conf('pt', 24, 'exchange_every = %d' % exchange_every, 'reps_per_beta = %d' % reps,
                    burn_in=5, sample_every=1)
    _count_simulations(monkeypatch, fail_above=1.6)
    got_result, checked = Sampler.got_result, []

    def checking(self, res):
        decision = got_result(self, res)
        if decision != 'STOP':
            self._check_chains_in_step()
            checked.append(max(self.iteration) >= self.max_iterations)
        return decision
    monkeypatch.setattr(Sampler, 'got_result', checking)

    def order(name):
        iteration, chain = T._iteration_and_chain(name)
        return {ahead: 0, behind: 2}.get(chain, 1), iteration, chain
    more, folder = min(exchange_every, 12), tmp_path / 'run'
    assert T._run(monkeypatch, folder, lines, order) == 0
    for n in (more, 5):
        assert T._run(monkeypatch, folder, lines, order, '-r', str(n), overwrite=False) == 0
    total = 24 + more + 5
    assert len(checked) >= total * T.CHAINS - 3 and any(checked)
    assert [row[0] for row in T._written(folder)['samples.txt']] == sorted(
        'iter%drun%d' % (n, c) for n in range(6, total + 1)
        for c in range(T.CHAINS) if (c + 1) % (T.CHAINS // reps) == 0)


def test_a_pt_run_a_release_left_out_of_step_is_not_sent_back_to_that_release(
        tmp_path, monkeypatch, capsys):
    """No release records the file lengths of #933, so that refusal comes before the one about the
    exchanges. Its hint says to resume with the PyBNF that saved the run, which for this run stops
    short again and reports "Fitting complete"."""
    from pybnf.algorithms import base
    from pybnf.algorithms.samplers.basic_mcmc import BasicBayesMCMCAlgorithm as Sampler
    lines, folder = T._conf('pt', 60, 'exchange_every = 20'), tmp_path / 'run'
    assert T._run(monkeypatch, folder, lines, T._first(3)) == 0
    with monkeypatch.context() as m:
        m.setattr(Sampler, 'add_iterations', _add_iterations_before_the_fix)
        m.setattr(base.Algorithm, '_appended_file_sizes_now', lambda self: None)
        assert T._run(m, folder, lines, T._first(3), '-r', '40', overwrite=False) == 0
    capsys.readouterr()
    assert T._run(monkeypatch, folder, lines, T._first(3), '-r', '40', overwrite=False) == 1
    said = ' '.join(capsys.readouterr().out.split())
    assert 'some chains were past a replica exchange that the others had not made' in said
    assert 'Start the run again' in said
    assert 'resume it with the PyBNF that saved it' not in said
