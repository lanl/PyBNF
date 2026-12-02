"""Independent review, round 5, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the reviews of rounds 1-4 (AGENTS.md,
"The author does not verify their own work"). Every run here is a real ``pybnf`` /
``pybnf -r N`` through ``pybnf.main``, and the oracles do not go through the code under test:

* how many draws a run should leave is counted by hand from the window (which iterations lie
  after burn_in and are multiples of sample_every) and read from samples.txt on disk;
* where a refine should end is the mean of the analytical Gaussian target, (0, 0);
* where a chain should start is the ``starting_params`` line of the conf, read against the order
  the conf declares its parameters in, and checked in the run's trajectory file
  (sorted_params_final.txt, whose ``iter0run*`` rows are the points the chains started at), a
  file the start-point code does not write;
* whether advice an error gives can be followed is decided by following it.

The wall-time budget is a countdown of budget checks instead of seconds, so where a run stops
does not depend on the machine.

The tests marked ``xfail(strict=True)`` each reproduce a finding of this review. ``strict`` makes
each fail the suite as soon as the behaviour changes, so the marker is removed with the fix (or
the test dropped, if the maintainers decide the behaviour is intended).

Author edits after review round 5, each marked "Author edit" where it is made: the xfail markers
of findings 1-4 are removed with their fixes. No test body was changed.
"""

import json

import numpy as np
import pytest

from pybnf.budget import FitBudget

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']


class CountdownBudget(FitBudget):
    """A wall-time budget that is spent after ``checks`` looks at it. Module level, so the
    backups a run makes of its algorithm (which carries the budget) can be pickled."""

    def __init__(self, checks):
        super().__init__(1000.0)
        self.checks = checks

    def expired(self):
        self.checks -= 1
        return self.checks < 0

    def remaining(self):
        return 0.0 if self.checks < 0 else 1000.0


def _main(monkeypatch, tmp_path, *flags, overwrite=False, budget_checks=None):
    """``pybnf -c x.conf`` through main(); with ``budget_checks``, under a wall-time budget
    that is spent after that many checks of it. Returns the exit code."""
    from pybnf import pybnf as pybnf_main
    from . import lwf_harness as L
    with monkeypatch.context() as m:
        if budget_checks is not None:
            m.setattr(pybnf_main.FitBudget, 'from_config',
                      classmethod(lambda cls, conf, started_at=None, **kw:
                                  CountdownBudget(budget_checks)))
        return L.run_main(m, tmp_path, tmp_path / 'x.conf', *flags, overwrite=overwrite)


def _write(tmp_path, lines):
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')


def _sample_rows(tmp_path):
    return [line.rstrip('\n').split('\t')
            for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


def _recorded(max_iterations, after, sample_every):
    """The iterations that record a draw, by enumeration."""
    return [i for i in range(1, max_iterations + 1) if i > after and i % sample_every == 0]


def _phases(tmp_path):
    record = json.loads((tmp_path / 'out' / 'Results' / 'method_chain.json').read_text())
    return [(p['phase'], p['status']) for p in record['phases']]


# =============================================================================================
# The end-of-run error beside a refine. Round 3 resumed a run interrupted in its refine and
# round 4 resumed a run that ended with no draw, each without the other. Here the run asks for a
# refine, is stopped in its burn-in (so pybnf.main raises before the refine), and is then
# continued the way the error says.
# =============================================================================================

def test_an_empty_run_that_asked_for_a_refine_resumes_into_its_draws_and_its_refine(
        tmp_path, monkeypatch, capsys):
    """burn_in 20, max_iterations 40, sample_every 3, refine = 1; the budget is spent about 7
    iterations in. The run must end with an error and must not have refined: nothing it could
    report as a refined best fit comes from a posterior run.

    Resumed with -r 2 and no budget it is a 42-iteration run: iterations 21, 24, ..., 42 (eight)
    from each of the 4 chains, and then the refine, which on a Gaussian ends at its mean."""
    _write(tmp_path, _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 40',
                              'burn_in = 20', 'sample_every = 3', 'backup_every = 1',
                              'refine = 1', 'simplex_max_iterations = 40', 'simplex_step = 2'])
    results = tmp_path / 'out' / 'Results'
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True, budget_checks=30) == 1
    said = capsys.readouterr().out
    assert 'Fitting complete' not in said
    assert 'no recorded draw' in said or 'recorded a draw' in said
    assert _sample_rows(tmp_path) == []
    assert not list(results.glob('sorted_params_refine*'))            # no refine ran
    assert ('fit', 'wall_time_expired') in _phases(tmp_path)

    assert _main(monkeypatch, tmp_path, '-r', '2') == 0
    assert 'Fitting complete' in capsys.readouterr().out
    expected = _recorded(42, 20, 3)
    assert expected == [21, 24, 27, 30, 33, 36, 39, 42]
    rows = _sample_rows(tmp_path)
    assert len(rows) == 4 * len(expected)
    assert all(len(row) == 2 + 2 for row in rows)                     # name, ln P, g1, g2
    best = (results / 'sorted_params_refine_final.txt').read_text().splitlines()[1]
    assert np.allclose([float(x) for x in best.split('\t')[-2:]], [0.0, 0.0], atol=0.05)
    assert [phase for phase, _ in _phases(tmp_path)] == ['fit', 'refine']
    assert all(status == 'completed' for _, status in _phases(tmp_path))


# =============================================================================================
# #1013 / #1014 with parameters of three prior families declared out of name order, on the
# samplers and through pybnf.main. Earlier rounds seeded am, dream and mh with one family.
# =============================================================================================

_ORDER_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0 0, variance = 1 1 1',
               'uniform_var = z3 -10 10', 'loguniform_var = m2 0.01 100', 'normal_var = a1 0 5',
               'random_seed = 1', 'verbosity = 0', 'output_dir = out',
               'output_hist_every = 1000000', 'max_iterations = 6', 'burn_in = 2',
               'sample_every = 1', 'starting_params = 3 0.5 -2']
_DECLARED = {'z3': 3.0, 'm2': 0.5, 'a1': -2.0}                        # the line, by position

_ORDER_SAMPLERS = [
    ('mh', ['population_size = 3', 'step_size = 0.2'], 3),
    ('pt', ['population_size = 4', 'beta_range = 0.25 1', 'exchange_every = 3'], 4),
    ('dream', ['population_size = 4'], 4),
    ('p_dream', ['population_size = 4'], 4),
    ('am', ['population_size = 3', 'adaptive = 2'], 3),
]


@pytest.mark.parametrize('job_type, extra, chains', _ORDER_SAMPLERS,
                         ids=[s[0] for s in _ORDER_SAMPLERS])
def test_starting_params_lands_by_declaration_order_across_prior_families(
        tmp_path, monkeypatch, job_type, extra, chains):
    """z3 (uniform), m2 (loguniform) and a1 (normal) are declared in that order, the reverse of
    their names, and ``starting_params = 3 0.5 -2`` gives them 3, 0.5 and -2. Every chain's
    first evaluated point (its ``iter0run<chain>`` row in the trajectory file, whose columns are
    sorted by name: a1, m2, z3) must be exactly that, in the parameters' own units, and
    start_point.txt must say the rows came from starting_params."""
    _write(tmp_path, _ORDER_HEAD + ['job_type = %s' % job_type] + extra)
    assert _main(monkeypatch, tmp_path, overwrite=True) == 0
    results = tmp_path / 'out' / 'Results'

    lines = (results / 'sorted_params_final.txt').read_text().splitlines()
    assert lines[0].split()[-3:] == ['a1', 'm2', 'z3']
    starts = {row[0]: [float(x) for x in row[1:]]
              for row in (line.split() for line in lines[1:]) if row[0].startswith('iter0run')}
    # The trajectory keeps the best num_to_output points, so a start may have been dropped
    # from it, but at least one must be there and none may disagree with the conf. The
    # objective of the unit Gaussian there is 0.5 * (3^2 + 0.5^2 + 2^2) = 6.625 by hand.
    assert starts, 'no start point in the trajectory file'
    for name, (objective, *values) in starts.items():
        assert values == [_DECLARED['a1'], _DECLARED['m2'], _DECLARED['z3']], (name, values)
        assert objective == pytest.approx(6.625, abs=1e-12)

    rows = [line.split('\t') for line in (results / 'start_point.txt').read_text().splitlines()
            if line and not line.startswith('#') and not line.startswith('starts')]
    assert [(r[0], float(r[1]), r[2]) for r in rows] == [
        ('z3', 3.0, 'starting_params'), ('m2', 0.5, 'starting_params'),
        ('a1', -2.0, 'starting_params')]

    # and the draws are in the right units: m2 is log-scaled, so no recorded value of it may be
    # zero or negative, which a value stored in log space (log10 0.5 < 0) would be
    draws = _sample_rows(tmp_path)
    assert draws and all(float(row[3]) > 0 for row in draws)


# =============================================================================================
# Finding 1 (message): the end-of-run error always advises "Resume it with -r N", but a run
# that stopped before its first backup leaves no algorithm to resume. That is the run the
# budget ends before its first simulation (model loading used it up), and the advice then leads
# to "No algorithm found to resume".
# =============================================================================================

# Author edit (review round 5): xfail removed with the fix.
def test_the_no_draw_error_does_not_advise_a_resume_that_cannot_be_made(tmp_path, monkeypatch,
                                                                        capsys):
    """The budget is spent before the first simulation is launched. Whether the run can be
    resumed is read from its output directory (-r needs alg_backup.bp or alg_finished.bp), and
    then tried."""
    _write(tmp_path, _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 40',
                              'burn_in = 20', 'sample_every = 3'])
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True, budget_checks=0) == 1
    said = capsys.readouterr().out
    assert 'Fitting complete' not in said and _sample_rows(tmp_path) == []
    out = tmp_path / 'out'
    resumable = (out / 'alg_backup.bp').exists() or (out / 'alg_finished.bp').exists()
    if '-r N' in said and not resumable:
        code = _main(monkeypatch, tmp_path, '-r', '5')
        after = capsys.readouterr().out
        assert code == 0 and 'No algorithm found to resume' not in after, after


# =============================================================================================
# Finding 2 (message): min_objective also ends a sampler run early. Before its first recorded
# draw that is the end state of #921, and the new error does catch it, but it gives no cause
# ("the sampler stopped") and advice that does not apply (-r N, wall_time_fit, burn_in).
# =============================================================================================

_MIN_OBJECTIVE = ['max_iterations = 40', 'burn_in = 20', 'sample_every = 1',
                  'min_objective = 50']                               # met by the first point


@pytest.mark.parametrize('job_type, extra', [
    ('mh', ['population_size = 3', 'step_size = 0.5']),
    ('pt', ['population_size = 4', 'beta_range = 0.25 1', 'exchange_every = 3']),
    ('dream', ['population_size = 4']),
    ('p_dream', ['population_size = 4']),
    ('am', ['population_size = 3', 'adaptive = 6'])], ids=['mh', 'pt', 'dream', 'p_dream', 'am'])
def test_a_min_objective_stop_before_the_first_draw_is_not_a_success(tmp_path, monkeypatch,
                                                                     capsys, job_type, extra):
    """The objective of the unit Gaussian is 0.5 * |x|^2 <= 100 in the box [-10, 10]^2, and a
    first point scoring below 50 is all but certain (seed fixed), so min_objective = 50 stops
    the run at its first result, 20 iterations before a draw could be recorded. The run must
    not report success over an empty samples.txt (unmodified main does)."""
    _write(tmp_path, _HEAD + ['job_type = %s' % job_type] + _MIN_OBJECTIVE + extra)
    capsys.readouterr()
    code = _main(monkeypatch, tmp_path, overwrite=True)
    said = capsys.readouterr().out
    assert _sample_rows(tmp_path) == []                               # the premise
    assert code == 1 and 'Fitting complete' not in said


# Author edit (review round 5): xfail removed with the fix.
def test_the_no_draw_error_names_min_objective_when_that_stopped_the_run(tmp_path, monkeypatch,
                                                                        capsys):
    _write(tmp_path, _HEAD + ['job_type = dream', 'population_size = 4'] + _MIN_OBJECTIVE)
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True) == 1
    said = capsys.readouterr().out
    assert _sample_rows(tmp_path) == []
    error = said[said.index('Error:'):]
    assert 'min_objective' in error, error


# =============================================================================================
# Finding 3 (missing sibling of the end-of-run error): with refine = 1 the error is raised after
# the fit phase is recorded and before the refine is reached, so method_chain.json says the run
# requested a refine and holds no record of why it did not run. docs/config_keys.rst
# (wall_time_fit) says the file "records which methods actually ran, and why any requested phase
# did not", and every other way a refine is not run records a 'refine' phase with its reason.
# =============================================================================================

# Author edit (review round 5): xfail removed with the fix.
def test_a_run_that_ends_with_no_draw_records_what_became_of_its_refine(tmp_path, monkeypatch):
    """The control is the same dream run with refine = 1, stopped by the same budget, with
    burn_in = 2 so that it has draws: its method_chain.json holds a 'fit' and a 'refine' phase
    (the refine skipped, with a reason, because the budget was spent). With burn_in = 20 the
    refine did not run either, and the record must say so too."""
    def phases(burn_in):
        _write(tmp_path, _HEAD + ['job_type = dream', 'population_size = 4',
                                  'max_iterations = 40', 'burn_in = %d' % burn_in,
                                  'sample_every = 1', 'refine = 1'])
        code = _main(monkeypatch, tmp_path, overwrite=True, budget_checks=30)
        record = json.loads((tmp_path / 'out' / 'Results' / 'method_chain.json').read_text())
        return code, len(_sample_rows(tmp_path)), record

    code, draws, record = phases(burn_in=2)                           # the control
    assert code == 0 and draws > 0
    assert [p['phase'] for p in record['phases']] == ['fit', 'refine']
    assert record['phases'][1]['status'] == 'skipped' and record['phases'][1]['reason']

    code, draws, record = phases(burn_in=20)
    assert code == 1 and draws == 0
    assert len(record['requested_methods']) == 2                      # it did ask for a refine
    assert [p['phase'] for p in record['phases']] == ['fit', 'refine'], record['phases']


# =============================================================================================
# Finding 4 (silent default, low): the end-of-run check reads "there is no samples.txt" as "the
# run has draws" (empty_result_error returns None when the file does not exist). A resumed run
# does not write the file's header again, so a run resumed without it (the file moved away, or
# only the backup carried to another directory) and stopped again in its burn-in reports
# success with no samples.txt at all.
# =============================================================================================

# Author edit (review round 5): xfail removed with the fix.
def test_a_run_that_ends_with_no_samples_file_is_not_a_success(tmp_path, monkeypatch, capsys):
    """The same run stopped in its burn-in twice, each time by a budget that lasts 30
    simulations (4 chains, so fewer than 30 iterations in all, against a burn_in of 60). The
    first stop is the control: samples.txt holds its header only and the run ends with the
    error. Before the second, samples.txt is moved aside; the run again records no draw, so it
    must not end as a success either."""
    _write(tmp_path, _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 100',
                              'burn_in = 60', 'sample_every = 3', 'backup_every = 1'])
    samples = tmp_path / 'out' / 'Results' / 'samples.txt'
    capsys.readouterr()
    assert _main(monkeypatch, tmp_path, overwrite=True, budget_checks=30) == 1      # the control
    assert 'Fitting complete' not in capsys.readouterr().out
    assert _sample_rows(tmp_path) == []

    samples.rename(samples.with_name('samples.moved'))
    code = _main(monkeypatch, tmp_path, '-r', '2', budget_checks=30)
    said = capsys.readouterr().out
    draws = _sample_rows(tmp_path) if samples.exists() else []
    assert draws == []                                                # the premise: still none
    assert code == 1 and 'Fitting complete' not in said, said
