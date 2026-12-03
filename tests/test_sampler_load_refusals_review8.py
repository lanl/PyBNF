"""Independent review, round 8, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the reviews of rounds 1-7 (AGENTS.md,
"The author does not verify their own work"). The oracles do not go through the code under test:

* what a tempered sampler must record is the standard deviation of the tempered target, worked
  out with ``scipy.stats.truncnorm``: a unit Gaussian raised to ``beta = 0.25`` is a Gaussian of
  standard deviation 2, and the box [-10, 10] cuts it at 5 standard deviations;
* whether a recorded draw is one the configuration allows is the box the conf line declares;
* whether a refused ``pybnf -r N`` touched the run it refused is the SHA-256 of every file under
  the output directory, taken before and after;
* how many draws ``-r N`` with a negative N must leave is counted by enumerating the iterations.

The tests marked ``xfail(strict=True)`` reproduce a finding of this review. ``strict`` makes them
fail the suite as soon as the behaviour changes, so the marker is removed with the fix.

Finding 1 (a sibling entry point the refusals miss). The refusals of #860 and #1013 are made by
``Configuration.check_sampler_run_settings``, which only ``pybnf.main`` calls. PyBNF ships a
second, documented way to run a fit: ``examples/notebooks/pybnf_notebook.run_fit`` (linked from
docs/tutorial.rst, used by notebook 03 to run a sampler), which builds the algorithm from the
registry and calls ``alg.run`` itself. Through it the run budget of #921 is refused, because
round 2 put that rule in ``BayesianAlgorithm.start_run``; ``beta`` on a sampler that ignores it
and an unchecked ``starting_params`` are not, so both still give the silently wrong run their
issues describe.

Finding 2 (a requested phase left out of the record). A resumed sampler run that ends with no
recorded draw records its skipped refine in method_chain.json but not its skipped bootstrap,
which the same function records when the fit did record draws (round 7).

Author edits after review round 8, each marked "Author edit" where it is made: the xfail markers
of findings 1 and 2 are removed with their fixes (Configuration.check_fresh_run, which pybnf.main
and the notebook helper both call; the skipped bootstrap of an empty run is recorded).
"""

import hashlib
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pytest

from pybnf.budget import FitBudget
from pybnf.printing import PybnfError

from . import integration_harness as H
from .context import config, parse

_NOTEBOOKS = Path(__file__).resolve().parents[1] / 'examples' / 'notebooks'

_TARGET = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
           'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10', 'random_seed = 1']
_BOX = (-10.0, 10.0)                       # the box both uniform_var lines declare
_HEAD = _TARGET + ['verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']


def _notebook(monkeypatch):
    """The shipped notebook helper, as a notebook imports it."""
    monkeypatch.syspath_prepend(str(_NOTEBOOKS))
    monkeypatch.setattr('pybnf.analytical_model.time.sleep', lambda *a, **k: None)
    sys.modules.pop('pybnf_notebook', None)
    import pybnf_notebook
    return pybnf_notebook


def _draws(folder):
    """The parameter columns of samples.txt, read as text."""
    rows = [line.split('\t') for line in open(Path(folder) / 'Results' / 'samples.txt')
            if not line.startswith('#')]
    return np.array([[float(x) for x in row[2:]] for row in rows])


def _tree(folder):
    """{relative path: digest} of every file under ``folder``."""
    found = {}
    for root, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(root, name)
            with open(path, 'rb') as f:
                found[os.path.relpath(path, folder)] = hashlib.sha256(f.read()).hexdigest()
    return found


# =============================================================================================
# Finding 1: the notebook entry point
# =============================================================================================

def test_the_notebook_entry_point_refuses_a_run_that_can_record_nothing(tmp_path, monkeypatch):
    """#921's own case (max_iterations = 400, burn_in left at 10000) is refused through
    ``run_fit`` too: the rule is in the sampler's start_run, not only in pybnf.main."""
    nb = _notebook(monkeypatch)
    conf = '\n'.join(_TARGET + ['job_type = dream', 'population_size = 4',
                                'max_iterations = 400']) + '\n'
    with pytest.raises(PybnfError, match='must be greater than burn_in'):
        nb.run_fit(conf, tmp_path / 'out')
    assert not (tmp_path / 'out' / 'Results' / 'samples.txt').exists()


# Author edit (review round 8): xfail removed with the fix.
@pytest.mark.parametrize('job_type, extra', [('dream', []), ('am', ['adaptive = 100',
                                                                   'step_size = 1'])])
def test_the_notebook_entry_point_does_not_ignore_beta(tmp_path, monkeypatch, job_type, extra):
    """``beta = 0.25`` on a sampler that does not temper: the run must either be refused by
    name or record the tempered posterior. The tempered marginal has standard deviation 2.0,
    the untempered one 1.0 (both from scipy, below), so 1.5 tells them apart."""
    from scipy.stats import truncnorm
    tempered = truncnorm(_BOX[0] / 2.0, _BOX[1] / 2.0, scale=2.0).std()
    untempered = truncnorm(_BOX[0], _BOX[1]).std()
    assert (round(tempered, 3), round(untempered, 3)) == (2.0, 1.0)
    nb = _notebook(monkeypatch)
    conf = '\n'.join(_TARGET + ['job_type = %s' % job_type, 'population_size = 4',
                                'max_iterations = 500', 'burn_in = 100', 'sample_every = 1',
                                'beta = 0.25'] + extra) + '\n'
    try:
        nb.run_fit(conf, tmp_path / 'out')
    except PybnfError as error:
        assert 'beta' in error.message              # refused, and the refusal names the cause
        return
    spread = _draws(tmp_path / 'out').std(axis=0, ddof=1)
    assert np.all(spread > 1.5), ('samples.txt has standard deviation %s: the beta = 1 '
                                  'posterior, under a conf that asked for beta = 0.25' % spread)


# Author edit (review round 8): xfail removed with the fix.
def test_the_notebook_entry_point_does_not_record_draws_outside_the_box(tmp_path, monkeypatch):
    """#1013's first case: a starting_params value above its parameter's upper bound. The run
    must either be refused by name or keep every recorded draw inside the declared box."""
    nb = _notebook(monkeypatch)
    conf = '\n'.join(_TARGET + ['job_type = am', 'population_size = 2', 'max_iterations = 60',
                                'burn_in = 10', 'adaptive = 10', 'sample_every = 1',
                                'starting_params = 30 1']) + '\n'
    try:
        nb.run_fit(conf, tmp_path / 'out')
    except PybnfError as error:
        assert 'starting_params' in error.message
        return
    draws = _draws(tmp_path / 'out')
    outside = int(np.sum((draws < _BOX[0]) | (draws > _BOX[1])))
    assert outside == 0, ('%d of %d recorded values lie outside the declared box [%g, %g]'
                          % (outside, draws.size, *_BOX))


# =============================================================================================
# Resuming through pybnf.main. The cluster is a stand-in that hands the run the synchronous
# client of tests/integration_harness, so no dask LocalCluster is started (or left behind).
# =============================================================================================

class _Cluster:
    def __init__(self, *args, **kwargs):
        self.client = H.FakeClient()

    def teardown(self):
        pass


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


def _main(monkeypatch, tmp_path, *flags, budget_checks=None):
    """``pybnf -c x.conf *flags`` through main(); its exit code."""
    from pybnf import pybnf as pybnf_main
    from . import lwf_harness as L
    with monkeypatch.context() as m:
        H.install(m)
        m.setattr(pybnf_main, 'Cluster', _Cluster)
        if budget_checks is not None:
            m.setattr(pybnf_main.FitBudget, 'from_config',
                      classmethod(lambda cls, conf, started_at=None, **kw:
                                  CountdownBudget(budget_checks)))
        return L.run_main(m, tmp_path, tmp_path / 'x.conf', *flags, overwrite=False)


def _unchecked(tmp_path, monkeypatch, lines, finish):
    """A run of ``lines`` as a release before these refusals made it: built without the
    fresh-run check, then either driven to its end (``finish``) or pickled as it starts."""
    from pybnf.pybnf import _create_algorithm
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    alg = _create_algorithm(
        config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True))))
    with monkeypatch.context() as m:
        H.install(m)
        m.setattr(type(alg), 'check_run_budget',
                  classmethod(lambda cls, conf, max_iterations=None: None))
        if finish:
            H.drive(alg)
        else:
            os.makedirs(alg.res_dir, exist_ok=True)
            os.makedirs(alg.sim_dir, exist_ok=True)
            pending = alg.start_run()
            with open(tmp_path / 'out' / 'alg_backup.bp', 'wb') as f:
                pickle.dump((alg, pending), f)


def test_a_refused_resume_of_am_leaves_every_file_as_it_was(tmp_path, monkeypatch, capsys):
    """Round 7 checked that a refused ``-r N`` changes no file for mh, pt, dream and p_dream.
    am keeps more on disk than they do (adaptive_files/, Results/A_MCMC/) and has its own
    prepare_resume, so it is checked here: a finished am run that set ``beta = 0.5``, which an
    earlier release accepted and a resume refuses whatever N is."""
    _unchecked(tmp_path, monkeypatch, _HEAD + [
        'job_type = am', 'population_size = 3', 'adaptive = 5', 'max_iterations = 40',
        'burn_in = 10', 'sample_every = 1', 'beta = 0.5'], finish=True)
    out = tmp_path / 'out'
    assert (out / 'alg_finished.bp').exists() and (out / 'adaptive_files').is_dir()
    before = _tree(out)
    assert _main(monkeypatch, tmp_path, '-r', '5') == 1
    said = capsys.readouterr().out
    assert "The run being resumed was started with 'beta = 0.5'" in said
    assert _tree(out) == before


def test_a_negative_resume_count_is_refused_or_honoured_by_the_iterations_it_leaves(
        tmp_path, monkeypatch, capsys):
    """``-r N`` takes a negative N, which shortens the run. burn_in = 20 and max_iterations =
    40: ``-r -20`` leaves 20 iterations, none after burn_in, so it is refused and no file
    changes; ``-r -5`` leaves 35, and the four chains record iterations 21..35."""
    _unchecked(tmp_path, monkeypatch, _HEAD + [
        'job_type = dream', 'population_size = 4', 'max_iterations = 40', 'burn_in = 20',
        'sample_every = 1'], finish=False)
    out = tmp_path / 'out'
    before = _tree(out)
    assert _main(monkeypatch, tmp_path, '-r', '-20') == 1
    said = capsys.readouterr().out
    assert 'max_iterations (20) must be greater than burn_in (20)' in said
    assert _tree(out) == before
    assert _main(monkeypatch, tmp_path, '-r', '-5') == 0
    recorded = [i for i in range(1, 40 - 5 + 1) if i > 20]
    assert len(_draws(out)) == 4 * len(recorded) == 60


# =============================================================================================
# Finding 2: the record of an empty resumed run leaves out its bootstrap
# =============================================================================================

# Author edit (review round 8): xfail removed with the fix.
def test_an_empty_resumed_run_records_every_requested_phase_it_skipped(tmp_path, monkeypatch):
    """A run started with ``refine = 1`` and ``bootstrap = 2`` before #935, resumed under a
    wall-time budget that is spent in its burn-in. Neither the refine nor the bootstrap runs.
    The conf asked for three phases (fit, refine, bootstrap), so the record must hold three."""
    lines = _HEAD + ['job_type = dream', 'population_size = 4', 'max_iterations = 40',
                     'burn_in = 20', 'sample_every = 1', 'refine = 1', 'bootstrap = 2']
    asked = ['fit'] + [key for key in ('refine', 'bootstrap')
                       if any(line.startswith(key + ' = ') and not line.endswith(' 0')
                              for line in lines)]
    assert asked == ['fit', 'refine', 'bootstrap']
    _unchecked(tmp_path, monkeypatch, lines, finish=False)
    assert _main(monkeypatch, tmp_path, '-r', budget_checks=2) == 1
    assert len(_draws(tmp_path / 'out')) == 0
    phases = json.loads((tmp_path / 'out' / 'Results' / 'method_chain.json').read_text())['phases']
    assert [p['phase'] for p in phases] == asked
    assert [p['status'] for p in phases[1:]] == ['skipped', 'skipped']
