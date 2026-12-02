"""Independent review, round 7, of the sampler start refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that wrote neither the change nor the reviews of rounds 1-6 (AGENTS.md,
"The author does not verify their own work"). The oracles do not go through the code under test:

* whether a refused ``pybnf -r N`` touched the run it refused is decided by the SHA-256 of every
  file under the output directory, taken before and after, and by the lines of samples.txt read
  as text;
* where a seeded sampler's chains should start is the ``starting_params`` line (or the
  hand-written ``adaptive_files/MLE_params.txt``) read against the order the conf declares its
  parameters in; where they did start is the run's trajectory file (the ``iter0run*`` rows of
  sorted_params_final.txt), which the start-point code does not write.

The tests marked ``xfail(strict=True)`` reproduce a finding of this review. ``strict`` makes them
fail the suite as soon as the behaviour changes, so the marker is removed with the fix.

Finding 1 (a refusal after an output file changed). ``pybnf.main`` checks a resumed sampler run
after ``_load_resumed_algorithm`` has called ``alg.add_iterations(N)``. For mh and pt that call
is not bookkeeping: ``BasicBayesMCMCAlgorithm.add_iterations`` restarts every chain that had
finished, through ``try_to_choose_new_pset`` -> ``_advance_iteration``, which appends that
chain's current point to samples.txt. So a resume that is then refused has already added a row
to the posterior sample of a finished run, and adds another each time it is tried. Rounds 3 and
6 checked "a refused resume leaves the run as it was" on dream only, whose ``add_iterations`` is
the base class's counter bump.

Author edits after review round 7, each marked "Author edit" where it is made: the mh and pt
xfails of finding 1 are removed with the fix (the resume is now checked before add_iterations).
"""

import hashlib
import os
import pickle

import numpy as np
import pytest

from . import integration_harness as H
from .context import config, parse

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000']

# (job_type, the lines that sampler needs besides the window)
_SAMPLERS = {
    'mh': ['population_size = 3', 'step_size = 0.5'],
    'pt': ['population_size = 4', 'step_size = 0.5', 'beta_range = 0.25 1',
           'exchange_every = 7'],
    'dream': ['population_size = 4'],
    'p_dream': ['population_size = 4'],
    'am': ['population_size = 3', 'adaptive = 3'],
}


def _configuration(tmp_path, monkeypatch, lines):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


def _main(monkeypatch, tmp_path, *flags):
    from . import lwf_harness as L
    return L.run_main(monkeypatch, tmp_path, tmp_path / 'x.conf', *flags, overwrite=False)


def _tree(folder):
    """{relative path: digest} of every file under ``folder``."""
    found = {}
    for root, _, names in os.walk(folder):
        for name in names:
            path = os.path.join(root, name)
            with open(path, 'rb') as f:
                found[os.path.relpath(path, folder)] = hashlib.sha256(f.read()).hexdigest()
    return found


def _sample_lines(tmp_path):
    return [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


# =============================================================================================
# Finding 1: a refused resume of a finished mh or pt run appends to its samples.txt.
#
# The run is one a release before this branch accepted and this branch refuses to resume
# whatever N is: burn_in = -1 (mh and pt then recorded every iteration; the maintainers decided
# such a run is refused on resume and mended only by a fresh run). It is driven to its end, and
# its backup holds what a real backup of such a run holds a moment before the end: chains that
# have finished beside one that has not. (A real run on unmodified main, 3 mh chains, 40
# iterations, left alg_finished.bp with the chains at iterations 38, 40 and 39.) Jobs complete
# last-in-first-out here, which is one order a cluster may return them in, so that the chains
# reach the end at different times.
# =============================================================================================

class _LastInFirstOut(H.FakeAsCompleted):
    def __next__(self):
        if not self._queue:
            raise StopIteration
        f = self._queue.pop()
        return f, f.result()


def _finished_run_from_an_earlier_release(tmp_path, monkeypatch, job_type):
    """Drive ``job_type`` with burn_in = -1 to its end, as a release before the run-budget
    check did, and leave its output directory as that run left it. Returns the iteration each
    chain is at in the pickle ``-r N`` reloads, and the run's max_iterations."""
    from pybnf import algorithms
    from pybnf.pybnf import _create_algorithm
    lines = _HEAD + ['job_type = %s' % job_type] + _SAMPLERS[job_type] + [
        'max_iterations = 12', 'burn_in = -1', 'sample_every = 1']
    alg = _create_algorithm(_configuration(tmp_path, monkeypatch, lines))
    with monkeypatch.context() as m:
        H.install(m)
        m.setattr(algorithms.core, 'as_completed', _LastInFirstOut)
        m.setattr(type(alg), 'check_run_budget',
                  classmethod(lambda cls, conf, max_iterations=None: None))
        H.drive(alg)
    with open(tmp_path / 'out' / 'alg_finished.bp', 'rb') as f:
        pickled = pickle.load(f)[0]
    return list(pickled.iteration), pickled.max_iterations


# Author edit (review round 7): the mh and pt xfails removed with the fix.
@pytest.mark.parametrize('job_type', ['mh', 'pt', 'dream', 'p_dream'])
def test_a_refused_resume_of_a_finished_run_leaves_every_file_as_it_was(tmp_path, monkeypatch,
                                                                       capsys, job_type):
    """``pybnf -r 10`` on a finished run whose burn_in is negative is refused (exit code 1, an
    error that names burn_in). A refusal is of a run that was not continued, so every file of
    the finished run must be byte for byte what it was, however often the resume is tried."""
    _finished_run_from_an_earlier_release(tmp_path, monkeypatch, job_type)
    before = _tree(tmp_path / 'out')
    assert os.path.join('Results', 'samples.txt') in before and 'alg_finished.bp' in before
    for attempt in range(2):
        capsys.readouterr()
        assert _main(monkeypatch, tmp_path, '-r', '10') == 1
        said = capsys.readouterr().out
        assert 'Error:' in said and 'burn_in' in said and 'unknown error' not in said
        after = _tree(tmp_path / 'out')
        assert sorted(k for k in set(before) | set(after) if before.get(k) != after.get(k)) == []


@pytest.mark.parametrize('job_type', ['mh', 'pt'])
def test_what_a_refused_resume_of_mh_or_pt_adds_is_a_copy_of_a_recorded_draw(tmp_path,
                                                                            monkeypatch, capsys,
                                                                            job_type):
    """What finding 1 costs, stated so that it holds before and after the fix. The premises of
    the test above are checked here, outside its xfail: the backup holds a chain that had
    finished, the resume is refused, and nothing but samples.txt differs afterwards. Whatever
    the refused resumes added to samples.txt, the file must still begin with the finished run's
    own lines, and no parameter set may have been recorded that the finished run did not
    record: the damage is a repeated draw, never a new or a lost one."""
    iteration, max_iterations = _finished_run_from_an_earlier_release(tmp_path, monkeypatch,
                                                                      job_type)
    assert max(iteration) >= max_iterations > min(iteration)        # finished beside unfinished
    before = _tree(tmp_path / 'out')
    lines = _sample_lines(tmp_path)
    # Every iteration 1..12 of every sampled chain: all 3 for mh, the one beta = 1 replica of pt.
    assert len(lines) == {'mh': 3, 'pt': 1}[job_type] * 12
    for attempt in range(2):
        capsys.readouterr()
        assert _main(monkeypatch, tmp_path, '-r', '10') == 1
        assert 'burn_in' in capsys.readouterr().out
    after = _tree(tmp_path / 'out')
    changed = sorted(k for k in set(before) | set(after) if before.get(k) != after.get(k))
    assert changed in ([], [os.path.join('Results', 'samples.txt')])
    now = _sample_lines(tmp_path)
    assert now[:len(lines)] == lines
    assert set(now[len(lines):]) <= set(lines)


# =============================================================================================
# #1014 and #1013 on every sampler that writes start_point.txt (hmc does not), under both
# initializations. The author's label tests drive am; the value tests of rounds 1 and 5 read the
# chains. Here both are read from one run of each sampler: the trajectory file says where every
# chain began, start_point.txt says where the run says it began and why, and the two must agree
# with the conf line, by declaration order (z3, m2, a1), not by name (a1, m2, z3).
# =============================================================================================

_ORDER = ['edition = 2', 'objective = gaussian, mean = 0 0 0, variance = 1 1 1',
          'uniform_var = z3 -10 10', 'loguniform_var = m2 0.01 100', 'normal_var = a1 0 5',
          'random_seed = 1', 'verbosity = 0', 'output_dir = out', 'output_hist_every = 1000000',
          'max_iterations = 8', 'burn_in = 2', 'sample_every = 1']
_DECLARED = ['z3', 'm2', 'a1']
_VALUES = [-7.5, 0.125, 3.25]           # 0.125 is inside m2's box and outside nothing else's


def _trajectory(tmp_path):
    """{row name: {parameter: value}} of sorted_params_final.txt, by the file's own header."""
    lines = (tmp_path / 'out' / 'Results' / 'sorted_params_final.txt').read_text().splitlines()
    names = lines[0].lstrip('#').split()[2:]
    return {row[0]: dict(zip(names, map(float, row[2:])))
            for row in (line.split() for line in lines[1:])}


def _start_point_rows(tmp_path):
    text = (tmp_path / 'out' / 'Results' / 'start_point.txt').read_text().splitlines()
    return {row[0]: row for row in (line.split('\t') for line in text
                                    if line and not line.startswith('#'))}


def _drive(tmp_path, monkeypatch, lines):
    from pybnf.pybnf import _create_algorithm
    conf = _configuration(tmp_path, monkeypatch, lines)
    conf.check_sampler_run_settings()                   # what main does for a fresh run
    alg = _create_algorithm(conf)
    with monkeypatch.context() as m:
        H.install(m)
        H.drive(alg)
    return alg


@pytest.mark.parametrize('initialization', ['rand', 'lh'])
@pytest.mark.parametrize('key', ['starting_params', 'continue_run', None])
@pytest.mark.parametrize('job_type', sorted(_SAMPLERS))
def test_every_sampler_says_where_its_chains_began_and_they_began_there(tmp_path, monkeypatch,
                                                                       job_type, key,
                                                                       initialization):
    lines = _ORDER + ['job_type = %s' % job_type, 'initialization = %s' % initialization] + \
        _SAMPLERS[job_type]
    if key == 'starting_params':
        lines.append('starting_params = ' + ' '.join('%r' % v for v in _VALUES))
    elif key == 'continue_run':
        lines.append('continue_run = 1')
        adaptive = tmp_path / 'out' / 'adaptive_files'
        adaptive.mkdir(parents=True)
        np.savetxt(adaptive / 'MLE_params.txt', _VALUES)
        np.savetxt(adaptive / 'diff.txt', [0.3])
        np.savetxt(adaptive / 'diffMatrix.txt', np.eye(3))
    alg = _drive(tmp_path, monkeypatch, lines)
    chains = alg.num_parallel
    starts = {name: row for name, row in _trajectory(tmp_path).items()
              if name.startswith('iter0run')}
    assert sorted(starts) == sorted('iter0run%d' % i for i in range(chains))
    rows = _start_point_rows(tmp_path)
    assert [name for name in rows if name in _DECLARED] == _DECLARED     # declaration order
    if key is None:
        # Nothing seeded the chains: every row says so, and the chains are distinct draws.
        assert {rows[name][2] for name in _DECLARED} == {'sampled'}
        assert rows['starts_pinned'][1] == '0'
        assert len({tuple(sorted(row.items())) for row in starts.values()}) == chains
        return
    expected = dict(zip(_DECLARED, _VALUES))
    for row in starts.values():                                          # every chain
        for name in _DECLARED:
            assert row[name] == pytest.approx(expected[name], rel=1e-12)
    for name in _DECLARED:
        assert rows[name][2] == key, rows[name]
        assert float(rows[name][1]) == pytest.approx(expected[name], rel=1e-12)
    assert rows['starts_pinned'][1] == '1'
