"""A local run's dask workers end with the run (lanl/PyBNF#1063).

``Cluster`` hands the ``LocalCluster`` it starts to ``Client(...)``, and closing a client does
not close a cluster object it was handed: dask closes a cluster for the client only when the
client started that cluster itself. Before #1063 nothing else closed it, so every in-process
``pybnf.main()`` run (the test suite, a notebook) left its worker processes alive until the
Python process exited.

Oracle: the operating system's process table, read with psutil, not anything PyBNF or dask
reports. The real ``LocalCluster`` is wrapped only to note which child processes appeared while
it started -- those are its workers -- and the test then asks psutil whether each one is still
alive once ``main()`` has returned.

The fit is a model-free analytical objective, so the test needs neither bngsim nor BNG2.pl and
runs on every CI leg, including the bngsim-less one. psutil is not declared by PyBNF: it comes
with ``distributed``, a hard dependency, which requires it.

The tests after the first were written by the independent reviewer (#1063 review, rounds 1
to 3).
"""

import psutil
import pytest

from pybnf import cluster

from . import lwf_harness as L

#: Two workers: enough to show more than one process is stopped, and cheap to start.
WORKERS = 2

#: How long a worker may take to exit once main() has returned. Closing the LocalCluster
#: waits for its workers itself, so this is only slack for the operating system; a leaked
#: worker never exits, however long the wait.
EXIT_SLACK = 10

CONF = '\n'.join([
    'edition = 2',
    'objective = banana, a = 1, b = 100',
    'job_type = de',
    'output_dir = out',
    'uniform_var = x1 -5 5',
    'uniform_var = x2 -5 5',
    'population_size = 4',
    'max_iterations = 2',
    'random_seed = 3',
    'parallel_count = %d' % WORKERS,
]) + '\n'


def _is_resource_tracker(proc):
    """multiprocessing's resource tracker: one per Python process, started the first time a
    process is spawned and kept for the life of the process. It is not a dask worker."""
    try:
        return any('resource_tracker' in part for part in proc.cmdline())
    except psutil.Error:
        return False


@pytest.fixture
def started_clusters(monkeypatch):
    """Wrap the real LocalCluster so each one PyBNF starts is recorded with the child
    processes that appeared while it started."""
    me = psutil.Process()
    real = cluster.LocalCluster
    started = []

    def recording(*args, **kwargs):
        before = {p.pid for p in me.children(recursive=True)}
        lc = real(*args, **kwargs)
        workers = [p for p in me.children(recursive=True)
                   if p.pid not in before and not _is_resource_tracker(p)]
        started.append((lc, workers))
        return lc

    monkeypatch.setattr(cluster, 'LocalCluster', recording)
    return started


def _assert_stopped(started_clusters, index, expected_workers=WORKERS):
    """The index-th LocalCluster PyBNF started had ``expected_workers`` worker processes, and
    the operating system says every one of them has exited.

    The worker count is checked first: without it, a wrapper that saw no new process would
    pass vacuously. Workers a failing test finds alive are killed, so they do not leak into the
    rest of the session."""
    assert len(started_clusters) == index + 1
    lc, workers = started_clusters[index]
    assert len(workers) == expected_workers, [' '.join(p.cmdline()) for p in workers]
    gone, alive = psutil.wait_procs(workers, timeout=EXIT_SLACK)
    status = lc.status.name          # read before the clean-up below can close it
    try:
        assert alive == [], '%d dask worker(s) still alive: %s' % (
            len(alive), [p.pid for p in alive])
        assert status == 'closed'
    finally:
        for p in alive:
            p.kill()
        if status != 'closed':
            lc.close()


def test_no_dask_worker_outlives_either_of_two_in_process_main_runs(tmp_path, monkeypatch,
                                                                    started_clusters):
    for run in range(2):
        folder = tmp_path / ('run_%d' % run)
        folder.mkdir()
        (folder / 'fit.conf').write_text(CONF)

        assert L.run_main(monkeypatch, folder, folder / 'fit.conf') == 0

        _assert_stopped(started_clusters, run)


def test_no_dask_worker_outlives_a_run_whose_fit_raises_part_way(tmp_path, monkeypatch, capsys,
                                                                 started_clusters):
    """The error path: main()'s ``finally`` is the only thing that tears the cluster down when
    the algorithm raises after the workers have returned results. The run must report the
    algorithm's own error and exit 1, and still leave no worker behind."""
    from pybnf.algorithms import base

    real = base.Algorithm.add_to_trajectory
    seen = []

    def raising(self, res):
        seen.append(res)
        if len(seen) == 3:           # workers have computed and returned results by now
            raise RuntimeError('the fit broke part way')
        return real(self, res)

    monkeypatch.setattr(base.Algorithm, 'add_to_trajectory', raising)
    (tmp_path / 'fit.conf').write_text(CONF)

    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'fit.conf') == 1

    assert len(seen) == 3
    assert 'the fit broke part way' in capsys.readouterr().out
    _assert_stopped(started_clusters, 0)


def test_no_dask_worker_outlives_a_local_bring_up_that_real_workers_fail(
        tmp_path, monkeypatch, capsys, started_clusters):
    """Bring-up failure against real dask rather than stubs: the logging broadcast raises on
    the workers, so ``Cluster()`` never returns and main() has no cluster to tear down. The
    constructor has to stop the workers itself, and the user has to see the worker's error."""
    def failing_init_logging(*args):         # nested, so it is pickled to the workers by value
        raise ValueError('worker could not open the log file')

    monkeypatch.setattr(cluster, 'init_logging', failing_init_logging)
    (tmp_path / 'fit.conf').write_text(CONF)

    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'fit.conf') == 1

    assert 'worker could not open the log file' in capsys.readouterr().out
    _assert_stopped(started_clusters, 0)


def test_ctrl_c_during_local_bring_up_leaves_no_worker(tmp_path, monkeypatch, capsys,
                                                       started_clusters):
    """Ctrl-C after the LocalCluster has started, while the client broadcasts init_logging.
    main() catches the interrupt and returns with no cluster to tear down, so the constructor
    has to stop the workers on the way out. (A Ctrl-C inside LocalCluster(...) itself, where
    bring-up spends most of its time, is not covered yet: #1064.)"""
    real_client = cluster.Client

    class InterruptedClient(real_client):
        def run(self, *args, **kwargs):
            raise KeyboardInterrupt()

    monkeypatch.setattr(cluster, 'Client', InterruptedClient)
    (tmp_path / 'fit.conf').write_text(CONF)

    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'fit.conf') == 1

    assert 'Fitting aborted.' in capsys.readouterr().out      # main() handled it and returned
    _assert_stopped(started_clusters, 0)


# Written by the independent reviewer (#1063 review, round 2).

def test_ctrl_c_part_way_through_the_fit_leaves_no_worker(tmp_path, monkeypatch, capsys,
                                                          started_clusters):
    """Ctrl-C once the fit is running, which is when a user actually presses it: the workers
    have returned results and the cluster is in main()'s hands. main() reports the abort
    through its KeyboardInterrupt branch, not the error one, exits 1, and its ``finally``
    still stops every worker."""
    from pybnf.algorithms import base

    real = base.Algorithm.add_to_trajectory
    seen = []

    def interrupting(self, res):
        seen.append(res)
        if len(seen) == 3:           # workers have computed and returned results by now
            raise KeyboardInterrupt()
        return real(self, res)

    monkeypatch.setattr(base.Algorithm, 'add_to_trajectory', interrupting)
    (tmp_path / 'fit.conf').write_text(CONF)

    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'fit.conf') == 1

    assert len(seen) == 3
    out = capsys.readouterr().out
    assert 'Fitting aborted.' in out
    assert 'unknown error' not in out          # the teardown did not turn it into a crash
    _assert_stopped(started_clusters, 0)


# Written by the independent reviewer (#1063 review, round 3).

def test_a_fit_and_its_refinement_share_one_cluster_and_it_is_stopped_after_both(
        tmp_path, monkeypatch, capsys, started_clusters):
    """``refine = 1``, an ordinary configuration: the refiner is a second algorithm that runs
    on the cluster the fit used. The cluster therefore has to outlive the fit -- closing it
    when the first algorithm finished would leave the refiner without workers -- and be
    stopped once, after the refinement. Oracles: main()'s exit code and console output for
    the refinement having run, and the process table for the workers."""
    (tmp_path / 'fit.conf').write_text(CONF + 'refine = 1\n')

    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'fit.conf') == 0

    out = capsys.readouterr().out
    assert 'Refining the best fit by the Simplex algorithm' in out
    assert 'Fitting complete' in out           # the refinement ran to its end on live workers
    _assert_stopped(started_clusters, 0)       # one cluster for both phases, and it is gone
