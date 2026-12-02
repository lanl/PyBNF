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
runs on every CI leg, including the bngsim-less one.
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


def test_no_dask_worker_outlives_either_of_two_in_process_main_runs(tmp_path, monkeypatch,
                                                                    started_clusters):
    for run in range(2):
        folder = tmp_path / ('run_%d' % run)
        folder.mkdir()
        (folder / 'fit.conf').write_text(CONF)

        assert L.run_main(monkeypatch, folder, folder / 'fit.conf') == 0

        # One LocalCluster per run, and the processes recorded for it really are its workers:
        # without this, a wrapper that saw no new process would pass the test vacuously.
        assert len(started_clusters) == run + 1
        lc, workers = started_clusters[run]
        assert len(workers) == WORKERS, [' '.join(p.cmdline()) for p in workers]

        gone, alive = psutil.wait_procs(workers, timeout=EXIT_SLACK)
        assert alive == [], 'run %d left %d dask worker(s) alive: %s' % (
            run, len(alive), [p.pid for p in alive])
        assert lc.status.name == 'closed'
