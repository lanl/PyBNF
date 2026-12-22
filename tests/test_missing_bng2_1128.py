"""A test session without BNG2.pl says so once, instead of failing several hundred tests (#1128).

The oracles are PyBNF's own errors: the messages tests/_bng2.py recognizes are produced here by
loading a configuration, or asking for BNG2.pl, without BNG2.pl, so a change to any of those
messages fails this file. The session behaviour is checked by running pytest in a subprocess
with BNGPATH unset, whatever the environment running this file has.
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

from . import _bng2
from .context import config, parse, printing
from pybnf.petab import _bng_species

_REPO = Path(__file__).resolve().parent.parent
_DEMO = _REPO / 'examples' / 'demo'
_BNGL_CONF = ['model = parabola.bngl : par1.exp', 'fit_type = de', 'population_size = 4',
              'max_iterations = 5', 'uniform_var = v1__FREE 0 10', 'uniform_var = v2__FREE 0 10',
              'uniform_var = v3__FREE 0 10', 'output_dir = out', 'verbosity = 0']


def _load_error(tmp_path, monkeypatch, lines):
    for name in ('parabola.bngl', 'par1.exp'):
        (tmp_path / name).write_text((_DEMO / name).read_text())
    monkeypatch.chdir(tmp_path)
    with pytest.raises(printing.PybnfError) as info:
        config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))
    return info.value


def test_the_no_location_error_is_recognized(tmp_path, monkeypatch):
    monkeypatch.delenv('BNGPATH', raising=False)
    error = _load_error(tmp_path, monkeypatch, _BNGL_CONF)
    assert _bng2.is_bng2_message(error.log_message), error.log_message
    assert _bng2.says_bng2_is_missing(error)


def test_the_nothing_at_the_location_error_is_recognized(tmp_path, monkeypatch):
    error = _load_error(tmp_path, monkeypatch, _BNGL_CONF + [
        'bng_command = %s' % (tmp_path / 'nowhere' / 'BNG2.pl')])
    assert _bng2.is_bng2_message(error.log_message), error.log_message


@pytest.mark.skipif(os.name == 'nt', reason='a shell script stands in for a failing BNG2.pl')
def test_the_failed_to_execute_error_is_recognized(tmp_path, monkeypatch):
    fake = tmp_path / 'bin' / 'BNG2.pl'
    fake.parent.mkdir()
    fake.write_text('#!/bin/sh\nexit 3\n')
    fake.chmod(0o755)
    error = _load_error(tmp_path, monkeypatch, _BNGL_CONF + ['bng_command = %s' % fake])
    assert _bng2.is_bng2_message(error.log_message), error.log_message


def test_the_petab_species_error_is_recognized(monkeypatch):
    monkeypatch.delenv('BNGPATH', raising=False)
    for purpose in ('Exporting a condition that sets a species amount', 'Importing it'):
        with pytest.raises(printing.PybnfError) as info:
            _bng_species.locate_bng2({}, purpose=purpose)
        assert _bng2.is_bng2_message(info.value.log_message), info.value.log_message


def test_other_errors_are_not_taken_for_a_missing_bng2():
    assert not _bng2.says_bng2_is_missing(printing.PybnfError('max_iterations must be positive'))
    assert not _bng2.says_bng2_is_missing(KeyError('population_size'))
    assert not _bng2.says_bng2_is_missing(ValueError('BNG2.pl'))
    assert not _bng2.says_bng2_is_missing(None)


def test_a_failed_match_on_the_bng2_error_is_recognized_through_its_chain(monkeypatch):
    monkeypatch.delenv('BNGPATH', raising=False)
    with pytest.raises(AssertionError) as info:
        with pytest.raises(printing.PybnfError, match='some other refusal'):
            _bng_species.locate_bng2({})
    assert _bng2.says_bng2_is_missing(info.value)
    assert _bng2.says_bng2_is_missing(KeyError('BNGPATH'))


def test_setup_problem_reads_bngpath(tmp_path):
    assert _bng2.setup_problem({}) == 'BNGPATH is not set'
    assert 'holds no BNG2.pl' in _bng2.setup_problem({'BNGPATH': str(tmp_path)})
    (tmp_path / 'BNG2.pl').write_text('')
    assert _bng2.setup_problem({'BNGPATH': str(tmp_path)}) is None


def _pytest_without_bng2(*node_ids):
    env = dict(os.environ)
    env.pop('BNGPATH', None)
    env.pop('PYTEST_XDIST_WORKER', None)
    env.pop('PYTEST_XDIST_WORKER_COUNT', None)
    env.pop('PYTEST_ADDOPTS', None)
    return subprocess.run(
        [sys.executable, '-m', 'pytest', '-p', 'no:cacheprovider', '-p', 'no:randomly',
         '-o', 'addopts=', '-rs', *node_ids],
        cwd=_REPO, env=env, capture_output=True, text=True, timeout=300)


def test_a_session_without_bng2_skips_what_needs_it_says_why_once_and_fails():
    """Three ways a test meets the missing BNG2.pl: a load that raises it uncaught, a test that
    catches it and asserts on another message, and a test's own os.environ['BNGPATH']. A test
    that needs no BNG2.pl still runs and passes."""
    ran = _pytest_without_bng2(
        'tests/test_missing_bng2_1128.py::test_setup_problem_reads_bngpath',
        'tests/test_load_refusals_review_1001.py::'
        'test_scale_is_refused_for_the_job_types_the_profiling_switches_are',
        'tests/test_output_key_resolution.py',
        'tests/test_job_class.py::TestJob::test_job_components')
    out = ran.stdout
    assert ran.returncode == 1, out[-3000:]
    assert 'BNG2.pl: not set up (BNGPATH is not set)' in out
    assert out.count('= BioNetGen =') == 1
    summary = out.splitlines()[-1]
    assert 'passed' in summary and 'skipped' in summary, out[-3000:]
    assert 'failed' not in summary and 'error' not in summary, out[-3000:]
    assert 'needs BioNetGen, and BNGPATH is not set' in out


def test_a_session_that_needs_no_bng2_passes_without_it():
    ran = _pytest_without_bng2('tests/test_missing_bng2_1128.py::test_setup_problem_reads_bngpath')
    assert ran.returncode == 0, ran.stdout[-3000:]
    assert '= BioNetGen =' not in ran.stdout
