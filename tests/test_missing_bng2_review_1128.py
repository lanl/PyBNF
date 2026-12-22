"""Review tests for #1128: what the BNG2.pl skip must not hide.

Written by the reviewer of #1128 and adjusted with its fixes. Each test runs stand-in tests from
tests/_bng2_probes.py in a pytest subprocess, with BNGPATH either unset or set to a folder that
holds a BNG2.pl, whatever the environment running this file has. The oracle is pytest's own count
of outcomes and its exit status.
"""
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

_REPO = Path(__file__).resolve().parent.parent
_PROBES = 'tests/_bng2_probes.py'


def _run(*args, bngpath=None, cache_dir=None):
    env = {k: v for k, v in os.environ.items()
           if k not in ('BNGPATH', 'PYTEST_ADDOPTS', 'PYTEST_XDIST_WORKER',
                        'PYTEST_XDIST_WORKER_COUNT')}
    if bngpath is not None:
        env['BNGPATH'] = str(bngpath)
    cache = ['-o', 'cache_dir=%s' % cache_dir] if cache_dir else ['-p', 'no:cacheprovider']
    ran = subprocess.run(
        [sys.executable, '-m', 'pytest', *cache, '-p', 'no:randomly', '-o', 'addopts=', '-rA',
         *args],
        cwd=_REPO, env=env, capture_output=True, text=True, timeout=300)
    return ran, ran.stdout.splitlines()[-1]


def _probe(name):
    return '%s::%s' % (_PROBES, name)


_OUTCOMES = {'passed': 'passed', 'failed': 'failed', 'skipped': 'skipped', 'error': 'error',
             'errors': 'error', 'deselected': 'deselected', 'xfailed': 'xfailed',
             'xpassed': 'xpassed'}


def _counts(summary):
    """pytest's count of each outcome, from its summary line. Other counts on that line, such
    as of warnings, which depend on the installed packages, are left out."""
    return {_OUTCOMES[word]: int(n) for n, word in re.findall(r'(\d+) (\w+)', summary)
            if word in _OUTCOMES}


def _bng2_folder(tmp_path):
    (tmp_path / 'BNG2.pl').write_text('')
    return tmp_path


def test_where_bng2_is_set_up_a_test_that_met_the_error_keeps_its_outcome(tmp_path):
    """BNGPATH leads to a BNG2.pl: nothing is turned into a skip, and no note is printed."""
    ran, summary = _run(_probe('test_meets_the_error_then_fails_for_its_own_reason'),
                        _probe('test_raises_the_error_uncaught'),
                        _probe('test_meets_the_error_and_passes'),
                        bngpath=_bng2_folder(tmp_path))
    assert ran.returncode == 1, ran.stdout[-3000:]
    assert _counts(summary) == {'failed': 2, 'passed': 1}, summary
    assert '= BioNetGen =' not in ran.stdout
    assert 'BNG2.pl: not set up' not in ran.stdout


def test_without_bng2_a_test_that_makes_the_error_on_purpose_keeps_its_outcome():
    ran, summary = _run(_probe('test_makes_the_error_on_purpose_and_passes'),
                        _probe('test_makes_the_error_on_purpose_then_fails_for_its_own_reason'),
                        _probe('test_fails_for_its_own_reason'))
    assert ran.returncode == 1, ran.stdout[-3000:]
    assert _counts(summary) == {'failed': 2, 'passed': 1}, summary
    assert '= BioNetGen =' not in ran.stdout   # nothing was skipped for want of BNG2.pl


def test_without_bng2_a_pass_that_met_the_error_is_not_a_pass():
    """A test that met the error and passed did not test what it is about: it is skipped, the
    note is printed, and the run fails, as for one the error stopped."""
    ran, summary = _run(_probe('test_meets_the_error_and_passes'))
    assert ran.returncode == 1, ran.stdout[-3000:]
    assert _counts(summary) == {'skipped': 1}, summary
    assert ran.stdout.count('= BioNetGen =') == 1


def test_without_bng2_under_xdist_the_note_is_printed_once_and_the_run_fails():
    pytest.importorskip('xdist')
    ran, summary = _run('-n', '2', _probe('test_raises_the_error_uncaught'),
                        _probe('test_meets_the_error_and_passes'),
                        _probe('test_makes_the_error_on_purpose_and_passes'))
    assert ran.returncode == 1, ran.stdout[-3000:]
    assert _counts(summary) == {'passed': 1, 'skipped': 2}, summary
    assert ran.stdout.count('= BioNetGen =') == 1, ran.stdout[-3000:]
    assert '2 tests were skipped' in ran.stdout


def test_without_bng2_a_teardown_failure_of_its_own_is_not_hidden():
    """The test met the BNG2.pl error, so its call is skipped; its teardown then failed for a
    reason of its own, which must still be reported as an error."""
    ran, summary = _run(_probe('test_meets_the_error_then_its_teardown_fails'))
    assert ran.returncode == 1, ran.stdout[-3000:]
    assert _counts(summary) == {'skipped': 1, 'error': 1}, summary


def test_without_bng2_a_bngpath_lookup_counts_only_in_a_test():
    ran, summary = _run(_probe('test_looks_bngpath_up_itself'),
                        _probe('test_meets_a_bngpath_lookup_inside_pybnf'))
    assert ran.returncode == 1, ran.stdout[-3000:]
    assert _counts(summary) == {'failed': 1, 'skipped': 1}, summary
    assert 'FAILED %s' % _probe('test_meets_a_bngpath_lookup_inside_pybnf') in ran.stdout


def test_a_test_skipped_for_want_of_bng2_is_rerun_by_lf(tmp_path):
    """It never ran, so --lf must still select it once BioNetGen is set up."""
    cache = tmp_path / 'cache'
    first, _ = _run(_probe('test_raises_the_error_uncaught'),
                    _probe('test_makes_the_error_on_purpose_and_passes'), cache_dir=cache)
    assert first.returncode == 1, first.stdout[-3000:]
    again, summary = _run('--lf', _probe('test_raises_the_error_uncaught'),
                          _probe('test_makes_the_error_on_purpose_and_passes'),
                          bngpath=_bng2_folder(tmp_path), cache_dir=cache)
    # The stand-in fails even with BNG2.pl set up, as it names a BNG2.pl that is nowhere.
    assert _counts(summary) == {'failed': 1, 'deselected': 1}, summary
