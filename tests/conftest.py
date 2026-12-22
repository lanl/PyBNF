import importlib.util
import shutil
from pathlib import Path

import pytest

from pybnf import _bngsim_caps

from . import _bng2


_ROOT_DIR = Path(__file__).resolve().parent.parent
_TESTS_DIR = Path(__file__).resolve().parent
_BNGL_LINK = _ROOT_DIR / 'bngl_files'
_created_bngl_link = False


def pytest_sessionstart(session):
    """Expose tests/bngl_files at the repo root for legacy relative-path tests."""
    del session
    global _created_bngl_link

    if not _BNGL_LINK.exists():
        _BNGL_LINK.symlink_to(_TESTS_DIR / 'bngl_files', target_is_directory=True)
        _created_bngl_link = True


def pytest_sessionfinish(session, exitstatus):
    del exitstatus
    if _created_bngl_link and _BNGL_LINK.is_symlink():
        _BNGL_LINK.unlink()
    # A session that skipped tests for want of BNG2.pl is not a pass (#1128). Set on the
    # controller only: under xdist a worker's exit status is not the run's.
    if (_bng2_skips['count'] and not hasattr(session.config, 'workerinput')
            and session.exitstatus == pytest.ExitCode.OK):
        session.exitstatus = pytest.ExitCode.TESTS_FAILED


# ---------------------------------------------------------------------------------------------
# BNG2.pl (#1128)
# ---------------------------------------------------------------------------------------------
# Most of the suite loads a BNGL model, and loading one runs BNG2.pl. Without BioNetGen, each of
# several hundred tests used to fail on its own with the same error. Where BNG2.pl is not set up,
# a test that fails with that error is reported as skipped instead, and the session ends with one
# message saying how to set it up and a non-zero exit status, so that such a run is never taken
# for a pass. Where BNG2.pl is set up, as in every CI job, nothing here changes any result.

_BNG2_PROBLEM = _bng2.setup_problem()
_BNG2_SKIP_REASON = 'needs BioNetGen, and %s (see the BioNetGen note at the end)' % _BNG2_PROBLEM
_bng2_skips = {'count': 0}
_bng2_met = {'in_this_test': False}


def _note_bng2_error():
    _bng2_met['in_this_test'] = True


if _BNG2_PROBLEM is not None:
    _bng2.record_bng2_errors(_note_bng2_error)


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_setup(item):
    del item
    _bng2_met['in_this_test'] = False


def pytest_report_header(config):
    del config
    if _BNG2_PROBLEM is not None:
        return ('BNG2.pl: not set up (%s). Tests that load a BNGL model will be skipped, and '
                'the run will end with a non-zero exit status.' % _BNG2_PROBLEM)
    return None


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    if _BNG2_PROBLEM is None or call.excinfo is None:
        return
    report = outcome.get_result()
    if report.failed and (_bng2_met['in_this_test']
                          or _bng2.says_bng2_is_missing(call.excinfo.value)):
        report.outcome = 'skipped'
        report.longrepr = (str(item.path), item.location[1] or 0,
                           'Skipped: ' + _BNG2_SKIP_REASON)


def pytest_runtest_logreport(report):
    if (report.skipped and isinstance(report.longrepr, tuple)
            and report.longrepr[2].endswith(_BNG2_SKIP_REASON)):
        _bng2_skips['count'] += 1


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    del exitstatus, config
    count = _bng2_skips['count']
    if not count:
        return
    terminalreporter.section('BioNetGen', sep='=', red=True, bold=True)
    terminalreporter.line(
        '%d test%s skipped because %s needs BioNetGen\'s BNG2.pl, and %s. Most of the suite '
        'loads a BNGL model, which runs BNG2.pl. Install BioNetGen (%s), set BNGPATH to the '
        'folder that holds BNG2.pl, and put that folder on PATH as well (the tests marked '
        'bionetgen look for it there). Until then this run counts as failed.'
        % (count, ' was' if count == 1 else 's were', 'it' if count == 1 else 'each',
           _BNG2_PROBLEM, _bng2.INSTALL_URL), red=True)


def _marker_skip_reasons():
    """Map marker name → skip reason string (None means dependency present)."""
    reasons = {}

    if not _bngsim_caps.BNGSIM_AVAILABLE:
        reasons['bngsim'] = _bngsim_caps.BNGSIM_ERROR or 'bngsim is not available'
    if not _bngsim_caps.BNGSIM_HAS_NFSIM:
        reasons['bngsim_nfsim'] = 'bngsim NFsim backend is not available'
    if not _bngsim_caps.BNGSIM_HAS_RULEMONKEY:
        reasons['bngsim_rulemonkey'] = 'bngsim RuleMonkey backend is not available'
    if not _bngsim_caps.BNGSIM_HAS_SBML:
        reasons['bngsim_sbml'] = (
            _bngsim_caps.BNGSIM_SBML_ERROR
            or 'bngsim SBML backend is not available'
        )
    if not _bngsim_caps.BNGSIM_HAS_ANTIMONY:
        reasons['bngsim_antimony'] = (
            _bngsim_caps.BNGSIM_ANTIMONY_ERROR
            or 'bngsim Antimony backend is not available'
        )
    if importlib.util.find_spec('roadrunner') is None:
        reasons['roadrunner'] = 'libroadrunner is not installed'
    if shutil.which('BNG2.pl') is None:
        reasons['bionetgen'] = 'BNG2.pl is not on PATH'
    # Absent, not broken: a petab or arviz that is installed but fails to import still fails
    # the tests that need it, rather than skipping them.
    if importlib.util.find_spec('petab') is None:
        reasons['petab'] = 'the optional petab extra is not installed (pip install pybnf[petab])'
    if importlib.util.find_spec('arviz') is None:
        reasons['arviz'] = 'the optional arviz extra is not installed (pip install pybnf[arviz])'

    return reasons


def pytest_collection_modifyitems(config, items):
    """Auto-skip tests whose marker's dependency isn't satisfied.

    Centralises the BNGSIM_HAS_X / roadrunner / BNG2.pl checks so individual
    tests can just declare ``@pytest.mark.bngsim_sbml`` etc. without each
    re-deriving the skip condition. The dispatch table lives here (and
    imports the capability flags from ``pybnf._bngsim_caps``) so adding a
    new dependency-conditional marker is a one-line change.
    """
    del config
    reasons = _marker_skip_reasons()
    if not reasons:
        return
    for item in items:
        for marker in item.iter_markers():
            reason = reasons.get(marker.name)
            if reason is not None:
                item.add_marker(pytest.mark.skip(reason=reason))
                break
