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
    if (_bng2_skipped and not hasattr(session.config, 'workerinput')
            and session.exitstatus == pytest.ExitCode.OK):
        session.exitstatus = pytest.ExitCode.TESTS_FAILED


# ---------------------------------------------------------------------------------------------
# BNG2.pl (#1128)
# ---------------------------------------------------------------------------------------------
# Most of the suite loads a BNGL model, and loading one runs BNG2.pl. Without BioNetGen, each of
# several hundred tests used to fail on its own with the same error. Where BNG2.pl is not set up,
# a test phase (setup, call or teardown) that meets one of PyBNF's errors for a BNG2.pl it cannot
# find or run is reported as skipped, whether it then failed or passed: a pass that met the
# error did not test what it is about. The session ends with one note saying how to set BioNetGen
# up, and a non-zero exit status, so that such a run is never taken for a pass. A test that makes
# the error on purpose is marked makes_bng2_error and left alone. Where BNG2.pl is set up, as in
# every CI job, nothing here is installed, and no result changes.

_BNG2_PROBLEM = _bng2.setup_problem()
_BNG2_SKIP_REASON = 'needs BioNetGen, and %s (see the BioNetGen note at the end)' % _BNG2_PROBLEM
_bng2_skipped = set()       # node ids, so a test with two skipped phases is counted once
_bng2_met = {'in_this_phase': False}
_session = {'config': None}


def _note_bng2_error():
    _bng2_met['in_this_phase'] = True


if _BNG2_PROBLEM is not None:
    _bng2.record_bng2_errors(_note_bng2_error)


def pytest_configure(config):
    _session['config'] = config


def _new_phase():
    _bng2_met['in_this_phase'] = False


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_setup(item):
    del item
    _new_phase()


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_call(item):
    del item
    _new_phase()


@pytest.hookimpl(tryfirst=True)
def pytest_runtest_teardown(item, nextitem):
    del item, nextitem
    _new_phase()


def pytest_report_header(config):
    del config
    if _BNG2_PROBLEM is not None:
        return ('BNG2.pl: not set up (%s). Tests that need it will be skipped, and the run '
                'will end with a non-zero exit status.' % _BNG2_PROBLEM)
    return None


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    if _BNG2_PROBLEM is None or item.get_closest_marker('makes_bng2_error') is not None:
        return
    report = outcome.get_result()
    if report.skipped:
        return
    met = _bng2_met['in_this_phase'] or (call.excinfo is not None and
                                         _bng2.says_bng2_is_missing(call.excinfo.value))
    if met:
        # pytest's own skips give the line 1-based; item.location is 0-based.
        report.outcome = 'skipped'
        report.longrepr = (str(item.path), (item.location[1] or 0) + 1,
                           'Skipped: ' + _BNG2_SKIP_REASON)


@pytest.hookimpl(trylast=True)
def pytest_runtest_logreport(report):
    if not (report.skipped and isinstance(report.longrepr, tuple)
            and report.longrepr[2].endswith(_BNG2_SKIP_REASON)):
        return
    _bng2_skipped.add(report.nodeid)
    # Keep the test in --lf's list: it has not run, and should when BioNetGen is set up. Last,
    # after the cache plugin has taken the skip as the test's having stopped failing.
    config = _session['config']
    lastfailed = config.pluginmanager.get_plugin('lfplugin') if config is not None else None
    if lastfailed is not None:
        lastfailed.lastfailed[report.nodeid] = True


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    del exitstatus, config
    count = len(_bng2_skipped)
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


# ---------------------------------------------------------------------------------------------
# bngsim's two ODE engines
# ---------------------------------------------------------------------------------------------
# bngsim is replacing the engine it runs a model's switches and events on (lanl/bngsim#1781):
# today's, ``Simulator(switches='live')``, by the held one, which lanl/bngsim#2060 will make the
# default. PyBNF passes no ``switches=`` and takes whichever is the default, so a test of what
# PyBNF asks of bngsim can be run on each with these fixtures.

@pytest.fixture(params=['live', 'held'])
def bngsim_engine(request, monkeypatch):
    """Run the test once on each of bngsim's two ODE engines, as if it were the default.

    PyBNF keeps one prepared bngsim model per SBML text for the whole process. Those are dropped
    before and after, so that no test is handed a model that was prepared on the other engine."""
    import bngsim

    from pybnf import bngsim_sbml_model

    def forget_prepared_models():
        bngsim_sbml_model._ENGINE_TEMPLATE_CACHE.clear()
        bngsim_sbml_model._ENGINE_TEMPLATE_WARM_ATTEMPTED.clear()

    real = bngsim.Simulator

    def on_this_engine(model, method='ode', **kwargs):
        if method == 'ode':
            kwargs.setdefault('switches', request.param)
        return real(model, method=method, **kwargs)

    monkeypatch.setattr(bngsim, 'Simulator', on_this_engine)
    forget_prepared_models()
    yield request.param
    forget_prepared_models()


@pytest.fixture
def clones_inherit(bngsim_engine):
    """Skip the test on a held engine whose clones do not inherit yet.

    Every bngsim gives a clone the compiled code and the Jacobian that a ``Simulator`` made for
    its parent on today's engine. The held engine does since lanl/bngsim#2505, which no release
    up to 0.21.0 has."""
    import bngsim

    if (bngsim_engine == 'held' and bngsim.__version__ in ('0.20.0', '0.21.0')
            and not hasattr(bngsim.Model, '_held_kept')):
        pytest.skip('on the held engine of bngsim %s a clone inherits nothing (lanl/bngsim#2505)'
                    % bngsim.__version__)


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
