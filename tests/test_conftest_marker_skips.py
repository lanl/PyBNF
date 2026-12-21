"""Every marker that pyproject.toml documents as needing a dependency skips without it.

conftest.py turns a marker such as ``petab`` or ``bionetgen`` into a skip when the dependency it
names is missing. A marker that pyproject.toml documents as "requires ..." but that conftest.py
does not map is silently ignored, so a test that relies on it fails instead of skipping. The
``arviz`` marker was such a marker: tests/test_strided_transcendentals.py carried it and failed
with an ImportError where arviz was not installed.

The oracle is pyproject.toml's own description of each marker, not conftest.py.
"""
import importlib.util
import shutil
import tomllib
from pathlib import Path

from . import conftest

_PYPROJECT = Path(__file__).resolve().parents[1] / 'pyproject.toml'


def _markers_that_require_a_dependency():
    with open(_PYPROJECT, 'rb') as f:
        markers = tomllib.load(f)['tool']['pytest']['ini_options']['markers']
    names = set()
    for line in markers:
        name, description = line.split(':', 1)
        if description.strip().startswith('requires '):
            names.add(name.strip())
    return names


def test_the_marker_list_is_read():
    # A guard on the reader above: if pyproject.toml's wording changes so that no marker
    # matches, the next test would pass without checking anything.
    assert {'arviz', 'petab', 'bionetgen', 'roadrunner', 'bngsim'} <= (
        _markers_that_require_a_dependency())


def test_every_dependency_marker_skips_when_nothing_is_installed(monkeypatch):
    for flag in ('BNGSIM_AVAILABLE', 'BNGSIM_HAS_NFSIM', 'BNGSIM_HAS_RULEMONKEY',
                 'BNGSIM_HAS_SBML', 'BNGSIM_HAS_ANTIMONY'):
        monkeypatch.setattr(conftest._bngsim_caps, flag, False)
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name, *args, **kwargs: None)
    monkeypatch.setattr(shutil, 'which', lambda name, *args, **kwargs: None)
    reasons = conftest._marker_skip_reasons()
    missing = _markers_that_require_a_dependency() - set(reasons)
    assert not missing, (
        'pyproject.toml says these markers require a dependency, but conftest.py never skips '
        'them: %s' % sorted(missing))
    assert all(reasons[name] for name in reasons)


def test_no_dependency_marker_skips_when_everything_is_installed(monkeypatch):
    for flag in ('BNGSIM_AVAILABLE', 'BNGSIM_HAS_NFSIM', 'BNGSIM_HAS_RULEMONKEY',
                 'BNGSIM_HAS_SBML', 'BNGSIM_HAS_ANTIMONY'):
        monkeypatch.setattr(conftest._bngsim_caps, flag, True)
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name, *args, **kwargs: object())
    monkeypatch.setattr(shutil, 'which', lambda name, *args, **kwargs: '/bin/' + name)
    assert conftest._marker_skip_reasons() == {}
