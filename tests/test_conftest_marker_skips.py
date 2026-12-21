"""Every marker that pyproject.toml documents as needing a dependency skips without it.

conftest.py turns a marker such as ``petab`` or ``bionetgen`` into a skip when the dependency it
names is missing. A marker that pyproject.toml documents as "requires ..." but that conftest.py
does not map is silently ignored, so a test that relies on it fails instead of skipping. The
``arviz`` marker was such a marker: tests/test_strided_transcendentals.py carried it and failed
with an ImportError where arviz was not installed.

The oracle is pyproject.toml's own description of each marker, not conftest.py. The first tests
answer every dependency question the same way, so they show that each marker has a skip but not
that the skip asks about the right package; the later tests remove one package at a time.
"""
import importlib.util
import shutil
import tomllib
from pathlib import Path

import pytest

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


# Marker -> the importable module whose absence must skip it, written out by hand from
# pyproject.toml's descriptions ("requires libroadrunner", "requires the optional petab extra",
# "requires the optional arviz extra").
_PACKAGE_MARKERS = {'arviz': 'arviz', 'petab': 'petab', 'roadrunner': 'roadrunner'}


def _everything_but_packages_present(monkeypatch):
    for flag in ('BNGSIM_AVAILABLE', 'BNGSIM_HAS_NFSIM', 'BNGSIM_HAS_RULEMONKEY',
                 'BNGSIM_HAS_SBML', 'BNGSIM_HAS_ANTIMONY'):
        monkeypatch.setattr(conftest._bngsim_caps, flag, True)
    monkeypatch.setattr(shutil, 'which', lambda name, *args, **kwargs: '/bin/' + name)


def _only_missing(monkeypatch, missing):
    monkeypatch.setattr(importlib.util, 'find_spec',
                        lambda name, *args, **kwargs: None if name == missing else object())


@pytest.mark.parametrize('marker, module', sorted(_PACKAGE_MARKERS.items()))
def test_a_missing_package_skips_its_own_marker_and_no_other(monkeypatch, marker, module):
    _everything_but_packages_present(monkeypatch)
    _only_missing(monkeypatch, module)
    reasons = conftest._marker_skip_reasons()
    assert set(reasons) == {marker}
    assert module in reasons[marker]


def test_every_skip_in_conftest_is_a_registered_marker(monkeypatch):
    # A skip filed under a misspelled or unregistered marker name would never match a test.
    for flag in ('BNGSIM_AVAILABLE', 'BNGSIM_HAS_NFSIM', 'BNGSIM_HAS_RULEMONKEY',
                 'BNGSIM_HAS_SBML', 'BNGSIM_HAS_ANTIMONY'):
        monkeypatch.setattr(conftest._bngsim_caps, flag, False)
    monkeypatch.setattr(importlib.util, 'find_spec', lambda name, *args, **kwargs: None)
    monkeypatch.setattr(shutil, 'which', lambda name, *args, **kwargs: None)
    with open(_PYPROJECT, 'rb') as f:
        lines = tomllib.load(f)['tool']['pytest']['ini_options']['markers']
    registered = {line.split(':', 1)[0].strip() for line in lines}
    assert set(conftest._marker_skip_reasons()) <= registered


class _Item:
    """The two methods of a collected pytest item that the collection hook uses."""

    def __init__(self, *marker_names):
        self._markers = [getattr(pytest.mark, name).mark for name in marker_names]
        self.added = []

    def iter_markers(self):
        return iter(self._markers)

    def add_marker(self, marker):
        self.added.append(marker)


def test_the_collection_hook_skips_an_arviz_test_when_only_arviz_is_missing(monkeypatch):
    _everything_but_packages_present(monkeypatch)
    _only_missing(monkeypatch, 'arviz')
    needs_arviz = _Item('arviz')
    needs_arviz_among_others = _Item('parametrize', 'arviz')
    needs_petab = _Item('petab')
    needs_nothing = _Item('parametrize')
    conftest.pytest_collection_modifyitems(
        None, [needs_arviz, needs_arviz_among_others, needs_petab, needs_nothing])
    for item in (needs_arviz, needs_arviz_among_others):
        assert [m.name for m in item.added] == ['skip']
        assert 'pybnf[arviz]' in item.added[0].kwargs['reason']
    assert needs_petab.added == []
    assert needs_nothing.added == []
