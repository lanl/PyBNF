"""Stand-in tests for tests/test_missing_bng2_review_1128.py, which runs them in a subprocess.

The file name does not match ``test_*.py``, so a normal run does not collect it; pytest collects
it only when a subprocess names it on the command line.
"""
import os
from pathlib import Path

import pytest

from pybnf.petab._bng_species import locate_bng2
from pybnf.printing import PybnfError

_PYBNF = Path(__file__).resolve().parent.parent / 'pybnf'


def _meet_the_bng2_error():
    """Make the error PyBNF raises for a BNG2.pl it cannot find, and catch it."""
    with pytest.raises(PybnfError, match='needs BioNetGen'):
        locate_bng2({'bng_command': '/nowhere/BNG2.pl'})


def test_meets_the_error_and_passes():
    _meet_the_bng2_error()


@pytest.mark.makes_bng2_error
def test_makes_the_error_on_purpose_and_passes():
    _meet_the_bng2_error()


def test_fails_for_its_own_reason():
    assert 1 == 2, 'a failure of its own'


def test_meets_the_error_then_fails_for_its_own_reason():
    _meet_the_bng2_error()
    assert 1 == 2, 'a failure of its own'


@pytest.mark.makes_bng2_error
def test_makes_the_error_on_purpose_then_fails_for_its_own_reason():
    _meet_the_bng2_error()
    assert 1 == 2, 'a failure of its own'


def test_raises_the_error_uncaught():
    locate_bng2({'bng_command': '/nowhere/BNG2.pl'})


@pytest.fixture
def teardown_that_fails():
    yield
    raise RuntimeError('a teardown failure of its own')


def test_meets_the_error_then_its_teardown_fails(teardown_that_fails):
    _meet_the_bng2_error()


def test_looks_bngpath_up_itself():
    os.environ['BNGPATH']


def test_meets_a_bngpath_lookup_inside_pybnf():
    """A KeyError('BNGPATH') from code in pybnf/ is a bug of PyBNF's, not a missing BNG2.pl."""
    code = compile("import os\nos.environ['BNGPATH']\n", str(_PYBNF / 'stand_in.py'), 'exec')
    exec(code, {})
