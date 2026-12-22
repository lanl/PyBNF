"""Whether BioNetGen's BNG2.pl is set up for the test suite, and whether an error says it is not.

Loading any configuration that names a BNGL model runs ``BNG2.pl -v``
(``Configuration._load_simulators``), so most of the suite needs BioNetGen. PyBNF finds BNG2.pl
through the ``bng_command`` key, whose default is ``$BNGPATH/BNG2.pl``. Where it is not set up,
``tests/conftest.py`` reports a test that fails with one of the errors below as skipped, and ends
the session with one message saying how to set it up (#1128).
"""
import os
from pathlib import Path

from pybnf.printing import PybnfError

INSTALL_URL = 'https://lanl.github.io/PyBNF/installation.html#bionetgen'
_TESTS_DIR = Path(__file__).resolve().parent

# The opening words of the three errors Configuration._load_simulators raises when BNG2.pl
# cannot be run: no location given, nothing at the location, and a file there that fails.
_BNG2_ERRORS = (
    'The location of the BioNetGen simulator (BNG2.pl) is not specified',
    'The BioNetGen simulator (BNG2.pl) was not found at the specified location',
    'BioNetGen failed to execute',
)
# And the middle of the one pybnf.petab._bng_species.locate_bng2 raises, whose opening words
# name what needed BioNetGen.
_PETAB_BNG2_ERROR = ' needs BioNetGen: a PEtab mapping table must name a species'


def is_bng2_message(text):
    """True if ``text`` is the message of one of PyBNF's errors for a BNG2.pl it cannot find
    or run."""
    text = str(text)
    return text.startswith(_BNG2_ERRORS) or _PETAB_BNG2_ERROR in text


def setup_problem(environ=None):
    """What is wrong with this environment's BNG2.pl, or None if ``$BNGPATH/BNG2.pl`` is a file.

    This is the location PyBNF's default ``bng_command`` names, so None means a configuration
    that does not set ``bng_command`` itself finds a BNG2.pl."""
    environ = os.environ if environ is None else environ
    bngpath = environ.get('BNGPATH', '')
    if not bngpath:
        return 'BNGPATH is not set'
    if not (Path(bngpath) / 'BNG2.pl').is_file():
        return 'BNGPATH is %s, which holds no BNG2.pl' % bngpath
    return None


def says_bng2_is_missing(error):
    """True if ``error``, or an error it was raised from or while handling, is one of PyBNF's
    errors for a BNG2.pl it cannot find or run, or a test's own ``os.environ['BNGPATH']``
    finding no BNGPATH.

    The chain matters: ``pytest.raises(..., match=...)`` that meets a different PybnfError
    raises an AssertionError while handling it."""
    seen = set()
    while error is not None and id(error) not in seen:
        seen.add(id(error))
        if isinstance(error, PybnfError) and is_bng2_message(error.log_message):
            return True
        if (isinstance(error, KeyError) and error.args == ('BNGPATH',)
                and _looked_up_by_a_test(error)):
            return True
        error = error.__cause__ or error.__context__
    return False


def _looked_up_by_a_test(error):
    """True if the code that looked BNGPATH up, the last frame of ``error``'s traceback outside
    the ``os`` module, is in a file under tests/. The same KeyError raised inside PyBNF would be
    a bug of PyBNF's, which a session without BNG2.pl must report, not skip."""
    tb, last = error.__traceback__, None
    while tb is not None:
        filename = tb.tb_frame.f_code.co_filename
        if not filename.startswith('<frozen') and Path(filename).name != 'os.py':
            last = filename
        tb = tb.tb_next
    return last is not None and Path(last).resolve().is_relative_to(_TESTS_DIR)


def record_bng2_errors(on_error):
    """Make every PybnfError created with one of those messages call ``on_error()``.

    Many tests catch the PybnfError a load raises and then assert on its message, so when
    BNG2.pl is missing they fail with an assertion that holds no trace of the error. Noting
    each such error as it is made tells the session that the test met it. Only for a session
    without BNG2.pl: tests/conftest.py does not call this where BNG2.pl is set up."""
    original = PybnfError.__init__
    if getattr(original, 'records_bng2_errors', False):
        return

    def __init__(self, log_message, *args, **kwargs):
        original(self, log_message, *args, **kwargs)
        if is_bng2_message(log_message):
            on_error()
    __init__.records_bng2_errors = True
    PybnfError.__init__ = __init__
