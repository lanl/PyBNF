"""Tests from the ninth independent review of the #956 fix.

``_override_symbol`` names no parameter for a token without names (a number), before
libpetab-python's parser sees it. These tests ask whether that reading and the parser agree.

1. Every token ``float()`` reads that libpetab-python can read at all is not a symbol
   there either: signs, ``inf``/``nan``, exponents, underscores, digits outside ASCII,
   outer whitespace.
2. A name ``float()`` would read as a number, alone, is still an id (``infinity``, ``Infinity``).
3. ``+infinity`` (any letter case): PEtab math has no ``infinity`` literal (only ``inf``), so
   libpetab-python reads the parameter ``infinity``, and so does the check, in a column that
   stays text. pandas reads a column of only ``infinity`` or ``+infinity`` as numbers, and
   libpetab-python then refuses the row, where the check allows it (strict ``xfail``).
4. ``import_job`` as a whole returns at once on a numeric cell with a huge exponent, in both
   columns (child process), and the check returns at once on one in parentheses.
5. A huge number beside a name (``sd + 1e999999999``) still reaches the parser and does not
   return; libpetab-python does not return on it either. Strict ``xfail`` (child process).
"""
import os
import subprocess
import sys

import pytest

pytest.importorskip('petab.v2')

import sympy as sp  # noqa: E402
from petab.v2.core import Measurement  # noqa: E402

import pybnf  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(pybnf.__file__))),
                                'tests'))
import test_reviewer_956_r7 as r7  # noqa: E402

from pybnf.petab._parameter_ids import _override_symbol  # noqa: E402

EST, FIX = r7.EST, r7.FIX


def _libpetab_cell(token):
    """What libpetab-python's measurements table reads from a one-token cell: the id when it
    is one Symbol, None for anything else, 'ERROR' when the row cannot be read."""
    try:
        m = Measurement(observable_id='o', time=1, measurement=1, observable_parameters=token)
    except Exception:
        return 'ERROR'
    (expr,) = m.observable_parameters
    return str(expr) if isinstance(expr, sp.Symbol) else None


# ---------------------------------------------------------------------------
# 1. What float() reads, libpetab-python does not read as a symbol
# ---------------------------------------------------------------------------

FLOAT_READS = ['nan', 'NaN', 'NAN', '+nan', '-nan', 'inf', 'Inf', 'INF', '+inf', '-inf',
               '-infinity', '-Infinity', '1_000', '1_0', '1_000.5', '1e1_0', '+1_0',
               ' 1 ', '\t1\n', '١٢', '+١', '１', '٣.١', '1e١',
               '+1', '-1', '+.5', '-.5e3', '1.', '.1', '1.e3', '1e3', '1E3', '1e+3',
               '1e400', '-1e400', '1e-400', '0e999999999']
FLOAT_DOES_NOT_READ = ['0x10', '0b1', '0o7', '1j', '1L', '1 0', '1__0', '1_', '1e', '.', '+', '-',
                       '²', '½', '①']


@pytest.mark.parametrize('token', FLOAT_READS)
def test_a_token_float_reads_is_no_symbol_to_libpetab(token):
    float(token)
    assert _libpetab_cell(token) in (None, 'ERROR')
    assert _override_symbol(token) is None


@pytest.mark.parametrize('token', FLOAT_DOES_NOT_READ)
def test_a_malformed_number_names_none_and_does_not_escape(token):
    with pytest.raises(ValueError):
        float(token)
    assert _libpetab_cell(token) == 'ERROR'
    assert _override_symbol(token) is None


# ---------------------------------------------------------------------------
# 2. A name float() would read, alone, is still an id
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('token', ['infinity', 'Infinity', 'INFINITY', 'iNfInItY'])
def test_a_bare_name_float_reads_as_a_number_is_still_an_id(token):
    assert float(token) == float('inf')
    assert _libpetab_cell(token) == token
    assert _override_symbol(token) == token


@pytest.mark.parametrize('token, name', [
    ('+ infinity', 'infinity'), ('++infinity', 'infinity'), ('(infinity)', 'infinity'),
    ('infinity+0', 'infinity'), ('+inf_', 'inf_'), ('+infinit', 'infinit'), ('+nan_', 'nan_'),
    ('_1', '_1'), ('e3', 'e3')])
def test_a_token_near_a_float_spelling_names_what_libpetab_reads(token, name):
    assert _libpetab_cell(token) == name
    assert _override_symbol(token) == name


# ---------------------------------------------------------------------------
# 3. `+infinity`: float() reads a number, libpetab-python reads the parameter `infinity`
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('token', ['+infinity', '+Infinity', '+INFINITY'])
def test_plus_infinity_names_the_parameter_as_libpetab_reads_it(token):
    assert _libpetab_cell(token) == token[1:]
    assert _override_symbol(token) == token[1:]


def _problem(root, column, cell, params, mixed):
    """r7's problem with `cell` on every measurement row, or (mixed) on rows 2-4 with `b` on
    row 1. pandas reads a column whose every cell float() reads as numbers, before
    libpetab-python's parser sees it; a mixed column stays text."""
    yaml = r7._problem(root, column, cell, params + ('b' + EST if mixed else ''))
    if mixed:
        path = root / 'measurements.tsv'
        lines = path.read_text().splitlines()
        lines[1] = lines[1].rsplit('\t', 1)[0] + '\tb'
        path.write_text('\n'.join(lines) + '\n')
    return yaml


@pytest.mark.parametrize('column', ['noise', 'obs'])
def test_control_a_row_named_infinity_by_a_bare_token_in_a_text_column_is_allowed(tmp_path, column):
    yaml = _problem(tmp_path / 'p', column, 'infinity', 'k' + EST + 'infinity' + EST, True)
    assert r7.libpetab_refused(yaml) == set()
    assert r7.importer_refused(yaml, tmp_path / 'out') == set()


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('how', [EST, FIX])
def test_a_row_named_only_through_plus_infinity_is_allowed_as_libpetab_allows_it(
        tmp_path, column, how):
    # Like `+sd` naming `sd`, which the PR text and docs say is allowed with the petab extra.
    # The column is text (another row holds `b`), so libpetab-python's parser reads the token.
    yaml = _problem(tmp_path / 'p', column, '+infinity', 'k' + EST + 'infinity' + how, True)
    assert r7.libpetab_refused(yaml) == set()
    assert r7.importer_refused(yaml, tmp_path / 'out') == set()


@pytest.mark.xfail(strict=True, reason='pandas reads a column of only `+infinity` as numbers, '
                   'so libpetab-python refuses the row; the check reads the token as text')
@pytest.mark.parametrize('column', ['noise', 'obs'])
def test_a_column_of_only_plus_infinity_is_numbers_to_libpetab_too(tmp_path, column):
    yaml = _problem(tmp_path / 'p', column, '+infinity', 'k' + EST + 'infinity' + EST, False)
    assert r7.libpetab_refused(yaml) == {'infinity'}
    assert r7.importer_refused(yaml, tmp_path / 'out') == {'infinity'}


@pytest.mark.xfail(strict=True, reason='a bare token is an id before anything else; pandas '
                   'reads a column of only `infinity` as numbers, so libpetab-python refuses '
                   'the row')
@pytest.mark.parametrize('column', ['noise', 'obs'])
def test_a_column_of_only_bare_infinity_is_numbers_to_libpetab(tmp_path, column):
    yaml = _problem(tmp_path / 'p', column, 'infinity', 'k' + EST + 'infinity' + EST, False)
    assert r7.libpetab_refused(yaml) == {'infinity'}
    assert r7.importer_refused(yaml, tmp_path / 'out') == {'infinity'}


# ---------------------------------------------------------------------------
# 4. import_job as a whole on a huge-exponent number
# ---------------------------------------------------------------------------

_IMPORT = '''
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import test_reviewer_956_r7 as r7
from pybnf.petab import import_job
root = Path(sys.argv[2])
yaml = r7._problem(root / 'p', sys.argv[3], sys.argv[4], 'k' + r7.EST)
import_job(yaml, root / 'out')
print('IMPORTED', r7._conf_lines(root / 'out', 'observable:'))
'''


def _import_in_child(tmp_path, column, token, timeout):
    tests = os.path.dirname(os.path.abspath(r7.__file__))
    try:
        return subprocess.run([sys.executable, '-c', _IMPORT, tests, str(tmp_path), column, token],
                              capture_output=True, text=True, timeout=timeout, env=os.environ)
    except subprocess.TimeoutExpired:
        return None


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('token', ['1e999999999', '1e-999999999', '-1e999999999'])
def test_import_job_returns_on_a_numeric_cell_with_a_huge_exponent(tmp_path, column, token):
    # r8 times _override_symbol alone; the tables are read by more than that function.
    done = _import_in_child(tmp_path, column, token, 60)
    assert done is not None, 'import_job gave no answer in 60 s'
    assert 'IMPORTED' in done.stdout, done.stderr[-400:]


# ---------------------------------------------------------------------------
# 5. A huge number: without names it skips the parser; beside a name it reaches it
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('token', ['(1e999999999)', '+(1e999999999)', '9^9^9^9'])
def test_a_huge_number_without_names_is_read_at_once(token):
    code = ('import sys; from pybnf.petab._parameter_ids import _override_symbol; '
            'print(_override_symbol(sys.argv[1]))')
    try:
        done = subprocess.run([sys.executable, '-c', code, token], capture_output=True,
                              text=True, timeout=10, env=os.environ)
    except subprocess.TimeoutExpired:
        pytest.fail('no answer in 10 s')
    assert done.stdout.strip() == 'None'


@pytest.mark.xfail(strict=True, reason='a huge number beside a name goes to sympify_petab, which '
                   'builds the exact power of ten and does not return (libpetab-python neither)')
def test_a_huge_number_beside_a_name_is_read_at_once():
    code = ('import sys; from pybnf.petab._parameter_ids import _override_symbol; '
            'print(_override_symbol(sys.argv[1]))')
    try:
        done = subprocess.run([sys.executable, '-c', code, 'sd + 1e999999999'],
                              capture_output=True, text=True, timeout=10, env=os.environ)
    except subprocess.TimeoutExpired:
        pytest.fail('no answer in 10 s')
    assert done.stdout.strip() == 'sd'
