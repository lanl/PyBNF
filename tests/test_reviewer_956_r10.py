"""Tests from the tenth independent review of the #956 fix.

``_override_symbol`` now returns None, before libpetab-python's parser sees the token, for a
token in which ``petab_math_symbols`` finds no names. These tests ask whether "no names"
and libpetab-python 0.11.0 agree.

1. A token without names is never one Symbol to libpetab-python: numbers, the literals in any
   letter case, operations and function calls on them, unknown functions, malformed text.
2. A token without names never reaches the parser (the parser is replaced by a recorder), also
   the ones on which libpetab-python does not return; a token with a name does reach it.
3. Every token libpetab-python reads as one Symbol has that name to ``petab_math_symbols`` too
   and ``_override_symbol`` gives it: near-literals (``inf_``, ``nanny``, ``Time``), function
   names used as ids (``exp``), reductions with literals (``min(sd, inf)``).
4. A seeded random sweep of short tokens: the two readings agree on every one, except a bare
   token with a letter outside ASCII (an id here, unreadable there; stated in the PR text).
5. Through ``import_job``, in a column that stays text: a row named only by a token without
   names is refused, as libpetab-python's valid set leaves it out. A row whose id is a
   reserved keyword of PEtab other than ``time`` and the literals (``Time``, ``exp``) is
   allowed when a table names it, where libpetab-python cannot load the table (strict
   ``xfail``; the same on main).
6. ``import_job`` as a whole answers on a huge number in parentheses or in a function call in
   a ``noiseParameters`` cell (child process). In a constant ``observableParameters`` cell it
   gives no answer: the check passes the token at once, and the substitution into the formula
   then hands it to libpetab-python's parser, as on main (strict ``xfail``, 20 s).
7. Deep nesting does not escape: libpetab-python's parser raises RecursionError, which the
   check reads as "names no parameter".
"""
import os
import random
import sys

import pytest

pytest.importorskip('petab.v2')

import sympy as sp  # noqa: E402
from petab.v2.core import Measurement  # noqa: E402

import pybnf  # noqa: E402

TESTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(pybnf.__file__))), 'tests')
sys.path.insert(0, TESTS)
import test_reviewer_956_r7 as r7  # noqa: E402
import test_reviewer_956_r9 as r9  # noqa: E402

from pybnf.petab import _parameter_ids  # noqa: E402
from pybnf.petab._parameter_ids import _override_symbol, petab_math_symbols  # noqa: E402

EST = r7.EST


def _libpetab_cell(token):
    """The id when libpetab-python's measurements table reads a one-token cell as one Symbol,
    None for any other expression, 'ERROR' when it cannot read the cell."""
    try:
        m = Measurement(observable_id='o', time=1, measurement=1, observable_parameters=token)
    except Exception:
        return 'ERROR'
    (expr,) = m.observable_parameters
    return str(expr) if isinstance(expr, sp.Symbol) else None


# ---------------------------------------------------------------------------
# 1. No names here, no Symbol there
# ---------------------------------------------------------------------------

NO_NAMES = [
    # literals in any letter case, signed, in parentheses
    'inf', 'Inf', 'INF', 'iNf', 'nan', 'NaN', 'NAN', 'true', 'True', 'TRUE', 'tRuE', 'false',
    'False', 'FALSE', '+inf', '-inf', '(inf)', '((nan))', '+true', '!true', '-(inf)', '+Inf',
    '+TRUE', '(NaN)', '-False', 'Inf+0', 'INF*1',
    # operations on literals and numbers
    'inf-inf', 'inf*0', 'inf/inf', 'nan+1', 'inf^inf', '0^0', '1/0', '0/0', 'true+true',
    'true&&false', 'true||false', 'true==true', '1<2', '1>=2', '1!=1', '!0', 'nan==nan',
    '(-1)^0.5', '2^-1', '1--1', '+-+-1', '1e400', '1e-400', '9' * 400,
    # function calls on literals and numbers
    'exp(inf)', 'exp(nan)', 'exp(true)', 'ln(0)', 'ln(-1)', 'log(8, 2)', 'log(0, 0)',
    'sqrt(-1)', 'abs(-inf)', 'sign(nan)', 'min(1, 2)', 'max(inf, nan)', 'pow(0, 0)',
    'pow(-1, 0.5)', 'sin(inf)', 'arcsin(2)', 'arccosh(0)', 'coth(0)', 'piecewise(1, true, 0)',
    'piecewise(inf, 1 > 2, nan)', 'piecewise(1, true)', 'piecewise()', 'exp()', 'exp(1, 2)',
    'EXP(1)', 'Piecewise(1, true, 0)',
    # names that are only called
    'sd(1)', 'sd()', 'sd (1)', 'sd\t(1)', 'f(inf)', 'true()', 'inf(1)', 'time()', 'time(1)',
    'k(1)(2)', 'f(g(1))', 'sd(', 'sd ()', 'exp (1)', 'exp\n(1)', 'exp(', '_(1)',
    # malformed
    '(', ')', '()', ')(', '1+', '+', '*', '1 2', '1,2', '"1"', '1..2', '.', '1.',
    '1.2.3', '$', '@', '#', '1%2', '1**2', '1!', '[1]', '{1}', '=', '1=1', '&&', '1&1',
    '\x00', '\x1c', '1​', '−1', '∞', 'µ', 'é', 'αβ', 'ｓｄ', '١٢', '½',
]


@pytest.mark.parametrize('token', NO_NAMES)
def test_a_token_without_names_is_no_symbol_to_libpetab(token):
    assert petab_math_symbols(token.strip()) == []
    assert _libpetab_cell(token) in (None, 'ERROR')
    assert _override_symbol(token) is None


# ---------------------------------------------------------------------------
# 2. A token without names never reaches the parser
# ---------------------------------------------------------------------------

HANGS_LIBPETAB = ['1e999999999', '-1e999999999', '(1e999999999)', '1e999999999+1',
                  '1e999999999*0', '1e999999999-1e999999999', 'exp(1e999999999)',
                  'abs(1e999999999)', '9^9^9^9', 'piecewise(1e999999999, true, 0)',
                  'min(1e999999999, 1)', 'f(1e999999999)', '1e999999999 > 1',
                  'true * 1e999999999', 'inf * 1e999999999', 'Inf(1e999999999)']


@pytest.fixture
def parser_calls(monkeypatch):
    """Replace libpetab-python's parser, as ``_override_symbol`` imports it, by a recorder."""
    import petab.v2.math as pmath
    calls = []

    def recorder(text, *a, **k):
        calls.append(text)
        return sp.Symbol('from_the_parser')
    monkeypatch.setattr(pmath, 'sympify_petab', recorder)
    return calls


@pytest.mark.parametrize('token', HANGS_LIBPETAB + NO_NAMES)
def test_a_token_without_names_never_reaches_the_parser(parser_calls, token):
    assert _override_symbol(token) is None
    assert parser_calls == []


@pytest.mark.parametrize('token', ['sd', 'infinity', 'time', 'exp', '_', 'sdé'])
def test_a_bare_id_never_reaches_the_parser(parser_calls, token):
    assert _override_symbol(' ' + token + ' ') == token
    assert parser_calls == []


@pytest.mark.parametrize('token', ['+infinity', '(sd)', 'sd+0', '2*sd', 'sd + 1', 'inf_ + 0',
                                   'sd(1) + k', '1e3x', '0x10', '1_000', 'ésd'])
def test_control_a_token_with_a_name_that_is_not_bare_reaches_the_parser(parser_calls, token):
    assert _override_symbol(token) == 'from_the_parser'
    assert parser_calls == [token]


def test_the_recorder_is_what_override_symbol_calls(parser_calls):
    # The control above would pass on any stub; this one says the stub is the real seam: with
    # the true parser `(sd)` is `sd`, with the recorder it is the recorder's symbol.
    assert _parameter_ids._override_symbol('(sd)') == 'from_the_parser'


# ---------------------------------------------------------------------------
# 3. One Symbol there, the same name here
# ---------------------------------------------------------------------------

SYMBOL_TOKENS = [
    ('inf_', 'inf_'), ('_inf', '_inf'), ('inf1', 'inf1'), ('nan0', 'nan0'), ('nanny', 'nanny'),
    ('truee', 'truee'), ('true_', 'true_'), ('falsey', 'falsey'), ('infinity', 'infinity'),
    ('+inf_', 'inf_'), ('(nanny)', 'nanny'), ('truee+0', 'truee'), ('+Infinity', 'Infinity'),
    ('Time', 'Time'), ('TIME', 'TIME'), ('+Time', 'Time'), ('time', 'time'), ('(time)', 'time'),
    ('exp', 'exp'), ('+exp', 'exp'), ('(log)', 'log'), ('piecewise', 'piecewise'),
    ('min', 'min'), ('pi', 'pi'), ('E', 'E'), ('I', 'I'), ('oo', 'oo'), ('zoo', 'zoo'),
    ('S', 'S'), ('N', 'N'), ('lambda', 'lambda'), ('None', 'None'), ('_', '_'), ('__', '__'),
    ('e3', 'e3'), ('E3', 'E3'),
    ('min(sd, inf)', 'sd'), ('max(sd, -inf)', 'sd'), ('min(max(sd, -inf), inf)', 'sd'),
    ('piecewise(sd, true, 0)', 'sd'), ('piecewise(0, false, sd)', 'sd'),
    ('piecewise(sd, inf > 1, 0)', 'sd'), ('piecewise(sd, 1 > 2, sd)', 'sd'),
    ('sd + 1e400 - 1e400', 'sd'),
    ('sd + false', 'sd'), ('sd\n+\n0', 'sd'),
]


@pytest.mark.parametrize('token, name', SYMBOL_TOKENS)
def test_a_symbol_to_libpetab_has_its_name_here(token, name):
    assert _libpetab_cell(token) == name
    assert name in petab_math_symbols(token)
    assert _override_symbol(token) == name


NOT_A_SYMBOL_WITH_A_NAME = [
    'sd*true', 'true*sd', 'sd*false', 'sd+inf', 'sd*inf', 'sd+nan', 'sd^0', '0*sd', 'sd-sd',
    'sd/sd', 'abs(sd)', 'min(sd, nan)', 'sd*1e-400', 'sd && true', '!sd', 'sd == sd',
    'sd(1)+k', 'inf(1)+sd', 'sd inf', 'inf sd', 'sd true', 'sd 1', '2 sd', '(sd)()', 'sd^true', 'pow(sd, true)', '1e+',
    '1e3x', '2sd', '0x10', '1_000', '1j', 'x.y', 'x:y', 'x y', 'x,y', 'x@y', 'sd\x00',
    'sd​', '﻿sd', 'ésd', 'sd é', 'Inf+sd', 'TRUE*sd', 'sd+NaN',
]


@pytest.mark.parametrize('token', NOT_A_SYMBOL_WITH_A_NAME)
def test_a_token_with_a_name_that_libpetab_does_not_read_as_one_symbol_names_none(token):
    assert petab_math_symbols(token)
    assert _libpetab_cell(token) in (None, 'ERROR')
    assert _override_symbol(token) is None


# ---------------------------------------------------------------------------
# 4. A seeded random sweep
# ---------------------------------------------------------------------------

PIECES = ['sd', 'k', 'sd', 'inf', 'nan', 'true', 'false', 'Inf', 'TRUE', 'NaN', 'time', 'exp',
          'ln', 'abs', 'min', 'max', 'pow', 'piecewise', 'sqrt', 'f', '1', '2', '0', '.5', '1e3',
          '1.', '+', '-', '*', '/', '^', '(', ')', '(', ')', ',', ' ', '<', '>', '==', '!=',
          '&&', '||', '!', 'é', '_', 'e', 'E', '.', 'x1', '\t', '1e-400', '1e400']


def test_a_random_sweep_of_short_tokens_agrees_with_libpetab():
    # No piece is a number large enough for sympy to stall on: the largest literal is 1e400 and
    # a power of Floats is a Float.
    rng = random.Random(956)
    tokens = dict.fromkeys(''.join(rng.choice(PIECES) for _ in range(rng.randint(1, 7)))
                           for _ in range(1500))
    differ, without_names, symbols = [], 0, 0
    for token in tokens:
        lib = _libpetab_cell(token)
        here = _override_symbol(token)
        no_names = not petab_math_symbols(token.strip())
        without_names += no_names
        symbols += lib not in (None, 'ERROR')
        if no_names:
            assert here is None and lib in (None, 'ERROR'), token
        want = None if lib == 'ERROR' else lib
        if here != want:
            differ.append((token, here, lib))
    # the sweep is not vacuous
    assert without_names > 200 and symbols > 100
    # the one known difference: a bare token with a letter outside ASCII is an id here
    assert all(lib == 'ERROR' and here == token.strip() and not token.strip().isascii()
               for token, here, lib in differ), differ


# ---------------------------------------------------------------------------
# 5. Through import_job, in a column that stays text
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', ['inf', 'true', '(1)', '+1', 'exp(0)', 'piecewise(1, true, 0)',
                                  '1 > 2', 'min(1, 2)', '2^0.5', 'inf - 1'])
def test_a_row_named_only_by_a_token_without_names_is_refused_as_libpetab_refuses_it(
        tmp_path, column, cell):
    # r9's mixed column: row 1 holds `b`, so pandas keeps the column as text and
    # libpetab-python's parser reads the cell.
    yaml = r9._problem(tmp_path / 'p', column, cell, 'k' + EST + 'sd' + EST, True)
    assert r7.libpetab_refused(yaml) == {'sd'}
    assert r7.importer_refused(yaml, tmp_path / 'out') == {'sd'}


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell, name', [('min(sd, inf)', 'sd'), ('+inf_', 'inf_'),
                                        ('(nanny)', 'nanny'), ('+e3', 'e3')])
def test_control_a_row_named_through_a_reduced_token_is_allowed(tmp_path, column, cell, name):
    yaml = r9._problem(tmp_path / 'p', column, cell, 'k' + EST + name + EST, True)
    assert r7.libpetab_refused(yaml) == set()
    assert r7.importer_refused(yaml, tmp_path / 'out') == set()


@pytest.mark.xfail(strict=True, reason='a row whose id is a PEtab reserved keyword other than '
                   'lower-case `time` and the literals (`Time`, a math function name) is '
                   'allowed when a table names it; libpetab-python refuses the id when it '
                   'loads the parameters table (the same on main)')
@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('pid', ['Time', 'TIME', 'exp', 'Exp', 'min', 'piecewise', 'log10'])
def test_a_row_named_by_a_reserved_keyword_is_refused_as_libpetab_cannot_load_it(
        tmp_path, column, pid):
    yaml = r9._problem(tmp_path / 'p', column, pid, 'k' + EST + pid + EST, True)
    with pytest.raises(Exception, match='is a reserved keyword'):
        r7.libpetab_refused(yaml)
    assert r7.importer_refused(yaml, tmp_path / 'out') == {pid}


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('pid', ['time', 'Inf', 'True', 'INF', 'False'])
def test_control_a_row_named_time_or_a_literal_in_any_case_is_refused(tmp_path, column, pid):
    yaml = r9._problem(tmp_path / 'p', column, pid, 'k' + EST + pid + EST, True)
    with pytest.raises(Exception, match='is a reserved keyword'):
        r7.libpetab_refused(yaml)
    assert r7.importer_refused(yaml, tmp_path / 'out') == {pid}


# ---------------------------------------------------------------------------
# 6. import_job as a whole on a huge number that is not alone
# ---------------------------------------------------------------------------

HUGE_NOT_ALONE = ['(1e999999999)', 'exp(1e999999999)', '9^9^9^9', 'true * 1e999999999']


@pytest.mark.parametrize('token', HUGE_NOT_ALONE)
def test_import_job_answers_on_a_huge_number_without_names_in_a_noise_cell(tmp_path, token):
    # Any answer counts (an import or a refusal); what must not happen is no answer.
    done = r9._import_in_child(tmp_path, 'noise', token, 60)
    assert done is not None, 'import_job gave no answer in 60 s'
    assert 'IMPORTED' in done.stdout or 'PybnfError' in done.stderr, done.stderr[-400:]


@pytest.mark.xfail(strict=True, reason='the check passes the token at once, but import_job then '
                   'substitutes a constant observableParameters cell into the formula '
                   '(formula.substitute_placeholders), which gives any token float() does not '
                   'read to sympify_petab: no answer, as on main')
@pytest.mark.parametrize('token', HUGE_NOT_ALONE[:1])
def test_import_job_answers_on_a_huge_number_without_names_in_an_observable_cell(tmp_path, token):
    done = r9._import_in_child(tmp_path, 'obs', token, 20)
    assert done is not None, 'import_job gave no answer in 20 s'


# ---------------------------------------------------------------------------
# 7. Deep nesting
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('token', ['(' * 5000 + 'sd' + ')' * 5000, '+' * 5000 + 'sd',
                                   'sd' + '+0' * 5000, 'abs(' * 2000 + 'sd' + ')' * 2000])
def test_deep_nesting_names_none_and_does_not_escape(token):
    assert _libpetab_cell(token) == 'ERROR'
    assert _override_symbol(token) is None


def test_a_deep_token_without_names_is_read_without_the_parser(parser_calls):
    assert _override_symbol('(' * 100000 + '1' + ')' * 100000) is None
    assert _override_symbol('(' * 1000000) is None
    assert parser_calls == []
