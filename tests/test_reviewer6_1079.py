"""Independent review (round 6) of lanl/PyBNF#1079 at e61c9150: the stop_if rewrite
``_stop_condition_at_output_steps``, after e61c9150 made it wrap the condition's own source
segment (``ast.get_source_segment`` of the body) and hand the condition over as written where
the wrapped form does not parse.

The questions of this round, and what each test here asks:

* Can the source segment differ in meaning from the condition? A random sweep over layout,
  not over arithmetic (round 5 did that): spaces, tabs and form feeds between tokens, newlines
  and comments inside parentheses, backslash continuations, trailing comments and newlines,
  names of two and four UTF-8 bytes (the segment is cut by byte offsets), and zero to three
  redundant outer pairs, themselves padded. Oracle: Python's parser (the handed form's left
  side is the same tree as the condition) and Python's value of the condition as written.
* Is the fallback reached only where it must be, and is the handed form always one Python
  reads when the condition is? A grid of nesting depths on both sides of Python's limit of
  200, outside and inside the condition. Oracle: Python's parser, on a wrapped form built here
  from the parts the condition was built from, not by the code under test.
* End to end, at the depths the earlier files do not run: against BNG2.pl's rows and the
  closed form A(t) = 1000 exp(-0.1 t), B = 1000 - A.

Found by this review, kept here as strict expected failures: a condition whose nesting of 200
is inside it is handed over as written, so bngsim 0.19 stops it between output steps, where
BNG2.pl stops it at one. Main does the same.
"""

import ast
import random

import numpy as np
import pytest

from pybnf.bngsim_model.net_model import _stop_condition_at_output_steps

from .test_stop_state_1010 import MODEL, _both, _exact
from .test_bngsim_output_grid import _times
from .test_stop_if_output_steps import _BNGSIM_RELEASE


def _parses(text):
    try:
        ast.parse(text, mode='eval')
    except SyntaxError:
        return False
    return True


def _is_the_condition_compared_to_zero(handed, condition):
    """By Python's parser: ``handed`` is ``<the condition's own tree> != 0``."""
    body = ast.parse(handed, mode='eval').body
    return (isinstance(body, ast.Compare) and len(body.ops) == 1
            and isinstance(body.ops[0], ast.NotEq)
            and ast.dump(body.comparators[0]) == ast.dump(ast.Constant(0))
            and ast.dump(body.left) == ast.dump(ast.parse(condition, mode='eval').body))


# ---------------------------------------------------------------------------------------------
# Layout: the segment that is wrapped is the condition, whatever stands around its tokens
# ---------------------------------------------------------------------------------------------

#: Names of 1, 2 and 4 UTF-8 bytes a character: ast's column offsets count bytes.
_NAMES = ['Atot', 'Btot', 'Ätot', 'é', '𝐀b']
_NUMBERS = ['0', '1', '2', '0.5', '500', '1e3']
_ENVS = [dict(zip(_NAMES, values)) for values in [
    (1000.0, 0.0, 3.0, -1.0, 2.0), (499.0, 501.0, 0.0, 0.0, 0.0), (0.0, 2.0, -3.5, 0.5, 1.0),
    (float('nan'), 1.0, 2.0, 3.0, 4.0), (2.0, float('inf'), -1.0, 1.0, 0.5)]]


def _tokens(rng, depth):
    """A random arithmetic expression as a list of tokens."""
    roll = rng.random()
    if depth == 0 or roll < 0.25:
        return [rng.choice(_NAMES if rng.random() < 0.7 else _NUMBERS)]
    if roll < 0.35:
        return [rng.choice('+-')] + _tokens(rng, depth - 1)
    if roll < 0.6:
        return ['('] + _tokens(rng, depth - 1) + [')']
    return _tokens(rng, depth - 1) + [rng.choice(['+', '-', '*', '/', '//'])] + _tokens(
        rng, depth - 1)


def _laid_out(rng, tokens, inside):
    """``tokens`` joined by random layout. Outside any parenthesis only what Python allows
    between two tokens of one logical line; ``inside`` one, newlines and comments too."""
    level, parts = (1 if inside else 0), []
    for i, token in enumerate(tokens):
        if token == ')':
            level -= 1
        if i:
            choices = ['', '', ' ', '  ', '\t', ' \x0c', '\\\n', ' \\\n   ']
            if level > 0 or (token == ')' and level >= 0 and inside):
                choices += ['\n', ' \n  ', '\r\n', '# a ) comment (\n', '  #é\n\t', '\n\n']
            parts.append(rng.choice(choices))
        parts.append(token)
        if token == '(':
            level += 1
    return ''.join(parts)


def _layout_conditions(seed=6, count=3000):
    rng = random.Random(seed)
    conditions = set()
    while len(conditions) < count:
        tokens = _tokens(rng, rng.randint(0, 3))
        if rng.random() < 0.7:
            tokens += [rng.choice(['<', '<=', '>', '>=', '==', '!='])] + _tokens(
                rng, rng.randint(0, 2))
        outer = rng.choice([0, 0, 1, 1, 2, 3])
        text = _laid_out(rng, ['('] * outer + tokens + [')'] * outer, inside=False)
        text += rng.choice(['', '', ' ', '\n', ' # trailing ( comment', '\t\n\n', ' \\\n  '])
        if _parses(text):
            conditions.add(text)
    return sorted(conditions)


@pytest.fixture(scope='module')
def layouts():
    return _layout_conditions()


def test_the_layout_sweep_reaches_what_it_is_meant_to(layouts):
    assert len(layouts) == 3000
    assert sum('\n' in c.rstrip() for c in layouts) > 500          # a newline inside it
    assert sum('#' in c for c in layouts) > 300                    # a comment
    assert sum('\\\n' in c for c in layouts) > 500                 # a continuation
    assert sum(any(ord(ch) > 127 for ch in c) for c in layouts) > 1000
    assert sum(c.startswith('(') and c.rstrip().endswith(')') for c in layouts) > 800


def test_the_wrapped_segment_is_the_condition_whatever_its_layout(layouts):
    """Every condition of the sweep is real arithmetic nested a few levels deep, so each is
    wrapped; the handed form parses, and its left side is the condition's own tree (so a
    dropped comment, newline, continuation or parenthesis changed nothing, and no byte of a
    multi-byte name was cut). Oracle: Python's parser."""
    wrong = []
    for condition in layouts:
        handed = _stop_condition_at_output_steps(condition)
        if handed == condition or not _parses(handed) \
                or not _is_the_condition_compared_to_zero(handed, condition):
            wrong.append((condition, handed))
    assert not wrong, wrong[:5]


def test_the_wrapped_segment_has_the_conditions_value_whatever_its_layout(layouts):
    """The same by value: at each point the handed form is the truth value of "the condition
    as written is not zero" (NaN is not zero), or raises what the condition raises. Oracle:
    Python's own value of the condition as written."""
    wrong = []
    with np.errstate(all='ignore'):
        for condition in layouts:
            handed = _stop_condition_at_output_steps(condition)
            for env in _ENVS:
                env = {name: np.float64(value) for name, value in env.items()}
                try:
                    want = bool(eval(condition, {'__builtins__': {}}, env) != 0)   # noqa: S307
                except Exception as exc:   # noqa: BLE001
                    want = type(exc)
                try:
                    got = eval(handed, {'__builtins__': {}}, env)   # noqa: S307
                except Exception as exc:   # noqa: BLE001
                    got = type(exc)
                if isinstance(want, type):
                    same = got is want
                else:
                    same = isinstance(got, (bool, np.bool_)) and bool(got) == want
                if not same:
                    wrong.append((condition, handed, want, got))
    assert not wrong, wrong[:5]


@pytest.mark.parametrize('condition, handed', [
    # By hand: what is dropped is the outer pair and what stands outside the expression.
    ('( Atot < 500 )', '(Atot < 500) != 0'),
    ('(\nAtot<500 # met below 500\n)', '(Atot<500) != 0'),
    ('Atot<500 # (', '(Atot<500) != 0'),
    ('\\\n(Atot<500)\n', '(Atot<500) != 0'),
    # Kept: parentheses that are not around the whole condition, and layout inside it.
    ('(Atot)<(500)', '((Atot)<(500)) != 0'),
    ('(Atot)+(Btot)', '((Atot)+(Btot)) != 0'),
    ('(Atot\n<500)', '(Atot\n<500) != 0'),
    ('(Atot # a comment )\n<500)', '(Atot # a comment )\n<500) != 0'),
    ('Atot\\\n<500', '(Atot\\\n<500) != 0'),
    ('((Ätot ) < é)', '((Ätot ) < é) != 0'),
    ('(𝐀b)*(é<Ätot)', '((𝐀b)*(é<Ätot)) != 0'),
])
def test_the_handed_text_by_hand(condition, handed):
    assert _parses(condition)
    assert _stop_condition_at_output_steps(condition) == handed
    assert _is_the_condition_compared_to_zero(handed, condition)


@pytest.mark.parametrize('condition', [
    ' Atot<500', '\tAtot<500', ' (Atot<500)', '\\\n  Atot<500',   # an indent: Python refuses it
    '﻿Atot<500', '(Atot\xa0<500)', '(Atot <500)', 'Atot<500\x00', 'Atot<500;',
])
def test_a_condition_python_does_not_read_is_handed_over_as_written(condition):
    """Oracle: Python's parser refuses each. (``eval`` strips a leading space or tab;
    ``ast.parse``, which bngsim reads a condition with, does not.)"""
    assert not _parses(condition)
    assert _stop_condition_at_output_steps(condition) == condition


# ---------------------------------------------------------------------------------------------
# Nesting: the fallback only where the wrapped form cannot be read
# ---------------------------------------------------------------------------------------------

_DEPTHS = [0, 1, 2, 99, 100, 101, 197, 198, 199, 200, 201]
#: Each: the condition without outer parentheses, given ``m`` pairs nested inside it.
_CORES = {
    'compared': lambda m: '(' * m + 'Atot' + ')' * m + '<500',
    'compared_on_the_right': lambda m: '500>' + '(' * m + 'Atot' + ')' * m,
    'negated': lambda m: '-(' * m + 'Btot' + ')' * m if m else '-Btot',
    'times_two': lambda m: '(' * m + 'Atot<500' + ')' * m + '*2',
}
_PADS = {'tight': ('(', ')'), 'spaced': ('( ', ' )'), 'on_lines': ('(\n', '\n)')}


@pytest.mark.parametrize('pad', sorted(_PADS))
@pytest.mark.parametrize('core', sorted(_CORES))
def test_the_condition_is_handed_as_written_only_where_wrapped_it_cannot_be_read(core, pad):
    """For ``k`` redundant pairs around a condition with ``m`` pairs nested inside it: the
    handed form is ``(the condition without the k pairs) != 0`` wherever Python reads that,
    and the condition as written wherever it does not. Whatever Python reads as written, it
    reads as handed. And by hand: with one redundant pair or more, the wrapped form is no
    deeper than the condition, so a condition Python reads is always wrapped. Oracle: Python's
    parser, on a wrapped form put together here from the parts."""
    opening, closing = _PADS[pad]
    fell_back = 0
    for m in _DEPTHS:
        inner = _CORES[core](m)
        for k in _DEPTHS:
            condition = opening * k + inner + closing * k
            handed = _stop_condition_at_output_steps(condition)
            where = (core, pad, m, k)
            if not _parses(condition):
                assert handed == condition, where
                continue
            wrapped = '(%s) != 0' % inner
            assert handed == (wrapped if _parses(wrapped) else condition), where
            assert _parses(handed), where
            if k >= 1:
                assert handed == wrapped, where
            fell_back += handed == condition
    # The fallback is reached: m = 200 and k = 0, alone.
    assert fell_back == 1


# ---------------------------------------------------------------------------------------------
# End to end against BNG2.pl's rows and the closed form
# ---------------------------------------------------------------------------------------------

def _simulate(condition):
    return ('simulate({method=>"ode",t_end=>20,n_steps=>20,stop_if=>"%s",suffix=>"s"})'
            % condition)


#: Each: (id, condition, the last row's time by hand). A = 1000 exp(-0.1 t) is below 500 from
#: t = 10 ln 2 = 6.93, so at the output step t = 7; B = 1000 - A is 0 at t = 0 and 95.2 at 1.
_BY_HAND = [
    # 199 pairs inside: wrapped, 200 deep, the most Python reads. Main stops it at 6.93.
    ('inside_199', '(' * 199 + 'Atot' + ')' * 199 + '<500', 7.0),
    # 200 deep as written (199 redundant pairs and one inside), around a number that is
    # negative where it is met: (A<500)*-1.
    ('outside_199_negative_number', '(' * 199 + '(Atot<500)*-1' + ')' * 199, 7.0),
    # 100 redundant pairs around 100 inside.
    ('outside_100_inside_100', '(' * 100 + '(' * 100 + 'Atot' + ')' * 100 + '<500' + ')' * 100,
     7.0),
    # An odd number of signs: -B, negative from t = 1, where bngsim as written never stops.
    ('negated_199_times', '-(' * 199 + 'Btot' + ')' * 199, 1.0),
    ('padded_outer_pairs', '( ( Atot < 500 ) )', 7.0),
]

#: The fallback (a finding of this review): 200 pairs inside the condition. Handed over as
#: written, bngsim 0.19 stops ``lhs < rhs`` and a number where they start to hold between
#: output steps, at t = 6.93 and t = 1.4e-25. BNG2.pl stops at t = 7 and t = 1. Main does as
#: head does.
_NOT_WRAPPED = [
    ('inside_200', '(' * 200 + 'Atot' + ')' * 200 + '<500', 7.0),
    ('negated_200_times', '-(' * 200 + 'Btot' + ')' * 200, 1.0),
]


def _rows_match(tmp_path, condition, last):
    bng, out = _both(tmp_path, MODEL, [_simulate(condition)], ['s'])
    times = np.arange(0.0, last + 0.5)
    np.testing.assert_allclose(bng['s'][:, 0], times, atol=1e-12)      # BNG2.pl's own rows
    np.testing.assert_allclose(_times(out['s']), times, atol=1e-12)
    np.testing.assert_allclose(out['s']['Atot'], _exact(times)[0], rtol=1e-5)
    np.testing.assert_allclose(out['s']['Btot'], _exact(times)[1], rtol=1e-5, atol=1e-6)


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, last', [c[1:] for c in _BY_HAND], ids=[c[0] for c in _BY_HAND])
def test_a_deeply_nested_condition_stops_at_the_row_bng2pl_gives(tmp_path, condition, last):
    """Oracle: BNG2.pl's rows, the last row's time by hand, the closed form at every row."""
    assert _parses(condition) and _stop_condition_at_output_steps(condition) != condition
    _rows_match(tmp_path, condition, last)


@pytest.mark.bngsim
@pytest.mark.parametrize('condition, last', [
    pytest.param(*c[1:], id=c[0], marks=pytest.mark.xfail(
        _BNGSIM_RELEASE is not None and _BNGSIM_RELEASE >= (0, 19),
        strict=True, reason='handed over as written: bngsim 0.19 stops between output steps'))
    for c in _NOT_WRAPPED])
def test_a_condition_nested_200_deep_inside_stops_at_the_row_bng2pl_gives(tmp_path, condition,
                                                                           last):
    """Not met at e61c9150, nor on main, with bngsim 0.19 and later (earlier bngsim asks a
    condition at the output steps alone, so there it passes). Oracle: BNG2.pl's rows."""
    assert _stop_condition_at_output_steps(condition) == condition
    _rows_match(tmp_path, condition, last)
