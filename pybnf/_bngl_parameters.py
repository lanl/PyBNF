"""One reader for the lines of a BNGL ``begin parameters`` block (#1095).

PyBNF reads a BNGL model's parameters block in several places: the model loader
(:class:`pybnf.pset.BNGLModel`), for the namespace a free parameter binds to by id and to
rewrite a definition to a fitted value; the network-free bngsim backend, which evaluates the
block before each simulation; and the PEtab reader (:mod:`pybnf.petab._bngl`). Each used to
carry its own copy of the line rule, and each skipped a line it could not read without a
message. BNG2.pl does not skip such a line. Given ``kon12`` with no value, it defines a
parameter ``kon1`` with the value 2, replacing any ``kon1`` defined above it, and says nothing
about the line (RuleWorld/bionetgen#380). So the parameters PyBNF saw could differ from the
ones the simulator used. The loader's and the backend's copies also read physical lines, so
the second line of a parameter continued with ``\\`` was read as a parameter of its own, and
they skipped a line that carried an index or a label.

The rule here is BNG2.pl's (``ParamList::readString`` in ``Perl2/ParamList.pm``), applied to
logical lines (comment removed, ``\\`` continuations joined, as BNG2.pl's ``readFile`` does):

* an optional line index: digits followed by whitespace;
* an optional label: a word, optional whitespace, ``:`` and whitespace. A label that begins
  with a digit is refused, as BNG2.pl refuses it;
* the parameter name: a letter or underscore, then letters, digits and underscores;
* the value: after ``=`` (with or without whitespace around it), or after whitespace.

A line that does not fit is refused, naming the line. That includes two shapes BNG2.pl 2.9.5
accepts and reads differently from how they look: a name with no value (``kon12``, read as
``kon1 = 2``), and a name followed by its value with neither whitespace nor ``=`` between them
(``k1-2``, read as ``k1 = -2``). Both come from one pattern in BNG2.pl, which lets zero spaces
separate a name from its value. A third, ``k2 == 5``, BNG2.pl reads as defining nothing. No
parameter line in 2,733 BNGL files (BioNetGen's own model folders, RuleHub, PyBNF's examples
and other collections) has any of these shapes, so refusing them turns away no model in use.
Names, and the separator between a name and its value, are ASCII, as BNG2.pl reads the
file as bytes: a non-breaking space there is not a separator.

The block is ``begin parameters`` ... ``end parameters``, matched case-sensitively as BNG2.pl
matches it; a model may have more than one, and BNG2.pl reads them all. ``beginparameters``,
with no space, also opens a block in BNG2.pl but not in PyBNF's other block readers, so it is
refused (no model in 2,941 files spells any block that way). Inside the block, a
line that starts with ``begin``, an ``end`` line that does not close it, and a block with no
end are refused, as BNG2.pl's ``read_block_array`` refuses them. The value is returned as text:
whether it is a valid expression is for the evaluator (:mod:`pybnf._bngl_expr`) or BNG2.pl to
decide.
"""

import re
from typing import NamedTuple

from .printing import PybnfError

# ASCII throughout, as BNG2.pl reads the file as bytes: a non-breaking space does not separate
# a name from its value, and a letter outside ASCII is not part of a name.
_BEGIN = re.compile(r'begin\s+parameters\b', re.ASCII)
# BNG2.pl opens a block with s/^begin\s*//, so to it this is a parameters block too. PyBNF's
# other block readers need the space, so the line is refused rather than read (#1095).
_BEGIN_NO_SPACE = re.compile(r'beginparameters\b', re.ASCII)
_END = re.compile(r'end\s+parameters\s*', re.ASCII)       # used with fullmatch
_ANY_END = re.compile(r'end\s', re.ASCII)
_INDEX = re.compile(r'\d+\s+', re.ASCII)
_LABEL = re.compile(r'(\w+)\s*:\s+', re.ASCII)
_NAME = re.compile(r'[A-Za-z_]\w*', re.ASCII)
_SPACE = re.compile(r'\s', re.ASCII)
_WS = ' \t\n\r\f\v'                     # ASCII whitespace, for str.strip

_HOW_TO_WRITE = ('Write a parameter definition as a name and a value separated by whitespace '
                 'or =, for example k1 0.5 or k1 = 0.5.')


class ParameterLineError(PybnfError):
    """A line of a BNGL parameters block that does not define a parameter.

    ``line`` is the logical line as read (comment removed, continuations joined), ``problem``
    says what is wrong with it, and ``line_number`` (1-based, in the model file) says where it
    is, when the caller knows. The message does not name the file: every caller that loads a
    model file adds it."""

    def __init__(self, line, problem, line_number=None):
        self.line = line
        self.problem = problem
        self.line_number = line_number
        if line_number is not None:
            message = f'Line {line_number} of the model, {line}, {problem}.'
        else:
            message = f'The parameters-block line {line} {problem}.'
        super().__init__(message, hint=_HOW_TO_WRITE)

    def __str__(self):
        # ``args`` stay the constructor's arguments, so the error survives a pickle round
        # trip (a dask worker raising it); the text is the message.
        return self.message

    def located(self, line_number=None):
        """The same refusal, saying where the line is."""
        return ParameterLineError(self.line, self.problem, line_number)


class ParameterDefinition(NamedTuple):
    """One definition in a parameters block: its name, its value as written, the indices of
    the first and last physical line it was read from, and the logical line itself (comment
    removed, continuations joined), whose tail is ``rhs``."""
    name: str
    rhs: str
    first: int
    last: int
    line: str


def logical_line_spans(raw_lines):
    """The comment-stripped *logical* lines of ``raw_lines`` (the physical lines of a model,
    without line endings), each as ``(line, first, last)``: physical lines with BNGL line
    continuations joined, plus the indices of the first and last physical line the logical
    line was read from.

    Mirrors BNG2.pl's ``readFile`` (``Perl2/BNGModel.pm``): strip the ``#`` comment first,
    then while the line ends with ``\\`` (as the last non-whitespace character) drop that
    ``\\`` and append the next comment-stripped physical line **directly** -- no separating
    space, so a token split across the break (``1e\\`` + ``3`` -> ``1e3``) rejoins correctly.
    Without this, a continued parameter / function / observable is truncated at the ``\\``
    (e.g. a ``k = \\`` line would read as the value ``'\\'``). The physical span is what lets
    a writer edit a definition the reader found without a second parser.
    """
    out = []
    i, n = 0, len(raw_lines)
    while i < n:
        first = i
        line = raw_lines[i].split('#', 1)[0]
        i += 1
        while re.search(r'\\\s*$', line):
            line = re.sub(r'\\\s*$', '', line)
            if i >= n:
                break                       # a dangling continuation at EOF
            line += raw_lines[i].split('#', 1)[0]
            i += 1
        out.append((line.strip(), first, i - 1))
    return out


def read_parameter_line(line):
    """``(name, rhs)`` for one logical, comment-stripped line of a parameters block.

    Raises :class:`ParameterLineError` (without a location) for a line that does not define
    a parameter by BNG2.pl's rule; see the module docstring.
    """
    body = line.strip(_WS)
    index = _INDEX.match(body)
    if index:
        body = body[index.end():]
    label = _LABEL.match(body)
    if label:
        if label.group(1)[0].isdigit():
            raise ParameterLineError(
                line, f'has a label, {label.group(1)}, that begins with a digit, which '
                      'BNG2.pl refuses')
        body = body[label.end():]
    name = _NAME.match(body)
    if not name:
        raise ParameterLineError(
            line, 'does not begin with a parameter name, which starts with a letter or an '
                  'underscore')
    name, rest = name.group(), body[name.end():]
    if rest.lstrip(_WS).startswith('=='):
        raise ParameterLineError(
            line, f'has == after the name {name}. BNG2.pl 2.9.5 defines no parameter from such '
                  'a line and says nothing')
    if rest.lstrip(_WS).startswith('='):
        rhs = rest.lstrip(_WS)[1:].strip(_WS)
        if not rhs:
            raise ParameterLineError(line, f'gives the name {name} and = but no value')
        if rhs.startswith('='):
            raise ParameterLineError(line, f'has a second = after the name {name}')
    elif rest.strip(_WS) == '':
        problem = f'gives the name {name} but no value'
        if len(name) > 1 and name[-1].isdigit():
            problem += (f'. BNG2.pl 2.9.5 reads this line as a parameter {name[:-1]} with the '
                        f'value {name[-1]}, replacing any {name[:-1]} defined above it, and '
                        'says nothing (RuleWorld/bionetgen#380)')
        raise ParameterLineError(line, problem)
    elif _SPACE.match(rest):
        rhs = rest.strip(_WS)
    else:
        raise ParameterLineError(
            line, f'has neither whitespace nor = between the name {name} and the rest of the '
                  f'line, {rest.strip(_WS)}. BNG2.pl 2.9.5 takes {rest.strip(_WS)} as the value '
                  f'of {name}, which may not be what was meant')
    return name, rhs


def parameter_definitions(raw_lines, *, numbered=True):
    """Every definition in the ``begin parameters`` blocks of ``raw_lines``, in order, as
    :class:`ParameterDefinition` tuples.

    ``raw_lines`` are a model's physical lines (comments and continuations as written). A
    line that does not define a parameter raises :class:`ParameterLineError`; with
    ``numbered`` (when ``raw_lines`` are the file's own lines, so an index is a line number)
    the error gives the line number. A parameter defined twice appears twice, as BNG2.pl
    reads both (the second replaces the first, with a warning).

    As in BNG2.pl's ``read_block_array``, a line inside the block that starts with ``begin``,
    an ``end`` line that does not close it, and a block with no ``end parameters`` are
    refused: without that, a misspelled or missing ``end parameters`` would read the next
    block's header as a parameter named ``begin``.
    """
    def refuse(line, first, problem):
        return ParameterLineError(line, problem, first + 1 if numbered else None)

    out = []
    opened = None
    for line, first, last in logical_line_spans(raw_lines):
        if opened is None:
            if _BEGIN.match(line):
                opened = (line, first)
            elif _BEGIN_NO_SPACE.match(line):
                raise refuse(line, first, 'opens a parameters block with no space after begin. '
                                          'BNG2.pl reads it as one, but PyBNF does not; write '
                                          'begin parameters')
        elif _END.fullmatch(line):
            opened = None
        elif line.startswith('begin'):
            if re.match(r'begin(\s|$)', line, re.ASCII) or _BEGIN_NO_SPACE.match(line):
                problem = 'starts a block before end parameters closes the parameters block'
            else:
                problem = ('starts with begin. BNG2.pl reads any line that starts with begin '
                           'as the start of a block, so a parameter name cannot start with it')
            raise refuse(line, first, problem)
        elif _ANY_END.match(line):
            raise refuse(line, first, 'does not close the parameters block, which only '
                                      'end parameters does')
        elif line:
            try:
                name, rhs = read_parameter_line(line)
            except ParameterLineError as exc:
                raise exc.located(first + 1 if numbered else None) from None
            out.append(ParameterDefinition(name, rhs, first, last, line))
    if opened is not None:
        raise refuse(*opened, 'has no matching end parameters')
    return out
