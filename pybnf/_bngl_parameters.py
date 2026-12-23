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

Physical lines (#1097). BNG2.pl reads a model file a line at a time, and a line ends only at a
line feed (``\\n``). ``str.splitlines()`` and Python's default newline translation also end
a line at a lone ``\\r``, ``\\v``, ``\\f``, ``\\x1c``-``\\x1e``, ``\\x85``, U+2028 and U+2029.
So when PyBNF split a model with them, text after one of these characters inside a comment
became a line of the model: ``k2 5  # from the paper<U+2028>see table 2`` defined a parameter
``see``. Every BNGL reader therefore reads the file with :func:`read_bngl_file` and splits it
with :func:`split_lines`, which split as BNG2.pl does. A ``\\r\\n`` (Windows) line ending is
read as a line ending, as before. In a comment the characters are kept, as BNG2.pl keeps
them, except a lone ``\\r``. Outside a comment :func:`split_lines` refuses them, naming the
line: BNG2.pl reads ``\\r``, ``\\f`` and (with Perl 5.18 or later) ``\\v`` as a space and the
others as ordinary characters, and refuses most parameter lines that hold one of the others,
so what the writer meant there is unclear. A lone ``\\r`` is refused in a comment too: it is a
line ending (a file saved with classic Mac line endings has nothing else), and an editor
shows the text after it as a line of its own, which BNG2.pl would read as part of the comment.
No ``.bngl`` file among 2,941 (PyBNF's examples and tests, the bionetgen repository, RuleHub,
BNGL-Models, BNGL_library) holds any of these characters, so the refusal turns away no model
in use.
"""

import re
from typing import NamedTuple

from ._bngl_expr import BnglExpressionError, referenced_names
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


# The characters other than \n at which str.splitlines() ends a line and BNG2.pl does not
# (#1097), each as the message names it. A \r is one of them only when it is not the \r of a
# \r\n line ending, which split_lines removes before it looks.
_PYTHON_ONLY_LINE_BREAKS = {
    '\r': 'a carriage return (\\r) that is not part of a \\r\\n line ending',
    '\v': 'a vertical tab (\\v)',
    '\f': 'a form feed (\\f)',
    '\x1c': 'a file separator (U+001C)',
    '\x1d': 'a group separator (U+001D)',
    '\x1e': 'a record separator (U+001E)',
    '\x85': 'a next-line character (U+0085)',
    '\u2028': 'a line separator (U+2028)',
    '\u2029': 'a paragraph separator (U+2029)',
}
_PYTHON_ONLY_LINE_BREAK = re.compile('[' + ''.join(_PYTHON_ONLY_LINE_BREAKS) + ']')


class LineBreakCharacterError(PybnfError):
    """A character that Python reads as a line break and BNG2.pl does not, where PyBNF cannot
    tell which was meant (#1097): outside a comment, or a lone ``\\r`` anywhere.
    ``line_number`` is 1-based, counting lines as BNG2.pl does (at ``\\n`` only); ``line`` is
    the line, without its line ending. Like :class:`ParameterLineError`, the message does not
    name the file."""

    def __init__(self, line_number, line, character):
        self.line_number = line_number
        self.line = line
        self.character = character
        what = _PYTHON_ONLY_LINE_BREAKS[character]
        # The line up to a little past the character, so a long line (or a whole file with
        # classic Mac line endings, which is one line) is not quoted in full.
        shown = line.strip(' \t')
        end = max(60, shown.find(character) + 20)
        shown = repr(shown[:end]) + (' ...' if len(shown) > end else '')
        if character == '\r':
            message = (f'Line {line_number} of the model, {shown}, holds {what}. BNG2.pl ends '
                       'a line only at a line feed (\\n), so it does not end the line there, as '
                       'Python and most editors do. A file saved with classic Mac line endings '
                       'ends every line this way, and BNG2.pl reads it as one line.')
            hint = 'Save the file with \\n or \\r\\n line endings, or remove the character.'
        else:
            message = (f'Line {line_number} of the model, {shown}, holds {what} outside a '
                       'comment. BNG2.pl ends a line only at a line feed (\\n), so it does not '
                       'read this character as a line break, as Python and some editors do. '
                       'PyBNF refuses the line rather than guess what was meant.')
            hint = ('Remove the character, or replace it with a line break or a space. In a '
                    'comment (after #) it is allowed.')
        super().__init__(message, hint=hint)

    def __str__(self):
        # As for ParameterLineError: ``args`` stay the constructor's, so it pickles.
        return self.message


def read_bngl_file(path):
    """The text of the BNGL file at ``path``, as BNG2.pl reads it (#1097).

    A ``\\r\\n`` line ending becomes ``\\n``, as Python's default newline translation makes it,
    so the text of a Windows file is what it was before #1097. A ``\\r`` anywhere else is
    kept: Python's translation would turn it into a line break, and BNG2.pl does not break a
    line there. Split the text with :func:`split_lines`."""
    with open(path, encoding='utf-8', errors='replace', newline='') as f:
        return f.read().replace('\r\n', '\n')


def split_lines(text, *, keepends=False, check=True):
    """The physical lines of the BNGL ``text``, split as BNG2.pl splits them (#1097).

    A line ends only at ``\\n``. ``str.splitlines()`` also ends one at a lone ``\\r``, ``\\v``,
    ``\\f``, ``\\x1c``-``\\x1e``, ``\\x85``, U+2028 and U+2029, and none of these ends a line here.
    Without ``keepends`` each line loses its ``\\n`` and the ``\\r`` of a ``\\r\\n`` ending, so
    a Windows file reads as before. With ``keepends`` each line keeps its ending, so
    ``''.join(split_lines(text, keepends=True)) == text``. Either way the lines are those
    ``str.splitlines()`` gives for text that holds none of those characters: a final line
    feed does not start an empty line, and the two forms have the same length, so an index
    into one is an index into the other.

    With ``check`` (the default), a line that holds one of those characters outside its
    comment, or a lone ``\\r`` anywhere, is refused with :class:`LineBreakCharacterError`. In a
    comment the others are kept, as BNG2.pl keeps them. Pass ``check=False`` only for text a
    model loader has already read, where a refusal could no longer reach the user as a load
    error.
    """
    lines = text.split('\n')
    last = lines.pop()          # '' when text ends with \n, or is empty
    if keepends:
        out = [line + '\n' for line in lines]
        if last:
            out.append(last)
    else:
        out = [line[:-1] if line.endswith('\r') else line for line in lines]
        if last:
            out.append(last[:-1] if last.endswith('\r') else last)
    if check:
        for i, line in enumerate(out):
            if keepends:
                line = line.removesuffix('\n').removesuffix('\r')
            found = _PYTHON_ONLY_LINE_BREAK.search(line.split('#', 1)[0])
            if found:
                raise LineBreakCharacterError(i + 1, line, found.group())
            if '\r' in line:
                raise LineBreakCharacterError(i + 1, line, '\r')
    return out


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


def network_function_parameters(parameters, computed):
    """The parameters BNG2.pl writes to a ``.net`` file as functions, each with the name in its
    definition that makes it one.

    ``parameters`` maps each parameter to its right-hand side, in the order of the file, and
    ``computed`` holds the model's observables and functions. BNG2.pl makes a function of a
    parameter that refers to one of those, to a parameter defined below it (``c c0`` above
    ``c0 1``), or to another parameter it made a function. Every other parameter stays in the
    ``.net`` file's parameters block, where a backend can set it.
    """
    causes, above = {}, set()
    for name, rhs in parameters.items():
        try:
            references = referenced_names(rhs)
        except BnglExpressionError:     # BNG2.pl reads a few forms PyBNF does not, such as !x
            references = re.findall(r'[A-Za-z_]\w*', rhs)
        for ref in sorted(references):
            if ref in computed or ref in causes or (ref in parameters and ref not in above):
                causes[name] = ref
                break
        above.add(name)
    return causes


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
