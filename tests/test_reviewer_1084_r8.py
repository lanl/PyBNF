"""Eighth-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, a3a9e17b).

Written by a reviewer who did not write the change. They cover the ninth commit, which rewords
the closing advice of the labelled-function refusal of ``_classify_column`` and one sentence
each of docs/petab.rst, the ADR-0028 addendum and the changelog fragment. Each test takes a
sentence that commit wrote and checks it against something other than PyBNF's own output. The
oracles:

1. **The advice followed by hand.** The model line is typed here as a prefix (a label, an index
   or both) and a declaration; "remove the label and the index, whichever the line has, so that
   it begins with the function's name" is done by dropping the typed prefix, not by any PyBNF
   code, and the job is exported again.
2. **libpetab-python's default lint** (``Problem.validate``) on the problem an export wrote, for
   whether following the advice gives a valid problem and for "gives a problem
   libpetab-python's lint refuses".
3. **libpetab-python 0.11.0's BNGL reader** (``petab._models.bngl_model.parse_bngl``) for the
   functions a PEtab reader finds. These tests skip on a libpetab-python without it.
4. **BNG2.pl** (``writeXML``) for whether BioNetGen accepts a line and which function it reads
   on it. These tests skip without ``BNGPATH``.
5. **The output folder, listed by hand**, for whether a refused export wrote a file.
6. **The text files of the repository, read as text**, for the old advice being gone from the
   message's siblings (the docs and the ADR).

As written, a test that failed at a3a9e17b was ``xfail(strict=False, raises=AssertionError)`` with the finding
in its reason.

Adapted by the author after the tenth commit, which changes texts only: the findings' tests stay
``xfail``, now strict, and each reason says first that the case is the same on main and where
the texts state it.

Adapted again by the author after merging main at 1f365bd7, whose #1097 splits BNGL text at
line feeds only, as BNG2.pl does, and refuses a line that holds a form feed, a vertical tab or
a lone carriage return outside a comment: the cases with such a character after the space or
the tab are refused now, not read otherwise, so they leave
``test_a_label_or_an_index_followed_by_a_space_or_a_tab_is_not_read_as_a_name`` for
``test_a_line_break_character_after_the_space_or_the_tab_is_refused`` (added by the author),
which checks the refusal and the line it names.
"""

import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
from importlib import import_module
from pathlib import Path

import pytest

import pybnf
from pybnf._bngl_parameters import LineBreakCharacterError
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

bngl_reader = import_module('pybnf.petab._bngl')

REPOSITORY = Path(pybnf.__file__).resolve().parents[1]
PROTOCOLS = REPOSITORY / 'examples' / 'tutorial' / '29_petab_protocols'

_FUNCTION = '    prod_rate()  k_prod * Stimulus_isOn'
_CONF = '''output_dir = output/x
edition = 2
model: inducible_gene.bngl
bngl_backend = bngsim
job_type = de
objective = sos
condition: stim_off, perturbations: Stimulus_isOn = 0
experiment: washout, condition: stim_off, data: washout.exp
uniform_var = k_deg  0.1  10.0
population_size = 12
max_iterations = 30
'''
_MISSING = "Missing parameter(s) in the model or the parameters table: {'twice'}"
_ADVICE = ("Remove the label and the index, whichever the line has, so that it begins with the "
           "function's name.")


def _finding(reason):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason)


def _libpetab_reader():
    return pytest.importorskip(
        'petab._models.bngl_model',
        reason="needs libpetab-python's BNGL reader (0.11.0)").parse_bngl


def _lint_errors(problem_yaml):
    from petab.v2 import Problem
    results = Problem.from_yaml(str(problem_yaml)).validate()
    return [issue.message for issue in results if type(issue).__name__ == 'ValidationError']


def _files(folder):
    return sorted(p.name for p in folder.iterdir()) if folder.exists() else []


def _model_text(functions):
    text = (PROTOCOLS / 'inducible_gene.bngl').read_text()
    assert text.count(_FUNCTION) == 1
    return text.replace(_FUNCTION, _FUNCTION + ''.join('\n    ' + line for line in functions))


def _bng_functions(text, work):
    """The function ids BNG2.pl writes for ``text``, or None when it refuses the model."""
    bngpath = os.environ.get('BNGPATH')
    if not bngpath or not (Path(bngpath) / 'BNG2.pl').exists():
        pytest.skip('needs BNG2.pl (BNGPATH)')
    work.mkdir(parents=True, exist_ok=True)
    (work / 'm.bngl').write_text(text + '\nwriteXML()\n')
    done = subprocess.run(['perl', str(Path(bngpath) / 'BNG2.pl'), 'm.bngl'], cwd=work,
                          capture_output=True, text=True)
    if done.returncode != 0 or not (work / 'm.xml').exists():
        return None
    root = ET.parse(work / 'm.xml').getroot()
    ns = root.tag.split('}')[0] + '}'
    return {f.get('id') for f in root.iter(ns + 'Function')}


def _job(tmp_path, functions, column, name):
    """A copy of the tutorial's washout job whose model has ``functions`` added under its one
    function line and whose data column is named ``column``."""
    job = tmp_path / name
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    (job / 'inducible_gene.bngl').write_text(_model_text(functions))
    data = job / 'washout.exp'
    head, *body = data.read_text().splitlines()
    assert head.split()[1:] == ['time', 'A_tot']
    data.write_text('\n'.join([f'# time\t{column}', *body]) + '\n')
    (job / 'x.conf').write_text(_CONF)
    return job / 'x.conf'


def _export(tmp_path, functions, name, inline=False, column='twice'):
    """('refused', message) with no file written, or ('written', lint errors)."""
    out = tmp_path / (name + '_out')
    try:
        export_job(_job(tmp_path, functions, column, name), out, inline_functions=inline)
    except (PybnfError, NotImplementedError) as error:
        assert _files(out) == []
        return 'refused', str(error)
    return 'written', _lint_errors(out / 'problem.yaml')


# ---------------------------------------------------------------------------
# The new advice, followed by hand on a line with a label, an index and both
# ---------------------------------------------------------------------------

# What stands before the function's name, typed by hand: a label, an index, both, and a label
# spelled like the function ("begins with the function's name" must not be read off the label).
PREFIXES = {'label': 'L9: ', 'label, tab': 'L9:\t', 'index': '12\t', 'index, space': '3 ',
            'both': '7 L9 : ', 'both, label named like the function': '01 twice: '}
WITH_A_BODY = ['twice() = A_tot * 2', 'twice = A_tot * 2']


@pytest.mark.parametrize('inline', [False, True], ids=['bare', 'inlined'])
@pytest.mark.parametrize('declaration', WITH_A_BODY)
@pytest.mark.parametrize('prefix', sorted(PREFIXES))
def test_following_the_advice_by_hand_gives_a_problem_the_lint_accepts(
        prefix, declaration, inline, tmp_path):
    # Oracles: BNG2.pl (the labelled line is a model BioNetGen accepts and reads 'twice' on);
    # the advice applied by hand (the typed prefix dropped); libpetab-python's reader and lint
    # on the export of the line that is left.
    parse_bngl = _libpetab_reader()
    line = PREFIXES[prefix] + declaration
    assert _bng_functions(_model_text([line]), tmp_path / 'bng') == {'twice', 'prod_rate'}
    outcome, message = _export(tmp_path, [line], 'labelled', inline)
    assert outcome == 'refused'
    assert message.endswith(_ADVICE)
    assert 'Remove the label or the index' not in message
    followed = line[len(PREFIXES[prefix]):]         # the label and the index, whichever it has
    assert followed.startswith('twice')             # "so that it begins with the function's name"
    assert 'twice' in parse_bngl(_model_text([followed])).function_names
    assert _export(tmp_path, [followed], 'followed', inline) == ('written', [])


@pytest.mark.parametrize('inline', [False, True], ids=['bare', 'inlined'])
@pytest.mark.parametrize('kept', ['7 ', 'L9 : '], ids=['index kept', 'label kept'])
def test_on_a_line_with_both_the_advice_needs_both_removed(kept, inline, tmp_path):
    # The reason the ninth commit gives for "and": with one of the two left, the line does not
    # begin with the function's name and is refused with the same advice. Oracles: the line
    # typed here; libpetab-python's reader (it still finds no function on it); the folder.
    parse_bngl = _libpetab_reader()
    line = kept + 'twice() = A_tot * 2'
    assert not line.startswith('twice')
    assert parse_bngl(_model_text([line])).function_names == {'prod_rate'}
    outcome, message = _export(tmp_path, [line], 'half', inline)
    assert outcome == 'refused' and message.endswith(_ADVICE)


_ADVICE_ON_F_1 = (
    "Same on main for the line without a label and not changed by this pull request; "
    "docs/petab.rst states it. As found at a3a9e17b: FINDING (trivial; known since review 6 as F1, and main 50e61336 writes the same problem "
    "for the line without a label): the ninth commit's subject says the advice is worded for "
    "every line form. On a labelled function line with neither '()' nor '=' ('L9: twice A_tot "
    "* 2', '12\\ttwice A_tot * 2', '7 L9 : twice A_tot * 2'; BNG2.pl reads 'twice' on each) the "
    "refusal gives the same advice, and the line that then begins with the function's name "
    "does not give a valid problem: without inline_functions the export writes "
    "observableFormula 'twice' and the lint says \"Missing parameter(s) in the model or the "
    "parameters table: {'twice'}\"; with inline_functions it is refused again (no inlinable "
    "body). docs/petab.rst states this case in its next sentence; the message does not.")


@pytest.mark.parametrize('inline', [False, True], ids=['bare', 'inlined'])
@pytest.mark.parametrize('prefix', ['label', 'index', 'both'])
@_finding(_ADVICE_ON_F_1)
def test_following_the_advice_on_a_line_with_neither_form_gives_a_valid_problem(
        prefix, inline, tmp_path):
    # Oracles: BNG2.pl; the advice applied by hand; libpetab-python's lint.
    _libpetab_reader()
    line = PREFIXES[prefix] + 'twice A_tot * 2'
    assert _bng_functions(_model_text([line]), tmp_path / 'bng') == {'twice', 'prod_rate'}
    outcome, message = _export(tmp_path, [line], 'labelled', inline)
    assert outcome == 'refused' and message.endswith(_ADVICE)
    followed = line[len(PREFIXES[prefix]):]
    assert followed.startswith('twice')
    assert _export(tmp_path, [followed], 'followed', inline) == ('written', [])


# ---------------------------------------------------------------------------
# docs/petab.rst and the ADR: a data column named f on 'f 1', inlined and not
# ---------------------------------------------------------------------------

def test_a_column_on_a_line_with_neither_form_is_written_bare_and_refused_inlined(tmp_path):
    # docs/petab.rst at a3a9e17b: "a data column named f (when functions are not inlined;
    # inlined, it is refused, as f has no body to inline) or an inlined function that calls f
    # gives a problem libpetab-python's lint refuses". Oracles: libpetab-python's reader and
    # lint; the folder; the line typed here, which has no '=' and so no body.
    parse_bngl = _libpetab_reader()
    line = 'twice A_tot * 2'
    assert '=' not in line
    assert parse_bngl(_model_text([line])).function_names == {'prod_rate'}
    assert _export(tmp_path, [line], 'bare') == ('written', [_MISSING])
    outcome, message = _export(tmp_path, [line], 'inlined', inline=True)
    assert outcome == 'refused'
    assert "'twice'" in message and 'body' in message
    caller = [line, 'g() = twice() + 1']
    assert _export(tmp_path, caller, 'caller', inline=True, column='g') == ('written', [_MISSING])
    assert _export(tmp_path, caller, 'caller_bare', column='g') == ('written', [])


# ---------------------------------------------------------------------------
# The changelog: "a line label or an index followed by a space or a tab is no longer read as a
# function's name"
# ---------------------------------------------------------------------------

# Kept as the record of the finding: no test uses it since the merge of main at 1f365bd7.
_SPACE_THEN_A_LINE_END = (
    "Resolved on main by #1097, which splits BNGL text at \\n only, as BNG2.pl "
    "splits it, and refuses a line that holds such a character outside a comment: "
    "test_a_line_break_character_after_the_space_or_the_tab_is_refused "
    "checks the refusal. Before the merge of main at 1f365bd7: "
    "Same on main and not changed by this pull request; after the tenth commit the changelog "
    "says only spaces and tabs may separate the label or the index from the function's name. "
    "As found at a3a9e17b: FINDING (trivial; text; main 50e61336 reads the same; the cause review 7 gave for a form "
    "feed straight after the label): the changelog now says a line label or an index followed "
    "by a space or a tab is no longer read as a function's name. A label or an index followed "
    "by a space or a tab and then a form feed, a vertical tab or a lone carriage return "
    "('lab: \\x0ctwice() = A_tot * 2', '1 \\rtwice() = A_tot * 2') is a line BNG2.pl 2.9.3 "
    "accepts and reads 'twice' on, and str.splitlines() still ends the line after the space, "
    "so parse_model reads 'lab' (or '1') as a function's name beside 'twice'; "
    "libpetab-python's reader finds 'twice' only. The sentence holds when only spaces and tabs "
    "stand between the label or the index and the function's name.")
FOLLOWED_BY_A_SPACE_OR_A_TAB = [
    'lab: ', 'lab:\t', 'lab : ', 'lab\t:\t', 'lab:  \t ', '1 ', '1\t', '01  ', '1 lab: ',
    '1\tlab\t:\t',
]
# A space or a tab and then a form feed, a vertical tab or a lone carriage return: finding
# _SPACE_THEN_A_LINE_END, refused since main's #1097.
SPACE_THEN_A_LINE_END = ['lab: \x0c', 'lab:\t\x0b', 'lab: \r', '1 \x0c', '1\t\x0b', '1 \r']


@pytest.mark.parametrize('form', FOLLOWED_BY_A_SPACE_OR_A_TAB, ids=repr)
def test_a_label_or_an_index_followed_by_a_space_or_a_tab_is_not_read_as_a_name(form, tmp_path):
    # Oracles: BNG2.pl for the form being a label or an index (it accepts the line and reads
    # 'twice' on it); libpetab-python's reader for the functions a PEtab reader finds.
    parse_bngl = _libpetab_reader()
    assert form[-1] in ' \t'       # followed by a space or a tab
    text = _model_text([form + 'twice() = A_tot * 2'])
    assert _bng_functions(text, tmp_path / 'bng') == {'twice', 'prod_rate'}
    mine = bngl_reader.parse_model(text)
    assert not {'lab', '1', '01'} & set(mine.function_names), sorted(mine.function_names)
    assert mine.function_names == parse_bngl(text).function_names


@pytest.mark.parametrize('form', SPACE_THEN_A_LINE_END, ids=repr)
def test_a_line_break_character_after_the_space_or_the_tab_is_refused(form, tmp_path):
    # Finding _SPACE_THEN_A_LINE_END, resolved on main by #1097: the reader ended the line
    # after the space and read the label or the index as a function's name; it now refuses
    # the line. Oracles: BNG2.pl, which reads 'twice' on the line; the line's number
    # counted by hand at line feeds, as BNG2.pl counts lines.
    assert form.rstrip('\x0c\x0b\r')[-1] in ' \t'       # a space or a tab first
    line = form + 'twice() = A_tot * 2'
    text = _model_text([line])
    assert _bng_functions(text, tmp_path / 'bng') == {'twice', 'prod_rate'}
    with pytest.raises(LineBreakCharacterError) as refused:
        bngl_reader.parse_model(text)
    assert refused.value.line_number == text.split('\n').index('    ' + line) + 1
    assert refused.value.character in form


# ---------------------------------------------------------------------------
# The message's siblings say the same
# ---------------------------------------------------------------------------

def test_no_text_keeps_the_advice_to_remove_one_of_the_two():
    # Oracle: the files read as text. The docs give the advice in their own words; neither they
    # nor the ADR nor the exporter may still say that removing the label (alone) is enough.
    docs = (REPOSITORY / 'docs' / 'petab.rst')
    if not docs.exists():
        pytest.skip('needs the repository checkout (docs/)')
    texts = {
        'docs/petab.rst': ' '.join(docs.read_text().split()),
        'ADR-0028': ' '.join((REPOSITORY / 'docs' / 'adr' /
                              '0028-petab-aligned-config-explicit-experiments.md')
                             .read_text().split()),
        'export.py': ' '.join((REPOSITORY / 'pybnf' / 'petab' / 'export.py').read_text().split()),
    }
    for name, text in texts.items():
        assert 'Remove the label or the index' not in text, name
        assert 'Remove the label to export' not in text, name
    assert ("To export such a model, remove everything before the function's name on that line."
            in texts['docs/petab.rst'])
