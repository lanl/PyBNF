"""Seventh-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, 123fd36a).

Written by a reviewer who did not write the change. They cover the eighth commit, which changes
texts and the wording of one refusal message: each test takes a sentence that commit wrote (in
docs/petab.rst, the ADR-0028 addendum, the changelog fragment or the message of
``_classify_column``) and checks it against something other than PyBNF's own output. The
oracles:

1. **libpetab-python's default lint** (``Problem.validate``) on the problem an export wrote, for
   "gives a problem libpetab-python's lint refuses" and for a problem that must be valid.
2. **libpetab-python 0.11.0's BNGL reader** (``petab._models.bngl_model.parse_bngl``) for the
   functions a PEtab reader finds in a model. These tests skip on a libpetab-python without it.
3. **BNG2.pl** (``writeXML``, no network generation) for whether BioNetGen accepts a line and
   which function it reads on it, which is what the message and the changelog say of it. These
   tests skip without ``BNGPATH``.
4. **The sentences of docs/petab.rst ("Exporting a PyBNF job"), read by hand**, turned into the
   outcome they state for each case of a grid (refused; written and refused by the lint; written
   and valid). The grid's outcome is then taken from oracle 1 and the output folder.
5. **The conf, the model and the data file, written by hand here**, for what the message may
   name (the column, the model file, the user's own label) and for a formula "written as given".
6. **The output folder, listed by hand**, for whether a refused export wrote a file.

As written, a test that failed at 123fd36a was ``xfail(strict=False, raises=AssertionError)`` with the finding
in its reason.

Adapted by the author after the ninth commit, which rewords the refusal's advice, the docs and
ADR sentence on a function line with neither ``()`` nor ``=``, and the changelog sentence on line
labels: ``_documented`` now reads the corrected docs (a data column named ``f`` on such a line is
refused when inlined), so that case loses its ``xfail``; the test of removing only the label or
only the index is moot and a strict ``xfail``; the form-feed cases, the same on main, stay
``xfail``, now strict, with a reason that says so. ``_COLUMN_INLINED_ON_F_1`` is kept as the
record of the finding.

Adapted again by the author after merging main at 1f365bd7, whose #1097 splits BNGL text at
line feeds only, as BNG2.pl does, and refuses a line that holds a form feed, a vertical tab or
a lone carriage return outside a comment: the form-feed cases are refused now, not read
otherwise, so they leave ``FORMS`` for
``test_a_line_break_character_after_the_label_is_refused`` (added by the author), which checks
the refusal and the line it names.
"""

import csv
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
_HEAD = '''output_dir = output/x
edition = 2
model: inducible_gene.bngl
bngl_backend = bngsim
job_type = de
'''
_TAIL = ('condition: stim_off, perturbations: Stimulus_isOn = 0\n'
         'experiment: washout, condition: stim_off, data: washout.exp\n'
         'uniform_var = k_deg  0.1  10.0\npopulation_size = 12\nmax_iterations = 30\n')
_MISSING = "Missing parameter(s) in the model or the parameters table: {'twice'}"


def _finding(reason):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason)


def _libpetab_reader():
    return pytest.importorskip(
        'petab._models.bngl_model',
        reason="needs libpetab-python's BNGL reader (0.11.0)").parse_bngl


def _lint_errors(problem_yaml):
    """The error messages of libpetab-python's default lint for a written problem."""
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


def _job(tmp_path, functions, column='A_tot', objective='objective = sos\n', conf_lines='',
         name='job'):
    """A copy of the tutorial's washout job whose model has ``functions`` added under its one
    function line and whose data column is named ``column``."""
    job = tmp_path / name
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    (job / 'inducible_gene.bngl').write_text(_model_text(functions))
    data = job / 'washout.exp'
    head, *body = data.read_text().splitlines()
    assert head.split()[1:] == ['time', 'A_tot']
    data.write_text('\n'.join([f'# time\t{column}', *body]) + '\n')
    (job / 'x.conf').write_text(_HEAD + objective + conf_lines + _TAIL)
    return job / 'x.conf'


def _export(conf, out, inline=False):
    """('refused', message) with no file written, or ('written', lint errors)."""
    try:
        export_job(conf, out, inline_functions=inline)
    except (PybnfError, NotImplementedError) as error:
        assert _files(out) == []
        return 'refused', str(error)
    return 'written', _lint_errors(out / 'problem.yaml')


# ---------------------------------------------------------------------------
# The sentences of docs/petab.rst on a function line, case by case
# ---------------------------------------------------------------------------

LABELS = {'no label': '', 'label': 'L9: ', 'index': '12\t', 'both': '7 L9 : '}
DECLARATIONS = {'f() = ...': 'twice() = A_tot * 2', 'f 1': 'twice A_tot * 2'}
_MEASUREMENT = 'twice * 3'
_NOISE = '0.1 + 0.2 * twice'
# use: (further function lines, data column, objective line, further conf lines)
USES = {
    'data column': ([], 'twice', 'objective = sos\n', ''),
    'function calling it': (['g() = twice() + 1'], 'g', 'objective = sos\n', ''),
    'function naming it': (['g() = twice + 1'], 'g', 'objective = sos\n', ''),
    'measurement model': ([], 'm', 'objective = sos\n', f'observable: m, formula: {_MEASUREMENT}\n'),
    'noise formula': ([], 'A_tot',
                      f'noise_model = gaussian, sigma = prediction_formula {_NOISE}\n', ''),
}


def _documented(label, declaration, use, inline):
    """The outcome docs/petab.rst states, read by hand (as adapted after the ninth commit):

    - with a label or an index: "a data column named f, or an inlined function that calls f, is
      refused";
    - on ``f 1`` without a label: "a data column named f (when functions are not inlined;
      inlined, it is refused, as f has no body to inline) or an inlined function that calls f
      gives a problem libpetab-python's lint refuses";
    - "A measurement-model or noise formula from the configuration is written as given, so one
      that names a function libpetab-python cannot find gives such a problem too" (it cannot
      find one on a line with a label, or on ``f 1``);
    - otherwise nothing is said, so the problem is valid.
    """
    found_by_libpetab = label == 'no label' and declaration == 'f() = ...'
    if use in ('measurement model', 'noise formula'):
        return 'valid' if found_by_libpetab else 'lint refuses'
    asked = use == 'data column' or inline          # a function is only inlined when asked
    if label != 'no label':
        return 'refused' if asked else 'valid'
    if declaration == 'f 1':
        # Adapted (ninth commit): the docs now say a data column named f, inlined, is refused.
        if use == 'data column' and inline:
            return 'refused'
        return 'lint refuses' if asked else 'valid'
    return 'valid'


_COLUMN_INLINED_ON_F_1 = (
    "FINDING (trivial; text; main 50e61336 does the same): docs/petab.rst and the ADR-0028 "
    "addendum say that on a function line with neither '()' nor '=' a data column named f "
    "gives a problem libpetab-python's lint refuses. That holds without inline_functions. With "
    "inline_functions=True the export of the column 'twice' of 'twice A_tot * 2' is refused "
    "(NotImplementedError: \"Function 'twice' ... has no inlinable body\") and nothing is "
    "written.")


def _grid():
    for label in LABELS:
        for declaration in DECLARATIONS:
            for use in USES:
                for inline in (False, True):
                    yield pytest.param(
                        label, declaration, use, inline,
                        id=f"{label}, {declaration}, {use}{', inlined' if inline else ''}")


@pytest.mark.parametrize('label, declaration, use, inline', list(_grid()))
def test_the_docs_state_the_outcome_of_each_use_of_a_function_line(
        label, declaration, use, inline, tmp_path):
    # Oracles: the docs' sentences read by hand (_documented), libpetab-python's reader for
    # whether a PEtab reader finds the function, its lint on what was written, and the output
    # folder. A case the docs leave out would show as 'lint refuses' where they say 'valid'.
    parse_bngl = _libpetab_reader()
    functions, column, objective, conf_lines = USES[use]
    line = LABELS[label] + DECLARATIONS[declaration]
    found = 'twice' in parse_bngl(_model_text([line, *functions])).function_names
    assert found == (label == 'no label' and declaration == 'f() = ...')
    conf = _job(tmp_path, [line, *functions], column, objective, conf_lines)
    out = tmp_path / 'out'
    outcome, detail = _export(conf, out, inline)
    if outcome == 'written':
        assert detail in ([], [_MISSING]), detail
        outcome = 'lint refuses' if detail else 'valid'
        with open(out / 'observables.tsv', newline='') as handle:
            row, = csv.DictReader(handle, delimiter='\t')
        # "written as given": the formula typed into the conf above, character for character.
        if use == 'measurement model':
            assert row['observableFormula'] == _MEASUREMENT
        if use == 'noise formula':
            assert row['noiseFormula'] == _NOISE
    assert outcome == _documented(label, declaration, use, inline), detail


# ---------------------------------------------------------------------------
# The reworded refusal message, for an index, a label and both
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('inline', [False, True], ids=['bare', 'inlined'])
@pytest.mark.parametrize('declaration', sorted(DECLARATIONS))
@pytest.mark.parametrize('label', ['label', 'index', 'both'])
def test_the_refusal_says_only_what_is_true_of_the_line(label, declaration, inline, tmp_path):
    # Oracles: BNG2.pl for "BioNetGen reads that line as the function 'twice'"; libpetab-python's
    # reader for "finds no function on it"; the model typed here for "begins with a line label
    # or an index" and for the message quoting no line the user did not write.
    parse_bngl = _libpetab_reader()
    line = LABELS[label] + DECLARATIONS[declaration]
    text = _model_text([line])
    outcome, message = _export(_job(tmp_path, [line], column='twice'), tmp_path / 'out', inline)
    assert outcome == 'refused'
    assert "Exp column 'twice' names the function 'twice' of model 'inducible_gene.bngl'" \
        in message
    assert "begins with a line label or an index (such as 'lab: ' or '1 ')" in message
    assert line.lstrip()[0] in '0123456789L' and not line.startswith('twice')
    assert "BioNetGen reads that line as the function 'twice'" in message
    assert _bng_functions(text, tmp_path / 'bng') == {'twice', 'prod_rate'}
    assert "libpetab-python 0.11.0's BNGL reader finds no function on it" in message
    assert parse_bngl(text).function_names == {'prod_rate'}
    # The user's model has no label 'lab' and no line "lab: twice() = ...": the message must not
    # show one as the declaration (the seventh commit's wording did), nor advise inlining, which
    # is refused too.
    assert "lab: twice" not in message and "= ..." not in message
    assert 'inline_functions' not in message


@pytest.mark.parametrize('declaration', ['twice() = A_tot * 2', 'twice = A_tot * 2'])
@pytest.mark.parametrize('label', sorted(LABELS.values())[1:], ids=repr)
def test_removing_the_label_and_the_index_gives_a_problem_the_lint_accepts(
        label, declaration, tmp_path):
    # Oracle: libpetab-python's lint on the export of the job with what the message says to
    # remove taken off the line by hand.
    _libpetab_reader()
    assert _export(_job(tmp_path, [label + declaration], column='twice', name='labelled'),
                   tmp_path / 'refused')[0] == 'refused'
    assert _export(_job(tmp_path, [declaration], column='twice', name='plain'),
                   tmp_path / 'out') == ('written', [])


_ONE_OF_TWO = (
    "FINDING (trivial; wording): the refusal ends \"Remove the label or the index from the "
    "line.\" On a line with both ('7 L9 : twice() = A_tot * 2', which BNG2.pl accepts) removing "
    "one of the two leaves a line the export refuses with the same message; both must go.")


@pytest.mark.parametrize('kept', ['7 ', 'L9 : '], ids=['label removed', 'index removed'])
@_finding('Moot after the ninth commit (#1084): the refusal now says to remove the label and '
          "the index, whichever the line has, so that it begins with the function's name. As "
          'written: ' + _ONE_OF_TWO)
def test_removing_the_label_or_the_index_is_enough_on_a_line_with_both(kept, tmp_path):
    # Oracles: BNG2.pl for the line with both being a valid model; libpetab-python's lint for
    # the export after the advice is followed to the letter (one of the two removed by hand).
    _libpetab_reader()
    assert _bng_functions(_model_text(['7 L9 : twice() = A_tot * 2']), tmp_path / 'bng') == {
        'twice', 'prod_rate'}
    conf = _job(tmp_path, [kept + 'twice() = A_tot * 2'], column='twice')
    assert _export(conf, tmp_path / 'out') == ('written', [])


# ---------------------------------------------------------------------------
# The changelog (as the reviewer read it at 123fd36a): "a line label of a form BioNetGen accepts
# is no longer read as a function's name"
# ---------------------------------------------------------------------------

# Kept as the record of the finding: no test uses it since the merge of main at 1f365bd7.
_SPLIT_AFTER_THE_LABEL = (
    "Resolved on main by #1097, which splits BNGL text at \\n only, as BNG2.pl "
    "splits it, and refuses a line that holds such a character outside a comment: "
    "test_a_line_break_character_after_the_label_is_refused "
    "checks the refusal. Before the merge of main at 1f365bd7: "
    "Same on main and not changed by this pull request; the changelog now says only that a "
    "label or an index followed by a space or a tab is not read as a function's name. As found "
    "at 123fd36a: FINDING (trivial; main 50e61336 reads the same; the same cause as review 4's form-feed "
    "finding): the changelog now says a line label of a form BioNetGen accepts is no longer "
    "read as a function's name. BNG2.pl 2.9.3 accepts a form feed, a vertical tab or a lone "
    "carriage return as the white space after a label or an index and reads the function "
    "'twice', but str.splitlines() ends the line there, so parse_model reads the label ('lab', "
    "'1') as a function's name as well as 'twice'. libpetab-python's reader finds 'twice' only. "
    "A data column named 'lab' is then written as observableFormula 'lab', which the lint "
    "refuses (\"Missing parameter(s) ... {'lab'}\").")
FORMS = [
    # Forms reviews 4 to 6 ran through BNG2.pl, and ones they did not.
    'lab: ', 'lab : ', 'lab:\t', '1 ', '01 ', '1\t', '1 lab: ', '_: ', 'end: ', 'if: ', 'time: ',
    'twice: ', ' lab: ', 'lab: \\\n  ', 'lab\\\n: ',
    # Forms on which the export reads a function named by the label; the changelog's sentence
    # holds if BNG2.pl refuses each.
    'lab:', 'lab :', 'lab:\\\n', '1: ', '1. ', '1e3 ', 'a.b: ', 'lab:: ', 'lab1 ',
]
# A form feed, a vertical tab or a lone carriage return straight after the label or the
# index: finding _SPLIT_AFTER_THE_LABEL, refused since main's #1097.
SPLIT_AFTER_THE_LABEL = ['lab:\x0c', 'lab:\x0b', 'lab:\r', '1\x0c', '1\x0b']


@pytest.mark.parametrize('form', FORMS, ids=repr)
def test_a_label_read_as_a_function_name_is_on_a_line_bng_refuses(form, tmp_path):
    # Oracles: BNG2.pl for whether BioNetGen accepts the form and the function it reads;
    # libpetab-python's reader for the functions a PEtab reader finds.
    parse_bngl = _libpetab_reader()
    text = _model_text([form + 'twice() = A_tot * 2'])
    bng = _bng_functions(text, tmp_path / 'bng')
    mine = bngl_reader.parse_model(text)
    if bng is None:
        return                      # not a form BioNetGen accepts: the sentence says nothing
    assert bng == {'twice', 'prod_rate'}
    # Only the function BioNetGen reads may be read, on the line or as a labelled one.
    assert mine.function_names | mine.labelled_function_names == bng, mine.function_names
    assert mine.function_names == parse_bngl(text).function_names


@pytest.mark.parametrize('form', SPLIT_AFTER_THE_LABEL, ids=repr)
def test_a_line_break_character_after_the_label_is_refused(form, tmp_path):
    # Finding _SPLIT_AFTER_THE_LABEL, resolved on main by #1097: the reader ended the line
    # at the character and read the label as a function's name; it now refuses the line.
    # Oracles: BNG2.pl, which reads 'twice' on the line; the line's number counted by hand
    # at line feeds, as BNG2.pl counts lines.
    line = form + 'twice() = A_tot * 2'
    text = _model_text([line])
    assert _bng_functions(text, tmp_path / 'bng') == {'twice', 'prod_rate'}
    with pytest.raises(LineBreakCharacterError) as refused:
        bngl_reader.parse_model(text)
    assert refused.value.line_number == text.split('\n').index('    ' + line) + 1
    assert refused.value.character in form


def test_a_label_without_white_space_after_its_colon_is_one_bng_refuses(tmp_path):
    # The eighth commit's message: "On 'lab:f() = 1' (no white space after the colon), which
    # BNG2.pl refuses". Oracle: BNG2.pl, and for contrast the same line with the space.
    assert _bng_functions(_model_text(['lab:f() = 1']), tmp_path / 'a') is None
    assert _bng_functions(_model_text(['lab: f() = 1']), tmp_path / 'b') == {'f', 'prod_rate'}
