"""Sixth-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, cf6a2475).

Written by a reviewer who did not write the change. They cover the seventh commit: a BNGL
function line with a line label or an index declares no function to the PEtab layer, as
libpetab-python 0.11.0's BNGL reader reads it. No expected value comes from PyBNF's own output.
The oracles:

1. **libpetab-python 0.11.0's BNGL reader** (``petab._models.bngl_model.parse_bngl``) for the
   functions a ``functions`` block declares to a PEtab reader, on generated label and
   declaration forms and on every shipped ``.bngl`` file. These tests skip on a libpetab-python
   without the reader.
2. **libpetab-python's default lint** (``Problem.validate``) on a problem the export wrote: a
   job is either refused or gives a problem the lint has no error for.
3. **The same lint on a problem assembled by hand**: the tables the export writes for the
   tutorial job as shipped, with the function lines under test typed into the written model
   file. If the lint accepts that problem, a PEtab reader accepts the job, so refusing it is a
   wrong refusal; if the lint reports the ids are not unique, the job must be refused.
4. **BNG2.pl** (``writeXML``, no network generation) for which models BioNetGen accepts and the
   functions it reads from them, so that a finding is about a valid model. These tests skip
   without ``BNGPATH``.
5. **The model text and the conf, read by hand**, for what a refusal message may say (the
   column, the model file, the advice) and for the line an imported model must still hold.
6. **The output folder, listed by hand**, for whether a refused export wrote a file.

As written, a test that failed at cf6a2475 was ``xfail(strict=False, raises=AssertionError)``
with the finding in its reason.

Adapted by the author after the eighth commit, which changes texts and the wording of one
message only: its findings F1 (a function line with neither ``()`` nor ``=``) and F3 (a label
with no white space after its colon) are the same on main 50e61336 and are not changed by this
pull request; the docs, the ADR-0028 addendum and the changelog now state F1 and narrow the
claim F3 tested. Their tests stay ``xfail``, now strict, and after the ninth commit their two
reasons say so before the reviewer's text.

Adapted again by the author after merging main at 058551cc, whose #1099 (#1095) reads a BNGL
parameters block with one shared reader and BNG2.pl's rule: the lint clinic's model that
misspells ``end parameters`` on purpose is refused by that reader, so the scan of shipped models
expects that one refusal.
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
from pybnf._bngl_parameters import ParameterLineError
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

bngl_reader = import_module('pybnf.petab._bngl')

REPOSITORY = Path(pybnf.__file__).resolve().parents[1]
EXAMPLES = REPOSITORY / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'

_FUNCTION = '    prod_rate()  k_prod * Stimulus_isOn'
_HEAD = '''output_dir = output/x
edition = 2
model: inducible_gene.bngl
bngl_backend = bngsim
job_type = de
'''
_SIZE = 'population_size = 12\nmax_iterations = 30\n'
_K_DEG = 'uniform_var = k_deg  0.1  10.0\n'

# Label forms BNG2.pl 2.9.3 accepts on a function line (reviews 4 and 5 found them by running
# it; test_bng_reads_the_function_under_each_label runs it again here).
BNG_LABELS = ['1 ', '12\t', '0 ', 'lab: ', 'L9: ', 'k_deg: ', 'A_tot: ', 'twice: ', 'lab : ',
              'lab  :  ', '_l: ', '_l : ', '1 lab: ', '1 lab : ', '7  lab_2 :  ', 'lab\t:\t',
              'lab \\\n : ', 'lab: \\\n  ', '1 \\\n  ']
# Function lines that declare ``twice`` to BNG2.pl. On the last two (neither ``()`` nor ``=``)
# libpetab-python finds no function and the export reads ``twice``: the documented exception.
DECLARATIONS = ['twice() = A_tot * 2', 'twice = A_tot * 2', 'twice() A_tot * 2',
                'twice()=A_tot*2  # doubled: see the notes', 'twice ( ) = A_tot * 2',
                'twice(x) = x * 2', 'twice() = \\\n      A_tot * 2', 'twice\\\n() = A_tot * 2',
                'twice() = if(A_tot > 1, A_tot * 2, 0)']
NEITHER = ['twice A_tot * 2', 'twice']


def _finding(reason):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason)


def _libpetab_reader():
    return pytest.importorskip(
        'petab._models.bngl_model',
        reason="needs libpetab-python's BNGL reader (0.11.0)").parse_bngl


def _lint_errors(problem_yaml):
    """The error messages of libpetab-python's default lint for a written problem."""
    pytest.importorskip('petab.v2.lint')
    from petab.v2 import Problem
    results = Problem.from_yaml(str(problem_yaml)).validate()
    return [issue.message for issue in results if type(issue).__name__ == 'ValidationError']


def _rows(path):
    with open(path, newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def _files(folder):
    return sorted(p.name for p in folder.iterdir()) if folder.exists() else []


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


def _with_functions(text, functions):
    """``text`` (the tutorial model, or the copy an export wrote) with ``functions`` (lines)
    typed in under its one function line."""
    assert text.count(_FUNCTION) == 1
    return text.replace(_FUNCTION, _FUNCTION + ''.join('\n    ' + line for line in functions))


def _model_text(functions):
    return _with_functions((PROTOCOLS / 'inducible_gene.bngl').read_text(), functions)


def _job(tmp_path, functions, column='A_tot', objective='objective = sos\n', conf_lines='',
         free=_K_DEG, dose=False, experiment='washout', name='job'):
    """A copy of the tutorial job (the washout, or with ``dose`` the dose-response) whose model
    has ``functions`` added and whose data column is named ``column``."""
    job = tmp_path / name
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    (job / 'inducible_gene.bngl').write_text(_model_text(functions))
    data = job / ('dose_response.exp' if dose else 'washout.exp')
    head, *body = data.read_text().splitlines()
    assert head.split()[2:] == ['A_tot']
    data.write_text('\n'.join([f'# {head.split()[1]}\t{column}', *body]) + '\n')
    lines = ('experiment: doseresponse, data: dose_response.exp\n' if dose else
             'condition: stim_off, perturbations: Stimulus_isOn = 0\n'
             f'experiment: {experiment}, condition: stim_off, data: washout.exp\n')
    (job / 'x.conf').write_text(_HEAD + objective + conf_lines + lines + free + _SIZE)
    return job / 'x.conf'


def _refused_or_lint_clean(conf, out, inline=False):
    """Export ``conf``; a refusal must write no file and a written problem must pass the lint.
    Returns the refusal's text, or None when the job was exported."""
    try:
        export_job(conf, out, inline_functions=inline)
    except (PybnfError, NotImplementedError) as error:
        assert _files(out) == []
        return str(error)
    assert _lint_errors(out / 'problem.yaml') == []
    return None


# ---------------------------------------------------------------------------
# The reader against libpetab-python's reader
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('label', [''] + BNG_LABELS, ids=repr)
def test_function_names_are_the_ones_libpetab_reads(label):
    # Oracle: libpetab-python's reader on the same text. Each declaration alone, beside a second
    # function, beside a second labelled function, and declared again on a line with no label.
    parse_bngl = _libpetab_reader()
    for declaration in DECLARATIONS:
        for others in ([], ['g() = twice() + 1'], ['l2: thrice() = A_tot * 3'], [declaration]):
            text = _model_text([label + declaration, *others])
            mine = bngl_reader.parse_model(text)
            assert mine.function_names == parse_bngl(text).function_names, (
                label, declaration, others)
            assert set(mine.function_bodies) == set(mine.function_names)
            # The label is never read as a function's name.
            assert not {'lab', 'L9', '_l', 'lab_2', 'l2', '1', '12', '0', '7'} \
                & mine.function_names


@pytest.mark.parametrize('label', [''] + BNG_LABELS, ids=repr)
@pytest.mark.parametrize('declaration', NEITHER)
def test_a_line_with_neither_parentheses_nor_equals_is_the_only_exception(label, declaration):
    # Oracle: libpetab-python's reader. The docs name one exception: with no label, the export
    # reads `twice` where libpetab-python reads nothing. With a label, both read nothing.
    parse_bngl = _libpetab_reader()
    text = _model_text([label + declaration])
    theirs = parse_bngl(text).function_names
    assert 'twice' not in theirs
    mine = bngl_reader.parse_model(text).function_names
    assert mine == (theirs | {'twice'} if label == '' else theirs)


@pytest.mark.parametrize('label', BNG_LABELS, ids=repr)
def test_bng_reads_the_function_under_each_label(label, tmp_path):
    # Oracle: BNG2.pl. The labels above are ones BioNetGen accepts, so the lines the export
    # reads no function on are lines of valid models.
    assert _bng_functions(_model_text([label + 'twice() = A_tot * 2']), tmp_path) == {
        'twice', 'prod_rate'}


def test_every_shipped_model_reads_as_libpetab_reads_it():
    # Oracle: libpetab-python's reader, all six kinds of entity, on every .bngl file shipped
    # under examples/ and tests/. No shipped model has a function line with a label.
    parse_bngl = _libpetab_reader()
    paths = sorted(p for folder in ('examples', 'tests')
                   for p in (REPOSITORY / folder).rglob('*.bngl'))
    assert len(paths) > 100
    refused = []
    for path in paths:
        text = path.read_text(encoding='utf-8', errors='replace')
        try:
            mine = bngl_reader.parse_model(text)
        except ParameterLineError:
            # Adapted after merging main at 058551cc: main's parameters-block reader (#1099)
            # refuses the lint clinic's model that misspells "end parameters" on purpose.
            refused.append(path.relative_to(REPOSITORY).as_posix())
            continue
        theirs = parse_bngl(text)
        for kind in ('parameters', 'observable_names', 'function_names', 'molecule_type_names',
                     'seed_species', 'compartment_names'):
            assert getattr(mine, kind) == getattr(theirs, kind), (path, kind)
        assert mine.labelled_function_names == frozenset(), path
    assert refused == ['examples/tutorial/13_petab_lint_clinic/malformed_bngl/decay.bngl']


_LABEL_WITHOUT_SPACE = (
    "Same on main and not changed by this pull request; the changelog now says only that a "
    "label followed by a space or a tab is not read as a function's name. As found at cf6a2475: "
    "FINDING F3 (trivial; main 50e61336 reads the same; BNG2.pl refuses these models): the "
    "changelog says the label is no longer read as a function's name, but on 'lab:twice() = "
    "A_tot * 2' and 'lab :twice() = A_tot * 2' (no white space after the colon) parse_model "
    "still reads a function named 'lab', where libpetab-python's reader finds no function.")


@pytest.mark.parametrize('line', [
    pytest.param('lab:twice() = A_tot * 2', marks=_finding(_LABEL_WITHOUT_SPACE)),
    pytest.param('lab :twice() = A_tot * 2', marks=_finding(_LABEL_WITHOUT_SPACE)),
    'lab: twice() = A_tot * 2'])
def test_a_label_is_not_read_as_a_function_name_whatever_follows_the_colon(line):
    # Oracle: libpetab-python's reader finds no function `lab` on any of these lines.
    parse_bngl = _libpetab_reader()
    text = _model_text([line])
    assert 'lab' not in parse_bngl(text).function_names
    assert 'lab' not in bngl_reader.parse_model(text).function_names


# ---------------------------------------------------------------------------
# No wrong refusal: a problem assembled by hand
# ---------------------------------------------------------------------------

# Function lines whose function (or label) is named like an id the export writes for the
# washout job: the experiment `washout`, the condition `cond_stim_off`, the observable
# `obs_A_tot`, the model `inducible_gene`.
NAMED_LIKE_AN_ID = [
    'lab: washout() = A_tot * 2', '1 washout() = A_tot * 2', 'lab : washout() = A_tot * 2',
    '_l: washout() = A_tot * 2', '1 lab: washout() = A_tot * 2', 'lab: \\\n  washout() = A_tot * 2',
    'lab: washout = A_tot * 2', 'lab: washout() A_tot * 2', 'lab: washout A_tot * 2',
    'washout: twice() = A_tot * 2', 'cond_stim_off: twice() = A_tot * 2',
    'lab: cond_stim_off() = A_tot * 2', '2 cond_stim_off() = A_tot * 2',
    'lab: obs_A_tot() = A_tot * 2', 'obs_A_tot: twice() = A_tot * 2',
    'lab: inducible_gene() = A_tot * 2', 'inducible_gene: twice() = A_tot * 2',
    'washout() = A_tot * 2', 'washout = A_tot * 2', 'washout() A_tot * 2',
    'cond_stim_off() = A_tot * 2', 'obs_A_tot() = A_tot * 2', 'inducible_gene() = A_tot * 2',
    'washout(x) = x * 2', 'twice() = A_tot * 2']


@pytest.mark.parametrize('line', NAMED_LIKE_AN_ID, ids=repr)
def test_a_job_is_refused_exactly_when_the_lint_refuses_the_problem_typed_by_hand(
        line, tmp_path):
    # Oracle: libpetab-python's lint on the tables written for the tutorial job as shipped, with
    # `line` typed into the written model file by hand. The data column is the observable
    # A_tot, so nothing in the tables depends on the line.
    _libpetab_reader()
    shipped = tmp_path / 'shipped'
    export_job(_job(tmp_path, [], name='as_shipped'), shipped)
    assert _lint_errors(shipped / 'problem.yaml') == []
    by_hand = tmp_path / 'by_hand'
    shutil.copytree(shipped, by_hand)
    model = by_hand / 'inducible_gene.bngl'
    model.write_text(_with_functions(model.read_text(), [line]))
    errors = _lint_errors(by_hand / 'problem.yaml')

    out = tmp_path / 'out'
    try:
        export_job(_job(tmp_path, [line]), out)
    except PybnfError as error:
        assert errors, f'refused a job whose problem the lint accepts: {error}'
        assert any('must be unique' in e for e in errors), errors
        assert _files(out) == []
    else:
        assert errors == [], 'exported a job whose problem, typed by hand, the lint refuses'
        assert _lint_errors(out / 'problem.yaml') == []
        # A line a PEtab reader finds no id on changes no table.
        for table in ('observables.tsv', 'measurements.tsv', 'conditions.tsv',
                      'experiments.tsv', 'parameters.tsv'):
            assert (out / table).read_text() == (shipped / table).read_text(), table
        assert line.split('\n')[0] in (out / 'inducible_gene.bngl').read_text()


@pytest.mark.parametrize('label', ['lab: ', '1 ', 'lab : ', '1 lab: '], ids=repr)
@pytest.mark.parametrize('use', ['a measurement model', 'an experiment', 'a noise parameter'])
def test_a_name_of_the_job_may_equal_a_function_on_a_labelled_line(label, use, tmp_path):
    # A PEtab reader finds no function `twice` on the labelled line, so an observable, an
    # experiment or a noise parameter named `twice` clashes with nothing. Oracle: the lint on
    # the written problem; a refusal here is a wrong refusal.
    _libpetab_reader()
    options = {
        'a measurement model': dict(column='twice',
                                    conf_lines='observable: twice, formula: A_tot * 3\n'),
        'an experiment': dict(experiment='twice'),
        'a noise parameter': dict(objective='noise_model = gaussian, sigma = fit twice\n',
                                  free=_K_DEG + 'loguniform_var = twice 0.1 200\n'),
    }[use]
    conf = _job(tmp_path, [label + 'twice() = A_tot * 2'], **options)
    out = tmp_path / 'out'
    export_job(conf, out)
    assert _lint_errors(out / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# The refusal of a data column, its message and its advice
# ---------------------------------------------------------------------------

# (the labelled line, the same line with the label removed by hand)
ADVICE = [
    ('lab: twice() = A_tot * 2', 'twice() = A_tot * 2'),
    ('1 twice() = A_tot * 2', 'twice() = A_tot * 2'),
    ('1 lab : twice() = A_tot * 2', 'twice() = A_tot * 2'),
    ('lab: twice = A_tot * 2', 'twice = A_tot * 2'),
    ('lab: twice() A_tot * 2', 'twice() A_tot * 2'),
    ('lab: \\\n  twice() = A_tot * 2', 'twice() = A_tot * 2'),
]
_ADVICE_LEADS_TO_A_LINT_ERROR = (
    "FINDING F1 (low; main 50e61336 writes the same problem for the line without a label): "
    "for 'lab: twice A_tot * 2' (a function line with neither '()' nor '=', which BNG2.pl "
    "accepts) the refusal says to remove the label, but the export of 'twice A_tot * 2' with "
    "the data column 'twice' writes observableFormula 'twice', which libpetab-python's lint "
    "refuses: \"Missing parameter(s) in the model or the parameters table: {'twice'}\".")


@pytest.mark.parametrize('inline', [False, True], ids=['bare', 'inlined'])
@pytest.mark.parametrize('dose', [False, True], ids=['time course', 'dose-response'])
@pytest.mark.parametrize('labelled, unlabelled', ADVICE + [pytest.param(
    'lab: twice A_tot * 2', 'twice A_tot * 2', marks=_finding(_ADVICE_LEADS_TO_A_LINT_ERROR))],
    ids=repr)
def test_the_refusal_names_the_column_and_its_advice_gives_a_problem_the_lint_accepts(
        labelled, unlabelled, dose, inline, tmp_path):
    # Oracles: the conf and model read by hand for what the message names; libpetab-python's
    # lint for whether following the advice (the label removed by hand) gives a valid problem.
    _libpetab_reader()
    conf = _job(tmp_path, [labelled], column='twice', dose=dose)
    out = tmp_path / 'out'
    with pytest.raises(PybnfError) as refusal:
        export_job(conf, out, inline_functions=inline)
    message = str(refusal.value)
    assert _files(out) == []
    assert "column 'twice'" in message and "'inducible_gene.bngl'" in message
    assert 'Remove the label' in message
    # The message must not send the user to an option that is refused too.
    assert 'inline_functions' not in message

    followed = _job(tmp_path, [unlabelled], column='twice', dose=dose, name='advice_followed')
    export_job(followed, tmp_path / 'followed')
    assert [r['observableFormula'] for r in _rows(tmp_path / 'followed' / 'observables.tsv')] \
        == ['twice']
    assert _lint_errors(tmp_path / 'followed' / 'problem.yaml') == []


def test_a_column_named_like_the_label_is_refused(tmp_path):
    # Main read `lab: twice() = ...` as a function named `lab` and exported the column `lab`
    # as the observableFormula `lab`. Oracle: libpetab-python's reader finds no `lab`.
    parse_bngl = _libpetab_reader()
    line = 'lab: twice() = A_tot * 2'
    assert 'lab' not in parse_bngl(_model_text([line])).function_names
    for inline in (False, True):
        out = tmp_path / f'out{inline}'
        with pytest.raises(PybnfError, match="column 'lab'"):
            export_job(_job(tmp_path, [line], column='lab', name=f'job{inline}'), out,
                       inline_functions=inline)
        assert _files(out) == []


# ---------------------------------------------------------------------------
# Formulas the exporter itself writes
# ---------------------------------------------------------------------------

_NEITHER_FORM_IS_WRITTEN = (
    "Same on main and not changed by this pull request; the docs and the ADR-0028 addendum now "
    "state it. As found at cf6a2475: "
    "FINDING F1 (low; main 50e61336 writes the same problems): the ADR addendum and the pull "
    "request say a problem the export writes never names a function a PEtab reader cannot "
    "find, and the docs give the line with neither '()' nor '=' only as a case of a refusal "
    "libpetab-python would not make. But for 'twice A_tot * 2' (BNG2.pl reads the function "
    "'twice') the data column 'twice' is written as observableFormula 'twice', and with "
    "inline_functions=True the column 'g' of 'g() = twice() + 1' or 'g() = twice + 1' is "
    "written as 'twice + 1.0'; libpetab-python's lint refuses each: \"Missing parameter(s) in "
    "the model or the parameters table: {'twice'}\".")
WRITTEN = {
    # name: (function lines, data column, inline_functions)
    'labelled, called by g': (['lab: twice() = A_tot * 2', 'g() = twice() + 1'], 'g', False),
    'labelled, called by g, inlined': (
        ['lab: twice() = A_tot * 2', 'g() = twice() + 1'], 'g', True),
    'labelled, named by g': (['lab: twice() = A_tot * 2', 'g() = twice + 1'], 'g', False),
    'labelled, named by g, inlined': (['lab: twice() = A_tot * 2', 'g() = twice + 1'], 'g', True),
    'indexed, named by g, inlined': (['3 twice() = A_tot * 2', 'g() = twice + 1'], 'g', True),
    'indexed, named by g through h, inlined': (
        ['3 twice() = A_tot * 2', 'h() = twice + 1', 'g() = h() * 2'], 'g', True),
    'labelled with arguments': (['lab: twice(x) = x * 2'], 'twice', False),
    'labelled with arguments, inlined': (['lab: twice(x) = x * 2'], 'twice', True),
    'no label, parentheses, no equals': (['twice() A_tot * 2'], 'twice', False),
    'no label, parentheses, no equals, inlined': (['twice() A_tot * 2'], 'twice', True),
    'neither, the column': (['twice A_tot * 2'], 'twice', False),
    'neither, the column, inlined': (['twice A_tot * 2'], 'twice', True),
    'neither, called by g': (['twice A_tot * 2', 'g() = twice() + 1'], 'g', False),
    'neither, called by g, inlined': (['twice A_tot * 2', 'g() = twice() + 1'], 'g', True),
    'neither, named by g, inlined': (['twice A_tot * 2', 'g() = twice + 1'], 'g', True),
}
_FAILING = {'neither, the column', 'neither, called by g, inlined', 'neither, named by g, inlined'}


@pytest.mark.parametrize('name', [
    pytest.param(n, marks=_finding(_NEITHER_FORM_IS_WRITTEN)) if n in _FAILING else n
    for n in sorted(WRITTEN)])
def test_a_formula_the_exporter_writes_names_only_what_a_petab_reader_finds(name, tmp_path):
    # Oracle: libpetab-python's default lint on the written problem; a refusal writes no file.
    _libpetab_reader()
    functions, column, inline = WRITTEN[name]
    _refused_or_lint_clean(_job(tmp_path, functions, column=column), tmp_path / 'out', inline)


@pytest.mark.parametrize('functions', [
    ['twice A_tot * 2'], ['twice A_tot * 2', 'g() = twice() + 1'],
    ['twice A_tot * 2', 'g() = twice + 1'], ['lab: twice A_tot * 2'],
    ['3 twice() = A_tot * 2', 'h() = twice + 1', 'g() = h() * 2']], ids=repr)
def test_bng_accepts_the_models_of_the_findings(functions, tmp_path):
    # Oracle: BNG2.pl reads every function of these models, so the findings are about models
    # BioNetGen accepts.
    declared = {'twice', 'prod_rate'} | {f.split('(')[0] for f in functions if f[0] in 'gh'}
    assert _bng_functions(_model_text(functions), tmp_path) == declared


# ---------------------------------------------------------------------------
# The importer reads the same model
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('line', ['lab: twice() = A_tot * 2', '1 washout() = A_tot * 2'])
def test_a_problem_whose_model_has_a_labelled_function_line_imports_with_the_line_kept(
        line, tmp_path):
    # Oracle: the model text, read by hand: the importer must not drop or rewrite a line the
    # PEtab layer reads no function on (BioNetGen still reads it when the job is fitted).
    _libpetab_reader()
    from pybnf.petab import import_job
    out = tmp_path / 'out'
    export_job(_job(tmp_path, [line]), out)
    assert _lint_errors(out / 'problem.yaml') == []
    back = tmp_path / 'back'
    import_job(str(out / 'problem.yaml'), str(back), job_type='de')
    kept = [text for text in (back / 'inducible_gene.bngl').read_text().splitlines()
            if text.strip() == line]
    assert len(kept) == 1
