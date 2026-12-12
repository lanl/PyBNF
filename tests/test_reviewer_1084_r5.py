"""Fifth-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, a4855d53).

Written by a reviewer who did not write the change. They cover the sixth commit: the export
refuses a data column that names a BNGL function declared on a line with a line label or an
index, unless functions are inlined. No expected value comes from PyBNF's own output. The oracles:

1. **libpetab-python 0.11.0's BNGL reader** (``petab._models.bngl_model.parse_bngl``) for
   whether a PEtab reader finds a function on a line, with the label and with the label taken
   off: ``labelled_function_names`` must hold the function exactly when the label is what hides
   it, and a function column must be refused exactly when that reader finds no such function.
   These tests skip on a libpetab-python without the reader.
2. **libpetab-python's default lint** (``Problem.validate``) on the problem the export wrote:
   every job is either refused or gives a problem the lint has no error for.
3. **BNG2.pl** (``writeXML``, no network generation) for which models BioNetGen accepts and the
   functions it reads from them, so that a finding is about a model that is valid. These tests
   skip without ``BNGPATH``.
4. **A hand calculation** of an inlined function body (``A_tot * 2`` at ``A_tot = 3.5`` is 7),
   compared with the written ``observableFormula`` evaluated by sympy.
5. **The output folder, listed by hand**, for whether a refused export wrote a file.

As written, a test that failed at a4855d53 was ``xfail(strict=False)`` with the finding in its
reason.

Adapted by the author after the seventh commit, which reads no function on a function line with
a line label or an index, as libpetab-python 0.11.0's BNGL reader does, keeping the name BNG2.pl
reads there only for the refusal's message:

- ``test_labelled_function_names_holds_a_function_exactly_when_the_label_hides_it``: its last
  assertion, that ``labelled_function_names`` is a subset of ``function_names``, held for the
  sixth commit's design only. It is replaced by the same oracle the test already uses:
  ``function_names`` holds ``twice`` exactly when libpetab-python's reader finds it on the
  labelled line.
- ``test_inlining_a_labelled_function_writes_its_body_and_passes_lint``: inlining no longer
  exports such a column; it is refused. Strict ``xfail`` (``raises=PybnfError``).
- Finding F1 (``_CHAIN``): those jobs are now refused, so the cases lose their ``xfail``.
- Finding F3 (``_NO_WAY_OUT``): the refusal no longer recommends ``inline_functions=True``, so
  the test, which expects that advice, is a strict ``xfail`` (``raises=AssertionError``).
- Finding F2 (``_OTHER_FORMULAS``), the same on main, is not changed by the seventh commit and
  is listed as not changed in the pull request; its cases stay ``xfail``, now strict.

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

EXAMPLES = Path(pybnf.__file__).resolve().parents[1] / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
JOINT = EXAMPLES / 'tutorial' / '16_joint_fit'

_FUNCTION = '    prod_rate()  k_prod * Stimulus_isOn'
_HEAD = '''output_dir = output/x
edition = 2
model: inducible_gene.bngl
bngl_backend = bngsim
job_type = de
'''
_SIZE = 'population_size = 12\nmax_iterations = 30\n'
_K_DEG = 'uniform_var = k_deg  0.1  10.0\n'
_NOISE_PARAMETERS = 'loguniform_var = sd_abs 0.1 200\nloguniform_var = sd_rel 0.005 2\n'

# The label forms BNG2.pl 2.9.3 accepts on a function line (review 4 found them by running it).
BNG_LABELS = ['', '1 ', '12\t', 'lab: ', 'L9: ', 'k_deg: ', 'A_tot: ', 'twice: ', 'lab : ',
              'lab  :  ', '_l: ', '_l : ', '1 lab: ', '1 lab : ', '7  lab_2 :  ', 'lab\t:\t',
              'lab \\\n : ', 'lab: \\\n  ']
# Function lines that declare ``twice`` and that libpetab-python reads when they carry no label.
DECLARATIONS = ['twice() = A_tot * 2', 'twice = A_tot * 2', 'twice() A_tot * 2',
                'twice()=A_tot*2  # doubled: see the notes', 'twice ( ) = A_tot * 2']


def _finding(reason, raises=AssertionError):
    return pytest.mark.xfail(strict=True, raises=raises, reason=reason)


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


def _model_text(functions):
    """The tutorial model with ``functions`` (lines) added to its functions block."""
    text = (PROTOCOLS / 'inducible_gene.bngl').read_text()
    assert text.count(_FUNCTION) == 1
    return text.replace(_FUNCTION, _FUNCTION + ''.join('\n    ' + line for line in functions))


def _job(tmp_path, functions, column='A_tot', objective='objective = sos\n', conf_lines='',
         free=_K_DEG, dose=False, sd=False):
    """A copy of the tutorial job (the washout, or with ``dose`` the dose-response) whose model
    has ``functions`` added and whose data column is named ``column``."""
    job = tmp_path / 'job'
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    (job / 'inducible_gene.bngl').write_text(_model_text(functions))
    data = job / ('dose_response.exp' if dose else 'washout.exp')
    head, *body = data.read_text().splitlines()
    assert head.split()[2:] == ['A_tot']
    head = f'# {head.split()[1]}\t{column}'
    if sd:
        head, body = head + f'\t{column}_SD', [line + '\t0.1' for line in body]
    data.write_text('\n'.join([head, *body]) + '\n')
    experiment = ('experiment: doseresponse, data: dose_response.exp\n' if dose else
                  'condition: stim_off, perturbations: Stimulus_isOn = 0\n'
                  'experiment: washout, condition: stim_off, data: washout.exp\n')
    (job / 'x.conf').write_text(_HEAD + objective + conf_lines + experiment + free + _SIZE)
    return job / 'x.conf'


def _files(folder):
    return sorted(p.name for p in folder.iterdir()) if folder.exists() else []


# ---------------------------------------------------------------------------
# labelled_function_names against libpetab-python's reader
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('label', BNG_LABELS, ids=repr)
def test_labelled_function_names_holds_a_function_exactly_when_the_label_hides_it(label):
    # Oracle: libpetab-python's reader on the line with the label and with the label taken
    # off. The label hides the function when the reader finds it only on the bare line.
    parse_bngl = _libpetab_reader()
    for declaration in DECLARATIONS:
        labelled_text = _model_text([label + declaration])
        with_label = parse_bngl(labelled_text).function_names
        without_label = parse_bngl(_model_text([declaration])).function_names
        assert 'twice' in without_label, declaration
        hidden_by_the_label = 'twice' not in with_label
        mine = bngl_reader.parse_model(labelled_text)
        assert ('twice' in mine.labelled_function_names) == hidden_by_the_label, (
            label, declaration)
        # The function declared on another line, with no label, is never recorded.
        assert 'prod_rate' not in mine.labelled_function_names
        # Adapted (seventh commit): function_names holds twice exactly when libpetab-python's
        # reader finds it on the labelled line.
        assert ('twice' in mine.function_names) == ('twice' in with_label), (label, declaration)


def test_no_shipped_model_declares_a_function_libpetab_cannot_find():
    # A shipped job whose data column is such a function would be refused from this commit on.
    # Oracle: libpetab-python's reader, on every .bngl file under examples/.
    parse_bngl = _libpetab_reader()
    refused = []
    for path in sorted(EXAMPLES.rglob('*.bngl')):
        try:
            text = path.read_text()
        except UnicodeDecodeError:
            continue
        try:
            mine = bngl_reader.parse_model(text)
        except ParameterLineError:
            # Adapted after merging main at 058551cc: main's parameters-block reader (#1099)
            # refuses the lint clinic's model that misspells "end parameters" on purpose.
            refused.append(path.relative_to(EXAMPLES).as_posix())
            continue
        assert mine.labelled_function_names == frozenset(), path
        assert mine.function_names <= parse_bngl(text).function_names, path
    assert refused == ['tutorial/13_petab_lint_clinic/malformed_bngl/decay.bngl']


# ---------------------------------------------------------------------------
# The refusal: right jobs, right model, nothing written
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('dose', [False, True], ids=['time course', 'dose-response'])
@pytest.mark.parametrize('label', BNG_LABELS, ids=repr)
def test_a_function_column_is_refused_exactly_when_libpetab_finds_no_such_function(
        label, dose, tmp_path):
    # Oracle: libpetab-python's reader says whether a PEtab reader can find the function the
    # column names. A refusal where it can is a wrong refusal; an export where it cannot is a
    # problem its lint refuses. A refused export writes no file.
    parse_bngl = _libpetab_reader()
    declaration = label + 'twice() = A_tot * 2'
    readable = 'twice' in parse_bngl(_model_text([declaration])).function_names
    conf = _job(tmp_path, [declaration], column='twice', dose=dose)
    out = tmp_path / 'out'
    try:
        export_job(conf, out)
    except PybnfError as error:
        assert not readable, f'refused a column libpetab-python can find: {error}'
        assert "'twice'" in str(error) and 'inducible_gene.bngl' in str(error)
        assert _files(out) == []
    else:
        assert readable, 'exported an observable naming a function libpetab-python cannot find'
        assert [r['observableFormula'] for r in _rows(out / 'observables.tsv')] == ['twice']
        assert _lint_errors(out / 'problem.yaml') == []


@pytest.mark.parametrize('labelled_model', ['central_bolus.bngl', 'peripheral_bolus.bngl'])
@pytest.mark.parametrize('measured_by', ['both', 'labelled', 'plain'])
def test_a_two_model_job_is_refused_for_the_model_whose_line_is_labelled(
        labelled_model, measured_by, tmp_path):
    # Oracle: libpetab-python's reader on each model file says which model a PEtab reader finds
    # no function 'twice' in; the job must be refused, naming that file, exactly when an
    # experiment of that model measures the column, and must pass the lint otherwise.
    parse_bngl = _libpetab_reader()
    job = tmp_path / 'job'
    shutil.copytree(JOINT, job, ignore=shutil.ignore_patterns('output*'))
    data_of = {'central_bolus.bngl': 'central_dose.exp', 'peripheral_bolus.bngl': 'peripheral_dose.exp'}
    unreadable = []
    for model, data in data_of.items():
        label = 'lab: ' if model == labelled_model else ''
        text = (job / model).read_text()
        assert text.count('  end observables') == 1
        text = text.replace('  end observables', '  end observables\n  begin functions\n    '
                            f'{label}twice() = Obs_Central * 2\n  end functions')
        (job / model).write_text(text)
        measures = measured_by == 'both' or (measured_by == 'labelled') == bool(label)
        if measures:
            head, rest = (job / data).read_text().split('\n', 1)
            assert head.split() == ['#', 'time', 'Obs_Central']
            (job / data).write_text(f'# time\ttwice\n{rest}')
            if 'twice' not in parse_bngl(text).function_names:
                unreadable.append(model)
    out = tmp_path / 'out'
    try:
        export_job(job / 'joint_fit.conf', out)
    except PybnfError as error:
        assert unreadable == [labelled_model], f'wrong refusal: {error}'
        assert labelled_model in str(error)
        assert _files(out) == []
    else:
        assert unreadable == []
        assert _lint_errors(out / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# Inlining: the way out the refusal names
# ---------------------------------------------------------------------------

_INLINING_REFUSED = (
    "Changed by the author (#1084, seventh commit): a function line with a line label or an "
    "index declares no function to the PEtab layer, as libpetab-python 0.11.0's BNGL reader "
    "reads it, so a data column naming the function is refused with or without "
    "inline_functions=True; the refusal says to remove the label.")


@pytest.mark.xfail(strict=True, raises=PybnfError, reason=_INLINING_REFUSED)
@pytest.mark.parametrize('sd', [False, True], ids=['sos', '_SD column'])
@pytest.mark.parametrize('dose', [False, True], ids=['time course', 'dose-response'])
@pytest.mark.parametrize('label', ['lab: ', '1 ', 'lab : ', '1 lab: ', 'lab: \\\n  '], ids=repr)
def test_inlining_a_labelled_function_writes_its_body_and_passes_lint(label, dose, sd, tmp_path):
    # Oracles: a hand calculation of the body (A_tot * 2 at A_tot = 3.5 is 7) against the
    # written observableFormula, and libpetab-python's lint on the written problem.
    sympy = pytest.importorskip('sympy')
    objective = 'noise_model = normal, sigma = read_exp_file _SD\n' if sd else 'objective = sos\n'
    conf = _job(tmp_path, [label + 'twice() = A_tot * 2'], column='twice', dose=dose, sd=sd,
                objective=objective)
    out = export_job(conf, tmp_path / 'out', inline_functions=True)
    (row,) = _rows(Path(out) / 'observables.tsv')
    formula = sympy.sympify(row['observableFormula'])
    assert {str(s) for s in formula.free_symbols} == {'A_tot'}
    assert float(formula.subs({'A_tot': 3.5})) == 7.0
    assert _lint_errors(Path(out) / 'problem.yaml') == []


_CHAIN = (
    "FINDING F1 (low; main 50e61336 refuses these jobs): inline_functions=True does not always "
    "give a problem libpetab-python's lint accepts. The inlined body of a function that calls a "
    "function on a labelled line is written with the callee's bare name ('twice + 1.0', "
    "'thrice * 2.0'), a symbol libpetab-python's reader does not find; the lint reports "
    "\"Missing parameter(s) in the model or the parameters table\". For a labelled function "
    "that calls another labelled function, the sixth commit's refusal tells the user to export "
    "with inline_functions=True, which leads here. BNG2.pl accepts both models.")
CHAINS = {
    'an unlabelled function calls a labelled one': (
        ['lab: twice() = A_tot * 2', 'g() = twice() + 1'], 'g', {'twice', 'g'}),
    'a labelled function calls a labelled one': (
        ['lab: twice() = thrice() * 2', 'l2: thrice() = A_tot * 3'], 'twice', {'twice', 'thrice'}),
    'a labelled function calls an unlabelled one': (
        ['lab: twice() = thrice() * 2', 'thrice() = A_tot * 3'], 'twice', {'twice', 'thrice'}),
}


@pytest.mark.parametrize('name', sorted(CHAINS))
def test_bng_accepts_the_models_whose_functions_call_each_other(name, tmp_path):
    functions, _column, declared = CHAINS[name]
    assert _bng_functions(_model_text(functions), tmp_path) == declared | {'prod_rate'}


@pytest.mark.parametrize('name, inline', [
    ('an unlabelled function calls a labelled one', False),
    ('an unlabelled function calls a labelled one', True),
    ('a labelled function calls a labelled one', False),
    ('a labelled function calls a labelled one', True),
    ('a labelled function calls an unlabelled one', False),
    ('a labelled function calls an unlabelled one', True)])
def test_a_column_whose_function_calls_another_is_refused_or_passes_lint(name, inline, tmp_path):
    # Oracle: libpetab-python's default lint on the written problem.
    functions, column, _declared = CHAINS[name]
    conf = _job(tmp_path, functions, column=column)
    try:
        out = export_job(conf, tmp_path / 'out', inline_functions=inline)
    except PybnfError:
        assert _files(tmp_path / 'out') == []
        return
    assert _lint_errors(Path(out) / 'problem.yaml') == []


_NO_WAY_OUT = (
    "FINDING F3 (low; texts): the refusal says 'export with inline_functions=True to write the "
    "function's body instead', but a function declared without '=' ('lab: twice() A_tot * 2', "
    "the form of the tutorial model's own prod_rate line, which BNG2.pl accepts) cannot be "
    "inlined: that export raises NotImplementedError, whose message says to 'Export without "
    "inline_functions'. Each message sends the user to the other; only removing the label works.")


@pytest.mark.xfail(strict=True, raises=AssertionError, reason=(
    'Moot after the seventh commit (#1084): the refusal no longer recommends '
    'inline_functions=True; it says to remove the label. As written: ' + _NO_WAY_OUT))
def test_the_inlining_the_refusal_recommends_is_possible_for_a_function_without_an_equals_sign(
        tmp_path):
    functions = ['lab: twice() A_tot * 2']
    conf = _job(tmp_path, functions, column='twice')
    with pytest.raises(PybnfError, match='inline_functions=True'):
        export_job(conf, tmp_path / 'bare')
    out = export_job(conf, tmp_path / 'inlined', inline_functions=True)
    assert _lint_errors(Path(out) / 'problem.yaml') == []


def test_bng_reads_the_function_declared_without_an_equals_sign_on_a_labelled_line(tmp_path):
    assert _bng_functions(_model_text(['lab: twice() A_tot * 2']), tmp_path) == {
        'twice', 'prod_rate'}


# ---------------------------------------------------------------------------
# The other formulas that can name a function on a labelled line
# ---------------------------------------------------------------------------

_OTHER_FORMULAS = (
    "FINDING F2 (low; main 50e61336 writes the same problem): the sixth commit refuses a data "
    "column that names a function on a labelled line, but a measurement model's formula and a "
    "prediction_formula sigma that name it are still written verbatim ('twice * 3', "
    "'sd_abs + sd_rel*twice'), and libpetab-python's lint reports \"Missing parameter(s) in the "
    "model or the parameters table: {'twice'}\". With the label taken off, the same jobs pass.")
_SIGMA = 'sigma = prediction_formula sd_abs + sd_rel*twice\n'
OTHER_FORMULAS = {
    "a measurement model's formula": dict(
        column='m', conf_lines='observable: m, formula: twice * 3\n'),
    'a whole-fit prediction_formula sigma': dict(
        objective='noise_model = gaussian, ' + _SIGMA, free=_K_DEG + _NOISE_PARAMETERS),
    'a per-observable prediction_formula sigma': dict(
        conf_lines='noise_model A_tot = gaussian, ' + _SIGMA, free=_K_DEG + _NOISE_PARAMETERS),
}


@pytest.mark.parametrize('label', [
    pytest.param('', id='no label'),
    pytest.param('lab: ', id='lab: ', marks=_finding(_OTHER_FORMULAS)),
    pytest.param('1 ', id='index', marks=_finding(_OTHER_FORMULAS))])
@pytest.mark.parametrize('name', sorted(OTHER_FORMULAS))
def test_a_formula_naming_a_function_is_refused_or_passes_lint(name, label, tmp_path):
    # Oracle: libpetab-python's default lint on the written problem.
    conf = _job(tmp_path, [label + 'twice() = A_tot * 2'], **OTHER_FORMULAS[name])
    try:
        out = export_job(conf, tmp_path / 'out')
    except PybnfError:
        assert _files(tmp_path / 'out') == []
        return
    assert _lint_errors(Path(out) / 'problem.yaml') == []
