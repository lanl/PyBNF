"""Reviewer tests for the merge of main (058551cc, #1099 for #1095) into the #1084 branch
(merge commit 01abf0dc), from a ninth independent review by a reviewer who did not write it.

The merge takes main's shared parameters-block reader (``pybnf._bngl_parameters``, BNG2.pl's
rule) for parameter lines and keeps the branch's rule for function lines (a line with a label or
an index declares no function, as libpetab-python 0.11.0's BNGL reader finds none). The tests
check that each side survived the merge and how the two meet in the uniqueness check. Each test
names its oracle:

- ``test_the_export_reads_the_parameters_the_fit_binds``: the fit's own model loader
  (``pybnf.pset.BNGLModel.model_param_names``), on every label form, and its refusal (line
  number included) on the lines main's reader refuses.
- ``test_a_label_on_a_parameter_line_changes_nothing_bng_reads``: BNG2.pl (``writeXML``): the
  labelled model and the model with the label removed by hand give the same parameters and
  values, and the export's reader finds exactly those names.
- ``test_a_refusal_on_a_labelled_parameter_line_is_libpetabs_without_the_label``:
  libpetab-python 0.11.0's ``CheckGloballyUniqueIds`` on the unchecked export of the same job
  with the label removed by hand (the model BNG2.pl reads the same way, by the test above).
- ``test_a_function_line_is_read_the_same_whatever_labels_the_parameter_lines``:
  libpetab-python 0.11.0's BNGL reader on the text with the parameter line's label removed by
  hand, and a table written by hand of the functions BNG2.pl's label rule finds on the line.
- ``test_a_refusal_with_both_lines_labelled_is_libpetabs_without_the_parameter_label``:
  ``CheckGloballyUniqueIds`` on the unchecked export of the job with only the parameter line's
  label removed (the function line keeps its label). These are the jobs whose marks in
  ``test_reviewer_1084_r4.py`` became strict ``xfail`` at the merge.
- ``test_a_malformed_parameters_block_is_refused_before_the_check_and_writes_nothing``: the
  line number counted from the file by hand, the fit loader's message for the same text, and
  the same export with the uniqueness check switched off (the check adds no other failure).
- ``test_the_cleaned_model_the_check_reads_has_the_models_parameters``: the reader on the
  model as written, against the reader on the cleaned text the check reads.
- ``test_the_export_refuses_exactly_when_libpetab_reports_a_clash``: libpetab-python 0.11.0's
  ``CheckGloballyUniqueIds`` on the unchecked export of the job as written. Finding F1 of this
  review: as written, its cases with a label only BNG2.pl's rule drops fail at 01abf0dc and were
  ``xfail(strict=False)``.

Adapted by the author after review 9, with the code unchanged: finding F1 is stated in
docs/petab.rst, the ADR-0028 addendum and the pull request text, and left to main's parameter
reader (#1099), so its cases are strict ``xfail`` and the reason says so first.

Adapted again by the author after merging main at 1f365bd7, whose #1097 has the export
re-raise a BNGL reader's error as a ``PybnfError`` that names the model file:
``test_a_malformed_parameters_block_is_refused_before_the_check_and_writes_nothing`` expects
that error, and the ``ParameterLineError`` it was raised from.
"""

import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from importlib import import_module
from pathlib import Path

import pytest

from pybnf._bngl_parameters import ParameterLineError
from pybnf.petab import export as export_module
from pybnf.petab.export import clean_model_for_petab, export_job
from pybnf.printing import PybnfError
from pybnf.pset import BNGLModel, ModelError

bngl_reader = import_module('pybnf.petab._bngl')

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
_REAL_CHECK = export_module._refuse_ids_that_are_not_unique

_MODEL = """begin model
begin parameters
  k_prod 3.0
{parameter_line}
  Stimulus_isOn 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 5
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
{function_line}
end functions
begin reaction rules
  birth: 0 -> A()    k_prod
  death: A() -> 0    k_deg
end reaction rules
end model
"""


def _model(parameter_line='  k_deg 2.0', function_line='  twice() = A_tot * 2'):
    return _MODEL.format(parameter_line=parameter_line, function_line=function_line)


# Labels libpetab-python 0.11.0's reader drops too, and labels only BNG2.pl's rule drops.
NARROW = ['', '1 ', 'lab: ', 'k_prod: ']
WIDE = ['lab : ', '_l: ', '1 lab: ', '1 lab : ', 'lab\t:\t', '7  lab_2 :  ']
# Lines main's reader refuses (BNG2.pl refuses them, or reads them unlike how they look).
REFUSED = ['k_deg', 'k_deg2', 'k_deg-2', 'k_deg == 2', '9L: k_deg 2.0', 'lab: lab2: k_deg 2.0',
           'k_deg =', 'begin 1']


# ---------------------------------------------------------------------------
# The parameters: main's reader, kept by the merge
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('label', NARROW + WIDE, ids=repr)
def test_the_export_reads_the_parameters_the_fit_binds(label):
    # Oracle: the fit's model loader. The ids the uniqueness check compares are the ones a free
    # parameter can bind to, in the same order.
    text = _model(parameter_line='  ' + label + 'k_deg 2.0')
    fit = BNGLModel('m.bngl', suppress_free_param_error=True, text=text)
    mine = bngl_reader.parse_model(text)
    assert tuple(mine.parameters) == fit.model_param_names == (
        'k_prod', 'k_deg', 'Stimulus_isOn')
    assert mine.parameters['k_deg'] == '2.0'
    assert mine.entity_kinds()['k_deg'] == 'parameter'
    assert 'lab' not in mine.entity_kinds() and '_l' not in mine.entity_kinds()


@pytest.mark.parametrize('line', REFUSED)
def test_the_export_refuses_the_parameter_lines_the_fit_refuses(line):
    # Oracle: the fit's model loader, which names the same line of the file.
    text = _model(parameter_line='  ' + line)
    number = text.splitlines().index('  ' + line) + 1
    with pytest.raises(ModelError) as fit:
        BNGLModel('m.bngl', suppress_free_param_error=True, text=text)
    with pytest.raises(ParameterLineError) as mine:
        bngl_reader.parse_model(text)
    assert mine.value.line_number == number
    assert f'Line {number} of the model, {line},' in str(mine.value)
    assert mine.value.message in str(fit.value)


def _bng_parameters(text, work):
    """``{name: value}`` of the constant parameters BNG2.pl writes for ``text``."""
    bngpath = os.environ.get('BNGPATH')
    if not bngpath or not (Path(bngpath) / 'BNG2.pl').exists():
        pytest.skip('needs BNG2.pl (BNGPATH)')
    work.mkdir(parents=True, exist_ok=True)
    (work / 'm.bngl').write_text(text + '\nwriteXML()\n')
    done = subprocess.run(['perl', str(Path(bngpath) / 'BNG2.pl'), 'm.bngl'], cwd=work,
                          capture_output=True, text=True)
    assert done.returncode == 0 and (work / 'm.xml').exists(), done.stdout[-400:]
    root = ET.parse(work / 'm.xml').getroot()
    ns = root.tag.split('}')[0] + '}'
    return {p.get('id'): float(p.get('value')) for p in root.iter(ns + 'Parameter')
            if p.get('type') == 'Constant'}


@pytest.mark.parametrize('label', NARROW[1:] + WIDE, ids=repr)
def test_a_label_on_a_parameter_line_changes_nothing_bng_reads(label, tmp_path):
    # Oracle: BNG2.pl. It is what makes "the same job with the label removed by hand" a fair
    # stand-in for the labelled job in the refusal tests below.
    labelled = _model(parameter_line='  ' + label + 'k_deg 2.0')
    plain = _model()
    bng = _bng_parameters(labelled, tmp_path / 'labelled')
    assert bng == _bng_parameters(plain, tmp_path / 'plain') == {
        'k_prod': 3.0, 'k_deg': 2.0, 'Stimulus_isOn': 1.0}
    assert set(bngl_reader.parse_model(labelled).parameters) == set(bng)
    assert bngl_reader.parse_model(labelled).parameters == bngl_reader.parse_model(plain).parameters


# ---------------------------------------------------------------------------
# The function lines: the branch's rule, kept by the merge
# ---------------------------------------------------------------------------

def _libpetab_reader():
    return pytest.importorskip(
        'petab._models.bngl_model',
        reason="needs libpetab-python's BNGL reader (0.11.0)").parse_bngl


# function line -> (functions the PEtab layer reads, functions on a labelled line), by hand:
# BNG2.pl's label rule is an optional index, then an optional label that may begin with '_'
# and may have white space before its colon.
FUNCTION_LINES = {
    'twice() = A_tot * 2': ({'twice'}, set()),
    'twice = A_tot * 2': ({'twice'}, set()),
    'lab: twice() = A_tot * 2': (set(), {'twice'}),
    'lab : twice() = A_tot * 2': (set(), {'twice'}),
    '_l: twice() = A_tot * 2': (set(), {'twice'}),
    '1 twice() = A_tot * 2': (set(), {'twice'}),
    '1 lab: twice() = A_tot * 2': (set(), {'twice'}),
    '1 lab : twice = A_tot * 2': (set(), {'twice'}),
    'k_deg: twice() = A_tot * 2': (set(), {'twice'}),
}


@pytest.mark.parametrize('label', NARROW + WIDE, ids=repr)
@pytest.mark.parametrize('function_line', sorted(FUNCTION_LINES))
def test_a_function_line_is_read_the_same_whatever_labels_the_parameter_lines(
        function_line, label):
    # Oracles: the table above, and libpetab-python's reader on the text whose parameter line
    # has its label removed by hand (so that only the function line is under test). The cases
    # of test_reviewer_1084_r4.py that labelled both lines are strict xfail since the merge.
    parse_bngl = _libpetab_reader()
    functions, labelled = FUNCTION_LINES[function_line]
    mine = bngl_reader.parse_model(_model(parameter_line='  ' + label + 'k_deg 2.0',
                                          function_line='  ' + function_line))
    theirs = parse_bngl(_model(function_line='  ' + function_line))
    assert mine.function_names == functions == set(theirs.function_names)
    assert mine.labelled_function_names == labelled
    assert set(mine.function_bodies) == functions
    kinds = mine.entity_kinds()
    assert 'twice' in kinds if functions else 'twice' not in kinds
    assert {n for n, kind in kinds.items() if kind == 'function'} == functions


# ---------------------------------------------------------------------------
# Jobs: the uniqueness check where main's reader and the branch's rule meet
# ---------------------------------------------------------------------------

_HEAD = '''output_dir = output/x
edition = 2
model: inducible_gene.bngl
bngl_backend = bngsim
job_type = de
objective = sos
population_size = 12
max_iterations = 30
'''
_K_PROD = '    k_prod         3.0 '
_K_DEG = '    k_deg          2.0 '
_FUNCTION = '    prod_rate()  k_prod * Stimulus_isOn'


def _washed(tmp_path, experiment, replace=(), fit='k_deg', folder='job'):
    """The washout job of tutorial 29 with a conditioned experiment named ``experiment`` and
    lines of the model replaced."""
    job = tmp_path / folder
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    model = job / 'inducible_gene.bngl'
    text = model.read_text()
    for old, new in replace:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    model.write_text(text)
    (job / 'x.conf').write_text(
        _HEAD + 'condition: stim_off, perturbations: Stimulus_isOn = 0\n'
        f'experiment: {experiment}, condition: stim_off, data: washout.exp\n'
        f'uniform_var = {fit}  0.1  10.0\n')
    return job / 'x.conf'


def _refused_ids(conf, out):
    """The ids the export refuses for ``conf`` (empty when it exports); a refused export must
    leave no file."""
    try:
        export_job(conf, out)
    except PybnfError as e:
        assert 'CheckGloballyUniqueIds' in str(e), str(e)
        assert not any(Path(out).iterdir())
        return set(re.findall(r"'([^']+)' for ", str(e))), str(e)
    return set(), None


def _export_unchecked(conf, out, monkeypatch):
    monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique',
                        lambda *args, **kw: None)
    try:
        return export_job(conf, out)
    finally:
        monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique', _REAL_CHECK)


def _libpetab_clashes(problem_yaml):
    lint = pytest.importorskip('petab.v2.lint')
    task = getattr(lint, 'CheckGloballyUniqueIds', None)
    if task is None:
        pytest.skip('needs libpetab-python >= 0.11.0 (CheckGloballyUniqueIds)')
    from petab.v2 import Problem
    issue = task().run(Problem.from_yaml(str(problem_yaml)))
    return set(re.findall(r'`([^`]+)` \(', issue.message)) if issue is not None else set()


@pytest.mark.parametrize('experiment', ['k_prod', 'lab', 'k_deg', 'washout'])
@pytest.mark.parametrize('label', WIDE, ids=repr)
def test_a_refusal_on_a_labelled_parameter_line_is_libpetabs_without_the_label(
        label, experiment, tmp_path, monkeypatch):
    # Oracle: CheckGloballyUniqueIds on the unchecked export of the job whose k_prod line has
    # no label, which BNG2.pl reads as it reads the labelled one. The ids are compared with the
    # parameter on the line (k_prod), never with its label.
    labelled = _washed(tmp_path, experiment, [(_K_PROD, f'    {label}k_prod 3.0 ')])
    plain = _washed(tmp_path, experiment, folder='plain')
    refused, message = _refused_ids(labelled, tmp_path / 'checked')
    out = _export_unchecked(plain, tmp_path / 'unchecked', monkeypatch)
    expected = _libpetab_clashes(out / 'problem.yaml')
    assert refused == expected == ({experiment} if experiment in ('k_prod', 'k_deg') else set())
    if experiment == 'k_prod':
        assert "the parameter 'k_prod' declared in inducible_gene.bngl" in message
        assert "the experimentId of experiment 'k_prod'" in message


@pytest.mark.parametrize('experiment', ['lab', 'k_prod', 'prod_rate', 'washout'])
@pytest.mark.parametrize('function_label', ['lab : ', 'lab: ', '1 ', '_l: '], ids=repr)
def test_a_refusal_with_both_lines_labelled_is_libpetabs_without_the_parameter_label(
        function_label, experiment, tmp_path, monkeypatch):
    # Oracle: CheckGloballyUniqueIds on the unchecked export of the job with the parameter
    # line's label removed by hand and the function line's label kept. The function of a
    # labelled line (prod_rate) is no model name to libpetab-python, nor to the export.
    function = (_FUNCTION, f'    {function_label}prod_rate() = k_prod * Stimulus_isOn')
    both = _washed(tmp_path, experiment, [function, (_K_PROD, '    lab : k_prod 3.0 ')])
    one = _washed(tmp_path, experiment, [function], folder='one')
    refused, _message = _refused_ids(both, tmp_path / 'checked')
    out = _export_unchecked(one, tmp_path / 'unchecked', monkeypatch)
    assert refused == _libpetab_clashes(out / 'problem.yaml') == (
        {'k_prod'} if experiment == 'k_prod' else set())


@pytest.mark.parametrize('experiment', ['washout', 'k_prod'])
@pytest.mark.parametrize('line', REFUSED)
def test_a_malformed_parameters_block_is_refused_before_the_check_and_writes_nothing(
        line, experiment, tmp_path, monkeypatch):
    # Oracles: the line number counted in the file; the fit loader's message for the same
    # text; the same export with the uniqueness check switched off. With an experiment named
    # like a parameter, the malformed line is still what is reported, not a clash. Since
    # main's #1097 the export re-raises the reader's error naming the model file, so the
    # reader's own error is the one it was raised from.
    conf = _washed(tmp_path, experiment, [(_K_DEG, '    ' + line)], fit='k_prod')
    text = (conf.parent / 'inducible_gene.bngl').read_text()
    # The line keeps the comment that followed k_deg's value in the shipped model.
    number = [i for i, written in enumerate(text.splitlines(), 1)
              if written.startswith('    ' + line + '  #')]
    assert len(number) == 1
    number = number[0]
    with pytest.raises(PybnfError) as checked:
        export_job(conf, tmp_path / 'checked')
    with pytest.raises(PybnfError) as unchecked:
        _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert str(checked.value) == str(unchecked.value)
    read = checked.value.__cause__
    assert isinstance(read, ParameterLineError)
    assert read.line_number == number
    assert f'Line {number} of the model, {line},' in str(checked.value)
    assert "Model 'inducible_gene.bngl'" in str(checked.value)
    assert 'CheckGloballyUniqueIds' not in str(checked.value)
    with pytest.raises(ModelError) as fit:
        BNGLModel('inducible_gene.bngl', suppress_free_param_error=True, text=text)
    assert read.message in str(fit.value)
    assert not any((tmp_path / 'checked').iterdir())


_CLEANED = [
    # (what is added to the model, where)
    ('begin actions\n  generate_network({overwrite=>1})\nend actions\n', 'end'),
    ('setOption("SpeciesLabel","HNauty")\n', 'start'),
    ('1 setOption("SpeciesLabel","HNauty")\n', 'start'),
    ('begin parameters\n  lab : extra 4\nend parameters\n', 'end'),
    ('begin parameters\n  1 _l : extra = 4 # a comment\n  more \\\n   5\nend parameters\n'
     'begin actions\n  generate_network({overwrite=>1,max_iter=>3})\nend actions\n', 'end'),
]


@pytest.mark.parametrize('added, where', _CLEANED)
@pytest.mark.parametrize('label', ['', 'lab : ', '1 lab: '], ids=repr)
def test_the_cleaned_model_the_check_reads_has_the_models_parameters(label, added, where):
    # The uniqueness check reads the cleaned model text, the export's first read the model as
    # written: both must find the same parameters, so the ids are compared with the names the
    # free parameters bound to. Oracle: the reader on the text as written.
    text = _model(parameter_line='  ' + label + 'k_deg 2.0')
    text = added + text if where == 'start' else text + added
    cleaned = clean_model_for_petab(text, 'm.bngl')
    written, read_again = bngl_reader.parse_model(text), bngl_reader.parse_model(cleaned)
    assert read_again.parameters == written.parameters
    assert read_again.entity_kinds() == written.entity_kinds()
    assert 'k_deg' in written.parameters


# ---------------------------------------------------------------------------
# Finding F1: where main's reader and libpetab-python's differ, so does the refusal
# ---------------------------------------------------------------------------

_F1 = (
    "Documented, not fixed here: docs/petab.rst, the ADR-0028 addendum and the pull request "
    "text state it; a fix belongs with main's parameter reader (#1099). As found at 01abf0dc: "
    "Review 9, F1 (low; from main's #1099, met by this branch's check at the merge 01abf0dc): "
    "on a parameter line with a label only BNG2.pl's rule drops (lab : k_prod 3.0), the check "
    "compares ids with k_prod, the parameter main's reader and BNG2.pl read, where "
    "libpetab-python 0.11.0's BNGL reader reads a parameter named by the label. So (a) an "
    "experiment named like the parameter is refused, with a message saying libpetab-python "
    "0.11.0 counts that name, though main 058551cc exports the job and libpetab-python 0.11.0's "
    "full lint passes it; and (b) an experiment named like the label is exported, and "
    "libpetab-python 0.11.0 refuses the problem with CheckGloballyUniqueIds. At the branch's "
    "tip 9f9f1051 both agreed with libpetab-python. The pull request text states which "
    "parameter is compared; its sentence 'A job that exported cleanly before exports the same "
    "files as before' does not hold for (a).")


# The jobs on which the two readers differ: (a) for every such label, (b) where libpetab-python
# reads a parameter named by the label ('_l: ' and '1 lab: ' give it no parameter at all).
_F1_JOBS = {('lab : ', 'k_prod'), ('_l: ', 'k_prod'), ('1 lab: ', 'k_prod'), ('lab : ', 'lab')}


def _f1(label, experiment):
    marks = [pytest.mark.xfail(strict=True, raises=AssertionError, reason=_F1)] \
        if (label, experiment) in _F1_JOBS else []
    return pytest.param(label, experiment, id=f'{label!r}-{experiment}', marks=marks)


@pytest.mark.parametrize('label, experiment', [
    _f1(label, experiment) for label in ['', 'lab: ', 'lab : ', '_l: ', '1 lab: ']
    for experiment in ['k_prod', 'lab', 'washout']])
def test_the_export_refuses_exactly_when_libpetab_reports_a_clash(
        label, experiment, tmp_path, monkeypatch):
    # Oracle: CheckGloballyUniqueIds on the unchecked export of the job as written.
    conf = _washed(tmp_path, experiment, [(_K_PROD, f'    {label}k_prod 3.0 ')])
    refused, _message = _refused_ids(conf, tmp_path / 'checked')
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert refused == _libpetab_clashes(out / 'problem.yaml')
