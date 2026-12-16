"""Fourth-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, c2755e6d).

Written by a reviewer who did not write the change. They cover the fifth commit: main's line
label rule back on parameter and seed species lines, BNG2.pl's rule on function lines only, the
SBML reader's choice between two id attributes, and the dose wording compared as text. No
expected value comes from PyBNF's own output. The oracles:

1. **libpetab-python 0.11.0's BNGL reader** (``petab._models.bngl_model.parse_bngl``) for what a
   parameter, seed species, observable, molecule type or compartment line declares, and for the
   value a parameter line holds after the importer's ``set_parameter_values`` rewrote it. The
   fifth commit says the export reads those lines as that reader does. These tests skip on a
   libpetab-python without the reader.
2. **BNG2.pl** (``writeXML``, no network generation) for the functions a ``functions`` block
   declares. These tests skip without ``BNGPATH``.
3. **libpetab-python 0.11.0's ``CheckGloballyUniqueIds``**, run on the problem the exporter
   writes with its own check turned off, for the ids a job must be refused for; and
   **libpetab-python's default lint** (``Problem.validate``) for whether a written problem is one
   a PEtab reader accepts. The first skips on a libpetab-python without the check.
4. **libsbml's ``Model.getElementBySId``** for which id of an element that carries two id
   attributes is a model entity, on documents **libsbml's own error log** takes as valid.
5. **The written ``experiments.tsv``, read by hand**, of each dose-response exported alone, for
   which scan writes an id ``<scan>_<i>``: the refusal message may call an id dose ``i`` of a
   scan only when that scan's own file has the id.

As written, a test that failed at c2755e6d was ``xfail(strict=False, raises=AssertionError)``
with the finding in its reason.

Adapted by the author after the sixth commit, with nothing else changed: that commit refuses a
data column that is a function on a labelled line unless functions are inlined, so the tests of
finding F1 lose their ``xfail`` (the test counts a refusal as a pass). The form-feed and
vertical-tab cases of finding F3, which main reads the same way, stay ``xfail``, now strict.

Adapted again by the author after the seventh commit, which reads no function on a function line
with a line label or an index, as libpetab-python 0.11.0's BNGL reader does: the cases of ``test_a_labelled_function_line_declares_the_function_bng_reads`` with a label, whose oracle is BNG2.pl, become strict ``xfail``. In ``test_refusals_agree_with_libpetab_when_both_label_rules_meet`` the documented extra refusal (the function of a labelled function line) no longer exists, so the two jobs that expected it now expect only what libpetab-python reports.

Adapted again by the author after merging main at 058551cc, whose #1099 (#1095) reads a BNGL
parameters block with one shared reader and BNG2.pl's rule: on a parameters line with a
label form only BNG2.pl's wider rule drops, or a line BNG2.pl refuses or reads unlike how it
looks, main's reader and libpetab-python 0.11.0's no longer agree, so those cases of the tests
whose oracle is libpetab-python's reader of a parameters line become strict ``xfail`` with the
reason ``_CHANGED_ON_MAIN_BY_1099``, as do two jobs of
``test_refusals_agree_with_libpetab_when_both_label_rules_meet`` that label a parameter line.
``test_a_function_line_never_hides_a_name_libpetab_reads`` labels the parameter line too, so
``test_a_function_line_alone_never_hides_a_name_libpetab_reads`` (added by the author) checks the
same on the function line alone, for every label.

Adapted again by the author after merging main at 1f365bd7, whose #1097 splits BNGL text at
line feeds only, as BNG2.pl does, and refuses a line that holds a form feed, a vertical tab or
a lone carriage return outside a comment: the form-feed and vertical-tab cases of finding F3
are refused now, not read otherwise, so they leave
``test_a_labelled_function_line_declares_the_function_bng_reads`` for
``test_a_function_line_with_a_form_feed_or_a_vertical_tab_is_refused`` (added by the author),
which checks the refusal and the line it names.
"""

import csv
import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from importlib import import_module
from pathlib import Path

import pytest

from pybnf._bngl_parameters import LineBreakCharacterError, ParameterLineError
from pybnf.petab import export as export_module
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

bngl_reader = import_module('pybnf.petab._bngl')
sbml_reader = import_module('pybnf.petab._sbml')

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
_REAL_CHECK = export_module._refuse_ids_that_are_not_unique


def _finding(reason):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason)


# ---------------------------------------------------------------------------
# BNGL: every line but a function line against libpetab-python's reader
# ---------------------------------------------------------------------------

_MODEL = """begin model
begin parameters
  k_prod 3.0
{parameters}
end parameters
begin compartments
{compartments}
end compartments
begin molecule types
{molecule_types}
end molecule types
begin seed species
{seed_species}
end seed species
begin observables
{observables}
end observables
begin functions
{functions}
end functions
begin reaction rules
  birth: 0 -> A()@EC    k_prod
end reaction rules
end model
"""
_PLAIN = dict(parameters='  k_deg 2.0', compartments='  EC 3 1', molecule_types='  A()',
              seed_species='  A()@EC 5', observables='  Molecules A_tot A()',
              functions='  f() = 2 * k_prod')

_CHANGED_ON_MAIN_BY_1099 = (
    "Changed on main by #1099 (#1095), not by this pull request: main's parameters-block reader, "
    "pybnf._bngl_parameters, applies BNG2.pl's rule (its wider label rule, and a refusal of a "
    "line BNG2.pl refuses or reads unlike how it looks), where libpetab-python 0.11.0's BNGL "
    "reader keeps the narrower label rule of main 50e61336. On this line the two readers find "
    "different parameters, or PyBNF refuses the line.")


def _changed_on_main(reason=_CHANGED_ON_MAIN_BY_1099):
    return pytest.mark.xfail(strict=True, raises=(AssertionError, ParameterLineError),
                             reason=reason)


# Labels main's rule drops, labels only BNG2.pl's wider rule drops, and things that are no label.
LABELS = ['', '1 ', '12\t', 'lab: ', 'L9: ', 'k_deg: ', 'A: ', 'EC: ', 'f: ',
          'lab : ', 'lab  :  ', '_l: ', '_l : ', '1 lab: ', '1 lab : ', '7  lab_2 :  ', 'lab\t:\t',
          'lab \\\n : ', 'lab: \\\n  ',
          'lab:', '1: ', '9L: ', 'lab: lab2: ', '1 2 ', '@EC: ', 'a.b: ', 'lab:: ']
LINES = {
    'parameters': ['k_deg 2.0', 'k_deg = 2.0', 'k_deg=2.0', 'k_deg\t2.0', 'k_deg 2*k_prod',
                   'k_deg 2.0 # the rate: fitted'],
    'seed_species': ['A()@EC 5', '@EC:A() 5', '$A()@EC 5', '$ A()@EC k_deg'],
    'observables': ['Molecules A_tot A()', 'Species A_s A()'],
    'molecule_types': ['A()', 'A(b,c~0~1)'],
    'compartments': ['EC 3 1'],
    'functions': ['f() = 2 * k_prod', 'f = 2', 'f() 2', 'f 2', 'f(x) = x * 2'],
}
# The labels on which main's parameters-block reader (#1099, #1095) reads a parameters line
# unlike libpetab-python 0.11.0's reader: it reads the parameter after the label, or refuses the
# line. Found by running both readers on LABELS after the merge of main at 058551cc.
_CHANGED_BY_1099 = {'lab : ', 'lab  :  ', '_l: ', '_l : ', '1 lab: ', '1 lab : ', '7  lab_2 :  ',
                    'lab\t:\t', 'lab \\\n : ', 'lab:', '1: ', '9L: ', 'lab: lab2: ', '1 2 ',
                    '@EC: ', 'a.b: ', 'lab:: '}
# Of those, the ones where libpetab-python's reader finds a name that main's reader does not
# (on '_l: ' and '1 lab: ' libpetab-python finds no parameter at all).
_HIDES_1099 = _CHANGED_BY_1099 - {'_l: ', '1 lab: '}


def _model(**blocks):
    return _MODEL.format(**{**_PLAIN, **blocks})


def _libpetab_reader():
    return pytest.importorskip(
        'petab._models.bngl_model',
        reason="needs libpetab-python's BNGL reader (0.11.0)").parse_bngl


@pytest.mark.parametrize('label, block', [
    pytest.param(label, block, id=f'{label!r}-{block}',
                 marks=[_changed_on_main()] if block == 'parameters' and label in _CHANGED_BY_1099
                 else [])
    for label in LABELS for block in LINES if block != 'functions'])
def test_every_line_but_a_function_line_is_read_as_libpetab_reads_it(block, label, tmp_path):
    # The fifth commit: parameter and seed species lines keep main's label rule, which
    # libpetab-python's reader copies, so both readers must find the same names on them, and
    # (as before the change) on observable, molecule type and compartment lines.
    parse_bngl = _libpetab_reader()
    for line in LINES[block]:
        text = _model(**{block: '  ' + label + line})
        mine, theirs = bngl_reader.parse_model(text), parse_bngl(text)
        assert mine.parameters == theirs.parameters, (label, line)
        assert mine.seed_species == theirs.seed_species, (label, line)
        assert mine.observable_names == theirs.observable_names, (label, line)
        assert mine.molecule_type_names == theirs.molecule_type_names, (label, line)
        assert mine.compartment_names == theirs.compartment_names, (label, line)
        assert mine.function_names == theirs.function_names == {'f'}, (label, line)


@pytest.mark.parametrize('label', [
    pytest.param(label, id=repr(label), marks=[_changed_on_main()] if label in _HIDES_1099 else [])
    for label in LABELS])
def test_a_function_line_never_hides_a_name_libpetab_reads(label):
    # On a function line the two readers may differ, but only one way: a name libpetab-python
    # takes for a model entity must be one the export compares ids with, or the export would
    # write a problem CheckGloballyUniqueIds refuses.
    parse_bngl = _libpetab_reader()
    for line in LINES['functions']:
        text = _model(functions='  ' + label + line,
                      parameters='  ' + label + 'k_deg 2.0')
        theirs = parse_bngl(text)
        theirs = (set(theirs.parameters) | theirs.observable_names | theirs.function_names
                  | theirs.molecule_type_names | theirs.compartment_names | theirs.seed_species)
        assert theirs <= set(bngl_reader.parse_model(text).entity_kinds()), (label, line)


@pytest.mark.parametrize('label', LABELS, ids=repr)
def test_a_function_line_alone_never_hides_a_name_libpetab_reads(label):
    # Added by the author after merging main at 058551cc: the test above labels the parameter
    # line too, where main's reader now differs from libpetab-python's (#1099), so this one
    # labels the function line alone and checks the same for every label.
    parse_bngl = _libpetab_reader()
    for line in LINES['functions']:
        text = _model(functions='  ' + label + line)
        theirs = parse_bngl(text)
        theirs = (set(theirs.parameters) | theirs.observable_names | theirs.function_names
                  | theirs.molecule_type_names | theirs.compartment_names | theirs.seed_species)
        assert theirs <= set(bngl_reader.parse_model(text).entity_kinds()), (label, line)


@pytest.mark.parametrize('label', [
    pytest.param(label, id=repr(label),
                 marks=[_changed_on_main()] if label in _CHANGED_BY_1099 else [])
    for label in LABELS])
def test_a_value_set_on_a_parameter_line_is_the_value_libpetab_reads(label):
    # Oracle: libpetab-python's reader on the rewritten text. Where it finds k_deg in the model,
    # it must find the new value and nothing else changed; where it finds no k_deg, the text
    # must come back untouched.
    parse_bngl = _libpetab_reader()
    for line in LINES['parameters']:
        text = _model(parameters='  ' + label + line)
        before = parse_bngl(text).parameters
        new_text, changed = bngl_reader.set_parameter_values(
            text, {'k_deg': 7.5}, lambda name, rhs: f'was {rhs}')
        after = parse_bngl(new_text).parameters
        if 'k_deg' in before:
            assert float(after['k_deg']) == 7.5, (label, line, new_text)
            assert set(changed) == {'k_deg'}
            assert {k: v for k, v in after.items() if k != 'k_deg'} == \
                {k: v for k, v in before.items() if k != 'k_deg'}
        else:
            assert new_text == text and changed == {}, (label, line)


# ---------------------------------------------------------------------------
# BNGL: a function line against BNG2.pl
# ---------------------------------------------------------------------------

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


# The label forms BNG2.pl 2.9.3 accepts on a function line (found by running it on LABELS).
_BNG_LABELS = ['', '1 ', '12\t', 'lab: ', 'L9: ', 'k_deg: ', 'A: ', 'EC: ', 'f: ', 'lab : ',
               'lab  :  ', '_l: ', '_l : ', '1 lab: ', '1 lab : ', '7  lab_2 :  ', 'lab\t:\t',
               'lab \\\n : ', 'lab: \\\n  ']
_READ_AS_LIBPETAB = (
    "Changed by the author (#1084, seventh commit): a function line with a line label or "
    "an index declares no function to the PEtab layer, as libpetab-python 0.11.0's BNGL "
    "reader reads it: a data column or an inlined function naming it is refused. "
    "BNG2.pl reads the function after the label. Documented in docs/petab.rst, the "
    "ADR-0028 addendum and the changelog fragment for #1084.")
# Kept as the record of the finding: no test uses it since the merge of main at 1f365bd7.
_FORM_FEED = (
    "Resolved on main by #1097, which splits BNGL text at \\n only, as BNG2.pl "
    "splits it, and refuses a line that holds such a character outside a comment: "
    "test_a_function_line_with_a_form_feed_or_a_vertical_tab_is_refused "
    "checks the refusal. Before the merge of main at 1f365bd7: "
    "FINDING (trivial; main 50e61336 reads the same): str.splitlines() ends a line at a form "
    "feed or a vertical tab, which BNG2.pl takes for white space. BNG2.pl 2.9.3 reads "
    "'lab\\x0c: f() = 2' as the function f; pybnf.petab._bngl reads a function 'lab' and "
    "nothing named f. libpetab-python's reader splits the same way and reads no function.")


@pytest.mark.parametrize('label', [
    pytest.param(label, id=repr(label), marks=[_finding(_READ_AS_LIBPETAB)] if label else [])
    for label in _BNG_LABELS])
def test_a_labelled_function_line_declares_the_function_bng_reads(label, tmp_path):
    for n, line in enumerate(LINES['functions']):
        # The parameter line carries the same label where main's rule and BNG2.pl's agree on
        # it, so the two rules are used side by side in one model.
        shared = label if label in ('1 ', '12\t', 'lab: ', 'L9: ') else ''
        text = _model(functions='  ' + label + line, parameters='  ' + shared + 'k_deg 2.0')
        bng = _bng_functions(text, tmp_path / f'bng{n}')
        assert bng == {'f'}, f'BNG2.pl did not read the line as expected: {label + line!r}'
        assert set(bngl_reader.parse_model(text).function_names) == bng, (label, line)


@pytest.mark.parametrize('label', ['lab\x0c: ', 'lab\x0b: '], ids=['form feed', 'vertical tab'])
def test_a_function_line_with_a_form_feed_or_a_vertical_tab_is_refused(label, tmp_path):
    # Finding F3 (_FORM_FEED), resolved on main by #1097: the reader ended the line at the
    # character and read a function named by the label; it now refuses the line. Oracles:
    # BNG2.pl, which reads the function f on the line (so the line is one BioNetGen
    # accepts, and PyBNF refuses it rather than read it otherwise); the line's number
    # counted by hand at line feeds, as BNG2.pl counts lines.
    for n, line in enumerate(LINES['functions']):
        text = _model(functions='  ' + label + line, parameters='  k_deg 2.0')
        assert _bng_functions(text, tmp_path / f'bng{n}') == {'f'}, (label, line)
        with pytest.raises(LineBreakCharacterError) as refused:
            bngl_reader.parse_model(text)
        assert refused.value.line_number == text.split('\n').index('  ' + label + line) + 1
        assert refused.value.character in label


@pytest.mark.parametrize('label', ['lab:', '1: ', '9L: ', 'lab: lab2: ', '1 2 ', '@EC: ', 'a.b: ',
                                   'lab:: ', '-1 '], ids=repr)
def test_bng_refuses_the_function_lines_this_file_does_not_compare(label, tmp_path):
    # The forms left out of the test above are left out because BNG2.pl refuses the model, not
    # because the readers were seen to differ on them.
    assert _bng_functions(_model(functions='  ' + label + 'f() = 2 * k_prod'), tmp_path) is None


# ---------------------------------------------------------------------------
# The export against libpetab-python, with a label on a function line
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
_FUNCTION = '    prod_rate()  k_prod * Stimulus_isOn'
_K_PROD = '    k_prod         3.0 '


def _washed(tmp_path, experiment='washout', replace=(), column=None):
    """The washout job with a conditioned experiment named ``experiment``, lines of the model
    replaced, and, with ``column``, the data column named ``column`` in place of A_tot."""
    job = tmp_path / 'job'
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    model = job / 'inducible_gene.bngl'
    text = model.read_text()
    for old, new in replace:
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    model.write_text(text)
    if column:
        data = job / 'washout.exp'
        head, rest = data.read_text().split('\n', 1)
        assert head.split() == ['#', 'time', 'A_tot']
        data.write_text(f'# time\t{column}\n{rest}')
    (job / 'x.conf').write_text(
        _HEAD + 'condition: stim_off, perturbations: Stimulus_isOn = 0\n'
        f'experiment: {experiment}, condition: stim_off, data: washout.exp\n'
        'uniform_var = k_deg  0.1  10.0\n')
    return job / 'x.conf'


def _refusal_or_none(conf, out):
    try:
        export_job(conf, out)
    except PybnfError as e:
        assert 'CheckGloballyUniqueIds' in str(e), str(e)
        return str(e)
    return None


def _refused_ids(message):
    return set(re.findall(r"'([^']+)' for ", message)) if message else set()


def _export_unchecked(conf, out, monkeypatch):
    monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique',
                        lambda *args, **kw: None)
    try:
        return export_job(conf, out)
    finally:
        monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique', _REAL_CHECK)


def _ids_libpetab_finds_clashing(problem_yaml):
    lint = pytest.importorskip('petab.v2.lint')
    task = getattr(lint, 'CheckGloballyUniqueIds', None)
    if task is None:
        pytest.skip('needs libpetab-python >= 0.11.0 (CheckGloballyUniqueIds)')
    from petab.v2 import Problem
    issue = task().run(Problem.from_yaml(str(problem_yaml)))
    return set(re.findall(r'`([^`]+)` \(', issue.message)) if issue is not None else set()


def _lint_errors(problem_yaml):
    """The error messages of libpetab-python's default lint for a written problem."""
    pytest.importorskip('petab.v2.lint')
    from petab.v2 import Problem
    results = Problem.from_yaml(str(problem_yaml)).validate()
    return [issue.message for issue in results if type(issue).__name__ == 'ValidationError']


# name -> (experiment name, model lines replaced, the ids the docs allow the export to refuse
# beyond libpetab-python's: the function of a labelled line, when the experiment has its name)
TWO_RULE_JOBS = {
    'function and parameter line both "lab : ", experiment lab': (
        'lab', [(_FUNCTION, '    lab : prod_rate() = k_prod * Stimulus_isOn'),
                (_K_PROD, '    lab : k_prod 3.0 ')], set()),
    'function and parameter line both "lab : ", experiment k_prod': (
        'k_prod', [(_FUNCTION, '    lab : prod_rate() = k_prod * Stimulus_isOn'),
                   (_K_PROD, '    lab : k_prod 3.0 ')], set()),
    'function and parameter line both "lab : ", experiment prod_rate': (
        'prod_rate', [(_FUNCTION, '    lab : prod_rate() = k_prod * Stimulus_isOn'),
                      (_K_PROD, '    lab : k_prod 3.0 ')], set()),
    'function and parameter line both "lab: ", experiment lab': (
        'lab', [(_FUNCTION, '    lab: prod_rate() = k_prod * Stimulus_isOn'),
                (_K_PROD, '    lab: k_prod 3.0 ')], set()),
    'function and parameter line both "lab: ", experiment k_prod': (
        'k_prod', [(_FUNCTION, '    lab: prod_rate() = k_prod * Stimulus_isOn'),
                   (_K_PROD, '    lab: k_prod 3.0 ')], set()),
    'function label is a parameter name, experiment k_prod': (
        'k_prod', [(_FUNCTION, '    k_prod: prod_rate() = k_prod * Stimulus_isOn')], set()),
    'function label "1 lab : ", experiment lab': (
        'lab', [(_FUNCTION, '    1 lab : prod_rate() = k_prod * Stimulus_isOn')], set()),
    'function label "_l: ", experiment prod_rate': (
        'prod_rate', [(_FUNCTION, '    _l: prod_rate() = k_prod * Stimulus_isOn')],
        set()),
    'function label "lab: " on a second function, experiment lab': (
        'lab', [(_FUNCTION, _FUNCTION + '\n    lab: twice() = A_tot * 2')], set()),
    'no label, experiment prod_rate': ('prod_rate', [], set()),
}


_TWO_RULE_1099 = {'function and parameter line both "lab : ", experiment lab',
                  'function and parameter line both "lab : ", experiment k_prod'}


@pytest.mark.parametrize('name', [
    pytest.param(name, id=name, marks=[_changed_on_main()] if name in _TWO_RULE_1099 else [])
    for name in sorted(TWO_RULE_JOBS)])
def test_refusals_agree_with_libpetab_when_both_label_rules_meet(name, tmp_path, monkeypatch):
    # Oracle: CheckGloballyUniqueIds on the unchecked export. The refused ids are libpetab's
    # (as the reviewer wrote it: plus the function of a labelled function line, which the
    # seventh commit no longer counts).
    experiment, replace, documented = TWO_RULE_JOBS[name]
    conf = _washed(tmp_path, experiment, replace)
    refused = _refused_ids(_refusal_or_none(conf, tmp_path / 'checked'))
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert refused == _ids_libpetab_finds_clashing(out / 'problem.yaml') | documented




@pytest.mark.parametrize('label', [
    pytest.param('', id='no label'),
    pytest.param('lab: ', id='lab: '),
    pytest.param('1 ', id='index'),
    pytest.param('lab : ', id='lab : '),
    pytest.param('_l: ', id='_l: '),
    pytest.param('1 lab: ', id='1 lab: '),
])
def test_an_exported_job_whose_data_column_is_a_labelled_function_passes_lint(label, tmp_path):
    # The export either writes a problem libpetab-python's lint accepts or refuses the job.
    conf = _washed(tmp_path, replace=[(_FUNCTION, _FUNCTION + f'\n    {label}twice() = A_tot * 2')],
                   column='twice')
    try:
        out = export_job(conf, tmp_path / 'out')
    except PybnfError:
        return
    assert _lint_errors(Path(out) / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# SBML: an element with two id attributes against libsbml
# ---------------------------------------------------------------------------

def _namespace(level, version):
    if level == 3:
        return f'http://www.sbml.org/sbml/level3/version{version}/core'
    return 'http://www.sbml.org/sbml/level2' + ('' if version == 1 else f'/version{version}')


# The attributes of the one element under test, as written; {p} is a prefix bound to the
# document's SBML namespace, {q} a second prefix bound to it.
ID_ATTRIBUTES = {
    'plain': 'id="b"',
    'prefixed': '{p}id="a"',
    'prefixed, plain': '{p}id="a" id="b"',
    'plain, prefixed': 'id="b" {p}id="a"',
    'prefixed, name, plain': '{p}id="a" name="n" id="b"',
    'metaid, plain, name, prefixed': 'metaid="m1" id="b" name="n" {p}id="a"',
    'second prefix, plain': '{q}id="a" id="b"',
    'plain, second prefix': 'id="b" {q}id="a"',
    'prefixed, empty plain': '{p}id="a" id=""',
    'plain, empty prefixed': 'id="b" {p}id=""',
}


def _two_id_document(level, version, prefixed_elements, element, attributes):
    ns = _namespace(level, version)
    e = 's:' if prefixed_elements else ''
    declarations = (f'xmlns:s="{ns}" xmlns:t="{ns}"' if prefixed_elements
                    else f'xmlns="{ns}" xmlns:s="{ns}" xmlns:t="{ns}"')
    attributes = attributes.format(p='s:', q='t:')
    compartment = f'<{e}compartment id="c" size="1" constant="true"/>'
    l3 = level == 3
    if element == 'compartment':
        compartment = f'<{e}compartment {attributes} size="1" constant="true"/>'
        rest = ''
    elif element == 'parameter':
        rest = (f'<{e}listOfParameters><{e}parameter {attributes} value="1" constant="true"/>'
                f'</{e}listOfParameters>')
    elif element == 'species':
        extra = ('hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"'
                 if l3 else '')
        rest = (f'<{e}listOfSpecies><{e}species {attributes} compartment="c" initialAmount="1" '
                f'{extra}/></{e}listOfSpecies>')
    else:
        extra = 'reversible="false" fast="false"' if l3 and version == 1 else (
            'reversible="false"' if l3 else '')
        rest = f'<{e}listOfReactions><{e}reaction {attributes} {extra}/></{e}listOfReactions>'
    return (f'<?xml version="1.0" encoding="UTF-8"?>\n<{e}sbml {declarations} level="{level}" '
            f'version="{version}"><{e}model id="m"><{e}listOfCompartments>{compartment}'
            f'</{e}listOfCompartments>{rest}</{e}model></{e}sbml>')


@pytest.mark.parametrize('prefixed_elements', [True, False],
                         ids=['prefixed elements', 'default namespace'])
@pytest.mark.parametrize('level, version', [(2, 1), (2, 4), (3, 1), (3, 2)])
def test_the_id_of_an_element_with_two_id_attributes_is_the_one_libsbml_finds(
        level, version, prefixed_elements):
    libsbml = pytest.importorskip('libsbml')
    compared = 0
    for element in ('compartment', 'parameter', 'species', 'reaction'):
        for name, attributes in ID_ATTRIBUTES.items():
            text = _two_id_document(level, version, prefixed_elements, element, attributes)
            document = libsbml.readSBMLFromString(text)
            errors = [document.getError(i).getMessage() for i in range(document.getNumErrors())
                      if document.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
            if errors:
                continue   # libsbml reports the document invalid: a documented limit
            compared += 1
            model = document.getModel()
            found = {i for i in ('a', 'b', 'c', 'n', 'm1')
                     if model.getElementBySId(i) is not None}
            assert set(sbml_reader.entity_ids(text)) == found, (element, name)
    # libsbml takes a two-id document without an error at Level 2 Version 1 and Level 3
    # Version 1, so the comparison is not empty there.
    if (level, version) in ((2, 1), (3, 1)):
        assert compared >= 32, compared


# ---------------------------------------------------------------------------
# The refusal message: which scan an id '<scan>_<i>' is a dose of
# ---------------------------------------------------------------------------

def _rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


# Two dose-responses, one named like a dose of the other with one more number.
_SCANS = {'dr': ('a.exp', (1, 2, 4, 8, 16)), 'dr_1': ('b.exp', (3, 6, 12))}


def _scans_job(tmp_path, folder, scans, parameters=(), time_course=None):
    """A job with the dose-responses ``scans``, model parameters named ``parameters`` and, with
    ``time_course``, a time course of that name that applies a condition."""
    job = tmp_path / folder
    shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
    lines = []
    for n, name in enumerate(scans):
        data, doses = _SCANS[name]
        (job / data).write_text('# k_prod\tA_tot\n' + ''.join(
            f'{dose}\t{100 * n + j}\n' for j, dose in enumerate(doses)))
        lines.append(f'experiment: {name}, data: {data}')
    model = job / 'inducible_gene.bngl'
    text = model.read_text()
    assert text.count('begin parameters') == 1
    model.write_text(text.replace(
        'begin parameters', 'begin parameters' + ''.join(f'\n    {p} 1' for p in parameters)))
    if time_course:
        lines += ['condition: off, perturbations: Stimulus_isOn = 0',
                  f'experiment: {time_course}, condition: off, data: washout.exp']
    (job / 'x.conf').write_text(_HEAD + '\n'.join(lines) + '\nuniform_var = k_deg  0.1  10.0\n')
    return job / 'x.conf'


def test_refusal_names_the_scan_and_dose_that_experiments_tsv_shows_wrote_an_id(tmp_path):
    # Oracle: experiments.tsv of each dose-response exported alone gives the ids it writes.
    written = {}
    for name in _SCANS:
        out = export_job(_scans_job(tmp_path, f'alone_{name}', [name]), tmp_path / f'out_{name}')
        written[name] = {r['experimentId'] for r in _rows(Path(out) / 'experiments.tsv')}
    assert written == {'dr': {f'dr_{i}' for i in range(5)},
                       'dr_1': {f'dr_1_{i}' for i in range(3)}}
    # Model parameters named like ids the scans write, and like ids they do not write.
    clashing = ['dr_0', 'dr_4', 'dr_1_0', 'dr_1_2']
    harmless = ['dr_5', 'dr_00', 'dr_04', 'dr_1_3', 'dr_1_00', 'dr_10', 'dr_1_', 'dr__1', 'dr_1_x']
    conf = _scans_job(tmp_path, 'both', list(_SCANS), clashing + harmless)
    message = _refusal_or_none(conf, tmp_path / 'refused')
    assert _refused_ids(message) == set(clashing)
    for scan, ids in written.items():
        for index in ('0', '1', '2', '3', '4', '5', '00', '04', '10', '1_0', '1_2', '1_3'):
            named = f"dose {index} of experiment '{scan}'" in message
            assert named is (f'{scan}_{index}' in ids and f'{scan}_{index}' in clashing), \
                (scan, index, message)
    # The same parameters with no scan writing their names: nothing to refuse.
    conf = _scans_job(tmp_path, 'harmless', list(_SCANS), harmless)
    assert _refusal_or_none(conf, tmp_path / 'exported') is None


def test_refusal_names_the_dose_a_condition_id_is_written_for(tmp_path, monkeypatch):
    # Oracle: conditions.tsv of the scan alone has cond_dr_0 .. cond_dr_4 and no other id, so
    # of the model parameters below only cond_dr_3 is an id the export writes.
    out = export_job(_scans_job(tmp_path, 'alone', ['dr']), tmp_path / 'out')
    assert {r['conditionId'] for r in _rows(Path(out) / 'conditions.tsv')} == \
        {f'cond_dr_{i}' for i in range(5)}
    conf = _scans_job(tmp_path, 'job', ['dr'], ['cond_dr_3', 'cond_dr_03', 'cond_dr_5',
                                               'cond_dr_' + '7' * 4400])
    message = _refusal_or_none(conf, tmp_path / 'refused')
    assert _refused_ids(message) == {'cond_dr_3'}
    assert "the conditionId of dose 3 of experiment 'dr'" in message
    assert message.count(' of experiment ') == 1


@pytest.mark.parametrize('course, dose_of', [
    ('dr_1_3', None),       # one past the last dose of dr_1, and no dose '1_3' of dr
    ('dr_1_02', None),      # a leading zero
    ('dr_7', None),
    ('dr_1_2', 'dr_1'),     # the time course shares the id of dose 2 of dr_1
])
def test_refusal_names_no_dose_for_a_time_course_named_past_a_scan(course, dose_of, tmp_path):
    # Oracle: experiments.tsv. The two scans alone write dr_0 .. dr_4 and dr_1_0 .. dr_1_2; the
    # time course writes its own name. With a model parameter of that name the id is refused,
    # and it is a dose of a scan only when the scan's own file has it.
    out = export_job(_scans_job(tmp_path, 'scans', list(_SCANS)), tmp_path / 'out_scans')
    scans = {r['experimentId'] for r in _rows(Path(out) / 'experiments.tsv')}
    assert (course in scans) is (dose_of is not None)
    out = export_job(_scans_job(tmp_path, 'with', list(_SCANS), time_course=course),
                     tmp_path / 'out_with')
    assert course in {r['experimentId'] for r in _rows(Path(out) / 'experiments.tsv')}
    conf = _scans_job(tmp_path, 'clash', list(_SCANS), [course], time_course=course)
    message = _refusal_or_none(conf, tmp_path / 'refused')
    assert _refused_ids(message) == {course}
    assert f"the experimentId of experiment '{course}'" in message
    doses = re.findall(r"dose (\S+) of experiment '([^']+)'", message)
    assert doses == ([(course[len(dose_of) + 1:], dose_of)] if dose_of else []), message
