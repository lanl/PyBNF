"""Third-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, 74633ce3).

Written by a reviewer who did not write the change. They cover the fourth commit: the BNGL line
label rule, the two changes to the SBML id reader, and the dose and surrogate wording of the
refusal. No expected value comes from PyBNF's own output. The oracles:

1. **BNG2.pl** (``writeXML``, no network generation) for what a BNGL line declares: the
   parameter ids and values, function ids, observable names, molecule type ids and compartment
   ids of its XML, and, for seed species, whether BNG2.pl writes the same species for a
   labelled line as for the line without its label. These tests skip without ``BNGPATH``.
2. **libpetab-python 0.11.0's ``CheckGloballyUniqueIds``**, run on the problem the exporter
   writes with its own check turned off, for the ids a job must be refused for; and
   **libpetab-python's default lint** (``Problem.validate``) for whether a written problem is
   one a PEtab reader accepts. The first skips on a libpetab-python without the check.
3. **libsbml's ``Model.getElementBySId``** (the lookup libpetab-python's ``SbmlModel`` uses)
   for which ids of an SBML document are model entities, and **libsbml's own error log** for
   whether it takes a document as valid.
4. **The written ``experiments.tsv``, read by hand**, for which ``<scan>_<i>`` ids a
   dose-response writes: the refusal message may call an id dose ``i`` of a scan only when
   that file has the id from the scan alone.

As written, a test that failed at 74633ce3 was ``xfail(strict=False, raises=...)`` with the
finding in its reason.

Adapted by the author after the fifth commit, with nothing else changed. That commit reads
parameter and seed species lines with main's label rule again (the one libpetab-python 0.11.0's
BNGL reader copies) and keeps BNG2.pl's rule for function lines only. So the tests of findings
F1, F2 and F3 (refusals and lint on labelled parameter and seed species lines), F5 (two id
attributes) and F6 (a very long dose number) lose their ``xfail``. The cases that test a
parameter or seed species line against BNG2.pl's wider rule, which pass at 74633ce3 and not
after, become strict ``xfail`` with the reason ``_KEPT_AS_ON_MAIN``. Finding F4 (observable,
molecule type and compartment lines) stays a strict ``xfail``: the texts no longer say a BNGL
model's names are read as BioNetGen reads them. One f-string with no placeholder lost its ``f``
(ruff F541).

Adapted again by the author after the seventh commit, which reads no function on a function line
with a line label or an index, as libpetab-python 0.11.0's BNGL reader does: its four function lines with a label or an index, whose oracle is BNG2.pl, become strict ``xfail``, and the reasons that said function lines follow BNG2.pl now say otherwise.

Adapted again by the author after merging main at 058551cc, whose #1099 (#1095) reads a BNGL
parameters block with one shared reader and BNG2.pl's rule: the parameter lines held
against BNG2.pl with the reason ``_KEPT_AS_ON_MAIN`` now read as BNG2.pl reads them and lose
their ``xfail``; the jobs on a labelled parameter line whose oracle is libpetab-python (its
refusals, its lint) become strict ``xfail`` with the reason ``_CHANGED_ON_MAIN_BY_1099``. Seed
species lines keep main's narrower rule and their marks.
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

from pybnf._bngl_parameters import ParameterLineError
from pybnf.petab import export as export_module
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

from ._libsbml_ids import skip_if_libsbml_misses_l3v2_prefixed_ids

bngl_reader = import_module('pybnf.petab._bngl')
sbml_reader = import_module('pybnf.petab._sbml')

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
_REAL_CHECK = export_module._refuse_ids_that_are_not_unique
MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'


def _limit(reason):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason)


_KEPT_AS_ON_MAIN = (
    "Kept by the author (#1084, fifth commit): a seed species line is read with the label rule "
    "of main, which libpetab-python 0.11.0's BNGL reader copies, so the export agrees with the "
    "check it stands in for. BNG2.pl drops more label forms than that rule. main reads these "
    "lines the same way.")
_READ_AS_LIBPETAB = (
    "Changed by the author (#1084, seventh commit): a function line with a line label or "
    "an index declares no function to the PEtab layer, as libpetab-python 0.11.0's BNGL "
    "reader reads it: a data column or an inlined function naming it is refused. "
    "BNG2.pl reads the function after the label. Documented in docs/petab.rst, the "
    "ADR-0028 addendum and the changelog fragment for #1084.")


_CHANGED_ON_MAIN_BY_1099 = (
    "Changed on main by #1099 (#1095), not by this pull request: main's parameters-block reader, "
    "pybnf._bngl_parameters, applies BNG2.pl's rule (its wider label rule, and a refusal of a "
    "line BNG2.pl refuses or reads unlike how it looks), where libpetab-python 0.11.0's BNGL "
    "reader keeps the narrower label rule of main 50e61336. On this line the two readers find "
    "different parameters, or PyBNF refuses the line.")


def _changed_on_main(reason=_CHANGED_ON_MAIN_BY_1099):
    return pytest.mark.xfail(strict=True, raises=(AssertionError, ParameterLineError),
                             reason=reason)


# ---------------------------------------------------------------------------
# BNGL: a labelled line against BNG2.pl
# ---------------------------------------------------------------------------

_MODEL = """begin model
begin parameters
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
  birth: 0 -> A()@EC    prod_rate()
  death: A() -> 0    k_deg
end reaction rules
end model
"""
_PLAIN = dict(
    parameters='  k_prod 3.0\n  k_deg 2.0\n  Stimulus_isOn 1',
    compartments='  EC 3 1',
    molecule_types='  A()',
    seed_species='  A()@EC 5',
    observables='  Molecules A_tot A()',
    functions='  prod_rate() = k_prod * Stimulus_isOn')


def _model(**blocks):
    return _MODEL.format(**{**_PLAIN, **blocks})


def _bng_reads(text, work):
    """What BNG2.pl writes for ``text``: the names of each kind, the constant parameters'
    values, and the seed species with their amounts."""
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
    return {
        'parameter': {p.get('id') for p in root.iter(ns + 'Parameter')},
        'values': {p.get('id'): float(p.get('value')) for p in root.iter(ns + 'Parameter')
                   if p.get('type') == 'Constant'},
        'function': {f.get('id') for f in root.iter(ns + 'Function')},
        'observable': {o.get('name') for o in root.iter(ns + 'Observable')},
        'molecule type': {t.get('id') for t in root.iter(ns + 'MoleculeType')},
        'compartment': {c.get('id') for c in root.iter(ns + 'compartment')},
        'species': sorted((s.get('name'), s.get('concentration'))
                          for s in root.iter(ns + 'Species')),
    }


def _pybnf_reads(text):
    entities = bngl_reader.parse_model(text)
    return {'parameter': set(entities.parameters),
            'function': set(entities.function_names),
            'observable': set(entities.observable_names),
            'molecule type': set(entities.molecule_type_names),
            'compartment': set(entities.compartment_names)}


_KINDS = ('parameter', 'function', 'observable', 'molecule type', 'compartment')
_LABEL_NOT_DROPPED_THERE = (
    "Pre-existing and kept (review 3, F4): _strip_line_label is used for seed species lines "
    "(parameter lines, since #1099 on main, are read by pybnf._bngl_parameters with BNG2.pl's "
    "rule); a function line with a label declares no function. BNG2.pl 2.9.3 drops the "
    "same label on an observable, molecule type or compartment line (Observable.pm, "
    "MoleculeTypesList.pm, CompartmentList.pm), so there PyBNF reads no observable, a molecule "
    "type named by the label, or a compartment named 'lab:'. main 50e61336 reads the same, and "
    "so does libpetab-python 0.11.0, so the refusal agrees with libpetab-python.")
LABELLED_LINES = [
    # (block, the block's lines), each a form BNG2.pl 2.9.3 reads without an error.
    ('parameters', '  k_prod 3.0\n  lab: k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  lab : k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  _l: k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  1 k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  1 lab: k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  12  lab_2 :  k_deg = 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n\tlab\t:\tk_deg\t2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  lab : \\\n   k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  lab \\\n   : k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  la\\\nb: k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  k_deg2:  k_deg 2.0\n  Stimulus_isOn 1', None),
    ('parameters', '  k_prod 3.0\n  k_prod: k_deg 2.0 # note: here\n  Stimulus_isOn 1', None),
    ('functions', '  lab : prod_rate() = k_prod * Stimulus_isOn', _READ_AS_LIBPETAB),
    ('functions', '  1 _l : prod_rate() k_prod * Stimulus_isOn', _READ_AS_LIBPETAB),
    ('functions', '  lab : prod_rate k_prod * Stimulus_isOn', _READ_AS_LIBPETAB),
    ('functions', '  prod_rate() = k_prod\n  1 lab: g(x) x * k_prod', _READ_AS_LIBPETAB),
    ('functions', '  prod_rate() = if(k_prod>1, k_prod , Stimulus_isOn)', None),
    ('seed_species', '  lab : A()@EC 5', None),
    ('seed_species', '  1 lab: @EC:A() 5', None),
    ('seed_species', '  EC : $A()@EC 5', None),
    ('observables', '  lab: Molecules A_tot A()', _LABEL_NOT_DROPPED_THERE),
    ('observables', '  _l : Species A_tot A()', _LABEL_NOT_DROPPED_THERE),
    ('molecule_types', '  lab: A()', _LABEL_NOT_DROPPED_THERE),
    ('molecule_types', '  lab : A()', _LABEL_NOT_DROPPED_THERE),
    ('compartments', '  lab: EC 3 1', _LABEL_NOT_DROPPED_THERE),
    ('compartments', '  lab : EC 3 1', _LABEL_NOT_DROPPED_THERE),
]


@pytest.mark.parametrize('block, lines', [
    pytest.param(block, lines, id=f'{block}: {lines!r}', marks=[_limit(reason)] if reason else [])
    for block, lines, reason in LABELLED_LINES])
def test_names_of_a_model_with_a_labelled_line_are_the_ones_bng_reads(block, lines, tmp_path):
    text = _model(**{block: lines})
    bng = _bng_reads(text, tmp_path / 'bng')
    assert _pybnf_reads(text) == {kind: bng[kind] for kind in _KINDS}


@pytest.mark.parametrize('line, plain', [
    ('  lab: A()@EC 5', '  A()@EC 5'),
    pytest.param('  lab : A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  _l: A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    ('  1 A()@EC 5', '  A()@EC 5'),
    pytest.param('  1 lab: A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  7  lab_2 :  A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  lab : $A()@EC 5', '  $A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  EC : A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  A : A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  lab : @EC:A() 5', '  @EC:A() 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  1 lab: @EC:A() 5', '  @EC:A() 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    pytest.param('  lab : \\\n  A()@EC 5', '  A()@EC 5', marks=_limit(_KEPT_AS_ON_MAIN)),
    # Not labels: the compartment prefix keeps its '@', and a colon with no white space after
    # it starts no label.
    ('  @EC:A() 5', '  @EC:A() 5'),
])
def test_a_label_on_a_seed_species_line_changes_no_species(line, plain, tmp_path):
    # BNG2.pl writes the same species, with the same amount, for the labelled line as for the
    # line without its label, so the reader must give the same seed species for both.
    labelled, bare = _model(seed_species=line), _model(seed_species=plain)
    assert (_bng_reads(labelled, tmp_path / 'a')['species']
            == _bng_reads(bare, tmp_path / 'b')['species'])
    assert (bngl_reader.parse_model(labelled).seed_species
            == bngl_reader.parse_model(bare).seed_species)


@pytest.mark.parametrize('line', [
    'k_deg 2.0',
    'k_deg = 2.0',
    'lab: k_deg 2.0',
    'lab : k_deg 2.0',
    '_l: k_deg = 2.0',
    '1 k_deg 2.0',
    '1 lab: k_deg 2.0',
    '12  lab_2 :  k_deg   2.0   # the rate: fitted',
    '\tlab\t:\tk_deg\t2.0',
    'lab : \\\n   k_deg 2.0',
    'k_prod: k_deg 2.0',
])
def test_a_value_set_on_a_labelled_parameter_line_is_the_value_bng_reads(line, tmp_path):
    # The importer writes a fixed PEtab value into the model with set_parameter_values, which
    # finds the line with the same reader. BNG2.pl must then read the new value for that
    # parameter and the old values for the others.
    text = _model(parameters=f'  k_prod 3.0\n  {line}\n  Stimulus_isOn 1')
    new_text, changed = bngl_reader.set_parameter_values(
        text, {'k_deg': 7.25}, lambda name, old: f'{name} was {old}')
    assert changed == {'k_deg': '2.0'}
    assert _bng_reads(new_text, tmp_path / 'bng')['values'] == {
        'k_prod': 3.0, 'k_deg': 7.25, 'Stimulus_isOn': 1.0}


# ---------------------------------------------------------------------------
# Jobs with a labelled parameter or seed species line: the refusal against libpetab-python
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
_SEED = '    A()  0'


def _copy(src, tmp_path):
    job = tmp_path / 'job'
    shutil.copytree(src, job, ignore=shutil.ignore_patterns('output*'))
    return job


def _washed(tmp_path, experiment, old=None, new=None):
    """The washout job with a conditioned experiment named ``experiment`` and one line of the
    model replaced."""
    job = _copy(PROTOCOLS, tmp_path)
    (job / 'x.conf').write_text(
        _HEAD + 'condition: stim_off, perturbations: Stimulus_isOn = 0\n'
        f'experiment: {experiment}, condition: stim_off, data: washout.exp\n'
        'uniform_var = k_deg  0.1  10.0\n')
    if old is not None:
        model = job / 'inducible_gene.bngl'
        text = model.read_text()
        assert text.count(old) == 1
        model.write_text(text.replace(old, new))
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


def _unique_ids_task():
    lint = pytest.importorskip('petab.v2.lint')
    task = getattr(lint, 'CheckGloballyUniqueIds', None)
    if task is None:
        pytest.skip('needs libpetab-python >= 0.11.0 (CheckGloballyUniqueIds)')
    return task()


def _ids_libpetab_finds_clashing(problem_yaml):
    task = _unique_ids_task()
    from petab.v2 import Problem
    issue = task.run(Problem.from_yaml(str(problem_yaml)))
    return set(re.findall(r'`([^`]+)` \(', issue.message)) if issue is not None else set()


LABELLED_JOBS = {
    'parameter "lab : k_prod", experiment named like the label': (
        lambda t: _washed(t, 'lab', _K_PROD, '    lab : k_prod 3.0 '),
        _CHANGED_ON_MAIN_BY_1099),
    'parameter "1 lab : k_prod", experiment named like the label': (
        lambda t: _washed(t, 'lab', _K_PROD, '    1 lab : k_prod 3.0 '),
        _CHANGED_ON_MAIN_BY_1099),
    'seed species "lab : A()", experiment named like the label': (
        lambda t: _washed(t, 'lab', _SEED, '    lab : A()  0'),
        None),
    'parameter "lab : k_prod", experiment named like the parameter': (
        lambda t: _washed(t, 'k_prod', _K_PROD, '    lab : k_prod 3.0 '),
        _CHANGED_ON_MAIN_BY_1099),
    'parameter "_l: k_prod", experiment named like the parameter': (
        lambda t: _washed(t, 'k_prod', _K_PROD, '    _l: k_prod 3.0 '),
        _CHANGED_ON_MAIN_BY_1099),
    'parameter "1 lab: k_prod", experiment named like the parameter': (
        lambda t: _washed(t, 'k_prod', _K_PROD, '    1 lab: k_prod 3.0 '),
        _CHANGED_ON_MAIN_BY_1099),
    # The label forms both readers knew before the fix, and lines with no label.
    'parameter "lab: k_prod", experiment named like the label': (
        lambda t: _washed(t, 'lab', _K_PROD, '    lab: k_prod 3.0 '), None),
    'parameter "lab: k_prod", experiment named like the parameter': (
        lambda t: _washed(t, 'k_prod', _K_PROD, '    lab: k_prod 3.0 '), None),
    'parameter "1 k_prod", experiment named like the parameter': (
        lambda t: _washed(t, 'k_prod', _K_PROD, '    1 k_prod 3.0 '), None),
    'seed species "lab: A()", experiment named like the label': (
        lambda t: _washed(t, 'lab', _SEED, '    lab: A()  0'), None),
    'no label, experiment named like the parameter': (lambda t: _washed(t, 'k_prod'), None),
    'no label, experiment named like nothing in the model': (
        lambda t: _washed(t, 'washout'), None),
}


@pytest.mark.parametrize('name', [
    pytest.param(name, id=name, marks=[_changed_on_main(_reason)] if _reason else [])
    for name, (_build, _reason) in LABELLED_JOBS.items()])
def test_refusals_agree_with_libpetab_on_a_labelled_parameter_or_species_line(
        name, tmp_path, monkeypatch):
    _unique_ids_task()
    conf = LABELLED_JOBS[name][0](tmp_path)
    refused = _refused_ids(_refusal_or_none(conf, tmp_path / 'checked'))
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert refused == _ids_libpetab_finds_clashing(out / 'problem.yaml')


def _lint_errors(problem_yaml):
    """The error messages of libpetab-python's default lint for a written problem."""
    pytest.importorskip('petab.v2.lint')
    from petab.v2 import Problem
    results = Problem.from_yaml(str(problem_yaml)).validate()
    return [issue.message for issue in results if type(issue).__name__ == 'ValidationError']




_LINT_CHANGED_ON_MAIN_BY_1099 = (
    "Changed on main by #1099 (#1095), not by this pull request: main's parameters-block reader "
    "reads this line's parameter as k_deg, as BNG2.pl does, and libpetab-python 0.11.0's BNGL "
    "reader does not, so the export writes k_deg as a parameter to estimate and libpetab-python's "
    "lint reports it as an extraneous parameter. At main 50e61336 the two readers agreed.")


@pytest.mark.parametrize('line', [
    pytest.param('    k_deg 2.0 ', id='no label'),
    pytest.param('    lab: k_deg 2.0 ', id='lab: k_deg'),
    pytest.param('    1 k_deg 2.0 ', id='1 k_deg'),
    pytest.param('    lab : k_deg 2.0 ', id='lab : k_deg',
                 marks=_changed_on_main(_LINT_CHANGED_ON_MAIN_BY_1099)),
    pytest.param('    _l: k_deg 2.0 ', id='_l: k_deg',
                 marks=_changed_on_main(_LINT_CHANGED_ON_MAIN_BY_1099)),
    pytest.param('    1 lab: k_deg 2.0 ', id='1 lab: k_deg',
                 marks=_changed_on_main(_LINT_CHANGED_ON_MAIN_BY_1099)),
])
def test_an_exported_job_with_its_fitted_parameter_on_a_labelled_line_passes_lint(
        line, tmp_path):
    # The export either writes a problem libpetab-python's lint accepts or refuses the job.
    conf = _washed(tmp_path, 'washout', _K_DEG, line)
    try:
        out = export_job(conf, tmp_path / 'out')
    except PybnfError:
        return
    assert _lint_errors(Path(out) / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# SBML: a prefixed id and a constraint's message against libsbml
# ---------------------------------------------------------------------------

def _namespace(level, version):
    if level == 3:
        return f'http://www.sbml.org/sbml/level3/version{version}/core'
    return 'http://www.sbml.org/sbml/level2' + ('' if version == 1 else f'/version{version}')


def _prefixed(level, version, body, declarations=''):
    return (f'<?xml version="1.0" encoding="UTF-8"?>\n<s:sbml xmlns:s="'
            f'{_namespace(level, version)}" {declarations} level="{level}" '
            f'version="{version}">{body}</s:sbml>')


def _plain(level, version, body, declarations=''):
    return (f'<?xml version="1.0" encoding="UTF-8"?>\n<sbml xmlns="{_namespace(level, version)}" '
            f'{declarations} level="{level}" version="{version}">{body}</sbml>')


def _ids_libsbml_finds(text):
    """Every attribute value of ``text`` that ``Model.getElementBySId`` finds an element for."""
    libsbml = pytest.importorskip('libsbml')
    model = libsbml.readSBMLFromString(text).getModel()
    assert model is not None
    values = set(re.findall(r'="([^"]+)"', text))
    return {v for v in values if model.getElementBySId(v) is not None}


def _libsbml_errors(text):
    libsbml = pytest.importorskip('libsbml')
    document = libsbml.readSBMLFromString(text)
    document.setConsistencyChecks(libsbml.LIBSBML_CAT_UNITS_CONSISTENCY, False)
    document.checkConsistency()
    return (document.getNumErrors(libsbml.LIBSBML_SEV_ERROR)
            + document.getNumErrors(libsbml.LIBSBML_SEV_FATAL))


def _constant(level):
    return ' constant="true"' if level == 3 else ''


def _one_parameter(level, attributes):
    return (f'<s:model id="m"><s:listOfParameters><s:parameter {attributes} value="1"'
            f'{_constant(level)}/></s:listOfParameters></s:model>')


def _constraint(message_attributes):
    return (f'<listOfConstraints><constraint><math {MATH}><apply><gt/><ci>k</ci><cn>0</cn>'
            f'</apply></math><message {message_attributes}><p '
            f'xmlns="http://www.w3.org/1999/xhtml" id="inp">k must be positive</p></message>'
            f'</constraint></listOfConstraints>')


def _with_constraint(level, version, message_attributes, constraint_attributes=''):
    constraint = _constraint(message_attributes).replace(
        '<constraint>', f'<constraint {constraint_attributes}>')
    return _plain(level, version,
                  f'<model id="m"><listOfParameters><parameter id="k" value="1"'
                  f'{_constant(level)}/></listOfParameters>{constraint}</model>')


_LEVELS = ((2, 1), (2, 2), (2, 3), (2, 4), (2, 5), (3, 1), (3, 2))
SBML_DOCUMENTS = {}
for _l, _v in _LEVELS:
    SBML_DOCUMENTS[f'level {_l} version {_v}, a prefixed id'] = _prefixed(
        _l, _v, _one_parameter(_l, 's:id="pk"'))
    SBML_DOCUMENTS[f'level {_l} version {_v}, an id and then a prefixed id'] = _prefixed(
        _l, _v, _one_parameter(_l, 'id="plain" s:id="pk"'))
    SBML_DOCUMENTS[f'level {_l} version {_v}, a prefix bound to the default namespace'] = _plain(
        _l, _v, f'<model id="m"><listOfParameters><parameter s:id="pk" value="1"'
                f'{_constant(_l)}/></listOfParameters></model>',
        f'xmlns:s="{_namespace(_l, _v)}"')
    SBML_DOCUMENTS[f'level {_l} version {_v}, prefixed name and metaid, prefixed model id'] = (
        _prefixed(_l, _v, f'<s:model s:id="mm"><s:listOfParameters><s:parameter id="k" '
                          f's:name="nm" s:metaid="meta1" value="1"{_constant(_l)}/>'
                          f'</s:listOfParameters></s:model>'))
    SBML_DOCUMENTS[f'level {_l} version {_v}, prefixed ids the search leaves out'] = _prefixed(
        _l, _v,
        '<s:model id="m"><s:listOfUnitDefinitions><s:unitDefinition s:id="ud"><s:listOfUnits>'
        '<s:unit kind="second"' + (' exponent="1" scale="0" multiplier="1"' if _l == 3 else '')
        + '/></s:listOfUnits></s:unitDefinition></s:listOfUnitDefinitions><s:listOfParameters>'
        f'<s:parameter s:id="k" value="1"{_constant(_l)}/></s:listOfParameters>'
        '<s:listOfReactions><s:reaction s:id="rx"' + (' reversible="false"' if _l == 3 else '')
        + f'><s:kineticLaw><math {MATH}><ci>k</ci></math>'
        + ('<s:listOfLocalParameters><s:localParameter s:id="loc" value="1"/>'
           '</s:listOfLocalParameters>' if _l == 3 else
           '<s:listOfParameters><s:parameter s:id="loc" value="1"/></s:listOfParameters>')
        + '</s:kineticLaw></s:reaction></s:listOfReactions></s:model>')
    if (_l, _v) != (2, 1):   # Level 2 Version 1 has no constraints
        SBML_DOCUMENTS[f'level {_l} version {_v}, an id on a constraint message'] = (
            _with_constraint(_l, _v, 'id="msg"'))
SBML_DOCUMENTS['level 3 version 2, an id on a constraint and on its message'] = (
    _with_constraint(3, 2, 'id="msg"', 'id="con"'))
SBML_DOCUMENTS['level 3 version 2, a parameter list inside a constraint message'] = _plain(
    3, 2, f'<model id="m"><listOfParameters><parameter id="k" value="1" constant="true"/>'
          f'</listOfParameters><listOfConstraints><constraint><math {MATH}><true/></math>'
          f'<message><listOfParameters><parameter id="inmsg" value="1" constant="true"/>'
          f'</listOfParameters></message></constraint></listOfConstraints></model>')

SBML_DISAGREEMENTS = {
    f'level {_l} version {_v}, a prefixed id and then an id': _prefixed(
        _l, _v, _one_parameter(_l, 's:id="pk" id="plain"'))
    for _l, _v in ((2, 1), (3, 1))}


# The documents whose comparison has no oracle on a libsbml older than 5.22.0 (#1126).
_SKIPS_ON_AN_OLD_LIBSBML = {
    name: skip_if_libsbml_misses_l3v2_prefixed_ids
    for name in ('level 3 version 2, a prefixed id',
                 'level 3 version 2, a prefix bound to the default namespace',
                 'level 3 version 2, prefixed ids the search leaves out')}
assert set(_SKIPS_ON_AN_OLD_LIBSBML) <= set(SBML_DOCUMENTS)


@pytest.mark.parametrize('text', [
    pytest.param(text, id=name, marks=_SKIPS_ON_AN_OLD_LIBSBML.get(name, ()))
    for name, text in SBML_DOCUMENTS.items()]
    + [pytest.param(text, id=name) for name, text in SBML_DISAGREEMENTS.items()])
def test_sbml_ids_with_a_prefix_or_on_a_message_are_the_ids_libsbml_finds(text):
    assert set(sbml_reader.entity_ids(text)) == _ids_libsbml_finds(text)


@pytest.mark.parametrize('name', sorted(SBML_DISAGREEMENTS))
def test_libsbml_reads_the_two_id_documents_without_an_error(name):
    # The disagreement above is on documents libsbml itself takes as valid.
    assert _libsbml_errors(SBML_DISAGREEMENTS[name]) == 0


# ---------------------------------------------------------------------------
# The refusal message: a dose is named only if experiments.tsv has it from the scan
# ---------------------------------------------------------------------------

def _rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def _scan_job(tmp_path, files, preequilibrated, time_course=None):
    """A job with the dose-response ``dr`` over the data ``files`` (name -> doses), and, when
    ``time_course`` is given, a time course of that name that applies a condition, beside a
    model parameter of that name."""
    job = tmp_path / 'job'
    if not job.exists():
        shutil.copytree(PROTOCOLS, job, ignore=shutil.ignore_patterns('output*'))
        for n, (name, doses) in enumerate(files.items()):
            (job / name).write_text('# k_prod\tA_tot\n' + ''.join(
                f'{dose}\t{100 * n + j}\n' for j, dose in enumerate(doses)))
    scan = 'experiment: dr, ' + (
        'preequilibrate: on, type: parameter_scan, ' if preequilibrated else '')
    lines = ['condition: on, perturbations: Stimulus_isOn = 1',
             'condition: off, perturbations: Stimulus_isOn = 0',
             scan + 'data: ' + ', '.join(files)]
    model = job / 'inducible_gene.bngl'
    text = (PROTOCOLS / 'inducible_gene.bngl').read_text()
    if time_course:
        lines.append(f'experiment: {time_course}, condition: off, data: washout.exp')
        assert text.count('begin parameters') == 1
        text = text.replace('begin parameters', f'begin parameters\n    {time_course} 1')
    model.write_text(text)
    conf = job / ('x.conf' if time_course is None else 'beside.conf')
    conf.write_text(_HEAD + '\n'.join(lines) + '\nuniform_var = k_deg  0.1  10.0\n')
    return conf


SCANS = {
    # name -> (data files, the number of distinct doses, counted by hand)
    'one file': ({'a.exp': (1, 2, 4, 8, 16)}, 5),
    'two replicates with different doses': ({'a.exp': (1, 2, 4), 'b.exp': (2, 4, 8, 16)}, 5),
    'a dose measured twice in one file': ({'a.exp': (1, 2, 2, 4, 8, 16)}, 5),
    'two replicates of the same doses': ({'a.exp': (1, 2, 4), 'b.exp': (4, 2, 1)}, 3),
    'one dose': ({'a.exp': (3,)}, 1),
    'eleven doses': ({'a.exp': tuple(range(1, 12))}, 11),
}


@pytest.mark.parametrize('preequilibrated', [False, True], ids=['plain', 'pre-equilibrated'])
@pytest.mark.parametrize('name', sorted(SCANS))
def test_refusal_names_a_dose_only_when_the_scan_writes_that_experiment(
        name, preequilibrated, tmp_path):
    files, distinct = SCANS[name]
    # The ids the scan writes, from experiments.tsv of the job with the scan alone.
    out = export_job(_scan_job(tmp_path, files, preequilibrated), tmp_path / 'alone')
    written = {r['experimentId'] for r in _rows(Path(out) / 'experiments.tsv')}
    assert written == {f'dr_{i}' for i in range(distinct)}
    rows = sum(len(doses) for doses in files.values())
    for i in sorted({0, distinct - 1, distinct, rows, 10 * distinct}):
        for index in {str(i), f'0{i}'}:
            course = f'dr_{index}'
            conf = _scan_job(tmp_path, files, preequilibrated, time_course=course)
            message = _refusal_or_none(conf, tmp_path / f'refused_{index}')
            assert message is not None and course in _refused_ids(message)
            named = f"dose {index} of experiment 'dr'" in message
            assert named is (course in written), (course, message)
            assert f"the experimentId of experiment '{course}'" in message


def test_refusal_of_an_id_that_ends_in_a_very_long_number_is_still_a_refusal(tmp_path):
    course = 'dr_' + '1' * 4301
    conf = _scan_job(tmp_path, {'a.exp': (1, 2, 4)}, False, time_course=course)
    message = _refusal_or_none(conf, tmp_path / 'out')
    assert message is not None and course in _refused_ids(message)
    assert "of experiment 'dr'" not in message


def test_refusal_calls_a_parameter_a_surrogate_when_the_exporter_wrote_it(tmp_path, monkeypatch):
    # Oracle: the conf and parameters.tsv. The conf fits k_deg alone, and the condition 'slow'
    # sets it, so parameters.tsv of the unchecked export has the one row k_deg__REF, a name no
    # free parameter of the conf has: the exporter wrote it for k_deg. The experiment of that
    # name is the clash.
    job = _copy(PROTOCOLS, tmp_path)
    (job / 'x.conf').write_text(
        _HEAD + 'condition: slow, perturbations: k_deg * 0.5\n'
        'experiment: k_deg__REF, condition: slow, data: washout.exp\n'
        'uniform_var = k_deg  0.1  10.0\n')
    out = _export_unchecked(job / 'x.conf', tmp_path / 'unchecked', monkeypatch)
    assert {r['parameterId'] for r in _rows(Path(out) / 'parameters.tsv')} == {'k_deg__REF'}
    message = _refusal_or_none(job / 'x.conf', tmp_path / 'out')
    assert message is not None and _refused_ids(message) == {'k_deg__REF'}
    assert "the parameterId the exporter writes for fit parameter 'k_deg'" in message
    assert "free parameter 'k_deg__REF'" not in message
