"""Second-round reviewer tests for the unique-id refusal of the PEtab v2 export (#1084, d9f40ed4).

Written by a reviewer who did not write the change. No expected value comes from PyBNF's own
output. The oracles:

1. **libsbml's ``Model.getElementBySId``** (the lookup libpetab-python's ``SbmlModel`` uses) for
   which ids of an SBML document are model entities, on hand-written documents at every Level
   and Version libsbml reads with ids (Level 2 Versions 1-5, Level 3 Versions 1-2), and
   **libsbml's own error log** for whether it takes a document as valid.
2. **BNG2.pl** (``writeXML``, no network generation) for the functions a BNGL ``begin
   functions`` line declares. These tests skip without ``BNGPATH``.
3. **libpetab-python 0.11.0's ``CheckGloballyUniqueIds``**, run on the problem the exporter
   writes with its own check turned off, for the ids a job must be refused for. These tests
   skip on a libpetab-python without the check.
4. **The written TSV files, read by hand**: each experiment's data file carries values no
   other file has, and each condition a value no other condition has, so the rows of
   ``measurements.tsv`` and ``conditions.tsv`` say which experiment, dose or condition of the
   job wrote an id. The refusal message must name exactly those.
5. **The conf text** for what a free parameter is called.

As written, a test that failed at d9f40ed4 was ``xfail(strict=False,
raises=AssertionError)`` with the finding in its reason.

Adapted by the author after the fixes for this review, with nothing else changed: the tests of
the findings the fixes answer (a constraint's message id, a prefixed id attribute, the label
forms, a dose the scan does not write, a free parameter named with the surrogate marker) lose
their ``xfail``. The three the fixes leave as documented limits (an id on an element that may not
carry one at the document's Level and Version, a Level 2 layout annotation, and a function line
libpetab-python reads differently from BNG2.pl) keep theirs, now ``strict``, each reason saying
where the limit is documented.

Adapted again by the author after the seventh commit, which reads no function on a function line
with a line label or an index, as libpetab-python 0.11.0's BNGL reader does: the cases of ``test_bngl_function_names_are_the_ones_bng_reads`` on such a line, whose oracle is BNG2.pl, become strict ``xfail``; the two jobs of ``test_refusals_agree_with_libpetab_round_2`` that were strict ``xfail`` because libpetab-python reads no function there lose it, now that the export agrees with libpetab-python.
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

from pybnf.petab import export as export_module
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

from ._libsbml_ids import skip_if_libsbml_misses_l3v2_rule_ids

bngl_reader = import_module('pybnf.petab._bngl')
sbml_reader = import_module('pybnf.petab._sbml')

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
INTEROP = EXAMPLES / 'tutorial' / '11_interop'
_REAL_CHECK = export_module._refuse_ids_that_are_not_unique
_REAL_READ = export_module._read_experiments
MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'


def _limit(reason):
    return pytest.mark.xfail(strict=True, raises=AssertionError, reason=reason)


_DOCUMENTED = ' Documented limit: the comment above _NOT_SEARCHED in pybnf/petab/_sbml.py.'
_READ_AS_LIBPETAB = (
    "Changed by the author (#1084, seventh commit): a function line with a line label or "
    "an index declares no function to the PEtab layer, as libpetab-python 0.11.0's BNGL "
    "reader reads it: a data column or an inlined function naming it is refused. "
    "BNG2.pl reads the function after the label. Documented in docs/petab.rst, the "
    "ADR-0028 addendum and the changelog fragment for #1084.")
_DOCUMENTED_BNGL = (' Documented: docs/petab.rst ("Exporting a PyBNF job"), the ADR-0028 '
                    'addendum and the changelog fragment for #1084.')


# ---------------------------------------------------------------------------
# SBML: the reader against libsbml
# ---------------------------------------------------------------------------

def _namespace(level, version):
    if level == 3:
        return f'http://www.sbml.org/sbml/level3/version{version}/core'
    return 'http://www.sbml.org/sbml/level2' + ('' if version == 1 else f'/version{version}')


def _doc(body, level=3, version=2, declarations=''):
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


_SPECIES3 = ('<species id="A" compartment="c" initialAmount="1" hasOnlySubstanceUnits="false" '
             'boundaryCondition="false" constant="false"/>')
_CORE3 = ('<listOfCompartments><compartment id="c" size="1" constant="true"/>'
          f'</listOfCompartments><listOfSpecies>{_SPECIES3}</listOfSpecies>'
          '<listOfParameters><parameter id="k" value="1" constant="true"/></listOfParameters>')


def _level2(version):
    """A Level 2 document with an id on each element that has one at that Version."""
    reference = ('<speciesReference species="A"/>' if version == 1
                 else '<speciesReference id="sr" species="A"/>')
    modifier = ('<modifierSpeciesReference species="A"/>' if version == 1
                else '<modifierSpeciesReference id="msr" species="A"/>')
    types = '' if version == 1 else (
        '<listOfCompartmentTypes><compartmentType id="ct"/></listOfCompartmentTypes>'
        '<listOfSpeciesTypes><speciesType id="st"/></listOfSpeciesTypes>')
    return _doc(
        f'<model id="m"><listOfFunctionDefinitions><functionDefinition id="fd"><math {MATH}>'
        f'<lambda><bvar><ci>x</ci></bvar><ci>x</ci></lambda></math></functionDefinition>'
        f'</listOfFunctionDefinitions><listOfUnitDefinitions><unitDefinition id="ud">'
        f'<listOfUnits><unit kind="second"/></listOfUnits></unitDefinition>'
        f'</listOfUnitDefinitions>{types}<listOfCompartments><compartment id="c" size="1"/>'
        f'</listOfCompartments><listOfSpecies><species id="A" compartment="c" '
        f'initialAmount="1"/></listOfSpecies><listOfParameters><parameter id="k" value="1" constant="false"/>'
        f'</listOfParameters><listOfReactions><reaction id="rx"><listOfReactants>{reference}'
        f'</listOfReactants><listOfModifiers>{modifier}</listOfModifiers><kineticLaw>'
        f'<math {MATH}><apply><times/><ci>k</ci><ci>A</ci><ci>loc</ci></apply></math>'
        f'<listOfParameters><parameter id="loc" value="1"/></listOfParameters></kineticLaw>'
        f'</reaction></listOfReactions><listOfEvents><event id="ev"><trigger><math {MATH}>'
        f'<apply><gt/><ci>A</ci><cn>5</cn></apply></math></trigger><listOfEventAssignments>'
        f'<eventAssignment variable="k"><math {MATH}><cn>1</cn></math></eventAssignment>'
        f'</listOfEventAssignments></event></listOfEvents></model>', 2, version)


def _reaction3(law='', reactants=''):
    return (f'<listOfReactions><reaction id="rx" reversible="false"><listOfReactants '
            f'{reactants}><speciesReference id="sr" species="A" stoichiometry="1" '
            f'constant="true"/></listOfReactants><kineticLaw {law}><math {MATH}><apply><times/>'
            f'<ci>k</ci><ci>A</ci></apply></math><listOfLocalParameters id="lolp">'
            f'<localParameter id="loc" value="1"/></listOfLocalParameters></kineticLaw>'
            f'</reaction></listOfReactions>')


_EVENT3 = (f'<listOfEvents id="loe"><event id="ev" useValuesFromTriggerTime="true"><trigger '
           f'id="trg" initialValue="true" persistent="true"><math {MATH}><true/></math>'
           f'</trigger><priority id="pri"><math {MATH}><cn>1</cn></math></priority><delay '
           f'id="dly"><math {MATH}><cn>1</cn></math></delay><listOfEventAssignments id="loea">'
           f'<eventAssignment id="ea" variable="k"><math {MATH}><cn>1</cn></math>'
           f'</eventAssignment></listOfEventAssignments></event></listOfEvents>')
_UNITS3 = ('<listOfUnitDefinitions id="loud"><unitDefinition id="ud"><listOfUnits id="lou">'
           '<unit id="un" kind="second" exponent="1" scale="0" multiplier="1"/></listOfUnits>'
           '</unitDefinition></listOfUnitDefinitions>')
_CONSTRAINT = (f'<listOfConstraints><constraint><math {MATH}><apply><gt/><ci>k</ci><cn>0</cn>'
               f'</apply></math><message id="msg"><p xmlns="http://www.w3.org/1999/xhtml">'
               f'k must be positive</p></message></constraint></listOfConstraints>')
_L2_LAYOUT = ('<annotation><listOfLayouts xmlns="http://projects.eml.org/bcb/sbml/level2">'
              '<layout id="lay2"><dimensions width="1" height="1"/><listOfSpeciesGlyphs>'
              '<speciesGlyph id="sg2" species="A"><boundingBox><position x="0" y="0"/>'
              '<dimensions width="1" height="1"/></boundingBox></speciesGlyph>'
              '</listOfSpeciesGlyphs></layout></listOfLayouts></annotation>')

SBML_DOCUMENTS = {
    **{f'level 2 version {v}': _level2(v) for v in (1, 2, 3, 4, 5)},
    'level 3 version 1, the ids that Version has': _doc(
        f'<model id="m">{_CORE3}{_reaction3()}</model>'.replace(' id="lolp"', ''), 3, 1),
    'level 3 version 2, ids on lists, kinetic law, units and event parts': _doc(
        f'<model id="m">{_UNITS3}'
        + _CORE3.replace('<listOfSpecies>', '<listOfSpecies id="los">')
                .replace('<listOfParameters>', '<listOfParameters id="lop">')
        + _reaction3('id="klaw"', 'id="lor"') + _EVENT3 + '</model>'),
    'ids in a comment, a processing instruction, CDATA, notes and an annotation': _doc(
        f'<model id="m"><!-- <parameter id="incomment" value="1"/> --><?pi id="inpi"?>'
        f'<notes><body xmlns="http://www.w3.org/1999/xhtml"><p id="innotes">'
        f'<![CDATA[<parameter id="incdata"/>]]></p></body></notes><annotation>'
        f'<x:y xmlns:x="urn:x" id="inannotation"/></annotation>{_CORE3}</model>'),
    'ids on MathML elements': _doc(
        f'<model id="m">{_CORE3}<listOfRules><rateRule variable="A"><math {MATH} id="mathid">'
        f'<apply id="applyid"><times/><ci id="ciid">k</ci><cn id="cnid">2</cn></apply></math>'
        f'</rateRule></listOfRules></model>'),
    'a namespace prefix on every element': (
        '<?xml version="1.0" encoding="UTF-8"?>\n<s:sbml xmlns:s="' + _namespace(3, 2)
        + '" level="3" version="2"><s:model id="m"><s:listOfParameters id="lop"><s:parameter '
        'id="k" value="1" constant="true"/></s:listOfParameters><s:listOfReactions><s:reaction '
        'id="rx" reversible="false"><s:kineticLaw id="klaw"><s:listOfLocalParameters id="lolp">'
        '<s:localParameter id="loc" value="1"/></s:listOfLocalParameters></s:kineticLaw>'
        '</s:reaction></s:listOfReactions></s:model></s:sbml>'),
    'reactions before parameters, species and compartments': _doc(
        f'<model id="m">{_reaction3()}<listOfParameters><parameter id="k" value="1" '
        f'constant="true"/></listOfParameters><listOfSpecies>{_SPECIES3}</listOfSpecies>'
        f'<listOfCompartments><compartment id="c" size="1" constant="true"/>'
        f'</listOfCompartments></model>'),
    'a name and a metaid are not ids': _doc(
        '<model id="m" name="mname"><listOfParameters><parameter id="k" name="kname" '
        'metaid="kmeta" value="1" constant="true"/></listOfParameters></model>'),
}

_ID_NOT_AN_ATTRIBUTE_THERE = (
    "FINDING (low): entity_ids counts an 'id' written on an element that has no id attribute at "
    "the document's Level and Version (a kineticLaw or listOfReactants before Level 3 Version "
    "2, a speciesReference at Level 2 Version 1). libsbml does not read that attribute (it "
    "logs a schema error), so getElementBySId does not find it; libpetab-python reports no id "
    "clash, only 'Model is invalid'. The exporter refuses the job for an id clash. main "
    "50e61336 exports it.")
_L2_LAYOUT_ANNOTATION = (
    "FINDING (low): libsbml reads a Level 2 layout annotation into its layout plugin, and "
    "getElementBySId finds the ids in it; entity_ids skips every <annotation>, and its comment "
    "says nothing inside one is found. The exporter writes a problem libpetab-python 0.11.0 "
    "refuses, as main 50e61336 does. The stated package limit names Level 3 packages only.")

SBML_DOCUMENTS.update({
    'level 3 version 2, an id on a constraint message':
        _doc(f'<model id="m">{_CORE3}{_CONSTRAINT}</model>', 3, 2),
    'level 3 version 1, an id on a constraint message':
        _doc(f'<model id="m">{_CORE3}{_CONSTRAINT}</model>', 3, 1),
    'level 3 version 1, a prefixed id attribute':
        '<?xml version="1.0" encoding="UTF-8"?>\n<s:sbml xmlns:s="' + _namespace(3, 1)
        + '" level="3" version="1"><s:model id="m"><s:listOfParameters><s:parameter s:id="pk" '
        'value="1" constant="true"/></s:listOfParameters></s:model></s:sbml>',
})

SBML_DISAGREEMENTS = {
    'level 3 version 1, an id on a kineticLaw and a listOfReactants': (
        _doc(f'<model id="m">{_CORE3}{_reaction3("id=\'klaw\'", "id=\'lor\'")}</model>'
             .replace(' id="lolp"', ''), 3, 1), _ID_NOT_AN_ATTRIBUTE_THERE),
    'level 2 version 4, an id on a kineticLaw': (
        _level2(4).replace('<kineticLaw>', '<kineticLaw id="klaw">'),
        _ID_NOT_AN_ATTRIBUTE_THERE),
    'level 2 version 1, an id on a speciesReference': (
        _level2(1).replace('<speciesReference species="A"/>',
                           '<speciesReference id="srid" species="A"/>'),
        _ID_NOT_AN_ATTRIBUTE_THERE),
    'level 2 version 4, a layout annotation': (
        _level2(4).replace('<model id="m">', '<model id="m">' + _L2_LAYOUT),
        _L2_LAYOUT_ANNOTATION),
}


# The documents whose comparison has no oracle on a libsbml older than 5.22.0 (#1126).
_SKIPS_ON_AN_OLD_LIBSBML = {
    'level 3 version 2, ids on lists, kinetic law, units and event parts':
        skip_if_libsbml_misses_l3v2_rule_ids,
}
assert set(_SKIPS_ON_AN_OLD_LIBSBML) <= set(SBML_DOCUMENTS)


@pytest.mark.parametrize(
    'text',
    [pytest.param(text, id=name, marks=_SKIPS_ON_AN_OLD_LIBSBML.get(name, ()))
     for name, text in SBML_DOCUMENTS.items()]
    + [pytest.param(text, id=name, marks=_limit(reason + _DOCUMENTED))
       for name, (text, reason) in SBML_DISAGREEMENTS.items()])
def test_sbml_entities_are_the_ids_libsbml_finds(text):
    assert set(sbml_reader.entity_ids(text)) == _ids_libsbml_finds(text)


@pytest.mark.parametrize('name', ['level 3 version 2, an id on a constraint message',
                                  'level 3 version 1, an id on a constraint message',
                                  'level 3 version 1, a prefixed id attribute',
                                  'level 2 version 4, a layout annotation'])
def test_libsbml_reads_these_disagreeing_documents_without_an_error(name):
    # The documents of the findings above that libsbml itself takes as valid (three of them
    # agree since the fixes and are in SBML_DOCUMENTS).
    documents = {**SBML_DOCUMENTS, **{n: d for n, (d, _reason) in SBML_DISAGREEMENTS.items()}}
    assert _libsbml_errors(documents[name]) == 0


def _package_documents():
    fbc = ('xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" '
           'fbc:required="false"')
    groups = ('xmlns:groups="http://www.sbml.org/sbml/level3/version1/groups/version1" '
              'groups:required="false"')
    qual = ('xmlns:qual="http://www.sbml.org/sbml/level3/version1/qual/version1" '
            'qual:required="true"')
    comp = ('xmlns:comp="http://www.sbml.org/sbml/level3/version1/comp/version1" '
            'comp:required="true"')
    unknown = 'xmlns:zz="http://example.org/sbml/level3/version1/zz/version1" zz:required="false"'
    definition = ('<comp:listOfModelDefinitions><comp:modelDefinition id="subdef">'
                  '<listOfParameters><parameter id="subp" value="1" constant="true"/>'
                  '</listOfParameters></comp:modelDefinition></comp:listOfModelDefinitions>')
    documents = {}
    for v in (1, 2):
        documents[f'fbc, level 3 version {v}'] = _doc(
            f'<model id="m" fbc:strict="false">{_CORE3}<fbc:listOfObjectives '
            f'fbc:activeObjective="obj"><fbc:objective fbc:id="obj" fbc:type="maximize"/>'
            f'</fbc:listOfObjectives><fbc:listOfGeneProducts><fbc:geneProduct id="gpu" '
            f'fbc:label="b1"/></fbc:listOfGeneProducts></model>', 3, v, fbc)
        documents[f'groups, level 3 version {v}'] = _doc(
            f'<model id="m">{_CORE3}<groups:listOfGroups><groups:group groups:id="grp" '
            f'groups:kind="collection"><groups:listOfMembers><groups:member groups:id="mem" '
            f'groups:idRef="A"/></groups:listOfMembers></groups:group></groups:listOfGroups>'
            f'</model>', 3, v, groups)
        documents[f'qual, level 3 version {v}'] = _doc(
            f'<model id="m">{_CORE3}<qual:listOfQualitativeSpecies><qual:qualitativeSpecies '
            f'qual:id="qs" qual:compartment="c" qual:constant="false"/>'
            f'</qual:listOfQualitativeSpecies></model>', 3, v, qual)
        documents[f'comp, a model definition before the model, level 3 version {v}'] = _doc(
            f'{definition}<model id="m">{_CORE3}<comp:listOfSubmodels><comp:submodel '
            f'comp:id="sub1" comp:modelRef="subdef"/></comp:listOfSubmodels></model>', 3, v, comp)
        documents[f'comp, a model definition after the model, level 3 version {v}'] = _doc(
            f'<model id="m">{_CORE3}<comp:listOfSubmodels><comp:submodel comp:id="sub1" '
            f'comp:modelRef="subdef"/></comp:listOfSubmodels></model>{definition}', 3, v, comp)
        documents[f'core elements inside an unknown package element, version {v}'] = _doc(
            f'<model id="m">{_CORE3}<zz:thing zz:id="zzid" id="zzid2"><listOfParameters>'
            f'<parameter id="inzz" value="1" constant="true"/></listOfParameters></zz:thing>'
            f'</model>', 3, v, unknown)
    return documents


@pytest.mark.parametrize('name', sorted(_package_documents()))
def test_a_model_with_a_package_gives_no_id_libsbml_does_not_find(name):
    # The stated limit is that package ids are not read, so a clash with one is missed. It
    # must not go the other way: nothing the reader counts may be an id libsbml does not find,
    # and the core ids beside the package elements must all still be read.
    text = _package_documents()[name]
    read = set(sbml_reader.entity_ids(text))
    assert read <= _ids_libsbml_finds(text)
    assert {'A', 'c', 'k'} <= read


# ---------------------------------------------------------------------------
# BNGL: a function line against BNG2.pl
# ---------------------------------------------------------------------------

_FUNCTION_LINE = '    prod_rate()  k_prod * Stimulus_isOn'


def _functions_bng_reads(text, work):
    bngpath = os.environ.get('BNGPATH')
    if not bngpath or not (Path(bngpath) / 'BNG2.pl').exists():
        pytest.skip('needs BNG2.pl (BNGPATH)')
    work.mkdir(parents=True, exist_ok=True)
    (work / 'm.bngl').write_text(text + '\nwriteXML()\n')
    done = subprocess.run(['perl', str(Path(bngpath) / 'BNG2.pl'), 'm.bngl'], cwd=work,
                          capture_output=True, text=True)
    assert done.returncode == 0 and (work / 'm.xml').exists(), done.stdout[-400:]
    root = ET.parse(work / 'm.xml').getroot()
    namespace = root.tag.split('}')[0] + '}'
    return {f.get('id') for f in root.iter(namespace + 'Function')}


def _gene_model(function_line):
    text = (PROTOCOLS / 'inducible_gene.bngl').read_text()
    assert text.count(_FUNCTION_LINE) == 1
    return text.replace(_FUNCTION_LINE, function_line)


@pytest.mark.parametrize('line', [
    '    prod_rate()  k_prod * Stimulus_isOn',
    '    prod_rate() = k_prod * Stimulus_isOn',
    '    prod_rate = k_prod * Stimulus_isOn',
    '    prod_rate k_prod * Stimulus_isOn',
    '    prod_rate ( ) = k_prod * Stimulus_isOn',
    '    prod_rate() = if(Stimulus_isOn>0, k_prod, 0)',
    '    prod_rate() = k_prod * \\\n         Stimulus_isOn',
    pytest.param('    lab: prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    lab: prod_rate()  k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    lab: prod_rate k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    lab:\tprod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    k_deg: prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    prod_rate: prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    1 prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    12   prod_rate()=k_prod*Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    prod_rate() = k_prod * Stimulus_isOn\n    lab: g2(x) = x + 1', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    lab : prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    _lab: prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
    pytest.param('    1 lab: prod_rate() = k_prod * Stimulus_isOn', marks=_limit(_READ_AS_LIBPETAB)),
])
def test_bngl_function_names_are_the_ones_bng_reads(line, tmp_path):
    text = _gene_model(line)
    expected = _functions_bng_reads(text, tmp_path / 'bng')
    assert set(bngl_reader.parse_model(text).function_names) == expected


# ---------------------------------------------------------------------------
# Jobs: the refusal against libpetab-python, and its message against the TSV files
# ---------------------------------------------------------------------------

_HEAD = '''output_dir = output/x
edition = 2
{models}
bngl_backend = bngsim
sbml_backend = bngsim
job_type = de
objective = sos
population_size = 12
max_iterations = 30
'''
_TIMES = (0, 0.5, 1, 1.5)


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


def _rows(path):
    if not Path(path).exists():
        return []
    with open(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def _copy(src, tmp_path):
    job = tmp_path / 'job'
    shutil.copytree(src, job, ignore=shutil.ignore_patterns('output*'))
    return job


def _washed(tmp_path, experiment, function_line=None, free='uniform_var = k_deg  0.1  10.0',
            objective=None):
    job = _copy(PROTOCOLS, tmp_path)
    head = _HEAD.format(models='model: inducible_gene.bngl')
    if objective:
        head = head.replace('objective = sos\n', objective + '\n')
    (job / 'x.conf').write_text(
        head + 'condition: stim_off, perturbations: Stimulus_isOn = 0\n'
        f'experiment: {experiment}, condition: stim_off, data: washout.exp\n{free}\n')
    if function_line is not None:
        (job / 'inducible_gene.bngl').write_text(_gene_model(function_line))
    return job / 'x.conf'


def _sbml_job(tmp_path, experiment, old, new):
    job = _copy(INTEROP, tmp_path)
    conf = job / 'fit_sbml.conf'
    line = 'experiment: timecourse, data: decay.exp'
    text = conf.read_text()
    assert text.count(line) == 1
    conf.write_text(text.replace(line, 'condition: fast, perturbations: k * 2\n'
                                       f'experiment: {experiment}, condition: fast, '
                                       f'data: decay.exp'))
    model = job / 'decay.xml'
    text = model.read_text()
    assert text.count(old) == 1
    model.write_text(text.replace(old, new))
    return conf


JOBS_AGAINST_LIBPETAB = {
    'SBML kineticLaw id at level 3 version 2': (
        lambda t: _sbml_job(t, 'klaw', '<kineticLaw>', '<kineticLaw id="klaw">'), None),
    'SBML constraint message id': (
        lambda t: _sbml_job(t, 'msg', '<listOfReactions>', _CONSTRAINT + '<listOfReactions>'),
        None),
    'BNGL unlabelled function, experiment named like it': (
        lambda t: _washed(t, 'prod_rate'), None),
    'BNGL labelled function, experiment named like the label': (
        lambda t: _washed(t, 'lab', '    lab: prod_rate() = k_prod * Stimulus_isOn'), None),
    'BNGL labelled function, experiment named like the function': (
        lambda t: _washed(t, 'prod_rate', '    lab: prod_rate() = k_prod * Stimulus_isOn'),
        None),
    'BNGL indexed function, experiment named like the function': (
        lambda t: _washed(t, 'prod_rate', '    1 prod_rate() = k_prod * Stimulus_isOn'),
        None),
    'BNGL label with a space before the colon, experiment named like the label': (
        lambda t: _washed(t, 'lab', '    lab : prod_rate() = k_prod * Stimulus_isOn'),
        None),
    'BNGL index and label, experiment named like the label': (
        lambda t: _washed(t, 'lab', '    1 lab: prod_rate() = k_prod * Stimulus_isOn'),
        None),
}


@pytest.mark.parametrize('name', [
    pytest.param(name, id=name, marks=[_limit(reason + _DOCUMENTED_BNGL)] if reason else [])
    for name, (_build, reason) in JOBS_AGAINST_LIBPETAB.items()])
def test_refusals_agree_with_libpetab_round_2(name, tmp_path, monkeypatch):
    _unique_ids_task()
    conf = JOBS_AGAINST_LIBPETAB[name][0](tmp_path)
    refused = _refused_ids(_refusal_or_none(conf, tmp_path / 'checked'))
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    assert refused == _ids_libpetab_finds_clashing(out / 'problem.yaml')


class _Job:
    """A job on copies of inducible_gene.bngl in which every row the export writes can be
    traced to the experiment, dose or condition that wrote it: experiment ``n`` measures
    ``1000 n + i`` (a time course) or ``1000 n + j`` at dose ``n + (j + 1) / 8`` of k_prod
    (a scan), and each condition is given its own value."""

    def __init__(self, tmp_path, experiments, conditions, models=('inducible_gene.bngl',)):
        self.job = _copy(PROTOCOLS, tmp_path)
        self.experiments, self.conditions, self.models = experiments, conditions, models
        source = (self.job / 'inducible_gene.bngl').read_text()
        for model in models[1:]:
            (self.job / model).write_text(source)
        self.measured, self.doses = {}, {}
        for n, e in enumerate(experiments, 1):
            if e['kind'] == 'tc':
                values = [1000 * n + i for i in range(len(_TIMES))]
                text = '# time\tA_tot\n' + ''.join(
                    f'{t}\t{v}\n' for t, v in zip(_TIMES, values))
                self.measured.update({float(v): ('experiment', e['name']) for v in values})
            else:
                doses = [n + (j + 1) / 8 for j in range(3)]
                text = '# k_prod\tA_tot\n' + ''.join(
                    f'{d}\t{1000 * n + j}\n' for j, d in enumerate(doses))
                self.measured.update({float(1000 * n + j): ('dose', e['name'], str(j))
                                      for j in range(3)})
                self.doses[e['name']] = doses
            (self.job / f'd_{n}.exp').write_text(text)
            e['file'] = f'd_{n}.exp'

    def conf(self, model_parameters=()):
        lines = [f"condition: {name}, " + (f"model: {model}, " if model else '')
                 + f"perturbations: {change}" for name, change, model in self.conditions]
        for e in self.experiments:
            line = f"experiment: {e['name']}"
            for key, label in (('model', 'model'), ('pre', 'preequilibrate'),
                               ('condition', 'condition')):
                if e.get(key):
                    line += f", {label}: {e[key]}"
            if e['kind'] == 'scan' and e.get('pre'):
                line += ', type: parameter_scan'
            lines.append(line + f", data: {e['file']}")
        conf = self.job / 'x.conf'
        conf.write_text(_HEAD.format(models='\n'.join(f'model: {m}' for m in self.models))
                        + '\n'.join(lines) + '\nuniform_var = k_deg  0.1  10.0\n')
        if model_parameters:
            for model in self.models:
                path = self.job / model
                text = path.read_text()
                assert text.count('begin parameters') == 1
                path.write_text(text.replace('begin parameters', 'begin parameters\n' + ''.join(
                    f'    {name} 1\n' for name in sorted(model_parameters))))
        return conf

    def writers(self, out):
        """``({experimentId: writers}, {conditionId: writers})`` read off the TSV files in
        ``out``; a writer is ('experiment', name), ('condition', name), ('dose', scan, i) or
        ('base',) for the condition that only re-pins fitted parameters."""
        experiment_writers, condition_writers = {}, {}
        for row in _rows(out / 'measurements.tsv'):
            if row.get('experimentId'):
                experiment_writers.setdefault(row['experimentId'], set()).add(
                    self.measured[float(row['measurement'])])
        targets = {}
        for row in _rows(out / 'conditions.tsv'):
            targets.setdefault(row['conditionId'], []).append(
                (row['targetId'], row['targetValue']))

        def sets(pairs, target, value):
            for t, v in pairs:
                try:
                    if t == target and float(v) == float(value):
                        return True
                except ValueError:
                    pass
            return False

        for condition_id, pairs in targets.items():
            found = set()
            for name, change, _model in self.conditions:
                if change != 'none' and sets(pairs, *[s.strip() for s in change.split('=')]):
                    found.add(('condition', name))
            for scan, doses in self.doses.items():
                found |= {('dose', scan, str(j)) for j, dose in enumerate(doses)
                          if sets(pairs, 'k_prod', dose)}
            if not found and all(v.endswith('__REF') for _t, v in pairs):
                found.add(('base',))
            condition_writers[condition_id] = found
        return experiment_writers, condition_writers


def _writers_the_message_names(message):
    """``{id: {'experimentId': writers | None, 'conditionId': writers | None}}``."""
    body = message.split('but the export would use ', 1)[1].rsplit('. Rename one name', 1)[0]
    named = {}
    for part in re.finditer(r"(?:^|; )'([^']+)' for (.*?)(?=; '[^']+' for |$)", body):
        named[part[1]] = {}
        for role, kind in (('experimentId', 'experiment'), ('conditionId', 'condition')):
            said = re.search(rf"the {role} of (.*?)(?=, the |, an? | and the | and an? |$)",
                             part[2])
            if said is None:
                named[part[1]][role] = None
                continue
            writers = {('base',)} if said[1].startswith('the base condition') else set()
            writers |= {('dose', d[2], d[1])
                        for d in re.finditer(r"dose (\d+) of experiment '([^']+)'", said[1])}
            rest = re.sub(r"dose \d+ of experiment '[^']+'", '', said[1])
            writers |= {(kind, d[1]) for d in re.finditer(rf"{kind} '([^']+)'", rest)}
            named[part[1]][role] = writers
    return named


def _tc(name, **fields):
    return dict(name=name, kind='tc', **fields)


def _scan(name, **fields):
    return dict(name=name, kind='scan', **fields)


_ON = ('on', 'Stimulus_isOn = 1', None)
_OFF = ('off', 'Stimulus_isOn = 0', None)
_SLOW = ('slow', 'k_deg = 0.5', None)      # changes the fitted parameter
_NONE = ('nil', 'none', None)
_TWO = ('inducible_gene.bngl', 'gene2.bngl')

SHAPES = {
    'time course, plain and with a condition': ([_tc('a'), _tc('b', condition='off')], [_OFF]),
    'time course, a condition changes a fitted parameter':
        ([_tc('a'), _tc('b', condition='slow')], [_SLOW]),
    'time course with a none condition': (
        [_tc('a', condition='nil'), _tc('b', condition='off')], [_OFF, _NONE]),
    'time course with a none condition, fitted parameter changed elsewhere': (
        [_tc('a', condition='nil'), _tc('b', condition='slow')], [_SLOW, _NONE]),
    'pre-equilibration, wash-out': ([_tc('w', pre='on')], [_ON]),
    'pre-equilibration with a measured condition': (
        [_tc('w', pre='on', condition='off')], [_ON, _OFF]),
    'pre-equilibration under a none condition': (
        [_tc('w', pre='nil'), _tc('b', condition='off')], [_OFF, _NONE]),
    'pre-equilibration with a none measured condition': (
        [_tc('w', pre='on', condition='nil')], [_ON, _NONE]),
    'pre-equilibration that changes a fitted parameter': (
        [_tc('w', pre='slow'), _tc('a')], [_SLOW]),
    'pre-equilibration under none, fitted parameter changed elsewhere': (
        [_tc('w', pre='nil'), _tc('b', condition='slow')], [_SLOW, _NONE]),
    'dose-response': ([_scan('dr')], []),
    'dose-response, fitted parameter changed elsewhere': (
        [_scan('dr'), _tc('b', condition='slow'), _tc('a')], [_SLOW]),
    'pre-equilibrated dose-response': ([_scan('pdr', pre='on')], [_ON]),
    'pre-equilibrated dose-response with a wash': (
        [_scan('pdr', pre='on', condition='off')], [_ON, _OFF]),
    'pre-equilibrated dose-response under a none condition': (
        [_scan('pdr', pre='nil'), _tc('b', condition='off')], [_OFF, _NONE]),
    'pre-equilibrated dose-response with a none wash': (
        [_scan('pdr', pre='on', condition='nil')], [_ON, _NONE]),
    'pre-equilibrated dose-response that changes a fitted parameter': (
        [_scan('pdr', pre='slow'), _tc('a')], [_SLOW]),
    'a condition no experiment applies': (
        [_tc('b', condition='off')], [_OFF, ('unused', 'Stimulus_isOn = 0.25', None)]),
    'two scans, one named like a dose of the other': ([_scan('a'), _scan('a_1')], []),
    'one condition as pre-equilibration of one experiment and measured by another': (
        [_tc('p', pre='on', condition='off'), _tc('q', pre='off', condition='on')],
        [_ON, _OFF]),
    'experiments named like the conditions': (
        [_tc('off', condition='off'), _tc('on', pre='on')], [_ON, _OFF]),
    'two models': (
        [_tc('a', model=_TWO[0], condition='off'), _tc('b', model=_TWO[1], condition='off2'),
         _scan('dr', model=_TWO[1])],
        [('off', 'Stimulus_isOn = 0', _TWO[0]), ('off2', 'Stimulus_isOn = 0.5', _TWO[1])]),
    'two models, a condition on one changes a fitted parameter': (
        [_tc('a', model=_TWO[0]), _tc('b', model=_TWO[1], condition='slow2'),
         _scan('dr', model=_TWO[0])], [('slow2', 'k_deg = 0.5', _TWO[1])]),
}
SHAPES_WITH_A_FINDING = {
    'time course named like a dose past the last one': (
        [_scan('dr'), _tc('dr_7', condition='off')], [_OFF]),
    'time course named like a dose with a leading zero': (
        [_scan('dr'), _tc('dr_00', condition='off')], [_OFF]),
    'condition named like a dose past the last one': (
        [_scan('dr'), _tc('b', condition='dr_7')], [('dr_7', 'Stimulus_isOn = 0', None)]),
}


@pytest.mark.parametrize(
    'name',
    [pytest.param(name, id=name) for name in SHAPES]
    + [pytest.param(name, id=name) for name in SHAPES_WITH_A_FINDING])
def test_refusal_names_what_the_tsv_files_show_wrote_each_id(name, tmp_path, monkeypatch):
    experiments, conditions = {**SHAPES, **SHAPES_WITH_A_FINDING}[name]
    models = _TWO if any(e.get('model') for e in experiments) else _TWO[:1]
    job = _Job(tmp_path, [dict(e) for e in experiments], conditions, models)
    # The ids the job writes, from the TSV files of an export with the check turned off.
    first = _export_unchecked(job.conf(), tmp_path / 'first', monkeypatch)
    written = ({r['experimentId'] for r in _rows(first / 'experiments.tsv')}
               | {r['conditionId'] for r in _rows(first / 'conditions.tsv')})
    assert written
    # A model parameter named after each of them makes every one clash.
    conf = job.conf(model_parameters=written)
    message = _refusal_or_none(conf, tmp_path / 'checked')
    assert message is not None and _refused_ids(message) == written
    out = _export_unchecked(conf, tmp_path / 'unchecked', monkeypatch)
    experiment_writers, condition_writers = job.writers(out)
    assert set(experiment_writers) | set(condition_writers) == written
    named = _writers_the_message_names(message)
    assert {i: named[i]['experimentId'] for i in experiment_writers} == experiment_writers
    assert {i: named[i]['conditionId'] for i in condition_writers} == condition_writers


@pytest.mark.parametrize('name', sorted(SHAPES))
def test_experiments_are_read_again_only_to_refuse_and_read_the_same(name, tmp_path,
                                                                     monkeypatch, capsys):
    experiments, conditions = SHAPES[name]
    models = _TWO if any(e.get('model') for e in experiments) else _TWO[:1]
    job = _Job(tmp_path, [dict(e) for e in experiments], conditions, models)
    reads = []

    def recording(conf, conf_path, job_models):
        read = _REAL_READ(conf, conf_path, job_models)
        reads.append([(e['name'], e['condition'], e['unperturbed_condition'], e['model'],
                       e['type'], e['scan_time'], e['preequilibrate'], e['equil_t_end'],
                       tuple(e['data_files']),
                       tuple(d.data.tobytes() for d in e['datas'])) for e in read])
        return read

    monkeypatch.setattr(export_module, '_read_experiments', recording)
    assert _refusal_or_none(job.conf(), tmp_path / 'exported') is None
    assert len(reads) == 1
    first = tmp_path / 'exported'
    written = ({r['experimentId'] for r in _rows(first / 'experiments.tsv')}
               | {r['conditionId'] for r in _rows(first / 'conditions.tsv')})
    reads.clear()
    capsys.readouterr()
    assert _refusal_or_none(job.conf(model_parameters=written), tmp_path / 'refused')
    assert len(reads) == 2 and reads[0] == reads[1]
    printed = capsys.readouterr()
    assert printed.out == '' and printed.err == ''
    assert not list((tmp_path / 'refused').iterdir())


def test_refusal_does_not_call_a_free_parameter_named_with_the_marker_a_surrogate(tmp_path):
    conf = _washed(tmp_path, 'w__REF',
                   free='uniform_var = k_deg  0.1  10.0\nloguniform_var = w__REF 0.5 30',
                   objective='noise_model = normal, sigma = fit w__REF')
    message = _refusal_or_none(conf, tmp_path / 'out')
    assert message is not None and _refused_ids(message) == {'w__REF'}
    assert "fit parameter 'w'" not in message
