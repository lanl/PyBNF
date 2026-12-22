"""The PEtab v2 export refuses a job whose ids would not be unique across the problem (#1084).

PEtab v2 requires each condition, experiment, observable, model and placeholder id, each
mapping-table ``petabEntityId`` and each parameter id to be defined once in a problem and to
differ from every name the model declares; a parameter row for a model entity refers to that
entity, so it is the one id that may share an entity's name. libpetab-python 0.11.0 checks this
as ``CheckGloballyUniqueIds``. PyBNF asks no such thing of a job's names, so before #1084 the
exporter wrote problems that 0.11.0 refuses, among them the two shipped Mitra-2019 examples
(their experiment shared the model file's name).

The oracle is libpetab-python itself. Each job below is exported once with the exporter's check
turned off, and libpetab's ``CheckGloballyUniqueIds`` is run on the problem it writes. With the
check on, the exporter must refuse exactly the jobs libpetab finds a clash in, and name the same
ids. Those tests skip on a libpetab-python without the check (before 0.11.0). The two entity
readers the check uses are compared with libpetab's own BNGL and SBML readers; the SBML Level 3
Version 2 comparisons skip on a libsbml older than 5.22.0, whose lookup misses some of that
version's ids (#1126; see tests/_libsbml_ids.py).
"""

import os
import re
import shutil
from importlib import import_module
from pathlib import Path

import pytest

from pybnf._bngl_parameters import ParameterLineError
from pybnf.petab import export as export_module
from pybnf.petab.export import export_job
from pybnf.printing import PybnfError

from ._libsbml_ids import misses_l3v2_ids, skip_if_libsbml_misses_l3v2_rule_ids

# The two model readers the check uses.
bngl_reader = import_module('pybnf.petab._bngl')
sbml_reader = import_module('pybnf.petab._sbml')

EXAMPLES =Path(__file__).resolve().parents[1] / 'examples'
DEMO = EXAMPLES / 'demo'
PROTOCOLS = EXAMPLES / 'tutorial' / '29_petab_protocols'
SBML_TUTORIAL = EXAMPLES / 'tutorial' / '11_interop'
MIXED = EXAMPLES / 'tutorial' / '31_bngl_sbml_fit'
MITRA = EXAMPLES / 'real-world' / 'Mitra-2019'


def _unique_ids_task():
    """libpetab-python's CheckGloballyUniqueIds, or a skip where it has none (< 0.11.0)."""
    lint = pytest.importorskip('petab.v2.lint')
    task = getattr(lint, 'CheckGloballyUniqueIds', None)
    if task is None:
        pytest.skip('this libpetab-python has no CheckGloballyUniqueIds (added in 0.11.0)')
    return task()


def _ids_libpetab_finds_clashing(problem_yaml):
    """The ids libpetab-python's CheckGloballyUniqueIds reports for an exported problem."""
    task = _unique_ids_task()
    from petab.v2 import Problem
    issue = task.run(Problem.from_yaml(str(problem_yaml)))
    if issue is None:
        return set()
    # "Identifiers must be unique within the PEtab problem: `a` (x, y); `b` (x, z)"
    return set(re.findall(r'`([^`]+)` \(', issue.message))


def _ids_the_exporter_refuses(message):
    # "... the export would use 'a' for X and Y; 'b' for X and Z. ..."
    return set(re.findall(r"'([^']+)' for ", message))


# ---------------------------------------------------------------------------
# The jobs: shipped examples, as shipped and with one name changed
# ---------------------------------------------------------------------------

def _copy(src, tmp_path):
    job = tmp_path / 'job'
    shutil.copytree(src, job, ignore=shutil.ignore_patterns('output*'))
    return job


def _replace(path, old, new):
    text = path.read_text()
    assert text.count(old) == 1, (path, old)
    path.write_text(text.replace(old, new))


def _add_bngl_parameter(model, name):
    _replace(model, 'begin parameters', f'begin parameters\n  {name} 1')


def _washout(tmp_path, experiment=None, parameter=None):
    job = _copy(PROTOCOLS, tmp_path)
    conf = job / 'washout.conf'
    if experiment:
        _replace(conf, 'experiment: washout,', f'experiment: {experiment},')
    if parameter:
        _add_bngl_parameter(job / 'inducible_gene.bngl', parameter)
    return conf


def _species_wash(tmp_path, parameter=None):
    """The washout job with its wash also setting the species A() to 0, which the export writes
    through the mapping table as ``species_A``. Naming the species needs BNG2.pl."""
    bngpath = os.environ.get('BNGPATH')
    if not bngpath or not (Path(bngpath) / 'BNG2.pl').is_file():
        pytest.skip('BNG2.pl not resolvable (set BNGPATH)')
    conf = _washout(tmp_path, parameter=parameter)
    _replace(conf, 'condition: stim_off, perturbations: Stimulus_isOn = 0',
             'condition: stim_off, perturbations: Stimulus_isOn = 0, "A()" = 0')
    return conf


def _placeholder_named_like_a_parameter(tmp_path):
    """The demo job reads its sigmas from _SD columns, so each observable declares a noise
    placeholder (``noiseParameter1_obs_x`` for the observable x)."""
    job = _copy(DEMO, tmp_path)
    _add_bngl_parameter(job / 'parabola_v2.bngl', 'noiseParameter1_obs_x')
    return job / 'demo_bng_v2.conf'


def _dose_response(tmp_path, parameter):
    job = _copy(PROTOCOLS, tmp_path)
    conf = job / 'dose_response.conf'
    _replace(conf, 'experiment: doseresponse,', 'experiment: dr,')
    _add_bngl_parameter(job / 'inducible_gene.bngl', parameter)
    return conf


def _model_file_named_like_its_parameter(tmp_path):
    job = _copy(DEMO, tmp_path)
    (job / 'parabola_v2.bngl').rename(job / 'v1.bngl')
    _replace(job / 'demo_bng_v2.conf', 'model: parabola_v2.bngl', 'model: v1.bngl')
    return job / 'demo_bng_v2.conf'


def _mitra(tmp_path, folder, experiment=None):
    job = _copy(MITRA / folder, tmp_path)
    conf = job / f'{folder}.conf'
    if experiment:
        _replace(conf, 'experiment: ligand_response,', f'experiment: {experiment},')
    return conf


def _sbml(tmp_path, experiment='timecourse', model_file=None, measurement_model=None):
    """The SBML tutorial job (decay.xml: species A and B, parameter k, reaction conv), with
    its experiment given a condition so that it has an experimentId to clash."""
    job = _copy(SBML_TUTORIAL, tmp_path)
    conf = job / 'fit_sbml.conf'
    _replace(conf, 'experiment: timecourse, data: decay.exp',
             f'condition: fast, perturbations: k * 2\n'
             f'experiment: {experiment}, condition: fast, data: decay.exp')
    if model_file:
        (job / 'decay.xml').rename(job / model_file)
        _replace(conf, '\nmodel: decay.xml\n', f'\nmodel: {model_file}\n')
    if measurement_model:
        _replace(conf, 'observable: Obs_A, formula: A',
                 f'observable: {measurement_model}, formula: A')
        _replace(job / 'decay.exp', 'Obs_A', measurement_model)
    return conf


def _mixed(tmp_path, low=None, high=None, sbml_file=None, bngl_parameter=None):
    """The two-model tutorial job (binding_low.bngl: parameters kf kr A0 B0 C0; binding_high.xml:
    species A B C, reactions assoc and dissoc), each experiment given a condition of its own
    model (low_c, high_c) so that both have an experimentId."""
    job = _copy(MIXED, tmp_path)
    conf = job / 'bngl_sbml_fit.conf'
    if bngl_parameter:
        _add_bngl_parameter(job / 'binding_low.bngl', bngl_parameter)
    if sbml_file:
        (job / 'binding_high.xml').rename(job / sbml_file)
        text = conf.read_text().replace('binding_high.xml', sbml_file)
        conf.write_text(text)
    _replace(conf, 'experiment: low_ligand,  model: binding_low.bngl,  data: bind_low.exp',
             'condition: low_c, model: binding_low.bngl, perturbations: C0 = 0\n'
             f'experiment: {low or "low_ligand"}, model: binding_low.bngl, condition: low_c, '
             'data: bind_low.exp')
    sbml = sbml_file or 'binding_high.xml'
    _replace(conf, f'experiment: high_ligand, model: {sbml}, data: bind_high.exp',
             f'condition: high_c, model: {sbml}, perturbations: kr = 0.3\n'
             f'experiment: {high or "high_ligand"}, model: {sbml}, condition: high_c, '
             'data: bind_high.exp')
    return conf


JOBS = {
    # As shipped: nothing clashes.
    'washout as shipped': lambda t: _washout(t),
    'Mitra receptor as shipped': lambda t: _mitra(t, 'receptor'),
    'Mitra receptor_nf as shipped': lambda t: _mitra(t, 'receptor_nf'),
    # The rows of the issue's table.
    'experiment named like the model file (Mitra before #1084)':
        lambda t: _mitra(t, 'receptor', experiment='receptor'),
    'experiment named like the model file, network-free':
        lambda t: _mitra(t, 'receptor_nf', experiment='receptor_nf'),
    'model file named like its own parameter': _model_file_named_like_its_parameter,
    'experiment named like a condition id': lambda t: _washout(t, experiment='cond_stim_off'),
    'experiment named like an observable id': lambda t: _washout(t, experiment='obs_A_tot'),
    'model parameter named like a condition id':
        lambda t: _washout(t, parameter='cond_stim_on'),
    'dose point named like a model parameter': lambda t: _dose_response(t, parameter='dr_0'),
    # Beyond the issue's table.
    'experiment named like a model parameter': lambda t: _washout(t, experiment='k_prod'),
    'experiment named like a model observable': lambda t: _washout(t, experiment='A_tot'),
    'dose condition named like a model parameter':
        lambda t: _dose_response(t, parameter='cond_dr_1'),
    'SBML job as given a condition': lambda t: _sbml(t),
    'SBML experiment named like a reaction': lambda t: _sbml(t, experiment='conv'),
    'SBML experiment named like the SBML model element, not an entity':
        lambda t: _sbml(t, experiment='decay', model_file='decay_model.xml'),
    'SBML measurement model named like a species': lambda t: _sbml(t, measurement_model='B'),
    'two models, each experiment given a condition': lambda t: _mixed(t),
    'two models, experiment named like an entity of its own model':
        lambda t: _mixed(t, high='assoc'),
    'two models, experiment named like an entity of the other model only':
        lambda t: _mixed(t, low='assoc'),
    'two models, SBML experiment named like a BNGL-only parameter':
        lambda t: _mixed(t, high='A0'),
    'two models, experiment named like the other model file':
        lambda t: _mixed(t, low='binding_high'),
    'two models, model file named like a parameter of the other model only':
        lambda t: _mixed(t, sbml_file='A0.xml'),
    'two models, condition id named like a parameter of its own model':
        lambda t: _mixed(t, bngl_parameter='cond_low_c'),
    'two models, condition id named like a parameter of the other model only':
        lambda t: _mixed(t, bngl_parameter='cond_high_c'),
    'noise placeholder named like a model parameter': _placeholder_named_like_a_parameter,
    'species wash': lambda t: _species_wash(t),
    'species wash, species id named like a model parameter':
        lambda t: _species_wash(t, parameter='species_A'),
}

# The jobs that must clash, and the ids that must be named, by the issue's reproduction and by
# reading PEtab's rule (the oracle test below checks the same against libpetab itself).
EXPECTED_CLASHES = {
    'experiment named like the model file (Mitra before #1084)': {'receptor'},
    'experiment named like the model file, network-free': {'receptor_nf'},
    'model file named like its own parameter': {'v1'},
    'experiment named like a condition id': {'cond_stim_off'},
    'experiment named like an observable id': {'obs_A_tot'},
    'model parameter named like a condition id': {'cond_stim_on'},
    'dose point named like a model parameter': {'dr_0'},
    'experiment named like a model parameter': {'k_prod'},
    'experiment named like a model observable': {'A_tot'},
    'dose condition named like a model parameter': {'cond_dr_1'},
    'SBML experiment named like a reaction': {'conv'},
    'SBML measurement model named like a species': {'B'},
    'two models, experiment named like an entity of its own model': {'assoc'},
    'two models, experiment named like the other model file': {'binding_high'},
    'two models, model file named like a parameter of the other model only': {'A0'},
    'two models, condition id named like a parameter of its own model': {'cond_low_c'},
    'noise placeholder named like a model parameter': {'noiseParameter1_obs_x'},
    'species wash, species id named like a model parameter': {'species_A'},
}


@pytest.mark.parametrize('name', sorted(JOBS))
def test_export_refuses_exactly_the_ids_that_are_not_unique(name, tmp_path):
    conf = JOBS[name](tmp_path)
    expected = EXPECTED_CLASHES.get(name, set())
    if expected:
        with pytest.raises(PybnfError, match='CheckGloballyUniqueIds') as refused:
            export_job(conf, tmp_path / 'out')
        assert _ids_the_exporter_refuses(str(refused.value)) == expected
        # The refusal comes before any file is written.
        assert list((tmp_path / 'out').iterdir()) == []
    else:
        export_job(conf, tmp_path / 'out')
        assert (tmp_path / 'out' / 'problem.yaml').is_file()


@pytest.mark.parametrize('name', sorted(JOBS))
def test_refusals_agree_with_libpetab(name, tmp_path, monkeypatch):
    """The independent oracle: libpetab-python's own check on the problem the exporter writes
    with its check turned off finds a clash in exactly the jobs the exporter refuses, and in the
    same ids."""
    _unique_ids_task()
    conf = JOBS[name](tmp_path)
    try:
        export_job(conf, tmp_path / 'checked')
        refused = set()
    except PybnfError as e:
        refused = _ids_the_exporter_refuses(str(e))
    monkeypatch.setattr(export_module, '_refuse_ids_that_are_not_unique',
                        lambda *args, **kwargs: None)
    unchecked = export_job(conf, tmp_path / 'unchecked')
    assert refused == _ids_libpetab_finds_clashing(unchecked / 'problem.yaml')


def test_refusal_names_every_name_an_id_comes_from(tmp_path):
    conf = _mitra(tmp_path, 'receptor', experiment='receptor')
    with pytest.raises(PybnfError) as refused:
        export_job(conf, tmp_path / 'out')
    message = str(refused.value)
    assert ("'receptor' for the experimentId of experiment 'receptor' and the model id of "
            "receptor.bngl (the file name without its extension)") in message
    assert 'Rename one name in each case' in message


def test_refusal_names_a_dose_point_and_a_model_entity(tmp_path):
    conf = _dose_response(tmp_path, parameter='dr_0')
    with pytest.raises(PybnfError) as refused:
        export_job(conf, tmp_path / 'out')
    assert ("'dr_0' for the experimentId of dose 0 of experiment 'dr' and the parameter 'dr_0' "
            "declared in inducible_gene.bngl") in str(refused.value)


def test_refusal_names_all_three_places_an_id_comes_from(tmp_path):
    conf = _model_file_named_like_its_parameter(tmp_path)
    with pytest.raises(PybnfError) as refused:
        export_job(conf, tmp_path / 'out')
    assert ("'v1' for the model id of v1.bngl (the file name without its extension), the "
            "parameterId of free parameter 'v1' and the parameter 'v1' declared in v1.bngl"
            ) in str(refused.value)


# ---------------------------------------------------------------------------
# The entity readers, against libpetab-python's own
# ---------------------------------------------------------------------------

_SBML_L3 = '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
 <model id="the_model">
  <listOfFunctionDefinitions><functionDefinition id="fdef"><math xmlns="http://www.w3.org/1998/Math/MathML"><lambda><bvar><ci>x</ci></bvar><ci>x</ci></lambda></math></functionDefinition></listOfFunctionDefinitions>
  <listOfUnitDefinitions><unitDefinition id="per_second"><listOfUnits><unit kind="second" exponent="-1" scale="0" multiplier="1"/></listOfUnits></unitDefinition></listOfUnitDefinitions>
  <listOfCompartments><compartment id="cell" spatialDimensions="3" size="1" constant="true"/></listOfCompartments>
  <listOfSpecies><species id="S1" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"><annotation><tag xmlns="http://example.org/a" id="annotated"/></annotation></species></listOfSpecies>
  <listOfParameters><parameter id="k1" value="1" constant="false"/></listOfParameters>
  <listOfReactions><reaction id="R1" reversible="false" fast="false"><listOfReactants><speciesReference id="S1_in_R1" species="S1" stoichiometry="1" constant="true"/></listOfReactants>
   <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k_local</ci><ci>S1</ci></apply></math><listOfLocalParameters><localParameter id="k_local" value="2"/></listOfLocalParameters></kineticLaw></reaction></listOfReactions>
  <listOfEvents><event id="E1" useValuesFromTriggerTime="true"><trigger initialValue="true" persistent="true"><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>1</cn></apply></math></trigger><listOfEventAssignments><eventAssignment variable="k1"><math xmlns="http://www.w3.org/1998/Math/MathML"><cn>2</cn></math></eventAssignment></listOfEventAssignments></event></listOfEvents>
 </model>
</sbml>'''

_SBML_L2 = '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
 <model id="m2">
  <listOfCompartments><compartment id="cell" size="1"/></listOfCompartments>
  <listOfSpecies><species id="S1" compartment="cell" initialAmount="1"/></listOfSpecies>
  <listOfParameters><parameter id="k1" value="1"/></listOfParameters>
  <listOfReactions><reaction id="R1" reversible="false"><listOfReactants><speciesReference species="S1"/></listOfReactants>
   <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML"><apply><times/><ci>k_l2</ci><ci>S1</ci></apply></math><listOfParameters><parameter id="k_l2" value="2"/></listOfParameters></kineticLaw></reaction></listOfReactions>
 </model>
</sbml>'''


def _libpetab_sbml_entities(text):
    """The ids of an SBML document that libpetab-python's SBML model counts as entities."""
    libsbml = pytest.importorskip('libsbml')
    sbml_model = pytest.importorskip('petab._models.sbml_model')
    document = libsbml.readSBMLFromString(text)
    assert document.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0, \
        document.getErrorLog().toString()
    is_entity = sbml_model.SbmlModel(document.getModel())._get_model_entity_checker()
    every_id = set(re.findall(r'\bid="([^"]+)"', text))
    return {id_ for id_ in every_id if is_entity(id_)}


@pytest.mark.parametrize('text', [_SBML_L3, _SBML_L2], ids=['level 3', 'level 2'])
def test_sbml_entities_are_libpetabs(text):
    assert set(sbml_reader.entity_ids(text)) == _libpetab_sbml_entities(text)


def test_sbml_entities_leave_out_what_libpetab_leaves_out():
    # Read off the documents above: not the model's own id, a unit definition, a local
    # parameter, or an id inside an annotation.
    ids = sbml_reader.entity_ids(_SBML_L3)
    assert set(ids) == {'fdef', 'cell', 'S1', 'k1', 'R1', 'S1_in_R1', 'E1'}
    assert ids['R1'] == 'reaction' and ids['S1_in_R1'] == 'speciesReference'
    assert set(sbml_reader.entity_ids(_SBML_L2)) == {'cell', 'S1', 'k1', 'R1'}


def _dose_response_beside(tmp_path, lines, parameter):
    """The dose-response job (experiment renamed dr, five doses: ids dr_0..dr_4 and
    cond_dr_0..cond_dr_4) with ``lines`` added to its conf and ``parameter`` to its model."""
    conf = _dose_response(tmp_path, parameter)
    _replace(conf, 'experiment: dr,', '\n'.join(lines) + '\nexperiment: dr,')
    return conf


def _refusal_text(conf, tmp_path):
    with pytest.raises(PybnfError, match='CheckGloballyUniqueIds') as refused:
        export_job(conf, tmp_path / 'out')
    return str(refused.value)


def test_refusal_does_not_name_a_time_course_that_writes_no_experiment_id(tmp_path):
    # A time course with no condition, when no condition changes a fitted parameter, writes no
    # experimentId (the model as it stands), so the id dr_0 comes from the scan's dose 0 alone.
    conf = _dose_response_beside(tmp_path, ['experiment: dr_0, data: washout.exp'], 'dr_0')
    message = _refusal_text(conf, tmp_path)
    assert _ids_the_exporter_refuses(message) == {'dr_0'}
    assert "'dr_0' for the experimentId of dose 0 of experiment 'dr' and the parameter" \
        in message
    assert "experiment 'dr_0'" not in message


def test_refusal_does_not_name_a_condition_that_writes_no_row(tmp_path):
    # A `perturbations: none` condition changes nothing and writes no conditions row, so the id
    # cond_dr_0 comes from the scan's dose 0 alone.
    conf = _dose_response_beside(
        tmp_path, ['condition: dr_0, perturbations: none',
                   'experiment: tc, condition: dr_0, data: washout.exp'], 'cond_dr_0')
    message = _refusal_text(conf, tmp_path)
    assert _ids_the_exporter_refuses(message) == {'cond_dr_0'}
    assert "'cond_dr_0' for the conditionId of dose 0 of experiment 'dr' and the parameter" \
        in message
    assert "condition 'dr_0'" not in message


def test_refusal_does_not_name_a_none_preequilibration_condition(tmp_path):
    # Pre-equilibrating with a `perturbations: none` condition writes its -inf period with no
    # condition, so the id cond_dr_0 comes from the scan's dose 0 alone.
    conf = _dose_response_beside(
        tmp_path, ['condition: dr_0, perturbations: none',
                   'experiment: tc, preequilibrate: dr_0, data: washout.exp'], 'cond_dr_0')
    message = _refusal_text(conf, tmp_path)
    assert _ids_the_exporter_refuses(message) == {'cond_dr_0'}
    assert "'cond_dr_0' for the conditionId of dose 0 of experiment 'dr' and the parameter" \
        in message


def test_refusal_does_not_name_a_scan_by_its_own_name(tmp_path):
    # A condition that changes the fitted k_deg makes every time course write its own name,
    # but a scan still writes only '<name>_<i>': the id dr_1 is dose 1 of dr, not the scan dr_1.
    conf = _dose_response_beside(
        tmp_path, ['condition: slow, perturbations: k_deg = 0.5',
                   'experiment: tc, condition: slow, data: washout.exp',
                   'experiment: dr_1, data: dose_response.exp'], 'dr_1')
    message = _refusal_text(conf, tmp_path)
    assert _ids_the_exporter_refuses(message) == {'dr_1'}
    assert "'dr_1' for the experimentId of dose 1 of experiment 'dr' and the parameter" \
        in message


@pytest.mark.parametrize('dose, written', [(4, True), (5, False)])
def test_refusal_names_a_dose_only_if_the_scan_has_it(tmp_path, dose, written):
    # dose_response.exp has five doses, so the scan dr writes dr_0 .. dr_4 (conditions.tsv has
    # cond_dr_0 .. cond_dr_4): dr_4 is its last dose, and dr_5 comes from the time course alone.
    name = f'dr_{dose}'
    conf = _dose_response_beside(
        tmp_path, ['condition: off, perturbations: Stimulus_isOn = 0',
                   f'experiment: {name}, condition: off, data: washout.exp'], name)
    message = _refusal_text(conf, tmp_path)
    assert _ids_the_exporter_refuses(message) == {name}
    assert (f"dose {dose} of experiment 'dr'" in message) is written
    assert f"the experimentId of experiment '{name}'" in message


def test_refusal_names_both_the_time_course_and_the_dose_that_write_one_id(tmp_path):
    # With a condition, the time course dr_0 writes its own name, as dose 0 of dr does: the
    # message names both (that the two share one experiment is not refused here; see the
    # docstring of the check).
    conf = _dose_response_beside(
        tmp_path, ['condition: off, perturbations: Stimulus_isOn = 0',
                   'experiment: dr_0, condition: off, data: washout.exp'], 'dr_0')
    message = _refusal_text(conf, tmp_path)
    assert ("'dr_0' for the experimentId of experiment 'dr_0' and of dose 0 of experiment "
            "'dr' and the parameter") in message


def _washout_fitting_a_function(tmp_path, label):
    """The washout job with a function ``twice() = A_tot * 2`` declared after ``label`` and its
    data column renamed from ``A_tot`` to ``twice``."""
    job = _copy(PROTOCOLS, tmp_path)
    line = '    prod_rate()  k_prod * Stimulus_isOn\n'
    _replace(job / 'inducible_gene.bngl', line, line + f'    {label}twice() = A_tot * 2\n')
    _replace(job / 'washout.exp', '# time\tA_tot\n', '# time\ttwice\n')
    return job / 'washout.conf'


@pytest.mark.parametrize('inline_functions', [False, True])
@pytest.mark.parametrize('label', ['lab: ', '1 ', 'lab : ', '_l: ', '1 lab: '])
def test_a_data_column_naming_a_function_on_a_labelled_line_is_refused(tmp_path, label,
                                                                        inline_functions):
    # libpetab-python 0.11.0's BNGL reader finds no function on a line with a label or an
    # index, so an observableFormula naming the function, or its inlined body calling it, fails
    # its lint ("Missing parameter(s)"). Main 50e61336 refused the job too, reading a function
    # named by the label.
    conf = _washout_fitting_a_function(tmp_path, label)
    with pytest.raises(PybnfError, match="Exp column 'twice' names the function 'twice'.*"
                                         "line label or an index"):
        export_job(conf, tmp_path / 'out', inline_functions=inline_functions)
    assert not (tmp_path / 'out').exists() or not list((tmp_path / 'out').iterdir())


def test_a_function_calling_a_function_on_a_labelled_line_is_refused_when_inlined(tmp_path):
    # Inlining translates the function body with the PEtab math translator, the optional
    # 'petab' extra; without it the export stops first, naming the missing extra.
    pytest.importorskip('petab')
    conf = _washout_fitting_a_function(tmp_path, 'lab: ')
    bngl = conf.parent / 'inducible_gene.bngl'
    _replace(bngl, '    lab: twice() = A_tot * 2\n',
             '    lab: twice() = A_tot * 2\n    plus_one() = twice() + 1\n')
    _replace(conf.parent / 'washout.exp', '# time\ttwice\n', '# time\tplus_one\n')
    with pytest.raises((PybnfError, NotImplementedError), match='twice'):
        export_job(conf, tmp_path / 'out', inline_functions=True)


def test_a_data_column_on_an_unlabelled_function_line_still_exports(tmp_path):
    conf = _washout_fitting_a_function(tmp_path, '')
    out = export_job(conf, tmp_path / 'out')
    assert 'func_twice' in (Path(out) / 'observables.tsv').read_text()


def _sbml_with_an_id_on_every_element(level, version, packages=False):
    """An SBML document with one element of each SBML core kind (and, with ``packages``, of
    the fbc, groups, layout, qual and comp packages), built with libsbml, in which every
    element that may carry an id at this Level and Version has one."""
    libsbml = pytest.importorskip('libsbml')
    doc = libsbml.SBMLDocument(level, version)
    if packages:
        for name, uri in (('fbc', libsbml.FbcExtension.getXmlnsL3V1V2()),
                          ('groups', libsbml.GroupsExtension.getXmlnsL3V1V1()),
                          ('layout', libsbml.LayoutExtension.getXmlnsL3V1V1()),
                          ('qual', libsbml.QualExtension.getXmlnsL3V1V1()),
                          ('comp', libsbml.CompExtension.getXmlnsL3V1V1())):
            assert doc.enablePackage(uri, name, True) == libsbml.LIBSBML_OPERATION_SUCCESS
            doc.setPackageRequired(name, name in ('comp', 'qual'))
    model = doc.createModel()
    model.setId('the_model')
    math = libsbml.parseL3Formula
    fd = model.createFunctionDefinition(); fd.setId('f'); fd.setMath(math('lambda(x, x)'))
    ud = model.createUnitDefinition(); ud.setId('ud')
    unit = ud.createUnit(); unit.setKind(libsbml.UNIT_KIND_SECOND)
    unit.setExponent(1); unit.setScale(0); unit.setMultiplier(1)
    if level == 2:
        model.createCompartmentType().setId('ctype')
        model.createSpeciesType().setId('stype')
    c = model.createCompartment(); c.setId('c'); c.setSize(1); c.setConstant(True)
    for sid in ('s1', 's2'):
        sp = model.createSpecies(); sp.setId(sid); sp.setCompartment('c')
        sp.setInitialAmount(1); sp.setHasOnlySubstanceUnits(False)
        sp.setBoundaryCondition(False); sp.setConstant(False)
    for pid in ('p', 'q', 'r', 'a'):
        par = model.createParameter(); par.setId(pid); par.setValue(1)
        par.setConstant(pid == 'p')
    ia = model.createInitialAssignment(); ia.setSymbol('q'); ia.setMath(math('2'))
    ar = model.createAssignmentRule(); ar.setVariable('r'); ar.setMath(math('p'))
    rr = model.createRateRule(); rr.setVariable('a'); rr.setMath(math('0'))
    model.createConstraint().setMath(math('p > 0'))
    rx = model.createReaction(); rx.setId('rx'); rx.setReversible(False); rx.setFast(False)
    for create, species in ((rx.createReactant, 's1'), (rx.createProduct, 's2')):
        ref = create(); ref.setSpecies(species); ref.setStoichiometry(1); ref.setConstant(True)
    rx.createModifier().setSpecies('s2')
    law = rx.createKineticLaw(); law.setMath(math('kloc * s1'))
    local = law.createLocalParameter() if level == 3 else law.createParameter()
    local.setId('kloc'); local.setValue(1)
    ev = model.createEvent(); ev.setId('ev'); ev.setUseValuesFromTriggerTime(True)
    trigger = ev.createTrigger(); trigger.setMath(math('time > 1'))
    trigger.setPersistent(True); trigger.setInitialValue(False)
    ev.createDelay().setMath(math('1'))
    if level == 3:
        ev.createPriority().setMath(math('1'))
    ea = ev.createEventAssignment(); ea.setVariable('q'); ea.setMath(math('3'))
    if packages:
        fbc = model.getPlugin('fbc'); fbc.setStrict(False)
        objective = fbc.createObjective(); objective.setId('obj'); objective.setType('maximize')
        fbc.setActiveObjectiveId('obj')
        flux = objective.createFluxObjective(); flux.setReaction('rx'); flux.setCoefficient(1)
        fbc.createGeneProduct().setLabel('g1')
        association = rx.getPlugin('fbc').createGeneProductAssociation()
        association.createGeneProductRef().setGeneProduct('z_gp')
        group = model.getPlugin('groups').createGroup(); group.setKind('classification')
        group.createMember().setIdRef('s1')
        layout = model.getPlugin('layout').createLayout()
        layout.setDimensions(libsbml.Dimensions(libsbml.LayoutPkgNamespaces(3, 1, 1), 1.0, 1.0))
        layout.createSpeciesGlyph().setSpeciesId('s1')
        qual = model.getPlugin('qual')
        qs = qual.createQualitativeSpecies(); qs.setId('qs'); qs.setCompartment('c')
        qs.setConstant(False)
        model.getPlugin('comp').createPort().setIdRef('p')
    n = 0
    for element in model.getListOfAllElements():
        if not element.isSetIdAttribute():
            n += 1
            element.setIdAttribute(f'z{n}_{element.getElementName()}')
    if packages:   # the gene product the association names
        model.getPlugin('fbc').getGeneProduct(0).setId('z_gp')
    text = libsbml.writeSBMLToString(doc)
    return text, {e.getIdAttribute(): (e.getPackageName(), e.getElementName())
                  for e in model.getListOfAllElements() if e.isSetIdAttribute()}


def _libpetab_finds(text, ids):
    libsbml = pytest.importorskip('libsbml')
    sbml_model = pytest.importorskip('petab._models.sbml_model')
    document = libsbml.readSBMLFromString(text)
    assert document.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0, \
        document.getErrorLog().toString()
    is_entity = sbml_model.SbmlModel(document.getModel())._get_model_entity_checker()
    return {id_ for id_ in ids if is_entity(id_)}


@pytest.mark.parametrize('level, version', [
    pytest.param(2, 4, id='level 2 version 4'),
    pytest.param(3, 1, id='level 3 version 1'),
    pytest.param(3, 2, id='level 3 version 2', marks=skip_if_libsbml_misses_l3v2_rule_ids)])
def test_sbml_entities_are_libpetabs_with_an_id_on_every_core_element(level, version):
    text, ids = _sbml_with_an_id_on_every_element(level, version)
    assert set(sbml_reader.entity_ids(text)) == _libpetab_finds(text, set(ids) | {'the_model'})


@pytest.mark.parametrize('version', [
    1, pytest.param(2, marks=skip_if_libsbml_misses_l3v2_rule_ids)])
def test_sbml_package_ids_are_the_only_ones_left_out(version):
    # The documented limit: on SBML core the reader is libpetab's; of the package elements'
    # ids, libsbml finds some (an fbc objective) and not others (a comp port), and the reader
    # reads none of them.
    text, ids = _sbml_with_an_id_on_every_element(3, version, packages=True)
    ours = set(sbml_reader.entity_ids(text))
    theirs = _libpetab_finds(text, set(ids))
    core = {id_ for id_, (package, _name) in ids.items() if package == 'core'}
    assert ours == theirs & core
    assert theirs - core   # some package ids are libpetab entities, so the limit is real
    assert {'obj', 'qs'} <= theirs - ours


# The SBML Level 3 Version 2 elements whose ids libsbml's getElementBySId finds only from 5.22.0
# on (#1126). The tests below check the skips above against the libsbml installed, so that they
# hide nothing but this.
_FOUND_FROM_LIBSBML_5_22 = ('initialAssignment', 'assignmentRule', 'rateRule', 'algebraicRule',
                            'eventAssignment')


def _l3v2_model_with_an_id_on(element_name):
    """An SBML L3V2 model, written and read back by libsbml, with one element of the given kind
    and the id ``the_id`` on it."""
    libsbml = pytest.importorskip('libsbml')
    doc = libsbml.SBMLDocument(3, 2)
    model = doc.createModel()
    compartment = model.createCompartment(); compartment.setId('c')
    compartment.setConstant(True)
    for pid in ('p', 'q'):
        par = model.createParameter(); par.setId(pid); par.setValue(1)
        par.setConstant(pid == 'p')
    math = libsbml.parseL3Formula
    if element_name == 'eventAssignment':
        event = model.createEvent(); event.setUseValuesFromTriggerTime(True)
        trigger = event.createTrigger(); trigger.setMath(math('time > 1'))
        trigger.setPersistent(True); trigger.setInitialValue(False)
        element = event.createEventAssignment(); element.setVariable('q')
    elif element_name == 'initialAssignment':
        element = model.createInitialAssignment(); element.setSymbol('q')
    elif element_name == 'algebraicRule':
        element = model.createAlgebraicRule()
    else:
        element = getattr(model, 'create' + element_name[0].upper() + element_name[1:])()
        element.setVariable('q')
    element.setMath(math('p'))
    assert element.setIdAttribute('the_id') == libsbml.LIBSBML_OPERATION_SUCCESS
    document = libsbml.readSBMLFromString(libsbml.writeSBMLToString(doc))
    assert document.getNumErrors(libsbml.LIBSBML_SEV_ERROR) == 0, \
        document.getErrorLog().toString()
    return libsbml, document.getModel()


@pytest.mark.parametrize('element_name', _FOUND_FROM_LIBSBML_5_22)
def test_libsbml_finds_these_l3v2_ids_from_5_22_on(element_name):
    # The oracle for the skips' threshold is getElementBySId itself, on the libsbml installed:
    # if a libsbml that misses_l3v2_ids calls old finds these ids, or a newer one misses them,
    # the threshold is wrong.
    libsbml, model = _l3v2_model_with_an_id_on(element_name)
    found = model.getElementBySId('the_id')
    assert (found is None) == misses_l3v2_ids(libsbml.getLibSBMLVersion())
    if found is not None:
        assert found.getElementName() == element_name


@pytest.mark.parametrize('number, misses', [(52002, True), (52101, True), (52102, True),
                                            (52200, False), (52301, False), (60000, False)])
def test_the_l3v2_skips_fire_below_libsbml_5_22(number, misses):
    assert misses_l3v2_ids(number) == misses


@pytest.mark.parametrize('packages', [False, True], ids=['core', 'with packages'])
def test_what_the_l3v2_skip_hides_is_only_these_ids(packages):
    # Where the L3V2 comparisons skip, PyBNF's reader and libpetab must still disagree on the
    # ids of the initial assignments, rules and event assignments only, and agree on every
    # other core id. From libsbml 5.22.0 on they agree on all of them.
    libsbml = pytest.importorskip('libsbml')
    text, ids = _sbml_with_an_id_on_every_element(3, 2, packages=packages)
    core = {id_ for id_, (package, _name) in ids.items() if package == 'core'}
    ours = set(sbml_reader.entity_ids(text))
    theirs = _libpetab_finds(text, set(ids)) & core
    missed = {id_ for id_, (_package, name) in ids.items() if name in _FOUND_FROM_LIBSBML_5_22}
    assert len(missed) == 4   # one initial assignment, two rules, one event assignment
    if misses_l3v2_ids(libsbml.getLibSBMLVersion()):
        assert ours - theirs == missed
        assert theirs <= ours
    else:
        assert ours == theirs


def test_libsbml_reads_a_prefixed_l3v2_id_from_5_22_on():
    # The second gap the L3V2 skips cover (tests/test_reviewer_1084_r3.py): an id written with a
    # prefix bound to the Level 3 Version 2 core namespace. libsbml reports the document invalid
    # on every version; before 5.22.0 it also leaves the parameter without an id, so
    # getElementBySId finds nothing, while PyBNF's reader counts 'pk'.
    libsbml = pytest.importorskip('libsbml')
    text = ('<?xml version="1.0" encoding="UTF-8"?>\n<s:sbml xmlns:s="http://www.sbml.org/sbml/'
            'level3/version2/core" level="3" version="2"><s:model id="m"><s:listOfParameters>'
            '<s:parameter s:id="pk" value="1" constant="true"/></s:listOfParameters></s:model>'
            '</s:sbml>')
    model = libsbml.readSBMLFromString(text).getModel()
    found = model.getElementBySId('pk') is not None
    assert found != misses_l3v2_ids(libsbml.getLibSBMLVersion())
    assert set(sbml_reader.entity_ids(text)) == {'pk'}


@pytest.mark.parametrize('model', sorted(str(p.relative_to(EXAMPLES))
                                         for p in EXAMPLES.rglob('*.xml')
                                         if p.read_text(errors='replace').lstrip()
                                         .startswith('<?xml')
                                         and '<sbml' in p.read_text(errors='replace')))
def test_shipped_sbml_model_entities_are_libpetabs(model):
    text = (EXAMPLES / model).read_text()
    assert set(sbml_reader.entity_ids(text)) == _libpetab_sbml_entities(text)


@pytest.mark.parametrize('model', sorted(str(p.relative_to(EXAMPLES))
                                         for p in EXAMPLES.rglob('*.bngl')))
def test_shipped_bngl_model_entities_are_libpetabs(model):
    bngl_model = pytest.importorskip('petab._models.bngl_model')
    text = (EXAMPLES / model).read_text(errors='replace')
    if model == 'tutorial/13_petab_lint_clinic/malformed_bngl/decay.bngl':
        # The lint clinic misspells "end parameters" on purpose; main's parameters-block reader
        # (#1095) refuses the model, naming the line, so no export reads its names.
        with pytest.raises(ParameterLineError, match='end paramters'):
            bngl_reader.parse_model(text)
        return
    theirs = bngl_model.parse_bngl(text)
    expected = (set(theirs.parameters) | set(theirs.observable_names)
                | set(theirs.function_names) | set(theirs.molecule_type_names)
                | set(theirs.compartment_names) | set(theirs.seed_species))
    assert set(bngl_reader.parse_model(text).entity_kinds()) == expected
