"""Independent review of #838: tests the author of the change did not write.

The oracles do not go through the code under test. Which ids of an SBML model can be a target
is read from the file with ElementTree. Every simulated value is compared with a closed form,
A(t) = 100 exp(-rate t).

``test_a_parameter_defined_by_a_later_one_is_refused_or_applied`` and
``test_running_an_unmatched_target_raises_on_bng2_as_on_sbml`` cover two ways a target that
does nothing got through in the first round of review. The tests after them are from the second
round, on the refusal of a parameter that BNG2.pl makes a function; their oracle is the .net
file BNG2.pl writes, or the closed form.
"""
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pybnf import algorithms
from pybnf._bngl_parameters import network_function_parameters
from pybnf.petab._bngl import parse_model
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter, Mutation, MutationSet, PSet
from pybnf.pybnf import load_config

MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'

# One entity of every kind that has an id. ``A`` decays at rate k * kloc * c; ``B`` is a boundary
# species, ``K`` a constant one, ``Q`` and ``prr`` are driven by rate rules, ``S`` and ``par`` by
# assignment rules, and ``kloc`` is a parameter of the reaction only.
KINDS = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="kinds">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/>
      <compartment id="vesicle" size="2" constant="false"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" name="Alpha" compartment="cell" initialAmount="100" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="B" compartment="cell" initialAmount="7" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
      <species id="K" compartment="cell" initialAmount="3" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="true"/>
      <species id="Q" compartment="cell" initialAmount="10" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
      <species id="S" compartment="cell" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/><parameter id="c" value="1" constant="true"/>
      <parameter id="par" value="1" constant="false"/><parameter id="prr" value="4" constant="false"/>
    </listOfParameters>
    <listOfRules>
      <assignmentRule variable="S"><math {MATH}><apply><times/><cn>2</cn><ci>A</ci></apply></math></assignmentRule>
      <assignmentRule variable="par"><math {MATH}><apply><times/><cn>2</cn><ci>k</ci></apply></math></assignmentRule>
      <rateRule variable="Q"><math {MATH}><cn>-1</cn></math></rateRule>
      <rateRule variable="prr"><math {MATH}><cn>-1</cn></math></rateRule>
    </listOfRules>
    <listOfReactions><reaction id="R" reversible="false" fast="false">
      <listOfReactants><speciesReference id="stoich" species="A" stoichiometry="1" constant="true"/></listOfReactants>
      <kineticLaw><math {MATH}><apply><times/><ci>k</ci><ci>kloc</ci><ci>c</ci><ci>A</ci></apply></math>
        <listOfLocalParameters><localParameter id="kloc" value="1"/></listOfLocalParameters></kineticLaw>
    </reaction></listOfReactions>
  </model>
</sbml>
"""

# BNG2.pl's ways to write a parameter: an index, a label, ``=``, a continued line, and a second
# block. The rate is kdeg * c * two / 2 * three / 3 = 0.5.
BNGL = """begin model
begin parameters
  1 kdeg = 0.5
  lab: c 1  # a comment = 9
  two \\
    2
end parameters
begin parameters
  three 3
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 kdeg*c*(two/2)*(three/3)
end reaction rules
end model
"""

# ``c`` is defined by a parameter below it. BNG2.pl writes such a parameter to the .net file as
# a function, ``c() c0``, not as a parameter.
LATER = """begin model
begin parameters
  kdeg 0.5
  c c0
  c0 1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 100
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A() -> 0 kdeg*c
end reaction rules
end model
"""

SBML_BACKENDS = [
    pytest.param('roadrunner', marks=pytest.mark.roadrunner, id='roadrunner'),
    pytest.param('bngsim', marks=pytest.mark.bngsim_sbml, id='bngsim'),
]
BNGL_BACKENDS = [
    pytest.param('bionetgen', marks=pytest.mark.bionetgen, id='bng2'),
    pytest.param('bngsim', marks=[pytest.mark.bngsim, pytest.mark.bionetgen], id='bngsim'),
]


def decay(amount, rate):
    return amount * np.exp(-rate * np.arange(3))


def write_exp(name, column):
    rows = ''.join(f'{t} {v} 1\n' for t, v in enumerate(decay(100, 0.5)))
    Path(f'{name}.exp').write_text(f'# time {column} {column}_SD\n{rows}')


def write_conf(models, perturbations, free='k', column='A', on=None, extra=''):
    """A conf with a wildtype experiment on every model of ``models`` and condition ``ko``."""
    on = on or models[0]
    write_exp('wt', column)
    many = len(models) > 1
    lines = ['edition = 2', *[f'model: {m}' for m in models], extra, 'job_type = de',
             'objective = chi_sq', 'population_size = 4', 'max_iterations = 1',
             f"condition: ko{f', model: {on}' if many else ''}, perturbations: {perturbations}"]
    for i, m in enumerate(models):
        lines.append(f"experiment: wt{i}{f', model: {m}' if many else ''}, data: wt.exp")
    lines.append(f"experiment: ko, condition: ko{f', model: {on}' if many else ''}, data: wt.exp")
    lines.append(f'uniform_var = {free} 0.1 2.0')
    Path('job.conf').write_text('\n'.join(lines) + '\n')


def point(free, value=0.5):
    return PSet([FreeParameter(free, 'uniform_var', 0.1, 2.0, value=value)])


def ids_by_kind(text):
    """``(settable, others)`` ids, read with ElementTree: species and global parameters, and every
    other element of the model that has an id."""
    settable, others = set(), set()
    for element in ET.fromstring(text).iter():
        tag, sid = element.tag.rsplit('}', 1)[1], element.get('id')
        if sid:
            (settable if tag in ('species', 'parameter') else others).add(sid)
    return settable, others


def test_the_kinds_model_has_every_kind_of_id():
    settable, others = ids_by_kind(KINDS)
    assert settable == {'A', 'B', 'K', 'Q', 'S', 'k', 'c', 'par', 'prr'}
    assert others == {'kinds', 'cell', 'vesicle', 'R', 'stoich', 'kloc'}


@pytest.mark.parametrize('backend', SBML_BACKENDS)
def test_a_target_loads_exactly_when_it_is_a_species_or_global_parameter(tmp_path, monkeypatch, backend):
    """RoadRunner and libsbml each report the ids in their own way. Neither may lose one of the
    file's species or parameters (a valid job would be refused) or offer anything else."""
    monkeypatch.chdir(tmp_path)
    Path('kinds.xml').write_text(KINDS)
    settable, others = ids_by_kind(KINDS)
    accepted = set()
    for target in sorted(settable | others | {'Alpha', 'a', 'K_'}):
        write_conf(['kinds.xml'], f'{target} = 2', extra=f'sbml_backend = {backend}')
        try:
            load_config('job.conf')
        except PybnfError as error:
            assert f"Condition 'ko' perturbs '{target}', but model 'kinds'" in error.message
            assert (f"'{target}' is a compartment" in error.message) == (target in ('cell', 'vesicle'))
        else:
            accepted.add(target)
    assert accepted == settable


@pytest.mark.parametrize('backend', SBML_BACKENDS)
def test_a_target_is_checked_against_the_condition_s_own_model(tmp_path, monkeypatch, backend):
    """``c`` is in both models and ``only2`` in the second alone. A union of the models' ids would
    accept ``only2`` for the first model, where it changes nothing."""
    monkeypatch.chdir(tmp_path)
    Path('sub').mkdir()
    Path('sub/first.v1.xml').write_text(KINDS)
    Path('second.xml').write_text(
        KINDS.replace('<parameter id="c" value="1"', '<parameter id="only2" value="1"')
        .replace('<ci>c</ci>', '<ci>only2</ci>'))
    models = ['sub/first.v1.xml', 'second.xml']
    extra = f'sbml_backend = {backend}'
    for on, target, name in ((models[0], 'only2', 'first.v1'), (models[1], 'c', 'second')):
        write_conf(models, f'{target} = 3', on=on, extra=extra)
        with pytest.raises(PybnfError, match=f"perturbs '{target}', but model '{name}' has no"):
            load_config('job.conf')
    write_conf(models, 'only2 = 3', on=models[1], extra=extra)
    loaded = load_config('job.conf').models
    assert [m.suffix for m in loaded['first.v1'].mutants] == ['']
    out = loaded['second'].copy_with_param_set(point('k')).execute(str(tmp_path), 'sim', 60)
    np.testing.assert_allclose(out['wt1']['A'], decay(100, 0.5), rtol=1e-4)
    np.testing.assert_allclose(out['koko']['A'], decay(100, 1.5), rtol=1e-4)


@pytest.mark.bionetgen
@pytest.mark.parametrize('target, value, rate', [
    ('kdeg', 1, 1.0), ('c', 3, 1.5), ('two', 4, 1.0), ('three', 0, 0.0)])
def test_every_way_to_write_a_bngl_parameter_is_a_target(tmp_path, monkeypatch, target, value, rate):
    monkeypatch.chdir(tmp_path)
    Path('m.bngl').write_text(BNGL)
    write_conf(['m.bngl'], f'{target} = {value}', free='kdeg', column='Atot',
               extra='bngl_backend = bionetgen')
    model = load_config('job.conf').models['m']
    out = model.copy_with_param_set(point('kdeg')).execute(str(tmp_path), 'sim', 60)
    np.testing.assert_allclose(out['wt0']['Atot'], decay(100, 0.5), rtol=1e-4)
    np.testing.assert_allclose(out['koko']['Atot'], decay(100, rate), rtol=1e-4)


@pytest.mark.petab
@pytest.mark.bngsim_sbml
@pytest.mark.parametrize('target, refused', [('c', None), ('A', None), ('rate_c', None),
                                             ('cell', "'cell' is a compartment"),
                                             ('kC', 'has no species or global parameter')])
def test_an_imported_petab_condition_target_loads_or_is_refused(tmp_path, monkeypatch, target, refused):
    """``rate_c`` is the mapping table's name for the parameter ``c``."""
    pytest.importorskip('petab')
    from pybnf.petab import import_job
    (tmp_path / 'm.xml').write_text(KINDS)
    tables = {
        'parameter': 'parameterId\tlowerBound\tupperBound\tnominalValue\testimate\tpriorDistribution'
                     '\tpriorParameters\nk\t0.1\t2\t0.5\ttrue\tuniform\t0.1;2\n',
        'observable': 'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
                      'obs_A\tA\t1\tnormal\n',
        'condition': f'conditionId\ttargetId\ttargetValue\nko\t{target}\t2\n',
        'experiment': 'experimentId\ttime\tconditionId\ne1\t0\tko\n',
        'measurement': 'observableId\texperimentId\ttime\tmeasurement\n'
                       'obs_A\te1\t0\t100\nobs_A\te1\t1\t60\nobs_A\te1\t2\t40\n',
        'mapping': 'petabEntityId\tmodelEntityId\nrate_c\tc\n',
    }
    yaml = 'format_version: 2.0.0\n'
    for kind, text in tables.items():
        (tmp_path / f'{kind}s.tsv').write_text(text)
        yaml += f'{kind}_files:\n  - {kind}s.tsv\n'
    (tmp_path / 'problem.yaml').write_text(
        yaml + 'model_files:\n  m:\n    location: m.xml\n    language: sbml\n')
    import_job(tmp_path / 'problem.yaml', tmp_path / 'imported')
    monkeypatch.chdir(tmp_path / 'imported')
    if refused:
        with pytest.raises(PybnfError) as error:
            load_config('imported.conf')
        assert refused in error.value.message
    else:
        mutants = load_config('imported.conf').models['m'].mutants
        assert [mi.name for m in mutants for mi in m] == ['c' if target == 'rate_c' else target]


@pytest.mark.parametrize('backend', BNGL_BACKENDS)
def test_a_parameter_defined_by_a_later_one_is_refused_or_applied(tmp_path, monkeypatch, backend):
    """BNG2.pl makes ``c`` (= ``c0``, defined below it) a function in the .net file, so a fit's
    ``.net`` model has no parameter ``c`` to set. The load check reads the BNGL file, where ``c``
    is a parameter. With ``c = 0`` nothing decays, so the wildtype curve is a wrong result."""
    monkeypatch.chdir(tmp_path)
    Path('later.bngl').write_text(LATER)
    write_conf(['later.bngl'], 'c = 0', free='kdeg', column='Atot',
               extra=f'bngl_backend = {backend}\noutput_dir = {tmp_path / "out"}')
    try:
        conf = load_config('job.conf')
        (tmp_path / 'out' / 'Initialize').mkdir(parents=True, exist_ok=True)
        algorithm = SimpleNamespace(config=conf, variables=conf.variables,
                                    model_list=list(conf.models.values()))
        model, = algorithms.Algorithm._initialize_models(algorithm)
        monkeypatch.chdir(tmp_path)
        out = model.copy_with_param_set(point('kdeg')).execute(str(tmp_path), 'sim', 60)
    except PybnfError as error:
        assert "'c'" in error.message
        return
    np.testing.assert_allclose(out['wt0']['Atot'], decay(100, 0.5), rtol=1e-4)
    np.testing.assert_allclose(out['koko']['Atot'], [100, 100, 100], rtol=1e-4)


@pytest.mark.bionetgen
def test_running_an_unmatched_target_raises_on_bng2_as_on_sbml(tmp_path, monkeypatch):
    """The author's ``test_simulating_an_unmatched_target_raises`` covers the SBML backends. A fit
    resumed (``pybnf -r``) from a backup written before #838 keeps the backup's models, so once
    the conf's typo is corrected and loads, only the run itself can refuse the old target."""
    monkeypatch.chdir(tmp_path)
    Path('m.bngl').write_text(BNGL)
    write_conf(['m.bngl'], 'c = 2', free='kdeg', column='Atot', extra='bngl_backend = bionetgen')
    model = load_config('job.conf').models['m']
    model.mutants = [MutationSet([Mutation('kdeh', '=', 0.0)], 'ko')]
    with pytest.raises(PybnfError, match='kdeh'):
        model.copy_with_param_set(point('kdeg')).execute(str(tmp_path), 'sim', 60)


def fitted_model(tmp_path, monkeypatch, text, perturbations, backend, free):
    """The model a fit simulates: loaded from a conf, its network generated, and set to ``free``
    (each parameter's value). Raises PybnfError if the job is refused."""
    monkeypatch.chdir(tmp_path)
    Path('m.bngl').write_text(text)
    write_conf(['m.bngl'], perturbations, free='kdeg', column='Atot',
               extra=f'bngl_backend = {backend}\noutput_dir = {tmp_path / "out"}')
    extra = ''.join(f'uniform_var = {name} 0.1 2.0\n' for name in free if name != 'kdeg')
    Path('job.conf').write_text(Path('job.conf').read_text() + extra)
    conf = load_config('job.conf')
    (tmp_path / 'out' / 'Initialize').mkdir(parents=True, exist_ok=True)
    algorithm = SimpleNamespace(config=conf, variables=conf.variables,
                                model_list=list(conf.models.values()))
    model, = algorithms.Algorithm._initialize_models(algorithm)
    monkeypatch.chdir(tmp_path)
    return model.copy_with_param_set(PSet([
        FreeParameter(name, 'uniform_var', 0.1, 2.0, value=value) for name, value in free.items()]))


@pytest.mark.parametrize('backend', BNGL_BACKENDS)
def test_a_free_parameter_defined_by_a_later_one_is_a_valid_target(tmp_path, monkeypatch, backend):
    """PyBNF writes a free parameter's value over its definition before BNG2.pl reads the model
    (``c c0`` becomes ``c 1.0``), so BNG2.pl keeps ``c`` a parameter and the condition works."""
    model = fitted_model(tmp_path, monkeypatch, LATER, 'c = 0', backend, {'kdeg': 0.5, 'c': 1.0})
    out = model.execute(str(tmp_path), 'sim', 60)
    np.testing.assert_allclose(out['wt0']['Atot'], decay(100, 0.5), rtol=1e-4)
    np.testing.assert_allclose(out['koko']['Atot'], [100, 100, 100], rtol=1e-4)


@pytest.mark.parametrize('backend', BNGL_BACKENDS)
def test_a_parameter_defined_by_a_labelled_function_is_refused_or_applied(tmp_path, monkeypatch, backend):
    """BNG2.pl reads a function with a line label (``lab: gg() = ...``), so ``pp`` becomes one too."""
    text = LATER.replace('  c c0\n  c0 1\n', '  c 1\n').replace(
        'begin reaction rules', 'begin functions\n  lab: gg() = 1+0*Atot\nend functions\n'
        'begin parameters\n  pp gg()\nend parameters\nbegin reaction rules').replace('kdeg*c', 'kdeg*c*pp')
    try:
        model = fitted_model(tmp_path, monkeypatch, text, 'pp = 0', backend, {'kdeg': 0.5})
        out = model.execute(str(tmp_path), 'sim', 60)
    except PybnfError as error:
        assert "'pp'" in error.message
        return
    np.testing.assert_allclose(out['koko']['Atot'], [100, 100, 100], rtol=1e-4)


@pytest.mark.bionetgen
def test_the_functions_agree_with_bng2pl_for_other_ways_to_write_a_definition(tmp_path):
    """Built-in functions, numbers that look like names, a continued line, an index, a label and
    ``=``, each with and without a reference to a parameter below."""
    text = LATER.replace('  c c0\n', """  c 1
  f1 exp(1)*c0
  f2 if(c0>0,2,3)
  f3 1 + \\
    c0
  f4 = 2*f3
  3 f5 = f4
  lab: p1 kdeg
  e3 2
  p2 1e3*2
  p3 1.e-3*kdeg + e3
  p4 min(kdeg,2)^2
  p5 _pi()
""")
    (tmp_path / 'm.bngl').write_text(text + 'generate_network({overwrite=>1})\n')
    bng = os.path.join(os.environ['BNGPATH'], 'BNG2.pl') if os.environ.get('BNGPATH') else 'BNG2.pl'
    subprocess.run([bng, 'm.bngl'], cwd=tmp_path, check=True, capture_output=True, timeout=120)
    net = (tmp_path / 'm.net').read_text()
    functions = net.split('begin functions')[1].split('end functions')[0]
    entities = parse_model(text)
    made = set(re.findall(r'^\s*\d+\s+(\w+)', functions, re.M)) & set(entities.parameters)
    assert made == {'f1', 'f2', 'f3', 'f4', 'f5'}
    assert set(network_function_parameters(entities.parameters, entities.observable_names)) == made
