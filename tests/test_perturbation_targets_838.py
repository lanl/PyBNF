"""A mutant or condition target that matches no model id is refused at load (#838).

It used to be skipped on every SBML and Antimony path, and on BNG2.pl for an ``=`` target, so
perturbed data were scored against the unperturbed simulation. The simulated values are checked
against the closed form A(t) = 100 exp(-k c t), not against PyBNF's own output.
"""
import os
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pybnf import algorithms
from pybnf._bngl_parameters import network_function_parameters, parameter_definitions
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter, Mutation, MutationSet, PSet
from pybnf.pybnf import load_config

ROOT = Path(__file__).resolve().parent.parent

SBML = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="decay">
    <listOfCompartments><compartment id="cell" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="cell" initialAmount="100" hasOnlySubstanceUnits="true"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters><parameter id="kdeg" value="0.5" constant="true"/>
      <parameter id="c" value="1" constant="true"/></listOfParameters>
    <listOfReactions><reaction id="R" reversible="false" fast="false">
      <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
      <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
        <apply><times/><ci>kdeg</ci><ci>c</ci><ci>A</ci></apply></math></kineticLaw>
    </reaction></listOfReactions>
  </model>
</sbml>
"""
ANTIMONY = """model decay
  compartment cell = 1;
  substanceOnly species A in cell;
  A = 100; kdeg = 0.5; c = 1;
  R: A => ; kdeg*c*A;
end
"""
BNGL = """begin model
begin parameters
  kdeg 0.5
  c 1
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

BACKENDS = [
    pytest.param('decay.xml', 'sbml_backend = roadrunner', marks=pytest.mark.roadrunner, id='roadrunner'),
    pytest.param('decay.xml', 'sbml_backend = bngsim', marks=pytest.mark.bngsim_sbml, id='bngsim-sbml'),
    pytest.param('decay.ant', '', marks=pytest.mark.bngsim_antimony, id='antimony'),
    pytest.param('decay.bngl', 'bngl_backend = bionetgen', marks=pytest.mark.bionetgen, id='bng2'),
    pytest.param('decay.bngl', 'bngl_backend = bngsim', marks=[pytest.mark.bngsim, pytest.mark.bionetgen],
                 id='bngsim-bngl'),
]
SBML_BACKENDS = BACKENDS[:3]


def load(tmp_path, monkeypatch, model, backend, perturbations, job_type='de', extra=''):
    monkeypatch.chdir(tmp_path)
    Path(model).write_text({'xml': SBML, 'ant': ANTIMONY, 'bngl': BNGL}[model.rsplit('.', 1)[1]])
    column = 'Atot' if model.endswith('.bngl') else 'A'
    for name in ('wt', 'ko'):
        Path(f'{name}.exp').write_text(f'# time {column} {column}_SD\n0 100 1\n1 60 1\n2 40 1\n')
    Path('job.conf').write_text(f"""edition = 2
model: {model}
{backend}
job_type = {job_type}
objective = chi_sq
population_size = 4
max_iterations = 1
condition: ko, perturbations: {perturbations}
experiment: wt, data: wt.exp
{extra or 'experiment: ko, condition: ko, data: ko.exp'}
uniform_var = kdeg 0.1 2.0
""")
    return load_config('job.conf')


@pytest.mark.parametrize('job_type', ['de', 'check'])
@pytest.mark.parametrize('perturbation', ['kdeh = 0', 'kdeh * 2', 'KDEG = 0'])
@pytest.mark.parametrize('model, backend', BACKENDS)
def test_unmatched_target_is_refused(tmp_path, monkeypatch, model, backend, perturbation, job_type):
    target = perturbation.split()[0]
    with pytest.raises(PybnfError) as err:
        load(tmp_path, monkeypatch, model, backend, perturbation, job_type)
    assert f"Condition 'ko' perturbs '{target}'" in err.value.message
    assert "did you mean 'kdeg'" in err.value.message


@pytest.mark.parametrize('model, backend', BACKENDS)
def test_every_unmatched_target_is_named_and_matched_ones_are_not(tmp_path, monkeypatch, model, backend):
    with pytest.raises(PybnfError, match=r"perturbs 'zzz1', 'zzz2', but"):
        load(tmp_path, monkeypatch, model, backend, 'zzz1 = 0, c = 2, zzz2 = 0')


@pytest.mark.parametrize('model, backend', SBML_BACKENDS)
@pytest.mark.parametrize('target, reason', [('cell', "'cell' is a compartment"), ('"A()"', 'has no species')])
def test_compartment_and_bngl_pattern_are_refused_for_sbml(tmp_path, monkeypatch, model, backend, target, reason):
    with pytest.raises(PybnfError) as err:
        load(tmp_path, monkeypatch, model, backend, f'{target} = 2')
    assert reason in err.value.message


@pytest.mark.parametrize('model, backend', SBML_BACKENDS)
def test_preequilibration_condition_is_checked_at_load(tmp_path, monkeypatch, model, backend):
    with pytest.raises(PybnfError, match="Condition 'ko' perturbs 'kdeh'"):
        load(tmp_path, monkeypatch, model, backend, 'kdeh = 0',
             extra='experiment: ko, preequilibrate: ko, data: ko.exp')


@pytest.mark.parametrize('model, backend', SBML_BACKENDS)
@pytest.mark.parametrize('perturbation, amount, rate', [
    ('kdeg = 0', 100, 0.0), ('c * 3', 100, 1.5), ('A = 40', 40, 0.5), ('A / 2, c = 2', 50, 1.0)])
def test_matched_target_reaches_the_simulation(tmp_path, monkeypatch, model, backend, perturbation, amount, rate):
    conf = load(tmp_path, monkeypatch, model, backend, perturbation)
    run = conf.models['decay'].copy_with_param_set(
        PSet([FreeParameter('kdeg', 'uniform_var', 0.1, 2.0, value=0.5)]))
    out = run.execute(str(tmp_path), 'sim', 60)
    column = 'A'
    t = out['koko']['time']
    np.testing.assert_allclose(out['koko'][column], amount * np.exp(-rate * t), rtol=1e-4)
    np.testing.assert_allclose(out['wt'][column], 100 * np.exp(-0.5 * t), rtol=1e-4)


@pytest.mark.parametrize('model, backend', SBML_BACKENDS)
def test_simulating_an_unmatched_target_raises(tmp_path, monkeypatch, model, backend):
    """A model that did not pass a load (an older backup, a Python caller) is refused as well."""
    conf = load(tmp_path, monkeypatch, model, backend, 'c = 2')
    base = conf.models['decay']
    base.mutants = [m for m in base.mutants if m.suffix != 'ko']
    base.add_mutant(MutationSet([Mutation('kdeh', '=', 0.0)], 'ko'))
    run = base.copy_with_param_set(PSet([FreeParameter('kdeg', 'uniform_var', 0.1, 2.0, value=0.5)]))
    with pytest.raises(PybnfError, match="'ko' perturbs 'kdeh'"):
        run.execute(str(tmp_path), 'sim', 60)


@pytest.mark.roadrunner
@pytest.mark.parametrize('target, refused', [('kdeg', False), ('Kdeg', True)])
def test_legacy_mutant_line(tmp_path, monkeypatch, target, refused):
    monkeypatch.chdir(tmp_path)
    Path('decay.xml').write_text(SBML)
    for name in ('tc', 'tcko'):
        Path(f'{name}.exp').write_text('# time A A_SD\n0 100 1\n1 60 1\n2 40 1\n')
    Path('job.conf').write_text(f"""model = decay.xml : tc.exp
time_course = time: 2, step: 1, model: decay, suffix: tc
mutant = decay ko {target}=0 : tcko.exp
fit_type = de
objfunc = chi_sq
population_size = 4
max_iterations = 1
uniform_var = kdeg 0.1 2.0
""")
    if refused:
        with pytest.raises(PybnfError, match="Mutant 'ko' perturbs 'Kdeg'"):
            load_config('job.conf')
    else:
        assert [m.suffix for m in load_config('job.conf').models['decay'].mutants] == ['', 'ko']


@pytest.mark.parametrize('name', ['yeast.conf', 'yeast_ade.conf', 'yeast_simple.conf'])
def test_yeast_example_mutants_name_model_ids(name):
    """Read with regular expressions, so the check does not go through PyBNF."""
    folder = ROOT / 'examples' / 'yeast_cell_cycle'
    ids = set(re.findall(r'<(?:species|parameter)\b[^>]*?\sid="(\w+)"', (folder / 'yeast.xml').read_text()))
    assert {'CLN3', 'ks_k2'} <= ids
    targets = set()
    for line in (folder / name).read_text().splitlines():
        if re.match(r'\s*mutant\s*=', line):
            targets.update(re.findall(r'\s(\w+)\s*[=*/+-]', line.split(':')[0].split('=', 1)[1]))
    assert len(targets) > 5
    assert targets <= ids


ORDERED = """begin model
begin parameters
  kdeg 0.5
  c c0
  d 2*c
  e 3*kdeg
  c0 1
  g 1 + c0
end parameters
begin parameters
  z 1 + g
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
begin parameters
  fobs 1+Atot*0
  fo2 fobs*2
  after 5*exp(0)
end parameters
begin functions
  ff() 2*kdeg
end functions
begin reaction rules
  A() -> 0 kdeg*c*d*e*g*z*fobs*fo2*after
end reaction rules
end model
begin actions
generate_network({overwrite=>1})
end actions
"""


@pytest.mark.bionetgen
def test_the_parameters_said_to_become_functions_are_the_ones_bng2pl_makes(tmp_path):
    """The oracle is the .net file BNG2.pl writes for the same model."""
    (tmp_path / 'm.bngl').write_text(ORDERED)
    subprocess.run([os.environ.get('BNGPATH', '') + '/BNG2.pl' if os.environ.get('BNGPATH') else 'BNG2.pl',
                    'm.bngl'], cwd=tmp_path, check=True, capture_output=True, timeout=120)
    net = (tmp_path / 'm.net').read_text()
    block = {kind: set(re.findall(r'^\s*\d+\s+(\w+)', net.split(f'begin {kind}')[1].split(f'end {kind}')[0], re.M))
             for kind in ('parameters', 'functions')}
    parameters = {d.name: d.rhs for d in parameter_definitions(ORDERED.splitlines())}
    causes = network_function_parameters(parameters, {'Atot', 'ff'})
    assert causes == {'c': 'c0', 'd': 'c', 'fobs': 'Atot', 'fo2': 'fobs'}
    assert set(causes) == set(parameters) & block['functions']
    assert set(parameters) - set(causes) == set(parameters) & block['parameters']


@pytest.mark.parametrize('model, backend', BACKENDS[3:])
def test_a_bngl_parameter_that_becomes_a_function_is_refused_with_the_remedy(tmp_path, monkeypatch, model, backend):
    monkeypatch.setitem(globals(), 'BNGL', BNGL.replace('  c 1\n', '  c c0\n  c0 1\n'))
    with pytest.raises(PybnfError) as err:
        load(tmp_path, monkeypatch, model, backend, 'c = 0')
    assert "define it above 'c' in the model file" in err.value.message
    # The parameter it is computed from is still a valid target.
    load(tmp_path, monkeypatch, model, backend, 'c0 = 0')


@pytest.mark.parametrize('definitions, target, hint', [
    # The definition to move is c's, not d's: c is already above d.
    ('c c0\n  d 2*c\n  c0 1', 'd', "define it above 'c' in the model file"),
    # BNG2.pl refuses these two. The load must end with an error, not loop.
    ('c d\n  d c', 'd', "define it above"),
    ('c c', 'c', "define it above"),
])
@pytest.mark.bionetgen
def test_the_hint_names_the_definition_to_move(tmp_path, monkeypatch, definitions, target, hint):
    monkeypatch.setitem(globals(), 'BNGL', BNGL.replace('  c 1\n', f'  {definitions}\n'))
    with pytest.raises(PybnfError) as err:
        load(tmp_path, monkeypatch, 'decay.bngl', 'bngl_backend = bionetgen', f'{target} = 0')
    assert hint in err.value.message and f"perturbs '{target}'" in err.value.message


DERIVED = BNGL.replace('  c 1\n', '  c0 1\n  c c0*1\n  A0 c0*100\n').replace('A() 100', 'A() A0')


@pytest.mark.parametrize('perturbation, amount, rate', [
    ('c = 0', 100, 0.0), ('c = 3', 100, 1.5), ('A0 = 40', 40, 0.5), ('c0 = 2', 200, 1.0),
    ('c0 = 2, c = 1', 200, 0.5)])
@pytest.mark.parametrize('model, backend', BACKENDS[3:])
def test_a_bngl_parameter_defined_by_one_above_it_is_set(tmp_path, monkeypatch, model, backend,
                                                         perturbation, amount, rate):
    """#832, and the remedy the refusal above gives. BNG2.pl writes ``c c0*1`` to the .net file as
    an expression, which ``NetModel`` used to leave as it was. The fit's own network model runs."""
    monkeypatch.setitem(globals(), 'BNGL', DERIVED)
    conf = load(tmp_path, monkeypatch, model, backend + f'\noutput_dir = {tmp_path / "out"}', perturbation)
    (tmp_path / 'out' / 'Initialize').mkdir(parents=True)
    net, = algorithms.Algorithm._initialize_models(SimpleNamespace(
        config=conf, variables=conf.variables, model_list=list(conf.models.values())))
    monkeypatch.chdir(tmp_path)
    out = net.copy_with_param_set(
        PSet([FreeParameter('kdeg', 'uniform_var', 0.1, 2.0, value=0.5)])).execute(str(tmp_path), 'sim', 60)
    t = np.arange(3)
    np.testing.assert_allclose(out['koko']['Atot'], amount * np.exp(-rate * t), rtol=1e-4)
    np.testing.assert_allclose(out['wt']['Atot'], 100 * np.exp(-0.5 * t), rtol=1e-4)

