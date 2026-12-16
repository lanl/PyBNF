"""Independent review tests for the BNGL PEtab conventions (#1108, ADR-0155).

Written by a reviewer who did not write the change. The oracle is BNG2.pl, run directly: the
parameter types in the XML it writes with ``evaluate_expressions=>0`` (``Constant`` for a
constant, ``ConstantExpression`` or a function for a parameter defined by other names), and
the species names in the network file it writes. The tests check the classifier and the
export and import paths against that oracle on a model of their own, one awkward parameter
line at a time, and check the sibling paths the author's tests do not reach: a
pre-equilibrated dose-response, a parameter that is derived in one model of two, a fixed
species written with its ``$`` in the job, a seed complex written in another molecule order,
and an alias of an ordinary parameter, which must need no BioNetGen. One test follows the
remedy that the refusal of a compartment gives (set the parameter that sizes it) through a
PyBNF fit, with BNG2.pl's trajectory as the oracle.
"""

import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from pybnf.petab import _bng_species, export_job, import_job
from pybnf.petab._bngl import parse_model
from pybnf.printing import PybnfError


def _bng2():
    path = Path(os.environ.get('BNGPATH', '')) / 'BNG2.pl'
    if not os.environ.get('BNGPATH') or not path.is_file():
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    return str(path)


def _run_bng(directory, driver, model_text):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / 'model.bngl').write_text(model_text)
    (directory / 'driver.bngl').write_text(driver)
    return subprocess.run([_bng2(), 'driver.bngl'], cwd=directory, capture_output=True,
                          text=True, check=False)


def _bng2pl_types(directory, model_text):
    """``{parameter: type}`` from BNG2.pl's XML. A parameter BNG2.pl makes a function (a
    forward reference) has no entry."""
    result = _run_bng(directory, 'readFile({file=>"model.bngl",skip_actions=>1})\n'
                                 'writeXML({evaluate_expressions=>0})\n', model_text)
    assert result.returncode == 0, result.stdout[-2000:]
    model = ET.parse(directory / 'driver.xml').getroot().find('{*}model')  # noqa: S314
    return {p.get('id'): p.get('type')
            for p in model.findall('{*}ListOfParameters/{*}Parameter')}


def _network_species(directory, model_text):
    """The species of the network BNG2.pl generates, as its .net file names them."""
    result = _run_bng(directory, 'readFile({file=>"model.bngl",skip_actions=>1})\n'
                                 'generate_network({overwrite=>1})\n', model_text)
    assert result.returncode == 0, result.stdout[-2000:]
    block = (directory / 'driver.net').read_text().split('begin species')[1]
    block = block.split('end species')[0]
    return [line.split()[1] for line in block.splitlines() if line.split('#')[0].strip()]


def _bng2pl_derived(types, name):
    return types.get(name) != 'Constant'


# ---------------------------------------------------------------------------------------------
# The classifier, one awkward parameter line per model (a BNG2.pl error aborts the whole read)
# ---------------------------------------------------------------------------------------------

def _one_block_model(block):
    return ('begin model\nbegin parameters\n' + block + '\nend parameters\n'
            'begin molecule types\n  A()\nend molecule types\n'
            'begin seed species\n  A() 1\nend seed species\n'
            'begin observables\n  Molecules Atot A()\nend observables\nend model\n')


@pytest.mark.bionetgen
@pytest.mark.parametrize('block, name', [
    pytest.param('  p1: kp 1\n  p2: kb 2*kp', 'kb', id='labels'),
    pytest.param('  1 kp 1\n  2 kb 2*kp', 'kb', id='index numbers'),
    pytest.param('  kp = 1\n  kb = 2*kp', 'kb', id='equals sign'),
    pytest.param('  kp 1\n  kb 5 # 2*kp', 'kb', id='reference only in a comment'),
    pytest.param('  kp 1\n  kb 2*\\\n  kp', 'kb', id='reference on a continued line'),
    pytest.param('  kb 2*\\\n  3', 'kb', id='number on a continued line'),
    pytest.param('  k exp (1)', 'k', id='space before a call'),
    pytest.param('  k 10**3', 'k', id='double star power'),
    pytest.param('  k if(2>1,3,4)', 'k', id='if with a comparison'),
    pytest.param('  k min(1,2,3)+sum(1,2)+avg(1,2)', 'k', id='variadic built-ins'),
    pytest.param('  k .5e-1*5.', 'k', id='bare decimal points'),
    pytest.param('  kp 1\n  kb 2*kp\n  kb 3', 'kb', id='redefined as a number'),
    pytest.param('  kp 1\n  kb 3\n  kb 2*kp', 'kb', id='redefined as an expression'),
    pytest.param('  kp 2*3\n  kb kp', 'kb', id='bare name of a constant expression'),
    pytest.param('  kb 2*late\n  late 3\n  kc 2*kb', 'kc', id='refers to a function'),
    pytest.param('  k\t2*3', 'k', id='tab separator'),
    pytest.param('  k mratio(1,2,3)', 'k', id='mratio'),
    pytest.param('  a 2\n  k mratio(a,2,3)', 'k', id='mratio of a parameter'),
])
def test_each_awkward_parameter_is_classified_as_bng2pl_types_it(tmp_path, block, name):
    text = _one_block_model(block)
    types = _bng2pl_types(tmp_path, text)
    assert parse_model(text).is_derived_parameter(name) == _bng2pl_derived(types, name)


# ---------------------------------------------------------------------------------------------
# A model of the reviewer's own, used by the export and import tests below
# ---------------------------------------------------------------------------------------------

#: Kd, kon2 and kcat2 refer to other parameters (kon2 written with =, kcat2 with a label and a
#: continued line). NA and kx are expressions of numbers only. Vc sizes the compartment. The
#: seed complex is written with its molecules in another order than BioNetGen's, and E is a
#: fixed species.
MODEL = """begin model
begin parameters
  kon 0.5
  koff 0.1
  kcat 0.2
  L0 100
  R0 50
  Vc 2
  Kd koff/kon
  kon2 = 2*kon
  lab: kcat2 kcat*\\
    3
  NA 6.022e23*1
  kx exp (1)
end parameters
begin compartments
  cell 3 Vc
end compartments
begin molecule types
  L(r)
  R(l,y~0~P)
  E()
end molecule types
begin seed species
  L(r)@cell L0
  R(y~0,l)@cell R0
  $E()@cell 1
  R(y~0,l!1)@cell.L(r!1)@cell 0
end seed species
begin observables
  Molecules RL R(l!+)
  Molecules RP R(y~P)
end observables
begin reaction rules
  L(r)@cell + R(l)@cell <-> L(r!1)@cell.R(l!1)@cell kon2, koff
  R(l!+,y~0)@cell + E()@cell -> R(l!+,y~P)@cell + E()@cell kcat2
end reaction rules
end model
"""

#: Every parameter of MODEL but koff, which the jobs below fit.
TARGETS = ['kon', 'kcat', 'L0', 'R0', 'Vc', 'Kd', 'kon2', 'kcat2', 'NA', 'kx']


@pytest.fixture(scope='module')
def oracle(tmp_path_factory):
    """BNG2.pl's types of MODEL's parameters, and the .net names of its seed species."""
    directory = tmp_path_factory.mktemp('oracle')
    types = _bng2pl_types(directory / 'types', MODEL)
    network = _network_species(directory / 'net', MODEL)
    assert {n for n in TARGETS if _bng2pl_derived(types, n)} == {'Kd', 'kon2', 'kcat2'}
    return types, network


@pytest.mark.bionetgen
def test_the_seed_names_are_the_first_names_of_bng2pls_network(oracle):
    _types, network = oracle
    seeds = _bng_species.seed_species_names(MODEL, _bng2(), 'm.bngl')
    assert len(seeds) == 4
    assert set(network[:4]) == seeds
    assert '@cell::$E()' in seeds


EXP = '# time RL\n0\t1\n1\t2\n'


def _export(directory, job_lines, model=MODEL, files=None):
    src = directory / 'src'
    src.mkdir(parents=True)
    (src / 'm.bngl').write_text(model)
    (src / 'e.exp').write_text(EXP)
    for name, text in (files or {}).items():
        (src / name).write_text(text)
    (src / 'job.conf').write_text('edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
                                  + job_lines + 'uniform_var = koff 0.01 10\n')
    return export_job(src / 'job.conf', directory / 'out')


@pytest.mark.bionetgen
@pytest.mark.parametrize('target', TARGETS)
def test_export_sets_exactly_the_parameters_bng2pl_types_constant(tmp_path, oracle, target):
    types, _network = oracle
    job = (f'condition: c, perturbations: {target} = 2\n'
           f'experiment: e1, condition: c, data: e.exp\n')
    if _bng2pl_derived(types, target):
        with pytest.raises(PybnfError) as err:
            _export(tmp_path, job)
        assert f"Condition 'c' sets '{target}', which model 'm.bngl' defines by other " \
               f"parameters" in err.value.message
        assert not (tmp_path / 'out').exists() or not any((tmp_path / 'out').iterdir())
    else:
        out = _export(tmp_path, job)
        assert f'cond_c\t{target}\t2' in (out / 'conditions.tsv').read_text().splitlines()


# ---------------------------------------------------------------------------------------------
# Import, with no species in the problem (no BioNetGen needed by PyBNF)
# ---------------------------------------------------------------------------------------------

PARAMETERS = 'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\nkoff\ttrue\t0.01\t10\t\n'
OBSERVABLES = ('observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
               'obs_RL\tRL\t1\tnormal\n')
MEASUREMENTS = ('observableId\texperimentId\ttime\tmeasurement\n'
                'obs_RL\te1\t0\t1\nobs_RL\te1\t1\t2\n')
CONDITIONS = 'conditionId\ttargetId\ttargetValue\nc_pre\tL0\t100\n'
EXPERIMENTS = 'experimentId\ttime\tconditionId\ne1\t-inf\tc_pre\ne1\t0\tc_post\n'


def _write_problem(directory, model=MODEL, mapping=None, parameters=PARAMETERS,
                   conditions=CONDITIONS, experiments=EXPERIMENTS):
    directory.mkdir(parents=True)
    tables = [('parameter_files', 'parameters.tsv', parameters),
              ('observable_files', 'observables.tsv', OBSERVABLES),
              ('measurement_files', 'measurements.tsv', MEASUREMENTS),
              ('condition_files', 'conditions.tsv', conditions),
              ('experiment_files', 'experiments.tsv', experiments),
              ('mapping_files', 'mapping.tsv', mapping)]
    yaml = 'format_version: 2.0.0\n'
    for key, name, text in tables:
        if text is not None:
            (directory / name).write_text(text)
            yaml += f'{key}:\n  - {name}\n'
    (directory / 'm.bngl').write_text(model)
    (directory / 'problem.yaml').write_text(
        yaml + 'model_files:\n  m:\n    location: m.bngl\n    language: bngl\n')
    return directory / 'problem.yaml'


def _imported_conf(tmp_path, **problem):
    out = import_job(_write_problem(tmp_path / 'petab', **problem), tmp_path / 'imported')
    return (Path(out) / 'imported.conf').read_text()


def _import_refusal(tmp_path, **problem):
    with pytest.raises(PybnfError) as err:
        import_job(_write_problem(tmp_path / 'petab', **problem), tmp_path / 'imported')
    assert not any((tmp_path / 'imported').iterdir())
    return err.value.message


@pytest.mark.bionetgen
@pytest.mark.parametrize('target', TARGETS)
def test_import_accepts_exactly_the_condition_targets_bng2pl_types_constant(tmp_path, oracle,
                                                                           target):
    types, _network = oracle
    problem = {'conditions': CONDITIONS + f'c_post\t{target}\t2\n'}
    if _bng2pl_derived(types, target):
        message = _import_refusal(tmp_path, **problem)
        assert f"Condition 'c_post' sets '{target}', which the BNGL model m.bngl defines by " \
               f"other parameters" in message
    else:
        assert f'perturbations: {target} = 2' in _imported_conf(tmp_path, **problem)


@pytest.mark.bionetgen
@pytest.mark.parametrize('target', TARGETS)
def test_import_fixes_exactly_the_parameters_bng2pl_types_constant(tmp_path, oracle, target):
    types, _network = oracle
    problem = {'parameters': PARAMETERS + f'{target}\tfalse\t\t\t3\n',
               'conditions': CONDITIONS + 'c_post\tL0\t50\n'}
    if target == 'L0':
        # c_pre sets L0, and PEtab allows no condition target in the parameters table (#956;
        # libpetab's lint calls the row extraneous): the import refuses it, saying why.
        message = _import_refusal(tmp_path, **problem)
        assert "'L0' (fixed): the condition 'c_pre' sets it" in message
    elif _bng2pl_derived(types, target):
        message = _import_refusal(tmp_path, **problem)
        assert f"The parameters table lists '{target}' (fixed)" in message
    else:
        _imported_conf(tmp_path, **problem)
        copy = parse_model((tmp_path / 'imported' / 'm.bngl').read_text())
        assert float(copy.parameters[target]) == 3


@pytest.mark.bionetgen
def test_import_of_a_fixed_mratio_constant_is_not_refused(tmp_path):
    # BNG2.pl types 'km mratio(1,2,3)' Constant, so fixing it in the parameters table is
    # allowed, as for any constant, and the copy of the model holds the table's value.
    model = MODEL.replace('  kx exp (1)\n', '  kx exp (1)\n  km mratio(1,2,3)\n')
    assert _bng2pl_types(tmp_path / 'types', model)['km'] == 'Constant'
    _imported_conf(tmp_path, model=model, parameters=PARAMETERS + 'km\tfalse\t\t\t6\n',
                   conditions=CONDITIONS + 'c_post\tL0\t50\n')
    copy = parse_model((tmp_path / 'imported' / 'm.bngl').read_text())
    assert float(copy.parameters['km']) == 6


def test_import_with_an_alias_of_an_ordinary_parameter_runs_no_bionetgen(tmp_path,
                                                                        monkeypatch):
    def no_bng2pl(*args, **kwargs):
        raise AssertionError('BNG2.pl was run for a problem that names no species')
    monkeypatch.setattr(_bng_species, '_run', no_bng2pl)
    monkeypatch.delenv('BNGPATH', raising=False)
    conf = _imported_conf(
        tmp_path, mapping='petabEntityId\tmodelEntityId\nsize\tVc\nrate\tkon\n',
        conditions=CONDITIONS + 'c_post\tsize\t4\nc_post\trate\t0.2\n')
    assert 'condition: c_post, perturbations: Vc = 4, kon = 0.2' in conf


def _rl_at(directory, vc):
    """RL at times 0, 1 and 5 from BNG2.pl, after MODEL with koff = 1 is pre-equilibrated with
    L0 = 100, and Vc is then set to ``vc`` (or left alone, for None)."""
    actions = ('generate_network({overwrite=>1})\nsetParameter("L0",100)\n'
               'simulate({method=>"ode",steady_state=>1,t_end=>1e6,n_steps=>1,suffix=>"pre"})\n'
               + (f'setParameter("Vc",{vc})\n' if vc is not None else '')
               + 'simulate({method=>"ode",sample_times=>[0,1,5],suffix=>"e1"})\n')
    result = _run_bng(directory, 'readFile({file=>"model.bngl",skip_actions=>1})\n' + actions,
                      MODEL.replace('  koff 0.1\n', '  koff 1\n'))
    assert result.returncode == 0, result.stdout[-2000:]
    rows = (directory / 'driver_e1.gdat').read_text().splitlines()[1:]
    return [float(row.split()[1]) for row in rows]


@pytest.mark.bionetgen
@pytest.mark.bngsim
@pytest.mark.xfail(strict=True, raises=AssertionError,
                   reason='#1109: on the bngsim .net backend the fit drops a condition that '
                          'sets the parameter sizing a compartment, with only a log warning '
                          '(net_model.py setParameter ... failed - param not found), because '
                          'BNG2.pl folded the volume factor into the rate constants. Following '
                          "rule 3's remedy therefore gives a silently wrong fit")
def test_the_compartment_remedy_changes_the_fit_on_the_bngsim_backend(tmp_path):
    # Rule 3 says: set the parameter that sizes the compartment instead. BNG2.pl, the oracle,
    # shows that setting Vc = 4 after the pre-equilibration changes RL.
    honoured, ignored = _rl_at(tmp_path / 'vc4', 4), _rl_at(tmp_path / 'vc', None)
    assert honoured[1] < ignored[1] - 1
    data = [1, 2, 3]
    candidates = {}
    for name, rl in (('honoured', honoured), ('ignored', ignored)):
        total = sum((x - y) ** 2 for x, y in zip(rl, data))
        candidates[name] = (total, total / 2)
    out = import_job(_write_problem(tmp_path / 'petab',
                                    conditions=CONDITIONS + 'c_post\tVc\t4\n'),
                     tmp_path / 'job')
    (out / 'e1.exp').write_text('# time\tRL\n0\t1\n1\t2\n5\t3\n')
    conf = (out / 'imported.conf').read_text()
    conf = conf.replace('uniform_var = koff 0.01 10', 'uniform_var = koff 1 1.000001')
    conf = '\n'.join(line for line in conf.splitlines()
                     if not line.startswith(('output_dir', 'population_size', 'max_iterations')))
    (out / 'fit.conf').write_text(conf + '\noutput_dir = out\npopulation_size = 2\n'
                                  'max_iterations = 1\nparallel_count = 1\n'
                                  'bngl_backend = bngsim\n')
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join(
        [str(Path(__file__).resolve().parents[1])] + [p for p in [env.get('PYTHONPATH')] if p])
    run = subprocess.run([sys.executable, '-m', 'pybnf', '-c', 'fit.conf', '-o'], cwd=out,
                         capture_output=True, text=True, timeout=600, env=env)
    if run.returncode != 0:
        raise RuntimeError(run.stdout[-3000:] + run.stderr[-3000:])
    best = (out / 'out' / 'Results' / 'sorted_params_final.txt').read_text().splitlines()
    objective = float(dict(zip(best[0].lstrip('#').split(), best[1].split()))['Obj'])
    matched = [name for name, values in candidates.items()
               if any(objective == pytest.approx(v, rel=1e-5) for v in values)]
    if not matched:
        raise RuntimeError(f'objective {objective} matches neither BNG2.pl candidate '
                           f'{candidates}')
    assert matched == ['honoured']


def test_import_refuses_a_compartment_aliased_in_a_preequilibration(tmp_path):
    message = _import_refusal(
        tmp_path, mapping='petabEntityId\tmodelEntityId\nvolume\tcell\n',
        conditions='conditionId\ttargetId\ttargetValue\nc_pre\tvolume\t2\nc_post\tL0\t50\n')
    assert ("Condition 'c_pre' sets the size of the compartment 'cell' (as 'volume') of the "
            "BNGL model m.bngl.") in message


# ---------------------------------------------------------------------------------------------
# Species names: a seed complex written another way, and a fixed species written with its $
# ---------------------------------------------------------------------------------------------

USER_COMPLEX = 'R(y~0,l!1)@cell.L(r!1)@cell'


def _bng_complex(network):
    """BioNetGen's name for the seed complex, from its .net file, where the seed species come
    first, in the order of the seed species block."""
    [name] = [n for n in network[:4] if '!' in n]
    return name


@pytest.mark.bionetgen
def test_import_refuses_a_seed_complex_in_the_users_order_and_names_bioNetGens(tmp_path,
                                                                              oracle):
    _types, network = oracle
    bng_name = _bng_complex(network)
    wash = {'conditions': CONDITIONS + 'c_post\twashed\t0\n'}
    message = _import_refusal(tmp_path, mapping=f'petabEntityId\tmodelEntityId\n'
                                                f'washed\t{USER_COMPLEX}\n', **wash)
    assert f"maps 'washed' to '{USER_COMPLEX}', which is not a seed species" in message
    assert f"BioNetGen writes that seed species as '{bng_name}'." in message
    conf = _imported_conf(tmp_path / 'named', mapping=f'petabEntityId\tmodelEntityId\n'
                                                      f'washed\t{bng_name}\n', **wash)
    assert f'condition: c_post, perturbations: "{bng_name}" = 0' in conf


@pytest.mark.bionetgen
@pytest.mark.parametrize('written', ['$E()@cell', '@cell::$E()', 'E()@cell'])
def test_export_names_a_fixed_species_as_the_network_does_and_imports_it(tmp_path, oracle,
                                                                       written):
    _types, network = oracle
    assert '@cell::$E()' in network
    out = _export(tmp_path, 'condition: pre, perturbations: L0 = 100\n'
                            f'condition: wash, perturbations: "{written}" = 0\n'
                            'experiment: e1, preequilibrate: pre, condition: wash, '
                            'data: e.exp\n')
    rows = (out / 'mapping.tsv').read_text().splitlines()
    assert rows[1].split('\t')[1] == '@cell::$E()'
    conf = (Path(import_job(out / 'problem.yaml', tmp_path / 'imported'))
            / 'imported.conf').read_text()
    assert 'condition: wash, perturbations: "@cell::$E()" = 0' in conf


@pytest.mark.bionetgen
def test_export_names_a_seed_complex_as_the_network_does_and_imports_it(tmp_path, oracle):
    _types, network = oracle
    out = _export(tmp_path, 'condition: pre, perturbations: L0 = 100\n'
                            f'condition: wash, perturbations: "{USER_COMPLEX}" = 0\n'
                            'experiment: e1, preequilibrate: pre, condition: wash, '
                            'data: e.exp\n')
    rows = (out / 'mapping.tsv').read_text().splitlines()
    assert rows[1].split('\t')[1] == _bng_complex(network)
    import_job(out / 'problem.yaml', tmp_path / 'imported')


# ---------------------------------------------------------------------------------------------
# Siblings: a pre-equilibrated dose-response, and a parameter derived in one model of two
# ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize('swept, refused', [('kon2', True), ('kx', False), ('Vc', False)])
def test_a_preequilibrated_dose_response_sweeps_only_a_constant(tmp_path, swept, refused):
    job = ('condition: pre, perturbations: L0 = 100\n'
           'experiment: scan, type: parameter_scan, preequilibrate: pre, t_end: 10, '
           'data: dose.exp\n')
    files = {'dose.exp': f'# {swept} RL\n1\t1\n2\t2\n'}
    if refused:
        with pytest.raises(PybnfError) as err:
            _export(tmp_path, job, files=files)
        assert f"Experiment 'scan' sweeps '{swept}', which model 'm.bngl' defines by other " \
               f"parameters" in err.value.message
        assert not (tmp_path / 'out').exists() or not any((tmp_path / 'out').iterdir())
    else:
        out = _export(tmp_path, job, files=files)
        assert f'cond_scan_0\t{swept}\t1' in (out / 'conditions.tsv').read_text().splitlines()


#: MODEL with kon2 a number, so kon2 is derived only in the second model of the problem.
CONSTANT_KON2 = MODEL.replace('  kon2 = 2*kon\n', '  kon2 = 1\n')


def _write_two_model_problem(directory, condition_model, parameters=PARAMETERS):
    """Model a has kon2 = 1, model b has kon2 = 2*kon. Condition c_kon2 sets kon2 in the
    experiment of ``condition_model`` only."""
    directory.mkdir(parents=True)
    (directory / 'a.bngl').write_text(CONSTANT_KON2)
    (directory / 'b.bngl').write_text(MODEL)
    other = 'b' if condition_model == 'a' else 'a'
    tables = {
        'parameters.tsv': parameters,
        'observables.tsv': OBSERVABLES,
        'measurements.tsv': 'observableId\texperimentId\tmodelId\ttime\tmeasurement\n'
                            f'obs_RL\te1\t{condition_model}\t0\t1\n'
                            f'obs_RL\te2\t{other}\t0\t1\n',
        'conditions.tsv': 'conditionId\ttargetId\ttargetValue\nc_kon2\tkon2\t3\n',
        'experiments.tsv': 'experimentId\ttime\tconditionId\ne1\t0\tc_kon2\n'}
    for name, text in tables.items():
        (directory / name).write_text(text)
    (directory / 'problem.yaml').write_text(
        'format_version: 2.0.0\nparameter_files:\n  - parameters.tsv\n'
        'observable_files:\n  - observables.tsv\nmeasurement_files:\n  - measurements.tsv\n'
        'condition_files:\n  - conditions.tsv\nexperiment_files:\n  - experiments.tsv\n'
        'model_files:\n  a:\n    location: a.bngl\n    language: bngl\n'
        '  b:\n    location: b.bngl\n    language: bngl\n')
    return directory / 'problem.yaml'


def test_a_parameter_derived_in_one_model_of_two(tmp_path):
    # The condition applies only where kon2 is a number: accepted.
    out = import_job(_write_two_model_problem(tmp_path / 'p1', 'a'), tmp_path / 'i1')
    assert 'condition: c_kon2, model: a.bngl, perturbations: kon2 = 3' in \
        (Path(out) / 'imported.conf').read_text()
    # The condition applies where kon2 is 2*kon: refused, naming that model.
    with pytest.raises(PybnfError) as err:
        import_job(_write_two_model_problem(tmp_path / 'p2', 'b'), tmp_path / 'i2')
    assert "Condition 'c_kon2' sets 'kon2', which the BNGL model b.bngl defines by other " \
           "parameters ('kon2 2*kon')" in err.value.message
    # The parameters table is global, so a row for kon2 is refused whichever model it means.
    with pytest.raises(PybnfError) as err:
        import_job(_write_two_model_problem(tmp_path / 'p3', 'a',
                                            PARAMETERS + 'kon2\tfalse\t\t\t3\n'),
                   tmp_path / 'i3')
    assert "the parameter 'kon2' that the BNGL model b.bngl defines by other parameters" \
        in err.value.message
