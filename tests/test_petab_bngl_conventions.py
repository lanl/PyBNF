"""What a PEtab problem may name in a BNGL model, so it can be checked without the network.

Generating a BNGL model's reaction network can be slow, may never finish, and BNG2.pl cuts it
short without a message at ``max_iter``. So PyBNF's PEtab export and import hold a problem
with a BNGL model to four rules, and refuse one that breaks them:

1. Data are compared only to observables and functions, never to a species. A formula or a
   placeholder value may not refer to a mapping-table alias of a species.
2. A species the mapping table names is a seed species, written as BioNetGen writes it.
3. A compartment is not a condition target.
4. A parameter defined by other parameters (``kb 2*kp``) is algebraic: neither a condition
   target nor a parameters-table entry.

The oracle is BNG2.pl, run directly: the names in the network file it writes, the parameter
types in its XML, what ``setParameter`` does to a compartment and to a derived parameter, and
the amounts in its ``.cdat`` and ``.gdat`` files. Each refusal is checked for the name it
gives, and each remedy a message gives is followed to show that it works.
"""

import math
import os
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from pybnf.petab import export_job, import_job
from pybnf.petab._bng_species import seed_species_names
from pybnf.petab._bngl import parse_model
from pybnf.printing import PybnfError

_CORPUS = Path(__file__).parent / 'petab_fixtures' / 'bngl_corpus'


def _bng2():
    path = Path(os.environ.get('BNGPATH', '')) / 'BNG2.pl'
    if not os.environ.get('BNGPATH') or not path.is_file():
        pytest.skip('BNG2.pl not found (set BNGPATH)')
    return str(path)


def _run_bng(directory, name, text):
    """Write ``text`` to ``directory / name`` and run BNG2.pl on it."""
    (directory / name).write_text(text)
    return subprocess.run([_bng2(), name], cwd=directory, capture_output=True, text=True,
                          check=False)


def _net_species(directory, model):
    """The species of the network BNG2.pl generates for ``model``, as the .net file names
    them, in its order."""
    result = _run_bng(directory, 'net.bngl', model + 'generate_network({overwrite=>1})\n')
    assert result.returncode == 0, result.stdout[-2000:]
    block = (directory / 'net.net').read_text().split('begin species')[1].split('end species')[0]
    return [line.split()[1] for line in block.splitlines() if line.split('#')[0].strip()]


def _message(excinfo):
    """What the user sees: the message and its hints."""
    return excinfo.value.message


#: kb and k3 are derived parameters (kb refers to kp, k3 to kb). V sizes the compartment.
#: Avo and ke are expressions of numbers only, so they are constants.
MODEL = """begin model
begin parameters
  kp 0.5
  ku 0.1
  A0 100
  B0 50
  V 1
  kb 2*kp
  k3 kb*2
  Avo 6.022e23*1
  ke exp(1)
end parameters
begin compartments
  cyt 3 V
end compartments
begin molecule types
  A(b,s~u~p)
  B(a)
  X()
end molecule types
begin seed species
  A(s~u,b)@cyt A0
  $B(a)@cyt B0
  X()@cyt 1
end seed species
begin observables
  Molecules Ap A(s~p)
end observables
begin reaction rules
  A(s~u)@cyt -> A(s~p)@cyt kp
  A(s~p)@cyt -> A(s~u)@cyt ku
  A(b)@cyt + B(a)@cyt <-> A(b!1)@cyt.B(a!1)@cyt kb, k3
end reaction rules
end model
"""

#: The species of MODEL's network, as BNG2.pl 2.9.5 names them in the .net file (checked by
#: test_the_species_names_are_bng2pls). The first three are the seed species.
SEED_A, SEED_B, SEED_X = '@cyt::A(b,s~u)', '@cyt::$B(a)', '@cyt::X()'
RULE_MADE = '@cyt::A(b,s~p)'

#: MODEL with RULE_MADE added to its seed species with an amount of 0, as the refusal of a
#: species that only the rules make says to do. Written another way than BioNetGen's.
SEEDED_MODEL = MODEL.replace('  X()@cyt 1\n', '  X()@cyt 1\n  A(s~p,b)@cyt 0\n')


def test_the_species_names_are_bng2pls(tmp_path):
    network = _net_species(tmp_path, MODEL)
    assert network[:3] == [SEED_A, SEED_B, SEED_X]
    assert RULE_MADE in network[3:]
    # The reader of the seed species names returns the same names.
    assert seed_species_names(MODEL, _bng2(), 'm.bngl') == {SEED_A, SEED_B, SEED_X}
    assert seed_species_names(SEEDED_MODEL, _bng2(), 'm.bngl') == {
        SEED_A, SEED_B, SEED_X, RULE_MADE}


# ---------------------------------------------------------------------------------------------
# The BioNetGen behaviour the rules rest on (BNG2.pl as the oracle)
# ---------------------------------------------------------------------------------------------

DECAY = """begin model
begin parameters
  k1 0.1
  k2 2*k1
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
  A() -> 0 k2
end reaction rules
end model
generate_network({overwrite=>1})
simulate({method=>"ode",suffix=>"p1",t_end=>1,n_steps=>1})
"""


@pytest.mark.parametrize('actions, expected', [
    # k1 changes at t = 1: k2 follows it, from 0.2 to 2
    ('setParameter("k1",1)\n', 100 * math.exp(-0.2) * math.exp(-2)),
    # k2 was set before the start: it no longer follows k1, and stays 0.5
    (None, 100 * math.exp(-1.0)),
], ids=['recomputed', 'replaced'])
def test_bng2pl_computes_a_derived_parameter_again(tmp_path, actions, expected):
    text = DECAY
    if actions is None:
        text = text.replace('generate_network', 'setParameter("k2",0.5)\ngenerate_network')
        actions = 'setParameter("k1",1)\n'
    result = _run_bng(tmp_path, 'm.bngl', text + actions
                      + 'simulate({method=>"ode",suffix=>"p2",t_start=>1,t_end=>2,n_steps=>1,'
                        'continue=>1})\n')
    assert result.returncode == 0, result.stdout[-2000:]
    gdat = np.loadtxt(tmp_path / 'm_p2.gdat', ndmin=2)
    assert gdat[-1, 0] == 2
    assert gdat[-1, 1] == pytest.approx(expected, rel=1e-6)


#: Two species in a compartment sized by V. In BioNetGen a bimolecular rate constant is
#: divided by the volume, so with A(0) = B(0) = n, A(t) = n / (1 + k n t / V).
VOLUME = """begin model
begin parameters
  k 0.01
  V 1
end parameters
begin compartments
  c 3 V
end compartments
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A()@c 10
  B()@c 10
end seed species
begin observables
  Molecules Atot A()
end observables
begin reaction rules
  A()@c + B()@c -> 0 k
end reaction rules
end model
"""


def test_bng2pl_cannot_set_a_compartment_but_can_set_its_size_parameter(tmp_path):
    refused = _run_bng(tmp_path, 'c.bngl', VOLUME + 'setParameter("c",2)\n')
    assert refused.returncode != 0
    assert 'Parameter c not defined' in refused.stdout + refused.stderr
    # The remedy: set the parameter that sizes the compartment.
    done = _run_bng(tmp_path, 'v.bngl', VOLUME + 'setParameter("V",2)\n'
                    'generate_network({overwrite=>1})\n'
                    'simulate({method=>"ode",t_end=>10,n_steps=>1})\n')
    assert done.returncode == 0, done.stdout[-2000:]
    a_at_10 = np.loadtxt(tmp_path / 'v.gdat', ndmin=2)[-1, 1]
    assert a_at_10 == pytest.approx(10 / (1 + 0.01 * 10 * 10 / 2), rel=1e-6)


def test_a_species_observable_gives_the_species_amount(tmp_path):
    # The remedy for comparing data to a species (rule 1): a Species observable whose pattern
    # is the species name has the amounts BNG2.pl writes for that species to its .cdat file.
    network = _net_species(tmp_path, MODEL)
    observables = ''.join(f'  Species S{i} {name}\n' for i, name in enumerate(network, 1))
    result = _run_bng(tmp_path, 'm.bngl',
                      MODEL.replace('end observables', observables + 'end observables')
                      + 'generate_network({overwrite=>1})\n'
                        'simulate({method=>"ode",t_end=>5,n_steps=>5,print_CDAT=>1})\n')
    assert result.returncode == 0, result.stdout[-2000:]
    header = (tmp_path / 'm.gdat').read_text().splitlines()[0].split()[1:]
    gdat, cdat = np.loadtxt(tmp_path / 'm.gdat'), np.loadtxt(tmp_path / 'm.cdat')
    for i in range(1, len(network) + 1):
        np.testing.assert_array_equal(gdat[:, header.index(f'S{i}')], cdat[:, i])
        assert cdat[:, i].max() > 0


# ---------------------------------------------------------------------------------------------
# Which parameters are derived: BNG2.pl's XML types them ConstantExpression
# ---------------------------------------------------------------------------------------------

#: Parameter names that are also exponent spellings or constant names, redefinitions, a
#: forward reference, and parameters that refer to derived ones.
TRICKY = """begin model
begin parameters
  inf 1
  nan 2
  e 3
  E 4
  e3 5
  pi 6
  a 2
  k 1
  k 2*a
  r 5
  r2 3*r
  r 7
  fwd 2*late
  late 3
  t1 2*inf
  t2 nan+1
  t3 1.e3
  t4 2*e
  t5 3E+2*E
  t6 _e()*2
  t7 pi*2
  t8 if(1>0,e,2)
  t9 exp(1)*1.5e-3
  t10 1e3*e3
  t11 min(a,3)
  t12 -a
  t13 t1
  t14 2^3
  t15 _pi()*rint(2.5)
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 1
end seed species
end model
"""


def _bng2pl_constants(directory, text):
    """``(constants, others)``: the parameters of ``text`` that BNG2.pl's XML types
    ``Constant``, and those it types otherwise or makes functions. None if BNG2.pl cannot
    read the model."""
    (directory / 'model.bngl').write_text(text)
    result = _run_bng(directory, 'read.bngl',
                      'readFile({file=>"model.bngl",skip_actions=>1})\n'
                      'writeXML({evaluate_expressions=>0})\n')
    if result.returncode != 0:
        return None
    model = ET.parse(directory / 'read.xml').getroot().find('{*}model')  # noqa: S314
    types = {p.get('id'): p.get('type')
             for p in model.findall('{*}ListOfParameters/{*}Parameter')}
    assert set(types.values()) <= {'Constant', 'ConstantExpression'}, types
    names = parse_model(text).parameters
    constants = {n for n in names if types.get(n) == 'Constant'}
    return constants, set(names) - constants


def _corpus():
    files = sorted(_CORPUS.glob('*.bngl'))
    if os.environ.get('PYBNF_BNGL_CORPUS'):
        files += sorted(Path(os.environ['PYBNF_BNGL_CORPUS']).rglob('*.bngl'))
    return files


def test_derived_parameters_are_the_ones_bng2pl_does_not_type_constant(tmp_path):
    constants, others = _bng2pl_constants(tmp_path, TRICKY)
    # The model has both kinds, and the forward reference is a function in BNG2.pl.
    assert {'inf', 'nan', 't3', 't6', 't9', 't14', 't15'} <= constants
    assert {'k', 'r2', 'fwd', 't1', 't13'} <= others
    model = parse_model(TRICKY)
    assert {n for n in model.parameters if model.is_derived_parameter(n)} == others


@pytest.mark.parametrize('path', _corpus(), ids=lambda p: p.stem)
def test_derived_parameters_agree_with_bng2pl_on_real_models(tmp_path, path):
    text = path.read_text(encoding='utf-8', errors='replace')
    read = _bng2pl_constants(tmp_path, text)
    if read is None:
        pytest.skip(f'BNG2.pl cannot read {path.name}')
    _constants, others = read
    model = parse_model(text)
    assert {n for n in model.parameters if model.is_derived_parameter(n)} == others


# ---------------------------------------------------------------------------------------------
# Export: a PyBNF job that would break a rule is refused, and nothing is written
# ---------------------------------------------------------------------------------------------

EXP = '# time Ap\n0\t1\n1\t2\n10\t3\n'


def _export(tmp_path, job_lines, model=MODEL, files=None):
    src = tmp_path / 'src'
    src.mkdir()
    (src / 'm.bngl').write_text(model)
    (src / 'e.exp').write_text(EXP)
    for name, text in (files or {}).items():
        (src / name).write_text(text)
    (src / 'job.conf').write_text('edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
                                  + job_lines)
    return export_job(src / 'job.conf', tmp_path / 'out')


def _condition_job(perturbation, free='kp'):
    return (f'condition: c, perturbations: {perturbation}\n'
            f'experiment: e1, condition: c, data: e.exp\n'
            f'uniform_var = {free} 0.01 10\n')


@pytest.mark.parametrize('perturbation, message', [
    ('cyt = 2', "Condition 'c' sets the size of the compartment 'cyt' of model 'm.bngl'"),
    ('kb = 1', "Condition 'c' sets 'kb', which model 'm.bngl' defines by other parameters "
               "('kb 2*kp')"),
    ('kb * 2', "Condition 'c' sets 'kb', which model 'm.bngl'"),
    ('k3 = 1', "Condition 'c' sets 'k3', which model 'm.bngl' defines by other parameters "
               "('k3 kb*2')"),
])
def test_export_refuses_a_compartment_or_derived_condition_target(tmp_path, perturbation,
                                                                   message):
    with pytest.raises(PybnfError) as err:
        _export(tmp_path, _condition_job(perturbation))
    assert message in _message(err)
    assert not (tmp_path / 'out' / 'conditions.tsv').exists()


@pytest.mark.parametrize('perturbation', [
    'V = 2',        # the parameter that sizes the compartment
    'kp = 1',       # a parameter a derived one refers to: BioNetGen computes kb again
    'Avo = 1',      # expressions of numbers only are constants
    'ke = 2',
])
def test_export_keeps_the_condition_targets_bioNetGen_can_set(tmp_path, perturbation):
    out = _export(tmp_path, _condition_job(perturbation, free='ku'))
    rows = (out / 'conditions.tsv').read_text().splitlines()
    target, value = perturbation.split(' = ')
    assert f'cond_c\t{target}\t{value}' in rows


@pytest.mark.parametrize('swept, message', [
    ('cyt', "Experiment 'scan' sweeps the size of the compartment 'cyt' of model 'm.bngl'"),
    ('kb', "Experiment 'scan' sweeps 'kb', which model 'm.bngl' defines by other parameters"),
])
def test_export_refuses_a_compartment_or_derived_swept_parameter(tmp_path, swept, message):
    with pytest.raises(PybnfError) as err:
        _export(tmp_path, 'experiment: scan, type: parameter_scan, t_end: 10, data: dose.exp\n'
                          'uniform_var = kp 0.01 10\n',
                files={'dose.exp': f'# {swept} Ap\n1\t1\n2\t2\n'})
    assert message in _message(err)
    assert not (tmp_path / 'out' / 'conditions.tsv').exists()


@pytest.mark.parametrize('free', ['kb', 'k3'])
def test_export_refuses_a_derived_free_parameter(tmp_path, free):
    with pytest.raises(PybnfError) as err:
        _export(tmp_path, f'experiment: e1, data: e.exp\nuniform_var = {free} 0.01 10\n')
    assert (f"Free parameter '{free}' is a parameter that model 'm.bngl' defines by other "
            f"parameters") in _message(err)
    assert 'the PEtab parameters table cannot list it' in _message(err)
    assert not (tmp_path / 'out' / 'parameters.tsv').exists()


def test_export_still_sets_a_compartment_of_an_sbml_model(tmp_path):
    # Sibling: an SBML compartment is a valid condition target (its size is a model entity
    # PEtab can set). The rule is about BioNetGen.
    sbml = (Path(__file__).parent / 'sbml_files')
    candidates = [p for p in sorted(sbml.glob('*.xml'))
                  if '<compartment ' in p.read_text(errors='replace')]
    assert candidates
    from pybnf.petab.export import _refuse_bngl_algebraic_target, _read_model
    view = _read_model(candidates[0].name, candidates[0], 'sbml')
    compartment = sorted(view.compartment_names)[0]
    _refuse_bngl_algebraic_target("Condition 'c' sets", compartment, view, candidates[0].name)


# ---------------------------------------------------------------------------------------------
# Import: a PEtab problem that breaks a rule is refused at load
# ---------------------------------------------------------------------------------------------

PARAMETERS = ('parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
              'kp\ttrue\t0.01\t10\t\nku\ttrue\t0.01\t10\t\n')
OBSERVABLES = ('observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
               'obs_Ap\tAp\t1\tnormal\n')
MEASUREMENTS = ('observableId\texperimentId\ttime\tmeasurement\n'
                'obs_Ap\te1\t0\t1\nobs_Ap\te1\t1\t2\nobs_Ap\te1\t10\t3\n')
# Pre-equilibrate, then wash the free B out (a species amount, through the mapping table).
CONDITIONS = 'conditionId\ttargetId\ttargetValue\nc_pre\tA0\t100\nc_wash\tB_free\t0\n'
EXPERIMENTS = 'experimentId\ttime\tconditionId\ne1\t-inf\tc_pre\ne1\t0\tc_wash\n'


def _mapping(**aliases):
    return 'petabEntityId\tmodelEntityId\n' + ''.join(
        f'{alias}\t{name}\n' for alias, name in aliases.items())


MAPPING = _mapping(B_free=SEED_B)
#: The same problem without the wash, so without a species: it needs no BNG2.pl.
NO_SPECIES = {'conditions_tsv': 'conditionId\ttargetId\ttargetValue\nc_pre\tA0\t100\n'
                                'c_post\tA0\t50\n',
              'experiments_tsv': 'experimentId\ttime\tconditionId\ne1\t-inf\tc_pre\n'
                                 'e1\t0\tc_post\n',
              'mapping_tsv': None}


def _write_problem(directory, model=MODEL, **tables):
    """Write a PEtab v2 problem with the given tables (``observables_tsv=...``), each
    defaulting to the base problem above. A table given as None is left out."""
    directory.mkdir(parents=True, exist_ok=True)
    files = {'parameters.tsv': PARAMETERS, 'observables.tsv': OBSERVABLES,
             'measurements.tsv': MEASUREMENTS, 'conditions.tsv': CONDITIONS,
             'experiments.tsv': EXPERIMENTS, 'mapping.tsv': MAPPING}
    files.update({name.replace('_', '.', 1): text for name, text in tables.items()})
    yaml = 'format_version: 2.0.0\n'
    for key, name in (('parameter_files', 'parameters.tsv'),
                      ('observable_files', 'observables.tsv'),
                      ('measurement_files', 'measurements.tsv'),
                      ('condition_files', 'conditions.tsv'),
                      ('experiment_files', 'experiments.tsv'),
                      ('mapping_files', 'mapping.tsv')):
        if files[name] is not None:
            (directory / name).write_text(files[name])
            yaml += f'{key}:\n  - {name}\n'
    (directory / 'm.bngl').write_text(model)
    yaml += 'model_files:\n  m:\n    location: m.bngl\n    language: bngl\n'
    (directory / 'problem.yaml').write_text(yaml)
    return directory / 'problem.yaml'


def _import(tmp_path, model=MODEL, **tables):
    problem = _write_problem(tmp_path / 'petab', model, **tables)
    return Path(import_job(problem, tmp_path / 'imported'))


def _refusal(tmp_path, model=MODEL, **tables):
    with pytest.raises(PybnfError) as err:
        _import(tmp_path, model, **tables)
    assert not (tmp_path / 'imported' / 'imported.conf').exists()
    return _message(err)


def test_import_of_the_base_problem_sets_the_seed_species(tmp_path):
    _bng2()
    conf = (_import(tmp_path) / 'imported.conf').read_text()
    assert f'condition: c_wash, perturbations: "{SEED_B}" = 0' in conf


def test_import_without_a_species_needs_no_bionetgen(tmp_path, monkeypatch):
    monkeypatch.delenv('BNGPATH', raising=False)
    conf = (_import(tmp_path, **NO_SPECIES) / 'imported.conf').read_text()
    assert 'condition: c_post, perturbations: A0 = 50' in conf


@pytest.mark.makes_bng2_error
def test_import_with_a_species_and_no_bionetgen_says_how_to_point_at_it(tmp_path, monkeypatch):
    monkeypatch.delenv('BNGPATH', raising=False)
    message = _refusal(tmp_path)
    assert message.startswith('Importing a PEtab problem whose mapping table names a BNGL '
                              'species needs BioNetGen')
    assert 'BNGPATH' in message


# Rule 1: data are compared only to observables and functions --------------------------------

SPECIES_OBSERVABLE_NOTE = (f"refers to the species '{SEED_B}' (as 'B_free'). Data are compared "
                           f"to BNGL observables and functions, not to species.")
REMEDY = f"for example 'Species B_free_amount {SEED_B}', and refer to 'B_free_amount' instead"


@pytest.mark.parametrize('where, tables', [
    ("The observableFormula of observable 'obs_B'",
     {'observables_tsv': OBSERVABLES + 'obs_B\tB_free\t1\tnormal\n',
      'measurements_tsv': MEASUREMENTS + 'obs_B\te1\t1\t3\n'}),
    ("The observableFormula of observable 'obs_Ap'",
     {'observables_tsv': OBSERVABLES.replace('\tAp\t', '\tAp + 2*B_free\t')}),
    ("The noiseFormula of observable 'obs_Ap'",
     {'observables_tsv': OBSERVABLES.replace('\t1\tnormal', '\t0.1*B_free\tnormal')}),
    ("A value in the observableParameters of a measurement of observable 'obs_Ap'",
     {'observables_tsv': 'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\t'
                         'observablePlaceholders\nobs_Ap\tAp*scale_Ap\t1\tnormal\tscale_Ap\n',
      'measurements_tsv': 'observableId\texperimentId\ttime\tmeasurement\tobservableParameters'
                          '\nobs_Ap\te1\t0\t1\tB_free\nobs_Ap\te1\t1\t2\tB_free\n'}),
    ("A value in the noiseParameters of a measurement of observable 'obs_Ap'",
     {'observables_tsv': 'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\t'
                         'noisePlaceholders\nobs_Ap\tAp\tsd_Ap\tnormal\tsd_Ap\n',
      'measurements_tsv': 'observableId\texperimentId\ttime\tmeasurement\tnoiseParameters\n'
                          'obs_Ap\te1\t0\t1\tB_free\nobs_Ap\te1\t1\t2\tB_free\n'}),
], ids=['observableFormula', 'observableFormula expression', 'noiseFormula',
        'observableParameters', 'noiseParameters'])
def test_import_refuses_data_compared_to_a_species(tmp_path, where, tables):
    # Before the rule, the noiseFormula and noiseParameters cases were accepted: the alias was
    # left unbound in a sigma formula, or became an estimated noise parameter.
    _bng2()
    message = _refusal(tmp_path, **tables)
    assert f'{where} {SPECIES_OBSERVABLE_NOTE}' in message
    assert REMEDY in message


def test_import_follows_the_remedy_for_data_compared_to_a_species(tmp_path):
    _bng2()
    model = MODEL.replace('end observables', f'  Species B_free_amount {SEED_B}\nend observables')
    imported = _import(tmp_path, model,
                       observables_tsv=OBSERVABLES + 'obs_B\tB_free_amount\t1\tnormal\n',
                       measurements_tsv=MEASUREMENTS + 'obs_B\te1\t1\t3\n')
    assert 'B_free_amount' in (imported / 'e1.exp').read_text().splitlines()[0]


def test_the_suggested_observable_name_is_free(tmp_path):
    _bng2()
    message = _refusal(
        tmp_path, observables_tsv=OBSERVABLES.replace('\t1\tnormal', '\t0.1*B_free\tnormal'),
        parameters_tsv=PARAMETERS + 'B_free_amount\ttrue\t0.01\t10\t\n')
    assert f"'Species B_free_amount2 {SEED_B}'" in message


# Rule 2: a species the mapping table names is a seed species, written as BioNetGen does -------

@pytest.mark.parametrize('written, bng_name', [
    ('B(a)@cyt', SEED_B),           # a suffix compartment, and no $
    ('@cyt::B(a)', SEED_B),         # the $ of the fixed species left out
    ('A(s~u,b)@cyt', SEED_A),       # components out of order
    ('@cyt::X', SEED_X),            # BNG2.pl reads X as X()
])
def test_import_refuses_a_seed_species_written_another_way(tmp_path, written, bng_name):
    _bng2()
    message = _refusal(tmp_path, mapping_tsv=_mapping(B_free=written))
    assert (f"The mapping table maps 'B_free' to '{written}', which is not a seed species of "
            f"the BNGL model m.bngl, written as BioNetGen writes it.") in message
    assert f"BioNetGen writes that seed species as '{bng_name}'." in message


@pytest.mark.parametrize('written', ['B(x)', 'Y()@cyt', 'X'])
def test_import_refuses_a_name_that_is_no_seed_species(tmp_path, written):
    _bng2()
    message = _refusal(tmp_path, mapping_tsv=_mapping(B_free=written))
    assert f"maps 'B_free' to '{written}', which is not a seed species" in message
    assert 'BioNetGen writes that seed species as' not in message


def test_import_refuses_a_species_only_the_rules_make_and_follows_the_remedy(tmp_path):
    _bng2()
    # The oracle: the species is in the network a fit generates.
    assert RULE_MADE in _net_species(tmp_path, MODEL)
    tables = {'mapping_tsv': _mapping(B_free=SEED_B, A_p=RULE_MADE),
              'conditions_tsv': CONDITIONS + 'c_wash\tA_p\t0\n'}
    message = _refusal(tmp_path, **tables)
    assert f"maps 'A_p' to '{RULE_MADE}', which is not a seed species" in message
    assert 'add it to the seed species of the model with an amount of 0' in message
    # The remedy: add it to the seed species with an amount of 0.
    conf = (_import(tmp_path / 'remedied', SEEDED_MODEL, **tables) / 'imported.conf').read_text()
    assert f'"{RULE_MADE}" = 0' in conf


def test_import_lists_every_name_it_refuses(tmp_path):
    _bng2()
    message = _refusal(tmp_path, mapping_tsv=_mapping(B_free='B(a)@cyt', A_p=RULE_MADE),
                       conditions_tsv=CONDITIONS + 'c_wash\tA_p\t0\nc_wash\tcyt\t2\n')
    assert len(message.splitlines()) == 3
    assert "maps 'B_free' to 'B(a)@cyt'" in message
    assert f"maps 'A_p' to '{RULE_MADE}'" in message
    assert "the compartment 'cyt'" in message


# Rule 3: a compartment is not a condition target ----------------------------------------------

@pytest.mark.parametrize('target, mapping, shown', [
    ('cyt', None, "'cyt'"),
    ('size_alias', _mapping(size_alias='cyt'), "'cyt' (as 'size_alias')"),
])
def test_import_refuses_a_compartment_as_condition_target(tmp_path, target, mapping, shown):
    message = _refusal(tmp_path, conditions_tsv=NO_SPECIES['conditions_tsv']
                       + f'c_post\t{target}\t2\n',
                       experiments_tsv=NO_SPECIES['experiments_tsv'], mapping_tsv=mapping)
    assert (f"Condition 'c_post' sets the size of the compartment {shown} of the BNGL model "
            f"m.bngl. BioNetGen cannot change the size of a compartment.") in message
    assert 'Give its size by a parameter' in message


def test_import_keeps_the_parameter_that_sizes_a_compartment(tmp_path):
    conf = (_import(tmp_path, conditions_tsv=NO_SPECIES['conditions_tsv'] + 'c_post\tV\t2\n',
                    experiments_tsv=NO_SPECIES['experiments_tsv'], mapping_tsv=None)
            / 'imported.conf').read_text()
    assert 'condition: c_post, perturbations: A0 = 50, V = 2' in conf


# Rule 4: a derived parameter is neither a condition target nor a parameters-table entry -------

@pytest.mark.parametrize('target, mapping, shown, definition', [
    ('kb', None, "'kb'", "('kb 2*kp')"),
    ('k3', None, "'k3'", "('k3 kb*2')"),
    ('kb_alias', _mapping(kb_alias='kb'), "'kb' (as 'kb_alias')", "('kb 2*kp')"),
])
def test_import_refuses_a_derived_condition_target(tmp_path, target, mapping, shown,
                                                   definition):
    message = _refusal(tmp_path, conditions_tsv=NO_SPECIES['conditions_tsv']
                       + f'c_post\t{target}\t2\n',
                       experiments_tsv=NO_SPECIES['experiments_tsv'], mapping_tsv=mapping)
    assert (f"Condition 'c_post' sets {shown}, which the BNGL model m.bngl defines by other "
            f"parameters {definition}.") in message
    assert 'PEtab does not allow it as a condition target' in message


@pytest.mark.parametrize('row, listed', [
    ('kb\ttrue\t0.01\t10\t\n', "'kb' (estimated), which is the parameter 'kb'"),
    ('kb__REF\ttrue\t0.01\t10\t\n', "'kb__REF' (estimated), which is the parameter 'kb'"),
    ('kb\tfalse\t\t\t3\n', "'kb' (fixed), which is the parameter 'kb'"),
    ('k3\tfalse\t\t\t3\n', "'k3' (fixed), which is the parameter 'k3'"),
])
def test_import_refuses_a_derived_parameter_in_the_parameters_table(tmp_path, row, listed):
    # Before the rule, a fixed row replaced the expression with the number in the imported
    # model, so kb no longer followed kp.
    message = _refusal(tmp_path, parameters_tsv=PARAMETERS + row, **NO_SPECIES)
    assert f'The parameters table lists {listed}' in message
    assert 'PEtab does not allow it in the parameters table' in message


def test_import_keeps_a_constant_expression_in_the_parameters_table(tmp_path):
    # Avo is an expression of numbers only: fixing it in the table replaces its value, as
    # for any constant (#907), and kp, which kb refers to, may be estimated.
    imported = _import(tmp_path, parameters_tsv=PARAMETERS + 'Avo\tfalse\t\t\t6\n', **NO_SPECIES)
    assert re.search(r'^\s*Avo 6 ', (imported / 'm.bngl').read_text(), re.M)
    assert re.search(r'^\s*kb 2\*kp\s*$', (imported / 'm.bngl').read_text(), re.M)


# Several models: a species is checked against the model of the experiment that sets it -------

def _write_two_model_problem(directory, wash_model):
    """m1 is MODEL and m2 is SEEDED_MODEL. The wash sets RULE_MADE, which is a seed species of
    m2 only, in the experiment of ``wash_model``."""
    directory.mkdir(parents=True)
    (directory / 'm1.bngl').write_text(MODEL)
    (directory / 'm2.bngl').write_text(SEEDED_MODEL)
    (directory / 'parameters.tsv').write_text(PARAMETERS)
    (directory / 'observables.tsv').write_text(OBSERVABLES)
    other = 'm1' if wash_model == 'm2' else 'm2'
    (directory / 'measurements.tsv').write_text(
        'observableId\texperimentId\tmodelId\ttime\tmeasurement\n'
        f'obs_Ap\te1\t{wash_model}\t0\t1\nobs_Ap\te1\t{wash_model}\t1\t2\n'
        f'obs_Ap\te2\t{other}\t0\t1\nobs_Ap\te2\t{other}\t1\t2\n')
    (directory / 'conditions.tsv').write_text(
        'conditionId\ttargetId\ttargetValue\nc_pre\tA0\t100\nc_wash\tA_p\t0\n')
    (directory / 'experiments.tsv').write_text(
        'experimentId\ttime\tconditionId\ne1\t-inf\tc_pre\ne1\t0\tc_wash\n')
    (directory / 'mapping.tsv').write_text(_mapping(A_p=RULE_MADE))
    (directory / 'problem.yaml').write_text(
        'format_version: 2.0.0\n' + ''.join(
            f'{key}:\n  - {name}\n' for key, name in (
                ('parameter_files', 'parameters.tsv'), ('observable_files', 'observables.tsv'),
                ('measurement_files', 'measurements.tsv'),
                ('condition_files', 'conditions.tsv'),
                ('experiment_files', 'experiments.tsv'), ('mapping_files', 'mapping.tsv')))
        + 'model_files:\n  m1:\n    location: m1.bngl\n    language: bngl\n'
          '  m2:\n    location: m2.bngl\n    language: bngl\n')
    return directory / 'problem.yaml'


def test_import_checks_a_species_in_the_model_that_sets_it(tmp_path):
    _bng2()
    with pytest.raises(PybnfError) as err:
        import_job(_write_two_model_problem(tmp_path / 'p1', 'm1'), tmp_path / 'i1')
    assert (f"maps 'A_p' to '{RULE_MADE}', which is not a seed species of the BNGL model "
            f"m1.bngl") in _message(err)
    conf = (Path(import_job(_write_two_model_problem(tmp_path / 'p2', 'm2'), tmp_path / 'i2'))
            / 'imported.conf').read_text()
    assert f'condition: c_wash, model: m2.bngl, perturbations: "{RULE_MADE}" = 0' in conf


# ---------------------------------------------------------------------------------------------
# Export then import: a job that follows the rules round-trips
# ---------------------------------------------------------------------------------------------

def test_an_exported_job_with_a_seed_species_wash_imports(tmp_path):
    _bng2()
    out = _export(tmp_path, 'condition: pre, perturbations: A0 = 100\n'
                            'condition: wash, perturbations: "B(a)@cyt" = 0\n'
                            'experiment: e1, preequilibrate: pre, condition: wash, data: e.exp\n'
                            'uniform_var = kp 0.01 10\n')
    assert (out / 'mapping.tsv').read_text().splitlines()[1].split('\t')[1] == SEED_B
    conf = (Path(import_job(out / 'problem.yaml', tmp_path / 'imported'))
            / 'imported.conf').read_text()
    assert f'"{SEED_B}" = 0' in conf
