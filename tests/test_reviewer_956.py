"""Tests added by an independent review of the #956 fix.

Three groups:

* agreement with libpetab-python 0.11.0 on cases ``test_petab_parameter_ids.py`` does not have;
* gaps that file leaves (each fails on a change to ``_parameter_ids.py`` that file does not
  catch);
* the review's findings. Those fixed in the same change are plain tests; the one left as it
  is (a name that cancels in a formula) is ``xfail(strict=True)`` with the reason, so the file
  says when it changes.
"""
import math
import subprocess
import sys
import textwrap
from pathlib import Path

import pytest

from pybnf.petab import export_job, import_job
from pybnf.petab._parameter_ids import refuse_unlisted_parameter_ids
from pybnf.petab.observables import PetabObservableRow
from pybnf.petab.parameters import PetabParameterRow
from pybnf.printing import PybnfError

MARK = 'lists ids that PEtab does not allow there'

BNGL = """begin model
begin parameters
  k 0.5
  v3 1
end parameters
begin molecule types
  X()
end molecule types
begin seed species
  X() 0
end seed species
begin observables
  Molecules A X()
end observables
begin functions
  Atot() = 2*A
end functions
begin reaction rules
  0 -> X() v3
  X() -> 0 k
end reaction rules
end model
"""

_MATH = 'xmlns="http://www.w3.org/1998/Math/MathML"'
# Every kind of SBML element that carries an id, a kinetic-law local parameter, and parameters
# set by an initial assignment (pinit), an event (pevt) and an algebraic rule (palg).
SBML = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfFunctionDefinitions><functionDefinition id="fdef"><math {_MATH}><lambda><bvar><ci>x</ci></bvar><ci>x</ci></lambda></math></functionDefinition></listOfFunctionDefinitions>
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="v3" value="5" constant="true"/>
      <parameter id="ratio" constant="false"/>
      <parameter id="drift" value="0" constant="false"/>
      <parameter id="pinit" constant="true"/>
      <parameter id="pevt" value="1" constant="false"/>
      <parameter id="palg" value="1" constant="false"/>
      <parameter id="pfree" value="1" constant="false"/>
    </listOfParameters>
    <listOfInitialAssignments><initialAssignment symbol="pinit"><math {_MATH}><ci>k</ci></math></initialAssignment></listOfInitialAssignments>
    <listOfRules>
      <assignmentRule variable="ratio"><math {_MATH}><apply><divide/><ci>v3</ci><ci>k</ci></apply></math></assignmentRule>
      <rateRule variable="drift"><math {_MATH}><cn>1</cn></math></rateRule>
      <algebraicRule><math {_MATH}><apply><minus/><ci>palg</ci><ci>k</ci></apply></math></algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false"><listOfProducts><speciesReference id="sref" species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math {_MATH}><apply><times/><ci>v3</ci><ci>kloc</ci></apply></math>
          <listOfLocalParameters><localParameter id="kloc" value="1"/></listOfLocalParameters></kineticLaw></reaction>
      <reaction id="r2" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math {_MATH}><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>
    </listOfReactions>
    <listOfEvents><event id="ev" useValuesFromTriggerTime="true"><trigger initialValue="true" persistent="true"><math {_MATH}><apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>5</cn></apply></math></trigger>
      <listOfEventAssignments><eventAssignment variable="pevt"><math {_MATH}><cn>2</cn></math></eventAssignment></listOfEventAssignments></event></listOfEvents>
  </model>
</sbml>
"""

# SBML level 2: a kinetic law's own parameters are <parameter> elements, local to the reaction.
SBML_L2 = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level2/version4" level="2" version="4">
  <model id="m">
    <listOfCompartments><compartment id="c" size="1"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true"/></listOfSpecies>
    <listOfParameters><parameter id="k" value="0.5"/><parameter id="v3" value="5"/></listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false"><listOfProducts><speciesReference species="A"/></listOfProducts>
        <kineticLaw><math {_MATH}><apply><times/><ci>v3</ci><ci>kloc</ci></apply></math>
          <listOfParameters><parameter id="kloc" value="1"/></listOfParameters></kineticLaw></reaction>
      <reaction id="r2" reversible="false"><listOfReactants><speciesReference species="A"/></listOfReactants>
        <kineticLaw><math {_MATH}><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>
    </listOfReactions>
  </model>
</sbml>
"""

PARAM_HEAD = ('parameterId\testimate\tlowerBound\tupperBound\tnominalValue\t'
              'priorDistribution\tpriorParameters\n')
K = 'k\ttrue\t0.01\t10\t\tlog-uniform\t0.01;10\n'
OBS = 'obsA\tA\t1\tnormal\t\t\n'
NOISE_OBS = 'obsA\tA\tnoiseParameter1_obsA\tnormal\t\tnoiseParameter1_obsA\n'


def est(pid):
    return f'{pid}\ttrue\t0.01\t10\t\tlog-uniform\t0.01;10\n'


def fixed(pid, value=5):
    return f'{pid}\tfalse\t\t\t{value}\t\t\n'


def write(root, params, *, model=BNGL, lang='bngl', observable=OBS, mx=('', ''), conditions='',
          experiments='e1\t0\t\n', mapping=None, obs_ids=('obsA',)):
    """Write a one-model PEtab v2 problem under ``root``; returns its problem.yaml."""
    root.mkdir(parents=True)
    name = 'm.xml' if lang == 'sbml' else 'm.bngl'
    (root / name).write_text(model)
    (root / 'parameters.tsv').write_text(PARAM_HEAD + params)
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\t'
        'observablePlaceholders\tnoisePlaceholders\n' + observable)
    head_extra, row_extra = mx
    rows = ''.join(f'{o}\te1\t{t}\t{10 * (1 - math.exp(-0.5 * t)) + 0.1:.12g}{row_extra}\n'
                   for o in obs_ids for t in range(1, 6))
    (root / 'measurements.tsv').write_text(
        f'observableId\texperimentId\ttime\tmeasurement{head_extra}\n' + rows)
    (root / 'conditions.tsv').write_text('conditionId\ttargetId\ttargetValue\n' + conditions)
    (root / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\n' + experiments)
    yaml = ('format_version: 2.0.0\nparameter_files:\n  - parameters.tsv\n'
            'observable_files:\n  - observables.tsv\nmeasurement_files:\n  - measurements.tsv\n'
            'condition_files:\n  - conditions.tsv\nexperiment_files:\n  - experiments.tsv\n')
    if mapping is not None:
        (root / 'mapping.tsv').write_text('petabEntityId\tmodelEntityId\n' + mapping)
        yaml += 'mapping_files:\n  - mapping.tsv\n'
    yaml += f'model_files:\n  m:\n    location: {name}\n    language: {lang}\n'
    (root / 'problem.yaml').write_text(yaml)
    return root / 'problem.yaml'


def libpetab_refused(yaml):
    """The row ids libpetab-python's own set leaves out."""
    pv2 = pytest.importorskip('petab.v2')
    from petab.v2.lint import get_valid_parameters_for_parameter_table
    problem = pv2.Problem.from_yaml(str(yaml))
    return {p.id for p in problem.parameters} - get_valid_parameters_for_parameter_table(problem)


def check_refused(yaml):
    """The ids the #956 check itself refuses for the problem at ``yaml`` (the check run on the
    tables as ``import_job`` reads them, so that a later, unrelated refusal does not hide it)."""
    from pybnf._bngl_parameters import read_bngl_file
    from pybnf.petab import import_ as imp
    problem = imp.read_problem_yaml(yaml)
    prows, orows, mrows, crows, _erows, maprows = imp._read_problem_tables(problem, yaml.parent)
    texts = {}
    for m in problem['models']:
        loc = m['location']
        texts[loc] = (read_bngl_file(yaml.parent / loc) if (m['language'] or 'bngl') == 'bngl'
                      else (yaml.parent / loc).read_text())
    try:
        refuse_unlisted_parameter_ids(prows, problem['models'], texts, orows, mrows, crows,
                                      maprows)
    except PybnfError as exc:
        return {ln.split("'")[1] for ln in str(exc).splitlines() if ln.startswith('  - ')}
    return set()


def import_refused(yaml, out):
    """``(ids refused by the #956 check, message)`` for a whole ``import_job``."""
    try:
        import_job(yaml, out)
    except PybnfError as exc:
        if MARK not in str(exc):
            raise
        assert not any(Path(out).iterdir()), 'a refused import must write nothing'
        return ({ln.split("'")[1] for ln in str(exc).splitlines() if ln.startswith('  - ')},
                str(exc))
    return set(), None


# ---------------------------------------------------------------------------
# 1. Agreement with libpetab-python on cases the PR's tests do not have
# ---------------------------------------------------------------------------

S = dict(model=SBML, lang='sbml')
AGREE = [
    # (id, params, problem keywords, ids refused)
    ('sbml species reference', K + est('sref'), S, {'sref'}),
    ('sbml function definition', K + est('fdef'), S, {'fdef'}),
    ('sbml event', K + est('ev'), S, {'ev'}),
    ('sbml L3 local parameter', K + est('kloc'), S, {'kloc'}),
    ('sbml L2 local parameter', K + est('kloc'), dict(model=SBML_L2, lang='sbml'), {'kloc'}),
    ('sbml L2 local parameter, fixed', K + fixed('kloc'), dict(model=SBML_L2, lang='sbml'),
     {'kloc'}),
    ('sbml initial-assignment target is allowed', K + est('pinit'), S, set()),
    # The event-assignment target pevt is in libpetab's set, but its lint refuses it, and so
    # does the import (finding 6, below, against the lint).
    ('sbml algebraic-rule variable is allowed', K + est('palg'), S, set()),
    ('sbml rule target a targetValue names is allowed', K + est('ratio'),
     dict(conditions='c1\tv3\tratio\n', experiments='e1\t0\tc1\n', **S), set()),
    ('sbml species a condition sets', K + est('A'),
     dict(conditions='c1\tA\t2\n', experiments='e1\t0\tc1\n', **S), {'A'}),
    ('sbml species reference a formula names', K + est('sref'),
     dict(observable='obsA\tA + sref\t1\tnormal\t\t\n', **S), {'sref'}),
    ('observable id', K + est('obsA'), {}, {'obsA'}),
    ('condition id', K + est('c1'), dict(conditions='c1\tv3\t2\n', experiments='e1\t0\tc1\n'),
     {'c1'}),
    ('experiment id', K + est('e1'), {}, {'e1'}),
    ('another observable id a formula names is allowed', K + est('obsA'),
     dict(observable=OBS + 'obsB\t2 * obsA\t1\tnormal\t\t\n', obs_ids=('obsA', 'obsB')), set()),
    ('a number with an exponent in a formula is no name', K + est('e5'),
     dict(observable='obsA\tA + 1e5\t1\tnormal\t\t\n'), {'e5'}),
    ('pi in a formula is a parameter', K + est('pi'),
     dict(observable='obsA\tA + pi\t1\tnormal\t\t\n'), set()),
    ('e in a targetValue is a parameter', K + est('e'),
     dict(conditions='c1\tv3\te\n', experiments='e1\t0\tc1\n'), set()),
    ('a numeric override token is no parameter', K + est('E'),
     dict(observable=NOISE_OBS, mx=('\tnoiseParameters', '\t1.5E-3')), {'E'}),
    ('an override expression introduces no parameter', K + est('sd1'),
     dict(observable=NOISE_OBS, mx=('\tnoiseParameters', '\t2*sd1')), {'sd1'}),
    ('a condition no experiment uses still makes its target invalid', K,
     dict(conditions='c9\tk\t2\n'), {'k'}),
    ('a condition no experiment uses still introduces its targetValue name', K + est('kz'),
     dict(conditions='c9\tv3\tkz\n'), set()),
    ('a placeholder named like a model parameter', K + fixed('v3'),
     dict(observable='obsA\tv3 * A\t1\tnormal\tv3\t\n', mx=('\tobservableParameters', '\t2')),
     {'v3'}),
    ('a bngl parameter written with a line label or =', K + est('kl') + est('km') + est('kq'),
     dict(model=BNGL.replace('  v3 1\n', '  v3 = 1\n  1 kl 2\n  lab: km 3\n  kq=4 # c\n')),
     set()),
    ('a bngl line label is no parameter', K + est('lab'),
     dict(model=BNGL.replace('  v3 1\n', '  v3 1\n  lab: km 3\n')), {'lab'}),
]


@pytest.mark.parametrize('params, kwargs, expected', [c[1:] for c in AGREE],
                         ids=[c[0] for c in AGREE])
def test_the_check_and_libpetab_refuse_the_same_rows(tmp_path, params, kwargs, expected):
    yaml = write(tmp_path / 'p', params, **kwargs)
    assert check_refused(yaml) == expected
    assert libpetab_refused(yaml) == expected


def test_a_problem_converted_from_petab_v1_still_imports(tmp_path):
    """A v1 problem with the usual features: condition-table overrides by number and by
    parameter id, a species column, v1 placeholders with an estimated scale, a fixed offset and
    an estimated sigma, a fixed model parameter, and a preequilibration."""
    p1 = pytest.importorskip('petab.v1')
    from pybnf.petab import petab1to2_preserve_scale
    v1 = tmp_path / 'v1'
    v1.mkdir()
    (v1 / 'm.xml').write_text(SBML)
    (v1 / 'parameters.tsv').write_text(
        'parameterId\tparameterScale\tlowerBound\tupperBound\tnominalValue\testimate\n'
        'k\tlog10\t0.01\t10\t0.5\t1\nv3_hi\tlog10\t0.01\t100\t5\t1\npfree\tlin\t0\t10\t1\t0\n'
        'scale_A\tlin\t0.1\t10\t1\t1\noffset_A\tlin\t0\t10\t0\t0\nsd_A\tlog10\t0.01\t10\t1\t1\n'
        'A0_c2\tlin\t0\t10\t1\t1\n')
    (v1 / 'conditions.tsv').write_text(
        'conditionId\tv3\tA\nc0\t0\t0\nc1\t5\t0\nc2\tv3_hi\tA0_c2\n')
    (v1 / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tobservableTransformation\t'
        'noiseDistribution\n'
        'obsA\tobservableParameter1_obsA * A + observableParameter2_obsA\t'
        'noiseParameter1_obsA\tlin\tnormal\n')
    rows = ''.join(f'obsA\t{pre}\t{cond}\t{t}\t{t + 0.5}\tscale_A;offset_A\tsd_A\n'
                   for cond, pre in (('c1', ''), ('c2', 'c0')) for t in (1, 2, 3))
    (v1 / 'measurements.tsv').write_text(
        'observableId\tpreequilibrationConditionId\tsimulationConditionId\ttime\tmeasurement\t'
        'observableParameters\tnoiseParameters\n' + rows)
    (v1 / 'problem.yaml').write_text(
        'format_version: 1\nparameter_file: parameters.tsv\nproblems:\n  - sbml_files: [m.xml]\n'
        '    condition_files: [conditions.tsv]\n    observable_files: [observables.tsv]\n'
        '    measurement_files: [measurements.tsv]\n')
    assert p1.lint.lint_problem(p1.Problem.from_yaml(str(v1 / 'problem.yaml'))) is False
    v2 = petab1to2_preserve_scale(v1 / 'problem.yaml', tmp_path / 'v2')
    assert libpetab_refused(v2) == set()
    out = import_job(v2, tmp_path / 'out')
    assert (out / 'imported.conf').exists()


def test_the_check_runs_on_sbml_with_the_petab_extra_unimportable(tmp_path):
    """The PR's own no-extra test blocks the imports part way through a process that has already
    imported them, and is BNGL only. This one starts a process in which petab, sympy, libsbml,
    sbmlmath and antlr4 never import, on an SBML problem."""
    yaml = write(tmp_path / 'p', K + fixed('V3') + est('ratio') + est('A'), **S)
    code = textwrap.dedent(f"""
        import sys
        class Block:
            def find_spec(self, name, path=None, target=None):
                if name.split('.')[0] in ('petab', 'sympy', 'libsbml', 'sbmlmath', 'antlr4'):
                    raise ImportError('blocked ' + name)
        sys.meta_path.insert(0, Block())
        from pybnf.petab import import_job
        from pybnf.printing import PybnfError
        try:
            import_job({str(yaml)!r}, {str(tmp_path / 'out')!r})
        except PybnfError as exc:
            print(str(exc))
        print('LOADED', sorted(m for m in sys.modules
                               if m.split('.')[0] in ('petab', 'sympy', 'libsbml')))
    """)
    done = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True)
    assert "'V3' (fixed)" in done.stdout and "Did you mean 'v3'" in done.stdout
    assert "'ratio' (estimated): in the model m.xml it is the target of an assignment rule" \
        in done.stdout
    assert "'A' (estimated): in the model m.xml 'A' is a species" in done.stdout
    assert 'LOADED []' in done.stdout
    assert not any((tmp_path / 'out').iterdir())


# ---------------------------------------------------------------------------
# 2. Gaps in the PR's tests: each of these kills a mutant its test file lets live
# ---------------------------------------------------------------------------

def test_each_id_of_a_two_placeholder_cell_is_a_placeholder(tmp_path):
    # Mutant: the placeholders cell is not split on ';' (then 'p1 ; p2' is one odd id and the
    # row p2 would be allowed as a name in the observableFormula).
    yaml = write(tmp_path / 'p', K + est('p2'),
                 observable='obsA\tp1 * A + p2\t1\tnormal\tp1 ; p2\t\n',
                 mx=('\tobservableParameters', '\t2;3'))
    refused, message = import_refused(yaml, tmp_path / 'out')
    assert refused == {'p2'} == libpetab_refused(yaml)
    assert "it is a placeholder of the observable 'obsA'" in message


def test_a_mapping_row_to_a_bngl_species_is_not_an_alias_of_a_model_entity(tmp_path):
    # Mutant: every mapping row with a modelEntityId is an alias. 'sp_X -> X()' names a species
    # pattern, which no formula may use, so to PEtab a formula naming sp_X introduces a
    # parameter, and libpetab allows the row. (The import of this problem is refused later, for
    # comparing data to a species; the check itself must not refuse the row.)
    yaml = write(tmp_path / 'p', K + est('sp_X'), mapping='sp_X\tX()\n',
                 observable='obsA\tA + sp_X\t1\tnormal\t\t\n')
    assert check_refused(yaml) == set() == libpetab_refused(yaml)


def _models(*names):
    return [{'model_id': n.split('.')[0], 'location': n, 'language': 'bngl'} for n in names]


def test_an_entity_of_any_model_introduces_no_parameter_when_a_formula_names_it():
    # Mutant: the formula names are those of the first model only. B2 is an observable of the
    # second model; a formula naming it compares data to that observable and introduces no
    # parameter, so a row B2 stays refused. (libpetab cannot load a problem with two models.)
    two = BNGL.replace('Molecules A X()', 'Molecules A X()\n  Molecules B2 X()')
    obs = [PetabObservableRow(observable_id='obsB', observable_formula='2 * B2',
                              noise_formula='1')]
    rows = [PetabParameterRow('k', True, 0.01, 10), PetabParameterRow('B2', True, 0.01, 10)]
    with pytest.raises(PybnfError, match="in the model two.bngl 'B2' is an observable"):
        refuse_unlisted_parameter_ids(rows, _models('one.bngl', 'two.bngl'),
                                      {'one.bngl': BNGL, 'two.bngl': two}, obs, [], [], [])


# ---------------------------------------------------------------------------
# 3. Findings of the review. Strict xfail where the behavior is left as it is.
# ---------------------------------------------------------------------------

REVERSIBLE = """begin model
begin parameters
  kf 0.7
  kr 0.2
  A0 80
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() A0
  B() 0
end seed species
begin observables
  Molecules Obs_B B()
end observables
begin reaction rules
  A() -> B() kf
  B() -> A() kr
end reaction rules
end model
"""


def _job(root, experiments, exp_files, free=('kf  0.05  3.0', 'kr  0.02  2.0'), conditions=(),
         objective='chi_sq'):
    root.mkdir()
    (root / 'm.bngl').write_text(REVERSIBLE)
    for name, text in exp_files.items():
        (root / name).write_text(text)
    (root / 'job.conf').write_text(
        'output_dir = output/job\nedition = 2\nmodel: m.bngl\nbngl_backend = bngsim\n'
        f'job_type = de\nobjective = {objective}\n'
        + ''.join(f'condition: {c}\n' for c in conditions)
        + ''.join(f'experiment: {e}\n' for e in experiments)
        + ''.join(f'uniform_var = {f}\n' for f in free)
        + 'population_size = 12\nmax_iterations = 10\nverbosity = 0\n')
    return root / 'job.conf'


TIME_COURSE = '# time\tObs_B\tObs_B_SD\n0\t0\t1\n1\t40\t1\n2\t60\t1\n'


def test_control_a_relative_condition_on_a_fitted_parameter_round_trips(tmp_path):
    # The control for finding 1: 'kr * 0.5' exports 'kr = kr__REF * 0.5', which names kr__REF.
    conf = _job(tmp_path / 'job', ['ko, condition: ko, data: ko.exp'], {'ko.exp': TIME_COURSE},
                conditions=['ko, perturbations: kr * 0.5'])
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert libpetab_refused(yaml) == set()
    import_job(yaml, tmp_path / 'out')


# Finding 1 was fixed in the exporter: it refuses a job in which no simulation runs at the
# fitted value of a parameter, and exports a scan over a fit parameter through its surrogate.
# The detailed tests are in test_petab_export.py (TestExportDoseResponse); these keep the
# review's two job shapes.

def test_finding_1_the_export_refuses_a_fit_parameter_every_condition_sets(tmp_path):
    conf = _job(tmp_path / 'job', ['ko, condition: ko, data: ko.exp'], {'ko.exp': TIME_COURSE},
                conditions=['ko, perturbations: kr = 0'])
    with pytest.raises(PybnfError, match=r"Fit parameter\(s\) \['kr'\] cannot be exported"):
        export_job(conf, tmp_path / 'petab')


def test_finding_1_the_export_refuses_a_dose_response_over_a_fit_parameter_alone(tmp_path):
    conf = _job(tmp_path / 'job', ['dose, data: dose.exp'],
                {'dose.exp': '# kr\tObs_B\n0.1\t70\n0.2\t62\n0.4\t51\n'}, objective='sos')
    with pytest.raises(PybnfError, match=r"experiment 'dose' scans it"):
        export_job(conf, tmp_path / 'petab')


def test_finding_1_a_dose_response_over_a_fit_parameter_beside_a_time_course_round_trips(
        tmp_path):
    conf = _job(tmp_path / 'job', ['wt, data: wt.exp', 'dose, data: dose.exp'],
                {'wt.exp': TIME_COURSE,
                 'dose.exp': '# kr\tObs_B\n0.1\t70\n0.2\t62\n0.4\t51\n'},
                objective='sos')
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert libpetab_refused(yaml) == set()
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert 'uniform_var = kr 0.02 2' in text and '__REF' not in text


def test_finding_1_the_refusal_of_an_orphan_surrogate_says_what_it_is(tmp_path):
    # An export written before the fix: an estimated k__REF that no condition names.
    yaml = write(tmp_path / 'p', K + est('k__REF'))
    assert libpetab_refused(yaml) == {'k__REF'}
    refused, message = import_refused(yaml, tmp_path / 'out')
    assert refused == {'k__REF'}
    line = next(ln for ln in message.splitlines() if ln.startswith("  - 'k__REF'"))
    assert "estimate of the parameter 'k'" in line and 'no condition of this problem' in line


FOLDED = ['A + 0 * scale', 'A + scale - scale', 'A * scale / scale', 'A * scale ^ 0',
          'piecewise(A, true, scale)']


@pytest.mark.xfail(strict=True, reason='finding 2: libpetab reads the names of the formula '
                   'after sympy has simplified it, so a name that cancels introduces no '
                   'parameter; the importer reads the names of the text and allows the row')
@pytest.mark.parametrize('formula', FOLDED)
def test_finding_2_a_name_that_cancels_in_a_formula_introduces_no_parameter(tmp_path, formula):
    yaml = write(tmp_path / 'p', K + est('scale'), observable=f'obsA\t{formula}\t1\tnormal\t\t\n')
    assert libpetab_refused(yaml) == {'scale'}
    assert check_refused(yaml) == {'scale'}


@pytest.mark.parametrize('column', ['noiseParameters', 'observableParameters'])
def test_finding_3_time_is_no_parameter_when_an_override_cell_names_it(tmp_path, column):
    observable = (NOISE_OBS if column == 'noiseParameters' else
                  'obsA\tobservableParameter1_obsA * A\t1\tnormal\tobservableParameter1_obsA\t\n')
    yaml = write(tmp_path / 'p', K + est('time'), observable=observable,
                 mx=(f'\t{column}', '\ttime'))
    assert check_refused(yaml) == {'time'}


@pytest.mark.parametrize('kwargs', [
    dict(conditions='c1\tk\tv3_alias\n', experiments='e1\t0\tc1\n'),
    dict(observable=NOISE_OBS, mx=('\tnoiseParameters', '\tv3_alias')),
], ids=['in a targetValue', 'in noiseParameters'])
def test_finding_4_a_mapping_alias_of_a_parameter_is_refused_wherever_it_is_named(tmp_path,
                                                                                    kwargs):
    params = est('v3_alias') if 'conditions' in kwargs else K + est('v3_alias')
    yaml = write(tmp_path / 'p', params, mapping='v3_alias\tv3\n', **kwargs)
    assert check_refused(yaml) == {'v3_alias'}


@pytest.mark.parametrize('pid, kwargs', [
    ('obsA', {}),
    ('c1', dict(conditions='c1\tv3\t2\n', experiments='e1\t0\tc1\n')),
    ('e1', {}),
], ids=['observable id', 'condition id', 'experiment id'])
def test_finding_5_the_message_does_not_say_no_table_names_an_id_a_table_names(tmp_path, pid,
                                                                                kwargs):
    yaml = write(tmp_path / 'p', K + est(pid), **kwargs)
    refused, message = import_refused(yaml, tmp_path / 'out')
    assert refused == {pid}
    assert 'no other table names it' not in message


def _lint_messages(yaml):
    pv2 = pytest.importorskip('petab.v2')
    from petab.v2.lint import lint_problem
    return [str(issue.message) for issue in lint_problem(pv2.Problem.from_yaml(str(yaml)))]


def test_finding_6_an_estimated_sbml_event_assignment_target_is_refused_as_the_lint_refuses_it(
        tmp_path):
    yaml = write(tmp_path / 'p', K + est('pevt'), **S)
    assert any('`pevt` (sbml:Parameter) cannot be listed in the parameter table' in m
               for m in _lint_messages(yaml))
    refused, _message = import_refused(yaml, tmp_path / 'out')
    assert refused == {'pevt'}


def test_a_fixed_sbml_event_assignment_target_is_refused_by_the_earlier_check(tmp_path):
    # The control for finding 6: the fixed row never reaches the #956 check.
    yaml = write(tmp_path / 'p', K + fixed('pevt', 3), **S)
    with pytest.raises(NotImplementedError, match="its value is also set by an event assignment"):
        import_job(yaml, tmp_path / 'out')
    assert not any((tmp_path / 'out').iterdir())
