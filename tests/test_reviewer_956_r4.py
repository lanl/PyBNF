"""Tests from the fourth independent review of the #956 fix.

1. The import of a condition value ``X = <p>__REF``. The export writes it only in a condition
   that also sets ``p``, and in that shape it reads back as the reference ``X = p``; a
   ``<p>__REF`` in a condition that does not set ``p`` is refused, as on main (finding 1).
2. The export of a parameter reference to a fitted parameter of the surrogate set: the
   exported tables by hand against the fitter's own simulation, and export -> import ->
   export as a fixed point.
3. Every kind of SBML id as an estimated parameters-table row, alone and named by each other
   table, against libpetab-python's full lint (the event-only rule).
4. A fixed row of a rule target, a species or a compartment that another table names: the
   older refusal (#945, #1108) refuses it although libpetab-python's lint is clean (finding 2,
   the same on main; ``xfail``).
5. The export refusal's advice ("give that formula a fit parameter of its own"), followed.
6. A measurement-model formula naming a fitted parameter that one experiment's condition
   sets, which the export does not refuse (finding 4, the same on main; ``xfail``).
"""
import os
import re
import sys

import pytest

pytest.importorskip('petab.v2')
import petab.v2 as pv2  # noqa: E402

import pybnf  # noqa: E402
from pybnf.petab import export_job, import_job  # noqa: E402
from pybnf.petab.conditions import PetabConditionRow, _perturbation_from_row  # noqa: E402
from pybnf.printing import PybnfError  # noqa: E402

# The second and third reviews' helpers are reused from the worktree's tests/ directory.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(pybnf.__file__)), 'tests'))
import test_reviewer_956_r2 as r2  # noqa: E402
import test_reviewer_956_r3 as r3  # noqa: E402

EST = r2.EST
POINT = {'kf': 0.9, 'kr': 0.35}


def _fixed(pid, value):
    return f'{pid}\tfalse\t\t\t{value}\n'


def _conditions(yaml):
    return [tuple(line.split('\t')) for line in
            (yaml.parent / 'conditions.tsv').read_text().splitlines()[1:]]


def _simulate(conf_path, point):
    """The fitter's own simulation of the job at ``point``: ``{suffix: [Obs_B ...]}``."""
    pytest.importorskip('bngsim')
    from pybnf.parse import load_config
    from pybnf.pset import PSet
    cwd = os.getcwd()
    os.chdir(conf_path.parent)
    try:
        conf = load_config(conf_path.name)
        (model,) = conf.models.values()
        folder = conf_path.parent / 'sim'
        folder.mkdir(exist_ok=True)
        res = model.copy_with_param_set(
            PSet([v.set_value(point[v.name]) for v in conf.variables])).execute(
                str(folder), 'sim', 60)
        out = {}
        for suffix, data in res.items():
            cols = sorted(data.cols, key=data.cols.get)
            out[suffix] = [round(float(row[cols.index('Obs_B')]), 6) for row in data.data]
        return out
    finally:
        os.chdir(cwd)


# ---------------------------------------------------------------------------
# 1. The import of `X = <p>__REF`
# ---------------------------------------------------------------------------

def _reversible_problem(root, params, conditions):
    """A PEtab problem on A <-> B (kf 0.7, kr 0.2, A0 80), observable Obs_B measured at
    t = 1..4 in experiment e1, which applies condition c1."""
    yaml = r2._problem(root, params, model=r2.REVERSIBLE, conditions=conditions)
    obs = root / 'observables.tsv'
    obs.write_text(obs.read_text().replace('obsA\tA\t', 'obsA\tObs_B\t'))
    return yaml


def _petab_by_hand(yaml, est):
    return [b for _eid, _time, b in r2.petab_predictions(yaml, est)]


def test_the_exports_own_reference_shape_imports_and_means_the_same(tmp_path):
    # c1 pins kr to its estimate and sets A0 to it: what the export writes for `A0 = kr`.
    yaml = _reversible_problem(tmp_path / 'p', 'kf' + EST + 'kr__REF' + EST,
                               'c1\tkr\tkr__REF\nc1\tA0\tkr__REF\n')
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert 'condition: c1, perturbations: A0 = kr\n' in text
    sim = _simulate(tmp_path / 'out' / 'imported.conf', POINT)['e1c1'][1:]
    assert sim == pytest.approx(_petab_by_hand(yaml, {'kf': 0.9, 'kr__REF': 0.35}),
                                rel=1e-4, abs=1e-4)


@pytest.mark.parametrize('kr_row', ['', 'kr' + EST], ids=['kr not in the table', 'kr estimated'])
def test_a_fixed_ref_named_parameter_is_inlined_not_read_as_a_reference(tmp_path, kr_row):
    # kr__REF is a fixed row: no fit parameter stands behind it, so its value is inlined, also
    # when kr itself is an estimated row. (The PR's tests pass with the importer's test reduced
    # to `stem in free_names`, which would bind A0 to the fitted kr in the second case.)
    yaml = _reversible_problem(tmp_path / 'p', 'kf' + EST + kr_row + _fixed('kr__REF', 0.3),
                               'c1\tA0\tkr__REF\n')
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert 'condition: c1, perturbations: A0 = 0.3\n' in text
    free = [ln.split()[2] for ln in text.splitlines() if ln.startswith('uniform_var')]
    assert free == (['kf', 'kr'] if kr_row else ['kf'])


# Finding 1. `X = <p>__REF` is the export's reference to the fit parameter p only where the
# same condition sets p. In the three problems below nothing sets kr, so PEtab runs the model at
# the model file's kr (or the fixed row's value) and gives A0 the estimate; all three pass
# libpetab's lint without a message. Read as `A0 = kr`, each would import as a different
# problem; each is refused ("Condition targetValue 'kr__REF' for 'A0' is an expression ..."),
# as on main.
def _import_or_refusal(yaml, out):
    try:
        import_job(yaml, out)
    except (NotImplementedError, PybnfError):
        return None             # a refusal, as on main, is right too
    return (out / 'imported.conf').read_text()


def test_finding_1a_a_reference_whose_parameter_no_condition_sets(tmp_path):
    yaml = _reversible_problem(tmp_path / 'p', 'kf' + EST + 'kr__REF' + EST, 'c1\tA0\tkr__REF\n')
    assert r2.lint_messages(yaml) == []
    # PEtab keeps kr at the model's 0.2 and sets A0 to the estimate kr__REF; read as A0 = kr,
    # the import would fit kr too. It is refused, as on main.
    assert _import_or_refusal(yaml, tmp_path / 'out') is None


def test_finding_1b_a_reference_beside_a_fixed_row_of_the_parameter(tmp_path):
    # The table fixes kr = 0.3 and estimates kr__REF, which only feeds A0. Read as A0 = kr, the
    # import would fix kr in the model copy and also declare it free.
    yaml = _reversible_problem(tmp_path / 'p',
                               'kf' + EST + _fixed('kr', 0.3) + 'kr__REF' + EST,
                               'c1\tA0\tkr__REF\n')
    assert r2.lint_messages(yaml) == []
    assert _import_or_refusal(yaml, tmp_path / 'out') is None


def test_finding_1c_the_parameter_and_its_ref_named_twin_both_estimated(tmp_path):
    # kr and kr__REF are two parameters of the problem. Read as A0 = kr, the import would
    # declare `kr` twice and bind A0 to the wrong one.
    yaml = _reversible_problem(tmp_path / 'p', 'kf' + EST + 'kr' + EST + 'kr__REF' + EST,
                               'c1\tA0\tkr__REF\n')
    assert r2.lint_messages(yaml) == []
    assert _import_or_refusal(yaml, tmp_path / 'out') is None


def test_a_fixed_ref_named_row_a_condition_uses_twice_is_inlined(tmp_path):
    # A fixed `kr__REF` (not the export's estimate) that a condition gives to both kr and A0 is
    # a constant: both targets get its value, 0.3, and no reference to kr is made.
    yaml = _reversible_problem(tmp_path / 'p', 'kf' + EST + _fixed('kr__REF', 0.3),
                               'c1\tkr\tkr__REF\nc1\tA0\tkr__REF\n')
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert 'condition: c1, perturbations: kr = 0.3, A0 = 0.3' in text


def test_a_ref_named_value_is_a_reference_only_where_its_condition_sets_the_stem():
    # Unit form of finding 1: the stem must be a target of the same condition, as in every
    # condition the export writes (`kr = kr__REF` or the condition's own value for kr).
    row = PetabConditionRow('c1', 'A0', 'scale__REF')
    with pytest.raises(NotImplementedError):
        _perturbation_from_row(row, {'scale'}, free_names={'scale'})
    with pytest.raises(NotImplementedError):
        _perturbation_from_row(row, {'scale'}, free_names={'scale'}, condition_targets={'A0'})
    assert _perturbation_from_row(row, {'scale'}, free_names={'scale'},
                                  condition_targets={'A0', 'scale'}) == ('A0', '=', 'scale')


# ---------------------------------------------------------------------------
# 2. The export of a parameter reference to a parameter of the surrogate set
# ---------------------------------------------------------------------------

_R = 'r, condition: r, data: r.exp'
_KO = 'ko, condition: ko, data: ko.exp'


@pytest.mark.parametrize('experiments, conditions, rows', [
    # the target of the reference is itself a fitted parameter of the surrogate set
    ([_KO, _R], ['ko, perturbations: kf = kr', 'r, perturbations: kr * 2'],
     [('cond_ko', 'kf', 'kr__REF'), ('cond_ko', 'kr', 'kr__REF')]),
    # the same condition scales kr and reads it: the fitter reads the fit vector, not 2 * kr
    ([_KO], ['ko, perturbations: kr * 2, A0 = kr'],
     [('cond_ko', 'kr', 'kr__REF * 2'), ('cond_ko', 'A0', 'kr__REF')]),
    ([_KO], ['ko, perturbations: A0 = kr, kr * 2'],
     [('cond_ko', 'kr', 'kr__REF * 2'), ('cond_ko', 'A0', 'kr__REF')]),
    # two references to one parameter
    ([_KO, _R], ['ko, perturbations: A0 = kr, kf = kr', 'r, perturbations: kr * 2'],
     [('cond_ko', 'kf', 'kr__REF'), ('cond_ko', 'A0', 'kr__REF')]),
    # the reference is to the parameter a dose-response sweeps (the route new in this change)
    ([_KO, 'dose, data: dose.exp', 'wt, data: wt.exp'], ['ko, perturbations: A0 = kr'],
     [('cond_ko', 'kr', 'kr__REF'), ('cond_ko', 'A0', 'kr__REF'), ('cond_dose_0', 'kr', '0.1')]),
], ids=['fit target', 'scaled and read', 'read and scaled', 'two references', 'swept'])
def test_a_reference_to_a_surrogate_parameter_means_what_the_fitter_simulates(
        tmp_path, experiments, conditions, rows):
    conf = r3._job(tmp_path, experiments, conditions, objective='sos')
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    assert set(rows) <= set(_conditions(yaml))
    # the exported tables, evaluated by hand, against the fitter's own simulation
    est = {p.id: POINT[p.id.replace('__REF', '')]
           for p in pv2.Problem.from_yaml(str(yaml)).parameters}
    hand = r3.by_hand(yaml, est)['ko']
    native = _simulate(conf, POINT)
    assert hand == pytest.approx(native['koko'], rel=1e-4, abs=1e-4)
    # export -> import gives the same conditions, the same simulation, and the same export
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert '__REF' not in text
    again = _simulate(tmp_path / 'out' / 'imported.conf', POINT)
    assert again['koko'] == pytest.approx(native['koko'], rel=1e-6, abs=1e-6)
    yaml2 = export_job(tmp_path / 'out' / 'imported.conf', tmp_path / 'petab2') / 'problem.yaml'
    assert sorted(_conditions(yaml2)) == sorted(_conditions(yaml))


# ---------------------------------------------------------------------------
# 3. SBML ids as estimated rows, against libpetab-python's full lint
# ---------------------------------------------------------------------------

_M = 'xmlns="http://www.w3.org/1998/Math/MathML"'


def _cn(x):
    return f'<math {_M}><cn>{x}</cn></math>'


def _ea(v):
    return f'<eventAssignment variable="{v}">{_cn(2)}</eventAssignment>'


_TRIGGER = (f'<trigger initialValue="true" persistent="true"><math {_M}><apply><gt/>'
            '<csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t'
            '</csymbol><cn>5</cn></apply></math></trigger>')
SBML = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments>
      <compartment id="c" size="1" constant="true"/>
      <compartment id="cevt" size="1" constant="false"/>
    </listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/>
      <species id="Sevt" compartment="c" initialAmount="1" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
      <species id="Srule" compartment="c" hasOnlySubstanceUnits="true" boundaryCondition="true" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="v3" value="5" constant="true"/>
      <parameter id="pnc" value="1" constant="false"/>
      <parameter id="pevt" value="1" constant="false"/>
      <parameter id="pevt2" value="1" constant="false"/>
      <parameter id="prate" value="1" constant="false"/>
      <parameter id="prule" constant="false"/>
      <parameter id="pboth" value="1" constant="false"/>
      <parameter id="pinit" value="1" constant="true"/>
      <parameter id="pinitevt" value="1" constant="false"/>
      <parameter id="palg" value="1" constant="false"/>
      <parameter id="palgevt" value="1" constant="false"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="pinit">{_cn(3)}</initialAssignment>
      <initialAssignment symbol="pinitevt">{_cn(3)}</initialAssignment>
    </listOfInitialAssignments>
    <listOfRules>
      <rateRule variable="pboth">{_cn(0.1)}</rateRule>
      <rateRule variable="prate">{_cn(0.1)}</rateRule>
      <assignmentRule variable="prule"><math {_M}><apply><times/><ci>k</ci><cn>2</cn></apply></math></assignmentRule>
      <assignmentRule variable="Srule"><math {_M}><apply><times/><ci>k</ci><cn>2</cn></apply></math></assignmentRule>
      <algebraicRule><math {_M}><apply><minus/><ci>palg</ci><ci>k</ci></apply></math></algebraicRule>
      <algebraicRule><math {_M}><apply><minus/><ci>palgevt</ci><ci>v3</ci></apply></math></algebraicRule>
    </listOfRules>
    <listOfReactions>
      <reaction id="r1" reversible="false"><listOfProducts><speciesReference id="sref" species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math {_M}><apply><times/><ci>v3</ci><ci>pevt</ci><ci>kloc</ci></apply></math>
          <listOfLocalParameters><localParameter id="kloc" value="1"/></listOfLocalParameters></kineticLaw></reaction>
      <reaction id="r2" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math {_M}><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>
    </listOfReactions>
    <listOfEvents>
      <event id="ev" useValuesFromTriggerTime="true">{_TRIGGER}
        <listOfEventAssignments>{_ea('pevt')}{_ea('pevt2')}{_ea('pboth')}{_ea('pinitevt')}{_ea('palgevt')}{_ea('Sevt')}{_ea('cevt')}</listOfEventAssignments></event>
      <event id="ev2" useValuesFromTriggerTime="true">{_TRIGGER}
        <listOfEventAssignments>{_ea('pevt2')}</listOfEventAssignments></event>
    </listOfEvents>
  </model>
</sbml>
"""
HOWS = ['plain', 'targetValue', 'noiseParameters', 'observableParameters', 'observableFormula',
        'noiseFormula', 'identity mapping']


def _sbml_problem(root, pid, how, estimate=True):
    """The model above with `v3` estimated and one more row `pid`, which `how` says what else
    names: a condition's targetValue, a measurement override, a formula, an identity mapping
    row, or nothing."""
    root.mkdir(parents=True)
    (root / 'm.xml').write_text(SBML)
    row = f'{pid}\ttrue\t0.01\t10\t1\n' if estimate else f'{pid}\tfalse\t\t\t1\n'
    (root / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
        'v3\ttrue\t0.01\t10\t5\n' + row)
    formula, noise, oph, nph, ocell, ncell = 'A', '1', '', '', '', ''
    if how == 'noiseParameters':
        noise, nph, ncell = 'noiseParameter1_obsA', 'noiseParameter1_obsA', pid
    if how == 'observableParameters':
        formula, oph, ocell = 'A * observableParameter1_obsA', 'observableParameter1_obsA', pid
    if how == 'observableFormula':
        formula = f'A + {pid}'
    if how == 'noiseFormula':
        noise = f'1 + {pid}'
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\t'
        'observablePlaceholders\tnoisePlaceholders\n'
        f'obsA\t{formula}\t{noise}\tnormal\t{oph}\t{nph}\n')
    condition = how == 'targetValue'
    eid = 'e1' if condition else ''
    (root / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement\tobservableParameters\tnoiseParameters\n'
        + ''.join(f'obsA\t{eid}\t{t}\t{t}\t{ocell}\t{ncell}\n' for t in range(1, 5)))
    yaml = ('format_version: 2.0.0\nparameter_files: [parameters.tsv]\n'
            'observable_files: [observables.tsv]\nmeasurement_files: [measurements.tsv]\n')
    if condition:
        (root / 'conditions.tsv').write_text(f'conditionId\ttargetId\ttargetValue\nc1\tk\t{pid}\n')
        (root / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\ne1\t0\tc1\n')
        yaml += 'condition_files: [conditions.tsv]\nexperiment_files: [experiments.tsv]\n'
    if how == 'identity mapping':
        (root / 'mapping.tsv').write_text(f'petabEntityId\tmodelEntityId\tname\n{pid}\t{pid}\tx\n')
        yaml += 'mapping_files: [mapping.tsv]\n'
    yaml += 'model_files:\n  m:\n    location: m.xml\n    language: sbml\n'
    (root / 'problem.yaml').write_text(yaml)
    return root / 'problem.yaml'


def _libpetab_refuses_the_row(yaml, pid):
    """Whether libpetab-python refuses the row `pid`: it is outside the valid set, or the full
    lint names it (CheckModelEntityEligibility's "cannot be listed in the parameter table")."""
    messages = r2.lint_messages(yaml)
    assert not any(m.startswith('LOAD') for m in messages), messages
    return (pid in r2.libpetab_refused(yaml)
            or any(re.search(rf'`{re.escape(pid)}`.*cannot be listed in the parameter table', m)
                   for m in messages)), messages


# The ids the third review's tests do not hold: a parameter two events set, one an initial
# assignment and an event set, one an algebraic rule names and an event sets, an event-assigned
# compartment and species, a species reference, a local parameter, a non-constant parameter
# nothing sets, an initial-assignment and an algebraic-rule parameter.
@pytest.mark.parametrize('how', HOWS)
@pytest.mark.parametrize('pid', ['pevt2', 'pinitevt', 'palgevt', 'pboth', 'cevt', 'Sevt', 'Srule',
                                 'sref', 'kloc', 'pnc', 'pinit', 'palg', 'r1', 'ev'])
def test_an_estimated_sbml_id_is_refused_exactly_where_libpetab_refuses_it(tmp_path, pid, how):
    yaml = _sbml_problem(tmp_path / 'p', pid, how)
    refused, messages = _libpetab_refuses_the_row(yaml, pid)
    if refused:
        with pytest.raises(PybnfError, match=f"  - '{pid}' \\(estimated\\): "):
            import_job(yaml, tmp_path / 'out')
    else:
        assert messages == []
        import_job(yaml, tmp_path / 'out')


@pytest.mark.parametrize('how', ['targetValue', 'noiseParameters', 'observableParameters'])
@pytest.mark.parametrize('pid', ['pevt2', 'pinitevt', 'palgevt'])
def test_an_event_only_parameter_another_table_names_is_refused_as_an_event_target(
        tmp_path, pid, how):
    # Two events, an initial assignment beside the event, an algebraic rule beside the event:
    # each is still "only event assignments set it" to libpetab's CheckModelEntityEligibility.
    yaml = _sbml_problem(tmp_path / 'p', pid, how)
    assert any('target of an event assignment' in m for m in r2.lint_messages(yaml))
    with pytest.raises(PybnfError, match=f"'{pid}' \\(estimated\\): in the model m.xml it is "
                                         "the target of an event assignment,"):
        import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 4. A fixed row of a rule target, a species or a compartment that another table names
# ---------------------------------------------------------------------------

# Finding 2. An estimated row of a rule target, a species or a compartment that another table
# names is allowed, as libpetab-python allows it (group 3). A fixed row goes first to the older refusals
# (#945, #1108), which refuse it whatever names it, saying "libpetab's lint rejects this row";
# libpetab's lint is clean on each problem below. The same refusal is on main.
@pytest.mark.xfail(strict=True, reason=(
    'review 4 finding 2 (same on main): a fixed rule target, species or compartment that '
    'another table names is refused with "libpetab\'s lint rejects this row"; the lint is clean'))
@pytest.mark.parametrize('how', ['targetValue', 'noiseParameters', 'observableParameters'])
@pytest.mark.parametrize('pid', ['prate', 'prule', 'pboth', 'A', 'c'])
def test_finding_2_a_fixed_row_another_table_names(tmp_path, pid, how):
    yaml = _sbml_problem(tmp_path / 'p', pid, how, estimate=False)
    assert r2.lint_messages(yaml) == []
    assert r2.libpetab_refused(yaml) == set()
    try:
        import_job(yaml, tmp_path / 'out')
    except (PybnfError, NotImplementedError) as exc:
        assert "lint rejects this row" not in str(exc)


@pytest.mark.parametrize('how', ['targetValue', 'noiseParameters', 'observableParameters'])
@pytest.mark.parametrize('pid', ['prate', 'prule', 'pboth', 'A', 'c'])
def test_control_the_same_row_estimated_is_allowed_by_both(tmp_path, pid, how):
    yaml = _sbml_problem(tmp_path / 'p', pid, how)
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 5. The export refusal's advice for a formula that names the parameter
# ---------------------------------------------------------------------------

Y_TC = '# time\ty\n0\t0\n1\t40\n2\t60\n'


def _half_sse_as_petab(yaml, est):
    """Half the sum of squares of the exported problem on the closed form of A <-> B, each
    symbol of the observableFormula read as PEtab reads it: a model parameter at its value in
    that experiment, any other name from the parameters table."""
    prob = pv2.Problem.from_yaml(str(yaml))
    conds = {c.id: c for c in prob.conditions}
    exps = {e.id: e for e in prob.experiments}
    (obs,) = prob.observables
    total = 0.0
    for m in prob.measurements:
        v = dict(r2.MODEL)
        v.update({k: x for k, x in est.items() if k in v})
        if m.experiment_id:
            (per,) = exps[m.experiment_id].sorted_periods
            for cid in per.condition_ids:
                for ch in conds[cid].changes:
                    e = ch.target_value
                    v[ch.target_id] = float(e.subs({s: est[s.name] for s in e.free_symbols}))
        names = {**est, **v, 'Obs_B': r2.step(0.0, v, m.time)}
        y = float(obs.formula.subs({s: names[s.name] for s in obs.formula.free_symbols}))
        total += (y - m.measurement) ** 2
    return total / 2


def _formula_job(root, experiments, conditions, formula, free):
    return r2._job(root, experiments, {'ko.exp': Y_TC, 'wt.exp': Y_TC}, conditions=conditions,
                   extra=f'observable: y, formula: {formula}\n', objective='sos', free=free)


def test_the_formula_advice_gives_a_job_that_exports_and_scores_the_same(tmp_path):
    pytest.importorskip('bngsim')
    refused = _formula_job(tmp_path / 'refused', [_KO], ['ko, perturbations: kr = 0'],
                           'Obs_B + 100*kr', ('kf 0.05 3', 'kr 0.02 2'))
    with pytest.raises(PybnfError, match='give that formula a fit parameter of its own'):
        export_job(refused, tmp_path / 'petab0')
    # As the message says: kr is no longer fitted, and the formula has a fit parameter s.
    advised = _formula_job(tmp_path / 'advised', [_KO], ['ko, perturbations: kr = 0'],
                           'Obs_B + 100*s', ('kf 0.05 3', 's 0.02 2'))
    yaml = export_job(advised, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    assert {p.id for p in pv2.Problem.from_yaml(str(yaml)).parameters} == {'kf', 's'}
    was = r3._objective(refused, {'kf': 0.9, 'kr': 0.35})
    now = r3._objective(advised, {'kf': 0.9, 's': 0.35})
    assert now == pytest.approx(was, rel=1e-9)
    assert _half_sse_as_petab(yaml, {'kf': 0.9, 's': 0.35}) == pytest.approx(now, rel=1e-4)


# ---------------------------------------------------------------------------
# 6. A formula naming a fitted parameter that a condition sets, in a job that exports
# ---------------------------------------------------------------------------

# Finding 4 (the same on main; not from this change). The new message and docs say what goes
# wrong when a measurement-model formula names a fitted parameter the conditions set: "the
# fitter reads the fitted value there, which the exported problem cannot". The export refuses
# only the job in which EVERY experiment sets the parameter. The message's first advice ("add
# an experiment that runs at the fitted value") leads to the job below, which exports, passes
# libpetab's lint, and scores differently from the fitter: in experiment ko the fitter's
# formula reads the fitted kr and PEtab's reads the model's kr, which cond_ko set.
@pytest.mark.xfail(strict=True, reason=(
    'review 4 finding 4 (same on main): a formula that names a fitted parameter a condition '
    'sets is exported verbatim, so PEtab scores it at the condition\'s value and the fitter at '
    'the fitted value; the export is lint-clean and not refused'))
@pytest.mark.parametrize('perturbation', ['kr = 0', 'kr * 2'])
def test_finding_4_a_formula_naming_a_parameter_one_experiment_sets(tmp_path, perturbation):
    pytest.importorskip('bngsim')
    conf = _formula_job(tmp_path / 'job', ['wt, data: wt.exp', _KO],
                        [f'ko, perturbations: {perturbation}'], 'Obs_B + 100*kr',
                        ('kf 0.05 3', 'kr 0.02 2'))
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    assert _half_sse_as_petab(yaml, {'kf': 0.9, 'kr__REF': 0.35}) == pytest.approx(
        r3._objective(conf, POINT), rel=1e-4)


def test_control_the_same_formula_without_a_condition_scores_the_same(tmp_path):
    pytest.importorskip('bngsim')
    conf = _formula_job(tmp_path / 'job', ['wt, data: wt.exp'], [], 'Obs_B + 100*kr',
                        ('kf 0.05 3', 'kr 0.02 2'))
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert _half_sse_as_petab(yaml, {'kf': 0.9, 'kr': 0.35}) == pytest.approx(
        r3._objective(conf, POINT), rel=1e-4)
