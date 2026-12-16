"""Tests added by the second independent review of the #956 fix.

Three groups:

1. the new export shapes against oracles that do not go through the exporter: libpetab-python
   (its valid set and its full lint), and PyBNF's own simulation of the job compared with the
   exported tables evaluated by hand on the closed form of the model A <-> B;
2. which job shapes the export's new refusal takes and which it leaves;
3. the review's findings. Those fixed in the same change are plain tests; those left as they
   are (a fit parameter that only a pre-equilibration sets, a scan that is the only experiment
   of the only model with its parameter) are ``xfail(strict=True)`` with the reason.
"""
import math
import os

import pytest

from pybnf.petab import export_job, import_job
from pybnf.printing import PybnfError

pytest.importorskip('petab.v2')
import petab.v2 as pv2  # noqa: E402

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
TIME_COURSE = '# time\tObs_B\tObs_B_SD\n0\t0\t1\n1\t40\t1\n2\t60\t1\n'


def _job(root, experiments, exp_files, free=('kf  0.05  3.0', 'kr  0.02  2.0'), conditions=(),
         objective='chi_sq', model=REVERSIBLE, extra=''):
    root.mkdir()
    (root / 'm.bngl').write_text(model)
    for name, text in exp_files.items():
        (root / name).write_text(text)
    (root / 'job.conf').write_text(
        'output_dir = output/job\nedition = 2\nmodel: m.bngl\nbngl_backend = bngsim\n'
        f'job_type = de\nobjective = {objective}\n' + extra
        + ''.join(f'condition: {c}\n' for c in conditions)
        + ''.join(f'experiment: {e}\n' for e in experiments)
        + ''.join(f'uniform_var = {f}\n' for f in free)
        + 'population_size = 12\nmax_iterations = 10\nverbosity = 0\n')
    return root / 'job.conf'


def libpetab_refused(yaml):
    """The parameters-table ids libpetab-python's own valid set leaves out."""
    import petab.v2 as pv2
    from petab.v2.lint import get_valid_parameters_for_parameter_table
    problem = pv2.Problem.from_yaml(str(yaml))
    return {p.id for p in problem.parameters} - get_valid_parameters_for_parameter_table(problem)


def lint_messages(yaml):
    """Every message of libpetab-python's full lint, or the load error."""
    import petab.v2 as pv2
    from petab.v2.lint import lint_problem
    try:
        problem = pv2.Problem.from_yaml(str(yaml))
    except Exception as exc:
        return [f'LOAD: {type(exc).__name__}: {exc}']
    return [f'{type(r).__name__}: {getattr(r, "message", r)}' for r in lint_problem(problem)]


MODEL = {'kf': 0.7, 'kr': 0.2, 'A0': 80.0}


def step(B, v, dt):
    """B after dt under v (closed form); dt = inf -> steady state."""
    s = v['kf'] + v['kr']
    if s == 0:
        return B
    ss = v['A0'] * v['kf'] / s
    if math.isinf(dt):
        return ss
    return ss + (B - ss) * math.exp(-s * dt)


def petab_predictions(yaml, est):
    prob = pv2.Problem.from_yaml(str(yaml))
    conds = {c.id: c for c in prob.conditions}
    exps = {e.id: e for e in prob.experiments}
    out = []
    for m in prob.measurements:
        v = dict(MODEL)
        v.update({k: x for k, x in est.items() if k in MODEL})
        B, tnow = 0.0, None
        periods = exps[m.experiment_id].sorted_periods if m.experiment_id in exps else []
        for i, per in enumerate(periods):
            if tnow is not None:
                B = step(B, v, per.time - tnow)
            before = {**v, **est}
            for cid in per.condition_ids:
                for ch in conds[cid].changes:
                    e = ch.target_value
                    v[ch.target_id] = float(e.subs({s: before[s.name] for s in e.free_symbols}))
            tnow = per.time
        if tnow is None or math.isinf(tnow):
            # single -inf period can't happen here; a lone period starts at 0
            tnow = 0.0 if tnow is None else tnow
        B = step(B, v, m.time - tnow)
        out.append((m.experiment_id, m.time, round(B, 6)))
    return out


def native(conf_path, point):
    from pybnf.parse import load_config
    from pybnf.pset import PSet
    cwd = os.getcwd()
    os.chdir(conf_path.parent)
    try:
        conf = load_config(conf_path.name)
        model = conf.models['m']
        folder = conf_path.parent / 'sim'
        folder.mkdir(exist_ok=True)
        res = model.copy_with_param_set(
            PSet([v.set_value(point[v.name]) for v in conf.variables])).execute(
                str(folder), 'sim', 60)
        out = {}
        for suffix, data in res.items():
            cols = sorted(data.cols, key=data.cols.get)
            out[suffix] = (cols, [[round(float(x), 6) for x in row] for row in data.data])
        return out
    finally:
        os.chdir(cwd)



TC = TIME_COURSE


def D(p):
    return f'# {p}\tObs_B\n0.1\t70\n0.2\t62\n0.4\t51\n'


SCAN = 'type: parameter_scan, '
CASES = {
 # name: (experiments, files, conditions, objective, free)
 'dose_first_then_wt':  (['dose, data: dose.exp', 'wt, data: wt.exp'], {'wt.exp': TC, 'dose.exp': D('kr')}, [], 'sos', None),
 'two_scans_kr_kf':     (['d1, data: d1.exp', 'd2, data: d2.exp'], {'d1.exp': D('kr'), 'd2.exp': D('kf')}, [], 'sos', None),
 'two_scans_kr_kr':     (['d1, data: d1.exp', 'd2, data: d2.exp'], {'d1.exp': D('kr'), 'd2.exp': D('kr')}, [], 'sos', None),
 'scan_kr_plus_none_tc':(['dose, data: dose.exp', 'wt, condition: nn, data: wt.exp'], {'wt.exp': TC, 'dose.exp': D('kr')}, ['nn, perturbations: none'], 'sos', None),
 'pdr_none_pre':        (['pd, preequilibrate: nn, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('kr')}, ['nn, perturbations: none'], 'sos', None),
 'pdr_pre_rel_kr':      (['pd, preequilibrate: eq, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('kr')}, ['eq, perturbations: kr * 2'], 'sos', None),
 'pdr_wash_other':      (['pd, preequilibrate: eq, condition: w, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('kr')}, ['eq, perturbations: A0 = 50', 'w, perturbations: A0 = 60'], 'sos', None),
 'pdr_wash_fixedswept': (['pd, preequilibrate: eq, condition: w, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('A0')}, ['eq, perturbations: kf * 2', 'w, perturbations: kf * 0.5'], 'sos', None),
 'pe_none_then_abs':    (['pe, preequilibrate: nn, condition: ko, data: ko.exp'], {'ko.exp': TC}, ['nn, perturbations: none', 'ko, perturbations: kr = 0'], 'chi_sq', None),
 'pe_abs_then_washout': (['pe, preequilibrate: ko, data: ko.exp'], {'ko.exp': TC}, ['ko, perturbations: kr = 0'], 'chi_sq', None),
 'pe_abs_then_rel':     (['pe, preequilibrate: ko, condition: r, data: ko.exp'], {'ko.exp': TC}, ['ko, perturbations: kr = 0', 'r, perturbations: kr * 2'], 'chi_sq', None),
 'abs_paramref':        (['ko, condition: ko, data: ko.exp'], {'ko.exp': TC}, ['ko, perturbations: kr = kr_ko'], 'chi_sq', ('kf  0.05  3.0', 'kr  0.02  2.0', 'kr_ko 0.02 2.0')),
 'fixed_target_paramref_kr': (['ko, condition: ko, data: ko.exp'], {'ko.exp': TC}, ['ko, perturbations: A0 = kr'], 'chi_sq', None),
 'rel_plus_zero':       (['ko, condition: ko, data: ko.exp'], {'ko.exp': TC}, ['ko, perturbations: kr + 0'], 'chi_sq', None),
 'scan_fixed_A0':       (['dose, data: dose.exp'], {'dose.exp': D('A0')}, [], 'sos', None),
 'scan_kr_plus_abs_and_wt': (['wt, data: wt.exp', 'ko, condition: ko, data: ko.exp', 'dose, data: dose.exp'], {'wt.exp': TC, 'ko.exp': TC, 'dose.exp': D('kr')}, ['ko, perturbations: kr = 0'], 'sos', None),
 'unused_cond_rel':     (['ko, condition: ko, data: ko.exp'], {'ko.exp': TC}, ['ko, perturbations: kr = 0', 'spare, perturbations: kr * 2'], 'chi_sq', None),
 'scan_kr_pe_other':    (['pe, preequilibrate: eq, data: ko.exp', 'dose, data: dose.exp'], {'ko.exp': TC, 'dose.exp': D('kr')}, ['eq, perturbations: kf * 2'], 'sos', None),
}

CASES.update({
 'pe_abs_then_other':   (['pe, preequilibrate: eq, condition: m, data: ko.exp'], {'ko.exp': TC}, ['eq, perturbations: kr = 0', 'm, perturbations: A0 = 50'], 'chi_sq', None),
 'pe_abs_then_other_fit': (['pe, preequilibrate: eq, condition: m, data: ko.exp'], {'ko.exp': TC}, ['eq, perturbations: kr = 0', 'm, perturbations: kf * 2'], 'chi_sq', None),
 'pdr_abs_other_pre':   (['pd, preequilibrate: eq, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('kr')}, ['eq, perturbations: A0 = 50'], 'sos', None),
 'pdr_abs_other_pre_t': (['pd, preequilibrate: eq, ' + SCAN + 't_end: 1, data: dose.exp'], {'dose.exp': D('kr')}, ['eq, perturbations: A0 = 50'], 'sos', None),
 'pdr_none_pre_t':      (['pd, preequilibrate: nn, ' + SCAN + 't_end: 1, data: dose.exp'], {'dose.exp': D('kr')}, ['nn, perturbations: none'], 'sos', None),
 'scan_kr_t_plus_wt':   (['wt, data: wt.exp', 'dose, t_end: 1, data: dose.exp'], {'wt.exp': TC, 'dose.exp': D('kr')}, [], 'sos', None),
})
CASES.update({
 'pdr_abs_kr_pre_wash_repeats': (['pd, preequilibrate: eq, condition: w, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('A0')}, ['eq, perturbations: kr = 1', 'w, perturbations: kr = 1'], 'sos', None),
 'pdr_abs_kr_pre_wash_other': (['pd, preequilibrate: eq, condition: w, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('A0')}, ['eq, perturbations: kr = 1', 'w, perturbations: kf = 1'], 'sos', ('kr 0.02 2.0',)),
 'pdr_abs_kr_pre_nowash_scanA0': (['pd, preequilibrate: eq, ' + SCAN + 'data: dose.exp'], {'dose.exp': D('A0')}, ['eq, perturbations: kr = 1'], 'sos', None),
 'pe_abs_fixed_then_washout': (['pe, preequilibrate: eq, data: ko.exp'], {'ko.exp': TC}, ['eq, perturbations: A0 = 50'], 'chi_sq', None),
})
CASES.update({
 # A fixed target set to the fitted kr (ADR-0076 parameter reference) beside something that
 # puts kr in the surrogate set: the scan over kr (new in this change) or a relative condition.
 'paramref_plus_scan_kr': (['ic, condition: ic, data: ko.exp', 'dose, data: dose.exp'], {'ko.exp': TC, 'dose.exp': D('kr')}, ['ic, perturbations: A0 = kr'], 'sos', None),
 'paramref_plus_rel_kr':  (['ic, condition: ic, data: ko.exp', 'r, condition: r, data: r.exp'], {'ko.exp': TC, 'r.exp': TC}, ['ic, perturbations: A0 = kr', 'r, perturbations: kr * 2'], 'chi_sq', None),
})


POINT = {'kf': 0.9, 'kr': 0.35}


def _conf(tmp_path, name):
    exps, files, conds, obj, free = CASES[name]
    return _job(tmp_path / 'job', exps, files, conditions=conds, objective=obj,
                      **({} if free is None else {'free': free}))


def _export(tmp_path, name):
    conf = _conf(tmp_path, name)
    return conf, export_job(conf, tmp_path / 'petab') / 'problem.yaml'


def _estimates(yaml):
    import petab.v2 as pv2
    return {p.id: POINT[p.id.replace('__REF', '')]
            for p in pv2.Problem.from_yaml(str(yaml)).parameters}


def _native_by_measurement(conf, yaml):
    """PyBNF's own prediction for each exported measurement row, in table order: the fitter's
    simulation of the job at POINT (bngsim), looked up by experiment and time or dose."""
    import petab.v2 as pv2
    sims = native(conf, POINT)
    prob = pv2.Problem.from_yaml(str(yaml))
    dose_of = {}
    for c in prob.conditions:
        if c.id.startswith('cond_') and c.id[5:].rsplit('_', 1)[-1].isdigit():
            for ch in c.changes:
                if ch.target_value.is_number:
                    dose_of[c.id[5:]] = float(ch.target_value)
    out = []
    for m in prob.measurements:
        if m.experiment_id in sims:
            cols, rows = sims[m.experiment_id]
            row = next(r for r in rows if abs(r[0] - m.time) < 1e-9)
        else:
            stem = m.experiment_id.rsplit('_', 1)[0]
            cols, rows = sims[stem]
            row = next(r for r in rows if abs(r[0] - dose_of[m.experiment_id]) < 1e-9)
        out.append(row[cols.index('Obs_B')])
    return out


# ---------------------------------------------------------------------------
# 1. The new export shapes mean what the job means
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('name', [
    'dose_first_then_wt',     # scan over the fitted kr declared before the time course
    'scan_kr_t_plus_wt',      # the same with a finite scan time
    'pdr_none_pre_t',         # `none` pre-equilibration, then a scan over the fitted kr
    'pdr_abs_other_pre_t',    # a pre-equilibration that sets A0, then the scan over kr
    'pe_none_then_abs',       # equilibrate at the fitted kr, then kr = 0
])
def test_the_exported_tables_predict_what_the_fitter_simulates(tmp_path, name):
    pytest.importorskip('bngsim')
    conf, yaml = _export(tmp_path, name)
    assert libpetab_refused(yaml) == set()
    assert lint_messages(yaml) == []
    by_hand = [b for _e, _t, b in petab_predictions(yaml, _estimates(yaml))]
    assert by_hand == pytest.approx(_native_by_measurement(conf, yaml), rel=1e-4, abs=1e-4)
    # The estimate matters: the same tables at another kr__REF predict something else.
    other = dict(_estimates(yaml), kr__REF=1.4)
    assert [b for _e, _t, b in petab_predictions(yaml, other)] != pytest.approx(by_hand, rel=1e-3)


# ---------------------------------------------------------------------------
# 2. What the new refusal takes and leaves
# ---------------------------------------------------------------------------

EXPORTED = ['two_scans_kr_kf', 'scan_kr_plus_none_tc', 'pdr_none_pre', 'pe_none_then_abs',
            'rel_plus_zero', 'scan_fixed_A0', 'scan_kr_plus_abs_and_wt', 'scan_kr_pe_other',
            'fixed_target_paramref_kr', 'pdr_wash_fixedswept']
REFUSED = {'two_scans_kr_kr': "experiment 'd1' scans it; experiment 'd2' scans it",
           'abs_paramref': "condition 'ko' sets it",
           'unused_cond_rel': "condition 'ko' sets it",
           'pdr_abs_kr_pre_nowash_scanA0': "condition 'eq' sets it",
           'pdr_abs_kr_pre_wash_repeats': "condition 'eq' sets it; condition 'w' sets it"}


@pytest.mark.parametrize('name', EXPORTED)
def test_a_job_with_a_simulation_at_the_fitted_value_exports_a_problem_libpetab_accepts(
        tmp_path, name):
    _conf_path, yaml = _export(tmp_path, name)
    assert libpetab_refused(yaml) == set()
    assert lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert '__REF' not in (tmp_path / 'out' / 'imported.conf').read_text()


@pytest.mark.parametrize('name', sorted(REFUSED))
def test_a_job_with_no_simulation_at_the_fitted_value_is_refused_naming_the_setters(
        tmp_path, name):
    with pytest.raises(PybnfError, match=r"Fit parameter\(s\) \['kr'\] cannot be exported") as e:
        _export(tmp_path, name)
    assert f'({REFUSED[name]})' in str(e.value)
    assert not (tmp_path / 'petab').exists() or not any((tmp_path / 'petab').iterdir())


def test_the_refusals_advice_works(tmp_path):
    # 'add an experiment that runs at the fitted value' and 'fix it (do not fit it)'.
    exps, files, conds, obj, _free = CASES['two_scans_kr_kr']
    added = _job(tmp_path / 'added', exps + ['wt, data: wt.exp'],
                       dict(files, **{'wt.exp': TIME_COURSE}), objective=obj)
    assert lint_messages(export_job(added, tmp_path / 'p1') / 'problem.yaml') == []
    fixed = _job(tmp_path / 'fixed', exps, files, objective=obj, free=('kf  0.05  3.0',))
    assert lint_messages(export_job(fixed, tmp_path / 'p2') / 'problem.yaml') == []


def test_a_pre_equilibrated_scan_over_a_fit_parameter_with_a_wash_is_refused_not_misexported(
        tmp_path):
    # On main this exported kr as both estimated and a condition target. Now every such job is
    # refused (the swept fit parameter is always in the surrogate set), with advice that works.
    with pytest.raises(NotImplementedError, match="Fix 'kr' \\(do not fit it\\)"):
        _export(tmp_path, 'pdr_wash_other')


# ---------------------------------------------------------------------------
# 3. Findings
# ---------------------------------------------------------------------------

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
begin reaction rules
  0 -> X() v3
  X() -> 0 k
end reaction rules
end model
"""
_M = 'xmlns="http://www.w3.org/1998/Math/MathML"'
SBML = f"""<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="m">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies><species id="A" compartment="c" initialAmount="0" hasOnlySubstanceUnits="true" boundaryCondition="false" constant="false"/></listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="0.5" constant="true"/>
      <parameter id="v3" value="5" constant="true"/>
      <parameter id="pevt" value="1" constant="false"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="r1" reversible="false"><listOfProducts><speciesReference species="A" stoichiometry="1" constant="true"/></listOfProducts>
        <kineticLaw><math {_M}><apply><times/><ci>v3</ci><ci>pevt</ci></apply></math></kineticLaw></reaction>
      <reaction id="r2" reversible="false"><listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math {_M}><apply><times/><ci>k</ci><ci>A</ci></apply></math></kineticLaw></reaction>
    </listOfReactions>
    <listOfEvents><event id="ev" useValuesFromTriggerTime="true"><trigger initialValue="true" persistent="true"><math {_M}><apply><gt/><csymbol encoding="text" definitionURL="http://www.sbml.org/sbml/symbols/time">t</csymbol><cn>5</cn></apply></math></trigger>
      <listOfEventAssignments><eventAssignment variable="pevt"><math {_M}><cn>2</cn></math></eventAssignment></listOfEventAssignments></event></listOfEvents>
  </model>
</sbml>
"""
EST = '\ttrue\t0.01\t10\t\n'


def _problem(root, params, *, model=BNGL, lang='bngl', mapping=None, conditions='',
             noise='1', noise_cell=None, placeholders=''):
    root.mkdir(parents=True)
    name = 'm.xml' if lang == 'sbml' else 'm.bngl'
    (root / name).write_text(model)
    (root / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n' + params)
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\tnoisePlaceholders\n'
        f'obsA\tA\t{noise}\tnormal\t{placeholders}\n')
    eid = 'e1' if conditions else ''
    (root / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement'
        + ('\tnoiseParameters\n' if noise_cell else '\n')
        + ''.join(f'obsA\t{eid}\t{t}\t{t}' + (f'\t{noise_cell}\n' if noise_cell else '\n')
                  for t in range(1, 5)))
    yaml = ('format_version: 2.0.0\nparameter_files: [parameters.tsv]\n'
            'observable_files: [observables.tsv]\nmeasurement_files: [measurements.tsv]\n')
    if conditions:
        (root / 'conditions.tsv').write_text('conditionId\ttargetId\ttargetValue\n' + conditions)
        (root / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\ne1\t0\tc1\n')
        yaml += 'condition_files: [conditions.tsv]\nexperiment_files: [experiments.tsv]\n'
    if mapping is not None:
        (root / 'mapping.tsv').write_text('petabEntityId\tmodelEntityId\tname\n' + mapping)
        yaml += 'mapping_files: [mapping.tsv]\n'
    yaml += f'model_files:\n  m:\n    location: {name}\n    language: {lang}\n'
    (root / 'problem.yaml').write_text(yaml)
    return root / 'problem.yaml'


# Finding 1 (high). A mapping row whose petabEntityId equals its modelEntityId is not an alias:
# PEtab v2 allows it (it carries the `name` annotation), libpetab-python loads it and its lint is
# clean. The second commit's `allowed -= set(aliases)` removes the parameter itself, so the
# import refuses a valid problem that main and the first commit import, telling the user to
# "Write 'v3' here instead" of 'v3'.
@pytest.mark.parametrize('params, mapping', [
    ('k' + EST + 'v3\tfalse\t\t\t5\n', 'v3\tv3\tsynthesis rate\n'),
    ('k' + EST, 'k\tk\tdecay rate\n'),
], ids=['fixed v3', 'estimated k'])
def test_finding_1_a_parameter_with_an_identity_mapping_row_still_imports(tmp_path, params,
                                                                          mapping):
    yaml = _problem(tmp_path / 'p', params, mapping=mapping)
    assert libpetab_refused(yaml) == set()
    assert lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


def test_finding_1_control_an_identity_mapping_row_of_an_observable_imports(tmp_path):
    yaml = _problem(tmp_path / 'p', 'k' + EST, mapping='A\tA\tthe observable\n')
    assert lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


# Finding 2 (medium). The second commit takes an event-assignment target out of the models'
# parameters, but another table still adds it back: a condition targetValue or a
# noiseParameters cell that names it. libpetab-python's lint refuses the row either way
# (CheckModelEntityEligibility); the import accepts it and fits a parameter the model sets.
@pytest.mark.parametrize('kw', [
    dict(conditions='c1\tv3\tpevt\n'),
    dict(noise='noiseParameter1_obsA', placeholders='noiseParameter1_obsA', noise_cell='pevt'),
], ids=['targetValue', 'noiseParameters'])
def test_finding_2_an_event_assignment_target_another_table_names_is_refused(tmp_path, kw):
    yaml = _problem(tmp_path / 'p', 'k' + EST + 'pevt' + EST, model=SBML, lang='sbml', **kw)
    assert any('target of an event assignment' in m for m in lint_messages(yaml))
    with pytest.raises(PybnfError, match='event assignment'):
        import_job(yaml, tmp_path / 'out')


def test_finding_2_control_the_plain_event_assignment_target_is_refused(tmp_path):
    yaml = _problem(tmp_path / 'p', 'k' + EST + 'pevt' + EST, model=SBML, lang='sbml')
    with pytest.raises(PybnfError, match='event assignment'):
        import_job(yaml, tmp_path / 'out')


# Finding 3 (medium). A condition that sets a fixed target to the fitted kr (`A0 = kr`,
# ADR-0076) is written with the model name `kr` as its targetValue. Once the scan puts kr in
# the surrogate set (new in this change), `kr` is no longer a parameters-table id: libpetab's
# lint refuses the problem (CheckInitialChangeSymbols), and read as PEtab the condition sets A0
# to the model file's kr (0.2), not the estimate. On main the same happens when a relative
# condition puts kr in the set ('paramref_plus_rel_kr'); the scan route into it is new.
@pytest.mark.parametrize('name', ['paramref_plus_scan_kr', 'paramref_plus_rel_kr'])
def test_finding_3_a_parameter_reference_to_a_surrogate_parameter_exports_a_valid_problem(
        tmp_path, name):
    _conf_path, yaml = _export(tmp_path, name)
    assert lint_messages(yaml) == []


def test_finding_3_the_exported_tables_predict_what_the_fitter_simulates(tmp_path):
    pytest.importorskip('bngsim')
    conf, yaml = _export(tmp_path, 'paramref_plus_scan_kr')
    sims = native(conf, POINT)
    cols, rows = sims['icic']          # experiment ic under condition ic
    by_hand = [b for e, _t, b in petab_predictions(yaml, _estimates(yaml)) if e == 'ic']
    assert by_hand == pytest.approx([r[cols.index('Obs_B')] for r in rows], rel=1e-4, abs=1e-4)


# Finding 4 (low; root cause known and older). The refusal's test is "a condition names
# p__REF", not "a simulation runs at the fitted value". A pre-equilibration that sets kr = 0
# keeps it through the measured phase in the fitter (the suite's own strict xfail
# test_fit_parameter_set_only_in_the_equilibration_carries_into_the_measured_phase), so no
# simulation of this job runs at the fitted kr, yet it exports kr__REF with a re-pin at time 0
# that the fitter does not do. docs/petab.rst now says such a job is refused.
@pytest.mark.xfail(strict=True, reason='finding 4: a pre-equilibration that sets the fit '
                   'parameter, with no later setter, is exported with a re-pin the fitter does '
                   'not do; no simulation runs at the fitted value')
@pytest.mark.parametrize('name', ['pe_abs_then_washout', 'pe_abs_then_other'])
def test_finding_4_a_fit_parameter_only_the_pre_equilibration_sets(tmp_path, name):
    pytest.importorskip('bngsim')
    conf = _conf(tmp_path, name)
    try:
        yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    except PybnfError as exc:
        assert 'no simulation of the job runs at the fitted value' in str(exc)
        return
    by_hand = [b for _e, _t, b in petab_predictions(yaml, _estimates(yaml))]
    assert by_hand == pytest.approx(_native_by_measurement(conf, yaml), rel=1e-4, abs=1e-4)


# Finding 5 (low). Two models: the scan over kr is model a's only experiment and model b has no
# kr. No simulation runs at the fitted kr, but b's wildtype experiment gets cond_wildtype
# (kr = kr__REF), which names the surrogate, so the job is exported. libpetab-python reads one
# model only, so there is no reference; the criterion is the refusal's own.
MODEL_B = """begin model
begin parameters
  kb 0.3
  C0 10
end parameters
begin molecule types
  C()
end molecule types
begin seed species
  C() C0
end seed species
begin observables
  Molecules Obs_C C()
end observables
begin reaction rules
  C() -> 0 kb
end reaction rules
end model
"""


@pytest.mark.xfail(strict=True, reason='finding 5: the surrogate is named only by a condition '
                   'applied to a model that has no such parameter')
def test_finding_5_a_scan_that_is_the_only_experiment_of_the_only_model_with_the_parameter(
        tmp_path):
    (tmp_path / 'a.bngl').write_text(REVERSIBLE)
    (tmp_path / 'b.bngl').write_text(MODEL_B)
    (tmp_path / 'dose.exp').write_text('# kr\tObs_B\n0.1\t70\n0.2\t62\n0.4\t51\n')
    (tmp_path / 'wt.exp').write_text('# time\tObs_C\n0\t10\n1\t7\n2\t5\n')
    (tmp_path / 'job.conf').write_text(
        'edition = 2\njob_type = de\nobjective = sos\nmodel: a.bngl\nmodel: b.bngl\n'
        'experiment: dose, model: a.bngl, data: dose.exp\n'
        'experiment: wt, model: b.bngl, data: wt.exp\n'
        'uniform_var = kf 0.05 3\nuniform_var = kr 0.02 2\nuniform_var = kb 0.02 2\n')
    with pytest.raises(PybnfError, match='no simulation of the job runs at the fitted value'):
        export_job(tmp_path / 'job.conf', tmp_path / 'petab')


# Finding 6 (low, message). The orphan-<p>__REF line says "every experiment sets 'k' itself"
# and "the data cannot inform 'k'" whenever the id ends in __REF and the stem is a parameter.
# In a problem with no condition at all, nothing sets k, and k is fitted from the data.
def test_finding_6_the_orphan_surrogate_message_is_true_when_no_condition_sets_the_parameter(
        tmp_path):
    yaml = _problem(tmp_path / 'p', 'k' + EST + 'k__REF' + EST)
    assert libpetab_refused(yaml) == {'k__REF'}
    with pytest.raises(PybnfError) as e:
        import_job(yaml, tmp_path / 'out')
    line = next(ln for ln in str(e.value).splitlines() if ln.startswith("  - 'k__REF'"))
    assert 'every experiment sets' not in line and 'cannot inform' not in line


def test_finding_6_control_the_orphan_message_when_a_condition_does_set_the_parameter(tmp_path):
    yaml = _problem(tmp_path / 'p', 'v3' + EST + 'k__REF' + EST, conditions='c1\tk\t2\n')
    assert libpetab_refused(yaml) == {'k__REF'}
    with pytest.raises(PybnfError, match="the condition 'c1' sets 'k' to a value of its own"):
        import_job(yaml, tmp_path / 'out')
