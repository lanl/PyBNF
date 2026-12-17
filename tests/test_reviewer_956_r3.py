"""Tests added by the third independent review of the #956 fix.

Groups:

1. ``_names_the_estimate`` (pybnf/petab/conditions.py), which writes a parameter reference
   ``A0 = kr`` to a parameter of the surrogate set as ``A0 = kr__REF`` and leaves everything
   else alone (other names, numbers in exponent notation, species expressions).
2. The export of a condition value naming a surrogate parameter, against PyBNF's importer
   (round trip) and against the fitter's own simulation (bngsim) with the exported tables
   evaluated by hand on the closed form of A <-> B.
3. SBML rule and event targets that another table names, against libpetab-python's full lint.
4. Identity mapping rows and the orphan ``<p>__REF`` message.
5. A measurement-model formula that names a fitted parameter of the surrogate set.

The review's findings are fixed in the same change, except a species expression whose
parameter a condition sets, which the export writes as main does (``xfail(strict=True)``).
"""
import math
import os
import sys

import pytest

pytest.importorskip('petab.v2')
import petab.v2 as pv2  # noqa: E402

from pybnf.petab import export_job, import_job  # noqa: E402
from pybnf.petab.conditions import _condition_rows_for, _names_the_estimate  # noqa: E402
from pybnf.printing import PybnfError  # noqa: E402

# The second review's helpers (the job writer, the lint wrapper, the SBML and BNGL models, the
# fitter's own simulation) are reused from the worktree's tests/ directory.
import pybnf  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(pybnf.__file__)), 'tests'))
import test_reviewer_956_r2 as r2  # noqa: E402

TC = r2.TIME_COURSE
POINT = {'kf': 0.9, 'kr': 0.35}


def _job(tmp_path, experiments, conditions, **kw):
    return r2._job(tmp_path / 'job', experiments,
                   {'wt.exp': TC, 'ko.exp': TC, 'r.exp': TC, 'dose.exp': r2.D('kr')},
                   conditions=conditions, **kw)


def _conditions(yaml):
    return [tuple(line.split('\t')) for line in
            (yaml.parent / 'conditions.tsv').read_text().splitlines()[1:]]


# ---------------------------------------------------------------------------
# 1. _names_the_estimate
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('var, op, val, surrogate, expected', [
    ('A0', '=', 'kr', {'kr'}, 'kr__REF'),
    ('A0', '=', 'kr2', {'kr'}, 'kr2'),            # a longer name that starts with it
    ('A0', '=', 'kr__REF', {'kr'}, 'kr__REF'),    # already the estimate
    ('A0', '=', 'kf', {'kr'}, 'kf'),              # a free parameter outside the set
    ('A0', '=', 2.5, {'kr'}, 2.5),                # a number is not a string
    ('A0', '=', 'kr', set(), 'kr'),
    ('A0', '*', 'kr', {'kr'}, 'kr'),              # a relative op keeps the user's name
    ('B()', '=', 'kr', {'kr'}, 'kr'),             # a species value is left as written
    ('B()', '=', 'kr*(NA*Vecf)', {'kr'}, 'kr*(NA*Vecf)'),
])
def test_names_the_estimate_rewrites_a_bare_reference_only(var, op, val, surrogate, expected):
    assert _names_the_estimate(var, op, val, surrogate) == expected


# Finding 2. The rewrite matches a name anywhere a letter starts one, also inside a number: the
# exponent of '1e3' is the name 'e3', and of '1e-3' the name 'e'. A species value is kept as the
# string the conf wrote, so with a fitted parameter named e3 (E2, e, E ...) in the surrogate
# set, a species amount written in exponent notation is exported as '1e3__REF'.
@pytest.mark.parametrize('val, surrogate', [
    ('1e3', {'e3'}), ('2.5E2', {'E2'}), ('1e-3', {'e'}), ('3E+2*kr', {'E', 'kr'}),
])
def test_finding_2_a_number_in_exponent_notation_is_left_alone(val, surrogate):
    assert _names_the_estimate('B()', '=', val, surrogate) == val
    assert _names_the_estimate('A0', '=', val, surrogate) == val


def test_finding_2_a_species_amount_in_exponent_notation_exports_as_a_number(tmp_path):
    conf = _job(tmp_path, ['pe, preequilibrate: eq, condition: w, data: ko.exp'],
                ['eq, perturbations: e2 * 2', 'w, perturbations: e2 * 2, "B()" = 1e2'],
                free=('kf 0.05 3', 'e2 0.02 2'), model=r2.REVERSIBLE.replace('kr', 'e2'))
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    value = next(v for _c, t, v in _conditions(yaml) if t == 'species_B')
    assert float(value) == 100.0
    assert r2.lint_messages(yaml) == []


def test_finding_2_control_the_same_job_with_the_amount_written_plainly(tmp_path):
    conf = _job(tmp_path, ['pe, preequilibrate: eq, condition: w, data: ko.exp'],
                ['eq, perturbations: e2 * 2', 'w, perturbations: e2 * 2, "B()" = 100'],
                free=('kf 0.05 3', 'e2 0.02 2'), model=r2.REVERSIBLE.replace('kr', 'e2'))
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert ('cond_w', 'species_B', '100') in _conditions(yaml)
    assert r2.lint_messages(yaml) == []


def test_condition_rows_write_the_estimate_for_a_parameter_reference_not_a_species_expression():
    rows = _condition_rows_for(
        'c', [('A0', '=', 'kr'), ('B()', '=', 'kr*10'), ('kf', '*', 2.0)], {'kr', 'kf'},
        lambda v: 80.0, {'B()': 'species_B'})
    assert [(r.target_id, r.target_value) for r in rows] == [
        ('kf', 'kf__REF * 2'), ('kr', 'kr__REF'), ('A0', 'kr__REF'), ('species_B', 'kr*10')]


# ---------------------------------------------------------------------------
# 2. The export of a value naming a surrogate parameter
# ---------------------------------------------------------------------------

# Finding 1. The export now writes `A0 = kr__REF` (lint-clean), but PyBNF's own importer does
# not read it back: _perturbation_from_row knows `kr__REF` only as the base pin of `kr` itself
# or at the head of a relative op, and looks a bare id up among the conf names (`kr`), so it
# raises NotImplementedError calling the value "an expression, not ... a single parameter
# reference". On main both jobs exported `A0 = kr` (not valid PEtab) and re-imported to the
# original job; at 9e76cd1d PyBNF cannot import its own export of them.
@pytest.mark.parametrize('name', ['paramref_plus_scan_kr', 'paramref_plus_rel_kr'])
def test_finding_1_an_export_with_a_reference_to_a_surrogate_parameter_reimports(tmp_path, name):
    _conf, yaml = r2._export(tmp_path, name)
    assert ('cond_ic', 'A0', 'kr__REF') in _conditions(yaml)
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert 'condition: ic, perturbations: A0 = kr\n' in text
    assert '__REF' not in text


# The same for a species expression, which the importer keeps verbatim: the import succeeds and
# writes a conf whose condition names `kr__REF`, a name the job does not have.
def test_finding_1_a_species_expression_naming_a_surrogate_parameter_reimports(tmp_path):
    conf = _job(tmp_path, ['r, condition: r, data: r.exp',
                           'pe, preequilibrate: eq, condition: w, data: ko.exp'],
                ['r, perturbations: kr * 2', 'eq, perturbations: A0 = 50',
                 'w, perturbations: "B()" = kr*10'])
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    text = (tmp_path / 'out' / 'imported.conf').read_text()
    assert '__REF' not in text
    assert '"B()" = kr*10' in text


def by_hand(yaml, est):
    """B at each measurement: the exported tables evaluated on the closed form of A <-> B. A
    period's targetValues are all read at the values before the period (PEtab v2); a change of
    `species_B` sets B and leaves A."""
    prob = pv2.Problem.from_yaml(str(yaml))
    conds = {c.id: c for c in prob.conditions}
    exps = {e.id: e for e in prob.experiments}
    out = {}
    for m in prob.measurements:
        v = dict(r2.MODEL)
        v.update({k: x for k, x in est.items() if k in v})
        state = {'A': None, 'B': 0.0}

        def run(dt):
            if state['A'] is None:
                state['A'] = v['A0']
            total = state['A'] + state['B']
            s = v['kf'] + v['kr']
            ss = total * v['kf'] / s
            state['B'] = ss if math.isinf(dt) else ss + (state['B'] - ss) * math.exp(-s * dt)
            state['A'] = total - state['B']

        tnow = None
        for per in exps[m.experiment_id].sorted_periods:
            if tnow is not None:
                run(per.time - tnow)
            before = {**v, **est}
            new = {}
            for cid in per.condition_ids:
                for ch in conds[cid].changes:
                    e = ch.target_value
                    new[ch.target_id] = float(e.subs({s: before[s.name] for s in e.free_symbols}))
            for target, x in new.items():
                if target == 'species_B':
                    if state['A'] is None:
                        state['A'] = v['A0']
                    state['B'] = x
                else:
                    v[target] = x
            tnow = per.time
        run(m.time - tnow)
        out.setdefault(m.experiment_id, []).append(round(state['B'], 6))
    return out


def _both(tmp_path, experiments, conditions, experiment, suffix=None):
    """(the exported tables by hand, the fitter's simulation) for one experiment at POINT."""
    pytest.importorskip('bngsim')
    conf = _job(tmp_path, experiments, conditions)
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    est = {p.id: POINT[p.id.replace('__REF', '')]
           for p in pv2.Problem.from_yaml(str(yaml)).parameters}
    cols, rows = r2.native(conf, POINT)[suffix or experiment]
    return by_hand(yaml, est)[experiment], [r[cols.index('Obs_B')] for r in rows]


PE = 'pe, preequilibrate: eq, condition: w, data: ko.exp'


def test_a_species_expression_naming_a_surrogate_parameter_left_at_its_estimate(tmp_path):
    # kr is in the surrogate set by experiment r; neither period of pe sets it. The rewrite to
    # kr__REF is what the fitter computes.
    hand, native = _both(
        tmp_path, ['r, condition: r, data: r.exp', PE],
        ['r, perturbations: kr * 2', 'eq, perturbations: A0 = 50',
         'w, perturbations: "B()" = kr*10'], 'pe')
    assert hand == pytest.approx(native, rel=1e-4, abs=1e-4)
    assert hand[0] == pytest.approx(3.5)


def test_a_parameter_reference_beside_an_absolute_set_of_the_same_parameter(tmp_path):
    # `kr = 0, A0 = kr` in the job's only experiment: the fitter sets A0 to the fitted kr (the
    # reference is to the fit vector), so the estimate matters and the export must not refuse
    # the job. It writes A0 = kr__REF, and the tables predict what the fitter simulates.
    hand, native = _both(tmp_path, ['ko, condition: ko, data: ko.exp'],
                         ['ko, perturbations: kr = 0, A0 = kr'], 'ko', suffix='koko')
    assert hand == pytest.approx(native, rel=1e-4, abs=1e-4)


# Finding 3. In a species expression the fitter does not read the fit vector: BioNetGen
# evaluates `kr*10` in the model at the moment of the setConcentration, after the condition's
# own setParameter and with whatever an earlier phase left. So `kr__REF` is the right name only
# where the parameter is at its estimate at that moment. Where the same condition sets kr
# (wash or pre-equilibration), or the pre-equilibration set it and the measured condition does
# not, the exported value is the estimate and the fitter's is the set value. All three export
# lint-clean. (On main the first wrote `kr*10`, read by PEtab at the value before the period,
# also not the fitter's; the second was refused by libpetab's lint; the third was right for
# B(0): 9.0 on main and in the fitter, 3.5 now.)
_SAME_ON_MAIN = pytest.mark.xfail(strict=True, reason=(
    'a species expression is evaluated by the fitter at the value the same condition gives the '
    'parameter; the export writes the expression as written, as on main, where PEtab reads it '
    'at the value before the period (and lint refuses it in a first period)'))


@pytest.mark.parametrize('conditions', [
    pytest.param(['eq, perturbations: kr = 0.9', 'w, perturbations: kr = 0.3, "B()" = kr*10'],
                 id='the wash sets kr too', marks=_SAME_ON_MAIN),
    pytest.param(['eq, perturbations: kr = 0.9, "B()" = kr*10', 'w, perturbations: kr = 0.3'],
                 id='the pre-equilibration sets kr too', marks=_SAME_ON_MAIN),
    pytest.param(['eq, perturbations: kr = 0.9', 'w, perturbations: "B()" = kr*10'],
                 id='the pre-equilibration set kr'),
])
def test_finding_3_a_species_expression_naming_a_parameter_the_conditions_set(tmp_path,
                                                                             conditions):
    hand, native = _both(tmp_path, ['wt, data: wt.exp', PE], conditions, 'pe')
    assert hand[0] == pytest.approx(native[0], rel=1e-4, abs=1e-4)


# ---------------------------------------------------------------------------
# 3. SBML rule and event targets that another table names
# ---------------------------------------------------------------------------

_M = r2._M
SBML = (r2.SBML
        .replace('<parameter id="pevt" value="1" constant="false"/>',
                 '<parameter id="pevt" value="1" constant="false"/>'
                 '<parameter id="prate" value="1" constant="false"/>'
                 '<parameter id="prule" constant="false"/>'
                 '<parameter id="pboth" value="1" constant="false"/>')
        .replace('<listOfEvents>', f"""<listOfRules>
      <rateRule variable="pboth"><math {_M}><cn>0.1</cn></math></rateRule>
      <rateRule variable="prate"><math {_M}><cn>0.1</cn></math></rateRule>
      <assignmentRule variable="prule"><math {_M}><apply><times/><ci>k</ci><cn>2</cn></apply></math></assignmentRule>
    </listOfRules>
    <listOfEvents>""")
        .replace(f'<eventAssignment variable="pevt"><math {_M}><cn>2</cn></math></eventAssignment>',
                 f'<eventAssignment variable="pevt"><math {_M}><cn>2</cn></math></eventAssignment>'
                 f'<eventAssignment variable="pboth"><math {_M}><cn>2</cn></math></eventAssignment>'))
NAMED = {'plain': {},
         'targetValue': lambda pid: dict(conditions=f'c1\tv3\t{pid}\n'),
         'noiseParameters': lambda pid: dict(noise='noiseParameter1_obsA',
                                             placeholders='noiseParameter1_obsA', noise_cell=pid)}


def _sbml_problem(tmp_path, pid, how):
    kw = NAMED[how](pid) if callable(NAMED[how]) else {}
    return r2._problem(tmp_path / 'p', 'k' + r2.EST + pid + r2.EST, model=SBML, lang='sbml', **kw)


@pytest.mark.parametrize('pid', ['prate', 'prule', 'pevt', 'pboth'])
def test_a_rule_or_event_target_nothing_else_names_is_refused_by_both(tmp_path, pid):
    yaml = _sbml_problem(tmp_path, pid, 'plain')
    assert r2.lint_messages(yaml) != []
    with pytest.raises(PybnfError, match=f"'{pid}' \\(estimated\\): in the model m.xml it is the "
                                         "target of"):
        import_job(yaml, tmp_path / 'out')


@pytest.mark.parametrize('how', ['targetValue', 'noiseParameters'])
@pytest.mark.parametrize('pid', ['prate', 'prule'])
def test_a_rule_target_another_table_names_is_allowed_by_both(tmp_path, pid, how):
    yaml = _sbml_problem(tmp_path, pid, how)
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


@pytest.mark.parametrize('how', ['targetValue', 'noiseParameters'])
def test_an_event_target_another_table_names_is_refused_by_both(tmp_path, how):
    yaml = _sbml_problem(tmp_path, 'pevt', how)
    assert any('target of an event assignment' in m for m in r2.lint_messages(yaml))
    with pytest.raises(PybnfError, match='event assignment'):
        import_job(yaml, tmp_path / 'out')


# Finding 4. A parameter that a rate rule AND an event assignment set, named by another table.
# libpetab-python's CheckModelEntityEligibility only looks at ids its model-level valid set
# holds, and a rule target is not in that set, so its lint passes this row (no message at all);
# the import refuses it. The texts say the import follows libpetab-python here ("which
# libpetab-python's CheckModelEntityEligibility refuses in the parameters table whatever names
# it"; the error's own "libpetab-python refuses these rows too").
@pytest.mark.parametrize('how', ['targetValue', 'noiseParameters'])
def test_finding_4_a_rate_rule_and_event_target_another_table_names(tmp_path, how):
    yaml = _sbml_problem(tmp_path, 'pboth', how)
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


def test_an_event_assigned_species_a_target_value_names_is_allowed_by_both(tmp_path):
    # Added with the fix of finding 4: libpetab-python's CheckModelEntityEligibility examines
    # only parameters, so a species an event sets, named by a condition's targetValue, is
    # allowed there; so it is here.
    model = SBML.replace(f'<eventAssignment variable="pevt"><math {_M}><cn>2</cn></math>'
                         '</eventAssignment>',
                         f'<eventAssignment variable="pevt"><math {_M}><cn>2</cn></math>'
                         f'</eventAssignment><eventAssignment variable="A"><math {_M}><cn>2</cn>'
                         '</math></eventAssignment>')
    assert model != SBML
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'A' + r2.EST, model=model, lang='sbml',
                       conditions='c1\tv3\tA\n')
    assert r2.libpetab_refused(yaml) == set()
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 4. Identity mapping rows, and the orphan <p>__REF message
# ---------------------------------------------------------------------------

def _refusal_line(yaml, out, pid):
    with pytest.raises(PybnfError) as e:
        import_job(yaml, out)
    return next(ln for ln in str(e.value).splitlines() if ln.startswith(f"  - '{pid}'"))


def test_an_identity_row_does_not_make_an_observable_a_parameter(tmp_path):
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'A' + r2.EST, mapping='A\tA\tthe obs\n')
    assert r2.libpetab_refused(yaml) == {'A'}
    assert "'A' is an observable, not a parameter" in _refusal_line(yaml, tmp_path / 'out', 'A')


def test_an_identity_row_does_not_make_a_condition_target_a_parameter(tmp_path):
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'v3' + r2.EST, mapping='k\tk\tdecay\n',
                       conditions='c1\tk\t2\n')
    assert r2.libpetab_refused(yaml) == {'k'}
    assert "the condition 'c1' sets it" in _refusal_line(yaml, tmp_path / 'out', 'k')


def test_an_identity_row_does_not_make_an_event_target_a_parameter(tmp_path):
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'pevt' + r2.EST, model=r2.SBML, lang='sbml',
                       mapping='pevt\tpevt\tx\n')
    assert any('event assignment' in m for m in r2.lint_messages(yaml))
    assert 'event assignment' in _refusal_line(yaml, tmp_path / 'out', 'pevt')


def test_an_identity_row_of_an_sbml_species_leaves_the_problem_importable(tmp_path):
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST, model=r2.SBML, lang='sbml',
                       mapping='A\tA\tthe species\n')
    assert r2.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')


def test_identity_rows_in_a_problem_of_two_models(tmp_path):
    # An identity row for a parameter and for an observable that only the second model has.
    root = tmp_path / 'p'
    root.mkdir()
    (root / 'a.bngl').write_text(r2.BNGL)
    (root / 'b.bngl').write_text(r2.BNGL.replace('v3', 'w3').replace('Molecules A', 'Molecules Bobs'))
    (root / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
        + 'k' + r2.EST + 'w3' + r2.EST + 'v3' + r2.EST)
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
        'obsA\tA\t1\tnormal\nobsB\tBobs\t1\tnormal\n')
    (root / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement\tmodelId\n'
        + ''.join(f'obsA\t\t{t}\t{t}\ta\nobsB\t\t{t}\t{t}\tb\n' for t in range(1, 4)))
    (root / 'mapping.tsv').write_text(
        'petabEntityId\tmodelEntityId\tname\nw3\tw3\tsynthesis in b\nBobs\tBobs\tobs of b\n')
    (root / 'problem.yaml').write_text(
        'format_version: 2.0.0\nparameter_files: [parameters.tsv]\n'
        'observable_files: [observables.tsv]\nmeasurement_files: [measurements.tsv]\n'
        'mapping_files: [mapping.tsv]\nmodel_files:\n'
        '  a:\n    location: a.bngl\n    language: bngl\n'
        '  b:\n    location: b.bngl\n    language: bngl\n')
    import_job(root / 'problem.yaml', tmp_path / 'out')
    # ... and the row is still refused when the id is the observable.
    (root / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
        + 'k' + r2.EST + 'Bobs' + r2.EST)
    assert "'Bobs' is an observable" in _refusal_line(root / 'problem.yaml', tmp_path / 'o2', 'Bobs')


def test_the_orphan_message_is_only_for_the_surrogate_of_a_parameter(tmp_path):
    # A__REF: the stem is an observable, so the row is not called an export surrogate.
    yaml = r2._problem(tmp_path / 'p', 'k' + r2.EST + 'A__REF' + r2.EST)
    line = _refusal_line(yaml, tmp_path / 'out', 'A__REF')
    assert "PyBNF's PEtab export" not in line and 'it is not a parameter of the model' in line


def test_a_typo_of_a_surrogate_another_table_names_suggests_it(tmp_path):
    yaml = r2._problem(tmp_path / 'p', 'v3' + r2.EST + 'K__REF' + r2.EST,
                       conditions='c1\tk\tk__REF * 2\n')
    assert "Did you mean 'k__REF' (a name another table uses)?" in _refusal_line(
        yaml, tmp_path / 'out', 'K__REF')


def test_the_orphan_messages_advice_gives_a_problem_that_imports(tmp_path):
    # 'Remove the row.' for an orphan k__REF beside a condition that sets k.
    bad = r2._problem(tmp_path / 'bad', 'v3' + r2.EST + 'k__REF' + r2.EST, conditions='c1\tk\t2\n')
    assert 'Remove the row.' in _refusal_line(bad, tmp_path / 'o1', 'k__REF')
    good = r2._problem(tmp_path / 'good', 'v3' + r2.EST, conditions='c1\tk\t2\n')
    assert r2.lint_messages(good) == []
    import_job(good, tmp_path / 'o2')


# ---------------------------------------------------------------------------
# 5. A measurement-model formula that names a fitted parameter of the surrogate set
# ---------------------------------------------------------------------------

Y_TC = '# time\ty\n0\t0\n1\t40\n2\t60\n'
Y_DOSE = '# kr\ty\n0.1\t70\n0.2\t62\n0.4\t51\n'
FORMULA = 'observable: y, formula: Obs_B + 100*kr\n'


def _objective(conf_path, point):
    """PyBNF's own objective for the job at ``point`` (its simulation and its scoring)."""
    from pybnf.parse import load_config
    from pybnf.pset import PSet
    cwd = os.getcwd()
    os.chdir(conf_path.parent)
    try:
        conf = load_config(conf_path.name)
        pset = PSet([v.set_value(point[v.name]) for v in conf.variables])
        folder = conf_path.parent / 'sim'
        folder.mkdir(exist_ok=True)
        res = {name: m.copy_with_param_set(pset).execute(str(folder), 'sim', 60)
               for name, m in conf.models.items()}
        return conf.obj.evaluate_multiple(res, conf.exp_data, pset, show_warnings=False)
    finally:
        os.chdir(cwd)


def _sse_by_hand(yaml, est, kr_in_formula):
    """Sum of squares of the exported problem for `y = Obs_B + 100*kr`, on the closed form.
    ``kr_in_formula(model_kr, estimate)`` picks what `kr` in the observableFormula means."""
    prob = pv2.Problem.from_yaml(str(yaml))
    conds = {c.id: c for c in prob.conditions}
    exps = {e.id: e for e in prob.experiments}
    total = 0.0
    for m in prob.measurements:
        v = dict(r2.MODEL, kf=est['kf'])
        (per,) = exps[m.experiment_id].sorted_periods
        for cid in per.condition_ids:
            for ch in conds[cid].changes:
                e = ch.target_value
                v[ch.target_id] = float(e.subs({s: est[s.name] for s in e.free_symbols}))
        b = r2.step(0.0, v, m.time - per.time)
        total += (b + 100 * kr_in_formula(v['kr'], est['kr__REF']) - m.measurement) ** 2
    return total


# A scan over the fitted kr beside a time course, scored through `y = Obs_B + 100*kr`. In the
# scan the fitter reads `kr` from the scan output's own kr column (the dose), and in the time
# course from the fit vector (pybnf/measurement/base.py, materialize). The export writes the
# formula verbatim, so PEtab reads the model's kr: the dose in a dose condition, kr__REF where
# cond_wildtype pins it. The two agree (sos is half the sum of squares).
def test_a_formula_naming_the_swept_fit_parameter_means_what_the_fitter_scores(tmp_path):
    pytest.importorskip('bngsim')
    conf = r2._job(tmp_path / 'job', ['wt, data: wt.exp', 'dose, data: dose.exp'],
                   {'wt.exp': Y_TC, 'dose.exp': Y_DOSE}, extra=FORMULA, objective='sos')
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    est = {'kf': 0.9, 'kr__REF': 0.35}
    as_petab = _sse_by_hand(yaml, est, lambda model_kr, estimate: model_kr)
    estimate_everywhere = _sse_by_hand(yaml, est, lambda model_kr, estimate: estimate)
    assert _objective(conf, POINT) == pytest.approx(as_petab / 2, rel=1e-4)
    assert estimate_everywhere != pytest.approx(as_petab, rel=1e-2)


# Finding 5 (low, texts). Where every experiment sets kr to a number, the export's refusal says
# the estimate changes nothing ("no simulation of the job runs at the fitted value"; docs: "so
# the data cannot inform it"; PR text: the fitter's "objective does not depend on the
# parameter"; the function's docstring: "the objective is flat in p"). With a measurement-model
# formula that names kr the fitter reads kr from the fit vector, and the objective moves with
# it. The refusal itself can stand (main exported an orphan kr__REF here); its reason and the
# advice "Fix 'kr' (do not fit it)" do not hold for this job.
def test_finding_5_the_refused_jobs_objective_depends_on_the_parameter(tmp_path):
    pytest.importorskip('bngsim')
    conf = r2._job(tmp_path / 'job', ['ko, condition: ko, data: ko.exp'], {'ko.exp': Y_TC},
                   conditions=['ko, perturbations: kr = 0'], extra=FORMULA, objective='sos')
    with pytest.raises(PybnfError, match='no simulation of the job runs at the fitted value') as e:
        export_job(conf, tmp_path / 'petab')
    assert 'give that formula a fit parameter of its own' in str(e.value)
    low, high = _objective(conf, POINT), _objective(conf, dict(POINT, kr=1.4))
    assert high > 2 * low
