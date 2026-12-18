"""Tests from the fifth independent review of the #956 fix.

The export writes a parameter reference ``A0 = kr`` to a fitted parameter of the surrogate set
as ``A0 = kr__REF``, valid PEtab. The import refuses that value, as main does: read back as
``A0 = kr``, it would make ``kr`` free in every simulation of the job, also in one that PEtab
runs at the model's ``kr`` (another experiment, or measurements with no experiment), and the
condition that holds the reference cannot tell the two problems apart.

1. Lint-clean problems in which another simulation does not set ``kr``: refused (finding 1).
2. The export's own shape, and conditions that share a name or a period: refused.
3. A reference in a two-period experiment: refused at import, not imported to a conf that
   does not load.
4. The export's shapes with a reference: valid PEtab, every condition naming ``<p>__REF``
   also sets ``p``, and the import refuses them.
"""
import os
import sys

import pytest

pytest.importorskip('petab.v2')

import pybnf  # noqa: E402
from pybnf.petab import export_job, import_job  # noqa: E402
from pybnf.printing import PybnfError  # noqa: E402

# The second review's helpers are reused from the worktree's tests/ directory.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(pybnf.__file__)), 'tests'))
import test_reviewer_956_r2 as r2  # noqa: E402

EST = r2.EST


def problem(root, params, conditions, experiments, measured=('e1',), times=(1, 2, 3, 4),
            mapping=None):
    """conditions / experiments: the table bodies. One observable obsB = Obs_B, measured at
    ``times`` in each experiment of ``measured`` ('' = no experiment)."""
    root.mkdir(parents=True)
    (root / 'm.bngl').write_text(r2.REVERSIBLE)
    (root / 'parameters.tsv').write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n' + params)
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\tnoiseDistribution\n'
        'obsB\tObs_B\t1\tnormal\n')
    (root / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement\n'
        + ''.join(f'obsB\t{e}\t{t}\t{10 * t}\n' for e in measured for t in times))
    (root / 'conditions.tsv').write_text('conditionId\ttargetId\ttargetValue\n' + conditions)
    (root / 'experiments.tsv').write_text('experimentId\ttime\tconditionId\n' + experiments)
    yaml = ('format_version: 2.0.0\nparameter_files: [parameters.tsv]\n'
            'observable_files: [observables.tsv]\nmeasurement_files: [measurements.tsv]\n'
            'condition_files: [conditions.tsv]\nexperiment_files: [experiments.tsv]\n')
    if mapping is not None:
        (root / 'mapping.tsv').write_text('petabEntityId\tmodelEntityId\n' + mapping)
        yaml += 'mapping_files: [mapping.tsv]\n'
    yaml += 'model_files:\n  m:\n    location: m.bngl\n    language: bngl\n'
    (root / 'problem.yaml').write_text(yaml)
    return root / 'problem.yaml'


PARAMS = 'kf' + EST + 'kr__REF' + EST
E1 = 'e1\t0\tc1\n'
TIMES = (1, 2, 3, 4)


def _imported_or_none(yaml, out):
    try:
        import_job(yaml, out)
    except (NotImplementedError, PybnfError):
        return None
    return out / 'imported.conf'


# ---------------------------------------------------------------------------
# 1. Another simulation of the problem does not set p
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('conditions, experiments, measured, other, suffix', [
    # e1 applies c1 (kr = 0.5, A0 = kr__REF); e2 applies c2, which does not set kr
    ('c1\tkr\t0.5\nc1\tA0\tkr__REF\nc2\tA0\t50\n', E1 + 'e2\t0\tc2\n', ('e1', 'e2'), 'e2', 'e2c2'),
    # the same with c1 pinning kr to its estimate (kr = kr__REF)
    ('c1\tkr\tkr__REF\nc1\tA0\tkr__REF\nc2\tA0\t50\n', E1 + 'e2\t0\tc2\n', ('e1', 'e2'), 'e2',
     'e2c2'),
    # the other measurements have no experiment: PEtab runs the model as is
    ('c1\tkr\t0.5\nc1\tA0\tkr__REF\n', E1, ('e1', ''), '', 'experiment1'),
], ids=['other experiment, own value', 'other experiment, pin', 'measurements with no experiment'])
def test_finding_1_a_reference_where_another_simulation_does_not_set_the_parameter(
        tmp_path, conditions, experiments, measured, other, suffix):
    yaml = problem(tmp_path / 'p', PARAMS, conditions, experiments, measured)
    assert r2.lint_messages(yaml) == []          # libpetab-python: a valid problem, no message
    assert r2.libpetab_refused(yaml) == set()
    # In PEtab the other simulation runs at the model file's kr = 0.2; read as `A0 = kr`, the
    # imported job would run it at the estimate. Refused, as on main.
    assert _imported_or_none(yaml, tmp_path / 'out') is None


def test_the_exports_shape_where_every_simulation_sets_the_parameter_is_refused_too(tmp_path):
    # The export's shape: every condition sets kr. It means the same as `A0 = kr` here, but the
    # import does not read the whole problem to tell it from the problems above.
    yaml = problem(tmp_path / 'p', PARAMS,
                   'c1\tkr\t0.5\nc1\tA0\tkr__REF\nc2\tA0\t50\nc2\tkr\tkr__REF\n',
                   E1 + 'e2\t0\tc2\n', ('e1', 'e2'))
    assert r2.lint_messages(yaml) == []
    with pytest.raises(NotImplementedError, match="targetValue 'kr__REF' for 'A0'"):
        import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 2. Conditions that share a name or a period
# ---------------------------------------------------------------------------

def test_a_reference_is_refused_where_only_another_condition_sets_the_parameter(tmp_path):
    # c1 gives A0 the estimate and leaves kr at the model's value; c2, of another experiment,
    # sets kr.
    yaml = problem(tmp_path / 'p', PARAMS, 'c1\tA0\tkr__REF\nc2\tkr\t0.5\n',
                   E1 + 'e2\t0\tc2\n', ('e1', 'e2'))
    assert r2.lint_messages(yaml) == []
    with pytest.raises(NotImplementedError, match="targetValue 'kr__REF' for 'A0'"):
        import_job(yaml, tmp_path / 'out')


def test_a_reference_is_refused_where_only_a_condition_of_the_same_pybnf_name_sets_it(tmp_path):
    # `cond_a` and `a` both import under the PyBNF name `a`; only cond_a is applied, and only
    # the unapplied `a` sets kr.
    yaml = problem(tmp_path / 'p', PARAMS, 'cond_a\tA0\tkr__REF\na\tkr\t0.5\n',
                   'e1\t0\tcond_a\n', ('e1',))
    assert r2.libpetab_refused(yaml) == set()
    with pytest.raises(NotImplementedError, match="targetValue 'kr__REF' for 'A0'"):
        import_job(yaml, tmp_path / 'out')


def test_a_reference_is_refused_where_another_condition_of_the_period_sets_it(tmp_path):
    # Two conditions of one period: PEtab applies both, so kr is set where A0 reads kr__REF,
    # but PyBNF has one condition per period. Refused (as on main), not misread.
    yaml = problem(tmp_path / 'p', PARAMS, 'c1\tA0\tkr__REF\nc1b\tkr\t0.5\n',
                   E1 + 'e1\t0\tc1b\n', ('e1',))
    assert r2.lint_messages(yaml) == []
    with pytest.raises((NotImplementedError, PybnfError)):
        import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 3. A reference in a two-period experiment
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('conditions', [
    'c0\tA0\t50\nc1\tkr\t0.5\nc1\tA0\tkr__REF\n',
    'c0\tkr\t1.5\nc1\tkr\tkr__REF\nc1\tA0\tkr__REF\n',
], ids=['-inf period does not set kr', '-inf period sets kr to a number'])
def test_finding_2_a_reference_in_a_two_period_experiment_is_refused_at_import(
        tmp_path, conditions):
    yaml = problem(tmp_path / 'p', PARAMS, conditions, 'e1\t-inf\tc0\ne1\t0\tc1\n', ('e1',))
    assert r2.lint_messages(yaml) == []
    assert _imported_or_none(yaml, tmp_path / 'out') is None


# ---------------------------------------------------------------------------
# 4. The export's shapes with a reference: valid PEtab, refused at import
# ---------------------------------------------------------------------------

_FILES = {'wt.exp': r2.TC, 'ko.exp': r2.TC, 'r.exp': r2.TC, 'dose.exp': r2.D('kr')}
_KO = 'ko, condition: ko, data: ko.exp'


def _rows(yaml):
    return sorted(tuple(line.split('\t')) for line in
                  (yaml.parent / 'conditions.tsv').read_text().splitlines()[1:])


@pytest.mark.parametrize('experiments, conditions, expected', [
    # two fitted parameters exchanged: each reference names the other's estimate
    ([_KO, 'wt, data: wt.exp'], ['ko, perturbations: kf = kr, kr = kf'],
     {('cond_ko', 'kf', 'kr__REF'), ('cond_ko', 'kr', 'kf__REF')}),
    # the reference beside the parameter's own absolute value; another condition without it
    ([_KO, 'r, condition: r, data: r.exp', 'wt, data: wt.exp'],
     ['ko, perturbations: kr = 0.5, A0 = kr', 'r, perturbations: A0 = 50'],
     {('cond_ko', 'kr', '0.5'), ('cond_ko', 'A0', 'kr__REF'), ('cond_r', 'kr', 'kr__REF')}),
    # job conditions `a` and `cond_a` (conditionIds cond_a and cond_cond_a)
    (['ko, condition: a, data: ko.exp', 'r, condition: cond_a, data: r.exp'],
     ['a, perturbations: A0 = kr', 'cond_a, perturbations: kr * 2'],
     {('cond_a', 'kr', 'kr__REF'), ('cond_a', 'A0', 'kr__REF'),
      ('cond_cond_a', 'kr', 'kr__REF * 2')}),
], ids=['exchange', 'absolute and reference', 'names a and cond_a'])
def test_an_exported_reference_is_valid_petab(tmp_path, experiments, conditions, expected):
    conf = r2._job(tmp_path / 'job', experiments, _FILES, conditions=conditions, objective='sos')
    yaml = export_job(conf, tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    assert expected <= set(_rows(yaml))
    # every condition that names <p>__REF as a value also sets p
    by_cond = {}
    for cid, target, _value in _rows(yaml):
        by_cond.setdefault(cid, set()).add(target)
    for cid, target, value in _rows(yaml):
        if value.endswith('__REF') and value != target + '__REF':
            assert value[:-len('__REF')] in by_cond[cid]
    with pytest.raises(NotImplementedError, match="targetValue '.*__REF'"):
        import_job(yaml, tmp_path / 'out')


def test_an_exported_reference_in_a_job_of_two_models_is_valid_petab(tmp_path):
    for f in ('a.bngl', 'b.bngl'):
        (tmp_path / f).write_text(r2.REVERSIBLE)
    for f in ('ko.exp', 'wt.exp'):
        (tmp_path / f).write_text('# time\tObs_B\n0\t0\n1\t40\n2\t60\n')
    (tmp_path / 'dose.exp').write_text(r2.D('kr'))
    (tmp_path / 'job.conf').write_text(
        'edition = 2\njob_type = de\nobjective = sos\nmodel: a.bngl\nmodel: b.bngl\n'
        'condition: ko, model: a.bngl, perturbations: A0 = kr\n'
        'experiment: ko, model: a.bngl, condition: ko, data: ko.exp\n'
        'experiment: dose, model: b.bngl, data: dose.exp\n'
        'experiment: wt, model: a.bngl, data: wt.exp\n'
        'uniform_var = kf 0.05 3\nuniform_var = kr 0.02 2\n')
    yaml = export_job(tmp_path / 'job.conf', tmp_path / 'petab') / 'problem.yaml'
    assert r2.lint_messages(yaml) == []
    assert {('cond_ko', 'kr', 'kr__REF'), ('cond_ko', 'A0', 'kr__REF')} <= set(_rows(yaml))
    with pytest.raises(NotImplementedError, match="targetValue 'kr__REF' for 'A0'"):
        import_job(yaml, tmp_path / 'out')
