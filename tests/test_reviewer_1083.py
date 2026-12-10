"""Reviewer's tests for the fix of lanl/PyBNF#1083 (petab 0.11.0 column requirements).

Written by the reviewer, not the author. Every expected value comes from one of:

* **the PEtab 2.0 specification**
  (https://petab.readthedocs.io/en/latest/v2/documentation_data_format.html). Its parameter
  table lists ``parameterId, [parameterName], lowerBound, upperBound, nominalValue, estimate,
  [priorDistribution], [priorParameters]`` and says "Fields enclosed in "[]" are optional";
  ``nominalValue`` is "Optional, unless ``estimate==false``" (a cell rule, not a column rule).
  The condition table's ``conditionId``, ``targetId`` and ``targetValue`` are each tagged
  REQUIRED, and the measurement table's ``experimentId`` is "[PETAB_ID or empty, REQUIRED ...]".
* **libpetab-python**, the installed one: ``petab.v2.C.*_DF_REQUIRED_COLS``, the typed
  ``Problem.from_yaml`` reader, ``lint_problem`` and ``default_validation_tasks``.
* **a hand calculation**: the numbers typed into the conf or the table a test writes.

None comes from PyBNF's own output.
"""
import csv
import importlib.util
import shutil
from pathlib import Path

import pytest

from .context import petab as pybnf_petab  # noqa: F401  (puts the repo root on sys.path)
from pybnf.petab.export import export_job
from pybnf.petab.parameters import (
    PetabParameterRow,
    free_parameter_from_row,
    read_parameter_table,
    write_parameter_table,
)

_REPO = Path(__file__).resolve().parents[1]
_HAS_PETAB = importlib.util.find_spec('petab') is not None
needs_petab = pytest.mark.skipif(not _HAS_PETAB, reason='needs the optional pybnf[petab] extra')

# The columns the PEtab 2.0 specification does not put in "[]", typed here by hand from the
# specification page (the parameter, condition and measurement tables) and, for the
# experiment and observable tables, from libpetab-python 0.11.0's petab/v2/C.py
# (EXPERIMENT_DF_REQUIRED_COLS, OBSERVABLE_DF_REQUIRED_COLS).
SPEC_REQUIRED = {
    'parameter_files': {'parameterId', 'lowerBound', 'upperBound', 'nominalValue', 'estimate'},
    'condition_files': {'conditionId', 'targetId', 'targetValue'},
    'experiment_files': {'experimentId', 'time', 'conditionId'},
    'measurement_files': {'observableId', 'experimentId', 'time', 'measurement'},
    'observable_files': {'observableId', 'observableFormula', 'noiseFormula'},
}

# Rows that reach every branch of the writer's header: no start at all, a start on one row
# only, a prior without a start, and a prior with a start on one row only.
_NO_START = [PetabParameterRow('a', True, 0., 10.), PetabParameterRow('b', True, 1., 2.)]
_SOME_START = [PetabParameterRow('a', True, 0., 10.),
               PetabParameterRow('b', True, 1., 2., nominal_value=1.5)]
_PRIOR_NO_START = [PetabParameterRow('a', True, 0., 10.),
                   PetabParameterRow('b', True, 1., 100., prior_distribution='normal',
                                     prior_parameters=(30., 5.))]
_PRIOR_SOME_START = [PetabParameterRow('a', True, 0., 10., nominal_value=0.25),
                     PetabParameterRow('b', True, 1., 100., prior_distribution='normal',
                                       prior_parameters=(30., 5.))]
_ROW_SETS = {'no_start': _NO_START, 'some_start': _SOME_START,
             'prior_no_start': _PRIOR_NO_START, 'prior_some_start': _PRIOR_SOME_START}


def _raw_lines(path):
    """The table's lines split on tabs, read without a TSV library (so a short record or a
    quoted cell shows as it is in the file)."""
    return [line.split('\t') for line in path.read_bytes().decode().splitlines()]


@pytest.mark.parametrize('name', sorted(_ROW_SETS))
def test_written_table_has_every_required_column_and_is_rectangular(tmp_path, name):
    # Expected, from the specification: the five unbracketed parameter-table columns are
    # present whatever the rows hold, and (a TSV being a table) every record has as many
    # cells as the header, so the empty nominalValue cell is still a cell when it is the
    # last one on the line.
    path = tmp_path / 'parameters.tsv'
    write_parameter_table(_ROW_SETS[name], path)
    header, *records = _raw_lines(path)
    assert SPEC_REQUIRED['parameter_files'] <= set(header)
    assert len(header) == len(set(header))
    assert [len(r) for r in records] == [len(header)] * len(_ROW_SETS[name])
    if _HAS_PETAB:
        # libpetab's own list of mandatory columns, whichever version is installed.
        from petab.v2 import C
        assert set(C.PARAMETER_DF_REQUIRED_COLS) <= set(header)


@needs_petab
@pytest.mark.parametrize('name', sorted(_ROW_SETS))
def test_libpetab_reads_the_written_table_as_the_rows_given(tmp_path, name):
    # Oracle: libpetab-python's typed reader. Expected values are the numbers typed into
    # _ROW_SETS above; an empty nominalValue cell is "no nominal value" (None), which the
    # specification allows when estimate is true.
    from petab.v2 import Problem
    write_parameter_table(_ROW_SETS[name], tmp_path / 'parameters.tsv')
    _write_minimal_problem_around(tmp_path)
    problem = Problem.from_yaml(str(tmp_path / 'problem.yaml'))
    got = {p.id: p for p in problem.parameter_tables[0].parameters}
    assert set(got) == {'a', 'b'}
    for row in _ROW_SETS[name]:
        p = got[row.parameter_id]
        assert p.estimate is True
        assert (p.lb, p.ub) == (row.lower_bound, row.upper_bound)
        assert p.nominal_value == row.nominal_value          # None stays None
        if row.prior_distribution is None:
            assert p.prior_distribution is None
        else:
            assert str(getattr(p.prior_distribution, 'value', p.prior_distribution)) == 'normal'
            assert list(p.prior_parameters) == [30.0, 5.0]


def _write_minimal_problem_around(root):
    """The smallest PEtab v2 problem around an existing ``parameters.tsv`` with parameters
    ``a`` and ``b``: the tables hold only the columns the specification requires."""
    (root / 'm.bngl').write_text(
        'begin model\nbegin parameters\n  a 1\n  b 1\nend parameters\n'
        'begin molecule types\n  X()\nend molecule types\n'
        'begin seed species\n  X() 1\nend seed species\n'
        'begin observables\n  Molecules Xtot X()\nend observables\n'
        'begin reaction rules\n  X() -> 0 a*b\nend reaction rules\nend model\n')
    (root / 'observables.tsv').write_text(
        'observableId\tobservableFormula\tnoiseFormula\nobs_X\tXtot\t1\n')
    (root / 'measurements.tsv').write_text(
        'observableId\texperimentId\ttime\tmeasurement\nobs_X\t\t0\t1\nobs_X\t\t1\t0.5\n')
    (root / 'problem.yaml').write_text(
        'format_version: 2.0.0\nparameter_files:\n  - parameters.tsv\nobservable_files:\n'
        '  - observables.tsv\nmeasurement_files:\n  - measurements.tsv\nmodel_files:\n'
        '  m:\n    location: m.bngl\n    language: bngl\n')


def test_a_blank_nominal_column_reads_like_no_column(tmp_path):
    # Expected, from the specification: an empty nominalValue cell on an estimated row states
    # nothing, so a table with the column blank and the same table without the column are the
    # same parameters. Both files are typed here by hand, not written by PyBNF.
    with_column = tmp_path / 'with.tsv'
    without_column = tmp_path / 'without.tsv'
    with_column.write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tnominalValue\tpriorDistribution\t'
        'priorParameters\nk1\ttrue\t0.01\t5\t\t\t\nk2\ttrue\t1\t100\t\tnormal\t30;5\n')
    without_column.write_text(
        'parameterId\testimate\tlowerBound\tupperBound\tpriorDistribution\tpriorParameters\n'
        'k1\ttrue\t0.01\t5\t\t\nk2\ttrue\t1\t100\tnormal\t30;5\n')
    a, b = read_parameter_table(with_column), read_parameter_table(without_column)
    assert a == b
    assert [r.nominal_value for r in a] == [None, None]
    assert [(r.lower_bound, r.upper_bound) for r in a] == [(0.01, 5.0), (1.0, 100.0)]
    # No start point on either FreeParameter: an invented one would move the fit's start.
    assert [free_parameter_from_row(r).value for r in a] == [None, None]


def _demo_job(tmp_path, old, new, extra):
    job = tmp_path / 'job'
    shutil.copytree(_REPO / 'examples' / 'demo', job)
    conf = job / 'demo_bng_v2.conf'
    text = conf.read_text()
    assert old in text
    conf.write_text(text.replace(old, new) + extra)
    return conf


@needs_petab
@pytest.mark.parametrize('extra, expected_nominal', [
    ('', {'v1': None, 'v2': None, 'v3': None}),
    ('\nstart_point = v1 0.7\n', {'v1': 0.7, 'v2': None, 'v3': None}),
], ids=['no_start', 'start_on_one_row'])
def test_exported_job_with_a_prior_loads_and_lints_clean(tmp_path, extra, expected_nominal):
    # The export path the author's tests do not combine: a prior column AND a blank or
    # partly blank nominalValue column, checked by libpetab rather than by PyBNF's reader.
    # Expected values are the conf's own numbers: v1 and v3 are uniform on [0, 10]; v2 is
    # log-uniform on [0.01, 100] (typed below); the start point is 0.7 on v1 only.
    from petab.v2 import Problem
    from petab.v2.lint import lint_problem
    conf = _demo_job(tmp_path, 'uniform_var = v2 0 10', 'loguniform_var = v2 0.01 100', extra)
    out = export_job(conf, tmp_path / 'out')
    problem = Problem.from_yaml(str(out / 'problem.yaml'))
    report = lint_problem(problem)
    assert not report.has_errors(), [str(i) for i in report]
    got = {p.id: p for p in problem.parameter_tables[0].parameters}
    assert {k: p.nominal_value for k, p in got.items()} == expected_nominal
    assert {k: (p.lb, p.ub) for k, p in got.items()} == {
        'v1': (0.0, 10.0), 'v2': (0.01, 100.0), 'v3': (0.0, 10.0)}
    assert all(p.estimate for p in got.values())
    assert str(getattr(got['v2'].prior_distribution, 'value', got['v2'].prior_distribution)) == 'log-uniform'
    assert list(got['v2'].prior_parameters) == [0.01, 100.0]


def _v2_problem_yamls():
    """Every PEtab v2 problem YAML shipped under examples/ and tests/petab_fixtures/."""
    found = []
    for base in (_REPO / 'examples', _REPO / 'tests' / 'petab_fixtures'):
        for path in sorted(list(base.rglob('*.yaml')) + list(base.rglob('*.yml'))):
            if 'format_version: 2' in path.read_text(errors='replace'):
                found.append(path)
    return found


def _listed_files(yaml_path, key):
    """The table files ``key`` lists in a problem YAML, read with a small line parser (block
    or flow list), so the test needs neither PyYAML nor petab."""
    files, inside = [], False
    for line in yaml_path.read_text().splitlines():
        if line.startswith(key + ':'):
            rest = line.split(':', 1)[1].strip()
            if rest.startswith('['):
                return [f.strip() for f in rest.strip('[]').split(',') if f.strip()]
            inside = True
        elif inside and line.strip().startswith('- '):
            files.append(line.strip()[2:].strip())
        elif inside and line.strip():
            inside = False
    return files


@pytest.mark.parametrize('yaml_path', _v2_problem_yamls(),
                         ids=lambda p: str(p.relative_to(_REPO)))
def test_shipped_v2_tables_have_the_required_columns(yaml_path):
    # Expected, from the specification (SPEC_REQUIRED above): every table file a shipped
    # PEtab v2 problem lists has the columns the specification requires of that table,
    # including a table with a header and no rows. This is the property whose absence was
    # issue #1083, stated for every shipped problem at once and without libpetab, so it also
    # holds on the CI leg that has no petab.
    checked = 0
    for key, required in SPEC_REQUIRED.items():
        for name in _listed_files(yaml_path, key):
            table = yaml_path.parent / name
            if not table.is_file():
                continue
            with open(table, newline='') as fh:
                header = next(csv.reader(fh, delimiter='\t'), [])
            if not header:                       # an entirely empty file is "no table"
                continue
            missing = required - set(header)
            assert not missing, f'{table.relative_to(_REPO)} lacks {sorted(missing)}'
            checked += 1
    assert checked or not _listed_files(yaml_path, 'parameter_files')


def test_the_scan_finds_the_shipped_problems():
    # A guard on the test above: an empty parametrization would pass silently. The count is
    # by hand from `git ls-files`: 24 problem YAMLs under examples/tutorial (Lessons 12, 13
    # x20, 15, 20, 33, 34) and 7 under tests/petab_fixtures.
    assert len(_v2_problem_yamls()) >= 31


@needs_petab
def test_exactly_one_shadowing_task_is_a_default_under_this_libpetab():
    # The lint-clinic case `observable_shadows_entity` now accepts either of two task names.
    # That is no looser than naming one only if exactly one of the two is among the installed
    # libpetab's default tasks. Oracle: libpetab's own default_validation_tasks.
    from petab.v2.lint import default_validation_tasks
    names = [type(t).__name__ for t in default_validation_tasks]
    either = ('CheckObservablesDoNotShadowModelEntities', 'CheckGloballyUniqueIds')
    assert sum(names.count(n) for n in either) == 1, names


@needs_petab
def test_the_shadowing_fixture_is_flagged_for_the_observable_and_nothing_else():
    # With either task accepted by name, the clinic test no longer says WHAT clashed: under
    # libpetab >= 0.11.0 CheckGloballyUniqueIds reports any two ids that collide. Expected,
    # from the fixture's recipe (the observable id is renamed to the model observable
    # `Obs_A`): the only error names `Obs_A`, and no other task reports an error.
    from petab.v2 import Problem
    from petab.v2.lint import ValidationIssueSeverity, lint_problem
    yaml = (_REPO / 'examples' / 'tutorial' / '13_petab_lint_clinic'
            / 'observable_shadows_entity' / 'problem.yaml')
    report = lint_problem(Problem.from_yaml(str(yaml)))
    errors = [i for i in report if i.level >= ValidationIssueSeverity.ERROR]
    assert len(errors) == 1
    assert 'Obs_A' in errors[0].message
    assert getattr(errors[0], 'task', None) in (
        'CheckObservablesDoNotShadowModelEntities', 'CheckGloballyUniqueIds')
