"""Unit tests for the PEtab v2 *exporter* (#407/#423; ADR-0025/0027/0028).

The exporter reads a working PyBNF/BNGL job *on the new-era surface* (model: /
experiment: / data: / condition: / observable:) and serializes it to a PEtab v2 problem.
Its contracts, by strength of oracle:

1. **The external oracle, at model level.** petab's own validation, run on the whole
   problem loaded via ``Problem.from_yaml`` through petab's native ``BnglModel``
   loader (ADR-0026; upstream since petab 0.9.0, #591). The exported ``demo`` problem
   must pass **every**
   ``default_validation_task`` -- including the model-cross checks (``CheckModel`` et
   al.) ADR-0025 had to exclude -- with no errors.
2. **The measurement pivot is exact.** Every long measurement cell equals the source
   wide ``.exp`` ``Data`` cell -- the wide<->long round trip.
3. **Reverse-asset round trip.** A uniform ``PetabParameterRow`` -> ``FreeParameter``
   (importer) -> ``PetabParameterRow`` (exporter) is the identity: the two-adapter
   proof in the export direction.
4. **Model correspondence** (what the table oracle can't check for BNGL): every
   ``observableFormula`` is a model observable/function name; every ``parameterId`` is
   a model parameter; the PEtab-clean model carries bare ids (new-era binds by id,
   ADR-0034) and drops ``begin actions``.
5. **The documented boundaries** raise (parameter-scan #426 deferral, legacy linkage
   refused, non-uniform prior, no-``_SD`` noise, SBML model, PEtab-inexpressible objective).
"""

import math
import re
from pathlib import Path

import numpy as np
import pytest

from pybnf.data import Data
from pybnf.petab.conditions import (
    build_dose_response_conditions,
    build_experiment_conditions,
    mutation_target_value,
    surrogate_name,
)
from pybnf.petab.export import (
    clean_model_for_petab,
    export_job,
)
from pybnf.petab.measurements import (
    dose_response_measurement_rows,
    measurement_rows_from_data,
)
from pybnf.petab.observables import petab_observable_row
from pybnf.petab.parameters import (
    PetabParameterRow,
    free_parameter_from_row,
    petab_parameter_row,
    read_parameter_table,
    write_parameter_table,
)
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter

from ._bionetgen import BIONETGEN_2_9_4, bionetgen_version

DEMO_DIR = Path(__file__).resolve().parents[1] / 'examples' / 'demo'
# The new-era (edition 2) demo conf: the PEtab v2 exporter requires a modern config and
# reads the new-era data surface (model: / experiment: / data:), not the legacy linkage
# (ADR-0028 Chunk 5). demo_bng.conf stays legacy for the fitter / install check;
# demo_bng_v2.conf is its fully new-era twin (model: parabola_v2.bngl -- parabola.bngl
# without a begin actions block, since the action is synthesized from the experiment).
DEMO_CONF = DEMO_DIR / 'demo_bng_v2.conf'
DEMO_MODEL = 'parabola_v2.bngl'

# The three row-varying / per-observable round-trip fixtures (ADR-0044/0045, #428): a
# per-observable FormulaSigma (scaling_v2), a row-varying noise id (rowsigma_v2), and a
# row-varying observable scale (obsscale_v2). The importer is oracled in test_petab_import.py;
# here they exercise the closing export half (import -> export -> re-import preserves the fit).
FIXTURE_DIR = Path(__file__).resolve().parents[1] / 'tests' / 'petab_fixtures'
SCALING_DIR = FIXTURE_DIR / 'scaling_v2'
ROWSIGMA_DIR = FIXTURE_DIR / 'rowsigma_v2'
OBSSCALE_DIR = FIXTURE_DIR / 'obsscale_v2'
FIXEDSIGMA_DIR = FIXTURE_DIR / 'fixedsigma_v2'
MULTISIGMA_DIR = FIXTURE_DIR / 'multisigma_v2'
PREDSIGMA_DIR = FIXTURE_DIR / 'predsigma_v2'

# The tutorial's own PEtab priors problem (lesson 15): three parameters whose finite bounds
# TRUNCATE an unbounded family, which the importer can only write as `parameter:` records --
# the shape the exporter used to drop on the floor (#733).
PRIORS_DIR = Path(__file__).resolve().parents[1] / 'examples' / 'tutorial' / '15_petab_priors'


def _tsv_rows(path):
    """Read a TSV into a list of dict rows (a tiny stdlib reader for assertions)."""
    import csv
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def _petab_validation_errors(problem_yaml):
    """Load a problem via the real petablint path and return its ERROR-level issues.

    The model-level external oracle: ``Problem.from_yaml`` exercises
    ``model_factory -> BnglModel -> BNG2.pl --check`` through petab's native BNGL
    loader (upstream since petab 0.9.0; #420 Step B, #591), then runs
    **every** ``default_validation_task`` -- the model-cross checks included. Returns
    ``[(task, message), ...]``; empty means a clean problem.
    """
    pytest.importorskip('petab.v2')
    from petab.v2 import Problem
    from petab.v2.lint import ValidationIssueSeverity, default_validation_tasks

    problem = Problem.from_yaml(str(problem_yaml))
    assert type(problem.model).__name__ == 'BnglModel'   # the BNGL loader ran
    errors = []
    for task in default_validation_tasks:
        issue = task.run(problem)
        if issue is not None and getattr(issue, 'level', None) == \
                ValidationIssueSeverity.ERROR:
            errors.append((type(task).__name__, issue.message))
    return errors


def _parameters_libpetab_leaves_out(exported):
    """The parameters-table ids that libpetab-python's own set of allowed ids leaves out (#956):
    an id the problem does not use, or a condition target. Its lint's default tasks do not all
    report these, so the set is read directly."""
    pytest.importorskip('petab.v2')
    from petab.v2 import Problem
    from petab.v2.lint import get_valid_parameters_for_parameter_table

    problem = Problem.from_yaml(str(exported / 'problem.yaml'))
    return {p.id for p in problem.parameters} - get_valid_parameters_for_parameter_table(problem)


def _half_sse_by_hand(exported, estimates, model_values, predict):
    """Half the sum of squared residuals of an exported problem, evaluated by hand (#892/#895).

    An oracle that does not go through PyBNF: libpetab reads the exported tables, and each
    measurement's parameter values are built with PEtab v2 semantics directly. They start from
    the model-file values ``model_values``, overridden by the estimated parameters in
    ``estimates``. Then each period's conditions are applied in time order, every
    ``targetValue`` evaluated at the values before that period. A change persists until a
    later period changes it again. ``predict(values, time)`` is the model's closed-form solution.
    Under a normal noise model with sigma 1, this is the residual term of the exported problem's
    negative log-likelihood, and the value PyBNF's ``objective = sos`` reports.
    """
    pytest.importorskip('petab.v2')
    from petab.v2 import Problem

    problem = Problem.from_yaml(str(exported / 'problem.yaml'))
    conditions = {c.id: c for c in problem.conditions}
    experiments = {e.id: e for e in problem.experiments}
    total = 0.0
    for m in problem.measurements:
        values = dict(model_values)
        values.update({k: v for k, v in estimates.items() if k in model_values})
        for period in experiments[m.experiment_id].sorted_periods:
            before = {**values, **estimates}
            for cid in period.condition_ids:
                for change in conditions[cid].changes:
                    expr = change.target_value
                    values[change.target_id] = float(
                        expr.subs({s: before[s.name] for s in expr.free_symbols}))
        total += 0.5 * (m.measurement - predict(values, m.time)) ** 2
    return total


def _dose_pairs_by_hand(exported, swept):
    """The sorted ``(dose, measurement)`` pairs of an exported dose-response, read by hand: each
    measurement's dose is the value its experiment's per-dose condition gives ``swept`` (#895)."""
    rows = _tsv_rows(exported / 'conditions.tsv')
    dose_of_condition = {r['conditionId']: float(r['targetValue'])
                         for r in rows if r['targetId'] == swept}
    dose_of_experiment = {}
    for r in _tsv_rows(exported / 'experiments.tsv'):
        if r['conditionId'] in dose_of_condition:
            dose_of_experiment[r['experimentId']] = dose_of_condition[r['conditionId']]
    return sorted((dose_of_experiment[m['experimentId']], float(m['measurement']))
                  for m in _tsv_rows(exported / 'measurements.tsv'))


def _exp_pairs_by_hand(*texts):
    """The sorted ``(dose, value)`` pairs of ``.exp`` file texts with a dose column and one value
    column, parsed with plain string splitting."""
    return sorted((float(line.split()[0]), float(line.split()[1]))
                  for text in texts for line in text.splitlines()
                  if line.strip() and not line.startswith('#'))


# ---------------------------------------------------------------------------
# 3. Reverse-asset round trip + unit behavior
# ---------------------------------------------------------------------------

class TestReverseAssets:

    @pytest.mark.parametrize('lb,ub', [(0.0, 10.0), (-5.0, 5.0), (1.0, 2.5)])
    def test_uniform_parameter_round_trips(self, lb, ub):
        # PetabParameterRow -> FreeParameter (import) -> PetabParameterRow (export)
        # is the identity on the bounded-uniform subset: the two-adapter proof.
        row = PetabParameterRow(parameter_id='k', estimate=True, lower_bound=lb,
                                upper_bound=ub, prior_distribution=None)
        fp = free_parameter_from_row(row)
        assert petab_parameter_row(fp) == row

    def test_parameter_id_defaults_to_the_free_parameter_name(self):
        # New-era binds by id (ADR-0034): the free parameter's name IS the parameterId,
        # carried through verbatim -- no marker to strip.
        fp = FreeParameter('k1', 'uniform_var', 1.0, 2.0)
        assert petab_parameter_row(fp).parameter_id == 'k1'

    def test_explicit_parameter_id_overrides_the_name(self):
        # The exporter passes parameter_id explicitly for a fit-and-mutated parameter
        # (renamed to its <p>__REF surrogate); the explicit id wins over the name.
        fp = FreeParameter('k', 'uniform_var', 1.0, 2.0)
        assert petab_parameter_row(fp, parameter_id='k__REF').parameter_id == 'k__REF'

    @pytest.mark.parametrize('lb,ub', [(0.5, 10.0), (1e-3, 1e3), (2.0, 2.5)])
    def test_loguniform_parameter_round_trips(self, lb, ub):
        # log-uniform states its family (PEtab's default uniform is *linear*); the
        # bounds are linear and round-trip exactly -- no ln10 scaling on a uniform.
        row = PetabParameterRow(parameter_id='k', estimate=True, lower_bound=lb,
                                upper_bound=ub, prior_distribution='log-uniform',
                                prior_parameters=(lb, ub))
        fp = free_parameter_from_row(row)
        assert fp.type == 'loguniform_var'
        assert petab_parameter_row(fp) == row

    @pytest.mark.parametrize('dist,keyword', [
        ('normal', 'normal_var'), ('laplace', 'laplace_var'),
        ('log-normal', 'lognormal_var'), ('log-laplace', 'loglaplace_var')])
    def test_location_scale_prior_round_trips(self, dist, keyword):
        # Two-sided bounds truncate the unbounded family (ADR-0020); the log families
        # carry their (loc, scale) in natural log, which round-trips through the
        # ln10 conversion to within floating-point (not bit-exact).
        row = PetabParameterRow(parameter_id='k', estimate=True, lower_bound=0.5,
                                upper_bound=20.0, prior_distribution=dist,
                                prior_parameters=(1.0, 0.5))
        fp = free_parameter_from_row(row)
        assert fp.type == keyword
        out = petab_parameter_row(fp)
        assert out.parameter_id == 'k' and out.prior_distribution == dist
        assert (out.lower_bound, out.upper_bound) == (0.5, 20.0)
        assert out.prior_parameters == pytest.approx((1.0, 0.5))

    def test_unbounded_location_scale_writes_its_support_as_bounds(self):
        # A positional lognormal_var line carries no truncation, so the prior is unbounded.
        # PEtab v2 requires both bounds on an estimated parameter (libpetab-python refuses a
        # blank one, #1087), so the row states the log form's support, theta in [0, inf),
        # which truncates nothing; the prior itself is carried by priorParameters.
        fp = FreeParameter('k', 'lognormal_var', 0.0, 1.0)
        row = petab_parameter_row(fp)
        assert (row.lower_bound, row.upper_bound) == (0.0, math.inf)
        assert row.prior_distribution == 'log-normal'

    def test_no_prior_keyword_export_not_implemented(self):
        # var / logvar are a flat improper prior -- not a PEtab probability family.
        fp = FreeParameter('k', 'logvar', 1.0, 0.1)
        with pytest.raises(NotImplementedError):
            petab_parameter_row(fp)

    @pytest.mark.parametrize('keyword,p1,p2', [
        ('uniform_var', 0.0, 10.0), ('loguniform_var', 0.1, 10.0)])
    def test_unbounded_uniform_export_not_implemented(self, keyword, p1, p2):
        # The native 'u' flag turns the reflecting box OFF: the box seeds the first
        # population and the search is then free to leave it. PEtab's lowerBound/upperBound
        # are hard constraints, so writing [p1, p2] into them would export a constraint the
        # job explicitly declined -- refused rather than written (#736).
        with pytest.raises(NotImplementedError, match='unbounded'):
            petab_parameter_row(FreeParameter('k', keyword, p1, p2, bounded=False))
        # the same declaration with its box ON is untouched
        row = petab_parameter_row(FreeParameter('k', keyword, p1, p2, bounded=True))
        assert (row.lower_bound, row.upper_bound) == (p1, p2)

    @pytest.mark.parametrize('kind,prefix', [('observable', 'obs_'), ('function', 'func_')])
    def test_observable_row_prefix_formula_and_placeholder(self, kind, prefix):
        # A per-point _SD source -> a declared placeholder bound by noiseParameters.
        row = petab_observable_row('z', kind, 'normal', ('placeholder', None))
        assert row.observable_id == f'{prefix}z'
        assert row.observable_formula == 'z'          # bare model name, never a body
        assert row.noise_distribution == 'normal'
        assert row.noise_formula == f'noiseParameter1_{prefix}z'
        assert row.noise_placeholders == row.noise_formula

    def test_observable_row_constant_sigma_is_inline_no_placeholder(self):
        # A fixed/column-mean sigma -> a numeric noiseFormula, no placeholder declared.
        row = petab_observable_row('z', 'observable', 'laplace', ('constant', 1.0))
        assert row.noise_formula == '1'               # num() drops the trailing .0
        assert row.noise_distribution == 'laplace'
        assert row.noise_placeholders is None

    def test_observable_row_inlines_function_body_when_supplied(self):
        # The inlining override (ADR-0035): a function column may carry its body as the
        # observableFormula instead of the bare name; without the override it stays bare.
        row = petab_observable_row('z', 'function', 'normal', ('constant', 1.0),
                                   observable_formula='(a + b)/c')
        assert row.observable_id == 'func_z'
        assert row.observable_formula == '(a + b)/c'
        bare = petab_observable_row('z', 'function', 'normal', ('constant', 1.0))
        assert bare.observable_formula == 'z'         # default is still the bare name

    def test_measurement_pivot_values_and_noise(self):
        arr = np.array([[0.0, 1.0, 0.5], [1.0, 2.0, 0.7]])
        data = Data.from_columns(arr, ['time', 'a', 'a_SD'])
        rows = measurement_rows_from_data(data, {'a': 'obs_a'}, experiment_id='')
        assert [(r.time, r.measurement, r.noise_parameters) for r in rows] == [
            (0.0, 1.0, 0.5), (1.0, 2.0, 0.7)]
        assert {r.observable_id for r in rows} == {'obs_a'}
        assert all(r.experiment_id == '' for r in rows)

    def test_measurement_skips_nan_cells(self):
        arr = np.array([[0.0, 1.0], [1.0, np.nan], [2.0, 3.0]])
        data = Data.from_columns(arr, ['time', 'a'])
        rows = measurement_rows_from_data(data, {'a': 'obs_a'})
        assert [r.time for r in rows] == [0.0, 2.0]   # the NaN row is dropped

    def test_dose_response_exp_not_implemented(self):
        # Independent variable is a swept parameter, not time -> deferred chunk.
        arr = np.array([[1.0, 12.0], [100.0, 88.0]])
        data = Data.from_columns(arr, ['L_total', 'y'])
        with pytest.raises(NotImplementedError):
            measurement_rows_from_data(data, {'y': 'obs_y'})


# ---------------------------------------------------------------------------
# 1/2/4. The demo job exported end-to-end
# ---------------------------------------------------------------------------

class TestExportDemo:

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        out = tmp_path_factory.mktemp('petab_demo')
        export_job(DEMO_CONF, out)
        return out

    def test_writes_all_artifacts(self, exported):
        for name in ('parameters.tsv', 'observables.tsv', 'measurements.tsv',
                     'problem.yaml', DEMO_MODEL):
            assert (exported / name).is_file()

    def test_parameters(self, exported):
        rows = _tsv_rows(exported / 'parameters.tsv')
        assert {r['parameterId'] for r in rows} == {'v1', 'v2', 'v3'}
        assert all(r['estimate'] == 'true' for r in rows)
        assert all((r['lowerBound'], r['upperBound']) == ('0', '10') for r in rows)

    def test_observables_map_to_model_entities(self, exported):
        rows = _tsv_rows(exported / 'observables.tsv')
        by_id = {r['observableId']: r for r in rows}
        assert set(by_id) == {'obs_x', 'func_y'}
        # observableFormula is the bare model name (x is an observable, y a function).
        assert by_id['obs_x']['observableFormula'] == 'x'
        assert by_id['func_y']['observableFormula'] == 'y'
        assert all(r['noiseDistribution'] == 'normal' for r in rows)
        assert all(r['noisePlaceholders'] == r['noiseFormula'] for r in rows)

    def test_inlining_emits_function_body_observable_stays_bare(self, tmp_path):
        # inline_functions (ADR-0035): the FUNCTION column emits its body as an expression
        # observableFormula; the OBSERVABLE column stays bare (not an algebraic expression).
        pytest.importorskip('petab')
        import sympy as sp
        from petab.v2.math import sympify_petab
        out = tmp_path / 'inl'
        export_job(DEMO_CONF, out, inline_functions=True)
        by_id = {r['observableId']: r for r in _tsv_rows(out / 'observables.tsv')}
        assert by_id['obs_x']['observableFormula'] == 'x'        # observable: still bare
        # func_y's formula is y()'s body (v1*(x^2)+(v2*x)+v3), sympy-equal but inlined.
        inlined = by_id['func_y']['observableFormula']
        assert inlined != 'y'
        assert sp.simplify(sympify_petab(inlined)
                           - sympify_petab('v1*x^2 + v2*x + v3')) == 0

    def test_measurement_values_match_exp_exactly(self, exported):
        # The strong oracle: every long cell equals the wide .exp Data cell.
        data = Data(file_name=str(DEMO_DIR / 'par1.exp'))
        col_of = {'obs_x': 'x', 'func_y': 'y'}
        rows = _tsv_rows(exported / 'measurements.tsv')
        assert len(rows) == data.data.shape[0] * 2     # 21 times x {x, y}
        for r in rows:
            i = int(round(float(r['time'])))            # time == row index here
            col = col_of[r['observableId']]
            assert float(r['measurement']) == data.data[i, data.cols[col]]
            assert float(r['noiseParameters']) == data.data[i, data.cols[col + '_SD']]
            assert r['experimentId'] == ''              # base time-course, "model as is"

    def test_clean_model_drops_actions_keeps_measurement_model(self, exported):
        text = (exported / DEMO_MODEL).read_text()
        assert '__FREE' not in text                     # new-era binds by id (trivially true)
        assert 'v1 0.5' in text                          # the real nominal carried verbatim
        assert 'begin actions' not in text              # PEtab drives simulation
        assert 'y()=v1*(x^2)+(v2*x)+v3' in text         # the function (measurement model) survives
        assert 'Molecules x counter()' in text          # the observable survives

    def test_problem_yaml_references_bngl_model(self, exported):
        text = (exported / 'problem.yaml').read_text()
        assert 'format_version: 2.0.0' in text
        assert 'language: bngl' in text
        assert f'location: {DEMO_MODEL}' in text

    def test_full_petab_validation_is_clean(self, exported):
        # 1. The external oracle, now at MODEL level: load the whole problem via
        # Problem.from_yaml (the real petablint path -- exercises model_factory ->
        # BnglModel.from_file -> BNG2.pl --check), run ALL tasks.
        pytest.importorskip('petab.v2')  # the v2 typed-table API the oracle needs
        from petab.v2 import Problem
        from petab.v2.lint import ValidationIssueSeverity, default_validation_tasks

        # petab loads `language: bngl` through its own native BnglModel (upstream
        # since petab 0.9.0; #420 Step B, #591): the loaded model must be petab's.
        problem = Problem.from_yaml(str(exported / 'problem.yaml'))
        assert type(problem.model).__name__ == 'BnglModel'  # the BNGL loader ran
        assert type(problem.model).__module__.startswith('petab.')

        errors = []
        for task in default_validation_tasks:
            issue = task.run(problem)
            if issue is not None and getattr(issue, 'level', None) == \
                    ValidationIssueSeverity.ERROR:
                errors.append((type(task).__name__, issue.message))
        assert errors == []


# ---------------------------------------------------------------------------
# The dominant real prior: a log-uniform job exported end-to-end (#423 finding D:
# loguniform_var is the corpus's most common non-trivial prior, 1327 uses).
# ---------------------------------------------------------------------------

class TestExportLogUniform:

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        import shutil
        src = tmp_path_factory.mktemp('loguniform_src')
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        shutil.copy(DEMO_DIR / 'par1.exp', src / 'par1.exp')
        (src / 'job.conf').write_text(
            f'edition = 2\njob_type = de\nobjective = chi_sq\n'
            f'model: {DEMO_MODEL}\n'
            'experiment: par1, data: par1.exp\n'
            'loguniform_var = v1 0.1 10\n'
            'loguniform_var = v2 0.1 10\n'
            'loguniform_var = v3 0.1 10\n')
        out = tmp_path_factory.mktemp('loguniform_out')
        export_job(src / 'job.conf', out)
        return out

    def test_parameters_state_the_log_uniform_prior(self, exported):
        rows = _tsv_rows(exported / 'parameters.tsv')
        by_id = {r['parameterId']: r for r in rows}
        assert set(by_id) == {'v1', 'v2', 'v3'}
        for r in by_id.values():
            assert r['priorDistribution'] == 'log-uniform'   # NOT PEtab's default uniform
            assert r['priorParameters'] == '0.1;10'
            assert (r['lowerBound'], r['upperBound']) == ('0.1', '10')

    def test_full_petab_validation_is_clean(self, exported):
        assert _petab_validation_errors(exported / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# The objective family: the Gaussian/Laplace likelihoods PEtab v2 can express
# (#423 finding B/2 -- only chi_sq mapped before; sos/sod/ave_norm_sos now do).
# ---------------------------------------------------------------------------

class TestExportObjectiveFamily:

    def _export(self, tmp_path_factory, objfunc):
        import shutil
        src = tmp_path_factory.mktemp('objfam_src')
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        shutil.copy(DEMO_DIR / 'par1.exp', src / 'par1.exp')
        (src / 'job.conf').write_text(
            f'edition = 2\njob_type = de\nobjective = {objfunc}\n'
            f'model: {DEMO_MODEL}\n'
            'experiment: par1, data: par1.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
            'uniform_var = v3 0 10\n')
        out = tmp_path_factory.mktemp('objfam_out')
        export_job(src / 'job.conf', out)
        return out

    @pytest.mark.parametrize('objfunc,distribution', [
        ('sos', 'normal'), ('sod', 'laplace')])
    def test_fixed_sigma_objfunc_is_constant_noise_formula(
            self, tmp_path_factory, objfunc, distribution):
        out = self._export(tmp_path_factory, objfunc)
        rows = _tsv_rows(out / 'observables.tsv')
        for r in rows:
            assert r['noiseDistribution'] == distribution   # gaussian->normal, laplace
            assert r['noiseFormula'] == '1'                  # fix_at 1, inline
            assert r['noisePlaceholders'] == ''              # no per-point placeholder
        # and no dangling noiseParameters override in the measurements
        meas = _tsv_rows(out / 'measurements.tsv')
        assert all(m['noiseParameters'] == '' for m in meas)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_ave_norm_sos_is_the_column_mean(self, tmp_path_factory):
        out = self._export(tmp_path_factory, 'ave_norm_sos')
        data = Data(file_name=str(DEMO_DIR / 'par1.exp'))
        by_id = {r['observableId']: r for r in _tsv_rows(out / 'observables.tsv')}
        col_of = {'obs_x': 'x', 'func_y': 'y'}
        for oid, r in by_id.items():
            assert r['noiseDistribution'] == 'normal'
            assert float(r['noiseFormula']) == pytest.approx(np.average(data[col_of[oid]]))
            assert r['noisePlaceholders'] == ''
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_column_mean_noise_formula_skips_unmeasured_points(self, tmp_path_factory):
        """#707: the exported column-mean sigma averages the OBSERVED points only.

        PEtab's own round-trip writes 'nan' for a point an observable does not have
        (see the exporter's measurement rows), so a sparse multi-observable data file is
        exactly what comes back through this path. A plain average over the raw column
        put 'nan' in noiseFormula -- an unusable PEtab problem, and on reimport a sigma
        that matches no objective."""
        import shutil
        src = tmp_path_factory.mktemp('colmean_sparse_src')
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        # par1.exp with x unmeasured on the odd rows -- y keeps its full time course.
        rows = [r for r in (DEMO_DIR / 'par1.exp').read_text().splitlines() if r.strip()]
        sparse = [rows[0]]
        for i, row in enumerate(rows[1:]):
            fields = row.split()
            if i % 2:
                fields[1] = 'nan'          # x unmeasured at this time point
            sparse.append('\t'.join(fields))
        (src / 'par1.exp').write_text('\n'.join(sparse) + '\n')
        (src / 'job.conf').write_text(
            f'edition = 2\njob_type = de\nobjective = ave_norm_sos\n'
            f'model: {DEMO_MODEL}\n'
            'experiment: par1, data: par1.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
            'uniform_var = v3 0 10\n')
        out = tmp_path_factory.mktemp('colmean_sparse_out')
        export_job(src / 'job.conf', out)

        data = Data(file_name=str(src / 'par1.exp'))
        by_id = {r['observableId']: r for r in _tsv_rows(out / 'observables.tsv')}
        for oid, col in (('obs_x', 'x'), ('func_y', 'y')):
            column = data[col]
            expected = np.average(column[~np.isnan(column)])
            written = float(by_id[oid]['noiseFormula'])
            assert not np.isnan(written)          # the regression: 'nan' was written here
            assert written == pytest.approx(expected)
        # The sparse column really is sparse -- otherwise this test proves nothing.
        assert np.isnan(data['x']).any()
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_chi_sq_still_uses_the_sd_placeholder(self, tmp_path_factory):
        # The existing _SD path is unchanged: per-point placeholder + noiseParameters.
        out = self._export(tmp_path_factory, 'chi_sq')
        rows = _tsv_rows(out / 'observables.tsv')
        for r in rows:
            assert r['noiseDistribution'] == 'normal'
            assert r['noiseFormula'] == f"noiseParameter1_{r['observableId']}"
            assert r['noisePlaceholders'] == r['noiseFormula']
        meas = _tsv_rows(out / 'measurements.tsv')
        assert all(m['noiseParameters'] != '' for m in meas)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_lnnormal_exports_as_petab_log_normal(self, tmp_path_factory):
        # The explicit natural-log member is an exact mapping; PyBNF's bare lognormal remains
        # log10 and deliberately has no PEtab-v2 home. Make the demo's fitted columns positive,
        # as required by the lognormal support, so the external PEtab oracle validates the result.
        import shutil
        src = tmp_path_factory.mktemp('lnnormal_src')
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        data = Data(file_name=str(DEMO_DIR / 'par1.exp'))
        columns = [c for c, _i in sorted(data.cols.items(), key=lambda item: item[1])]
        rows_text = ['# ' + ' '.join(columns)]
        for row in data.data:
            vals = [abs(value) + 1.0 if c not in ('time',) and not c.endswith('_SD') else value
                    for c, value in zip(columns, row)]
            rows_text.append(' '.join(str(value) for value in vals))
        (src / 'positive.exp').write_text('\n'.join(rows_text) + '\n')
        (src / 'job.conf').write_text(
            f'edition = 2\njob_type = de\nobjective = lnnormal\nmodel: {DEMO_MODEL}\n'
            'experiment: positive, data: positive.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n')
        out = tmp_path_factory.mktemp('lnnormal_out')
        export_job(src / 'job.conf', out)
        rows = _tsv_rows(out / 'observables.tsv')
        assert all(r['noiseDistribution'] == 'log-normal' for r in rows)
        assert all(r['noiseFormula'] == f"noiseParameter1_{r['observableId']}" for r in rows)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_modern_whole_fit_noise_model_line_exports(self, tmp_path_factory):
        # The modern ADR-0031 surface (not legacy objfunc): a whole-fit noise_model line.
        import shutil
        src = tmp_path_factory.mktemp('nm_src')
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        shutil.copy(DEMO_DIR / 'par1.exp', src / 'par1.exp')
        (src / 'job.conf').write_text(
            f'edition = 2\njob_type = de\n'
            f'model: {DEMO_MODEL}\n'
            'experiment: par1, data: par1.exp\n'
            'noise_model = laplace, scale = fix_at 1\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
            'uniform_var = v3 0 10\n')
        out = tmp_path_factory.mktemp('nm_out')
        export_job(src / 'job.conf', out)
        rows = _tsv_rows(out / 'observables.tsv')
        assert all(r['noiseDistribution'] == 'laplace' for r in rows)
        assert all(r['noiseFormula'] == '1' for r in rows)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_whole_fit_formula_sigma_round_trips(self, tmp_path_factory):
        # A whole-fit FormulaSigma (ADR-0044/0045): sigma = an expression over a model
        # parameter. It exports as the observables.tsv noiseFormula verbatim and round-trips
        # export -> import -> re-export byte-for-byte (the import collapses the uniform
        # expression back to a whole-fit noise_model line; ADR-0045).
        import shutil
        from pybnf.petab.import_ import import_job
        expr = '0.1 + 0.05 * v1'
        src = tmp_path_factory.mktemp('formula_src')
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        shutil.copy(DEMO_DIR / 'par1.exp', src / 'par1.exp')
        (src / 'job.conf').write_text(
            f'edition = 2\njob_type = de\n'
            f'model: {DEMO_MODEL}\n'
            'experiment: par1, data: par1.exp\n'
            f'noise_model = gaussian, sigma = formula {expr}\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n')
        out1 = tmp_path_factory.mktemp('formula_out1')
        export_job(src / 'job.conf', out1)
        rows = _tsv_rows(out1 / 'observables.tsv')
        assert all(r['noiseDistribution'] == 'normal' for r in rows)
        assert all(r['noiseFormula'] == expr for r in rows)      # the expression, verbatim
        assert all(r['noisePlaceholders'] == '' for r in rows)   # no per-measurement placeholder
        assert _petab_validation_errors(out1 / 'problem.yaml') == []

        # Import recovers a whole-fit formula line (the uniform-expression collapse, ADR-0045),
        # and a re-export reproduces the observables table byte-for-byte.
        imp = import_job(out1 / 'problem.yaml', tmp_path_factory.mktemp('formula_imp'))
        conf_text = (imp / 'imported.conf').read_text()
        assert f'noise_model = gaussian, sigma = formula {expr}' in conf_text
        out2 = tmp_path_factory.mktemp('formula_out2')
        export_job(imp / 'imported.conf', out2)
        assert (out2 / 'observables.tsv').read_text() == (out1 / 'observables.tsv').read_text()


# ---------------------------------------------------------------------------
# A column-mean sigma is per EXPERIMENT (#894). The fit scores one experiment at a time and
# gives each point its own experiment's column mean (replicates pooled; a dose-response scan is
# one experiment however many PEtab experiments its doses become). The export used to write one
# mean pooled over every experiment, which reweights experiments of different magnitude and
# moves the optimum. The fixture below measures one decay observable in three experiments of
# very different size: a two-replicate wildtype time course, a conditioned time course 10x
# larger, and a finite-time dose-response scan. The oracle is libpetab's own likelihood on the
# exported tables against a numpy hand calculation and PyBNF's objective, at three k.
# ---------------------------------------------------------------------------

_DECAY_MODEL = """begin model
begin parameters
  k      0.5
  A0     100
  scale  1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A()  A0*scale
end seed species
begin observables
  Molecules  Obs_A  A()
end observables
begin reaction rules
  A() -> 0  k
end reaction rules
end model
"""

_DECAY_TIMES = [0.5 * i for i in range(11)]
_DECAY_DOSES = [2.0, 5.0, 20.0]
_DECAY_SCAN_T = 1.0


def _decay_series(amplitude, rate, times=_DECAY_TIMES):
    return [amplitude * np.exp(-rate * t) for t in times]


def _exp_text(header, xs, ys):
    return f'# {header} Obs_A\n' + ''.join(f'{float(x)!r}\t{float(y)!r}\n' for x, y in zip(xs, ys))


def _write_exp(path, header, xs, ys):
    path.write_text(_exp_text(header, xs, ys))


def _write_decay_job(src, noise_lines):
    """The #894 fixture job: one observable in three experiments of very different size."""
    (src / 'decay.bngl').write_text(_DECAY_MODEL)
    _write_exp(src / 'lo.exp', 'time', _DECAY_TIMES, _decay_series(100, 0.5))
    _write_exp(src / 'lo_rep.exp', 'time', _DECAY_TIMES, _decay_series(90, 0.45))
    _write_exp(src / 'hi.exp', 'time', _DECAY_TIMES, _decay_series(1000, 0.7))
    scan = [100 * d * np.exp(-0.6 * _DECAY_SCAN_T) * f
            for d, f in zip(_DECAY_DOSES, (1.05, 0.97, 1.02))]
    _write_exp(src / 'scan.exp', 'scale', _DECAY_DOSES, scan)
    (src / 'job.conf').write_text(
        'edition = 2\njob_type = de\nmodel: decay.bngl\n' + noise_lines +
        'condition: high, perturbations: scale = 10\n'
        'experiment: lo, data: lo.exp, lo_rep.exp\n'
        'experiment: hi, condition: high, data: hi.exp\n'
        f'experiment: scan, type: parameter_scan, t_end: {_DECAY_SCAN_T:g}, data: scan.exp\n'
        'uniform_var = k 0.05 3.0\npopulation_size = 12\nmax_iterations = 5\n')
    return src / 'job.conf'


def _decay_experiment_values(src):
    """{experiment: (xs, ys)} straight from the .exp files (numpy, not pybnf); the two
    replicate files of 'lo' are one experiment."""
    def load(name):
        arr = np.loadtxt(src / name)
        return arr[:, 0], arr[:, 1]
    t_lo, y_lo = load('lo.exp')
    t_rep, y_rep = load('lo_rep.exp')
    return {'lo': (np.r_[t_lo, t_rep], np.r_[y_lo, y_rep]),
            'hi': load('hi.exp'),
            'scan': load('scan.exp')}


def _decay_prediction(k, name, x):
    """The closed-form decay model: A(t) = 100 * scale * exp(-k t)."""
    if name == 'scan':
        return 100.0 * x * np.exp(-k * _DECAY_SCAN_T)
    return 100.0 * (10.0 if name == 'hi' else 1.0) * np.exp(-k * x)


def _hand_column_mean_objective(src, k, family):
    """The fit's objective by hand: each experiment's residuals scaled by ITS OWN mean."""
    total = 0.0
    for name, (xs, ys) in _decay_experiment_values(src).items():
        pred = _decay_prediction(k, name, xs)
        sigma = ys.mean()
        if family == 'gaussian':
            total += 0.5 * (((pred - ys) / sigma) ** 2).sum()
        elif family == 'laplace':
            total += (np.abs(pred - ys) / sigma).sum()
        else:   # lnnormal
            total += 0.5 * (((np.log(pred) - np.log(ys)) / sigma) ** 2).sum()
    return total


def _petab_nll(out, k):
    """The exported problem's negative log-likelihood, computed by libpetab from the tables."""
    import pandas as pd
    from petab.v2.calculate import calculate_llh

    mdf = pd.read_csv(out / 'measurements.tsv', sep='\t', keep_default_na=False,
                      dtype={'experimentId': str, 'noiseParameters': str})
    odf = pd.read_csv(out / 'observables.tsv', sep='\t', keep_default_na=False,
                      dtype=str).set_index('observableId')
    # experimentId -> the scale its condition sets (1 when it sets none), read from the tables.
    def rows(name):
        return _tsv_rows(out / name) if (out / name).exists() else []
    cond_of = {r['experimentId']: r['conditionId'] for r in rows('experiments.tsv')}
    scale_of_cond = {r['conditionId']: float(r['targetValue'])
                     for r in rows('conditions.tsv') if r['targetId'] == 'scale'}
    scale = [scale_of_cond.get(cond_of.get(e), 1.0) for e in mdf['experimentId']]
    sim = mdf.drop(columns=['measurement']).copy()
    sim['simulation'] = [100.0 * s * np.exp(-k * t) for s, t in zip(scale, mdf['time'])]
    pdf = pd.DataFrame({'parameterId': ['k'], 'nominalValue': [k]}).set_index('parameterId')
    return -calculate_llh(mdf, sim, odf, pdf)


def _pybnf_objective(conf_path, k, monkeypatch):
    """PyBNF's own objective for the job at ``conf_path``, on closed-form simulations."""
    import types
    from pybnf import config as config_mod
    from pybnf.parse import ploop

    monkeypatch.chdir(conf_path.parent)
    cfg = config_mod.Configuration(ploop(conf_path.read_text().splitlines(keepends=True)))
    sims = {}
    for name, (base, key) in cfg._experiment_data_keys.items():
        exp = cfg.exp_data[base][key]
        xs = np.array(sorted(set(exp[exp.indvar])))
        # Every measured column observes the one species A (a fixture may measure it twice).
        columns = [c for c in exp.cols if c != exp.indvar and not c.endswith('_SD')]
        arr = np.column_stack([xs] + [_decay_prediction(k, name, xs)] * len(columns))
        sims.setdefault(base, {})[key] = Data.from_columns(arr, [exp.indvar] + columns)
    pset = [types.SimpleNamespace(name='k', value=k)]
    return cfg.obj.evaluate_multiple(sims, cfg.exp_data, pset)


def _write_ragged_job(src):
    """A column-mean job with ragged replicates and sparse columns (added in review, #894).

    'lo' is two replicate files on different time grids: the first measures Obs_A (NaN at
    every third time) and Obs_B, the second only Obs_A. 'hi' (scale 10) measures only Obs_B,
    at every other time. Both observables read the one species A."""
    (src / 'decay.bngl').write_text(_DECAY_MODEL.replace(
        '  Molecules  Obs_A  A()\n', '  Molecules  Obs_A  A()\n  Molecules  Obs_B  A()\n'))

    def cell(v):
        return 'nan' if np.isnan(v) else repr(float(v))

    lo_a = [np.nan if i % 3 == 0 else 100 * np.exp(-0.5 * t) for i, t in enumerate(_DECAY_TIMES)]
    lo_b = _decay_series(120, 0.5)
    (src / 'lo.exp').write_text('# time Obs_A Obs_B\n' + ''.join(
        f'{t!r}\t{cell(a)}\t{cell(b)}\n' for t, a, b in zip(_DECAY_TIMES, lo_a, lo_b)))
    rep_times = [t + 0.25 for t in _DECAY_TIMES[:6]]
    _write_exp(src / 'lo_rep.exp', 'time', rep_times, _decay_series(80, 0.5, rep_times))
    hi_b = [900 * np.exp(-0.7 * t) if i % 2 == 0 else np.nan for i, t in enumerate(_DECAY_TIMES)]
    (src / 'hi.exp').write_text('# time Obs_B\n' + ''.join(
        f'{t!r}\t{cell(b)}\n' for t, b in zip(_DECAY_TIMES, hi_b)))
    (src / 'job.conf').write_text(
        'edition = 2\njob_type = de\nmodel: decay.bngl\nobjective = ave_norm_sos\n'
        'condition: high, perturbations: scale = 10\n'
        'experiment: lo, data: lo.exp, lo_rep.exp\n'
        'experiment: hi, condition: high, data: hi.exp\n'
        'uniform_var = k 0.05 3.0\npopulation_size = 12\nmax_iterations = 5\n')
    return src / 'job.conf'


def _observed_mean_of_files(src, files, col):
    """numpy's mean of the observed (non-NaN) ``col`` values over ``files``, read directly."""
    values = []
    for name in files:
        header = (src / name).read_text().splitlines()[0].lstrip('#').split()
        if col in header:
            values.append(np.atleast_2d(np.loadtxt(src / name))[:, header.index(col)])
    values = np.concatenate(values)
    return values[~np.isnan(values)].mean()


# Every spelling of a column-mean sigma: (conf noise lines, PyBNF family, PEtab distribution).
_COLUMN_MEAN_SPELLINGS = {
    'ave_norm_sos': ('objective = ave_norm_sos\n', 'gaussian', 'normal'),
    'gaussian_override': ('objective = sos\nnoise_model Obs_A = gaussian, '
                          'sigma = column_mean\n', 'gaussian', 'normal'),
    'laplace_whole_fit': ('noise_model = laplace, scale = column_mean\n',
                          'laplace', 'laplace'),
    'lnnormal_whole_fit': ('noise_model = lnnormal, sigma = column_mean\n',
                           'lnnormal', 'log-normal'),
}


class TestColumnMeanSigmaIsPerExperiment:
    """#894: a column-mean sigma exports as each experiment's own mean, row by row."""

    SPELLINGS = _COLUMN_MEAN_SPELLINGS

    def _export(self, tmp_path, spelling):
        noise_lines = self.SPELLINGS[spelling][0]
        src = tmp_path / 'src'
        src.mkdir()
        conf = _write_decay_job(src, noise_lines)
        out = tmp_path / 'petab'
        export_job(conf, out)
        return conf, out

    @pytest.mark.parametrize('spelling', sorted(SPELLINGS))
    def test_rows_carry_their_own_experiments_mean(self, tmp_path, spelling):
        # Oracle: numpy means of the .exp files. The replicate files pool into ONE mean for
        # 'lo' (the fit stacks them), and every dose of the scan carries the scan's one mean
        # -- not a per-dose value, and never the mean pooled over all three experiments.
        conf, out = self._export(tmp_path, spelling)
        values = _decay_experiment_values(conf.parent)
        expected = {'': values['lo'][1].mean(), 'hi': values['hi'][1].mean()}
        expected.update({f'scan_{i}': values['scan'][1].mean() for i in range(3)})
        (obs,) = _tsv_rows(out / 'observables.tsv')
        assert obs['noiseDistribution'] == self.SPELLINGS[spelling][2]
        assert obs['noiseFormula'] == 'noiseParameter1_obs_Obs_A'
        assert obs['noisePlaceholders'] == 'noiseParameter1_obs_Obs_A'
        rows = _tsv_rows(out / 'measurements.tsv')
        assert len(rows) == 22 + 11 + 3
        for r in rows:
            assert float(r['noiseParameters']) == pytest.approx(
                expected[r['experimentId']], rel=1e-15)
        pooled = np.r_[values['lo'][1], values['hi'][1], values['scan'][1]].mean()
        assert not any(float(r['noiseParameters']) == pytest.approx(pooled) for r in rows)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    @pytest.mark.parametrize('spelling', sorted(SPELLINGS))
    def test_exported_objective_is_the_fits_up_to_a_constant(
            self, tmp_path, spelling, monkeypatch):
        # Three independent evaluations of the same objective at three k: numpy by hand from
        # the .exp files, PyBNF's own objective, and libpetab's likelihood of the exported
        # tables. PEtab keeps the parameter-free normalizer PyBNF drops for a fixed sigma, so
        # the libpetab NLL may differ from the fit by a constant -- but only a constant.
        pytest.importorskip('petab.v2')
        conf, out = self._export(tmp_path, spelling)
        family = self.SPELLINGS[spelling][1]
        ks = (0.4, 0.6, 0.9)
        fit = [_pybnf_objective(conf, k, monkeypatch) for k in ks]
        hand = [_hand_column_mean_objective(conf.parent, k, family) for k in ks]
        petab = [_petab_nll(out, k) for k in ks]
        assert fit == pytest.approx(hand, rel=1e-10)
        offsets = [p - f for p, f in zip(petab, fit)]
        assert offsets == pytest.approx([offsets[0]] * 3, rel=0, abs=1e-8 * max(fit))

    def test_exported_optimum_is_the_fits(self, tmp_path):
        # The issue's symptom, stated directly: the exported problem's optimum in k is the
        # fit's. With the pooled mean the two optima were 0.6975 vs 0.6129 in the issue.
        pytest.importorskip('petab.v2')
        from scipy.optimize import minimize_scalar
        conf, out = self._export(tmp_path, 'ave_norm_sos')
        opts = dict(bounds=(0.05, 3.0), method='bounded', options={'xatol': 1e-10})
        best_fit = minimize_scalar(
            lambda k: _hand_column_mean_objective(conf.parent, k, 'gaussian'), **opts).x
        best_petab = minimize_scalar(lambda k: _petab_nll(out, k), **opts).x
        assert best_petab == pytest.approx(best_fit, abs=1e-6)

    def test_equal_means_keep_the_constant_noise_formula(self, tmp_path):
        # Two experiments whose means are identical (the same data under two names) need no
        # placeholder: the constant is each experiment's own mean, as for a single experiment,
        # and the tables stay as they were before #894. An experiment whose column has no
        # observed value has no mean and does not force the per-row form either.
        src = tmp_path / 'src'
        src.mkdir()
        _write_decay_job(src, 'objective = ave_norm_sos\n')
        _write_exp(src / 'blank.exp', 'time', [0.0, 1.0], [float('nan'), float('nan')])
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nmodel: decay.bngl\nobjective = ave_norm_sos\n'
            'experiment: lo, data: lo.exp\nexperiment: again, data: lo.exp\n'
            'experiment: blank, data: blank.exp\n'
            'uniform_var = k 0.05 3.0\n')
        out = tmp_path / 'petab'
        export_job(src / 'job.conf', out)
        (obs,) = _tsv_rows(out / 'observables.tsv')
        assert float(obs['noiseFormula']) == np.loadtxt(src / 'lo.exp')[:, 1].mean()
        assert obs['noisePlaceholders'] == ''
        assert all(r['noiseParameters'] == '' for r in _tsv_rows(out / 'measurements.tsv'))

    def test_a_sidecar_noise_token_on_a_column_mean_column_is_refused(self):
        # A per-row sidecar token would bind the same noise placeholder as the column mean
        # and win (the writer prefers a token), so the pairing is refused, naming the column.
        data = Data(file_name=str(DEMO_DIR / 'par1.exp'))
        times = [float(t) for t in data['time']]
        sidecar = {'x': {'noiseParameter1_obs_x': {t: 'sd_x' for t in times}}}
        with pytest.raises(NotImplementedError, match=r"column 'x'.*column mean"):
            measurement_rows_from_data(data, {'x': 'obs_x'}, sd_suffix=None,
                                       measurement_params=sidecar, noise_values={'x': 3.0})

    def test_ragged_replicates_and_sparse_columns_use_observed_values_only(
            self, tmp_path, monkeypatch):
        # Added in independent review. The fixture above has full, same-grid replicates. Here
        # the replicates are ragged: 'lo' has two files on different time grids, the second
        # lacks Obs_B, and the first has NaN cells in Obs_A. 'hi' measures only Obs_B, sparsely.
        # So Obs_A is measured in one experiment (the constant noiseFormula) and Obs_B in two
        # with different means (the per-row form), in one table. Oracles: numpy means of each
        # experiment's observed values read from the .exp files, and libpetab's likelihood of
        # the exported tables against PyBNF's objective at three k (a constant offset only).
        pytest.importorskip('petab.v2')
        src = tmp_path / 'src'
        src.mkdir()
        conf = _write_ragged_job(src)
        out = tmp_path / 'petab'
        export_job(conf, out)
        obs = {r['observableId']: r for r in _tsv_rows(out / 'observables.tsv')}
        mean_a = _observed_mean_of_files(src, ['lo.exp', 'lo_rep.exp'], 'Obs_A')
        assert float(obs['obs_Obs_A']['noiseFormula']) == pytest.approx(mean_a, rel=1e-15)
        assert obs['obs_Obs_A']['noisePlaceholders'] == ''
        assert obs['obs_Obs_B']['noiseFormula'] == 'noiseParameter1_obs_Obs_B'
        mean_b = {'': _observed_mean_of_files(src, ['lo.exp', 'lo_rep.exp'], 'Obs_B'),
                  'hi': _observed_mean_of_files(src, ['hi.exp'], 'Obs_B')}
        rows = _tsv_rows(out / 'measurements.tsv')
        b_rows = [r for r in rows if r['observableId'] == 'obs_Obs_B']
        assert {r['experimentId'] for r in b_rows} == {'', 'hi'}
        for r in b_rows:
            assert float(r['noiseParameters']) == pytest.approx(
                mean_b[r['experimentId']], rel=1e-15)
        assert all(r['noiseParameters'] == '' for r in rows if r['observableId'] == 'obs_Obs_A')
        # Only observed cells become rows: 7 + 6 Obs_A, 11 + 6 Obs_B.
        assert len(rows) == 30
        ks = (0.4, 0.6, 0.9)
        fit = [_pybnf_objective(conf, k, monkeypatch) for k in ks]
        offsets = [_petab_nll(out, k) - f for k, f in zip(ks, fit)]
        assert offsets == pytest.approx([offsets[0]] * 3, rel=0, abs=1e-8 * max(fit))


# ---------------------------------------------------------------------------
# Per-observable + row-varying export round trip (ADR-0044/0045, #428 Milestone 2): the closing
# half of the per-measurement placeholder frontier. The importer (test_petab_import.py) recovers
# three crafted problems -- a per-observable FormulaSigma (scaling_v2), a row-varying noise id
# (rowsigma_v2), and a row-varying observable scale (obsscale_v2); each now RE-EXPORTS to a valid
# PEtab v2 problem that re-imports to the SAME fit. Export is lossy on naming (a model function y
# the source named obs_y re-exports as func_y; a no-condition experiment loses its name), so the
# oracle is the tightest fit-preserving one rather than byte-equality: petablint-clean re-export +
# re-import scoring identically to the importer's own hand-derived NLL.
# ---------------------------------------------------------------------------

class TestExportRowVaryingRoundTrip:

    # case -> (fixture_dir, model_id, pset, sim trajectory (time, x, y), expected NLL). The pset,
    # trajectory, and expected score mirror each fixture's import oracle in test_petab_import.py.
    CASES = {
        'scaling': (SCALING_DIR, 'scaling_model',
                    {'v1': 0.5, 'v2': 1., 'v3': 3., 'scaling': 3., 'slope': 1.},
                    [[0., -10., 43.], [1., -9., 34.5], [2., -8., 27.]],
                    490.0 + 3 * float(np.log(0.15))),
        'rowsigma': (ROWSIGMA_DIR, 'rowsigma_model',
                     {'v1': 0.5, 'v2': 1., 'v3': 3., 'sd_lo': 0.5, 'sd_hi': 2.},
                     [[0., -10., 44.], [1., -9., 36.5], [2., -8., 29.]],
                     10.5 + 2 * float(np.log(0.5)) + float(np.log(2.0))),
        'obsscale': (OBSSCALE_DIR, 'obsscale_model',
                     {'v1': 0.5, 'v2': 1., 'v3': 3., 's_lo': 2., 's_hi': 3.},
                     [[0., -10., 44.], [1., -9., 36.5], [2., -8., 29.]],
                     28.0),
    }

    def _round_trip(self, case, tmp_path):
        """import fixture -> conf1 -> export -> petab2 -> re-import -> conf2; the artifacts."""
        from pybnf.petab.import_ import import_job
        fixture_dir = self.CASES[case][0]
        imp1, pet2, imp2 = tmp_path / 'imp1', tmp_path / 'pet2', tmp_path / 'imp2'
        import_job(fixture_dir / 'problem.yaml', imp1)
        export_job(imp1 / 'imported.conf', pet2)
        import_job(pet2 / 'problem.yaml', imp2)
        return imp1, pet2, imp2

    @pytest.mark.parametrize('case', list(CASES))
    def test_source_fixture_is_petab_valid(self, case):
        # The source fixtures are valid PEtab v2 (they declare their observable/noise
        # placeholders -- the import path detects placeholders by pattern, but a fixture that
        # claims to be a PEtab problem must pass petab's own validator too).
        assert _petab_validation_errors(self.CASES[case][0] / 'problem.yaml') == []

    @pytest.mark.parametrize('case', list(CASES))
    @pytest.mark.petab
    def test_reexport_is_petab_valid(self, case, tmp_path):
        # The re-exported problem passes petab's full default_validation_tasks (the external
        # oracle): the per-observable noise, the retargeted placeholders, and the per-row
        # observableParameters / noiseParameters columns are all valid PEtab v2.
        _imp1, pet2, _imp2 = self._round_trip(case, tmp_path)
        assert _petab_validation_errors(pet2 / 'problem.yaml') == []

    @pytest.mark.parametrize('case', list(CASES))
    @pytest.mark.petab
    def test_round_trip_preserves_the_fit(self, case, tmp_path, monkeypatch):
        # The end-to-end oracle: the re-imported conf scores a known trajectory identically to the
        # importer's hand-derived NLL, so the row-varying binding (per-row sigma / scale) and the
        # per-observable sigma sources survive export -> re-import unchanged.
        import types

        from pybnf import config as config_mod
        from pybnf.parse import ploop
        _fdir, model, psetd, arr, expected = self.CASES[case]
        _imp1, _pet2, imp2 = self._round_trip(case, tmp_path)
        monkeypatch.chdir(imp2)
        cfg = config_mod.Configuration(
            ploop((imp2 / 'imported.conf').read_text().splitlines(keepends=True)))
        (expname,) = cfg.exp_data[model]              # the experiment name was canonicalized
        sim = Data.from_columns(np.array(arr), ['time', 'x', 'y'], indvar='time')
        pset = [types.SimpleNamespace(name=n, value=v) for n, v in psetd.items()]
        score = cfg.obj.evaluate_multiple({model: {expname: sim}}, cfg.exp_data, pset)
        assert score == pytest.approx(expected)

    @pytest.mark.petab
    def test_per_observable_formula_sigma_round_trips(self, tmp_path):
        # scaling_v2: a per-observable FormulaSigma (the y column) coexisting with a per-observable
        # constant (the obs_sx measurement-model column) -- the per-observable gate the export
        # lifts. Each column carries its own noiseFormula; obs_sx's observableParameters scale was
        # substituted away at import (ADR-0044), so no measurements observableParameters column.
        _imp1, pet2, _imp2 = self._round_trip('scaling', tmp_path)
        noise = {r['observableId']: r['noiseFormula']
                 for r in _tsv_rows(pet2 / 'observables.tsv')}
        assert noise == {'obs_sx': '0.5', 'func_y': '0.05*slope + 0.1'}
        assert 'observableParameters' not in _tsv_rows(pet2 / 'measurements.tsv')[0]

    def test_row_varying_noise_emits_per_row_noise_parameters(self, tmp_path):
        # rowsigma_v2: the per-row sigma id rides the measurements noiseParameters column (the
        # binding-table sidecar back to PEtab, ADR-0045). y is a model FUNCTION, so its
        # observableId is func_y and the kept placeholder is retargeted to match it.
        _imp1, pet2, _imp2 = self._round_trip('rowsigma', tmp_path)
        obs = {r['observableId']: r for r in _tsv_rows(pet2 / 'observables.tsv')}
        assert obs['func_y']['noiseFormula'] == 'noiseParameter1_func_y'
        assert obs['func_y']['noisePlaceholders'] == 'noiseParameter1_func_y'
        rows = [r for r in _tsv_rows(pet2 / 'measurements.tsv')
                if r['observableId'] == 'func_y']
        assert [r['noiseParameters'] for r in rows] == ['sd_lo', 'sd_hi', 'sd_lo']

    @pytest.mark.petab
    def test_row_varying_observable_emits_observable_parameters(self, tmp_path):
        # obsscale_v2: the per-row scale id rides the measurements observableParameters column;
        # the measurement-model observableFormula keeps its placeholder verbatim (its id obs_y is
        # carried through, so no retarget needed).
        _imp1, pet2, _imp2 = self._round_trip('obsscale', tmp_path)
        obs = {r['observableId']: r for r in _tsv_rows(pet2 / 'observables.tsv')}
        assert obs['obs_y']['observableFormula'] == 'observableParameter1_obs_y * y'
        rows = [r for r in _tsv_rows(pet2 / 'measurements.tsv')
                if r['observableId'] == 'obs_y']
        assert [r['observableParameters'] for r in rows] == ['s_lo', 's_hi', 's_lo']


class TestExportNewNoiseShapesRoundTrip:
    """The ADR-0075 noise shapes export back to PEtab and re-import to the same fit (#502) --
    the follow-up half of the import completions the import tests (``test_petab_import.py``)
    already gate. Three fixtures, each the export peer of an import oracle:

    * ``fixedsigma_v2`` (Oliveira) -- a fixed noiseParameters id imported to ``fix_at 2``, which
      exports as an inline constant noiseFormula (the pre-existing constant arm; a regression
      guard that the completion did not disturb it);
    * ``multisigma_v2`` (Fiedler) -- a **multi-token** row-varying noiseParameters product, whose
      sidecar must re-emit BOTH ``noiseParameter${n}`` tokens per row (``s_lo;sig``) -- the
      ``_column_placeholder_series`` single-series gap this closes;
    * ``predsigma_v2`` (Raia) -- a **prediction-dependent** ``sigma = prediction_formula sd_abs +
      sd_rel*y``, which exports verbatim as a noiseFormula that re-imports as prediction_formula
      because ``y`` is a model entity (the new exporter arm).

    The oracle is fit-preserving round trip: the re-imported conf scores the same fixed
    trajectory against each fixture's hand-derived NLL (from ``test_petab_import.py``), so the
    noise source survives export -> re-import unchanged, plus the re-exported problem passes
    petab's own validator.
    """

    # case -> (fixture_dir, model, pset, sim (time, y) trajectory, expected NLL). sd differs by
    # ROW for multisigma (per-gel scale) and predsigma (sigma scales with the prediction), so a
    # dropped token / a sigma-at-the-measurement bug scores differently. Mirrors the import oracle.
    _SIM = [[0., 44.], [1., 36.5], [2., 29.]]           # residuals (1, 2, 2) vs data (43, 34.5, 27)
    _RES = np.array([1., 2., 2.])
    CASES = {
        'fixedsigma': (FIXEDSIGMA_DIR, 'fixedsigma_model',
                       {'v1': .5, 'v2': 1., 'v3': 3.},
                       float(np.sum(_RES ** 2 / (2 * 2. ** 2)))),          # fixed sigma=2, no normalizer
        'multisigma': (MULTISIGMA_DIR, 'multisigma_model',
                       {'v1': .5, 'v2': 1., 'v3': 3., 's_lo': .5, 's_hi': 1., 'sig': 2.},
                       float(np.sum(_RES ** 2 / (2 * np.array([1., 2., 1.]) ** 2)
                                    + np.log([1., 2., 1.])))),             # sigma_i = scale_i * sig
        'predsigma': (PREDSIGMA_DIR, 'predsigma_model',
                      {'v1': .5, 'v2': 1., 'v3': 3., 'sd_abs': .5, 'sd_rel': .1},
                      float(np.sum(_RES ** 2 / (2 * (0.5 + 0.1 * np.array([44., 36.5, 29.])) ** 2)
                                   + np.log(0.5 + 0.1 * np.array([44., 36.5, 29.]))))),  # sigma_i = f(y_sim_i)
    }

    def _round_trip(self, case, tmp_path):
        """import fixture -> conf1 -> export -> petab2 -> re-import -> conf2; the artifacts."""
        from pybnf.petab.import_ import import_job
        fixture_dir = self.CASES[case][0]
        imp1, pet2, imp2 = tmp_path / 'imp1', tmp_path / 'pet2', tmp_path / 'imp2'
        import_job(fixture_dir / 'problem.yaml', imp1)
        export_job(imp1 / 'imported.conf', pet2)
        import_job(pet2 / 'problem.yaml', imp2)
        return imp1, pet2, imp2

    @pytest.mark.parametrize('case', list(CASES))
    def test_source_fixture_is_petab_valid(self, case):
        assert _petab_validation_errors(self.CASES[case][0] / 'problem.yaml') == []

    @pytest.mark.parametrize('case', list(CASES))
    @pytest.mark.petab
    def test_reexport_is_petab_valid(self, case, tmp_path):
        # The re-exported problem passes petab's full default_validation_tasks (the external
        # oracle): the multi-token noiseParameters and the prediction-dependent noiseFormula are
        # valid PEtab v2.
        _imp1, pet2, _imp2 = self._round_trip(case, tmp_path)
        assert _petab_validation_errors(pet2 / 'problem.yaml') == []

    # multisigma's and predsigma's noise formulas compile through the optional petab extra;
    # fixedsigma's constant sigma does not, so it still runs where petab is absent.
    @pytest.mark.parametrize('case', [
        pytest.param(c, marks=pytest.mark.petab) if c in ('multisigma', 'predsigma') else c
        for c in CASES])
    def test_round_trip_preserves_the_fit(self, case, tmp_path, monkeypatch):
        # The end-to-end oracle: the re-imported conf scores the fixed trajectory identically to
        # the importer's hand-derived NLL, so the multi-token binding and the prediction-dependent
        # sigma source survive export -> re-import unchanged.
        import types

        from pybnf import config as config_mod
        from pybnf.parse import ploop
        _fdir, model, psetd, expected = self.CASES[case]
        _imp1, _pet2, imp2 = self._round_trip(case, tmp_path)
        monkeypatch.chdir(imp2)
        cfg = config_mod.Configuration(
            ploop((imp2 / 'imported.conf').read_text().splitlines(keepends=True)))
        (expname,) = cfg.exp_data[model]              # the experiment name was canonicalized
        sim = Data.from_columns(np.array(self._SIM), ['time', 'y'], indvar='time')
        pset = [types.SimpleNamespace(name=n, value=v) for n, v in psetd.items()]
        score = cfg.obj.evaluate_multiple({model: {expname: sim}}, cfg.exp_data, pset)
        assert score == pytest.approx(expected)

    def test_multi_token_noise_emits_both_tokens_per_row(self, tmp_path):
        # multisigma_v2: the row-varying multi-token noiseParameters product re-emits BOTH
        # noiseParameter${n} tokens per row, semicolon-joined (the sidecar single-series gap #502
        # closes). y is a model FUNCTION, so its observableId is func_y and both kept placeholders
        # are retargeted to match it.
        _imp1, pet2, _imp2 = self._round_trip('multisigma', tmp_path)
        obs = {r['observableId']: r for r in _tsv_rows(pet2 / 'observables.tsv')}
        assert obs['func_y']['noiseFormula'] == 'noiseParameter1_func_y * noiseParameter2_func_y'
        assert obs['func_y']['noisePlaceholders'] == \
            'noiseParameter1_func_y;noiseParameter2_func_y'
        rows = [r for r in _tsv_rows(pet2 / 'measurements.tsv')
                if r['observableId'] == 'func_y']
        assert [r['noiseParameters'] for r in rows] == ['s_lo;sig', 's_hi;sig', 's_lo;sig']

    @pytest.mark.petab
    def test_prediction_dependent_noise_exports_verbatim_formula(self, tmp_path):
        # predsigma_v2: the prediction-dependent sigma exports as a plain noiseFormula (the direct
        # mirror of a FormulaSigma) -- its coefficients declared estimated, the model entity y kept
        # as a model reference, no per-row noiseParameters. Re-imports as prediction_formula.
        _imp1, pet2, imp2 = self._round_trip('predsigma', tmp_path)
        obs = {r['observableId']: r for r in _tsv_rows(pet2 / 'observables.tsv')}
        assert obs['func_y']['noiseFormula'] == 'sd_abs + sd_rel*y'
        assert obs['func_y']['noisePlaceholders'] == ''
        rows = [r for r in _tsv_rows(pet2 / 'measurements.tsv')
                if r['observableId'] == 'func_y']
        assert [r['noiseParameters'] for r in rows] == ['', '', '']
        assert 'sigma = prediction_formula sd_abs + sd_rel*y' in \
            (imp2 / 'imported.conf').read_text()


# ---------------------------------------------------------------------------
# The fit's declared start point survives the export (#719). #583 made a PEtab
# nominalValue the imported fit's start_point; the reverse direction dropped it twice --
# the conf reader never looked at the start_point lines, and the writer had no
# nominalValue column -- so a round trip silently moved the fit back to a sampled draw.
# ---------------------------------------------------------------------------

def _demo_job(tmp_path, extra='', replace=None):
    """A copy of the demo job whose conf has ``extra`` appended (a start_point line).

    ``replace`` is an optional ``(old, new)`` pair applied to the conf text first, used to
    swap a positional ``uniform_var`` line for the ``parameter:`` record spelling of it.
    """
    import shutil
    job = tmp_path / 'job'
    shutil.copytree(DEMO_DIR, job)
    conf = job / DEMO_CONF.name
    text = conf.read_text()
    if replace is not None:
        old_line, new_line = replace
        assert old_line in text                  # a silent no-op would hollow out the test
        text = text.replace(old_line, new_line)
    conf.write_text(text + extra)
    return conf


class TestStartPointRoundTrip:

    # -- the writer, in isolation --------------------------------------------------

    def test_written_nominal_value_reads_back(self, tmp_path):
        # The unit the loss lived in: a row carrying a nominal must survive the TSV.
        # write_parameter_table built a four-field record and read_parameter_table found
        # no nominalValue column, so the value died between them (#719).
        fp = FreeParameter('v1', 'uniform_var', 0.0, 10.0, value=0.5)
        row = petab_parameter_row(fp)
        path = tmp_path / 'parameters.tsv'
        write_parameter_table([row], path)
        assert 'nominalValue' in path.read_text().splitlines()[0].split('\t')
        back = read_parameter_table(path)[0]
        assert back == row                       # the whole row, not just the nominal
        assert free_parameter_from_row(back).value == 0.5

    def test_no_nominal_writes_the_required_column_blank(self, tmp_path):
        # PEtab 2.0 requires the nominalValue column, and libpetab-python refuses a table
        # without it from 0.11.0 (#1083). A row with no declared start writes an empty
        # cell, which the spec allows for an estimated parameter. The expected text is the
        # spec's five required columns in the writer's order, written out by hand.
        row = petab_parameter_row(FreeParameter('v1', 'uniform_var', 0.0, 10.0))
        path = tmp_path / 'parameters.tsv'
        write_parameter_table([row], path)
        assert path.read_text() == ('parameterId\testimate\tlowerBound\tupperBound\tnominalValue\n'
                                    'v1\ttrue\t0\t10\t\n')
        assert read_parameter_table(path)[0].nominal_value is None

    def test_partial_nominals_write_blank_cells(self, tmp_path):
        # A start point is partial by design (ADR-0117): declaring one parameter's start
        # must not invent a nominal for the others. The column is always written (PEtab 2.0
        # requires it, #1083), and the rows that do not carry one write an empty cell,
        # which reads back None.
        rows = [PetabParameterRow('a', True, 0., 10., nominal_value=None),
                PetabParameterRow('b', True, 0., 10., nominal_value=4.),
                PetabParameterRow('c', True, 0., 10., nominal_value=None)]
        path = tmp_path / 'parameters.tsv'
        write_parameter_table(rows, path)
        assert [r.nominal_value for r in read_parameter_table(path)] == [None, 4.0, None]

    def test_nominal_and_prior_columns_coexist(self, tmp_path):
        # nominalValue with the optional prior pair: nominalValue precedes the prior pair
        # (PEtab v2's own column order), and neither displaces the other's cells.
        fp = FreeParameter('k', 'loguniform_var', 1e-3, 1e3, value=1.0)
        path = tmp_path / 'parameters.tsv'
        write_parameter_table([petab_parameter_row(fp)], path)
        header = path.read_text().splitlines()[0].split('\t')
        assert header == ['parameterId', 'estimate', 'lowerBound', 'upperBound',
                          'nominalValue', 'priorDistribution', 'priorParameters']
        (back,) = read_parameter_table(path)
        assert (back.nominal_value, back.prior_distribution) == (1.0, 'log-uniform')
        assert back.prior_parameters == pytest.approx((1e-3, 1e3))

    # -- the conf reader ------------------------------------------------------------

    def test_conf_start_point_becomes_a_nominal_value(self, tmp_path):
        # The plain "publish my job as PEtab" path: a native conf's start_point line is the
        # fit's declared start, and it exports as that parameter's nominalValue. The
        # parameters it says nothing about keep an empty cell.
        export_job(_demo_job(tmp_path, '\nstart_point = v1 0.7\n'), tmp_path / 'out')
        nominal = {r['parameterId']: r['nominalValue']
                   for r in _tsv_rows(tmp_path / 'out' / 'parameters.tsv')}
        assert nominal == {'v1': '0.7', 'v2': '', 'v3': ''}

    def test_conf_without_a_start_point_writes_a_blank_nominal_column(self, tmp_path):
        # The demo conf declares no start, so every row's nominalValue cell is empty; the
        # column itself is still written, because PEtab 2.0 requires it (#1083).
        export_job(DEMO_CONF, tmp_path / 'out')
        rows = _tsv_rows(tmp_path / 'out' / 'parameters.tsv')
        assert rows and all(r['nominalValue'] == '' for r in rows)

    def test_out_of_box_start_point_is_refused(self, tmp_path):
        # PEtab cannot express a nominalValue outside the row's own bounds either -- the
        # importer refuses exactly that on the way back in. Refused as a PybnfError, not the
        # bare OutOfBoundsException, which pybnf.main reports as "an unknown error" (#583).
        with pytest.raises(PybnfError, match='out of bounds'):
            export_job(_demo_job(tmp_path, '\nstart_point = v1 42\n'), tmp_path / 'out')

    def test_start_point_for_an_undeclared_parameter_is_refused(self, tmp_path):
        # Silently dropping it is the failure this path exists to remove; config.py refuses
        # the same line when the job is run.
        with pytest.raises(PybnfError, match='unknown parameter'):
            export_job(_demo_job(tmp_path, '\nstart_point = nope 1\n'), tmp_path / 'out')

    def test_partial_nominal_problem_is_petab_valid(self, tmp_path):
        # The external oracle on the shape the fixtures never produce: an estimated row with
        # a blank nominalValue beside rows that carry one.
        pytest.importorskip('petab.v2')
        export_job(_demo_job(tmp_path, '\nstart_point = v1 0.7\n'), tmp_path / 'out')
        assert _petab_validation_errors(tmp_path / 'out' / 'problem.yaml') == []

    # -- the full round trip, the harm as reported ----------------------------------

    def test_petab_nominal_survives_import_export_reimport(self, tmp_path):
        # fixedsigma_v2 ships nominalValue 0.5/1/3. The first import turns them into
        # start_point lines (#583); before #719 the export dropped them and the second
        # import produced a conf with none, so the fit began from a sampled draw instead of
        # the point the published problem states -- with no warning and no error.
        from pybnf.petab.import_ import import_job
        imp1, pet2, imp2 = tmp_path / 'imp1', tmp_path / 'pet2', tmp_path / 'imp2'
        import_job(FIXEDSIGMA_DIR / 'problem.yaml', imp1)
        export_job(imp1 / 'imported.conf', pet2)
        import_job(pet2 / 'problem.yaml', imp2)

        nominal = {r['parameterId']: r['nominalValue']
                   for r in _tsv_rows(pet2 / 'parameters.tsv')}
        assert nominal == {'v1': '0.5', 'v2': '1', 'v3': '3'}

        def starts(conf):
            return sorted(line.strip() for line in conf.read_text().splitlines()
                          if line.startswith('start_point'))
        assert starts(imp2 / 'imported.conf') == starts(imp1 / 'imported.conf')
        assert starts(imp2 / 'imported.conf') == [
            'start_point = v1 0.5', 'start_point = v2 1', 'start_point = v3 3']

    def test_reimported_conf_starts_the_fit_at_the_published_point(self, tmp_path, monkeypatch):
        # The user-visible fact behind the tsv cells: the twice-round-tripped conf loads to a
        # Configuration whose resolved start point is the published one. Configuration is the
        # consumer every start-point optimizer reads (ADR-0117), so this is the end of the chain.
        from pybnf import config as config_mod
        from pybnf.parse import ploop
        from pybnf.petab.import_ import import_job
        imp1, pet2, imp2 = tmp_path / 'imp1', tmp_path / 'pet2', tmp_path / 'imp2'
        import_job(FIXEDSIGMA_DIR / 'problem.yaml', imp1)
        export_job(imp1 / 'imported.conf', pet2)
        import_job(pet2 / 'problem.yaml', imp2)
        monkeypatch.chdir(imp2)
        cfg = config_mod.Configuration(
            ploop((imp2 / 'imported.conf').read_text().splitlines(keepends=True)))
        assert cfg.start_point == {'v1': 0.5, 'v2': 1.0, 'v3': 3.0}



# ---------------------------------------------------------------------------
# The edition-2 `parameter:` record is a free-parameter declaration the exporter reads
# (#733). It used to match no branch of the `(keyword, name)` filter, so it was skipped
# rather than refused and the whole parameter vanished from the exported problem -- taking
# every TRUNCATED prior with it, since a record is the only grammar carrying lower/upper
# and is exactly what the importer emits for one (ADR-0020/0043/0047).
# ---------------------------------------------------------------------------

_V1_VAR = 'uniform_var = v1 0 10'


class TestExportParameterRecord:

    def test_record_exports_the_same_row_as_the_positional_line(self, tmp_path):
        # The two-adapter proof on the declaration grammars: one parameter written both
        # ways must reach PEtab as the same row. Before #733 the record's row was simply
        # absent from the table, with no warning and no exception.
        export_job(DEMO_CONF, tmp_path / 'positional')
        export_job(_demo_job(tmp_path, replace=(
            _V1_VAR, 'parameter: v1, prior: uniform, lower: 0, upper: 10')),
            tmp_path / 'record')
        assert (tmp_path / 'record' / 'parameters.tsv').read_text() == \
            (tmp_path / 'positional' / 'parameters.tsv').read_text()

    def test_record_only_conf_exports_every_parameter(self, tmp_path):
        # A conf written entirely on the edition-2 surface used to export nothing at all:
        # every record was skipped, so `free_params` came back empty and the user got
        # "No exportable free parameters found", naming only the *_var keywords -- pointing
        # away from the syntax the edition-2 docs teach.
        conf = _demo_job(tmp_path, replace=(
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10',
            'parameter: v1, prior: uniform, lower: 0, upper: 10\n'
            'parameter: v2, prior: uniform, lower: 0, upper: 10\n'
            'parameter: v3, prior: uniform, lower: 0, upper: 10'))
        export_job(conf, tmp_path / 'out')
        rows = _tsv_rows(tmp_path / 'out' / 'parameters.tsv')
        assert {r['parameterId'] for r in rows} == {'v1', 'v2', 'v3'}
        assert all((r['lowerBound'], r['upperBound']) == ('0', '10') for r in rows)

    def test_records_and_var_lines_keep_declaration_order(self, tmp_path):
        # The two spellings may be mixed, and the table follows the conf's own order --
        # the record is read in the same pass, not appended after.
        conf = _demo_job(tmp_path, replace=(
            'uniform_var = v2 0 10',
            'parameter: v2, prior: uniform, lower: 0, upper: 10'))
        export_job(conf, tmp_path / 'out')
        assert [r['parameterId'] for r in _tsv_rows(tmp_path / 'out' / 'parameters.tsv')] == \
            ['v1', 'v2', 'v3']

    # -- truncated priors, the shape only a record can carry -------------------------

    def test_truncated_priors_survive_import_export_reimport(self, tmp_path):
        # The tutorial's own PEtab priors problem: kon (log-normal), koff (gamma) and R0
        # (normal) all carry finite bounds that TRUNCATE an unbounded family, so the
        # importer writes each as a `parameter:` record. Before #733 the export kept only
        # L0 -- the one plain uniform_var -- and silently dropped the other three, which is
        # three quarters of a published problem.
        from pybnf.petab.import_ import import_job
        imp1, pet2, imp2 = tmp_path / 'imp1', tmp_path / 'pet2', tmp_path / 'imp2'
        import_job(PRIORS_DIR / 'problem.yaml', imp1)
        export_job(imp1 / 'imported.conf', pet2)
        import_job(pet2 / 'problem.yaml', imp2)

        rows = {r['parameterId']: r for r in _tsv_rows(pet2 / 'parameters.tsv')}
        assert set(rows) == {'kon', 'koff', 'R0', 'L0'}
        assert rows['R0']['priorDistribution'] == 'normal'
        assert (rows['R0']['lowerBound'], rows['R0']['upperBound']) == ('1', '100')
        assert rows['koff']['priorDistribution'] == 'gamma'
        assert rows['L0']['priorDistribution'] == ''       # a plain box needs no prior

        # and the declarations come back identical, record grammar included
        def declarations(conf):
            return [line.strip() for line in conf.read_text().splitlines()
                    if line.startswith(('parameter:', 'uniform_var', 'loguniform_var'))]
        assert declarations(imp2 / 'imported.conf') == declarations(imp1 / 'imported.conf')
        assert sum(d.startswith('parameter:') for d in declarations(imp1 / 'imported.conf')) == 3

    def test_reexported_truncated_prior_problem_is_petab_valid(self, tmp_path):
        # The external oracle on a shape the exporter could not previously emit at all.
        pytest.importorskip('petab.v2')
        from pybnf.petab.import_ import import_job
        import_job(PRIORS_DIR / 'problem.yaml', tmp_path / 'imp1')
        export_job(tmp_path / 'imp1' / 'imported.conf', tmp_path / 'pet2')
        # the count first: a table that dropped three of the four parameters is still
        # perfectly valid PEtab, so validity alone is not the guard here
        assert len(_tsv_rows(tmp_path / 'pet2' / 'parameters.tsv')) == 4
        assert _petab_validation_errors(tmp_path / 'pet2' / 'problem.yaml') == []

    def test_half_bounded_truncation_writes_an_explicit_infinity(self, tmp_path):
        # ADR-0047: one finite wall and an open side, the ub->inf limit of the two-sided
        # fold. It reaches PEtab as a finite lowerBound and an infinite upperBound.
        export_job(_demo_job(tmp_path, replace=(
            _V1_VAR, 'parameter: v1, prior: normal, mean: 1, sd: 2, lower: 0, upper: inf')),
            tmp_path / 'out')
        row = {r['parameterId']: r for r in _tsv_rows(tmp_path / 'out' / 'parameters.tsv')}['v1']
        assert (row['lowerBound'], row['upperBound']) == ('0', 'inf')
        assert (row['priorDistribution'], row['priorParameters']) == ('normal', '1;2')

    # -- the start point, through the record spelling (#719) --------------------------

    def test_record_initial_value_becomes_a_nominal_value(self, tmp_path):
        # initial_value: is the record's spelling of the start point, so it lands in the
        # same nominalValue cell a `start_point` line does.
        export_job(_demo_job(tmp_path, replace=(
            _V1_VAR,
            'parameter: v1, prior: uniform, lower: 0, upper: 10, initial_value: 0.7')),
            tmp_path / 'out')
        nominal = {r['parameterId']: r['nominalValue']
                   for r in _tsv_rows(tmp_path / 'out' / 'parameters.tsv')}
        assert nominal == {'v1': '0.7', 'v2': '', 'v3': ''}

    def test_agreeing_start_point_spellings_are_accepted(self, tmp_path):
        # Both spellings for one parameter is fine when they say the same thing -- a record
        # naming its own start plus a start_point line restating it (ADR-0117).
        export_job(_demo_job(
            tmp_path, extra='\nstart_point = v1 0.7\n', replace=(
                _V1_VAR,
                'parameter: v1, prior: uniform, lower: 0, upper: 10, initial_value: 0.7')),
            tmp_path / 'out')
        row = {r['parameterId']: r for r in _tsv_rows(tmp_path / 'out' / 'parameters.tsv')}
        assert row['v1']['nominalValue'] == '0.7'

    def test_contradictory_start_point_spellings_are_refused(self, tmp_path):
        # Disagreement has no defensible winner, so it is refused rather than resolved --
        # the rule Configuration._load_start_point applies when the job is run.
        conf = _demo_job(tmp_path, extra='\nstart_point = v1 0.9\n', replace=(
            _V1_VAR,
            'parameter: v1, prior: uniform, lower: 0, upper: 10, initial_value: 0.7'))
        with pytest.raises(PybnfError, match='contradictory start point'):
            export_job(conf, tmp_path / 'out')

    def test_out_of_box_initial_value_is_refused(self, tmp_path):
        # As a PybnfError, not the bare OutOfBoundsException the FreeParameter constructor
        # raises -- which pybnf.main reports as "an unknown error ... please report this
        # bug" on a config the user wrote (#583).
        conf = _demo_job(tmp_path, replace=(
            _V1_VAR,
            'parameter: v1, prior: uniform, lower: 0, upper: 10, initial_value: 42'))
        with pytest.raises(PybnfError, match='out of bounds'):
            export_job(conf, tmp_path / 'out')

    # -- the boundaries a record reaches by a different spelling ----------------------

    def test_no_prior_record_is_refused(self, tmp_path):
        # A record with no prior and no box is the edition-2 spelling of `var` -- a flat
        # improper prior, which is not a PEtab probability family. Refused in code, which
        # is the exporter's contract for everything it cannot write.
        conf = _demo_job(tmp_path, replace=(_V1_VAR, 'parameter: v1, initial_value: 3'))
        with pytest.raises(NotImplementedError, match='no-prior point start'):
            export_job(conf, tmp_path / 'out')

    @pytest.mark.parametrize('record,built', [
        ('parameter: v1, prior: normal, parameter_scale: ln, mean: 0, sd: 1',
         'lnnormal_var'),                        # PEtab has no natural-log sampling scale
        ('parameter: v1, prior: student_t, df: 3, location: 1, scale: 2',
         'student_t_var'),                       # no three-parameter PEtab family
        ('parameter: v1, prior: cauchy, parameter_scale: log10, location: 0, scale: 1',
         'logcauchy_var'),                       # PEtab defines no log- form for cauchy
    ])
    def test_petab_inexpressible_record_prior_is_refused(self, tmp_path, record, built):
        # A record resolves to an ordinary *_var keyword, so it meets the same boundary the
        # positional line does -- and the message names the keyword it actually built.
        conf = _demo_job(tmp_path, replace=(_V1_VAR, record))
        with pytest.raises(NotImplementedError, match=built):
            export_job(conf, tmp_path / 'out')


# ---------------------------------------------------------------------------
# Chunk 5a: the exporter reads the new-era data surface (model: / experiment: / data: /
# observable:) as transcription, not the legacy linkage (ADR-0028). The demo twin
# (TestExportDemo, DEMO_CONF) already exercises a wildtype time course end-to-end through
# the full oracle; these tests cover the new behaviours: replicates, the observable:
# override, and the parameter-scan deferral (#426). Conditioned experiments are Chunk 5b.
# ---------------------------------------------------------------------------

class TestExportNewEra:

    def _src(self, tmp_path_factory, name='newera'):
        import shutil
        src = tmp_path_factory.mktemp(name)
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)
        shutil.copy(DEMO_DIR / 'par1.exp', src / 'par1.exp')
        return src

    _HEAD = ('edition = 2\njob_type = de\nobjective = chi_sq\n'
             f'model: {DEMO_MODEL}\n')
    _PARAMS = ('uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
               'uniform_var = v3 0 10\n')

    def test_replicates_become_repeated_measurement_rows(self, tmp_path_factory):
        src = self._src(tmp_path_factory, 'reps')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: par1, data: par1.exp, par1.exp\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        data = Data(file_name=str(DEMO_DIR / 'par1.exp'))
        rows = _tsv_rows(out / 'measurements.tsv')
        # Two identical replicate files -> twice the single-file rows (n times x {x, y}).
        assert len(rows) == data.data.shape[0] * 2 * 2
        assert all(r['experimentId'] == '' for r in rows)   # wildtype, M empty
        _assert_petab_clean(out)

    def test_observable_override_remaps_a_renamed_column(self, tmp_path_factory):
        src = self._src(tmp_path_factory, 'obsoverride')
        # The data's x column is headed 'x_meas'; observable: x, column: x_meas rewires it
        # (and its _SD companion) so it classifies as the model observable obs_x.
        (src / 'renamed.exp').write_text(
            '# time x_meas y x_meas_SD y_SD\n'
            '0\t-10\t43\t1\t1\n1\t-9\t34.5\t1\t1\n2\t-8\t27\t1\t1\n')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: par1, data: renamed.exp\n'
            'observable: x, column: x_meas\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        ids = {r['observableId'] for r in _tsv_rows(out / 'observables.tsv')}
        assert ids == {'obs_x', 'func_y'}    # x_meas classified as obs_x after the rename
        _assert_petab_clean(out)

    def test_missing_observable_override_column_raises(self, tmp_path_factory):
        from pybnf.printing import PybnfError
        src = self._src(tmp_path_factory, 'obsmiss')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: par1, data: par1.exp\n'
            'observable: x, column: nope\n' + self._PARAMS)
        with pytest.raises(PybnfError, match='nope'):
            export_job(src / 'job.conf', src / 'out')

    def test_undefined_referenced_condition_raises(self, tmp_path_factory):
        from pybnf.printing import PybnfError
        src = self._src(tmp_path_factory, 'undefcond')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: par1, condition: nope, data: par1.exp\n'
            + self._PARAMS)
        with pytest.raises(PybnfError, match='nope'):
            export_job(src / 'job.conf', src / 'out')


# ---------------------------------------------------------------------------
# ADR-0046: a dose-response (parameter_scan) experiment -> N steady-state Conditions +
# Experiments measured at time=inf (the dual of the time-course export).
# ---------------------------------------------------------------------------

# A tiny birth-death model whose swept parameter L (a dose) and fitted parameter kd are
# both model parameters; the observable resp is a model observable. The export only reads
# the model's entity surface (params / observables), so the steady-state physics is inert
# here -- it is the round-trip recovery test that exercises the actual KINSOL scan.
_DR_MODEL = """begin model
begin parameters
  L   1.0
  kd  5.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules  resp  A()
end observables
begin reaction rules
  birth: 0 -> A()    L
  death: A() -> 0    kd
end reaction rules
end model
"""


def _dr_birth_death(values, time):
    """The closed-form ``resp`` of the birth-death model from ``resp(0) = 0``:
    ``L/kd * (1 - exp(-kd t))``, and the steady state ``L/kd`` at ``t = inf``."""
    steady = values['L'] / values['kd']
    return steady if np.isinf(time) else steady * (1.0 - np.exp(-values['kd'] * time))


class TestExportDoseResponse:

    def _src(self, tmp_path_factory, name='dr'):
        src = tmp_path_factory.mktemp(name)
        (src / 'dr.bngl').write_text(_DR_MODEL)
        (src / 'dose.exp').write_text('# L resp\n1\t0.5\n2\t1\n5\t2.5\n')
        return src

    _HEAD = 'edition = 2\njob_type = de\nobjective = sos\nmodel: dr.bngl\n'
    _PARAMS = 'uniform_var = kd 0.1 10\n'

    def test_steady_state_scan_exports_conditions_and_inf_measurements(self, tmp_path_factory):
        # No t_end: => steady state. Each dose row -> a Condition setting L + an Experiment;
        # the observable column -> measurements at time=inf (PEtab's steady-state convention).
        src = self._src(tmp_path_factory, 'drss')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, data: dose.exp\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)

        conds = _tsv_rows(out / 'conditions.tsv')
        assert [(c['conditionId'], c['targetId'], c['targetValue']) for c in conds] == [
            ('cond_dr_0', 'L', '1'), ('cond_dr_1', 'L', '2'), ('cond_dr_2', 'L', '5')]
        exps = _tsv_rows(out / 'experiments.tsv')
        assert [e['experimentId'] for e in exps] == ['dr_0', 'dr_1', 'dr_2']
        assert [e['conditionId'] for e in exps] == ['cond_dr_0', 'cond_dr_1', 'cond_dr_2']

        meas = _tsv_rows(out / 'measurements.tsv')
        assert all(m['time'] == 'inf' for m in meas)          # steady state => time=inf
        assert {m['observableId'] for m in meas} == {'obs_resp'}
        assert [(m['experimentId'], m['measurement']) for m in meas] == [
            ('dr_0', '0.5'), ('dr_1', '1'), ('dr_2', '2.5')]
        # The swept-axis column L is the scan axis -- never a measurement.
        assert 'obs_L' not in {m['observableId'] for m in meas}
        _assert_petab_clean(out)

    def test_fixed_endpoint_scan_uses_finite_measurement_time(self, tmp_path_factory):
        # An explicit t_end: makes it a fixed-endpoint scan -> a finite measurement time.
        src = self._src(tmp_path_factory, 'drfixed')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, type: parameter_scan, t_end: 500, data: dose.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        meas = _tsv_rows(out / 'measurements.tsv')
        assert all(m['time'] == '500' for m in meas)
        _assert_petab_clean(out)

    def test_scan_with_named_condition_raises(self, tmp_path_factory):
        # A dose-response already makes each dose its own condition; combining it with a
        # named condition has no export route (ADR-0046).
        src = self._src(tmp_path_factory, 'drcond')
        (src / 'job.conf').write_text(
            self._HEAD + 'condition: c, perturbations: kd * 2\n'
            'experiment: dr, type: parameter_scan, condition: c, data: dose.exp\n'
            + self._PARAMS)
        with pytest.raises(NotImplementedError, match='dose'):
            export_job(src / 'job.conf', src / 'out')

    # -- #892: a fit-and-perturbed parameter is re-pinned in every dose condition -------------
    # A condition elsewhere in the job perturbs the fit parameter kd, so kd joins the surrogate
    # set M (ADR-0027): parameters.tsv carries kd__REF and the model's kd is a pure condition
    # target. Every dose condition must therefore set kd = kd__REF; without it PEtab simulates
    # every dose at the model file's kd = 5, whatever the estimate. tc.exp is 1 - exp(-t), the
    # `slow` condition at kd = 2 * 0.5; the doses are measured at kd = 2.
    _TC_SLOW = ('# time resp\n0\t0\n0.5\t0.393469340287\n1\t0.632120558829\n'
                '2\t0.864664716763\n4\t0.981684361111\n8\t0.999664537372\n')
    _SLOW = 'condition: slow, perturbations: kd * 0.5\nexperiment: tc, condition: slow, data: tc.exp\n'

    def _export_with_slow_condition(self, tmp_path_factory, name, dose_line, dose_exp):
        src = self._src(tmp_path_factory, name)
        (src / 'tc.exp').write_text(self._TC_SLOW)
        (src / 'dose.exp').write_text(dose_exp)
        (src / 'job.conf').write_text(self._HEAD + self._SLOW + dose_line + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        return out

    def test_fit_and_perturbed_parameter_is_re_pinned_in_every_dose_condition(
            self, tmp_path_factory):
        out = self._export_with_slow_condition(
            tmp_path_factory, 'dr_repin', 'experiment: dr, data: dose.exp\n',
            '# L resp\n1\t0.5\n2\t1\n5\t2.5\n')
        assert {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')} == {'kd__REF'}
        conds = [(c['conditionId'], c['targetId'], c['targetValue'])
                 for c in _tsv_rows(out / 'conditions.tsv')]
        assert conds == [
            ('cond_slow', 'kd', 'kd__REF * 0.5'),
            ('cond_dr_0', 'L', '1'), ('cond_dr_0', 'kd', 'kd__REF'),
            ('cond_dr_1', 'L', '2'), ('cond_dr_1', 'kd', 'kd__REF'),
            ('cond_dr_2', 'L', '5'), ('cond_dr_2', 'kd', 'kd__REF')]
        _assert_petab_clean(out)

    @pytest.mark.parametrize('dose_line, dose_exp', [
        # steady state: resp = L/kd = L/2
        ('experiment: dr, data: dose.exp\n', '# L resp\n1\t0.5\n2\t1\n5\t2.5\n'),
        # fixed endpoint t = 0.5: resp = L/2 * (1 - exp(-1))
        ('experiment: dr, type: parameter_scan, t_end: 0.5, data: dose.exp\n',
         '# L resp\n1\t0.316060279414\n2\t0.632120558829\n5\t1.580301397071\n'),
    ], ids=['steady_state', 'fixed_endpoint'])
    def test_exported_doses_are_simulated_at_the_estimate(
            self, tmp_path_factory, dose_line, dose_exp):
        # The oracle: evaluate the exported tables by hand under PEtab v2 semantics with the
        # closed-form solution. At kd__REF = 2 every point fits (PyBNF's own fit of this job
        # reaches ~1e-14 at kd = 2, #892). Before the fix the dose conditions left kd at the
        # model's 5, so the dose residual stayed large at every kd__REF (1.35 here).
        out = self._export_with_slow_condition(tmp_path_factory, 'dr_oracle', dose_line, dose_exp)
        assert _half_sse_by_hand(out, {'kd__REF': 2.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) == pytest.approx(0.0, abs=1e-18)
        # ...and the dose data now inform kd__REF: away from 2 they no longer fit.
        assert _half_sse_by_hand(out, {'kd__REF': 4.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) > 0.1

    def test_a_preequilibration_perturbation_also_re_pins_the_dose_conditions(
            self, tmp_path_factory):
        # M is problem-wide: a fit parameter perturbed only by a pre-equilibration condition joins
        # it too (#443), so the dose conditions pin it as well. (dr is declared first: the fitter
        # leaks a pre-equilibration setParameter into experiments declared after it, #830.)
        src = self._src(tmp_path_factory, 'dr_pe_repin')
        (src / 'relax.exp').write_text('# time resp\n0\t10\n1\t5\n')
        (src / 'job.conf').write_text(
            self._HEAD + 'condition: pre, perturbations: kd = 0.1\n'
            'experiment: dr, data: dose.exp\n'
            'experiment: relax, preequilibrate: pre, data: relax.exp\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        conds = {(c['conditionId'], c['targetId'], c['targetValue'])
                 for c in _tsv_rows(out / 'conditions.tsv')}
        assert {('cond_dr_0', 'kd', 'kd__REF'), ('cond_dr_1', 'kd', 'kd__REF'),
                ('cond_dr_2', 'kd', 'kd__REF')} <= conds
        _assert_petab_clean(out)

    # -- #956: a scan over a fit parameter ---------------------------------------------------
    # The dose conditions set the swept parameter, so a fit swept parameter is a condition target
    # and joins M: the parameter table carries L__REF and every other simulation pins L = L__REF.
    # Before #956 the export listed L as estimated AND as the target of every dose condition, a
    # problem PEtab refuses. tc.exp is resp = L/kd (1 - exp(-kd t)) at L = 2, kd = 2, i.e.
    # 1 - exp(-2 t); the doses are measured at kd = 2 (resp = L/2).
    _TC_L2 = ('# time resp\n0\t0\n0.5\t0.632120558829\n1\t0.864664716763\n'
              '2\t0.981684361111\n')
    _FIT_L = 'uniform_var = L 0.1 10\n'

    def test_a_scan_over_a_fit_parameter_beside_a_time_course_exports_its_surrogate(
            self, tmp_path_factory):
        src = self._src(tmp_path_factory, 'dr_fit_swept')
        (src / 'tc.exp').write_text(self._TC_L2)
        # tc is declared first: the fitter leaks a scan's setParameter into later experiments
        # (#830).
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: tc, data: tc.exp\nexperiment: dr, data: dose.exp\n'
            + self._PARAMS + self._FIT_L)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')} == {'kd', 'L__REF'}
        conds = [(c['conditionId'], c['targetId'], c['targetValue'])
                 for c in _tsv_rows(out / 'conditions.tsv')]
        # The time course runs at the estimate; each dose sets L and pins nothing else (M = {L}).
        assert conds == [('cond_wildtype', 'L', 'L__REF'), ('cond_dr_0', 'L', '1'),
                         ('cond_dr_1', 'L', '2'), ('cond_dr_2', 'L', '5')]
        _assert_petab_clean(out)
        assert _parameters_libpetab_leaves_out(out) == set()
        # The oracle by hand: at L__REF = 2, kd = 2 every point fits (to the 12 digits of tc.exp:
        # 4 residuals of at most 5e-13 give a half-SSE below 1e-24) ...
        assert _half_sse_by_hand(out, {'L__REF': 2.0, 'kd': 2.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) == pytest.approx(0.0, abs=1e-20)
        # ... and the time course informs L__REF: at L__REF = 4 it is twice the data.
        assert _half_sse_by_hand(out, {'L__REF': 4.0, 'kd': 2.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) > 0.5

    @pytest.mark.parametrize('lines, setters', [
        # The scan is the only experiment: no simulation runs at the fitted L.
        ('experiment: dr, data: dose.exp\n' + 'uniform_var = L 0.1 10\n',
         "experiment 'dr' scans it"),
        # A condition sets L to a number in the only other experiment.
        ('condition: hi, perturbations: L = 3\nexperiment: tc, condition: hi, data: tc.exp\n'
         'experiment: dr, data: dose.exp\nuniform_var = L 0.1 10\n',
         "condition 'hi' sets it; experiment 'dr' scans it"),
        # Every experiment applies a condition that sets kd to a number.
        ('condition: lo, perturbations: kd = 1\ncondition: hi, perturbations: kd = 3\n'
         'experiment: t1, condition: lo, data: tc.exp\n'
         'experiment: t2, condition: hi, data: tc.exp\n',
         "condition 'lo' sets it; condition 'hi' sets it"),
        # A pre-equilibration sets L, then the scan sets it again: the estimate is never used.
        ('condition: eq, perturbations: L = 3\n'
         'experiment: scan, preequilibrate: eq, type: parameter_scan, data: dose.exp\n'
         'uniform_var = L 0.1 10\n',
         "experiment 'scan' scans it; condition 'eq' sets it"),
    ], ids=['scan_only', 'scan_and_absolute_condition', 'absolute_conditions_only',
            'preequilibration_then_scan'])
    def test_a_fit_parameter_no_simulation_runs_at_is_refused(
            self, tmp_path_factory, lines, setters):
        src = self._src(tmp_path_factory, 'dr_unused_fit')
        (src / 'tc.exp').write_text(self._TC_L2)
        (src / 'job.conf').write_text(self._HEAD + lines + self._PARAMS)
        with pytest.raises(PybnfError) as info:
            export_job(src / 'job.conf', src / 'out')
        message = str(info.value)
        p = 'kd' if 'kd =' in lines else 'L'
        assert f"Fit parameter(s) ['{p}'] cannot be exported" in message
        assert f'({setters})' in message
        assert f"'{p}__REF'" in message and f"Fix '{p}'" in message
        assert not (src / 'out').exists() or not any((src / 'out').iterdir())

    def test_an_absolute_condition_beside_a_wildtype_experiment_still_exports(
            self, tmp_path_factory):
        # The control: one experiment runs at the estimate, so kd__REF has a use.
        src = self._src(tmp_path_factory, 'dr_abs_wt')
        (src / 'tc.exp').write_text(self._TC_L2)
        (src / 'job.conf').write_text(
            self._HEAD + 'condition: hi, perturbations: kd = 3\n'
            'experiment: wt, data: tc.exp\nexperiment: ko, condition: hi, data: tc.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')} == {'kd__REF'}
        assert _parameters_libpetab_leaves_out(out) == set()

    def test_a_dose_response_on_a_second_model_is_re_pinned_and_keyed_by_dose(
            self, tmp_path_factory):
        # Multi-model sibling (ADR-0041): the condition perturbs kd on model a, and the
        # dose-response on model b re-pins the shared fit parameter kd (a PEtab condition is
        # model-agnostic, and a free parameter binds across every model). Its replicate rows,
        # stamped with modelId b, are keyed by their own doses (#895).
        src = self._src(tmp_path_factory, 'dr_mm')
        (src / 'b.bngl').write_text(_DR_MODEL.replace('resp', 'resp_b'))
        (src / 'tc.exp').write_text(self._TC_SLOW)
        rep1, rep2 = '# L resp_b\n1\t0.5\n2\t1\n', '# L resp_b\n2\t1.1\n1\t0.45\n'
        (src / 'rep1.exp').write_text(rep1)
        (src / 'rep2.exp').write_text(rep2)
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = sos\nmodel: dr.bngl\nmodel: b.bngl\n'
            'condition: slow, model: dr.bngl, perturbations: kd * 0.5\n'
            'experiment: tc, model: dr.bngl, condition: slow, data: tc.exp\n'
            'experiment: dose, model: b.bngl, data: rep1.exp, rep2.exp\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        conds = [(c['conditionId'], c['targetId'], c['targetValue'])
                 for c in _tsv_rows(out / 'conditions.tsv')]
        assert conds[1:] == [('cond_dose_0', 'L', '1'), ('cond_dose_0', 'kd', 'kd__REF'),
                             ('cond_dose_1', 'L', '2'), ('cond_dose_1', 'kd', 'kd__REF')]
        meas = [(m['experimentId'], m['modelId'], m['measurement'])
                for m in _tsv_rows(out / 'measurements.tsv') if m['experimentId'] != 'tc']
        assert meas == [('dose_0', 'b', '0.5'), ('dose_1', 'b', '1'),
                        ('dose_1', 'b', '1.1'), ('dose_0', 'b', '0.45')]
        assert _petab_multimodel_validation_errors(out / 'problem.yaml') == []

    # -- #895: each replicate row is tagged with the experiment of its own dose ---------------
    # The fitter stacks the replicates, scans the sorted union of their doses and pairs each data
    # row with the simulation at the row's own dose. The export must do the same, not pair a
    # later file's rows with the first file's doses by position.
    _REP1 = '# L resp\n1\t0.5\n2\t1\n5\t2.5\n'

    @pytest.mark.parametrize('dose_line', [
        'experiment: dr, data: rep1.exp, rep2.exp\n',
        'experiment: dr, type: parameter_scan, t_end: 500, data: rep1.exp, rep2.exp\n',
    ], ids=['steady_state', 'fixed_endpoint'])
    @pytest.mark.parametrize('rep2, doses, expected', [
        # The same doses in descending order. PyBNF's own check job scores this at kd = 2 as
        # 0.01125 = 1/2 [(2.6-2.5)^2 + (1.1-1)^2 + (0.45-0.5)^2]; paired by position it was 4.31125.
        ('# L resp\n5\t2.6\n2\t1.1\n1\t0.45\n', ['1', '2', '5'], 0.01125),
        # A failed well: L = 1 missing. PyBNF scores 0.01; paired by position it was 1.46.
        ('# L resp\n2\t1.1\n5\t2.6\n', ['1', '2', '5'], 0.01),
        # An extra dose L = 10 (an IndexError before the fix): 1/2 [0.05^2 + 0.1^2 + 0.1^2 + 0.2^2].
        ('# L resp\n1\t0.45\n2\t1.1\n5\t2.6\n10\t5.2\n', ['1', '2', '5', '10'], 0.03125),
    ], ids=['reordered', 'missing_dose', 'extra_dose'])
    def test_replicate_rows_are_keyed_to_their_own_dose(
            self, tmp_path_factory, dose_line, rep2, doses, expected):
        src = self._src(tmp_path_factory, 'dr_reps')
        (src / 'rep1.exp').write_text(self._REP1)
        (src / 'rep2.exp').write_text(rep2)
        (src / 'job.conf').write_text(self._HEAD + dose_line + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        # The dose axis is the sorted union of the replicates' doses, one condition each.
        assert [(c['conditionId'], c['targetValue']) for c in _tsv_rows(out / 'conditions.tsv')] \
            == [(f'cond_dr_{i}', dose) for i, dose in enumerate(doses)]
        # Every measurement sits at the dose it was measured at (both sides read by hand).
        assert _dose_pairs_by_hand(out, 'L') == _exp_pairs_by_hand(self._REP1, rep2)
        # The oracle: at kd = 2 the model gives resp = L/2 (to 1e-434 at t_end = 500).
        assert _half_sse_by_hand(out, {'kd': 2.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) == pytest.approx(expected, rel=1e-9)
        _assert_petab_clean(out)

    def test_replicate_sd_values_travel_with_their_rows(self, tmp_path_factory):
        # A chi_sq job reads each point's sigma from the _SD column: the sigma of a reordered
        # replicate row stays with that row's measurement and dose.
        src = self._src(tmp_path_factory, 'dr_reps_sd')
        (src / 'rep1.exp').write_text('# L resp resp_SD\n1\t0.5\t0.1\n2\t1\t0.2\n5\t2.5\t0.5\n')
        (src / 'rep2.exp').write_text('# L resp resp_SD\n5\t2.6\t0.7\n1\t0.45\t0.3\n')
        (src / 'job.conf').write_text(
            self._HEAD.replace('objective = sos', 'objective = chi_sq')
            + 'experiment: dr, data: rep1.exp, rep2.exp\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        meas = [(m['experimentId'], m['measurement'], m['noiseParameters'])
                for m in _tsv_rows(out / 'measurements.tsv')]
        assert meas == [('dr_0', '0.5', '0.1'), ('dr_1', '1', '0.2'), ('dr_2', '2.5', '0.5'),
                        ('dr_2', '2.6', '0.7'), ('dr_0', '0.45', '0.3')]
        _assert_petab_clean(out)

    @pytest.mark.parametrize('rep2, match', [
        # A replicate that names its dose column differently: the fitter would stack its doses
        # as NaN under 'L'.
        ('# dose resp\n1\t0.45\n', r"'rep2\.exp' has no 'L' column"),
        ('# L resp\ninf\t0.45\n', r"'rep2\.exp': the dose L = inf is not a finite number"),
        ('# L resp\nnan\t0.45\n', r"'rep2\.exp': the dose L = nan is not a finite number"),
        # Two doses within the fitter's dose-matching tolerance (relative 1e-5).
        ('# L resp\n2.000001\t1.1\n', r"L = 2\.0 \(in 'rep1\.exp'\) and L = 2\.000001 \(in "
                                      r"'rep2\.exp'\)"),
    ], ids=['no_swept_column', 'infinite_dose', 'nan_dose', 'near_duplicate_doses'])
    def test_a_dose_the_fitter_cannot_match_is_refused(self, tmp_path_factory, rep2, match):
        src = self._src(tmp_path_factory, 'dr_bad_dose')
        (src / 'rep1.exp').write_text(self._REP1)
        (src / 'rep2.exp').write_text(rep2)
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, data: rep1.exp, rep2.exp\n' + self._PARAMS)
        with pytest.raises(PybnfError, match=match):
            export_job(src / 'job.conf', src / 'out')

    def test_one_dose_written_two_ways_exports_both_doses(self, tmp_path_factory):
        # #963 item 1. One file writes the dose 0.3, the other 0.1 + 0.2 = 0.30000000000000004,
        # one unit in the last place above it. The fitter scans both; the export keeps both on
        # the axis (one experiment each) instead of refusing them as near-duplicates, and each
        # measurement stays with its own dose.
        from pybnf.petab.import_ import import_job
        ulp_dose = repr(0.1 + 0.2)
        assert ulp_dose == '0.30000000000000004'
        rep1 = '# L resp\n0.3\t0.07\n1\t0.21\n'
        rep2 = f'# L resp\n{ulp_dose}\t0.05\n'
        src = self._src(tmp_path_factory, 'dr_ulp')
        (src / 'rep1.exp').write_text(rep1)
        (src / 'rep2.exp').write_text(rep2)
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, data: rep1.exp, rep2.exp\n' + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert [(c['conditionId'], c['targetValue']) for c in _tsv_rows(out / 'conditions.tsv')] \
            == [('cond_dr_0', '0.3'), ('cond_dr_1', ulp_dose), ('cond_dr_2', '1')]
        assert _dose_pairs_by_hand(out, 'L') == _exp_pairs_by_hand(rep1, rep2)
        # The oracle: at steady state resp = L/kd, so at kd = 5 the residuals are
        # 0.07 - 0.3/5 = 0.01, 0.21 - 1/5 = 0.01 and 0.05 - 0.3/5 = -0.01, and half their
        # squares sum to 1.5e-4. rel=1e-9: the one-ulp dose moves its prediction by ~1e-17.
        assert _half_sse_by_hand(out, {'kd': 5.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) == pytest.approx(1.5e-4, rel=1e-9)
        _assert_petab_clean(out)
        # The import gives back every (dose, value) pair, both spellings of the dose included.
        import_job(out / 'problem.yaml', src / 'imported')
        back = [p.read_text() for p in sorted((src / 'imported').glob('*.exp'))]
        assert _exp_pairs_by_hand(*back) == _exp_pairs_by_hand(rep1, rep2)

    @pytest.mark.parametrize('ulps, refused', [(1, False), (4, False), (5, True)])
    def test_doses_more_than_four_ulps_apart_are_still_refused(
            self, tmp_path_factory, ulps, refused):
        # The allowance for one number written two ways is four units in the last place: a
        # second dose that many representable doubles above 2.0 exports, one more is refused as
        # before (it is still within the fitter's relative 1e-5 of 2.0). Counted with
        # np.nextafter, so the doses are exact and independent of the code's own count.
        high = 2.0
        for _ in range(ulps):
            high = float(np.nextafter(high, np.inf))
        src = self._src(tmp_path_factory, f'dr_ulps_{ulps}')
        (src / 'rep1.exp').write_text(self._REP1)
        (src / 'rep2.exp').write_text(f'# L resp\n{high!r}\t1.1\n')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, data: rep1.exp, rep2.exp\n' + self._PARAMS)
        if refused:
            with pytest.raises(PybnfError, match=rf"L = 2\.0 \(in 'rep1\.exp'\) and "
                                                 rf"L = {re.escape(repr(high))} \(in 'rep2\.exp'\)"):
                export_job(src / 'job.conf', src / 'out')
        else:
            out = export_job(src / 'job.conf', src / 'out')
            doses = [float(c['targetValue']) for c in _tsv_rows(out / 'conditions.tsv')]
            assert doses == [1.0, 2.0, high, 5.0]

    def test_a_fixed_endpoint_scan_with_a_dose_spelled_one_ulp_low_keeps_every_row(
            self, tmp_path_factory):
        # Reviewer's test (#963 item 1). The odd spelling is BELOW the plain
        # one (0.7 + 0.1 is 0.7999999999999999, one unit in the last place under 0.8), it is in
        # the same file as a repeat of the plain spelling, the plain spelling is also in a
        # second replicate, and the scan has a fixed endpoint (t_end: 0.4) rather than a steady
        # state. The export must keep every measurement, each at a dose that is 0.8 to rounding.
        # Oracle: numpy by hand on the numbers typed below, never the exported tables or any
        # PyBNF code: resp(t) = L/kd * (1 - exp(-kd t)) from resp(0) = 0, half the sum of
        # squared residuals. It is compared with libpetab's reading of the exported problem.
        low = repr(0.7 + 0.1)
        assert low == '0.7999999999999999' and float(np.nextafter(0.7 + 0.1, np.inf)) == 0.8
        typed = [(1.0, 0.21), (0.7 + 0.1, 0.15), (0.8, 0.14), (0.8, 0.17)]
        src = self._src(tmp_path_factory, 'dr_ulp_low_fixed')
        (src / 'rep1.exp').write_text(f'# L resp\n1\t0.21\n{low}\t0.15\n0.8\t0.14\n')
        (src / 'rep2.exp').write_text('# L resp\n0.8\t0.17\n')
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, type: parameter_scan, t_end: 0.4, '
            'data: rep1.exp, rep2.exp\n' + self._PARAMS)
        out = export_job(src / 'job.conf', src / 'petab')
        assert sorted(float(c['targetValue']) for c in _tsv_rows(out / 'conditions.tsv')) \
            == [0.7 + 0.1, 0.8, 1.0]
        assert all(m['time'] == '0.4' for m in _tsv_rows(out / 'measurements.tsv'))
        assert _dose_pairs_by_hand(out, 'L') == sorted(typed)
        for kd in (5.0, 2.0):
            by_hand = 0.5 * sum((y - dose / kd * (1.0 - np.exp(-kd * 0.4))) ** 2
                                for dose, y in typed)
            # rel=1e-12: both sides are the same closed form in double precision; the one-ulp
            # dose moves one prediction by one part in 1e16.
            assert _half_sse_by_hand(out, {'kd': kd}, {'L': 1.0, 'kd': 5.0},
                                     _dr_birth_death) == pytest.approx(by_hand, rel=1e-12)
        _assert_petab_clean(out)

    def test_a_file_that_repeats_a_dose_round_trips(self, tmp_path_factory):
        # Reviewer's test. One data file measures L = 1 and L = 2 twice (technical replicates
        # written as repeated rows). The export is the same fit either way. Before #895 each row
        # was its own experiment and the import gave back all five rows; now the repeated rows
        # share one experiment, and the import must still give back every (dose, value) pair.
        from pybnf.petab.import_ import import_job
        text = '# L resp\n1\t0.5\n1\t0.55\n2\t1\n5\t2.5\n2\t0.95\n'
        src = self._src(tmp_path_factory, 'dr_dup_round_trip')
        (src / 'dose.exp').write_text(text)
        (src / 'job.conf').write_text(
            self._HEAD + 'experiment: dr, data: dose.exp\n' + self._PARAMS)
        export_job(src / 'job.conf', src / 'petab')
        import_job(src / 'petab' / 'problem.yaml', src / 'imported')
        back = [p.read_text() for p in sorted((src / 'imported').glob('*.exp'))]
        assert _exp_pairs_by_hand(*back) == _exp_pairs_by_hand(text)


# ---------------------------------------------------------------------------
# Chunk 5b: new-era condition: / conditioned experiment: -> conditions/experiments
# tables (the surrogate-base machinery of ADR-0027 generalized to named conditions +
# named experiments that reference them; build_experiment_conditions).
# ---------------------------------------------------------------------------

def _write_newera_condition_fixture(d):
    """A new-era job: a fit-param condition (v1*2 -> surrogate) and a fixed-param
    condition (s*5 -> precomputed), a wildtype experiment + two conditioned experiments.
    Reuses the chunk-2 model (its begin actions block is stripped on export)."""
    (d / 'parabola2.bngl').write_text(_PARABOLA2_BNGL)
    (d / 'wt.exp').write_text(
        '# time x y x_SD y_SD\n0\t-10\t86\t1\t1\n1\t-9\t69\t1\t1\n2\t-8\t54\t1\t1\n')
    (d / 'dbl.exp').write_text(
        '# time x y x_SD y_SD\n0\t-10\t172\t1\t1\n1\t-9\t138\t1\t1\n2\t-8\t108\t1\t1\n')
    (d / 'scl.exp').write_text(
        '# time x y x_SD y_SD\n0\t-10\t430\t1\t1\n1\t-9\t345\t1\t1\n2\t-8\t270\t1\t1\n')
    conf = d / 'job.conf'
    conf.write_text(
        'edition = 2\njob_type = de\nobjective = chi_sq\n'
        'model: parabola2.bngl\n'
        'condition: doubled, perturbations: v1 * 2\n'
        'condition: scaled, perturbations: s * 5\n'
        'experiment: wt, data: wt.exp\n'
        'experiment: dbl, condition: doubled, data: dbl.exp\n'
        'experiment: scl, condition: scaled, data: scl.exp\n'
        'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
        'uniform_var = v3 0 10\n')
    return conf


class TestExportNewEraConditions:

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        src = tmp_path_factory.mktemp('newera_cond')
        conf = _write_newera_condition_fixture(src)
        out = src / 'petab'
        export_job(conf, out)
        return out

    def test_writes_conditions_and_experiments(self, exported):
        for name in ('conditions.tsv', 'experiments.tsv'):
            assert (exported / name).is_file()
        text = (exported / 'problem.yaml').read_text()
        assert 'condition_files' in text and 'experiment_files' in text

    def test_fit_perturbed_param_is_renamed_to_surrogate(self, exported):
        ids = {r['parameterId'] for r in _tsv_rows(exported / 'parameters.tsv')}
        assert ids == {'v1__REF', 'v2', 'v3'}   # v1 (fit + perturbed) -> v1__REF
        assert 'v1' not in ids                    # never in both tables

    def test_condition_cells(self, exported):
        rows = _tsv_rows(exported / 'conditions.tsv')
        cells = {(r['conditionId'], r['targetId']): r['targetValue'] for r in rows}
        # relative op on a fit param -> symbolic in the surrogate
        assert cells[('cond_doubled', 'v1')] == 'v1__REF * 2'
        # the scaled condition still pins v1 (it doesn't perturb it) ...
        assert cells[('cond_scaled', 'v1')] == 'v1__REF'
        # ... and precomputes the relative op on the fixed param (nominal 2 * 5 = 10)
        assert cells[('cond_scaled', 's')] == '10'
        # the synthesized wildtype base pins the removed fit param to its base value
        assert cells[('cond_wildtype', 'v1')] == 'v1__REF'

    def test_experiments_reference_their_conditions(self, exported):
        by_id = {r['experimentId']: r for r in _tsv_rows(exported / 'experiments.tsv')}
        assert set(by_id) == {'wt', 'dbl', 'scl'}
        assert by_id['wt']['conditionId'] == 'cond_wildtype'
        assert by_id['dbl']['conditionId'] == 'cond_doubled'
        assert by_id['scl']['conditionId'] == 'cond_scaled'
        assert all(r['time'] == '0' for r in by_id.values())

    def test_measurements_tagged_by_experiment(self, exported):
        eids = {r['experimentId'] for r in _tsv_rows(exported / 'measurements.tsv')}
        # M non-empty, so even the wildtype experiment is named (not '').
        assert eids == {'wt', 'dbl', 'scl'}
        assert '' not in eids

    def test_full_petab_validation_is_clean(self, exported):
        _assert_petab_clean(exported)

    def test_shared_condition_rows_emitted_once(self, tmp_path_factory):
        # Two experiments referencing the same condition -> its rows emitted once (the new
        # degree of freedom over legacy, which couldn't share a mutant across datasets).
        src = tmp_path_factory.mktemp('shared_cond')
        (src / 'parabola2.bngl').write_text(_PARABOLA2_BNGL)
        for f in ('a.exp', 'b.exp'):
            (src / f).write_text(
                '# time x y x_SD y_SD\n0\t-10\t172\t1\t1\n1\t-9\t138\t1\t1\n')
        conf = src / 'job.conf'
        conf.write_text(
            'edition = 2\njob_type = de\nobjective = chi_sq\n'
            'model: parabola2.bngl\n'
            'condition: doubled, perturbations: v1 * 2\n'
            'experiment: ea, condition: doubled, data: a.exp\n'
            'experiment: eb, condition: doubled, data: b.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
            'uniform_var = v3 0 10\n')
        out = src / 'petab'
        export_job(conf, out)
        crows = _tsv_rows(out / 'conditions.tsv')
        # No wildtype experiment here, so no cond_wildtype: just the one shared condition.
        assert [(r['conditionId'], r['targetId']) for r in crows] == [
            ('cond_doubled', 'v1')]
        erows = _tsv_rows(out / 'experiments.tsv')
        assert {r['experimentId'] for r in erows} == {'ea', 'eb'}
        assert all(r['conditionId'] == 'cond_doubled' for r in erows)
        _assert_petab_clean(out)

    def test_condition_target_not_a_model_entity_raises(self, tmp_path_factory):
        from pybnf.printing import PybnfError
        src = tmp_path_factory.mktemp('badtarget')
        (src / 'parabola2.bngl').write_text(_PARABOLA2_BNGL)
        (src / 'e.exp').write_text('# time x y x_SD y_SD\n0\t-10\t86\t1\t1\n')
        conf = src / 'job.conf'
        conf.write_text(
            'edition = 2\njob_type = de\nobjective = chi_sq\n'
            'model: parabola2.bngl\n'
            'condition: bad, perturbations: nope = 0\n'
            'experiment: e, condition: bad, data: e.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
            'uniform_var = v3 0 10\n')
        with pytest.raises(PybnfError, match='nope'):
            export_job(conf, src / 'out')

    @pytest.mark.parametrize('definition, refusal', [
        # s is an expression of numbers, a constant: a relative op (s*5) in a condition can't be
        # precomputed to a number -> the surrogate mapping raises (NotImplementedError).
        ('    s 2*1\n', NotImplementedError),
        # s is defined by another parameter, so it is algebraic: no condition may set it, with
        # any op (PybnfError, before the op is looked at).
        ('    base 1\n    s 2*base\n', PybnfError),
    ])
    def test_relative_op_on_expression_valued_fixed_param_raises(self, tmp_path_factory,
                                                                 definition, refusal):
        src = tmp_path_factory.mktemp('exprnom')
        (src / 'parabola2.bngl').write_text(
            _PARABOLA2_BNGL.replace('    s 2\n', definition))
        (src / 'e.exp').write_text('# time x y x_SD y_SD\n0\t-10\t86\t1\t1\n')
        conf = src / 'job.conf'
        conf.write_text(
            'edition = 2\njob_type = de\nobjective = chi_sq\n'
            'model: parabola2.bngl\n'
            'condition: scaled, perturbations: s * 5\n'
            'experiment: e, condition: scaled, data: e.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
            'uniform_var = v3 0 10\n')
        with pytest.raises(refusal):
            export_job(conf, src / 'out')


# ---------------------------------------------------------------------------
# ADR-0076: a parameter-valued condition targetValue -- a per-condition estimated initial
# condition. A condition that sets a fixed model entity to the value of a FREE parameter
# (``s = s_A``) exports as ``targetValue = s_A`` (PEtab-legal: the referenced id is a
# parameter-table entry, the target is not, so the surrogate split is not needed).
# ---------------------------------------------------------------------------

def _write_param_ref_condition_fixture(d):
    """A new-era job whose condition sets the fixed model parameter ``s`` to the value of a
    free parameter ``s_A`` (bound to no model entity -- the Bertozzi/Bruno per-condition
    estimated-IC shape), plus a wildtype and a conditioned experiment."""
    (d / 'parabola2.bngl').write_text(_PARABOLA2_BNGL)
    (d / 'wt.exp').write_text(
        '# time x y x_SD y_SD\n0\t-10\t86\t1\t1\n1\t-9\t69\t1\t1\n')
    (d / 'ca.exp').write_text(
        '# time x y x_SD y_SD\n0\t-10\t172\t1\t1\n1\t-9\t138\t1\t1\n')
    conf = d / 'job.conf'
    conf.write_text(
        'edition = 2\njob_type = de\nobjective = chi_sq\n'
        'model: parabola2.bngl\n'
        'condition: cA, perturbations: s = s_A\n'
        'experiment: wt, data: wt.exp\n'
        'experiment: ea, condition: cA, data: ca.exp\n'
        'uniform_var = v1 0 10\nuniform_var = v2 0 10\n'
        'uniform_var = v3 0 10\nuniform_var = s_A 0 10\n')
    return conf


class TestExportParamRefCondition:

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        src = tmp_path_factory.mktemp('param_ref_cond')
        conf = _write_param_ref_condition_fixture(src)
        out = src / 'petab'
        export_job(conf, out)
        return out

    def test_condition_cell_is_the_referenced_parameter(self, exported):
        rows = _tsv_rows(exported / 'conditions.tsv')
        cells = {(r['conditionId'], r['targetId']): r['targetValue'] for r in rows}
        # The fixed target `s` is set to the free-parameter id verbatim (no surrogate split:
        # `s` is not in the parameter table, `s_A` is not a condition target).
        assert cells[('cond_cA', 's')] == 's_A'

    def test_referenced_param_is_an_estimated_parameter(self, exported):
        ids = {r['parameterId'] for r in _tsv_rows(exported / 'parameters.tsv')}
        # s_A binds no model entity, yet is admitted as an estimated parameter (a nuisance the
        # condition references), and s (the fixed target) never enters the parameter table.
        assert 's_A' in ids and 's' not in ids

    def test_full_petab_validation_is_clean(self, exported):
        _assert_petab_clean(exported)


# ---------------------------------------------------------------------------
# ADR-0052 (#441, Phase 2): a new-era pre-equilibration experiment (preequilibrate:) ->
# a PEtab v2 TWO-PERIOD Experiment: a leading time=-inf steady-state period under the
# pre-equilibration condition + a time=0 measurement period under the measurement condition,
# plus the two conditions. The measurements are tagged by experimentId at their data times
# (>= 0); the -inf equilibration period carries none. (The fitter/recovery of the actual
# carry-over physics lives in test_preequilibration.py / test_recovery.py; export reads only
# the entity surface, so the steady-state physics is inert here.)
# ---------------------------------------------------------------------------

# A birth-death model whose decay is gated by a 0/1 flag (the receptor func()*Ligand_isPresent
# idiom): flag is a FIXED model parameter the conditions perturb (so M is empty -- no surrogate
# split), k is the bare-id fit parameter, A_tot is a model observable.
_PREEQUIL_MODEL = """begin model
begin parameters
  k     1.0
  flag  1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  deg() k*flag
end functions
begin reaction rules
  A() -> 0 deg()
end reaction rules
end model
"""


class TestExportPreequilibration:

    def _src(self, tmp_path_factory, name='preequil'):
        src = tmp_path_factory.mktemp(name)
        (src / 'm.bngl').write_text(_PREEQUIL_MODEL)
        (src / 'relax.exp').write_text('# time A_tot\n0\t10\n1\t6\n2\t4\n')
        return src

    _HEAD = 'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
    _PARAMS = 'uniform_var = k 0.1 10\n'

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        src = self._src(tmp_path_factory)
        (src / 'job.conf').write_text(
            self._HEAD
            + 'condition: pre,  perturbations: flag = 0\n'
            + 'condition: meas, perturbations: flag = 1\n'
            + 'experiment: relax, preequilibrate: pre, condition: meas, data: relax.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        return out

    def test_experiments_table_is_two_periods_in_order(self, exported):
        # The -inf pre-equilibration period precedes the time=0 measurement period (ADR-0052).
        rows = _tsv_rows(exported / 'experiments.tsv')
        assert [(r['experimentId'], r['time'], r['conditionId']) for r in rows] == [
            ('relax', '-inf', 'cond_pre'),
            ('relax', '0', 'cond_meas')]

    def test_both_conditions_are_emitted(self, exported):
        rows = _tsv_rows(exported / 'conditions.tsv')
        assert {(r['conditionId'], r['targetId'], r['targetValue']) for r in rows} == {
            ('cond_pre', 'flag', '0'), ('cond_meas', 'flag', '1')}

    def test_measurements_are_tagged_by_the_experiment(self, exported):
        meas = _tsv_rows(exported / 'measurements.tsv')
        assert {m['experimentId'] for m in meas} == {'relax'}
        assert {m['observableId'] for m in meas} == {'obs_A_tot'}
        # the equilibration (-inf) period carries no measurement: every row is at a data time >= 0
        assert all(float(m['time']) >= 0 for m in meas)
        assert sorted(float(m['time']) for m in meas) == [0.0, 1.0, 2.0]

    def test_full_petab_validation_is_clean(self, exported):
        assert _petab_validation_errors(exported / 'problem.yaml') == []

    def test_wash_out_without_measurement_condition_uses_an_empty_measurement_period(
            self, tmp_path_factory):
        # preequilibrate: but no measurement condition: -> equilibrate under the named condition,
        # then measure at the model default (an empty conditionId on the time=0 period). M is
        # empty (flag is a fixed param), so no base condition is needed -- petablint-clean.
        src = self._src(tmp_path_factory, 'washout')
        (src / 'job.conf').write_text(
            self._HEAD
            + 'condition: pre, perturbations: flag = 0\n'
            + 'experiment: relax, preequilibrate: pre, data: relax.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        rows = _tsv_rows(out / 'experiments.tsv')
        assert [(r['experimentId'], r['time'], r['conditionId']) for r in rows] == [
            ('relax', '-inf', 'cond_pre'),
            ('relax', '0', '')]
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_fit_parameter_perturbation_in_preequilibration_uses_the_surrogate_split(
            self, tmp_path_factory):
        # A pre-equilibration condition perturbing a FIT parameter (k) takes the ADR-0027
        # surrogate-base <p>__REF split on the multi-period shape (#443): k is removed from the
        # parameter table (renamed k__REF), the pre-equilibration period sets k = 0.5 (an
        # absolute set on the surrogate), and the measurement period re-pins k = k__REF (its
        # base value) alongside its own fixed-param perturbation.
        src = self._src(tmp_path_factory, 'preequil_fit')
        (src / 'job.conf').write_text(
            self._HEAD
            + 'condition: pre,  perturbations: k = 0.5\n'
            + 'condition: meas, perturbations: flag = 1\n'
            + 'experiment: relax, preequilibrate: pre, condition: meas, data: relax.exp\n'
            + self._PARAMS)
        out = src / 'out'
        export_job(src / 'job.conf', out)
        # k is fit-and-perturbed -> the parameter table carries the surrogate k__REF, not k.
        pids = {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')}
        assert 'k__REF' in pids and 'k' not in pids
        conds = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(out / 'conditions.tsv')}
        assert conds == {
            ('cond_pre', 'k', '0.5'),          # surrogate absolute set on the equilibration period
            ('cond_meas', 'k', 'k__REF'),      # re-pinned at base on the measurement period
            ('cond_meas', 'flag', '1')}        # the measurement period's fixed-param perturbation
        exps = _tsv_rows(out / 'experiments.tsv')
        assert [(e['experimentId'], e['time'], e['conditionId']) for e in exps] == [
            ('relax', '-inf', 'cond_pre'),
            ('relax', '0', 'cond_meas')]
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_wash_out_with_a_fit_parameter_re_pins_M_via_the_synthesized_base(
            self, tmp_path_factory):
        # A wash-out (no measurement condition:) whose pre-equilibration condition perturbs a FIT
        # parameter (k) makes M non-empty, so the measurement period must re-pin k at base. With
        # no user-named measurement condition the exporter synthesizes cond_wildtype = {k =
        # k__REF} and the time=0 period references it (#443) -- petablint-clean, and the importer
        # reads cond_wildtype back as a wash-out (no condition:).
        src = self._src(tmp_path_factory, 'washout_fit')
        (src / 'job.conf').write_text(
            self._HEAD
            + 'condition: pre, perturbations: k = 0.5\n'
            + 'experiment: relax, preequilibrate: pre, data: relax.exp\n'
            + self._PARAMS)
        out = src / 'out'
        export_job(src / 'job.conf', out)
        pids = {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')}
        assert 'k__REF' in pids and 'k' not in pids
        conds = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(out / 'conditions.tsv')}
        assert conds == {
            ('cond_pre', 'k', '0.5'),
            ('cond_wildtype', 'k', 'k__REF')}   # synthesized base re-pins M on the measurement period
        exps = _tsv_rows(out / 'experiments.tsv')
        assert [(e['experimentId'], e['time'], e['conditionId']) for e in exps] == [
            ('relax', '-inf', 'cond_pre'),
            ('relax', '0', 'cond_wildtype')]
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_preequilibration_with_a_species_wash_exports(self, tmp_path_factory):
        # A plain (time-course) pre-equilibration whose measurement condition is a species
        # setConcentration wash (ADR-0062): the wash target is a species amount emitted via the
        # mapping table, not a bogus parameter target. The model gains a seed species Lig() the
        # wash zeroes; petablint-clean.
        src = tmp_path_factory.mktemp('preequil_species')
        (src / 'm.bngl').write_text(_PREEQUIL_MODEL.replace(
            'begin molecule types\n  A()\nend molecule types',
            'begin molecule types\n  A()\n  Lig()\nend molecule types').replace(
            'begin seed species\n  A() 10\nend seed species',
            'begin seed species\n  A() 10\n  Lig() 5\nend seed species'))
        (src / 'relax.exp').write_text('# time A_tot\n0\t10\n1\t6\n2\t4\n')
        (src / 'job.conf').write_text(
            self._HEAD
            + 'condition: pre,  perturbations: flag = 0\n'
            + 'condition: wash, perturbations: "Lig()" = 0\n'
            + 'experiment: relax, preequilibrate: pre, condition: wash, data: relax.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        maps = _tsv_rows(out / 'mapping.tsv')
        assert [(m['petabEntityId'], m['modelEntityId']) for m in maps] == [('species_Lig', 'Lig()')]
        conds = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(out / 'conditions.tsv')}
        assert ('cond_wash', 'species_Lig', '0') in conds
        assert _petab_validation_errors(out / 'problem.yaml') == []


# ---------------------------------------------------------------------------
# ADR-0062 (#477): a new-era PRE-EQUILIBRATED dose-response (preincubate -> wash -> dose-scan) ->
# N two-period PEtab v2 Experiments (a -inf pre-equilibration period + a multi-condition
# measurement period applying the shared wash condition AND a per-dose swept-parameter condition),
# with species setConcentration wash targets aliased through the mapping table. The combination of
# ADR-0052 (pre-equilibration) and ADR-0046 (dose-response).
# ---------------------------------------------------------------------------

# A birth-death model whose swept parameter L (a dose) and fitted parameter kd are model
# parameters; A()/B() are seed species the incubate/wash setConcentration targets. resp = A().
_PDR_MODEL = """begin model
begin parameters
  L   1.0
  kd  5.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 0
end seed species
begin observables
  Molecules  resp  A()
end observables
begin reaction rules
  birth: 0 -> A()    L
  death: A() -> 0    kd
end reaction rules
end model
"""


# A production-decay model for the carry-over case (#892): the steady state is A = kp/k, so a
# scan over kp shows which k the measurement period ran at.
_CARRY_MODEL = """begin model
begin parameters
  kp  1.0
  k   2.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 0
end seed species
begin observables
  Molecules  A_tot  A()
end observables
begin reaction rules
  0 -> A()    kp
  A() -> 0    k
end reaction rules
end model
"""


# Two independent pools for the carried-state oracle: A' = kp - k*A and B' = kf - L*B. A scan over
# L read at a finite time shows the B state carried out of the pre-equilibration, and A shows
# which k the measurement period ran at.
_TWO_POOL_MODEL = """begin model
begin parameters
  kp  1.0
  k   2.0
  kf  0.5
  L   1.0
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 0
  B() 0
end seed species
begin observables
  Molecules  A_tot  A()
  Molecules  B_tot  B()
end observables
begin reaction rules
  0 -> A()    kp
  A() -> 0    k
  0 -> B()    kf
  B() -> 0    L
end reaction rules
end model
"""


def _two_pool(state, p, t):
    """The closed-form ``_TWO_POOL_MODEL`` state ``t`` time units after ``state``, under the
    parameter values ``p`` (``t = inf`` gives the steady state)."""
    a_ss, b_ss = p['kp'] / p['k'], p['kf'] / p['L']
    if np.isinf(t):
        return {'A': a_ss, 'B': b_ss}
    return {'A': a_ss + (state['A'] - a_ss) * np.exp(-p['k'] * t),
            'B': b_ss + (state['B'] - b_ss) * np.exp(-p['L'] * t)}


class TestExportPreequilibratedDoseResponse:

    def _src(self, tmp_path_factory, name='pdr'):
        src = tmp_path_factory.mktemp(name)
        (src / 'm.bngl').write_text(_PDR_MODEL)
        (src / 'dose.exp').write_text('# L resp\n1\t0.5\n2\t1\n5\t2.5\n')
        return src

    _HEAD = 'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
    _PARAMS = 'uniform_var = kd 0.1 10\n'
    # incubate: a species set to a NUMBER (the -inf period is subject to CheckInitialChangeSymbols,
    # so its target values must be numeric / parameter-table only). wash: a species zeroed AND a
    # species set to a param-EXPRESSION in the swept parameter (the dose-tracking competitor idiom)
    # -- the measurement period is unconstrained.
    _CONDS = ('condition: incubate, perturbations: "A()" = 100\n'
              'condition: wash, perturbations: "A()" = 0, "B()" = L*kd\n')

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        src = self._src(tmp_path_factory)
        (src / 'job.conf').write_text(
            self._HEAD + self._CONDS
            + 'experiment: scan, preequilibrate: incubate, condition: wash, '
              'type: parameter_scan, t_end: 500, data: dose.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        return out

    def test_each_dose_is_a_two_period_multi_condition_experiment(self, exported):
        # Per dose: a -inf pre-equilibration period (cond_incubate) + a measurement period applying
        # BOTH the shared wash and the per-dose swept-parameter condition (two rows at time 0).
        rows = _tsv_rows(exported / 'experiments.tsv')
        assert [(r['experimentId'], r['time'], r['conditionId']) for r in rows] == [
            ('scan_0', '-inf', 'cond_incubate'), ('scan_0', '0', 'cond_wash'),
            ('scan_0', '0', 'cond_scan_0'),
            ('scan_1', '-inf', 'cond_incubate'), ('scan_1', '0', 'cond_wash'),
            ('scan_1', '0', 'cond_scan_1'),
            ('scan_2', '-inf', 'cond_incubate'), ('scan_2', '0', 'cond_wash'),
            ('scan_2', '0', 'cond_scan_2')]

    def test_species_targets_go_through_the_mapping_table(self, exported):
        # Each BNGL species pattern is aliased to a species_<...> id in the mapping table, and the
        # conditions target that id (a numeric wash and a param-expression, verbatim).
        maps = {(m['petabEntityId'], m['modelEntityId']) for m in _tsv_rows(exported / 'mapping.tsv')}
        assert maps == {('species_A', 'A()'), ('species_B', 'B()')}
        conds = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(exported / 'conditions.tsv')}
        assert ('cond_incubate', 'species_A', '100') in conds
        assert ('cond_wash', 'species_A', '0') in conds
        assert ('cond_wash', 'species_B', 'L*kd') in conds
        # Each dose is its own single-target condition on the swept parameter L.
        assert ('cond_scan_0', 'L', '1') in conds
        assert ('cond_scan_2', 'L', '5') in conds

    def test_measurements_are_at_the_scan_time_per_dose(self, exported):
        meas = _tsv_rows(exported / 'measurements.tsv')
        assert all(m['time'] == '500' for m in meas)             # finite t_end scan
        assert [(m['experimentId'], m['measurement']) for m in meas] == [
            ('scan_0', '0.5'), ('scan_1', '1'), ('scan_2', '2.5')]
        assert 'obs_L' not in {m['observableId'] for m in meas}  # the swept axis is not measured

    def test_problem_yaml_lists_the_mapping_file(self, exported):
        assert 'mapping_files:\n  - mapping.tsv\n' in (exported / 'problem.yaml').read_text()

    def test_full_petab_validation_is_clean(self, exported):
        assert _petab_validation_errors(exported / 'problem.yaml') == []

    def test_steady_state_scan_uses_inf_measurement_time(self, tmp_path_factory):
        # No t_end: => steady state, so the measurement time is inf (PEtab's steady-state
        # convention), the -inf pre-equilibration period still preceding it.
        src = self._src(tmp_path_factory, 'pdr_ss')
        (src / 'job.conf').write_text(
            self._HEAD + self._CONDS
            + 'experiment: scan, preequilibrate: incubate, condition: wash, '
              'type: parameter_scan, data: dose.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        meas = _tsv_rows(out / 'measurements.tsv')
        assert all(m['time'] == 'inf' for m in meas)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_wash_free_scan_has_a_single_condition_measurement_period(self, tmp_path_factory):
        # No measurement condition: (equilibrate, then scan with no intervention) -> the
        # measurement period carries only the per-dose condition (a single-condition period).
        src = self._src(tmp_path_factory, 'pdr_nowash')
        (src / 'job.conf').write_text(
            self._HEAD + 'condition: incubate, perturbations: "A()" = 100\n'
            + 'experiment: scan, preequilibrate: incubate, type: parameter_scan, data: dose.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        rows = [(r['experimentId'], r['time'], r['conditionId'])
                for r in _tsv_rows(out / 'experiments.tsv')]
        assert ('scan_0', '-inf', 'cond_incubate') in rows
        assert ('scan_0', '0', 'cond_scan_0') in rows
        assert not any(r[0] == 'scan_0' and r[2] == 'cond_wash' for r in rows)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    # -- #892: a pre-equilibrated scan with a non-empty surrogate set M ------------------------
    # The shape used to refuse any fit-and-perturbed parameter in the job. The pre-equilibration
    # condition now sets all of M in the -inf period, and PEtab v2, like the fitter, keeps those
    # values in the measurement period unless a condition there changes them.

    def test_preequilibration_value_of_a_fit_parameter_carries_into_the_scan(
            self, tmp_path_factory):
        # pre sets the FIT parameter k to 0.5. The fitter applies that as an inline setParameter
        # and never undoes it, so the scan runs at k = 0.5 whatever k's estimate (a DE fit of the
        # scan alone, k in [1, 10], scores 0 for every k it draws). scan.exp is that steady
        # state, A = kp/0.5; the plain dose-response dr.exp, which keeps k at its estimate, is
        # A = kp/2 (PyBNF fits this job to ~1e-19 at k = 2). The exported measurement period
        # must carry k = 0.5 too, so it applies only the per-dose condition: a base re-pin
        # k = k__REF there would give A = kp/k__REF. dr is declared first because the fitter
        # leaks the setParameter into experiments declared after this one (#830).
        src = tmp_path_factory.mktemp('pdr_carry')
        (src / 'm.bngl').write_text(_CARRY_MODEL)
        (src / 'scan.exp').write_text('# kp A_tot\n1\t2\n2\t4\n5\t10\n')
        (src / 'dr.exp').write_text('# kp A_tot\n1\t0.5\n2\t1\n5\t2.5\n')
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
            'condition: pre, perturbations: k = 0.5\n'
            'experiment: dr, data: dr.exp\n'
            'experiment: scan, preequilibrate: pre, type: parameter_scan, data: scan.exp\n'
            'uniform_var = k 1 10\n')
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')} == {'k__REF'}
        conds = [(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(out / 'conditions.tsv')]
        assert conds[:4] == [
            ('cond_pre', 'k', '0.5'),
            ('cond_scan_0', 'kp', '1'), ('cond_scan_1', 'kp', '2'), ('cond_scan_2', 'kp', '5')]
        assert ('cond_dr_0', 'k', 'k__REF') in conds
        assert [(e['experimentId'], e['time'], e['conditionId'])
                for e in _tsv_rows(out / 'experiments.tsv')][:2] == [
            ('scan_0', '-inf', 'cond_pre'), ('scan_0', '0', 'cond_scan_0')]
        assert _petab_validation_errors(out / 'problem.yaml') == []

        def steady(values, _time):
            return values['kp'] / values['k']
        # 0 at k__REF = 2; a re-pinned scan would score 1/2 (1.5^2 + 3^2 + 7.5^2) = 33.75 there.
        assert _half_sse_by_hand(out, {'k__REF': 2.0}, {'kp': 1.0, 'k': 2.0},
                                 steady) == pytest.approx(0.0, abs=1e-24)

    def test_a_wash_re_pins_a_parameter_perturbed_elsewhere(self, tmp_path_factory):
        # A time-course condition perturbs the fit parameter kd, so kd is in M. The scan's
        # pre-equilibration and wash conditions both pin kd = kd__REF, and the per-dose
        # conditions set only L. tc.exp is 1 - exp(-t) (kd = 2 * 0.5); the doses are the steady
        # state L/2 at kd = 2. The fitter runs the scan at the fitted kd throughout.
        src = self._src(tmp_path_factory, 'pdr_tc_m')
        (src / 'tc.exp').write_text(TestExportDoseResponse._TC_SLOW)
        (src / 'job.conf').write_text(
            self._HEAD + self._CONDS + TestExportDoseResponse._SLOW
            + 'experiment: scan, preequilibrate: incubate, condition: wash, '
              'type: parameter_scan, data: dose.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        conds = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(out / 'conditions.tsv')}
        assert {('cond_incubate', 'kd', 'kd__REF'), ('cond_wash', 'kd', 'kd__REF'),
                ('cond_scan_0', 'L', '1')} <= conds
        assert not any(c == 'cond_scan_0' and t == 'kd' for c, t, _v in conds)
        assert _petab_validation_errors(out / 'problem.yaml') == []
        assert _half_sse_by_hand(out, {'kd__REF': 2.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) == pytest.approx(0.0, abs=1e-18)

    def test_a_wash_that_would_undo_a_preequilibration_value_is_refused(self, tmp_path_factory):
        # With a wash condition the carry-over case cannot be exported: the wash re-pins every p
        # in M it does not set, so kd = kd__REF would undo the incubation's kd = 0.5, which the
        # fitter keeps through the scan.
        src = self._src(tmp_path_factory, 'pdr_carry_wash')
        conds = ('condition: incubate, perturbations: "A()" = 100, kd = 0.5\n'
                 'condition: wash, perturbations: "A()" = 0\n')
        # A plain dose-response keeps kd at its estimate, so kd__REF has a use in the problem
        # (declared first: the fitter leaks the scan's setParameter into later experiments, #830).
        scan = ('experiment: dr, data: dose.exp\n'
                'experiment: scan, preequilibrate: incubate, condition: wash, '
                'type: parameter_scan, data: dose.exp\n')
        (src / 'job.conf').write_text(self._HEAD + conds + scan + self._PARAMS)
        with pytest.raises(NotImplementedError,
                           match=r"pre-equilibration condition 'incubate' sets the fit "
                                 r"parameter\(s\) \['kd'\]"):
            export_job(src / 'job.conf', src / 'out')
        # The remedy the message names: state the value in the wash too -- then it exports.
        (src / 'job.conf').write_text(
            self._HEAD + conds.replace('"A()" = 0', '"A()" = 0, kd = 0.5') + scan + self._PARAMS)
        export_job(src / 'job.conf', src / 'out_ok')
        assert _petab_validation_errors(src / 'out_ok' / 'problem.yaml') == []

    def test_a_swept_parameter_in_the_surrogate_set_is_refused_beside_a_wash(
            self, tmp_path_factory):
        # L is fit and perturbed by a time-course condition, so it is in M; the wash would re-pin
        # L = L__REF in the period where the per-dose condition sets L to the dose.
        src = self._src(tmp_path_factory, 'pdr_swept_m')
        (src / 'tc.exp').write_text('# time resp\n0\t0\n1\t0.5\n')
        (src / 'job.conf').write_text(
            self._HEAD + self._CONDS + 'condition: hi, perturbations: L * 2\n'
            + 'experiment: tc, condition: hi, data: tc.exp\n'
            + 'experiment: scan, preequilibrate: incubate, condition: wash, '
              'type: parameter_scan, data: dose.exp\n'
            + self._PARAMS + 'uniform_var = L 0.1 10\n')
        with pytest.raises(NotImplementedError, match=r"sweeps 'L', a fit parameter"):
            export_job(src / 'job.conf', src / 'out')

    def test_replicate_rows_are_keyed_to_their_own_dose(self, tmp_path_factory):
        # #895 on the pre-equilibrated shape: rep2 lists the doses in descending order.
        src = self._src(tmp_path_factory, 'pdr_reps')
        rep2 = '# L resp\n5\t2.6\n2\t1.1\n1\t0.45\n'
        (src / 'rep2.exp').write_text(rep2)
        (src / 'job.conf').write_text(
            self._HEAD + self._CONDS
            + 'experiment: scan, preequilibrate: incubate, condition: wash, '
              'type: parameter_scan, data: dose.exp, rep2.exp\n'
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert _dose_pairs_by_hand(out, 'L') == _exp_pairs_by_hand(
            (src / 'dose.exp').read_text(), rep2)
        # At kd = 2 the steady state is L/2: only rep2's residuals remain (PyBNF: 0.01125).
        assert _half_sse_by_hand(out, {'kd': 2.0}, {'L': 1.0, 'kd': 5.0},
                                 _dr_birth_death) == pytest.approx(0.01125, rel=1e-9)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    @pytest.mark.parametrize('incubate, wash, fit_lines, match', [
        # L is fit and a time-course condition perturbs it, so L is in M. The job was refused
        # before #892 lifted the empty-M rule, and the rule's replacement let this case through.
        ('"A()" = 100', '"A()" = 0, L = 7',
         'condition: hi, perturbations: L * 2\nexperiment: tc, condition: hi, data: tc.exp\n'
         'uniform_var = L 0.1 10\n', r"its wash condition 'wash' also sets 'L'"),
        # L is a fixed parameter and M is empty.
        ('"A()" = 100', '"A()" = 0, L = 7', '', r"its wash condition 'wash' also sets 'L'"),
        # The pre-equilibration sets the fit parameter L, so L is in M. This used to be refused
        # with the advice to repeat L's value in the wash, which gave the case above.
        ('"A()" = 100, L = 3', '"A()" = 0', 'uniform_var = L 0.1 10\n',
         r"sweeps 'L', a fit parameter"),
    ], ids=['wash_sets_swept_in_M', 'wash_sets_swept_fixed', 'pre_sets_swept_in_M'])
    def test_a_wash_that_would_set_the_swept_parameter_is_refused(
            self, tmp_path_factory, incubate, wash, fit_lines, match):
        # Reviewer's test. The wash and the per-dose condition apply in the same measurement
        # period, so a wash that sets the swept parameter, or re-pins it as a member of M, gives
        # two conditions of one period the same target. PEtab v2 forbids that (petab's
        # CheckValidConditionTargets reports it), and the export used to write it without
        # complaint in the first two cases.
        src = self._src(tmp_path_factory, 'pdr_wash_sets_swept')
        (src / 'tc.exp').write_text('# time resp\n0\t0\n1\t0.5\n')
        (src / 'job.conf').write_text(
            self._HEAD + f'condition: incubate, perturbations: {incubate}\n'
            f'condition: wash, perturbations: {wash}\n'
            'experiment: scan, preequilibrate: incubate, condition: wash, '
            'type: parameter_scan, data: dose.exp\n' + fit_lines + self._PARAMS)
        with pytest.raises(NotImplementedError, match=match):
            export_job(src / 'job.conf', src / 'out')

    @pytest.mark.parametrize('fit', [True, False], ids=['swept_fit', 'swept_fixed'])
    def test_the_wash_refusals_advice_exports_the_job(self, tmp_path_factory, fit):
        # #956: with L fitted, removing L from the wash alone led to the next refusal (the wash
        # re-pins a fitted swept parameter), so the advice must also say to fix L. Following
        # the advice the message gives must give a job that exports.
        src = self._src(tmp_path_factory, f'pdr_wash_advice_{fit}')
        (src / 'tc.exp').write_text('# time resp\n0\t0\n1\t0.5\n')
        fit_lines = ('condition: hi, perturbations: L * 2\nexperiment: tc, condition: hi, '
                     'data: tc.exp\nuniform_var = L 0.1 10\n')

        def write(wash, fitted):
            (src / 'job.conf').write_text(
                self._HEAD + 'condition: incubate, perturbations: "A()" = 100\n'
                f'condition: wash, perturbations: {wash}\n'
                'experiment: scan, preequilibrate: incubate, condition: wash, '
                'type: parameter_scan, data: dose.exp\n'
                + (fit_lines if fitted else '') + self._PARAMS)

        write('"A()" = 0, L = 7', fit)
        with pytest.raises(NotImplementedError) as refused:
            export_job(src / 'job.conf', src / 'out')
        says_fix = "and fix 'L' (do not fit it)" in str(refused.value)
        assert says_fix == fit
        write('"A()" = 0', False)
        export_job(src / 'job.conf', src / 'ok')
        assert _petab_validation_errors(src / 'ok' / 'problem.yaml') == []

    def test_carried_state_and_a_wash_only_fit_parameter_match_the_protocol(
            self, tmp_path_factory):
        # Reviewer's oracle for a fixed-endpoint scan (t_end: 0.7). Its readings depend on the
        # species state carried out of the pre-equilibration, which the steady-state tests above
        # cannot see. kp joins M through a time-course condition and k only through the wash.
        # The expected value follows PyBNF's own protocol, read from the conf: the pre condition
        # is applied, the model equilibrates, the wash is applied (its setParameter is never
        # undone), and each dose starts from that state. Each replicate row is scored at its own
        # dose. The exported value walks the exported tables under PEtab v2 period semantics,
        # where a change, to a parameter or a species, persists into later periods. Both use the
        # closed-form two-pool solution, and neither goes through the exporter.
        src = tmp_path_factory.mktemp('pdr_carried_state')
        (src / 'm.bngl').write_text(_TWO_POOL_MODEL)
        tc = '# time A_tot B_tot\n0\t0\t0\n0.5\t0.6\t0.2\n1\t0.9\t0.3\n2\t1.0\t0.45\n'
        rep1 = '# L A_tot B_tot\n0.5\t1.9\t4.1\n1\t2.1\t3.2\n4\t1.8\t1.5\n'
        # rep2 reorders the doses, drops L = 1 and adds L = 2 (#895).
        rep2 = '# L A_tot B_tot\n4\t1.7\t1.4\n0.5\t2.0\t4.3\n2\t1.95\t2.2\n'
        for name, text in (('tc.exp', tc), ('rep1.exp', rep1), ('rep2.exp', rep2)):
            (src / name).write_text(text)
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
            'condition: hi, perturbations: kp * 2\n'
            'experiment: tc, condition: hi, data: tc.exp\n'
            'condition: pre, perturbations: kf = 3, "B()" = 2\n'
            'condition: wash, perturbations: "A()" = 0, kf = 1, k = 0.3\n'
            'experiment: scan, preequilibrate: pre, condition: wash, type: parameter_scan, '
            't_end: 0.7, data: rep1.exp, rep2.exp\n'
            'uniform_var = kp 0.1 10\nuniform_var = k 0.1 10\n')
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert _petab_validation_errors(out / 'problem.yaml') == []
        model = {'kp': 1.0, 'k': 2.0, 'kf': 0.5, 'L': 1.0}

        def data_rows(text):
            return [[float(x) for x in line.split()] for line in text.splitlines()
                    if line.strip() and not line.startswith('#')]

        def protocol(kp, k):
            total = 0.0
            p = dict(model, kp=2 * kp, k=k)                  # tc under hi, from the seed
            for t, a, b in data_rows(tc):
                s = _two_pool({'A': 0.0, 'B': 0.0}, p, t)
                total += 0.5 * ((a - s['A']) ** 2 + (b - s['B']) ** 2)
            p = dict(model, kp=kp, k=k, kf=3.0)              # pre, then equilibrate
            s = _two_pool({'A': 0.0, 'B': 2.0}, p, np.inf)
            p.update(kf=1.0, k=0.3)                          # the wash
            s['A'] = 0.0
            for dose, a, b in data_rows(rep1) + data_rows(rep2):
                m = _two_pool(s, dict(p, L=dose), 0.7)
                total += 0.5 * ((a - m['A']) ** 2 + (b - m['B']) ** 2)
            return total

        import sympy as sp
        alias = {r['petabEntityId']: r['modelEntityId'].replace('()', '')
                 for r in _tsv_rows(out / 'mapping.tsv')}
        changes_of = {}
        for r in _tsv_rows(out / 'conditions.tsv'):
            changes_of.setdefault(r['conditionId'], []).append(
                (r['targetId'], sp.sympify(r['targetValue'])))
        periods = {}
        for r in _tsv_rows(out / 'experiments.tsv'):
            periods.setdefault(r['experimentId'], {}).setdefault(
                float(r['time']), []).append(r['conditionId'])
        formula = {r['observableId']: r['observableFormula']
                   for r in _tsv_rows(out / 'observables.tsv')}

        def exported(kp, k):
            total = 0.0
            for meas in _tsv_rows(out / 'measurements.tsv'):
                p, s = dict(model), {'A': 0.0, 'B': 0.0}
                by_start = periods[meas['experimentId']]
                starts = sorted(by_start)
                t_meas = float(meas['time'])
                for i, start in enumerate(starts):
                    env = {**p, **s, **{a: s[n] for a, n in alias.items()},
                           'kp__REF': kp, 'k__REF': k}
                    changes = [(target, float(value.subs({sp.Symbol(n): v
                                                          for n, v in env.items()})))
                               for cid in by_start[start] for target, value in changes_of[cid]]
                    targets = [target for target, _v in changes]
                    assert len(targets) == len(set(targets))  # one setter per target per period
                    for target, value in changes:
                        if target in alias:
                            s[alias[target]] = value
                        else:
                            p[target] = value
                    if np.isinf(start):                     # the -inf pre-equilibration
                        s = _two_pool(s, p, np.inf)
                        continue
                    if i + 1 == len(starts) or t_meas < starts[i + 1]:
                        s = _two_pool(s, p, t_meas - start)
                        break
                    s = _two_pool(s, p, starts[i + 1] - start)
                predicted = {'A_tot': s['A'], 'B_tot': s['B']}[formula[meas['observableId']]]
                total += 0.5 * (float(meas['measurement']) - predicted) ** 2
            return total

        # BNG2.pl scores this job (PyBNF's NetModel path) at 8.809596094 at kp = k = 1.3 and at
        # 11.1441501 at kp = 0.7, k = 1.1, so the closed-form protocol is the fitter's.
        assert protocol(1.3, 1.3) == pytest.approx(8.809596094, rel=1e-7)
        assert protocol(0.7, 1.1) == pytest.approx(11.1441501, rel=1e-7)
        for kp, k in ((1.3, 1.3), (0.7, 1.1), (2.0, 0.4)):
            assert exported(kp, k) == pytest.approx(protocol(kp, k), rel=1e-12)

    def test_species_condition_on_a_plain_time_course_is_refused(self, tmp_path_factory):
        # A species setConcentration is inline-only within a pre-equilibration protocol (ADR-0062);
        # applied to a plain time-course experiment it has no export route (the fitter rejects it too).
        src = self._src(tmp_path_factory, 'pdr_tc_species')
        (src / 'tc.exp').write_text('# time resp\n0\t0\n1\t0.5\n2\t1\n')
        (src / 'job.conf').write_text(
            self._HEAD + 'condition: wash, perturbations: "A()" = 0\n'
            + 'experiment: tc, condition: wash, data: tc.exp\n'
            + self._PARAMS)
        with pytest.raises(NotImplementedError, match='inline-only|pre-equilibration protocol'):
            export_job(src / 'job.conf', src / 'out')


# ---------------------------------------------------------------------------
# `perturbations: none` (#906, ADR-0150): a condition that changes nothing. As `preequilibrate:`
# its -inf period is the model as is -- a blank conditionId, or cond_wildtype re-pinning a
# non-empty surrogate set M -- and as the measured `condition:` it exports exactly as an omitted
# one. It never becomes a conditionId of its own (PEtab has no zero-row condition).
# ---------------------------------------------------------------------------

class TestExportUnperturbedCondition:

    _HEAD = TestExportPreequilibration._HEAD
    _PARAMS = TestExportPreequilibration._PARAMS

    def _export(self, tmp_path_factory, name, body, files=(), model=_PREEQUIL_MODEL):
        src = tmp_path_factory.mktemp(name)
        (src / 'm.bngl').write_text(model)
        (src / 'relax.exp').write_text('# time A_tot\n0\t10\n1\t6\n2\t4\n')
        for fname, text in files:
            (src / fname).write_text(text)
        (src / 'job.conf').write_text(self._HEAD + body + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        return out

    @staticmethod
    def _experiments(out):
        return [(r['experimentId'], r['time'], r['conditionId'])
                for r in _tsv_rows(out / 'experiments.tsv')]

    @staticmethod
    def _conditions(out):
        path = out / 'conditions.tsv'
        return ({(r['conditionId'], r['targetId'], r['targetValue']) for r in _tsv_rows(path)}
                if path.exists() else set())

    def test_none_preequilibration_is_a_blank_minus_inf_period(self, tmp_path_factory):
        out = self._export(tmp_path_factory, 'none_pre', (
            'condition: basal, perturbations: none\n'
            'condition: meas, perturbations: flag = 2\n'
            'experiment: relax, preequilibrate: basal, condition: meas, data: relax.exp\n'))
        assert self._experiments(out) == [('relax', '-inf', ''), ('relax', '0', 'cond_meas')]
        assert self._conditions(out) == {('cond_meas', 'flag', '2')}
        assert _petab_validation_errors(out / 'problem.yaml') == []
        # libpetab's own reading: a pre-equilibration period with an empty condition list.
        from petab.v2 import Problem
        (experiment,) = Problem.from_yaml(str(out / 'problem.yaml')).experiments
        assert [(p.time, list(p.condition_ids)) for p in experiment.periods] == [
            (float('-inf'), []), (0.0, ['cond_meas'])]

    def test_none_preequilibration_re_pins_a_fit_and_perturbed_parameter(self, tmp_path_factory):
        # Another experiment perturbs the fit parameter k, so M = {k}: k is renamed k__REF in the
        # parameter table and every period must set k, the -inf one included -- through the same
        # base condition a wildtype experiment gets.
        out = self._export(tmp_path_factory, 'none_pre_fit', (
            'condition: basal, perturbations: none\n'
            'condition: meas, perturbations: flag = 2\n'
            'condition: fast, perturbations: k * 2\n'
            'experiment: relax, preequilibrate: basal, condition: meas, data: relax.exp\n'
            'experiment: other, condition: fast, data: relax.exp\n'))
        assert {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')} == {'k__REF'}
        assert ('relax', '-inf', 'cond_wildtype') in self._experiments(out)
        conditions = self._conditions(out)
        assert ('cond_wildtype', 'k', 'k__REF') in conditions
        assert ('cond_meas', 'k', 'k__REF') in conditions
        assert not any(cid == 'cond_basal' for cid, _t, _v in conditions)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_none_measured_condition_exports_as_an_omitted_one(self, tmp_path_factory):
        # Byte-for-byte the problem an experiment with no condition exports, as a plain time
        # course, as a wash-out after a pre-equilibration, and on a plain dose-response scan
        # (which refuses a real named condition).
        dose = ('dose.exp', '# flag A_tot\n1\t10\n2\t5\n')
        for label, with_none, without in (
                ('tc', 'experiment: relax, condition: basal, data: relax.exp\n',
                 'experiment: relax, data: relax.exp\n'),
                ('washout', 'condition: pre, perturbations: flag = 0\n'
                            'experiment: relax, preequilibrate: pre, condition: basal, '
                            'data: relax.exp\n',
                 'condition: pre, perturbations: flag = 0\n'
                 'experiment: relax, preequilibrate: pre, data: relax.exp\n'),
                ('scan', 'experiment: scan, condition: basal, data: dose.exp\n',
                 'experiment: scan, data: dose.exp\n')):
            a = self._export(tmp_path_factory, f'none_meas_{label}',
                             'condition: basal, perturbations: none\n' + with_none, [dose])
            b = self._export(tmp_path_factory, f'omitted_{label}', without, [dose])
            assert sorted(f.name for f in a.iterdir()) == sorted(f.name for f in b.iterdir())
            for f in a.iterdir():
                assert f.read_text() == (b / f.name).read_text(), (label, f.name)

    def test_none_preequilibrated_scan_is_a_blank_minus_inf_period(self, tmp_path_factory):
        out = self._export(tmp_path_factory, 'none_pdr', (
            'condition: basal, perturbations: none\n'
            'experiment: scan, preequilibrate: basal, t_end: 1, data: dose.exp\n'),
            [('dose.exp', '# flag A_tot\n1\t10\n2\t5\n')])
        assert self._experiments(out) == [
            ('scan_0', '-inf', ''), ('scan_0', '0', 'cond_scan_0'),
            ('scan_1', '-inf', ''), ('scan_1', '0', 'cond_scan_1')]
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_none_preequilibrated_scan_re_pins_a_fit_and_perturbed_parameter(
            self, tmp_path_factory):
        # With M = {k} (another experiment perturbs the fit k), every simulation must set k before
        # it starts (#892). A named pre-equilibration condition does that on its leading period; a
        # `none` one uses the base condition, which pins k = k__REF there and nothing else. The
        # measured period carries only the dose, so k keeps that value through the scan.
        out = self._export(tmp_path_factory, 'none_pdr_fit', (
            'condition: basal, perturbations: none\n'
            'condition: fast, perturbations: k * 2\n'
            'experiment: scan, preequilibrate: basal, t_end: 1, data: dose.exp\n'
            'experiment: other, condition: fast, data: relax.exp\n'),
            [('dose.exp', '# flag A_tot\n1\t10\n2\t5\n')])
        assert {r['parameterId'] for r in _tsv_rows(out / 'parameters.tsv')} == {'k__REF'}
        rows = self._experiments(out)
        assert ('scan_0', '-inf', 'cond_wildtype') in rows
        assert ('scan_1', '-inf', 'cond_wildtype') in rows
        assert ('scan_0', '0', 'cond_scan_0') in rows
        conditions = self._conditions(out)
        assert {(t, v) for cid, t, v in conditions if cid == 'cond_wildtype'} == {('k', 'k__REF')}
        assert not any(cid == 'cond_basal' for cid, _t, _v in conditions)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_an_empty_condition_is_never_written_as_a_condition_id(self):
        # The builders' own net: a condition with no rows cannot be expressed in PEtab.
        from pybnf.petab.conditions import _condition_rows_for
        with pytest.raises(PybnfError, match="would be exported with no rows"):
            _condition_rows_for('cond_basal', [], set(), lambda v: None)

    # The #906 model: A' = p - k*flag*A, seed A = 10, p = k = flag = 1.
    _RELAX_MODEL = _PREEQUIL_MODEL.replace('  k     1.0\n', '  p     1\n  k     1.0\n').replace(
        'A() -> 0 deg()', '0 -> A() p\n  A() -> 0 deg()')
    _RELAX_TIMES = (0.0, 0.5, 1.0, 2.0)

    @staticmethod
    def _petab_sos(out, estimates, defaults):
        """Half the sum of squared residuals of the exported problem at ``estimates``, computed
        from its TSVs alone for the one-species model A' = p - k*flag*A (seed 10), under PEtab
        v2 period semantics: each period assigns its conditions' targets at its start (the rest
        keep their values), a ``-inf`` period relaxes to the steady state p/(k*flag), and the
        state carries into the next period, integrated with scipy."""
        import re
        from scipy.integrate import solve_ivp

        def value(expr):
            m = re.fullmatch(r'\s*([A-Za-z_]\w*)\s*(?:([*/+-])\s*([0-9.eE+-]+))?\s*', expr)
            if not m:
                return float(expr)
            x = estimates[m.group(1)]
            if m.group(2):
                y = float(m.group(3))
                x = {'*': x * y, '/': x / y, '+': x + y, '-': x - y}[m.group(2)]
            return x

        conditions = {}
        for r in _tsv_rows(out / 'conditions.tsv'):
            conditions.setdefault(r['conditionId'], []).append((r['targetId'], r['targetValue']))
        periods = {}
        for r in _tsv_rows(out / 'experiments.tsv'):
            periods.setdefault(r['experimentId'], []).append((float(r['time']), r['conditionId']))
        measured = {}
        for r in _tsv_rows(out / 'measurements.tsv'):
            measured.setdefault(r['experimentId'], []).append(
                (float(r['time']), float(r['measurement'])))
        total = 0.0
        for eid, rows in periods.items():
            entity, a = dict(defaults), 10.0
            for t0, cid in sorted(rows):
                for target, expr in conditions.get(cid, []):
                    entity[target] = value(expr)
                if t0 == float('-inf'):
                    a = entity['p'] / (entity['k'] * entity['flag'])
            times = sorted({t for t, _y in measured[eid]})
            sol = solve_ivp(lambda _t, y, e=entity: [e['p'] - e['k'] * e['flag'] * y[0]],
                            (0.0, times[-1]), [a], t_eval=times, rtol=1e-11, atol=1e-13)
            sim = dict(zip(times, sol.y[0]))
            total += sum(0.5 * (sim[t] - y) ** 2 for t, y in measured[eid])
        return total

    def test_exported_problem_scores_the_declared_protocol(self, tmp_path_factory):
        # An oracle for the export with a fit-and-perturbed k (M = {k}, `fast`): the `none`
        # pre-equilibration's -inf period must re-pin k at its estimate (cond_wildtype), and a
        # `none` measured condition after a named pre-equilibration is a wash-out whose measured
        # period re-pins k and keeps flag = 3. The exported TSVs, evaluated independently of
        # PyBNF's simulators, must score what the conf declares, in closed form:
        #   other: seed 10 at 2k      -> 1/(2k) + (10 - 1/(2k)) exp(-2kt)
        #   relax: 1/k, then flag = 2 -> 1/(2k) + (1/k - 1/(2k)) exp(-2kt)
        #   wash:  1/(3k), unchanged  -> 1/(3k)
        # A blank -inf period would equilibrate relax at the model file's k = 1 instead.
        data = [1 / 2 + 1 / 2 * math.exp(-2 * t) for t in self._RELAX_TIMES]
        src = tmp_path_factory.mktemp('none_oracle')
        (src / 'm.bngl').write_text(self._RELAX_MODEL)
        (src / 'relax.exp').write_text(
            '# time A_tot\n' + ''.join(f'{t}\t{y}\n' for t, y in zip(self._RELAX_TIMES, data)))
        (src / 'job.conf').write_text(self._HEAD + (
            'condition: basal, perturbations: none\n'
            'condition: stim, perturbations: flag = 2\n'
            'condition: hiflag, perturbations: flag = 3\n'
            'condition: fast, perturbations: k * 2\n'
            'experiment: other, condition: fast, data: relax.exp\n'
            'experiment: relax, preequilibrate: basal, condition: stim, data: relax.exp\n'
            'experiment: wash, preequilibrate: hiflag, condition: basal, data: relax.exp\n')
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert _petab_validation_errors(out / 'problem.yaml') == []
        for k in (0.6, 1.7):
            want = 0.0
            for curve in ([1 / (2 * k) + (10 - 1 / (2 * k)) * math.exp(-2 * k * t)
                           for t in self._RELAX_TIMES],
                          [1 / (2 * k) + (1 / k - 1 / (2 * k)) * math.exp(-2 * k * t)
                           for t in self._RELAX_TIMES],
                          [1 / (3 * k)] * len(self._RELAX_TIMES)):
                want += sum(0.5 * (s - y) ** 2 for s, y in zip(curve, data))
            got = self._petab_sos(out, {'k__REF': k}, {'p': 1.0, 'k': 1.0, 'flag': 1.0})
            assert got == pytest.approx(want, rel=1e-8), k

    def test_exported_none_preequilibrated_scans_score_the_declared_protocol(
            self, tmp_path_factory):
        # The pre-equilibrated-scan shape of the oracle above, with M = {k} (`fast`): each dose
        # experiment's -inf period must pin k at its estimate before equilibrating. Evaluated from
        # the TSVs alone, the problem must score the conf's protocol in closed form (p = 1):
        #   other:            seed 10 at 2k -> 1/(2k) + (10 - 1/(2k)) exp(-2kt)
        #   scan, flag f:     1/k, then 1 time unit at f -> 1/(kf) + (1/k - 1/(kf)) exp(-kf)
        #   kscan, k = d:     1/k, then 1 time unit at k = d -> 1/d + (1/k - 1/d) exp(-d)
        # kscan sweeps k itself, which is in M: the -inf period pins it, the dose period resets it.
        # A blank -inf period would equilibrate both scans at the model file's k = 1 instead.
        flags, ks = (1.0, 2.0, 4.0), (0.5, 2.0)
        data = [1 / 2 + 1 / 2 * math.exp(-2 * t) for t in self._RELAX_TIMES]
        src = tmp_path_factory.mktemp('none_scan_oracle')
        (src / 'm.bngl').write_text(self._RELAX_MODEL)
        (src / 'relax.exp').write_text(
            '# time A_tot\n' + ''.join(f'{t}\t{y}\n' for t, y in zip(self._RELAX_TIMES, data)))
        (src / 'dose.exp').write_text('# flag A_tot\n1\t0.9\n2\t0.6\n4\t0.3\n')
        (src / 'kdose.exp').write_text('# k A_tot\n0.5\t1.2\n2\t0.7\n')
        (src / 'job.conf').write_text(self._HEAD + (
            'condition: basal, perturbations: none\n'
            'condition: fast, perturbations: k * 2\n'
            'experiment: other, condition: fast, data: relax.exp\n'
            'experiment: scan, preequilibrate: basal, t_end: 1, data: dose.exp\n'
            'experiment: kscan, preequilibrate: basal, t_end: 1, data: kdose.exp\n')
            + self._PARAMS)
        out = src / 'petab'
        export_job(src / 'job.conf', out)
        assert _petab_validation_errors(out / 'problem.yaml') == []
        for k in (0.6, 1.7):
            want = sum(0.5 * (1 / (2 * k) + (10 - 1 / (2 * k)) * math.exp(-2 * k * t) - y) ** 2
                       for t, y in zip(self._RELAX_TIMES, data))
            want += sum(0.5 * (1 / (k * f) + (1 / k - 1 / (k * f)) * math.exp(-k * f) - y) ** 2
                        for f, y in zip(flags, (0.9, 0.6, 0.3)))
            want += sum(0.5 * (1 / d + (1 / k - 1 / d) * math.exp(-d) - y) ** 2
                        for d, y in zip(ks, (1.2, 0.7)))
            got = self._petab_sos(out, {'k__REF': k}, {'p': 1.0, 'k': 1.0, 'flag': 1.0})
            assert got == pytest.approx(want, rel=1e-8), k

    # A job condition named `wildtype` (p = 3) applied by a plain time course, beside M = {k}.
    _JOB_WILDTYPE = ('condition: fast, perturbations: k * 2\n'
                     'condition: wildtype, perturbations: p = 3\n'
                     'experiment: other, condition: fast, data: relax.exp\n')

    @pytest.mark.parametrize('body', [
        # a `none` pre-equilibration before a measured condition
        'condition: basal, perturbations: none\n'
        'condition: stim, perturbations: flag = 2\n'
        'experiment: tcw, condition: wildtype, data: relax.exp\n'
        'experiment: relax, preequilibrate: basal, condition: stim, data: relax.exp\n',
        # a `none` pre-equilibration before a dose scan
        'condition: basal, perturbations: none\n'
        'experiment: tcw, condition: wildtype, data: relax.exp\n'
        'experiment: scan, preequilibrate: basal, t_end: 1, data: dose.exp\n',
        # a wash-out, whose measured period re-pins M through the same base condition
        'condition: hiflag, perturbations: flag = 3\n'
        'experiment: tcw, condition: wildtype, data: relax.exp\n'
        'experiment: wash, preequilibrate: hiflag, data: relax.exp\n',
        # the job's `wildtype` applied inside a pre-equilibration, beside a wildtype time course
        'condition: stim, perturbations: flag = 2\n'
        'experiment: plain, data: relax.exp\n'
        'experiment: relax, preequilibrate: stim, condition: wildtype, data: relax.exp\n',
    ], ids=['none_preequilibration', 'none_preequilibrated_scan', 'wash_out',
            'wildtype_time_course'])
    def test_a_job_condition_named_wildtype_is_refused_where_the_base_condition_is_used(
            self, tmp_path_factory, body):
        # With M non-empty, a period that applies no condition (a `none` equilibration, a
        # wash-out's measured period, a wildtype time course) is written as the synthesized base
        # condition cond_wildtype, which pins M at its estimate. A job condition named `wildtype`
        # is exported under that same id, so only one set of rows is written, and whichever shape
        # is built first supplies it to the other. Before this was refused, the `none`
        # equilibration above ran with the job's p = 3 instead of the model's p = 1 (and the
        # exported problem scored differently from the fit), silently and with a clean lint. The
        # name is reserved (#905), so these are refused by that one check.
        with pytest.raises(PybnfError, match=r"(?s)Condition 'wildtype' cannot be exported to "
                                             r"PEtab.*'cond_wildtype'.*Rename the condition"):
            self._export(tmp_path_factory, 'wt_clash', self._JOB_WILDTYPE + body,
                         [('dose.exp', '# flag A_tot\n1\t10\n2\t5\n')], self._RELAX_MODEL)

    @pytest.mark.parametrize('body', [
        'condition: wildtype, perturbations: none\n'
        'condition: stim, perturbations: flag = 2\n'
        'experiment: relax, preequilibrate: wildtype, condition: stim, data: relax.exp\n',
        'condition: wildtype, perturbations: none\n'
        'experiment: relax, condition: wildtype, data: relax.exp\n',
    ], ids=['none_preequilibration', 'none_measured'])
    def test_a_none_condition_named_wildtype_is_refused_too(self, tmp_path_factory, body):
        # A `none` condition is never written as a conditionId of its own, so it could not
        # collide; the name is refused anyway, so the rule is simply that `wildtype` is reserved
        # whenever an experiment applies it (#905), with or without M.
        with pytest.raises(PybnfError, match="Condition 'wildtype' cannot be exported to PEtab"):
            self._export(tmp_path_factory, 'wt_none', body, model=self._RELAX_MODEL)
        # A `none` condition of that name no experiment applies blocks nothing.
        out = self._export(tmp_path_factory, 'wt_none_unused', (
            'condition: wildtype, perturbations: none\n'
            'experiment: relax, data: relax.exp\n'), model=self._RELAX_MODEL)
        assert not (out / 'conditions.tsv').exists()

    def test_a_measured_none_condition_of_another_model_is_refused(self, tmp_path_factory):
        # A condition belongs to one model (ADR-0041). The fitter looks a measured `none`
        # condition up on the experiment's own model and refuses another model's; the exporter
        # read it as an omitted condition before checking whose it was, and exported the job.
        src = tmp_path_factory.mktemp('none_other_model')
        for name in ('m.bngl', 'm2.bngl'):
            (src / name).write_text(self._RELAX_MODEL)
        (src / 'relax.exp').write_text('# time A_tot\n0\t10\n1\t6\n2\t4\n')
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\nmodel: m2.bngl\n'
            'condition: basal, model: m.bngl, perturbations: none\n'
            'experiment: e1, model: m.bngl, data: relax.exp\n'
            'experiment: e2, model: m2.bngl, condition: basal, data: relax.exp\n'
            + self._PARAMS)
        with pytest.raises(PybnfError, match=r"Experiment 'e2' simulates model 'm2.bngl' but "
                                             r"applies condition 'basal', which belongs to "
                                             r"model 'm.bngl'"):
            export_job(src / 'job.conf', src / 'petab')
        # the sibling: the fitter refuses the same job at load
        import os
        from pybnf.config import Configuration
        from pybnf.parse import ploop
        text = (src / 'job.conf').read_text() + 'population_size = 4\nmax_iterations = 1\n'
        home = os.getcwd()
        os.chdir(src)
        try:
            with pytest.raises(PybnfError, match=r"Experiment 'e2' references condition 'basal', "
                                                 r"but no condition with that name is defined "
                                                 r"on model 'm2'"):
                Configuration(ploop(text.splitlines(keepends=True)))
        finally:
            os.chdir(home)


# ---------------------------------------------------------------------------
# #896: a FIXED-duration equilibration (``equil_t_end: T``) exports as a leading PEtab v2 period
# starting at time -T, not -inf (which PEtab reads as "equilibrate to steady state"). The oracle
# is the closed form of a birth-death model and an independent scipy integration that follows
# the exported periods; PyBNF's own simulation of the job (BNG2.pl) is held to the same numbers.
# ---------------------------------------------------------------------------

# dA/dt = kp - k*flag*A with A(0) = 10 and kp = 5. Equilibrating under flag = 2 for T gives
# A = 2.5 + 7.5*exp(-2kT); the measured phase under flag = 1 then relaxes toward 5/k.
_FIXED_EQUIL_MODEL = """begin model
begin parameters
  kp    5
  k     1.0
  flag  1
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A() 10
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  deg() k*flag
end functions
begin reaction rules
  0 -> A() kp
  A() -> 0 deg()
end reaction rules
end model
"""

# #963 item 2: the #896 model plus a molecule T with a component named ``time``, flipped by a
# rule whose patterns name that component. Nothing reads the clock, and T does not touch A, so
# A follows the same closed form as in _FIXED_EQUIL_MODEL.
_TIME_COMPONENT_RULE = 'T(time~0) -> T(time~1) kf'
_TIME_COMPONENT_MODEL = """begin model
begin parameters
  kp    5
  k     1.0
  flag  1
  kf    1
end parameters
begin molecule types
  A()
  T(time~0~1)
end molecule types
begin seed species
  A() 10
  T(time~0) 1
end seed species
begin observables
  Molecules A_tot A()
end observables
begin functions
  deg() k*flag
end functions
begin reaction rules
  0 -> A() kp
  A() -> 0 deg()
  T(time~0) -> T(time~1) kf
end reaction rules
end model
"""


def _time_component_model(rule):
    """``_TIME_COMPONENT_MODEL`` with its ``T`` rule replaced by ``rule``."""
    assert _TIME_COMPONENT_MODEL.count(_TIME_COMPONENT_RULE) == 1
    return _TIME_COMPONENT_MODEL.replace(_TIME_COMPONENT_RULE, rule)


_FIXED_EQUIL_CONF = (
    'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
    'condition: pre,  perturbations: flag = 2\n'
    'condition: meas, perturbations: flag = 1\n'
    'experiment: relax, preequilibrate: pre, condition: meas, equil_t_end: 0.1, '
    'data: relax.exp\n'
    'uniform_var = k 0.1 10\n')


def _fixed_equil_closed_form(times, k=1.0, equil=0.1):
    """A_tot over the measured phase of the fixed-duration protocol, by hand: equilibrate from
    the seed (10) under flag = 2 for ``equil``, then relax under flag = 1."""
    import math
    a0 = 5 / (2 * k) + (10 - 5 / (2 * k)) * math.exp(-2 * k * equil)
    return [5 / k + (a0 - 5 / k) * math.exp(-k * t) for t in times]


def _simulate_exported_protocol(petab_dir, experiment_id, k=1.0):
    """An independent reading of an exported problem of ``_FIXED_EQUIL_MODEL``: follow the
    experiment's periods in experiments.tsv the PEtab v2 way (a period runs from its start time
    until the next one starts; a ``-inf`` start is a steady state), take ``flag`` from each
    period's condition in conditions.tsv, and integrate dA/dt = 5 - k*flag*A with scipy from the
    seed amount. Returns A at the experiment's measurement times (sorted)."""
    import math
    from scipy.integrate import solve_ivp
    flag_of = {r['conditionId']: float(r['targetValue'])
               for r in _tsv_rows(petab_dir / 'conditions.tsv') if r['targetId'] == 'flag'}
    periods = sorted((float(r['time']), r['conditionId'])
                     for r in _tsv_rows(petab_dir / 'experiments.tsv')
                     if r['experimentId'] == experiment_id)
    times = sorted(float(m['time']) for m in _tsv_rows(petab_dir / 'measurements.tsv')
                   if m['experimentId'] == experiment_id)

    def rhs(flag):
        return lambda _t, a: [5.0 - k * flag * a[0]]

    a = 10.0
    for (start, cid), (end, _next_cid) in zip(periods, periods[1:]):
        if math.isinf(start):
            a = 5.0 / (k * flag_of[cid])             # the steady state under this condition
        else:
            a = solve_ivp(rhs(flag_of[cid]), (start, end), [a], rtol=1e-11, atol=1e-12).y[0, -1]
    start, cid = periods[-1]
    return list(solve_ivp(rhs(flag_of[cid]), (start, times[-1]), [a], t_eval=times,
                          rtol=1e-11, atol=1e-12).y[0])


class TestExportFixedDurationEquilibration:

    def _src(self, tmp_path_factory, name, conf=_FIXED_EQUIL_CONF, model=_FIXED_EQUIL_MODEL):
        src = tmp_path_factory.mktemp(name)
        (src / 'm.bngl').write_text(model)
        (src / 'relax.exp').write_text('# time A_tot\n0\t8.64\n1\t6.34\n2\t5.49\n')
        (src / 'job.conf').write_text(conf)
        return src

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        src = self._src(tmp_path_factory, 'fixed_equil')
        return export_job(src / 'job.conf', src / 'petab')

    def test_leading_period_starts_at_minus_equil_t_end(self, exported):
        # The regression: the export wrote `relax -inf cond_pre` (a steady state) and ignored
        # equil_t_end entirely, so the file was byte-identical with and without it.
        rows = _tsv_rows(exported / 'experiments.tsv')
        assert [(r['experimentId'], r['time'], r['conditionId']) for r in rows] == [
            ('relax', '-0.1', 'cond_pre'),
            ('relax', '0', 'cond_meas')]

    def test_exported_protocol_reproduces_the_fixed_duration_closed_form(self, exported):
        # Oracle: integrating the exported periods independently gives the hand-derived fixed
        # 0.1 equilibration (A(0) = 2.5 + 7.5*exp(-0.2) = 8.6405), not the steady state (2.5).
        predicted = _simulate_exported_protocol(exported, 'relax')
        np.testing.assert_allclose(predicted, _fixed_equil_closed_form([0, 1, 2]), rtol=1e-8)
        assert predicted[0] == pytest.approx(8.640480648, rel=1e-8)

    def test_full_petab_validation_is_clean(self, exported):
        assert _petab_validation_errors(exported / 'problem.yaml') == []

    @pytest.mark.parametrize('model', [_FIXED_EQUIL_MODEL, _TIME_COMPONENT_MODEL],
                             ids=['autonomous', 'component_named_time'])
    def test_pybnf_simulation_matches_the_exported_protocol(self, tmp_path_factory, monkeypatch,
                                                            model):
        # The fit-preservation statement itself: PyBNF's own simulation of the job (BNG2.pl, the
        # fitter's equilibrate-for-T-then-measure action block) equals the independent
        # integration of the exported problem, and both equal the closed form, at two k values.
        # The second model is #963 item 2's: a component named time, which the export used to
        # take for a read of the clock.
        from .recovery_harness import require_bng2pl
        from pybnf.parse import load_config
        from pybnf.pset import PSet
        require_bng2pl()
        src = self._src(tmp_path_factory, 'fixed_equil_sim', model=model)
        out = export_job(src / 'job.conf', src / 'petab')
        (src / 'sim.conf').write_text(_FIXED_EQUIL_CONF
                                      + 'population_size = 4\nmax_iterations = 1\n')
        monkeypatch.chdir(src)
        conf = load_config('sim.conf')
        model = conf.models['m']
        assert ('simulate({method=>"ode",t_start=>0,t_end=>0.1,n_steps=>1,'
                'suffix=>"relax_preequil",print_functions=>1})') in model.actions
        for k in (1.0, 0.4):
            sim = model.copy_with_param_set(PSet([v.set_value(k) for v in conf.variables]))
            (src / f'sim{k}').mkdir()
            data = sim.execute(f'sim{k}', f'sim{k}', 60)['relax']
            pybnf_a = list(data.data[:, data.cols['A_tot']])
            np.testing.assert_allclose(pybnf_a, _fixed_equil_closed_form([0, 1, 2], k=k),
                                       rtol=1e-5)
            np.testing.assert_allclose(pybnf_a, _simulate_exported_protocol(out, 'relax', k=k),
                                       rtol=1e-5)

    def test_steady_state_default_is_unchanged(self, tmp_path_factory):
        # Without equil_t_end the leading period is still -inf (ADR-0052).
        src = self._src(tmp_path_factory, 'ss_equil',
                        conf=_FIXED_EQUIL_CONF.replace(', equil_t_end: 0.1', ''))
        out = export_job(src / 'job.conf', src / 'petab')
        assert [r['time'] for r in _tsv_rows(out / 'experiments.tsv')] == ['-inf', '0']

    def test_preequilibrated_scan_leads_every_dose_with_minus_equil_t_end(self, tmp_path_factory):
        # The sibling builder (ADR-0062): each dose's two-period experiment starts its
        # equilibration period at -equil_t_end too; the measured period and scan time are as before.
        src = tmp_path_factory.mktemp('fixed_equil_pdr')
        (src / 'm.bngl').write_text(_PDR_MODEL)
        (src / 'dose.exp').write_text('# L resp\n1\t0.5\n2\t1\n5\t2.5\n')
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
            'condition: incubate, perturbations: "A()" = 100\n'
            'condition: wash, perturbations: "A()" = 0\n'
            'experiment: scan, preequilibrate: incubate, condition: wash, '
            'type: parameter_scan, t_end: 20, equil_t_end: 7200, data: dose.exp\n'
            'uniform_var = kd 0.1 10\n')
        out = export_job(src / 'job.conf', src / 'petab')
        rows = [(r['experimentId'], r['time'], r['conditionId'])
                for r in _tsv_rows(out / 'experiments.tsv')]
        assert [r for r in rows if r[2] == 'cond_incubate'] == [
            ('scan_0', '-7200', 'cond_incubate'), ('scan_1', '-7200', 'cond_incubate'),
            ('scan_2', '-7200', 'cond_incubate')]
        assert not any(r[1] == '-inf' for r in rows)
        assert {m['time'] for m in _tsv_rows(out / 'measurements.tsv')} == {'20'}
        assert _petab_validation_errors(out / 'problem.yaml') == []

    @pytest.mark.parametrize('bad', ['0', '-5', 'inf'])
    def test_non_positive_or_infinite_equil_t_end_is_refused(self, tmp_path_factory, bad):
        # A zero duration would start both periods at 0 (PEtab would apply both conditions at
        # once); a negative or infinite one is no duration. Refused, naming the experiment.
        src = self._src(tmp_path_factory, 'bad_equil',
                        conf=_FIXED_EQUIL_CONF.replace('equil_t_end: 0.1', f'equil_t_end: {bad}'))
        with pytest.raises(PybnfError, match="Experiment 'relax'.*finite positive"):
            export_job(src / 'job.conf', src / 'out')

    def test_time_dependent_bngl_model_is_refused(self, tmp_path_factory):
        # PyBNF runs the equilibration on [0, T] and restarts the clock; PEtab runs it on [-T, 0].
        # A model reading time() sees different times, so the protocol has no exact PEtab form.
        model = _FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*flag*(1 + time())')
        src = self._src(tmp_path_factory, 'time_equil', model=model)
        with pytest.raises(NotImplementedError,
                           match="Experiment 'relax'.*m.bngl.*reads the simulation time"):
            export_job(src / 'job.conf', src / 'out')

    def test_a_component_named_time_does_not_block_the_export(self, tmp_path_factory):
        # #963 item 2: T(time~0~1) names a component, and no expression reads the clock, so the
        # fixed-duration equilibration exports; integrating the exported periods independently
        # still gives the hand-derived closed form for A (T does not touch A).
        src = self._src(tmp_path_factory, 'time_component', model=_TIME_COMPONENT_MODEL)
        out = export_job(src / 'job.conf', src / 'petab')
        assert [(r['experimentId'], r['time'], r['conditionId'])
                for r in _tsv_rows(out / 'experiments.tsv')] == [
            ('relax', '-0.1', 'cond_pre'), ('relax', '0', 'cond_meas')]
        # rtol=1e-8: scipy integrates at rtol 1e-11, the closed form is exact.
        np.testing.assert_allclose(_simulate_exported_protocol(out, 'relax'),
                                   _fixed_equil_closed_form([0, 1, 2]), rtol=1e-8)
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_multi_model_refusal_follows_each_experiments_own_model(self, tmp_path_factory):
        # Only the model the fixed-duration experiment simulates matters: a time-reading second
        # model in the job does not block an experiment on the autonomous one, and an experiment
        # on the time-reading one is refused naming that model.
        src = self._src(tmp_path_factory, 'time_multi')
        (src / 'clock.bngl').write_text(
            _FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*flag*(1 + time())'))
        conf = ('edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\nmodel: clock.bngl\n'
                'condition: pre,  model: m.bngl, perturbations: flag = 2\n'
                'condition: meas, model: m.bngl, perturbations: flag = 1\n'
                'condition: cpre, model: clock.bngl, perturbations: flag = 2\n'
                'experiment: relax, model: m.bngl, preequilibrate: pre, condition: meas, '
                'equil_t_end: 0.1, data: relax.exp\n'
                'uniform_var = k 0.1 10\n')
        (src / 'job.conf').write_text(conf)
        out = export_job(src / 'job.conf', src / 'petab')
        assert [r['time'] for r in _tsv_rows(out / 'experiments.tsv')] == ['-0.1', '0']
        (src / 'job.conf').write_text(
            conf + 'experiment: tick, model: clock.bngl, preequilibrate: cpre, equil_t_end: 2, '
            'data: relax.exp\n')
        with pytest.raises(NotImplementedError, match="Experiment 'tick'.*clock.bngl"):
            export_job(src / 'job.conf', src / 'out2')

    def test_time_dependent_model_with_steady_state_equilibration_still_exports(
            self, tmp_path_factory):
        # The refusal is specific to a FIXED duration: the -inf mapping carries no clock offset.
        model = _FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*flag*(1 + time())')
        src = self._src(tmp_path_factory, 'time_ss', model=model,
                        conf=_FIXED_EQUIL_CONF.replace(', equil_t_end: 0.1', ''))
        out = export_job(src / 'job.conf', src / 'petab')
        assert [r['time'] for r in _tsv_rows(out / 'experiments.tsv')] == ['-inf', '0']


# A two-species sibling of the #896 model, for the protocol shapes the birth-death oracle above
# does not reach: a pre-equilibrated scan, a parameter the equilibration condition sets that the
# measured condition does not (so it carries into the measured phase), and a species wash.
# dA/dt = kp*g - k*flag*A - kab*A, dB/dt = kab*A - kb*B, A(0) = 10, B(0) = 1.
_TWO_SPECIES_MODEL = """begin model
begin parameters
  kp    5
  k     1.0
  flag  1
  g     1
  kab   0.3
  kb    0.2
end parameters
begin molecule types
  A()
  B()
end molecule types
begin seed species
  A() 10
  B() 1
end seed species
begin observables
  Molecules A_tot A()
  Molecules B_tot B()
end observables
begin functions
  deg() k*flag
end functions
begin reaction rules
  0 -> A() kp*g
  A() -> 0 deg()
  A() -> B() kab
  B() -> 0 kb
end reaction rules
end model
"""
_TWO_SPECIES_DEFAULTS = {'kp': 5.0, 'k': 1.0, 'flag': 1.0, 'g': 1.0, 'kab': 0.3, 'kb': 0.2}


def _simulate_exported_two_species(petab_dir, experiment_id, fit):
    """An independent reading of an exported problem of ``_TWO_SPECIES_MODEL`` the PEtab v2 way.

    The experiment's periods run from their start time until the next one starts. At each
    period's start its conditions set parameters (which then persist until another condition
    changes them) and species amounts (through the mapping table). A model parameter that stays
    in the parameter table takes its fit value, and a surrogate symbol (``k__REF``) in a
    targetValue is read from ``fit``. Integrates with scipy and returns ``{time: (A, B)}`` at the
    experiment's measurement times."""
    import math
    from scipy.integrate import solve_ivp
    changes = {}
    for r in _tsv_rows(petab_dir / 'conditions.tsv'):
        changes.setdefault(r['conditionId'], []).append((r['targetId'], r['targetValue']))
    species = {'A()': 0, 'B()': 1}
    mapping = {}
    if (petab_dir / 'mapping.tsv').exists():
        mapping = {r['petabEntityId']: r['modelEntityId']
                   for r in _tsv_rows(petab_dir / 'mapping.tsv')}
    starts = {}
    for r in _tsv_rows(petab_dir / 'experiments.tsv'):
        if r['experimentId'] == experiment_id:
            starts.setdefault(float(r['time']), []).append(r['conditionId'])
    times = sorted({float(m['time']) for m in _tsv_rows(petab_dir / 'measurements.tsv')
                    if m['experimentId'] == experiment_id})
    p = dict(_TWO_SPECIES_DEFAULTS)
    for r in _tsv_rows(petab_dir / 'parameters.tsv'):
        if r['parameterId'] in p:
            p[r['parameterId']] = fit[r['parameterId']]

    def value(text):
        try:
            return float(text)
        except ValueError:
            return fit[text]                  # a bare surrogate symbol, e.g. k__REF

    def rhs(_t, y):
        return [p['kp'] * p['g'] - p['k'] * p['flag'] * y[0] - p['kab'] * y[0],
                p['kab'] * y[0] - p['kb'] * y[1]]

    y = [10.0, 1.0]
    order = sorted(starts)
    for i, start in enumerate(order):
        for cid in starts[start]:
            for target, text in changes.get(cid, []):
                target = mapping.get(target, target)
                if target in species:
                    y[species[target]] = value(text)
                else:
                    p[target] = value(text)
        assert math.isfinite(start)
        if i + 1 < len(order):
            y = list(solve_ivp(rhs, (start, order[i + 1]), y, rtol=1e-11, atol=1e-12).y[:, -1])
    sol = solve_ivp(rhs, (order[-1], times[-1]), y, t_eval=times, rtol=1e-11, atol=1e-12)
    return {t: tuple(sol.y[:, j]) for j, t in enumerate(times)}


def _pybnf_simulation(src, conf_text, k):
    """PyBNF's own simulation (BNG2.pl) of ``conf_text`` in ``src`` at the fit value ``k``: the
    fitter's synthesized pre-equilibration action block, run once."""
    import os
    from pybnf.parse import load_config
    from pybnf.pset import PSet
    from .recovery_harness import require_bng2pl
    require_bng2pl()
    (src / 'sim.conf').write_text(conf_text + 'population_size = 4\nmax_iterations = 1\n')
    cwd = os.getcwd()
    os.chdir(src)
    try:
        conf = load_config('sim.conf')
        model = conf.models['m']
        folder = src / f'sim_{k}'
        folder.mkdir()
        return model.copy_with_param_set(PSet([v.set_value(k) for v in conf.variables])).execute(
            str(folder), f'sim_{k}', 60)
    finally:
        os.chdir(cwd)


class TestExportFixedDurationEquilibrationTwoSpecies:

    def test_preequilibrated_scan_simulates_the_exported_protocol(self, tmp_path):
        # Every dose of a pre-equilibrated scan with equil_t_end: 0.5 and t_end: 2.5: PyBNF's
        # simulation (equilibrate for 0.5 under flag = 2, g = 3; wash B to 0; scan kab from the
        # saved state) equals the independent integration of the exported periods (-0.5 under
        # cond_pre, then the wash and the dose at 0, read at 2.5). g is set only in the
        # equilibration condition, so both sides must carry it into the measured phase.
        import shutil
        conf = ('edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
                'condition: pre,  perturbations: flag = 2, g = 3\n'
                'condition: wash, perturbations: "B()" = 0\n'
                'experiment: scan, preequilibrate: pre, condition: wash, type: parameter_scan, '
                't_end: 2.5, equil_t_end: 0.5, data: dose.exp\n'
                'uniform_var = k 0.1 10\n')
        (tmp_path / 'm.bngl').write_text(_TWO_SPECIES_MODEL)
        (tmp_path / 'dose.exp').write_text('# kab B_tot\n0.1\t1\n0.3\t2\n1\t3\n')
        (tmp_path / 'job.conf').write_text(conf)
        out = export_job(tmp_path / 'job.conf', tmp_path / 'petab')
        assert {(r['experimentId'], r['time']) for r in _tsv_rows(out / 'experiments.tsv')
                if r['conditionId'] == 'cond_pre'} == {(f'scan_{i}', '-0.5') for i in range(3)}
        # The same tables with a longer equilibration, to show the comparison can tell them apart.
        longer = tmp_path / 'petab_longer'
        shutil.copytree(out, longer)
        (longer / 'experiments.tsv').write_text(
            (out / 'experiments.tsv').read_text().replace('\t-0.5\t', '\t-5\t'))
        for k in (1.0, 0.4):
            scan = _pybnf_simulation(tmp_path, conf, k)['scan']
            pybnf_b = scan.data[:, scan.cols['B_tot']]
            exported_b = [_simulate_exported_two_species(out, f'scan_{i}', {'k': k})[2.5][1]
                          for i in range(3)]
            np.testing.assert_allclose(pybnf_b, exported_b, rtol=1e-5)
            longer_b = [_simulate_exported_two_species(longer, f'scan_{i}', {'k': k})[2.5][1]
                        for i in range(3)]
            assert np.max(np.abs(np.array(longer_b) / pybnf_b - 1)) > 1e-2

    @pytest.mark.xfail(strict=True, reason=(
        'A FIT parameter set in the equilibration condition but not in the measured condition '
        'keeps its equilibration value in the fitter (setParameter persists), but the export '
        're-pins it to its surrogate base <p>__REF on the measured period (#443), so a PEtab '
        'tool simulates the measured phase at the fit value instead. Pre-existing (the -inf '
        'period does the same); found in review of #896.'))
    def test_fit_parameter_set_only_in_the_equilibration_carries_into_the_measured_phase(
            self, tmp_path):
        conf = ('edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
                'condition: pre,  perturbations: k = 2, g = 3\n'
                'condition: meas, perturbations: flag = 1.5\n'
                'experiment: relax, preequilibrate: pre, condition: meas, equil_t_end: 0.7, '
                'data: relax.exp\n'
                'uniform_var = k 0.1 10\n')
        (tmp_path / 'm.bngl').write_text(_TWO_SPECIES_MODEL)
        (tmp_path / 'relax.exp').write_text('# time A_tot B_tot\n0\t8\t1\n1\t6\t2\n2\t5\t2\n')
        (tmp_path / 'job.conf').write_text(conf)
        out = export_job(tmp_path / 'job.conf', tmp_path / 'petab')
        for k in (1.0, 0.4):
            relax = _pybnf_simulation(tmp_path, conf, k)['relax']
            exported = _simulate_exported_two_species(out, 'relax', {'k': k, 'k__REF': k})
            np.testing.assert_allclose(relax.data[:, relax.cols['A_tot']],
                                       [exported[t][0] for t in (0.0, 1.0, 2.0)], rtol=1e-5)


# The model_time_reads detector (#896): what makes a model non-autonomous, per language.
_SBML_TIME_TEMPLATE = """<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" level="3" version="1">
  <model id="m">
    <listOfCompartments><compartment id="c" size="1" constant="true"/></listOfCompartments>
    <listOfSpecies>
      <species id="A" compartment="c" initialConcentration="10" hasOnlySubstanceUnits="false"
               boundaryCondition="false" constant="false"/>
    </listOfSpecies>
    <listOfParameters>
      <parameter id="k" value="1" constant="true"/>
      <parameter id="flag" value="1" constant="true"/>
    </listOfParameters>
    <listOfReactions>
      <reaction id="death" reversible="false">
        <listOfReactants><speciesReference species="A" stoichiometry="1" constant="true"/></listOfReactants>
        <kineticLaw><math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><times/><ci>k</ci><ci>flag</ci><ci>A</ci>RATE_EXTRA</apply>
        </math></kineticLaw>
      </reaction>
    </listOfReactions>
  </model>
</sbml>
"""
_SBML_TIME_CSYMBOL = ('<csymbol encoding="text" '
                      'definitionURL="http://www.sbml.org/sbml/symbols/time"> t </csymbol>')


@pytest.mark.parametrize('text,language,time_dependent', [
    (_FIXED_EQUIL_MODEL, 'bngl', False),
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*flag*time()'), 'bngl', True),
    # an inline rate law reading time
    (_FIXED_EQUIL_MODEL.replace('A() -> 0 deg()', 'A() -> 0 k*if(time()>5,1,2)'), 'bngl', True),
    # a table function: time-indexed explicitly, by default (no index), or by a parameter
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', "deg() k*tfun('d.tfun', time)"), 'bngl', True),
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', "deg() k*tfun('d.tfun')"), 'bngl', True),
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*tfun([0,1],[1,2], method=>"step")'),
     'bngl', True),
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', "deg() k*tfun('d.tfun', flag)"), 'bngl', False),
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*tfun([0,1],[1,2], flag)'), 'bngl', False),
    # time mentioned only in a comment or an action is not a read of time by the model
    (_FIXED_EQUIL_MODEL.replace('deg() k*flag', 'deg() k*flag  # not time()')
     + 'simulate({method=>"ode",t_end=>5,n_steps=>5,suffix=>"time"})\n', 'bngl', False),
    (_SBML_TIME_TEMPLATE.replace('RATE_EXTRA', ''), 'sbml', False),
    (_SBML_TIME_TEMPLATE.replace('RATE_EXTRA', _SBML_TIME_CSYMBOL), 'sbml', True),
    # #963: a component or state named time in a rule's patterns is not a read of the clock;
    # the same rule reading time() in a rate law is
    (_TIME_COMPONENT_MODEL, 'bngl', False),
    (_time_component_model('flip: T(time~0) <-> T(time~1) kf, kf'), 'bngl', False),
    (_time_component_model('T(time~0) + A() -> A() + T(time~1) kf'), 'bngl', False),
    (_time_component_model('%x:T(time~0) -> @c::A() + %y:T(time~1)@c kf'), 'bngl', False),
    (_time_component_model('T(time~0)%x -> T(time~1)%x kf include_reactants(1,T(time~0))'),
     'bngl', False),
    # A %tag before the component list, as BNG2.pl also accepts (it reads this rule as written).
    (_time_component_model('T%1(time~0) -> T%1(time~1) kf'), 'bngl', False),
    (_time_component_model('T(time~0) -> T(time~1) kf*time()'), 'bngl', True),
    (_time_component_model('T(time~0) <-> T(time~1) kf, kf*time()'), 'bngl', True),
    (_time_component_model('T(time~0) -> T(time~1) + A() kf*(1 + time())'), 'bngl', True),
    (_time_component_model('T(time~0) -> 0 kf*time()'), 'bngl', True),
    (_time_component_model('T(time~0) -> T(time~1) kf*tfun([0,1],[1,2], time)'), 'bngl', True),
    # Reviewer's cases (#963 item 2). BNG2.pl joins a line that ends in a
    # backslash to the next one before it reads the rule, and accepts a line index in front of
    # a rule. So a pattern continued onto a second line is still a pattern, and a rate law on a
    # continuation line is still a rate law. Expected values are by hand from BNGL's grammar.
    (_time_component_model('7 T(time~0) -> \\\n      T(time~1) kf'), 'bngl', False),
    (_time_component_model('T(time~0) + \\\n  A() -> A() + T(time~1) \\\n  kf  # not time()'),
     'bngl', False),
    (_time_component_model('T(time~0) -> T(time~1) \\\n      kf*time()'), 'bngl', True),
])
def test_model_time_reads(text, language, time_dependent):
    from pybnf.petab.conditions import model_time_reads
    assert bool(model_time_reads(text, language)) is time_dependent


@pytest.mark.parametrize('products', [
    'T%1(time~1)',
    'T@c(time~1)',
    'T@c%1(time~1)',
    'T%1@c(time~1)',
    '@c:T%1(time~1)',
    'T%time(time~1)',
    'T%1(time~1) + A%2',
    'A@c + T%1(time~1)',
    'T%1(time~1)+A@c',
])
@pytest.mark.parametrize('rate_law, time_dependent', [
    ('kf', False),
    ('kf*time()', True),
    ('(1 + time())*kf', True),
    ('time()*kf exclude_reactants(1,T%2(time~1))', True),
])
def test_a_tag_or_compartment_before_the_component_list_leaves_the_rate_law_whole(
        products, rate_law, time_dependent):
    # Reviewer's test, round 2 (#963 item 2). A %tag or @compartment written between a
    # molecule's name and its component list is part of the pattern, and the rate law after
    # it must come back whole: nothing of it skipped with the pattern (a missed time() would
    # let a time-dependent model through), and nothing of the pattern left in it (a component
    # named ``time`` would refuse an autonomous one).
    # Oracle: construction. Each line is ``reactant -> products rate_law`` put together here,
    # so the rate law is the string typed above, and whether it reads the clock is by hand
    # from that string. No tolerance: the comparison is of text. BNG2.pl 2.9.3 accepts each
    # product form (the @c ones in a model that declares compartment c) and puts time() in
    # the network's rate law exactly for the rows marked True; that was checked by running
    # it for this review, and is not run here.
    from pybnf.petab.conditions import _rule_expression_text, model_time_reads
    rule = f'T%1(time~0) -> {products} {rate_law}'
    expression = _rule_expression_text(rule).strip()
    assert expression.startswith(rate_law.split(' exclude_')[0])
    assert 'time~' not in expression
    assert bool(model_time_reads(_time_component_model(rule), 'bngl')) is time_dependent


def test_fixed_duration_equilibration_on_a_time_dependent_sbml_model_is_refused(tmp_path):
    # The SBML sibling of the BNGL refusal: a <csymbol> for time in a kinetic law.
    (tmp_path / 'm.xml').write_text(_SBML_TIME_TEMPLATE.replace('RATE_EXTRA', _SBML_TIME_CSYMBOL))
    (tmp_path / 'relax.exp').write_text('# time A\n0\t8\n1\t6\n')
    conf = ('edition = 2\njob_type = de\nobjective = sos\nmodel: m.xml\n'
            'condition: pre,  perturbations: flag = 2\n'
            'condition: meas, perturbations: flag = 1\n'
            'experiment: relax, preequilibrate: pre, condition: meas, equil_t_end: 3, '
            'data: relax.exp\n'
            'uniform_var = k 0.1 10\n')
    (tmp_path / 'job.conf').write_text(conf)
    with pytest.raises(NotImplementedError, match="Experiment 'relax'.*m.xml.*<csymbol> for time"):
        export_job(tmp_path / 'job.conf', tmp_path / 'out')
    # The same job on the autonomous model exports the -T period (the SBML sibling path).
    (tmp_path / 'm.xml').write_text(_SBML_TIME_TEMPLATE.replace('RATE_EXTRA', ''))
    out = export_job(tmp_path / 'job.conf', tmp_path / 'petab')
    assert [(r['time'], r['conditionId']) for r in _tsv_rows(out / 'experiments.tsv')] == [
        ('-3', 'cond_pre'), ('0', 'cond_meas')]


# ---------------------------------------------------------------------------
# Multi-model export (ADR-0041, #430): a job with more than one model: each experiment names
# the model it simulates; the model id is stamped on its measurement rows' modelId (the column
# is omitted single-model), free parameters bind across the union of every model's ids, and
# problem.yaml lists every model in its own language (BNGL + SBML may mix). The dominant oracle
# is the byte-equal round trip (test_petab_import.py / test_petab_sbml_layer.py); here we assert
# the export shape + the unit boundaries.
# ---------------------------------------------------------------------------

# A second BNGL model (distinct stem, distinct parameters/observable/function) for the
# two-model fixtures: p/q where parabola has x/y, a1/a2 where parabola has v1/v2/v3.
_GROWTH_BNGL = """\
begin model
  begin parameters
    a1 0.5
    a2 2
  end parameters
  begin molecule types
    cnt()
  end molecule types
  begin seed species
    cnt() 5
  end seed species
  begin observables
    Molecules p cnt()
  end observables
  begin functions
    q()=a1*p+a2
  end functions
  begin reaction rules
    0->cnt() 1
  end reaction rules
end model
"""

# A conflict model: x is a FUNCTION here, where parabola_v2 has x as an OBSERVABLE -- so the
# shared column 'x' classifies differently across the two models (the cross-model conflict).
_CONFLICT_BNGL = """\
begin model
  begin parameters
    a1 1
  end parameters
  begin molecule types
    m()
  end molecule types
  begin seed species
    m() 1
  end seed species
  begin observables
    Molecules z m()
  end observables
  begin functions
    x()=a1*z
  end functions
  begin reaction rules
    0->m() 1
  end reaction rules
end model
"""


def _petab_multimodel_validation_errors(problem_yaml):
    """ERROR-severity petablint issues for a **multi-model** problem (the partial oracle).

    libpetab-python's validation framework is not yet multi-model-aware (libpetab#392): the
    model-cross tasks (``CheckModel``, ``CheckValidConditionTargets``, ...) access
    ``Problem.model`` (singular) and raise ``ValueError`` on a >1-model problem, and petablint
    emits only a WARNING on multiple models -- so the byte-equal round trip is the primary
    oracle (ADR-0041). This still runs every task that *can* run (asserting the multi-model
    problem loads, both models parsed), skipping only the ones that raise the multi-model
    ``ValueError``, and returns any genuine ERROR among the rest."""
    pytest.importorskip('petab.v2')
    from petab.v2 import Problem
    from petab.v2.lint import ValidationIssueSeverity, default_validation_tasks

    problem = Problem.from_yaml(str(problem_yaml))
    assert len(problem.models) > 1                 # the multi-model problem loaded
    errors = []
    for task in default_validation_tasks:
        try:
            issue = task.run(problem)
        except ValueError as exc:
            if 'more than one model' in str(exc):
                continue                            # libpetab#392: not multi-model-aware yet
            raise
        if issue is not None and getattr(issue, 'level', None) == \
                ValidationIssueSeverity.ERROR:
            errors.append((type(task).__name__, issue.message))
    return errors


def _write_two_model_bngl_job(d):
    """A two-model BNGL job: parabola_v2 (v1/v2/v3, observable x + function y) and growth
    (a1/a2, observable p + function q), one wildtype experiment each naming its model."""
    import shutil
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy(DEMO_DIR / DEMO_MODEL, d / DEMO_MODEL)
    (d / 'growth_v2.bngl').write_text(_GROWTH_BNGL)
    shutil.copy(DEMO_DIR / 'par1.exp', d / 'pa.exp')
    (d / 'gr.exp').write_text(
        '# time\tp\tq\tp_SD\tq_SD\n'
        + ''.join(f'{t}\t{5 + t}\t{0.5 * (5 + t) + 2}\t1\t1\n' for t in range(5)))
    conf = d / 'job.conf'
    conf.write_text(
        'edition = 2\njob_type = de\nobjective = chi_sq\n'
        f'model: {DEMO_MODEL}\n'
        'model: growth_v2.bngl\n'
        f'experiment: pa, model: {DEMO_MODEL}, data: pa.exp\n'
        'experiment: gr, model: growth_v2.bngl, data: gr.exp\n'
        'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n'
        'uniform_var = a1 0 10\nuniform_var = a2 0 10\n')
    return conf


class TestExportMultiModel:

    @pytest.fixture(scope='class')
    def exported(self, tmp_path_factory):
        src = tmp_path_factory.mktemp('mm_export')
        conf = _write_two_model_bngl_job(src)
        out = src / 'petab'
        export_job(conf, out)
        return out

    def test_problem_yaml_lists_both_models_each_in_its_language(self, exported):
        text = (exported / 'problem.yaml').read_text()
        # Two model_files entries, declaration order, each its own language (here both bngl).
        assert text.index('parabola_v2:') < text.index('growth_v2:')   # declaration order
        assert 'location: parabola_v2.bngl' in text
        assert 'location: growth_v2.bngl' in text
        assert text.count('language: bngl') == 2

    def test_measurements_carry_the_modelid_link(self, exported):
        rows = _tsv_rows(exported / 'measurements.tsv')
        assert 'modelId' in rows[0]               # the optional column is present (multi-model)
        # Each experiment's rows are stamped with its model's stem; both wildtype, so
        # experimentId stays '' and the modelId is what distinguishes them (ADR-0041).
        by_model = {r['modelId'] for r in rows}
        assert by_model == {'parabola_v2', 'growth_v2'}
        assert all(r['experimentId'] == '' for r in rows)
        # The right observables landed under the right model.
        assert {r['observableId'] for r in rows if r['modelId'] == 'parabola_v2'} == \
            {'obs_x', 'func_y'}
        assert {r['observableId'] for r in rows if r['modelId'] == 'growth_v2'} == \
            {'obs_p', 'func_q'}

    def test_observables_cover_every_model(self, exported):
        ids = {r['observableId'] for r in _tsv_rows(exported / 'observables.tsv')}
        assert ids == {'obs_x', 'func_y', 'obs_p', 'func_q'}

    def test_parameters_union_across_models(self, exported):
        ids = {r['parameterId'] for r in _tsv_rows(exported / 'parameters.tsv')}
        assert ids == {'v1', 'v2', 'v3', 'a1', 'a2'}   # the union of both models' free params

    def test_partial_petab_validation_has_no_errors(self, exported):
        # The model-cross checks raise on multi-model (libpetab#392); the rest pass clean.
        assert _petab_multimodel_validation_errors(exported / 'problem.yaml') == []

    def test_stem_collision_across_models_raises(self, tmp_path):
        from pybnf.printing import PybnfError
        # Two model files sharing a stem ('m') would collide on the modelId / output filename.
        (tmp_path / 'm.bngl').write_text(_PARABOLA2_BNGL)
        (tmp_path / 'm.xml').write_text('<sbml/>\n')
        (tmp_path / 'e.exp').write_text('# time x y x_SD y_SD\n0\t-10\t86\t1\t1\n')
        (tmp_path / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = chi_sq\n'
            'model: m.bngl\nmodel: m.xml\n'
            'experiment: e, model: m.bngl, data: e.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n')
        with pytest.raises(PybnfError, match='stem'):
            export_job(tmp_path / 'job.conf', tmp_path / 'out')

    def test_unnamed_experiment_under_multiple_models_is_ambiguous(self, tmp_path):
        from pybnf.printing import PybnfError
        src = tmp_path / 'src'
        conf = _write_two_model_bngl_job(src)
        # Strip the model: field off the 'pa' experiment -> ambiguous under 2 models.
        conf.write_text(conf.read_text().replace(
            f'experiment: pa, model: {DEMO_MODEL}, data: pa.exp',
            'experiment: pa, data: pa.exp'))
        with pytest.raises(PybnfError, match='does not name a model'):
            export_job(conf, tmp_path / 'out')

    def test_free_parameter_in_no_model_is_a_typo(self, tmp_path):
        from pybnf.printing import PybnfError
        src = tmp_path / 'src'
        conf = _write_two_model_bngl_job(src)
        # 'nope' is a parameter id of neither model -> the union typo check fires.
        conf.write_text(conf.read_text() + 'uniform_var = nope 0 10\n')
        with pytest.raises(PybnfError, match='nope'):
            export_job(conf, tmp_path / 'out')

    def test_cross_model_observable_conflict_raises(self, tmp_path):
        import shutil

        from pybnf.printing import PybnfError
        src = tmp_path / 'src'
        src.mkdir()
        shutil.copy(DEMO_DIR / DEMO_MODEL, src / DEMO_MODEL)   # x is an observable
        (src / 'conflict.bngl').write_text(_CONFLICT_BNGL)      # x is a function
        (src / 'a.exp').write_text('# time\tx\tx_SD\n0\t-10\t1\n1\t-9\t1\n')
        (src / 'b.exp').write_text('# time\tx\tx_SD\n0\t3\t1\n1\t4\t1\n')
        (src / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = chi_sq\n'
            f'model: {DEMO_MODEL}\nmodel: conflict.bngl\n'
            f'experiment: ea, model: {DEMO_MODEL}, data: a.exp\n'
            'experiment: eb, model: conflict.bngl, data: b.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n'
            'uniform_var = a1 0 10\n')
        with pytest.raises(PybnfError, match='inconsistently'):
            export_job(src / 'job.conf', tmp_path / 'out')


# ---------------------------------------------------------------------------
# #897: in a multi-model job a relative condition on a FIXED parameter is folded to a number
# against the nominal of the model the condition belongs to -- the base the fitter uses -- not
# the first declared model that happens to define a parameter of that name.
# ---------------------------------------------------------------------------

# A(t) = k*L*t. a.bngl has L = 1, b.bngl the same model with L = 5 (the issue's reproduction).
_ZERO_ORDER_BNGL = """begin model
begin parameters
  k  1.0
  L  1.0
end parameters
begin molecule types
  A()
end molecule types
begin seed species
  A()  0
end seed species
begin observables
  Molecules  A_tot  A()
end observables
begin reaction rules
  0 -> A()  k*L
end reaction rules
end model
"""

_TWO_MODEL_RELATIVE_CONF = (
    'edition = 2\nobjective = chi_sq\njob_type = de\n'
    'MODELS'
    'condition: dbl, model: b.bngl, perturbations: L * 2\n'
    'experiment: ea, model: a.bngl, data: ea.exp\n'
    'experiment: eb, model: b.bngl, condition: dbl, data: eb.exp\n'
    'loguniform_var = k 0.01 100\n')


def _write_two_model_relative_job(d, models=('a.bngl', 'b.bngl'), conf=_TWO_MODEL_RELATIVE_CONF):
    d.mkdir(parents=True, exist_ok=True)
    (d / 'a.bngl').write_text(_ZERO_ORDER_BNGL)
    (d / 'b.bngl').write_text(_ZERO_ORDER_BNGL.replace('  L  1.0', '  L  5.0'))
    (d / 'ea.exp').write_text('# time A_tot A_tot_SD\n' + ''.join(f'{t} {t} 1\n' for t in range(6)))
    (d / 'eb.exp').write_text('# time A_tot A_tot_SD\n'
                              + ''.join(f'{t} {10 * t} 1\n' for t in range(6)))
    (d / 'job.conf').write_text(conf.replace('MODELS', ''.join(f'model: {m}\n' for m in models)))
    return d / 'job.conf'


class TestExportMultiModelRelativeCondition:

    def _cells(self, out):
        return {(r['conditionId'], r['targetId']): r['targetValue']
                for r in _tsv_rows(out / 'conditions.tsv')}

    def test_relative_op_is_folded_against_the_conditions_own_model(self, tmp_path):
        # The regression: `L * 2` on b.bngl was folded against a.bngl's L = 1 and exported as 2.
        out = export_job(_write_two_model_relative_job(tmp_path / 'src'), tmp_path / 'out')
        assert self._cells(out) == {('cond_dbl', 'L'): '10'}

    def test_exported_problem_is_fit_exactly_at_the_native_optimum(self, tmp_path):
        # Oracle, independent of PyBNF's parsers: read L from b.bngl's parameter block with a
        # regex, and score the exported problem's eb experiment by hand. The data are exactly
        # A = k*L*t at k = 1 with L = 2*L_b = 10, so the exported condition must make chi_sq(k=1)
        # zero -- as the native fit does (best fit k = 1, objective ~0).
        import re
        src = tmp_path / 'src'
        out = export_job(_write_two_model_relative_job(src), tmp_path / 'out')
        l_b = float(re.search(r'^\s*L\s+(\S+)', (src / 'b.bngl').read_text(), re.M).group(1))
        l_exported = float(self._cells(out)[('cond_dbl', 'L')])
        assert l_exported == 2 * l_b
        meas = [m for m in _tsv_rows(out / 'measurements.tsv') if m['experimentId'] == 'eb']
        t = np.array([float(m['time']) for m in meas])
        y = np.array([float(m['measurement']) for m in meas])
        chi_sq = 0.5 * np.sum((1.0 * l_exported * t - y) ** 2)
        assert chi_sq == 0.0

    def test_model_declaration_order_does_not_matter(self, tmp_path):
        out = export_job(_write_two_model_relative_job(tmp_path / 'src', ('b.bngl', 'a.bngl')),
                         tmp_path / 'out')
        assert self._cells(out) == {('cond_dbl', 'L'): '10'}
        # ...and a condition on a.bngl folds against a.bngl's L = 1.
        conf = _TWO_MODEL_RELATIVE_CONF.replace(
            'condition: dbl, model: b.bngl', 'condition: dbl, model: a.bngl').replace(
            'experiment: eb, model: b.bngl', 'experiment: eb, model: a.bngl')
        out = export_job(_write_two_model_relative_job(tmp_path / 'src2', conf=conf),
                         tmp_path / 'out2')
        assert self._cells(out) == {('cond_dbl', 'L'): '2'}

    def test_sbml_models_fold_against_their_own_nominal(self, tmp_path):
        # The SBML sibling from the issue: kd = 1 in a.xml, kd = 5 in b.xml, `kd * 2` on b -> 10.
        sbml = _SBML_TIME_TEMPLATE.replace('RATE_EXTRA', '').replace('flag', 'kd')
        (tmp_path / 'a.xml').write_text(sbml)
        (tmp_path / 'b.xml').write_text(sbml.replace('id="kd" value="1"', 'id="kd" value="5"'))
        (tmp_path / 'e.exp').write_text('# time A\n0\t10\n1\t5\n')
        (tmp_path / 'job.conf').write_text(
            'edition = 2\njob_type = de\nobjective = sos\nmodel: a.xml\nmodel: b.xml\n'
            'condition: dbl, model: b.xml, perturbations: kd * 2\n'
            'experiment: ea, model: a.xml, data: e.exp\n'
            'experiment: eb, model: b.xml, condition: dbl, data: e.exp\n'
            'uniform_var = k 0.1 10\n')
        out = export_job(tmp_path / 'job.conf', tmp_path / 'out')
        assert self._cells(out) == {('cond_dbl', 'kd'): '10'}

    def test_multi_model_condition_without_a_model_is_refused(self, tmp_path):
        # Mirrors the fitter (config.py::_load_conditions): the condition's model is ambiguous.
        conf = _TWO_MODEL_RELATIVE_CONF.replace('condition: dbl, model: b.bngl,', 'condition: dbl,')
        with pytest.raises(PybnfError, match="Condition 'dbl' does not name a model"):
            export_job(_write_two_model_relative_job(tmp_path / 'src', conf=conf),
                       tmp_path / 'out')

    def test_experiment_applying_another_models_condition_is_refused(self, tmp_path):
        # The fitter looks an experiment's condition up on the experiment's own model only.
        conf = _TWO_MODEL_RELATIVE_CONF.replace(
            'experiment: eb, model: b.bngl', 'experiment: eb, model: a.bngl')
        with pytest.raises(PybnfError,
                           match="Experiment 'eb'.*condition 'dbl', which belongs to model"):
            export_job(_write_two_model_relative_job(tmp_path / 'src', conf=conf),
                       tmp_path / 'out')

    def test_condition_target_missing_from_its_own_model_is_refused(self, tmp_path):
        # `k2` exists only in a.bngl; the condition belongs to b.bngl, so there is no base to
        # fold against and nothing for the fitter to perturb -- refused, naming the model.
        src = tmp_path / 'src'
        _write_two_model_relative_job(src)
        (src / 'a.bngl').write_text(_ZERO_ORDER_BNGL.replace('  L  1.0', '  L  1.0\n  k2 3'))
        conf = (src / 'job.conf').read_text().replace('perturbations: L * 2', 'perturbations: k2 * 2')
        (src / 'job.conf').write_text(conf)
        with pytest.raises(PybnfError, match="perturbs 'k2'.*model 'b.bngl'"):
            export_job(src / 'job.conf', tmp_path / 'out')


class TestBuildersFoldEachConditionAgainstItsOwnNominal:
    """Every builder that folds a fixed-target relative op to a number asks for the nominal of
    THAT condition (#897): ``nominal_of(condition, var)``."""

    _CONDS = {'on_a': [('L', '*', 2.0)], 'on_b': [('L', '*', 2.0)]}

    @staticmethod
    def _nominal(condition, var):
        assert var == 'L'
        return {'on_a': 1.0, 'on_b': 5.0}[condition]

    @staticmethod
    def _cells(rows):
        return {(r.condition_id, r.target_id): r.target_value for r in rows}

    def test_time_course_builder(self):
        rows, _, _, _ = build_experiment_conditions(
            [('ea', 'on_a'), ('eb', 'on_b')], self._CONDS, set(), self._nominal)
        assert self._cells(rows) == {('cond_on_a', 'L'): '2', ('cond_on_b', 'L'): '10'}

    def test_preequilibration_builder(self):
        from pybnf.petab.conditions import build_preequilibration_conditions
        rows, _, _ = build_preequilibration_conditions(
            [('ea', 'on_a', None, None), ('eb', 'on_b', None, None)], self._CONDS, self._nominal)
        assert self._cells(rows) == {('cond_on_a', 'L'): '2', ('cond_on_b', 'L'): '10'}

    def test_preequilibrated_dose_response_builder(self):
        from pybnf.petab.conditions import build_preequilibrated_dose_response_conditions
        rows, _, _ = build_preequilibrated_dose_response_conditions(
            [('sa', 'on_a', None, 'kd', [1.0], 5.0, None),
             ('sb', 'on_b', None, 'kd', [1.0], 5.0, None)], self._CONDS, self._nominal)
        cells = self._cells(rows)
        assert (cells[('cond_on_a', 'L')], cells[('cond_on_b', 'L')]) == ('2', '10')


class TestBuildExperimentConditions:

    def test_surrogate_set_and_wildtype_base(self):
        exps = [('wt', None), ('dbl', 'doubled'), ('scl', 'scaled')]
        conds = {'doubled': [('v1', '*', 2.0)], 'scaled': [('s', '*', 5.0)]}
        cond, exp, surrogate, eids = build_experiment_conditions(
            exps, conds, fit_params={'v1', 'v2', 'v3'}, nominal_of=lambda _c, _v: 2.0)
        assert surrogate == {'v1'}                 # only the fit-and-perturbed param
        cells = {(r.condition_id, r.target_id): r.target_value for r in cond}
        assert cells[('cond_doubled', 'v1')] == 'v1__REF * 2'   # surrogate op
        assert cells[('cond_scaled', 'v1')] == 'v1__REF'        # pinned in the other cond
        assert cells[('cond_scaled', 's')] == '10'              # precomputed fixed op
        assert cells[('cond_wildtype', 'v1')] == 'v1__REF'      # synthesized base pin
        assert eids == {'wt': 'wt', 'dbl': 'dbl', 'scl': 'scl'}
        assert {e.experiment_id: e.condition_id for e in exp} == {
            'wt': 'cond_wildtype', 'dbl': 'cond_doubled', 'scl': 'cond_scaled'}

    def test_no_surrogate_leaves_wildtype_model_as_is(self):
        # Only a fixed param perturbed -> empty M -> wildtype experimentId '' (no row).
        exps = [('wt', None), ('scl', 'scaled')]
        conds = {'scaled': [('s', '*', 5.0)]}
        cond, exp, surrogate, eids = build_experiment_conditions(
            exps, conds, fit_params={'v1'}, nominal_of=lambda _c, _v: 2.0)
        assert surrogate == set()
        assert eids == {'wt': '', 'scl': 'scl'}
        assert {e.experiment_id for e in exp} == {'scl'}   # no wildtype experiment row
        cells = {(r.condition_id, r.target_id): r.target_value for r in cond}
        assert cells == {('cond_scaled', 's'): '10'}

    def test_shared_condition_rows_emitted_once(self):
        exps = [('ea', 'doubled'), ('eb', 'doubled')]
        conds = {'doubled': [('v1', '*', 2.0)]}
        cond, exp, surrogate, eids = build_experiment_conditions(
            exps, conds, fit_params={'v1'}, nominal_of=lambda _c, _v: 1.0)
        assert [(r.condition_id, r.target_id) for r in cond] == [('cond_doubled', 'v1')]
        assert {e.experiment_id for e in exp} == {'ea', 'eb'}

    def test_unused_condition_emits_nothing(self):
        # A condition referenced by no experiment contributes no rows and no surrogate.
        exps = [('e', 'used')]
        conds = {'used': [('s', '=', 0.0)], 'unused': [('v1', '*', 2.0)]}
        cond, exp, surrogate, eids = build_experiment_conditions(
            exps, conds, fit_params={'v1'}, nominal_of=lambda _c, _v: 1.0)
        assert surrogate == set()                       # v1 only in the unused condition
        assert {r.condition_id for r in cond} == {'cond_used'}

    def test_wildtype_named_condition_clashes(self):
        from pybnf.printing import PybnfError
        exps = [('wt', None), ('e', 'wildtype')]
        conds = {'wildtype': [('v1', '*', 2.0)]}
        with pytest.raises(PybnfError, match='wildtype'):
            build_experiment_conditions(exps, conds, fit_params={'v1'},
                                        nominal_of=lambda _c, _v: 1.0)


class TestReservedWildtypeConditionName:
    """A condition named ``wildtype`` would be written as ``cond_wildtype``, the id the exporter
    reserves for its synthesized base condition, and PyBNF 1.8.1's importer dropped every
    ``cond_wildtype`` row (#905). The builders caught the clash only when a fit parameter is
    perturbed AND the base is emitted; the export now refuses the name whenever such a
    condition is exported. ``k`` is fit, ``L`` fixed, so no fit parameter is perturbed here."""

    _MODEL = ('begin model\nbegin parameters\n  k 1\n  L 1\nend parameters\n'
              'begin molecule types\n  A()\nend molecule types\n'
              'begin seed species\n  A() 10\nend seed species\n'
              'begin observables\n  Molecules Atot A()\nend observables\n'
              'begin functions\n  rate() = k*L\nend functions\n'
              'begin reaction rules\n  A() -> 0 rate()\nend reaction rules\nend model\n')

    def _conf(self, tmp_path, conditions, experiments):
        (tmp_path / 'm.bngl').write_text(self._MODEL)
        (tmp_path / 'e.exp').write_text('# time Atot\n0\t10\n1\t5\n2\t2.5\n')
        conf = tmp_path / 'job.conf'
        conf.write_text('edition = 2\njob_type = de\nobjective = sos\nmodel: m.bngl\n'
                        + conditions + experiments + 'loguniform_var = k 0.01 100\n')
        return conf

    def test_wildtype_condition_with_no_fit_parameter_perturbed_is_refused(self, tmp_path):
        conf = self._conf(tmp_path, 'condition: wildtype, perturbations: L = 2\n',
                          'experiment: wt, condition: wildtype, data: e.exp\n')
        with pytest.raises(PybnfError, match=r"Condition 'wildtype' cannot be exported to PEtab"
                                             r".*conditionId 'cond_wildtype'.*Rename the "
                                             r"condition"):
            export_job(conf, tmp_path / 'out')

    def test_wildtype_preequilibration_condition_is_refused(self, tmp_path):
        conf = self._conf(tmp_path, 'condition: wildtype, perturbations: L = 2\n'
                                    'condition: meas, perturbations: L = 1\n',
                          'experiment: e, preequilibrate: wildtype, condition: meas, '
                          'data: e.exp\n')
        with pytest.raises(PybnfError, match="Condition 'wildtype' cannot be exported"):
            export_job(conf, tmp_path / 'out')

    def test_unused_wildtype_condition_does_not_block_the_export(self, tmp_path):
        # An unreferenced condition emits no PEtab rows, so its name clashes with nothing.
        conf = self._conf(tmp_path, 'condition: wildtype, perturbations: L = 2\n',
                          'experiment: e, data: e.exp\n')
        export_job(conf, tmp_path / 'out')
        assert not (tmp_path / 'out' / 'conditions.tsv').exists()

    def test_a_condition_named_cond_wildtype_exports_without_clashing(self, tmp_path):
        # The importer's name for a real-target cond_wildtype (#905) re-exports as
        # cond_cond_wildtype, clear of the reserved id.
        conf = self._conf(tmp_path, 'condition: cond_wildtype, perturbations: L = 2\n',
                          'experiment: wt, condition: cond_wildtype, data: e.exp\n')
        export_job(conf, tmp_path / 'out')
        cells = {(r['conditionId'], r['targetId'], r['targetValue'])
                 for r in _tsv_rows(tmp_path / 'out' / 'conditions.tsv')}
        assert cells == {('cond_cond_wildtype', 'L', '2')}


# ---------------------------------------------------------------------------
# 5. Documented boundaries raise (in code, not silently mis-exported). The confs are
# all on the new-era surface (model: / experiment: / data:), since the exporter now
# refuses the legacy linkage (ADR-0028 Chunk 5c).
# ---------------------------------------------------------------------------

def _boundary_conf(tmp_path, body):
    """A new-era boundary conf using the absolute DEMO model/data (most boundaries raise
    before any file is read; the few that reach the data read find real files). ``body`` is
    the boundary-triggering line(s) -- objective/noise + a free parameter."""
    conf = tmp_path / 'job.conf'
    conf.write_text(
        f"edition = 2\njob_type = de\n"
        f"model: {DEMO_DIR / DEMO_MODEL}\n"
        f"experiment: e, data: {DEMO_DIR / 'par1.exp'}\n"
        + body)
    return conf


class TestBoundaries:

    def test_sbml_model_not_implemented(self, tmp_path):
        # demo_xml.conf references parabola.xml -> BNGL-only chunk (or legacy) raises.
        with pytest.raises(NotImplementedError):
            export_job(DEMO_DIR / 'demo_xml.conf', tmp_path)

    def test_legacy_edition_job_is_refused(self, tmp_path):
        # PEtab v2 interop is new-era only: a legacy conf (no edition, legacy objfunc)
        # is refused -- the user must modernize (edition >= 2 + the objective surface).
        conf = tmp_path / 'job.conf'
        conf.write_text(
            f"model = {DEMO_DIR / 'parabola.bngl'} : {DEMO_DIR / 'par1.exp'}\n"
            "fit_type = de\nobjfunc = chi_sq\n"
            "uniform_var = v1__FREE 0 10\n")
        with pytest.raises(NotImplementedError):
            export_job(conf, tmp_path / 'out')

    def test_legacy_data_linkage_is_refused(self, tmp_path):
        # 'Refuse legacy everything' (ADR-0028 Chunk 5c): under edition 2 a legacy data
        # binding (model = X : Y.exp, no experiment:) is refused -- the exporter reads only
        # the new-era experiment:/data: surface.
        conf = tmp_path / 'job.conf'
        conf.write_text(
            f"edition = 2\njob_type = de\nobjective = chi_sq\n"
            f"model = {DEMO_DIR / 'parabola.bngl'} : {DEMO_DIR / 'par1.exp'}\n"
            "uniform_var = v1__FREE 0 10\n")
        with pytest.raises(NotImplementedError, match='new-era'):
            export_job(conf, tmp_path / 'out')

    def test_mixed_legacy_and_new_era_is_refused(self, tmp_path):
        # A legacy mutant alongside the new experiment: surface is refused (it would
        # otherwise be silently ignored on export).
        conf = tmp_path / 'job.conf'
        conf.write_text(
            f"edition = 2\njob_type = de\nobjective = chi_sq\n"
            f"model: {DEMO_DIR / DEMO_MODEL}\n"
            f"experiment: e, data: {DEMO_DIR / 'par1.exp'}\n"
            f"mutant = parabola_v2 m v1*2 : {DEMO_DIR / 'par1.exp'}\n"
            "uniform_var = v1__FREE 0 10\n")
        with pytest.raises(NotImplementedError, match='mix'):
            export_job(conf, tmp_path / 'out')

    @pytest.mark.parametrize('line', [
        'uniform_var = v1 0 10 u', 'loguniform_var = v1 0.1 10 u'])
    def test_unbounded_flag_is_refused(self, tmp_path, line):
        # End to end: the exporter used to read p1/p2 and drop the flag, so this conf --
        # which declares a search free to leave [0, 10] -- exported to a table byte-identical
        # to the bounded spelling, silently constraining the fit a re-import would run
        # (#736). Both flag-bearing families raise.
        conf = _demo_job(tmp_path, replace=(_V1_VAR, line))
        with pytest.raises(NotImplementedError, match='unbounded'):
            export_job(conf, tmp_path / 'out')

    def test_explicit_bounded_flag_exports_as_the_bare_declaration(self, tmp_path):
        # The other half of the flag is unchanged: 'b' means what leaving it off means, and
        # passing it through the FreeParameter must not perturb the emitted table.
        export_job(DEMO_CONF, tmp_path / 'bare')
        export_job(_demo_job(tmp_path, replace=(_V1_VAR, _V1_VAR + ' b')),
                   tmp_path / 'flagged')
        assert (tmp_path / 'flagged' / 'parameters.tsv').read_text() == \
            (tmp_path / 'bare' / 'parameters.tsv').read_text()

    def test_modern_edition_without_objective_is_refused(self, tmp_path):
        # New era has no implicit chi_sq default: an edition-2 job must name its objective.
        with pytest.raises(NotImplementedError):
            export_job(_boundary_conf(tmp_path, "uniform_var = v1 0 10\n"),
                       tmp_path / 'out')

    def test_constraint_experiment_is_refused(self, tmp_path):
        # BPSL constraints (.con/.prop) are PyBNF-native qualitative fitting with no core-PEtab
        # representation (ADR-0028 addendum): an experiment whose data: carries one is refused
        # rather than mis-exported (dropping it would export a different, weaker fit). The
        # fitter still runs the job; only export is refused.
        (tmp_path / 'c.prop').write_text('x > 0 always weight 1\n')
        conf = tmp_path / 'job.conf'
        conf.write_text(
            f"edition = 2\njob_type = de\nobjective = chi_sq\n"
            f"model: {DEMO_DIR / DEMO_MODEL}\n"
            f"experiment: e, data: {DEMO_DIR / 'par1.exp'}, {tmp_path / 'c.prop'}\n"
            "uniform_var = v1 0 10\n")
        with pytest.raises(NotImplementedError, match='constraint'):
            export_job(conf, tmp_path / 'out')

    def test_per_observable_normalization_is_refused(self, tmp_path):
        # Normalization (peak/init/zero/unit) is a PyBNF *prediction* transform -- a
        # whole-trajectory reduction of a predicted observable with no PEtab v2 operator
        # (ADR-0053, #444). An experiment carrying it is refused rather than mis-exported:
        # silently dropping it would emit a problem that scores the raw, un-normalized
        # columns -- a different objective (the same fail-loud stance as cumulative).
        with pytest.raises(NotImplementedError, match='normaliz'):
            export_job(_boundary_conf(
                tmp_path, "objective = chi_sq\nuniform_var = v1 0 10\nnormalization x = peak\n"),
                tmp_path / 'out')

    def test_whole_fit_normalization_is_refused(self, tmp_path):
        # The whole-fit form (normalization = <type>) is equally inexpressible in PEtab.
        with pytest.raises(NotImplementedError, match='normaliz'):
            export_job(_boundary_conf(
                tmp_path, "objective = chi_sq\nuniform_var = v1 0 10\nnormalization = init\n"),
                tmp_path / 'out')

    def test_floor_normalization_is_refused(self, tmp_path):
        # ADR-0066 (#479): floor (x + rho*max(x)) is a whole-series offset, equally non-pointwise.
        with pytest.raises(NotImplementedError, match='normaliz'):
            export_job(_boundary_conf(
                tmp_path, "objective = chi_sq\nuniform_var = v1 0 10\nnormalization x = floor 0.03\n"),
                tmp_path / 'out')

    def test_analytic_scale_is_refused(self, tmp_path):
        # A whole-fit `scale` compiles `normalization` to None (scale is not a Data transform),
        # so the export check must key off the `analytic_scale` config, not `normalization` alone.
        with pytest.raises(NotImplementedError, match='normaliz'):
            export_job(_boundary_conf(
                tmp_path, "objective = chi_sq\nuniform_var = v1 0 10\nnormalization = scale\n"),
                tmp_path / 'out')

    @pytest.mark.parametrize('conf_name, model', [
        ('demo_bng_v2.conf', 'parabola_v2'), ('demo_xml_v2.conf', 'parabola')])
    def test_postprocess_script_is_refused(self, tmp_path, monkeypatch, conf_name, model):
        # #899: a `postprocess` script transforms each named simulation before the fitter scores
        # it (Result.postprocess_data). An arbitrary Python function of the prediction has no
        # PEtab v2 form, so the export used to write the bare model column -- a problem whose
        # optimum was the untransformed one -- and say nothing. The fitter applies the key to a
        # BNGL and an SBML model alike, so both are refused. The first half of the test is the
        # fitter's side: it does map the experiment to the script, so the key is live.
        import shutil

        from pybnf.parse import load_config
        job = tmp_path / 'job'
        shutil.copytree(DEMO_DIR, job)
        (job / 'pp.py').write_text(
            "def postprocess(data):\n"
            "    data.data[:, data.cols['y']] *= 10\n"
            "    return data\n")
        conf = job / conf_name
        conf.write_text(conf.read_text() + 'postprocess = pp.py par1\n')
        monkeypatch.chdir(job)
        fitted = load_config(conf_name)
        assert fitted.postprocessing == {(model, 'par1'): str(job / 'pp.py')}
        with pytest.raises(NotImplementedError, match=r"'postprocess' script \('pp.py' on 'par1'\)"):
            export_job(conf, tmp_path / 'out')
        assert not (tmp_path / 'out' / 'observables.tsv').exists()

    @pytest.mark.parametrize('objfunc', ['neg_bin', 'neg_bin_dynamic', 'score'])
    def test_petab_inexpressible_objective_not_implemented(self, tmp_path, objfunc):
        # neg_bin was removed from PEtab v2; score (the direct_pass successor) is not a
        # likelihood. All are named on the modern `objective` key.
        with pytest.raises(NotImplementedError):
            export_job(_boundary_conf(
                tmp_path, f"objective = {objfunc}\nuniform_var = v1 0 10\n"),
                tmp_path / 'out')

    def test_implicit_dynamic_sigma_objective_not_implemented(self, tmp_path):
        # A declared `fit` noise scale now exports (#439); chi_sq_dynamic is the remaining
        # boundary because its free sigma is an IMPLICIT `sigma__FREE` the user never declared,
        # so there are no bounds/prior to write as a PEtab estimated parameter.
        with pytest.raises(NotImplementedError, match='sigma__FREE'):
            export_job(_boundary_conf(
                tmp_path, "objective = chi_sq_dynamic\nuniform_var = v1 0 10\n"),
                tmp_path / 'out')

    def test_legacy_free_marker_free_parameter_is_rejected(self, tmp_path):
        # New-era binds by id (ADR-0034): a free parameter must be a model parameter id.
        # A legacy '*__FREE' name matches no id in the bare model -> the migration error
        # (mirroring config._check_variable_correspondence_modern), with a bind-by-id hint.
        from pybnf.printing import PybnfError
        with pytest.raises(PybnfError, match='__FREE'):
            export_job(_boundary_conf(
                tmp_path, "objective = chi_sq\nuniform_var = v1__FREE 0 10\n"),
                tmp_path / 'out')

    @pytest.mark.parametrize('token', ['kl', 'wasserstein'])
    def test_profile_objective_not_implemented(self, tmp_path, token):
        # Column-joint profile objectives have no per-observable PEtab noise -- they must
        # raise, NOT silently fall through to a default.
        with pytest.raises(NotImplementedError):
            export_job(_boundary_conf(
                tmp_path, f"profile_objective = {token}\nuniform_var = v1 0 10\n"),
                tmp_path / 'out')

    def test_per_observable_noise_model_override_exports_per_column(self, tmp_path):
        # A per-observable noise_model override now exports (ADR-0045): each column takes its
        # own sigma source (its override, else the whole-fit base), no longer a deferred raise.
        out = tmp_path / 'out'
        export_job(_boundary_conf(
            tmp_path,
            "noise_model = gaussian, sigma = fix_at 1\n"     # whole-fit base -> column y
            "noise_model x = gaussian, sigma = fix_at 2\n"   # override -> column x
            "uniform_var = v1 0 10\n"),
            out)
        noise = {r['observableId']: r['noiseFormula'] for r in _tsv_rows(out / 'observables.tsv')}
        assert noise == {'obs_x': '2', 'func_y': '1'}        # the override on x, the base on y
        assert _petab_validation_errors(out / 'problem.yaml') == []

    def test_mean_centered_noise_model_not_implemented(self, tmp_path):
        # PEtab v2 is median-only; a mean-centered noise model on a family whose mean is not
        # its median has no representation. (This test used a linear gaussian line until #898;
        # there the mean IS the median, and that case now exports -- TestNoiseLocation.)
        with pytest.raises(NotImplementedError, match="location = mean.*'lnnormal'"):
            export_job(_boundary_conf(
                tmp_path,
                "noise_model = lnnormal, sigma = fix_at 1, location = mean\n"
                "uniform_var = v1 0 10\n"),
                tmp_path / 'out')

    def test_time_error_marginalization_not_implemented(self, tmp_path):
        # A time_error clause (ADR-0112, #587) says the reported times are not exact: the
        # objective integrates each observation over a prior on its true sampling time, and
        # config.py swaps the whole objective for a MarginalizedTimeObjective. A PEtab
        # measurements row carries one exact time, so there is nothing to write it as --
        # exporting emitted a problem scored at the nominal times by the ordinary likelihood,
        # a different statistical model, and said nothing (#738). Its sibling in the same
        # noise_model grammar, `cumulative`, was guarded here all along.
        with pytest.raises(NotImplementedError, match='time_error'):
            export_job(_boundary_conf(
                tmp_path,
                "noise_model = gaussian, sigma = fix_at 1, "
                "time_error = truncated_normal, sigma_t = fix_at 0.5\n"
                "uniform_var = v1 0 10\n"),
                tmp_path / 'out')

    def test_per_observable_time_error_is_also_refused(self, tmp_path):
        # The whole-fit form is the only one a job can currently run (_maybe_marginalize_time
        # defers per-observable time priors), but the exporter reads the RAW config, so the
        # refusal keys on the ('time_error', observable) key rather than on the shape that
        # happens to be reachable today -- and names the observable it found.
        with pytest.raises(NotImplementedError, match=r"time_error|\['x'\]"):
            export_job(_boundary_conf(
                tmp_path,
                "noise_model = gaussian, sigma = fix_at 1\n"
                "noise_model x = gaussian, sigma = fix_at 2, "
                "time_error = uniform, sigma_t = fix_at 0.5\n"
                "uniform_var = v1 0 10\n"),
                tmp_path / 'out')

    def test_the_same_job_without_the_time_clause_exports(self, tmp_path):
        # The control: everything else about the conf is exportable, so the refusal above is
        # the time clause and not some other property of the fixture.
        export_job(_boundary_conf(
            tmp_path,
            "noise_model = gaussian, sigma = fix_at 1\n"
            "uniform_var = v1 0 10\n"),
            tmp_path / 'out')
        assert (tmp_path / 'out' / 'parameters.tsv').is_file()

    def test_cumulative_prediction_transform_not_implemented(self, tmp_path):
        # The cumulative->incident differencing (ADR-0051, #418) is a PyBNF prediction
        # transform with no PEtab v2 representation: refuse rather than silently export a
        # problem that scores the raw cumulative columns (a different objective). The
        # offending observable is named in the error.
        with pytest.raises(NotImplementedError, match='cumulative'):
            export_job(_boundary_conf(
                tmp_path,
                "noise_model = gaussian, sigma = fix_at 1\n"
                "noise_model x = gaussian, sigma = fix_at 2, cumulative\n"
                "uniform_var = v1 0 10\n"),
                tmp_path / 'out')


# ---------------------------------------------------------------------------
# #898: the global noise_location key. The fitter applies it after building the objective
# (Configuration._load_obj_func -> set_default_location), so it decides the whole-fit noise
# model's location whatever the line says, and it never reaches a per-observable override.
# The exporter used to read only the line or token, so `objective = lnnormal` plus
# `noise_location = mean` exported byte-identical to the median job. The oracle throughout is
# the hand-written likelihood, evaluated with numpy on a fixed simulation of the parabola.
# ---------------------------------------------------------------------------

_POSITIVE_Y = (5.0, 8.0, 12.0, 17.0, 22.0)


def _noise_location_job(d, noise_lines):
    """The issue's job: the demo parabola, one experiment of positive data, ``noise_lines``.
    The data carry a ``y_SD`` column (0.5) only when the noise source reads it: under a
    ``fix_at`` sigma the objective treats ``y_SD`` as one more column to match against the
    simulation, and there is none."""
    import shutil
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy(DEMO_DIR / DEMO_MODEL, d)
    sd = 'fix_at' not in noise_lines
    (d / 'positive.exp').write_text(
        ('# time y y_SD\n' if sd else '# time y\n')
        + ''.join(f'{t} {y}' + (' 0.5\n' if sd else '\n')
                  for t, y in zip(range(11, 16), _POSITIVE_Y)))
    conf = d / 'job.conf'
    conf.write_text(
        'edition = 2\njob_type = de\npopulation_size = 8\nmax_iterations = 5\n'
        f'model: {DEMO_MODEL}\nexperiment: positive, data: positive.exp\n' + noise_lines
        + 'uniform_var = v1 0.1 10\nuniform_var = v2 0.1 10\nuniform_var = v3 0.1 10\n')
    return conf


class TestNoiseLocation:

    # A fixed simulation of y at the data times: x = t - 10, y = 0.5 x^2 + x + 3.
    T = np.arange(11.0, 16.0)
    F = 0.5 * (T - 10) ** 2 + (T - 10) + 3
    Y = np.array(_POSITIVE_Y)
    S = 0.5

    def _fitter_objective(self, conf, monkeypatch):
        """The fitter's own objective for ``conf``, scored on the fixed simulation."""
        from pybnf.parse import load_config
        monkeypatch.chdir(conf.parent)
        obj = load_config(conf.name).obj
        sim = Data.from_columns(np.column_stack([self.T, self.T - 10, self.F]),
                                ['time', 'x', 'y'], indvar='time')
        return obj.evaluate(sim, Data(file_name=str(conf.parent / 'positive.exp')))

    def _lnnormal(self, shift):
        mu = np.log(self.F) - shift
        return float(np.sum(0.5 * ((np.log(self.Y) - mu) / self.S) ** 2))

    @pytest.mark.parametrize('noise_lines', [
        'objective = lnnormal\nnoise_location = mean\n',
        'noise_model = lnnormal, sigma = fix_at 0.5\nnoise_location = mean\n',
        # The key overrides the line's own field in the fitter, so this job is mean-centred too.
        'noise_model = lnnormal, sigma = fix_at 0.5, location = median\nnoise_location = mean\n',
    ])
    def test_noise_location_mean_on_lnnormal_is_refused(self, tmp_path, monkeypatch,
                                                         noise_lines):
        conf = _noise_location_job(tmp_path / 'job', noise_lines)
        # The fit is mean-centred: mu = ln f - sigma^2/2, not PEtab's median mu = ln f.
        fitted = self._fitter_objective(conf, monkeypatch)
        assert fitted == pytest.approx(self._lnnormal(self.S ** 2 / 2), rel=1e-12)
        assert fitted != pytest.approx(self._lnnormal(0.0), rel=1e-3)
        with pytest.raises(NotImplementedError, match=r"noise_location = mean.*'lnnormal'"):
            export_job(conf, tmp_path / 'out')

    def test_noise_location_median_overrides_a_mean_line(self, tmp_path, monkeypatch):
        # The reverse precedence: the line says mean, the key says median, and the fitter scores
        # the median -- which PEtab's log-normal is exactly, so the export goes through.
        conf = _noise_location_job(
            tmp_path / 'job',
            'noise_model = lnnormal, sigma = fix_at 0.5, location = mean\n'
            'noise_location = median\n')
        assert self._fitter_objective(conf, monkeypatch) == pytest.approx(
            self._lnnormal(0.0), rel=1e-12)
        export_job(conf, tmp_path / 'out')
        (row,) = _tsv_rows(tmp_path / 'out' / 'observables.tsv')
        assert (row['noiseDistribution'], row['noiseFormula']) == ('log-normal', '0.5')

    @pytest.mark.parametrize('family, param', [('gaussian', 'sigma'), ('laplace', 'scale')])
    @pytest.mark.parametrize('spelling', ['key', 'line'])
    def test_mean_on_a_linear_family_exports_the_median_problem_exactly(
            self, tmp_path, monkeypatch, family, param, spelling):
        # On the linear scale a Gaussian or Laplace is symmetric: its mean IS its median, the
        # moment offset is exactly 0.0, and the fitter's mean-centred likelihood is PEtab's
        # median one to the bit. So `mean` there exports -- by either spelling -- and the export
        # is the median job's, byte for byte. (The line spelling was refused before #898.)
        base = f'noise_model = {family}, {param} = fix_at 0.5'
        mean_lines = (f'{base}\nnoise_location = mean\n' if spelling == 'key'
                      else f'{base}, location = mean\n')
        mean_conf = _noise_location_job(tmp_path / 'mean', mean_lines)
        median_conf = _noise_location_job(tmp_path / 'median', f'{base}\n')
        fitted_mean = self._fitter_objective(mean_conf, monkeypatch)
        fitted_median = self._fitter_objective(median_conf, monkeypatch)
        assert fitted_mean == fitted_median
        export_job(mean_conf, tmp_path / 'out_mean')
        export_job(median_conf, tmp_path / 'out_median')
        for name in ('parameters.tsv', 'observables.tsv', 'measurements.tsv', DEMO_MODEL):
            assert ((tmp_path / 'out_mean' / name).read_bytes()
                    == (tmp_path / 'out_median' / name).read_bytes())
        # Score the exported tables by hand with PEtab's median likelihood: it is the fit's.
        (obs,) = _tsv_rows(tmp_path / 'out_mean' / 'observables.tsv')
        assert obs['noiseDistribution'] == ('normal' if family == 'gaussian' else 'laplace')
        rows = _tsv_rows(tmp_path / 'out_mean' / 'measurements.tsv')
        t = np.array([float(r['time']) for r in rows])
        y = np.array([float(r['measurement']) for r in rows])
        pred = 0.5 * (t - 10) ** 2 + (t - 10) + 3
        scale = float(obs['noiseFormula'])
        by_hand = (np.sum(0.5 * ((y - pred) / scale) ** 2) if family == 'gaussian'
                   else np.sum(np.abs(y - pred) / scale))
        assert fitted_mean == pytest.approx(by_hand, rel=1e-12)

    def test_noise_location_does_not_reach_a_per_observable_override(
            self, tmp_path, monkeypatch):
        # The key sets only the whole-fit default; the y column's lnnormal override keeps its own
        # (median) location in the fitter. So the export -- y as a median log-normal -- is exact,
        # and the refusal must not fire: it matches the reach of the key, not its presence.
        conf = _noise_location_job(
            tmp_path / 'job',
            'noise_model = gaussian, sigma = fix_at 1\n'
            'noise_model y = lnnormal, sigma = fix_at 0.5\n'
            'noise_location = mean\n')
        assert self._fitter_objective(conf, monkeypatch) == pytest.approx(
            self._lnnormal(0.0), rel=1e-12)
        export_job(conf, tmp_path / 'out')
        (row,) = _tsv_rows(tmp_path / 'out' / 'observables.tsv')
        assert (row['observableId'], row['noiseDistribution']) == ('func_y', 'log-normal')

    def test_an_sbml_job_is_held_to_the_same_rule(self, tmp_path):
        # The key is read off the objective, not the model, so an SBML job is refused the same way.
        import shutil
        job = tmp_path / 'job'
        shutil.copytree(DEMO_DIR, job)
        conf = job / 'demo_xml_v2.conf'
        conf.write_text(conf.read_text().replace('objective = chi_sq', 'objective = lnnormal')
                        + 'noise_location = mean\n')
        with pytest.raises(NotImplementedError, match=r"noise_location = mean.*'lnnormal'"):
            export_job(conf, tmp_path / 'out')

    def test_a_bad_noise_location_is_refused_as_the_fitter_refuses_it(self, tmp_path):
        conf = _noise_location_job(tmp_path / 'job',
                                   'objective = lnnormal\nnoise_location = mode\n')
        with pytest.raises(PybnfError, match="noise_location must be 'mean' or 'median'"):
            export_job(conf, tmp_path / 'out')


class TestCleanModelUnit:

    def test_a_model_without_actions_is_carried_verbatim(self):
        # New-era binds by id (ADR-0034): the model already carries bare ids with real
        # nominals, so an edition-2 model with no actions is exported exactly as written.
        src = "begin model\n begin parameters\n  k1 3\n end parameters\nend model\n"
        assert clean_model_for_petab(src) == src

    def test_a_leftover_simulate_is_refused_naming_the_line(self):
        # #969: an edition-2 model's actions may be only its network definition. The leftover
        # simulate on line 8 (the file's own numbering, checked below) is refused, not dropped.
        src = (
            "begin model\n begin parameters\n  k1 3\n end parameters\n"
            "end model\n\nbegin actions\n simulate({})\nend actions\n")
        assert src.splitlines()[7] == ' simulate({})'     # 1-based line 8
        with pytest.raises(PybnfError,
                           match=r"Model file 'm\.bngl' carries BNGL actions .* line 8: simulate"):
            clean_model_for_petab(src, 'm.bngl')

    def test_legacy_free_marker_is_rejected(self):
        # A model still carrying a legacy __FREE marker was not modernized; the exporter
        # refuses it (rather than ship a dangling v1__FREE symbol into PEtab) -- ADR-0034.
        from pybnf.printing import PybnfError
        src = "begin model\n begin parameters\n  k1 k1__FREE\n end parameters\nend model\n"
        with pytest.raises(PybnfError, match='__FREE'):
            clean_model_for_petab(src)

    def test_generate_network_cap_survives_actions_strip(self):
        # #485: generate_network is a network-definition directive, not a simulation action.
        # Its finiteness cap (max_stoich / max_agg / max_iter) is what keeps a rule-based
        # network finite, so the cleaner keeps the directive verbatim while dropping the
        # simulate action (PEtab drives simulation from the measurement times instead).
        src = (
            "begin model\n begin parameters\n  k1 3\n end parameters\nend model\n\n"
            "begin actions\n"
            "  generate_network({overwrite=>1,max_stoich=>{EGF=>4,EGFR=>4}})\n"
            "end actions\n")
        out = clean_model_for_petab(src)
        assert 'generate_network({overwrite=>1,max_stoich=>{EGF=>4,EGFR=>4}})' in out
        assert 'max_stoich' in out                        # the cap itself, verbatim
        assert 'k1 3' in out                              # the model body is untouched
        # Idempotent: re-cleaning an already-clean model keeps the cap unchanged.
        assert clean_model_for_petab(out) == out

    def test_a_simulation_only_actions_block_is_refused_line_by_line(self):
        # The legacy leftovers the #900 export used to drop (a simulation, a reset, a file
        # write) are each named with their own line (#969). The cleaner reads the model with the
        # fitter's own scanner, which needs a parameters block (the fitter refuses a model
        # without one).
        src = ("begin model\nbegin parameters\n k1 3\nend parameters\nend model\n\n"
               "begin actions\n simulate({})\n resetConcentrations()\n writeXML()\n"
               "end actions\n")
        numbered = {i + 1: ln.strip() for i, ln in enumerate(src.splitlines())}
        assert (numbered[8], numbered[9], numbered[10]) == (
            'simulate({})', 'resetConcentrations()', 'writeXML()')
        with pytest.raises(PybnfError, match=r'line 8: simulate\(\{\}\); line 9: '
                           r'resetConcentrations\(\); line 10: writeXML\(\)\. In an edition-2'):
            clean_model_for_petab(src)

    def test_commented_generate_network_is_not_kept(self):
        # A commented-out '# generate_network(...)' is documentation, not a live directive: it
        # must not resurrect the block (consistent with pset.py's BNGLModel scanner, #473).
        src = ("begin model\nbegin parameters\n k1 3\nend parameters\nend model\n\n"
               "begin actions\n# generate_network({overwrite=>1})\nend actions\n")
        out = clean_model_for_petab(src)
        assert 'begin actions' not in out and 'generate_network' not in out

    def test_parse_model_captures_function_bodies(self):
        # Phase A (ADR-0035): parse_model records each global function's body verbatim;
        # function_names is exactly the body keys; a function WITH arguments (not the
        # inlinable zero-arg convention) is named but yields an empty, non-inlinable body.
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin functions\n f() = (a + b)/c\n h = a*2\n g(x) = x^2\nend functions\n')
        assert ent.function_bodies == {'f': '(a + b)/c', 'h': 'a*2', 'g': ''}
        assert ent.function_names == frozenset({'f', 'h', 'g'})


# ---------------------------------------------------------------------------
# 4''. Grammar hardening (#437): the reader is pinned to the BNGL reference in
#      BNG_vscode_extension/docs/bngl-grammar.md -- block aliases and the seed-
#      species '$' clamp are the cases the canonical-only scanner used to miss.
# ---------------------------------------------------------------------------

class TestBnglGrammarHardening:

    def test_seed_species_dollar_clamp_is_stripped(self):
        # SeedSpeciesDefn = ["$"], Species, WS, MathExpression -- the '$' fixes the
        # concentration but is not part of the species identity, so the enumerated
        # state variable is the bare pattern (attached '$A()' and spaced '$ A()' both).
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin seed species\n $A() 100\n $ B() 0\n C() 5\nend seed species\n')
        assert ent.seed_species == frozenset({'A()', 'B()', 'C()'})
        assert '$A()' not in ent.seed_species        # the marker never leaks into the id

    def test_rejected_block_aliases_are_not_honored(self):
        # The grammar doc lists `molecules`/`rules` as aliases, but BNG2.pl 2.9.3
        # REJECTS both ("Could not process block type"); only `species` is real.
        # Matching the reference implementation, the reader must NOT treat
        # `begin molecules`/`begin rules` as their canonical blocks (else it would
        # accept models BNG2.pl refuses).
        from pybnf.petab._bngl import parse_model
        ent = parse_model('begin molecules\n A()\n B(x)\nend molecules\n')
        assert ent.molecule_type_names == frozenset()   # `molecules` not an alias

    def test_line_continuation_is_joined(self):
        # A trailing `\` continues the logical line (BNG2.pl readFile). Without
        # joining, a continued parameter reads as the value '\' (the corpus bug
        # this closes); the join concatenates directly -- no space -- so a token
        # split across the break rejoins (`1e\`+`3` -> `1e3`), matching BNG2.pl.
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin parameters\n'
            '  minusb = \\\n(p4-1)/(p4*(1+p2))\n'   # continued expression value
            '  r 1e\\\n3\n'                          # token split -> 1e3, no space
            '  a = 1+\\\n2+\\\n3\n'                  # chained continuation
            'end parameters\n')
        assert ent.parameters['minusb'] == '(p4-1)/(p4*(1+p2))'
        assert ent.parameters['r'] == '1e3'
        assert ent.parameters['a'] == '1+2+3'

    def test_backslash_in_comment_is_not_a_continuation(self):
        # BNG2.pl strips the comment before testing for a trailing `\`, so a `\`
        # living inside a comment must not swallow the next line.
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin parameters\n k 1 # note \\\n j 2\nend parameters\n')
        assert ent.parameters == {'k': '1', 'j': '2'}

    def test_indexed_declarations(self):
        # Legacy `.net`-style leading index (LineLabel = {Digit}, WS): the index
        # must not be read as the name. (corpus: example1/egfr_tutorial/Chattaraj)
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin parameters\n 1 L0 1\n 2 R0 2\nend parameters\n'
            'begin seed species\n 1 A() 100\n 2 B() 50\nend seed species\n')
        assert ent.parameters == {'L0': '1', 'R0': '2'}    # index dropped, real names
        assert ent.seed_species == frozenset({'A()', 'B()'})

    def test_labeled_seed_species(self):
        # Named line label (LineLabel = Name, ":"): `CD14: CD14(...)` -- the label,
        # which here even equals the molecule name, must not be read as the species.
        # (corpus: An_2009). Label is stripped before the `$` clamp.
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin seed species\n'
            ' CD14: CD14(TLR4,MD2) v1\n'
            ' clamp: $MD2(x~0) v2\n'
            'end seed species\n')
        assert ent.seed_species == frozenset({'CD14(TLR4,MD2)', 'MD2(x~0)'})

    def test_line_label_does_not_over_strip(self):
        # A normal `name value` param and an `@compartment:` species must be left
        # alone -- a compartment prefix carries `@`, so it is not a bare Name label.
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin parameters\n NA = 6.02e23\n k1 1.0\nend parameters\n'
            'begin seed species\n @PM:Rec() 100\nend seed species\n')
        assert ent.parameters == {'NA': '6.02e23', 'k1': '1.0'}
        assert ent.seed_species == frozenset({'@PM:Rec()'})   # compartment kept

    def test_seed_species_block_alias(self):
        # `begin species` is BNG's short alias for `begin seed species` -- and the
        # '$' clamp is stripped under the alias spelling too.
        from pybnf.petab._bngl import parse_model
        ent = parse_model('begin species\n $A() 100\n B() 0\nend species\n')
        assert ent.seed_species == frozenset({'A()', 'B()'})

    def test_alias_does_not_shadow_the_canonical_block(self):
        # The `species` alias must not swallow the *other* block whose name it is a
        # substring of: `seed species` and `molecule types` stay distinct namespaces.
        from pybnf.petab._bngl import parse_model
        ent = parse_model(
            'begin molecule types\n Counter()\nend molecule types\n'
            'begin seed species\n $Counter() 1\nend seed species\n')
        assert ent.molecule_type_names == frozenset({'Counter'})
        assert ent.seed_species == frozenset({'Counter()'})

    def test_bnglmodel_names_a_clamped_species_once(self, tmp_path):
        # A clamped seed species is written $A() in the network file, and that is the name the
        # exporter's mapping table uses (PEtab v2 requires the network's names). libpetab
        # releases that read the model text drop the $; from PEtab-dev/libpetab-python#663 on,
        # BnglModel reads the model through BNG2.pl and keeps it, as the network does. Either
        # way the species is a state variable under exactly one of the two names.
        bngl_model = pytest.importorskip('petab.v2.models.bngl_model')
        path = tmp_path / 'clamp.bngl'
        path.write_text('begin model\nbegin molecule types\n A()\nend molecule types\n'
                        'begin seed species\n $A() 100\nend seed species\nend model\n')
        model = bngl_model.BnglModel.from_file(path, model_id='m')
        if hasattr(bngl_model, 'BngError'):   # reads the model through BNG2.pl (#663)
            _bng2_or_skip()
            assert model.is_state_variable('$A()') and not model.is_state_variable('A()')
        else:
            assert model.is_state_variable('A()') and not model.is_state_variable('$A()')


# ---------------------------------------------------------------------------
# 4'. petab's native BnglModel, pinned at the ABC seam the exporter relies on
#     (ADR-0026). PyBNF's local adapter and its register_bngl() monkeypatch were
#     retired in #591 once petab 0.9.0 shipped the loader upstream; these are the
#     model-level semantics the table oracle checks externally, asserted method by
#     method, as verified against BNG2.pl when the adapter was written.
# ---------------------------------------------------------------------------

class TestNativeBnglModel:

    @pytest.fixture
    def model(self, tmp_path):
        # petab's BnglModel parsed from the exported (cleaned, numeric-nominal) demo
        # model -- the same file Problem.from_yaml loads.
        pytest.importorskip('petab')
        from petab.v2.models.bngl_model import BnglModel
        from pybnf.petab.export import export_job
        out = tmp_path / 'p'
        export_job(DEMO_CONF, out)
        return BnglModel.from_file(out / DEMO_MODEL)

    def test_petab_ships_the_bngl_loader_natively(self):
        # The #591 trigger, pinned: stock petab (>= 0.9.0) knows `bngl`. Were this
        # to fail, the installed petab predates the native loader and every
        # `language: bngl` oracle in this file would raise "Unknown model format".
        pytest.importorskip('petab')
        import petab.v2.models as models
        assert 'bngl' in models.known_model_types

    def test_parameter_ids_and_values(self, model):
        # The exported model is carried verbatim (ADR-0034), so the parameter values are
        # the model's real nominals (parabola_v2.bngl: v1 0.5, v2 1, v3 3), not the old
        # synthetic bounds-midpoint the marker-strip used to substitute.
        assert set(model.get_parameter_ids()) == {'v1', 'v2', 'v3'}
        assert model.get_parameter_value('v1') == 0.5
        assert dict(model.get_free_parameter_ids_with_values()) == \
            {'v1': 0.5, 'v2': 1.0, 'v3': 3.0}

    def test_get_parameter_value_unknown_raises_valueerror(self, model):
        with pytest.raises(ValueError):
            model.get_parameter_value('nope')

    def test_a_parameter_defined_by_others_never_reports_a_value(self, tmp_path):
        # The demo model above is all literals, so nothing here pinned what petab
        # does with `kon  koff/Kd`. That is the case PyBNF depends on: a parameter
        # defined by other parameters has no value the model file can settle,
        # because a PEtab parameter table may override or estimate what it depends
        # on, and a value handed out here would reach a simulator as a constant
        # that overrides the model's own expression. PyBNF's own exporter already
        # refuses to give such a parameter a nominal value (_numeric_nominal), and
        # petab must not contradict it. Released petab 0.9.0 refuses with
        # NotImplementedError and PEtab-dev/libpetab-python#517 refuses with
        # ValueError; both leave it out of the free-value list, which is the part
        # that matters. Nothing in pybnf/ calls these two methods, and the petab
        # version is a range that CI re-resolves on every run, so this test is the
        # only thing that would notice petab starting to report a value.
        pytest.importorskip('petab')
        from petab.v2.models.bngl_model import BnglModel
        model_file = tmp_path / 'derived.bngl'
        model_file.write_text(
            'begin model\n'
            'begin parameters\n'
            '  koff  0.1\n'
            '  Kd    5.0\n'
            '  kon   koff/Kd\n'
            'end parameters\n'
            'end model\n'
        )
        model = BnglModel.from_file(model_file)
        free = dict(model.get_free_parameter_ids_with_values())
        assert 'kon' not in free
        assert free['koff'] == 0.1  # a literal is still reported
        with pytest.raises((ValueError, NotImplementedError)):
            model.get_parameter_value('kon')

    def test_has_entity_spans_full_declared_namespace(self, model):
        # parameter, observable, global function, molecule type -- all model entities.
        for ent in ('v1', 'x', 'y', 'counter'):
            assert model.has_entity_with_id(ent)
        # prefixed PEtab ids + an unknown are NOT model entities (no shadow).
        for non in ('obs_x', 'func_y', 'nope'):
            assert not model.has_entity_with_id(non)

    def test_symbol_allowed_is_the_paramlist_only(self, model):
        # parameters u observables u global functions (verified vs BNG2.pl).
        for sym in ('x', 'y', 'v1'):
            assert model.symbol_allowed_in_observable_formula(sym)
        # a molecule type is an entity but NOT a formula symbol; prefixed ids aren't either.
        for non in ('counter', 'obs_x', 'func_y', 'nope'):
            assert not model.symbol_allowed_in_observable_formula(non)

    def test_is_state_variable_is_seed_species_only(self, model):
        assert model.is_state_variable('counter()')   # the concrete seed species
        assert not model.is_state_variable('v1')       # a parameter is not a species
        assert not model.is_state_variable('x')        # nor is an observable


# ---------------------------------------------------------------------------
# Shared fixtures for the new-era condition tests (above) + the surrogate-mapping unit
# tests (below). _PARABOLA2_BNGL has a fit parameter (v1) and a fixed one (s) so a
# condition can perturb each kind. Its actions block holds only the network definition, the
# one kind of action an edition-2 model may carry (#969), which the export writes back.
# _assert_petab_clean is the full-task oracle (ADR-0026).
# ---------------------------------------------------------------------------

_PARABOLA2_BNGL = """\
begin model
  begin parameters
    v1 0.5
    v2 1
    v3 3
    s 2
  end parameters
  begin molecule types
    counter()
  end molecule types
  begin seed species
    counter() -10
  end seed species
  begin observables
    Molecules x counter()
  end observables
  begin functions
    y()=s*((v1*(x^2))+(v2*x)+v3)
  end functions
  begin reaction rules
    0->counter() 1
  end reaction rules
end model

begin actions
  generate_network({overwrite=>1})
end actions
"""

def _assert_petab_clean(exported):
    """The full-task petab oracle: load via Problem.from_yaml, assert zero ERRORs."""
    pytest.importorskip('petab.v2')
    from petab.v2 import Problem
    from petab.v2.lint import ValidationIssueSeverity, default_validation_tasks

    problem = Problem.from_yaml(str(exported / 'problem.yaml'))
    assert type(problem.model).__name__ == 'BnglModel'   # the BNGL loader ran
    errors = []
    for task in default_validation_tasks:
        issue = task.run(problem)
        if issue is not None and getattr(issue, 'level', None) == \
                ValidationIssueSeverity.ERROR:
            errors.append((type(task).__name__, issue.message))
    assert errors == []


class TestExportPreservesNetworkCap:
    """#485: a ``generate_network`` finiteness cap (``max_stoich`` / ``max_agg`` /
    ``max_iter``) must survive PEtab export. A model that is finite *only* under the cap
    becomes one that network-generates unbounded (a silent hang) if the cap is dropped, so the
    exported model has to carry it. The cap rides in the model's own actions block, so
    ``import_`` -- which copies the model byte-verbatim -- round-trips it for free."""

    CAP = 'generate_network({overwrite=>1,max_stoich=>{counter=>4}})'

    def _capped_fixture(self, d):
        # Reuse the shared parabola2 model, swapping its bare generate_network for a capped one.
        model = _PARABOLA2_BNGL.replace(
            'generate_network({overwrite=>1})', self.CAP)
        assert self.CAP in model                          # guard the fixture edit
        (d / 'parabola2.bngl').write_text(model)
        (d / 'par1.exp').write_text(
            '# time x y x_SD y_SD\n0\t-10\t3\t1\t1\n1\t-9\t2\t1\t1\n2\t-8\t1\t1\t1\n')
        conf = d / 'job.conf'
        conf.write_text(
            'edition = 2\njob_type = de\nobjective = chi_sq\n'
            'model: parabola2.bngl\n'
            'experiment: par1, data: par1.exp\n'
            'uniform_var = v1 0 10\nuniform_var = v2 0 10\nuniform_var = v3 0 10\n')
        return conf

    def test_exported_model_carries_the_cap(self, tmp_path):
        conf = self._capped_fixture(tmp_path)
        out = tmp_path / 'petab'
        export_job(conf, out)
        model = (out / 'parabola2.bngl').read_text()
        assert self.CAP in model                          # cap survives clean_model_for_petab
        assert model.count('generate_network') == 1       # written back once, not duplicated

    def test_exported_capped_model_is_petab_valid(self, tmp_path):
        # petab.v2 lint accepts a BNGL model that retains a generate_network line.
        conf = self._capped_fixture(tmp_path)
        out = tmp_path / 'petab'
        export_job(conf, out)
        _assert_petab_clean(out)

    def test_cap_round_trips_through_import(self, tmp_path):
        # The exporter records the cap in the model itself, so the importer (byte-verbatim
        # model copy) recovers it with no new PEtab metadata field.
        pytest.importorskip('petab.v2')
        from pybnf.petab.import_ import import_job
        conf = self._capped_fixture(tmp_path)
        out = tmp_path / 'petab'
        export_job(conf, out)
        imp = import_job(out / 'problem.yaml', tmp_path / 'imp')
        assert self.CAP in (imp / 'parabola2.bngl').read_text()


# ---------------------------------------------------------------------------
# #900 / #901 / #969: the exported BNGL model must be the model the fit ran. Under edition 2 a
# model's actions may be only its network definition (generate_network, setOption): the fit
# refuses any other action at config load, and the export refuses it with the same check and
# message (#969, which replaced #900's list of actions the export could drop). The fitter
# writes the network definition from the model's own generate_network line or, failing that,
# from the job's `generate_network` key (#901). The oracle is BNG2.pl (and bngsim): the fitter's
# own model text (BNGLModel.model_text, exactly what it hands BioNetGen) and the
# exported-then-reimported job's, simulated side by side and against the closed form.
# ---------------------------------------------------------------------------

def _bng2_or_skip():
    import os
    bngpath = os.environ.get('BNGPATH')
    path = Path(bngpath) / 'BNG2.pl' if bngpath else None
    if path is None or not path.is_file():
        pytest.skip('BNG2.pl not resolvable (set BNGPATH)')
    return path


def _run_bng2(text, workdir, name):
    """Run BNG2.pl on ``text`` saved as ``<workdir>/<name>.bngl``; return ``workdir``."""
    import subprocess
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / f'{name}.bngl').write_text(text)
    subprocess.run([str(_bng2_or_skip()), f'{name}.bngl'], cwd=workdir, check=True,
                   capture_output=True, text=True)
    return workdir


def _net_species_count(net_file):
    lines = [ln.strip() for ln in net_file.read_text().splitlines()]
    body = lines[lines.index('begin species') + 1:lines.index('end species')]
    return sum(1 for ln in body if ln and not ln.startswith('#'))


def _fitter_model_text(job_dir, conf_name, model, monkeypatch, value, gen_only=False):
    """The model text the fitter hands BNG2.pl for ``model``, every free parameter at ``value``
    (the whole BNGLModel pipeline: the hand-written actions, then each experiment's
    ``resetConcentrations()`` + synthesized simulate, or the network-generation file)."""
    from pybnf.parse import load_config
    from pybnf.pset import PSet
    monkeypatch.chdir(job_dir)
    cfg = load_config(conf_name)
    pset = PSet([v.set_value(value) for v in cfg.variables])
    return cfg.models[model].copy_with_param_set(pset).model_text(gen_only=gen_only)


_DECAY_BNGL = """\
begin model
begin parameters
k 0.5
L 1.0
end parameters
begin molecule types
A()
end molecule types
begin seed species
A() 100
end seed species
begin observables
Molecules A_tot A()
end observables
begin reaction rules
A() -> 0 k*L
end reaction rules
end model
"""


def _decay_job(d, actions='', method=None):
    """Issue #900's job (and #969's): A decays at k*L; ``actions`` is appended after
    ``end model``."""
    d.mkdir(parents=True, exist_ok=True)
    (d / 'decay.bngl').write_text(_DECAY_BNGL + ('\n' + actions if actions else ''))
    (d / 'decay.exp').write_text('# time\tA_tot\n' + ''.join(
        f'{t}\t{100 * np.exp(-0.5 * t):.10g}\n' for t in range(5)))
    exp_line = 'experiment: tc, data: decay.exp' + (f', method: {method}' if method else '')
    conf = d / 'job.conf'
    conf.write_text('edition = 2\njob_type = de\npopulation_size = 12\nmax_iterations = 40\n'
                    'objective = sos\nmodel: decay.bngl\n'
                    f'{exp_line}\nuniform_var = k 0.01 3.0\n')
    return conf


def _block(*lines):
    return 'begin actions\n' + ''.join(f'{ln}\n' for ln in lines) + 'end actions\n'


# A dimer that decays at k, counted by a Molecules observable whose pattern is the whole dimer:
# once per dimer under setOption("MoleculesObservables","CountUnique"), twice under BioNetGen's
# default, CountAll (Observable.pm divides the match count by the pattern's automorphisms).
_DIMER_BNGL = """\
begin model
begin parameters
k 0.5
end parameters
begin molecule types
A(b)
end molecule types
begin seed species
A(b!1).A(b!1) 50
end seed species
begin observables
Molecules D A(b!1).A(b!1)
end observables
begin reaction rules
A(b!1).A(b!1) -> 0 k DeleteMolecules
end reaction rules
end model
"""


class TestEdition2ModelActionsRule:
    """#969, replacing #900's whitelist: an edition-2 model's actions may be only its network
    definition (``generate_network``, ``setOption``). Any other action is refused at config load
    and by the export, by one check with one message naming the model file and the line, so the
    export can no longer drop an action the fit ran. The network definition loads, exports and
    round-trips."""

    GEN = 'generate_network({overwrite=>1})'

    @staticmethod
    def _line_of(conf, code):
        """The 1-based line of ``code`` in the job's model file, counted here from the file."""
        lines = (conf.parent / 'decay.bngl').read_text().splitlines()
        (number,) = [i + 1 for i, line in enumerate(lines) if line.strip() == code]
        return number

    @staticmethod
    def _load_error(conf, monkeypatch):
        """The message ``load_config`` refuses the job with (what ``pybnf -c`` prints)."""
        from pybnf.parse import load_config
        monkeypatch.chdir(conf.parent)
        with pytest.raises(PybnfError) as refused:
            load_config(conf.name)
        return str(refused.value)

    @pytest.mark.parametrize('action', [
        'setParameter("L", 5)',
        'setConcentration("A()", 50)',
        'addConcentration("A()", 50)',
        'saveConcentrations()',
        'resetConcentrations()',
        'saveParameters()',
        'resetParameters()',
        'parameter_scan({parameter=>"L",par_scan_vals=>[1,2,3],method=>"ode",t_end=>5,'
        'n_steps=>5,suffix=>"scanL"})',
        'bifurcate({parameter=>"L",par_min=>2,par_max=>3,n_scan_pts=>3,method=>"ode",'
        't_end=>5,n_steps=>5,suffix=>"bif"})',
        'readFile({file=>"other.bngl"})',
        'simulate({method=>"ode",t_end=>5,n_steps=>5})',
        'simulate_ode({t_end=>5,n_steps=>5})',
        'simulate({method=>"protocol"})',
        'writeXML()',
        'writeSBML()',
        'visualize({type=>"contactmap"})',
        'generate_hybrid_model({overwrite=>1})',
        'quit()',
    ])
    def test_a_protocol_action_is_refused_at_load_and_at_export_alike(
            self, tmp_path, monkeypatch, action):
        # The leftover simulations, resets and file writes #900 dropped are refused now too:
        # nothing an edition-2 model's actions hold is dropped, so nothing the fit ran can be.
        conf = _decay_job(tmp_path / 'job', _block(self.GEN, action))
        number = self._line_of(conf, action)
        expected = (rf"^Model file 'decay\.bngl' carries BNGL actions that are not "
                    rf"network-definition directives -- line {number}: {re.escape(action)}\. "
                    rf"In an edition-2 job the model file defines the model")
        at_load = self._load_error(conf, monkeypatch)
        assert re.search(expected, at_load), at_load
        assert "into a 'condition:' line" in at_load and 'delete leftover simulate' in at_load
        out = tmp_path / 'out'
        with pytest.raises(PybnfError, match=expected) as at_export:
            export_job(conf, out)
        assert str(at_export.value) == at_load              # one check, one message
        assert not out.exists() or not any(out.iterdir())   # nothing half-written

    def test_a_loose_action_after_end_model_is_refused_too(self, tmp_path, monkeypatch):
        # BNG runs an action written after `end model` with no actions block, and so did the
        # fitter (BNGLModel scans it as an action), so the rule reads it too.
        conf = _decay_job(tmp_path / 'job', f'{self.GEN}\nsetParameter("L", 5)\n')
        number = self._line_of(conf, 'setParameter("L", 5)')
        assert f'line {number}: setParameter("L", 5).' in self._load_error(conf, monkeypatch)
        with pytest.raises(PybnfError, match=rf'line {number}: setParameter'):
            export_job(conf, tmp_path / 'out')

    def test_every_offending_line_is_named(self, tmp_path, monkeypatch):
        acts = ['simulate({method=>"ode",t_end=>5,n_steps=>5})', 'resetConcentrations()',
                'writeXML()']
        conf = _decay_job(tmp_path / 'job', _block(self.GEN, *acts))
        named = '; '.join(f'line {self._line_of(conf, a)}: {a}' for a in acts)
        assert f'directives -- {named}. In an edition-2' in self._load_error(conf, monkeypatch)

    @pytest.mark.parametrize('method', ['nf', 'rm'])
    @pytest.mark.parametrize('action', ['simulate({method=>"nf",t_end=>5,n_steps=>5})',
                                        'writeXML()'])
    def test_a_network_free_job_is_held_to_the_same_rule(self, tmp_path, monkeypatch, method,
                                                         action):
        # #900 refused a hand-written simulation only ahead of a network-free experiment, which
        # then started without a reset (#875), and exported a writeXML(). Both are protocol:
        # refused whatever the experiments' method.
        conf = _decay_job(tmp_path / 'job', _block(action), method=method)
        number = self._line_of(conf, action)
        assert f'line {number}: {action}.' in self._load_error(conf, monkeypatch)
        with pytest.raises(PybnfError, match=rf'line {number}: {re.escape(action)}\.'):
            export_job(conf, tmp_path / 'out')

    def test_setoption_stays_where_the_fitter_keeps_it(self, tmp_path):
        # setOption and its siblings are not actions to the fitter: BNGLModel keeps them in the
        # model text it hands BNG2.pl. So the export keeps them too (it used to drop them with
        # the actions block).
        from pybnf.pset import BNGLModel
        option = 'setOption("NumberPerQuantityUnit",6.0221e23)'
        conf = _decay_job(tmp_path / 'job', _block(option, self.GEN))
        export_job(conf, tmp_path / 'out')
        model = (tmp_path / 'out' / 'decay.bngl').read_text()
        assert option in model and clean_model_for_petab(model) == model
        assert option in BNGLModel(str(tmp_path / 'job' / 'decay.bngl'),
                                   suppress_free_param_error=True).model_lines

    def test_a_numbered_setoption_is_exported_without_its_index(self, tmp_path):
        # #963: BNG2.pl strips a line index only inside a block. The export moves the setOption
        # out of the actions block, so it must drop the index too, or BNG2.pl skips the line
        # ("Unidentified input"). BNG2.pl's own log is the oracle.
        option = 'setOption("NumberPerQuantityUnit",6.0221e23)'
        conf = _decay_job(tmp_path / 'job', _block(f'1 {option}', f'2 {self.GEN}'))
        export_job(conf, tmp_path / 'out')
        model = (tmp_path / 'out' / 'decay.bngl').read_text()
        assert model == (_DECAY_BNGL + f'\n{option}\nbegin actions\n{self.GEN}\nend actions\n')
        import subprocess
        (tmp_path / 'bng').mkdir()

        def bng2_log(text):
            (tmp_path / 'bng' / 'm.bngl').write_text(text)
            return subprocess.run([str(_bng2_or_skip()), 'm.bngl'], cwd=tmp_path / 'bng',
                                  check=True, capture_output=True, text=True).stdout

        assert 'Unidentified input' not in bng2_log(model)
        # The control: the same file with the index left on the line, which BNG2.pl skips.
        assert 'Unidentified input' in bng2_log(model.replace(option, f'1 {option}'))

    def test_of_several_generate_network_lines_the_fitters_last_one_is_kept(self, tmp_path):
        from pybnf.pset import BNGLModel
        conf = _decay_job(tmp_path / 'job', _block(
            'generate_network({overwrite=>1,max_iter=>5})', self.GEN))
        export_job(conf, tmp_path / 'out')
        model = (tmp_path / 'out' / 'decay.bngl').read_text()
        fitter = BNGLModel(str(tmp_path / 'job' / 'decay.bngl'),
                           suppress_free_param_error=True).generate_network_line
        assert fitter == self.GEN and model.count('generate_network') == 1 and self.GEN in model

    def test_the_exported_model_reproduces_the_fitters_simulation(self, tmp_path, monkeypatch):
        # The oracle. With the network definition as its only action (a comment and a blank
        # line beside it), the fitter's own model text (the model's generate_network, then the
        # experiment start + the synthesized simulate) and the exported -> re-imported job's
        # model text give the same trajectory under BNG2.pl, and both are the closed form
        # 100 exp(-k L t) at k = 0.5, L = 1.
        pytest.importorskip('petab.v2')
        from pybnf.petab.import_ import import_job
        _bng2_or_skip()
        conf = _decay_job(tmp_path / 'job', _block('# the network only', self.GEN, ''))
        fit_text = _fitter_model_text(tmp_path / 'job', conf.name, 'decay', monkeypatch, 0.5)
        export_job(conf, tmp_path / 'petab')
        imp = import_job(tmp_path / 'petab' / 'problem.yaml', tmp_path / 'imp')
        assert (imp / 'decay.bngl').read_bytes() == (tmp_path / 'petab' / 'decay.bngl').read_bytes()
        rt_text = _fitter_model_text(imp, 'imported.conf', 'decay', monkeypatch, 0.5)
        fit = Data(file_name=str(_run_bng2(fit_text, tmp_path / 'bng', 'fit') / 'fit_tc.gdat'))
        # The importer names the experiment itself, so find its one simulation by prefix.
        (rt_gdat,) = _run_bng2(rt_text, tmp_path / 'bng', 'rt').glob('rt_*.gdat')
        rt = Data(file_name=str(rt_gdat))
        t = fit.data[:, fit.cols['time']]
        np.testing.assert_array_equal(rt.data[:, rt.cols['time']], t)
        closed_form = 100 * np.exp(-0.5 * 1.0 * t)
        np.testing.assert_allclose(fit.data[:, fit.cols['A_tot']], closed_form, rtol=1e-5)
        np.testing.assert_allclose(rt.data[:, rt.cols['A_tot']], closed_form, rtol=1e-5)

    # Review additions (#900), kept for #969. The tests above write each action on one clean
    # line, and their oracle is BNG2.pl only. A legacy file carries its lines indented,
    # tab-indented, commented, continued across lines with a backslash, numbered, and loose
    # after `end actions`; and the default backend is bngsim's in-process runner.

    @pytest.mark.bngsim
    def test_a_network_definition_in_legacy_shapes_runs_on_bngsim_as_exported(
            self, tmp_path, monkeypatch):
        # A numbered, tab-indented, continued generate_network with comments and a blank line
        # around it (#963 item 3). The fitter's own action list is run through BngsimModel on
        # the fitter's own network, exactly as algorithms/base.py builds it, and so is the
        # exported -> re-imported job's. Both must route to the `.net` bridge and give the
        # closed form 100 exp(-k L t) at k = 0.5, L = 1. Before #963 the numbered line was read
        # as an ordinary action, which the bngsim classifier does not know.
        pytest.importorskip('petab.v2')
        from pybnf.bngsim_model import BNGSIM_BACKEND_NET, BngsimModel
        from pybnf.bngsim_model.classification import classify_actions_for_bngsim
        from pybnf.parse import load_config
        from pybnf.petab.import_ import import_job
        from pybnf.pset import PSet
        _bng2_or_skip()
        gen = 'generate_network({overwrite=>1,max_iter=>50})'
        actions = ('begin actions\n'
                   '# the network only\n'
                   '\t1 generate_network({overwrite=>1,\\\n'
                   '\t    max_iter=>50})  # numbered, tab-indented, continued\n'
                   '\n'
                   'end actions\n')
        conf = _decay_job(tmp_path / 'job', actions)
        export_job(conf, tmp_path / 'petab')
        exported = (tmp_path / 'petab' / 'decay.bngl').read_text()
        assert exported == _DECAY_BNGL + f'\nbegin actions\n{gen}\nend actions\n'
        imp = import_job(tmp_path / 'petab' / 'problem.yaml', tmp_path / 'imp')

        def bngsim_trajectory(job_dir, conf_name, tag):
            monkeypatch.chdir(job_dir)
            cfg = load_config(conf_name)
            model = cfg.models['decay']
            assert model.generate_network_line == gen
            # The fitter routes this model to bngsim's `.net` bridge (no BNG2.pl fallback).
            assert classify_actions_for_bngsim(model.actions) == BNGSIM_BACKEND_NET
            pset = PSet([v.set_value(0.5) for v in cfg.variables])
            work = _run_bng2(model.copy_with_param_set(pset).model_text(gen_only=True),
                             tmp_path / tag, 'gen')
            sim = BngsimModel(model.name, model.actions, model.suffixes, model.mutants,
                              nf=str(work / 'gen.net'), protocol=model.protocol)
            result = sim.copy_with_param_set(pset).execute(str(work), 'run', 60)
            (experiment,) = [s for _kind, s in model.suffixes]    # the one experiment
            return result[experiment]

        fit = bngsim_trajectory(tmp_path / 'job', conf.name, 'fit')
        rt = bngsim_trajectory(imp, 'imported.conf', 'rt')
        t = fit.data[:, fit.cols['time']]
        np.testing.assert_array_equal(rt.data[:, rt.cols['time']], t)
        closed_form = 100 * np.exp(-0.5 * 1.0 * t)
        np.testing.assert_allclose(fit.data[:, fit.cols['A_tot']], closed_form, rtol=1e-5)
        np.testing.assert_allclose(rt.data[:, rt.cols['A_tot']], closed_form, rtol=1e-5)

    @pytest.mark.parametrize('actions, code', [
        # Continued across lines with a trailing comment, tab-indented, inside the block.
        ('begin actions\n\tsetParameter("L",\\ # the ligand dose\n\t    5)\nend actions\n',
         'setParameter("L",5)'),
        # Loose after `end model`, with a space before the parenthesis and a semicolon.
        ('generate_network({overwrite=>1})\n  setParameter ("L", 5);\n',
         'setParameter ("L", 5);'),
        # Numbered, as BNG2.pl accepts inside a block (#963).
        ('begin actions\n1 generate_network({overwrite=>1})\n2 setParameter("L",5)\n'
         'end actions\n', 'setParameter("L",5)'),
    ], ids=['continued-in-block', 'loose-spaced-semicolon', 'numbered'])
    def test_a_setparameter_in_a_legacy_shape_is_refused_naming_its_first_line(
            self, tmp_path, monkeypatch, actions, code):
        # The oracle that each shape is an action at all: BNG2.pl, running the model file as
        # written (plus a network and a simulation), decays at the L = 5 closed form. The rule
        # must see through the shape, and it names the statement's first physical line.
        _bng2_or_skip()
        conf = _decay_job(tmp_path / 'job', actions)
        text = (conf.parent / 'decay.bngl').read_text()
        as_written = _run_bng2(text + 'generate_network({overwrite=>1})\n'
                               'simulate({method=>"ode",t_end=>4,n_steps=>4,suffix=>"tc"})\n',
                               tmp_path / 'bng', 'as_written')
        run = Data(file_name=str(as_written / 'as_written_tc.gdat'))
        t = run.data[:, run.cols['time']]
        np.testing.assert_allclose(run.data[:, run.cols['A_tot']],
                                   100 * np.exp(-0.5 * 5.0 * t), rtol=1e-5)
        (number,) = [i + 1 for i, line in enumerate(text.splitlines()) if 'setParameter' in line]
        at_load = self._load_error(conf, monkeypatch)
        assert f'-- line {number}: {code}. In an edition-2' in at_load
        out = tmp_path / 'out'
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, out)
        assert str(at_export.value) == at_load
        assert not out.exists() or not any(out.iterdir())

    def test_a_legacy_bound_model_beside_experiments_is_not_dropped(self, tmp_path, monkeypatch):
        # Review addition. #969 keeps a legacy-bound model's actions in an edition-2 job, since
        # they are its protocol, and the fit scores its data beside the experiments. PEtab has no
        # place for that protocol, and _require_new_era_data promises to refuse such a mix "so a
        # legacy line is never silently dropped". It read the data only on the model:
        # declarations, so the export used to succeed without the legacy model or its data.
        conf = _decay_job(tmp_path / 'job')
        job = conf.parent
        (job / 'legacy.bngl').write_text(_DECAY_BNGL + '\n' + _block(
            self.GEN, 'simulate({method=>"ode",t_end=>4,n_steps=>4,suffix=>"lt"})'))
        (job / 'lt.exp').write_text((job / 'decay.exp').read_text())
        conf.write_text(conf.read_text().replace('experiment: tc,',
                                                 'experiment: tc, model: decay.bngl,')
                        + 'model = legacy.bngl : lt.exp\n')
        from pybnf.parse import load_config
        monkeypatch.chdir(job)
        assert 'lt' in load_config(conf.name).exp_data['legacy']   # the fit scores it
        out = tmp_path / 'out'
        with pytest.raises(NotImplementedError,
                           match=r"legacy data linkage \(data on the legacy model = X : Y\.exp "
                                 r"line \(legacy\.bngl : lt\.exp\)\)"):
            export_job(conf, out)
        assert not out.exists() or not any(out.iterdir())

    def test_a_directive_line_with_a_second_statement_is_refused_at_load_and_export(
            self, tmp_path, monkeypatch):
        # #969 review. BNG2.pl 2.9.3 evaluates a loose setOption line as Perl, so the second
        # statement runs: the oracle is BNG2.pl running the model file as written (plus a
        # network and a simulation), which decays at the L = 5 closed form. BioNetGen 2.9.4
        # refuses a second statement in the line. The rule refuses the line, naming it, at
        # load and at export alike.
        import subprocess
        bng2 = _bng2_or_skip()
        compound = 'setOption("NumberPerQuantityUnit",1); $model->setParameter("L",5)'
        conf = _decay_job(tmp_path / 'job', f'{compound}\n{_block(self.GEN)}')
        text = (conf.parent / 'decay.bngl').read_text()
        simulate = 'simulate({method=>"ode",t_end=>4,n_steps=>4,suffix=>"tc"})\n'
        if bionetgen_version(bng2) >= BIONETGEN_2_9_4:
            (tmp_path / 'as_written.bngl').write_text(text + simulate)
            refused = subprocess.run([str(bng2), 'as_written.bngl'], cwd=tmp_path,
                                     capture_output=True, text=True)
            assert refused.returncode != 0
            assert 'forbidden characters' in refused.stdout + refused.stderr
        else:
            as_written = _run_bng2(text + simulate, tmp_path / 'bng', 'as_written')
            run = Data(file_name=str(as_written / 'as_written_tc.gdat'))
            t = run.data[:, run.cols['time']]
            np.testing.assert_allclose(run.data[:, run.cols['A_tot']],
                                       100 * np.exp(-0.5 * 5.0 * t), rtol=1e-5)
        number = self._line_of(conf, compound)
        at_load = self._load_error(conf, monkeypatch)
        assert (f'-- line {number}: {compound}. In an edition-2' in at_load
                and 'A directive must be the only statement on its line' in at_load), at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load

    @pytest.mark.parametrize('line, blocked', [
        # Review addition: the plain-values reason at load and at export, from both places a
        # directive stands (a loose setOption and an actions-block generate_network). A bare
        # value is a strict-mode abort or a call under BNG2.pl, and `4 -2` an expression.
        ('setOption("SpeciesLabel",HNauty)', False),
        ('generate_network({overwrite=>1,max_agg=>4 -2})', True),
    ])
    def test_a_directive_perl_reads_differently_is_refused_at_load_and_export(
            self, tmp_path, monkeypatch, line, blocked):
        conf = _decay_job(tmp_path / 'job',
                          _block(line) if blocked else f'{line}\n{_block(self.GEN)}')
        number = self._line_of(conf, line)
        at_load = self._load_error(conf, monkeypatch)
        assert (f'-- line {number}: {line}' in at_load
                and "A directive's arguments must be plain values" in at_load
                and f'as Perl code (line {number})' in at_load), at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load

    def test_setmodelname_is_refused_at_load_and_export(self, tmp_path, monkeypatch):
        # #969 review. setModelName renames the files BioNetGen writes, so PyBNF does not find
        # them and every simulation of the model fails, on BNG2.pl with a missing-file error.
        conf = _decay_job(tmp_path / 'job', f'setModelName("renamed")\n{_block(self.GEN)}')
        number = self._line_of(conf, 'setModelName("renamed")')
        at_load = self._load_error(conf, monkeypatch)
        assert re.search(rf'-- line {number}: setModelName\("renamed"\)\. In an edition-2 .*'
                         rf'setModelName is refused too \(line {number}\): PyBNF names the '
                         rf"model's output files itself", at_load), at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load

    @pytest.mark.parametrize('declaration', ['substanceUnits("Number")', 'version("2.9.3")'])
    def test_substanceunits_and_version_still_load_and_export(self, tmp_path, monkeypatch,
                                                              declaration):
        from pybnf.parse import load_config
        conf = _decay_job(tmp_path / 'job', f'{declaration}\n{_block(self.GEN)}')
        monkeypatch.chdir(conf.parent)
        assert declaration in load_config(conf.name).models['decay'].model_lines
        export_job(conf, tmp_path / 'out')
        assert declaration in (tmp_path / 'out' / 'decay.bngl').read_text()

    def test_a_semicolon_set_apart_from_its_call_is_refused(self, tmp_path, monkeypatch):
        # Review of the #969 follow-up. BNG2.pl reads a line as a call only when it matches
        # `^\s*(\w+)\s*\((.*)\);?\s*$`, so a `;` must follow the closing parenthesis directly.
        # Outside every block, where the fitter keeps a setOption, it skips
        # `setOption(...) ;` with the warning "Unidentified input" and carries on, so the
        # option silently does not apply. The oracle is BNG2.pl on the model file: with
        # CountUnique a dimer counts once in a Molecules observable (50 e^-kt, the data), but
        # with the line skipped BioNetGen's default, CountAll, counts it twice (100 e^-kt).
        # The rule refuses the line at load and at export, naming it and the reason.
        _bng2_or_skip()
        from pybnf.parse import load_config
        joined = 'setOption("MoleculesObservables","CountUnique");'
        spaced = 'setOption("MoleculesObservables","CountUnique") ;'
        job = tmp_path / 'job'
        job.mkdir()
        (job / 'dimer.exp').write_text('# time\tD\n' + ''.join(
            f'{t}\t{50 * np.exp(-0.5 * t):.10g}\n' for t in range(5)))
        conf = job / 'job.conf'
        conf.write_text('edition = 2\njob_type = de\npopulation_size = 12\nmax_iterations = 40\n'
                        'objective = sos\nmodel: dimer.bngl\nexperiment: tc, data: dimer.exp\n'
                        'uniform_var = k 0.01 3.0\n')
        simulate = 'simulate({method=>"ode",t_end=>4,n_steps=>4,suffix=>"tc"})\n'
        for name, line, count in (('joined', joined, 50), ('spaced', spaced, 100)):
            text = _DIMER_BNGL + f'{line}\n{_block(self.GEN)}'
            ran = Data(file_name=str(_run_bng2(text + simulate, tmp_path / 'bng', name)
                                     / f'{name}_tc.gdat'))
            t = ran.data[:, ran.cols['time']]
            np.testing.assert_allclose(ran.data[:, ran.cols['D']], count * np.exp(-0.5 * t),
                                       rtol=1e-5, err_msg=name)
        # The joined spelling loads; the spaced one is refused, naming its line and the cause.
        (job / 'dimer.bngl').write_text(_DIMER_BNGL + f'{joined}\n{_block(self.GEN)}')
        monkeypatch.chdir(job)
        assert joined in load_config(conf.name).models['dimer'].model_lines
        (job / 'dimer.bngl').write_text(_DIMER_BNGL + f'{spaced}\n{_block(self.GEN)}')
        number = (job / 'dimer.bngl').read_text().splitlines().index(spaced) + 1
        at_load = self._load_error(conf, monkeypatch)
        assert f'-- line {number}: {spaced}. In an edition-2' in at_load, at_load
        assert ("BNG2.pl reads a directive as a call only when a ';' after it follows its "
                f"closing parenthesis directly: it skips any other such line outside every "
                f"block, where the setOption family stays, and aborts on it inside one (line "
                f"{number})." in at_load), at_load
        assert 'runs the rest of the line as code' not in at_load, at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load

    def test_a_setoption_continued_across_a_comment_is_refused(self, tmp_path, monkeypatch):
        # Review addition (#969). BNG2.pl's reader ends a continued statement at a comment or
        # blank line; the scanner continues past it and read this as one setOption, so the
        # job loaded. Outside every block BNG2.pl skips both halves as "Unidentified input"
        # and runs under CountAll: the oracle is BNG2.pl on the model file, which counts each
        # dimer twice (100 e^-kt, not the data's 50 e^-kt). Before the fix the job loaded and
        # scored 1964 at the true k, against 1e-12 with the option on one line.
        _bng2_or_skip()
        continued = ('setOption("MoleculesObservables",\\\n# count each dimer once\n'
                     '"CountUnique")')
        simulate = 'simulate({method=>"ode",t_end=>4,n_steps=>4,suffix=>"tc"})\n'
        text = _DIMER_BNGL + f'{continued}\n{_block(self.GEN)}'
        ran = Data(file_name=str(_run_bng2(text + simulate, tmp_path / 'bng', 'continued')
                                 / 'continued_tc.gdat'))
        t = ran.data[:, ran.cols['time']]
        np.testing.assert_allclose(ran.data[:, ran.cols['D']], 100 * np.exp(-0.5 * t),
                                   rtol=1e-5)
        job = tmp_path / 'job'
        job.mkdir()
        (job / 'dimer.bngl').write_text(text)
        (job / 'dimer.exp').write_text('# time\tD\n' + ''.join(
            f'{t}\t{50 * np.exp(-0.5 * t):.10g}\n' for t in range(5)))
        conf = job / 'job.conf'
        conf.write_text('edition = 2\njob_type = de\npopulation_size = 12\nmax_iterations = 40\n'
                        'objective = sos\nmodel: dimer.bngl\nexperiment: tc, data: dimer.exp\n'
                        'uniform_var = k 0.01 3.0\n')
        number = text.splitlines().index('setOption("MoleculesObservables",\\') + 1
        at_load = self._load_error(conf, monkeypatch)
        assert (f'-- line {number}: setOption("MoleculesObservables","CountUnique"). '
                f'In an edition-2' in at_load), at_load
        assert ("and ends the directive at a blank or comment line, so it does not read this "
                "directive as the call shown" in at_load
                and f'inside it (line {number}).' in at_load), at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load

    @staticmethod
    def _dimer_job(tmp_path, text):
        """An edition-2 job fitting ``k`` of ``text`` to the CountUnique dimer count."""
        job = tmp_path / 'job'
        job.mkdir()
        (job / 'dimer.bngl').write_text(text)
        (job / 'dimer.exp').write_text('# time\tD\n' + ''.join(
            f'{t}\t{50 * np.exp(-0.5 * t):.10g}\n' for t in range(5)))
        conf = job / 'job.conf'
        conf.write_text('edition = 2\njob_type = de\npopulation_size = 12\nmax_iterations = 40\n'
                        'objective = sos\nmodel: dimer.bngl\nexperiment: tc, data: dimer.exp\n'
                        'uniform_var = k 0.01 3.0\n')
        return conf

    def test_a_setoption_whose_name_a_continuation_indents_is_refused(self, tmp_path,
                                                                       monkeypatch):
        # Second review (#969). The continued line's indentation lands inside the quoted option
        # name, so the scanner reads "MoleculesObservables" and BNG2.pl reads
        # "MoleculesObs    ervables", an unknown option it stores without a word. Both are one
        # plain call, so the job loaded. The fit writes the stripped lines and counted under
        # CountUnique; the export keeps the lines as written, and a consumer counted under
        # CountAll. The oracle is BNG2.pl on each text.
        _bng2_or_skip()
        simulate = _block(self.GEN, 'simulate({method=>"ode",t_end=>4,n_steps=>4,suffix=>"tc"})')
        runs = {}
        for name, option in [('written', 'setOption("MoleculesObs\\\n    ervables","CountUnique")'),
                             ('stripped', 'setOption("MoleculesObs\\\nervables","CountUnique")')]:
            ran = Data(file_name=str(_run_bng2(_DIMER_BNGL + f'{option}\n{simulate}',
                                               tmp_path / 'bng', name) / f'{name}_tc.gdat'))
            runs[name] = ran.data[:, ran.cols['D']]
        t = np.arange(5.0)
        np.testing.assert_allclose(runs['written'], 100 * np.exp(-0.5 * t), rtol=1e-5)
        np.testing.assert_allclose(runs['stripped'], 50 * np.exp(-0.5 * t), rtol=1e-5)
        text = (_DIMER_BNGL + 'setOption("MoleculesObs\\\n    ervables","CountUnique")\n'
                + _block(self.GEN))
        conf = self._dimer_job(tmp_path, text)
        number = text.splitlines().index('setOption("MoleculesObs\\') + 1
        at_load = self._load_error(conf, monkeypatch)
        assert (f'-- line {number}: setOption("MoleculesObservables","CountUnique"). '
                f'In an edition-2' in at_load), at_load
        assert ("so it does not read this directive as the call shown" in at_load
                and f'inside it (line {number}).' in at_load), at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load

    def test_a_setparameter_continued_into_the_end_of_the_file_is_refused(self, tmp_path,
                                                                           monkeypatch):
        # Second review (#969). The scan never read a statement the file ends under while it is
        # still continued, so this setParameter passed the rule: the job loaded, and the export
        # wrote the line as it stands. BNG2.pl removes the '\' and runs it -- the oracle is the
        # XML it writes after reading the file, with k = 5 -- while the fit, whose own actions
        # block follows the line, ran nothing of it.
        _bng2_or_skip()
        text = _DIMER_BNGL + _block(self.GEN) + 'setParameter("k",5)\\\n'
        ran = _run_bng2(text, tmp_path / 'bng', 'eof')
        import subprocess
        subprocess.run([str(_bng2_or_skip()), '--xml', 'eof.bngl'], cwd=ran, check=True,
                       capture_output=True, text=True)
        assert 'id="k" type="Constant" value="5"' in (ran / 'eof.xml').read_text()
        conf = self._dimer_job(tmp_path, text)
        number = text.splitlines().index('setParameter("k",5)\\') + 1
        at_load = self._load_error(conf, monkeypatch)
        assert f'-- line {number}: setParameter("k",5). In an edition-2' in at_load, at_load
        assert ("The file ends while a line continued with '\\' is still continued" in at_load
                and f"Delete the '\\' (line {number})." in at_load), at_load
        with pytest.raises(PybnfError) as at_export:
            export_job(conf, tmp_path / 'out')
        assert str(at_export.value) == at_load


_CHAIN_BNGL = """\
begin model
begin parameters
k1 1
k2 1
end parameters
begin molecule types
A()
B()
C()
end molecule types
begin seed species
A() 10
end seed species
begin observables
Molecules C_tot C()
end observables
begin reaction rules
A() -> B() k1
B() -> C() k2
end reaction rules
end model
"""


def _chain_job(d, key='max_iter=>1', model_actions='', method=None):
    """Issue #901's job: A -> B -> C, capped by the job's ``generate_network`` key."""
    d.mkdir(parents=True, exist_ok=True)
    (d / 'm.bngl').write_text(_CHAIN_BNGL + ('\n' + model_actions if model_actions else ''))
    (d / 'e1.exp').write_text('# time C_tot C_tot_SD\n0 0 1\n1 7 1\n2 9.5 1\n')
    exp_line = 'experiment: e1, data: e1.exp' + (f', method: {method}' if method else '')
    conf = d / 'job.conf'
    conf.write_text(
        'edition = 2\njob_type = de\npopulation_size = 8\nmax_iterations = 3\n'
        'objective = chi_sq\nmodel: m.bngl\n' + exp_line + '\n'
        + (f'generate_network = {key}\n' if key else '')
        + 'uniform_var = k1 0.1 10\nuniform_var = k2 0.1 10\n')
    return conf


class TestExportWritesTheJobNetworkCap:
    """#901: an edition-2 model with no generate_network line of its own is capped by the job's
    ``generate_network`` key; the export writes the fitter's synthesized line into the model."""

    LINE = 'generate_network({overwrite=>1,max_iter=>1})'

    def test_the_fitters_synthesized_line_is_written(self, tmp_path, monkeypatch):
        from pybnf.parse import load_config
        conf = _chain_job(tmp_path / 'job')
        monkeypatch.chdir(tmp_path / 'job')
        assert load_config(conf.name).models['m'].generate_network_line == self.LINE
        export_job(conf, tmp_path / 'petab')
        model = (tmp_path / 'petab' / 'm.bngl').read_text()
        assert model == _CHAIN_BNGL + f'begin actions\n{self.LINE}\nend actions\n'
        _assert_petab_clean(tmp_path / 'petab')

    def test_the_exported_network_is_the_fitters_network(self, tmp_path, monkeypatch):
        # The oracle: BNG2.pl builds 2 species (A, B) from the fitter's own network-generation
        # file, from the exported model, and from the exported -> re-imported job's file; the
        # uncapped model builds all 3 (the network a PEtab consumer built before this fix).
        pytest.importorskip('petab.v2')
        from pybnf.petab.import_ import import_job
        _bng2_or_skip()
        conf = _chain_job(tmp_path / 'job')
        fit = _fitter_model_text(tmp_path / 'job', conf.name, 'm', monkeypatch, 1.0,
                                 gen_only=True)
        export_job(conf, tmp_path / 'petab')
        exported = (tmp_path / 'petab' / 'm.bngl').read_text()
        imp = import_job(tmp_path / 'petab' / 'problem.yaml', tmp_path / 'imp')
        assert (imp / 'm.bngl').read_text() == exported           # byte-verbatim import
        rt = _fitter_model_text(imp, 'imported.conf', 'm', monkeypatch, 1.0, gen_only=True)
        bng = tmp_path / 'bng'
        counts = {name: _net_species_count(_run_bng2(text, bng, name) / f'{name}.net')
                  for name, text in (('fit', fit), ('exported', exported), ('rt', rt),
                                     ('uncapped', _CHAIN_BNGL + _block(
                                         'generate_network({overwrite=>1})')))}
        assert counts == {'fit': 2, 'exported': 2, 'rt': 2, 'uncapped': 3}

    def test_the_models_own_line_wins_over_the_key_as_in_the_fitter(self, tmp_path,
                                                                      monkeypatch):
        from pybnf.parse import load_config
        own = 'generate_network({overwrite=>1,max_iter=>2})'
        conf = _chain_job(tmp_path / 'job', model_actions=_block(own))
        monkeypatch.chdir(tmp_path / 'job')
        assert load_config(conf.name).models['m'].generate_network_line == own
        export_job(conf, tmp_path / 'petab')
        model = (tmp_path / 'petab' / 'm.bngl').read_text()
        assert own in model and 'max_iter=>1' not in model

    def test_a_network_free_model_gets_no_line(self, tmp_path, monkeypatch):
        # A model whose experiments are all network-free never generates a network in the fit,
        # so the key is not used there and the export writes no line either.
        from pybnf.parse import load_config
        conf = _chain_job(tmp_path / 'job', method='nf')
        monkeypatch.chdir(tmp_path / 'job')
        assert load_config(conf.name).models['m'].generate_network_line is None
        export_job(conf, tmp_path / 'petab')
        assert 'generate_network' not in (tmp_path / 'petab' / 'm.bngl').read_text()

    def test_every_bngl_model_of_a_multi_model_job_gets_the_fitters_line(self, tmp_path,
                                                                          monkeypatch):
        # The key is job-wide: the fitter passes it to every BNGL model (config._load_models).
        from pybnf.parse import load_config
        conf = _write_two_model_bngl_job(tmp_path / 'job')
        conf.write_text(conf.read_text() + 'generate_network = max_iter=>1\n'
                        'population_size = 8\nmax_iterations = 3\n')
        monkeypatch.chdir(tmp_path / 'job')
        fitted = load_config(conf.name)
        export_job(conf, tmp_path / 'petab')
        for stem in ('parabola_v2', 'growth_v2'):
            assert fitted.models[stem].generate_network_line == self.LINE
            assert (tmp_path / 'petab' / f'{stem}.bngl').read_text().endswith(
                f'begin actions\n{self.LINE}\nend actions\n')

    @pytest.mark.bngsim_sbml
    def test_a_mixed_bngl_sbml_job_caps_its_bngl_model_and_carries_sbml_verbatim(
            self, tmp_path, monkeypatch):
        # Review addition: the other multi-model sibling. The fitter passes the key to BNGL
        # models only (config._load_models), so in the shipped BNGL + SBML lesson the BNGL model
        # gets exactly the fitter's line and the SBML model is still copied byte for byte.
        import shutil
        from pybnf.parse import load_config
        job = tmp_path / 'job'
        shutil.copytree(Path(__file__).resolve().parents[1] / 'examples' / 'tutorial'
                        / '31_bngl_sbml_fit', job)
        conf = job / 'bngl_sbml_fit.conf'
        conf.write_text(conf.read_text() + '\ngenerate_network = max_iter=>1\n')
        monkeypatch.chdir(job)
        fitted = load_config(conf.name)
        assert fitted.models['binding_low'].generate_network_line == self.LINE
        assert not hasattr(fitted.models['binding_high'], 'generate_network_line')
        export_job(conf, tmp_path / 'petab')
        assert (tmp_path / 'petab' / 'binding_low.bngl').read_text() == (
            (job / 'binding_low.bngl').read_text() + f'begin actions\n{self.LINE}\nend actions\n')
        assert (tmp_path / 'petab' / 'binding_high.xml').read_bytes() == \
            (job / 'binding_high.xml').read_bytes()

    def test_no_key_writes_no_line(self, tmp_path):
        # The bare default is what every consumer does unasked; the model stays as it was.
        export_job(_chain_job(tmp_path / 'job', key=None), tmp_path / 'petab')
        assert (tmp_path / 'petab' / 'm.bngl').read_text() == _CHAIN_BNGL

    def test_the_shipped_kozer_example_exports_its_cap(self, tmp_path):
        # The reachability case named in the issue: this job's network is unbounded without the
        # cap, and its model has no generate_network line of its own.
        conf = (Path(__file__).resolve().parents[1] / 'examples' / 'real-world' / 'Kozer-2013'
                / 'egfr_ode' / 'egfr_ode.conf')
        export_job(conf, tmp_path / 'petab')
        assert ('generate_network({overwrite=>1,max_stoich=>{EGF=>4,EGFR=>4}})'
                in (tmp_path / 'petab' / 'egfr_ode.bngl').read_text())


class TestConditionMappingUnit:

    def test_absolute_set_is_the_bare_number(self):
        assert mutation_target_value('=', 5.0) == '5'

    def test_relative_op_on_fit_target_is_symbolic(self):
        assert mutation_target_value('*', 2.0, surrogate='v1__REF') == 'v1__REF * 2'
        assert mutation_target_value('/', 4.0, surrogate='k__REF') == 'k__REF / 4'

    @pytest.mark.parametrize('op,val,nominal,expected', [
        ('*', 5.0, 2.0, '10'), ('/', 4.0, 8.0, '2'),
        ('+', 3.0, 2.0, '5'), ('-', 1.0, 2.0, '1')])
    def test_relative_op_on_fixed_target_is_precomputed(self, op, val, nominal, expected):
        assert mutation_target_value(op, val, nominal=nominal) == expected

    def test_relative_op_on_expression_nominal_raises(self):
        with pytest.raises(NotImplementedError) as excinfo:
            mutation_target_value('*', 2.0, nominal=None)
        message = str(excinfo.value)
        # The refusal covers both languages: a BNGL parameter whose value is an expression, and
        # an SBML parameter a rule or an initial assignment defines (#795). It used to name BNGL
        # alone, though an SBML model could already reach it.
        assert 'BNGL' in message and 'SBML' in message
        assert 'initial assignment' in message

    def test_the_refusal_names_the_parameter_when_the_caller_knows_it(self):
        with pytest.raises(NotImplementedError, match="'beta_N'"):
            mutation_target_value('*', 2.0, nominal=None, target='beta_N')

    def test_a_relative_condition_on_a_derived_sbml_parameter_refuses(self, tmp_path):
        # End to end through the exporter's own reader: the model file settles no value for
        # beta_N, so the exporter refuses rather than writing the placeholder attribute times two
        # into conditions.tsv, which is what issue #795 reported.
        from pybnf.petab.conditions import mutation_target_value as target_value
        from pybnf.petab.export import _numeric_nominal, _read_model
        xml = tmp_path / 'derived.xml'
        xml.write_text(
            '''<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2">
  <model id="derived">
    <listOfParameters>
      <parameter id="koff" value="1" constant="true"/>
      <parameter id="Kd" value="2" constant="true"/>
      <parameter id="kon" value="0" constant="true"/>
    </listOfParameters>
    <listOfInitialAssignments>
      <initialAssignment symbol="kon">
        <math xmlns="http://www.w3.org/1998/Math/MathML">
          <apply><divide/><ci>koff</ci><ci>Kd</ci></apply>
        </math>
      </initialAssignment>
    </listOfInitialAssignments>
  </model>
</sbml>
''')
        view = _read_model(xml.read_text(), xml, 'sbml')
        assert _numeric_nominal(view, 'koff') == 1.0      # a literal still has a nominal
        assert _numeric_nominal(view, 'kon') is None      # the placeholder value="0" is gone
        with pytest.raises(NotImplementedError, match="'kon'"):
            target_value('*', 2.0, nominal=_numeric_nominal(view, 'kon'), target='kon')

    def test_surrogate_marker_is_double_underscore(self):
        assert surrogate_name('v1') == 'v1__REF'

    def test_build_dose_response_conditions(self):
        cond, exp, eids = build_dose_response_conditions('dr', 'L', [1.0, 2.0], 100.0)
        assert eids == ['dr_0', 'dr_1']
        assert [(r.condition_id, r.target_id, r.target_value) for r in cond] == [
            ('cond_dr_0', 'L', '1'), ('cond_dr_1', 'L', '2')]
        assert all(e.time == 0.0 for e in exp)

    def test_build_dose_response_conditions_re_pins_the_surrogate_set(self):
        # #892: every p in M is out of the parameter table, so each per-dose condition must set
        # it to its estimate (p = p__REF), as every other condition does. The swept parameter is
        # set by the dose and never pinned, even when it is itself in M.
        cond, _exp, _eids = build_dose_response_conditions(
            'dr', 'L', [1.0, 2.0], float('inf'), surrogate={'kd', 'L'})
        assert [(r.condition_id, r.target_id, r.target_value) for r in cond] == [
            ('cond_dr_0', 'L', '1'), ('cond_dr_0', 'kd', 'kd__REF'),
            ('cond_dr_1', 'L', '2'), ('cond_dr_1', 'kd', 'kd__REF')]


class TestDoseResponseMeasurementPivot:

    def test_each_row_is_its_own_experiment_at_scan_time(self):
        arr = np.array([[1.0, 0.4], [2.0, 0.8]])
        data = Data.from_columns(arr, ['L', 'a'])
        rows = dose_response_measurement_rows(
            data, {'a': 'obs_a'}, 'L', {1.0: 'dr_0', 2.0: 'dr_1'}, scan_time=100.0)
        assert [(r.experiment_id, r.time, r.measurement) for r in rows] == [
            ('dr_0', 100.0, 0.4), ('dr_1', 100.0, 0.8)]

    def test_a_row_is_tagged_by_its_own_dose_not_its_position(self):
        # #895: a replicate whose rows run in a different order from the dose axis is tagged by
        # each row's own dose, and its _SD companion travels with its row.
        arr = np.array([[5.0, 2.6, 0.3], [2.0, 1.1, 0.2], [1.0, 0.45, 0.1]])
        data = Data.from_columns(arr, ['L', 'a', 'a_SD'])
        rows = dose_response_measurement_rows(
            data, {'a': 'obs_a'}, 'L', {1.0: 'dr_0', 2.0: 'dr_1', 5.0: 'dr_2'},
            scan_time=float('inf'))
        assert [(r.experiment_id, r.measurement, r.noise_parameters) for r in rows] == [
            ('dr_2', 2.6, 0.3), ('dr_1', 1.1, 0.2), ('dr_0', 0.45, 0.1)]

    def test_a_dose_outside_the_axis_raises_naming_the_dose(self):
        # A row whose dose has no experiment is refused, never tagged with a neighbour's.
        data = Data.from_columns(np.array([[1.0, 0.4], [3.0, 1.2]]), ['L', 'a'])
        with pytest.raises(PybnfError, match=r'L = 3\.0'):
            dose_response_measurement_rows(
                data, {'a': 'obs_a'}, 'L', {1.0: 'dr_0', 2.0: 'dr_1'}, scan_time=100.0)

    def test_a_file_without_the_swept_column_raises(self):
        data = Data.from_columns(np.array([[1.0, 0.4]]), ['dose', 'a'])
        with pytest.raises(PybnfError, match="swept parameter 'L'"):
            dose_response_measurement_rows(
                data, {'a': 'obs_a'}, 'L', {1.0: 'dr_0'}, scan_time=100.0)
