"""Tests from the eighth independent review of the #956 fix.

``_override_symbol`` now reads any override token that is not a bare id through
libpetab-python's ``sympify_petab``. These tests go past review 7's tokens.

1. Tokens libpetab-python reduces to one symbol by evaluation, not only by sign or ``+ 0``
   (``piecewise(sd, true, 0)``, ``exp(ln(sd))``, ``sd + b - b``, ``sd + time - time``), against
   libpetab-python's own measurement-table reading (``petab.v2.core.Measurement``), and
   through ``import_job`` against its valid set: a name that cancels (``b``) is not introduced.
2. A reduced token does not bring back what the check takes out: a placeholder, ``time``, a
   condition target.
3. What the importer makes of a reduced token: in a constant ``observableParameters`` cell a
   fixed row's nominalValue reaches the formula, and an estimated one is fitted.
4. The outcome for every reduced token is the outcome on main (recorded in
   ``probe_import8_*.log``): strict ``xfail``s for the jobs that import but do not run, in a
   row-varying cell (both columns) and for a fixed row there, where even a bare id fails.
5. A bare token with a letter outside ASCII: libpetab-python cannot read it; the check reads
   it as an id (strict ``xfail``).
6. A number names no parameter and is read at once, also with a huge exponent.

"""
import os
import sys
import time

import pytest

pytest.importorskip('petab.v2')

import sympy as sp  # noqa: E402
from petab.v2.core import Measurement  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_reviewer_956_r7 as r7  # noqa: E402

from pybnf.petab import import_job  # noqa: E402
from pybnf.petab._parameter_ids import _override_symbol  # noqa: E402
from pybnf.printing import PybnfError  # noqa: E402

EST, FIX = r7.EST, r7.FIX


def _libpetab_cell(token):
    """What libpetab-python's measurements table reads from a one-token cell: the id when it
    is one Symbol, None for anything else, 'ERROR' when the row cannot be read."""
    try:
        m = Measurement(observable_id='o', time=1, measurement=1, observable_parameters=token)
    except Exception:
        return 'ERROR'
    (expr,) = m.observable_parameters
    return str(expr) if isinstance(expr, sp.Symbol) else None


# ---------------------------------------------------------------------------
# 1. Tokens reduced by evaluation
# ---------------------------------------------------------------------------

EVALUATED = ['piecewise(sd, true, 0)', 'piecewise(sd, true, b)', 'piecewise(0, false, sd)',
             'piecewise(sd, b > 0, sd)', 'exp(ln(sd))', 'ln(exp(sd))', 'min(sd, sd)',
             'max(sd, -inf)', 'sd*sd/sd', 'sd*b/b', 'sd + b - b', '0*b + sd',
             'sd + time - time', 'time*0+sd', 'cos(0)*sd', 'sd^cos(0)', 'sd+(1<0)',
             'sd-false', '++sd', '----sd', '1e400*0+sd']
NOT_ONE = ['sd*1', 'sd*true', 'sd^1', 'sd/1', 'pow(sd, 1)', 'abs(sd)', 'sqrt(sd^2)',
           '2*sd - sd', 'sd/2 + sd/2', '---sd', '+-sd', 'sd*exp(0)*2', 'sd + inf - inf',
           'sd == sd', '1/0', '0/0', '1e400', 'sqrt(-1)*sd']


@pytest.mark.parametrize('token', EVALUATED)
def test_a_token_libpetab_evaluates_to_one_symbol_names_it(token):
    assert _libpetab_cell(token) == 'sd'
    assert _override_symbol(token) == 'sd'


@pytest.mark.parametrize('token', NOT_ONE)
def test_a_token_libpetab_does_not_reduce_to_a_symbol_names_none(token):
    assert _libpetab_cell(token) in (None, 'ERROR')
    assert _override_symbol(token) is None


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', ['sd + b - b', '0*b + sd', 'sd*b/b', 'piecewise(sd, true, b)'])
def test_a_name_that_cancels_in_a_token_is_not_introduced(tmp_path, column, cell):
    # libpetab-python reads the symbol left after evaluation, so `b` is no parameter of the
    # tables. (In a formula the check deliberately differs; in a token it does not.)
    yaml = r7._problem(tmp_path / 'p', column, cell, 'k' + EST + 'sd' + EST + 'b' + EST)
    assert r7.libpetab_refused(yaml) == {'b'}
    assert r7.importer_refused(yaml, tmp_path / 'out') == {'b'}


# ---------------------------------------------------------------------------
# 2. A reduced token does not bring back what the check takes out
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('token', ['+time', 'time+0', 'piecewise(time, true, 0)', '--time'])
def test_a_token_reduced_to_time_names_no_parameter_row(tmp_path, token):
    assert _libpetab_cell(token) == 'time'
    assert _override_symbol(token) == 'time'      # filtered where the set is built
    yaml = r7._problem(tmp_path / 'p', 'obs', token, 'k' + EST + 'time' + EST)
    with pytest.raises(PybnfError, match="'time' is the simulation time"):
        import_job(yaml, tmp_path / 'out')


@pytest.mark.parametrize('column, cell, row', [
    ('noise', '+noiseParameter1_obsA', 'noiseParameter1_obsA'),
    ('noise', 'noiseParameter1_obsA + 0', 'noiseParameter1_obsA'),
    ('obs', 'piecewise(observableParameter1_obsA, true, 0)', 'observableParameter1_obsA'),
])
def test_a_placeholder_behind_a_reduced_token_is_still_a_placeholder(tmp_path, column, cell, row):
    yaml = r7._problem(tmp_path / 'p', column, cell, 'k' + EST + row + EST)
    assert r7.libpetab_refused(yaml) == {row}
    assert r7.importer_refused(yaml, tmp_path / 'out') == {row}


@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', ['+v3', 'v3 + 0', 'exp(ln(v3))'])
def test_a_condition_target_behind_a_reduced_token_is_still_refused(tmp_path, column, cell):
    yaml = r7._problem(tmp_path / 'p', column, cell, 'k' + EST + 'v3' + EST,
                       conditions='c1\tv3\t2\n')
    assert r7.libpetab_refused(yaml) == {'v3'}
    with pytest.raises(PybnfError, match="the condition 'c1' sets it"):
        import_job(yaml, tmp_path / 'out')


# ---------------------------------------------------------------------------
# 3. What the importer makes of a reduced token in a constant observableParameters cell
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('cell', ['+sd', '--sd', 'sd+0', 'piecewise(sd, true, 0)',
                                  'exp(ln(sd))', 'sd*sd/sd', 'min(sd, sd)', 'sd + b - b'])
def test_a_fixed_row_named_through_a_reduced_token_keeps_its_value(tmp_path, cell):
    # The #956 failure was a fixed row dropped without a message. The row is allowed through
    # the reduced token, so its nominalValue (7) has to reach the job.
    yaml = r7._problem(tmp_path / 'p', 'obs', cell, 'k' + EST + 'sd' + FIX)
    assert r7.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert r7._conf_lines(tmp_path / 'out', 'observable:') == ['observable: obsA, formula: 7*A']
    assert sorted(v.name for v in r7._loaded(tmp_path / 'out').variables) == ['k']


@pytest.mark.parametrize('cell, formula', [('+sd', 'A*sd'), ('sd+0', 'A*(sd + 0)'),
                                           ('exp(ln(sd))', 'A*sd'), ('cos(0)*sd', 'A*sd*cos(0)')])
def test_an_estimated_row_named_through_a_reduced_token_is_fitted(tmp_path, cell, formula):
    yaml = r7._problem(tmp_path / 'p', 'obs', cell, 'k' + EST + 'sd' + EST)
    import_job(yaml, tmp_path / 'out')
    assert r7._conf_lines(tmp_path / 'out', 'observable:') == [f'observable: obsA, formula: {formula}']
    assert sorted(v.name for v in r7._loaded(tmp_path / 'out').variables) == ['k', 'sd']


# ---------------------------------------------------------------------------
# 4. Jobs that pass the check but do not run (the same on main)
# ---------------------------------------------------------------------------

def _row_varying(root, column, cell, first, params):
    """r7's problem with the first measurement's cell replaced, so the cell varies by row."""
    yaml = r7._problem(root, column, cell, params)
    path = root / 'measurements.tsv'
    lines = path.read_text().splitlines()
    lines[1] = lines[1].rsplit('\t', 1)[0] + '\t' + first
    path.write_text('\n'.join(lines) + '\n')
    return yaml


def _objective(out, point):
    from pybnf.parse import load_config
    from pybnf.pset import PSet
    cwd = os.getcwd()
    os.chdir(out)
    try:
        conf = load_config('imported.conf')
        pset = PSet([v.set_value(point[v.name]) for v in conf.variables])
        folder = out / 'sim'
        folder.mkdir(exist_ok=True)
        res = {name: m.copy_with_param_set(pset).execute(str(folder), 'sim', 60)
               for name, m in conf.models.items()}
        return conf.obj.evaluate_multiple(res, conf.exp_data, pset, show_warnings=False)
    finally:
        os.chdir(cwd)


@pytest.mark.parametrize('column', ['noise', 'obs'])
def test_control_a_row_varying_cell_of_bare_estimated_ids_runs(tmp_path, column):
    yaml = _row_varying(tmp_path / 'p', column, 'sd', 'b', 'k' + EST + 'sd' + EST + 'b' + EST)
    assert r7.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    value = _objective(tmp_path / 'out', {'k': 0.5, 'sd': 7.0, 'b': 2.0})
    assert value == value and abs(value) != float('inf')


# A row-varying cell is written to the measurement_params sidecar as written. The fitter reads
# a sidecar token as a number or an id, so `+sd` or `(sd)` there is an id nothing declares, and
# the conf does not load ("Free parameter(s) match no model parameter: sd"). Both columns, so
# also observableParameters, where the PR text says `(sd)` imports a job that loads.
@pytest.mark.xfail(strict=True, reason='a row-varying token that is not a bare id is written '
                   'to the sidecar as written, and the conf does not load (as on main)')
@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', ['(sd)', '+sd', 'sd+0'])
def test_a_row_varying_token_libpetab_reads_as_an_id_gives_a_job_that_loads(tmp_path, column, cell):
    yaml = _row_varying(tmp_path / 'p', column, cell, 'b', 'k' + EST + 'sd' + EST + 'b' + EST)
    assert r7.lint_messages(yaml) == []
    assert r7.importer_refused(yaml, tmp_path / 'out') == set()
    r7._loaded(tmp_path / 'out')


# A FIXED parameter named by a row-varying cell: the import succeeds, the conf loads, the
# nominalValue (7) is in no file of the job, and scoring raises KeyError('sd'). This is the
# kind of row #956 is about (a fixed value that does not reach the job), though it fails at
# the first evaluation instead of fitting something else. A bare id does it too, on main too.
@pytest.mark.xfail(strict=True, raises=KeyError, reason='a fixed parameter named by a '
                   'row-varying cell is not inlined into the sidecar; scoring raises KeyError '
                   '(as on main)')
@pytest.mark.parametrize('column', ['noise', 'obs'])
@pytest.mark.parametrize('cell', ['sd', '+sd'])
def test_a_fixed_row_named_by_a_row_varying_cell_reaches_the_job(tmp_path, column, cell):
    yaml = _row_varying(tmp_path / 'p', column, cell, 'b', 'k' + EST + 'sd' + FIX + 'b' + EST)
    assert r7.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert sorted(v.name for v in r7._loaded(tmp_path / 'out').variables) == ['b', 'k']
    _objective(tmp_path / 'out', {'k': 0.5, 'b': 2.0})


# In a two-token noiseParameters cell the tokens are substituted into the noiseFormula, so an
# estimated reduced token works; a fixed one is not inlined and the conf does not load, with a
# message about an observableFormula.
def test_a_two_token_noise_cell_with_an_estimated_reduced_token_loads(tmp_path):
    yaml = r7._problem(tmp_path / 'p', 'noise', '+sd;b', 'k' + EST + 'sd' + EST + 'b' + EST,
                       tokens=2)
    import_job(yaml, tmp_path / 'out')
    assert r7._conf_lines(tmp_path / 'out', 'noise_model') == [
        'noise_model A = gaussian, sigma = prediction_formula A*b + sd']
    assert sorted(v.name for v in r7._loaded(tmp_path / 'out').variables) == ['b', 'k', 'sd']


@pytest.mark.xfail(strict=True, reason='a fixed parameter behind a reduced token of a '
                   'two-token noiseParameters cell is not inlined (as on main)')
def test_a_two_token_noise_cell_with_a_fixed_reduced_token_loads(tmp_path):
    yaml = r7._problem(tmp_path / 'p', 'noise', '+sd;b', 'k' + EST + 'sd' + FIX + 'b' + EST,
                       tokens=2)
    assert r7.lint_messages(yaml) == []
    import_job(yaml, tmp_path / 'out')
    assert r7._conf_lines(tmp_path / 'out', 'noise_model') == [
        'noise_model A = gaussian, sigma = prediction_formula A*b + 7']
    r7._loaded(tmp_path / 'out')


# ---------------------------------------------------------------------------
# 5. A bare token outside PEtab's id alphabet
# ---------------------------------------------------------------------------

@pytest.mark.xfail(strict=True, reason='a bare token is matched with \\w, which takes letters '
                   'and digits outside ASCII; libpetab-python cannot read the table')
@pytest.mark.parametrize('token', ['sdé', 'sd١'])
def test_a_bare_token_libpetab_cannot_read_names_no_parameter(token):
    assert _libpetab_cell(token) == 'ERROR'
    assert _override_symbol(token) is None


# ---------------------------------------------------------------------------
# 6. Cost
# ---------------------------------------------------------------------------

def test_numeric_override_tokens_are_read_at_a_bounded_cost():
    # A numeric noiseParameters cell (a per-point sigma) is the common case. The limit is
    # generous: it records the order of magnitude.
    _override_symbol('0.5')                               # the import of petab and sympy
    start = time.perf_counter()
    for i in range(2000):
        assert _override_symbol(f'{i / 7:.6g}') is None
    assert time.perf_counter() - start < 30


# A numeric cell with a very large exponent: float() reads `1e10000000` as inf at once, and
# main imports the problem at once. sympify_petab builds the exact power of ten and does not
# return, so a number must not reach it. Run in a child process: that computation is in C and
# a signal handler does not interrupt it.
@pytest.mark.parametrize('token', ['1e10000000', '1e-100000000'])
def test_a_number_with_a_huge_exponent_is_read_at_once(token):
    import subprocess
    code = ('import sys; from pybnf.petab._parameter_ids import _override_symbol; '
            'print(_override_symbol(sys.argv[1]))')
    try:
        done = subprocess.run([sys.executable, '-c', code, token], capture_output=True,
                              text=True, timeout=20, env=os.environ)
    except subprocess.TimeoutExpired:
        pytest.fail('no answer in 20 s')
    assert done.stdout.strip() == 'None'
