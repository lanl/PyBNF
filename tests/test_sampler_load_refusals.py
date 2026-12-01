"""Sampler settings that ran to a wrong or empty result, now refused when the configuration loads.

* #921 -- a ``max_iterations`` / ``burn_in`` / ``sample_every`` combination under which no
  iteration records a draw. dream and p_dream never checked it, so a run with the default
  ``burn_in`` reported "Fitting complete" with an empty samples.txt.
* #935, #862 -- ``bootstrap`` with a sampler. mh, pt and am crashed at the first replicate after
  the whole main run; dream and p_dream reported a prior draw as each replicate's fit.
* #860 -- ``beta`` / ``beta_range`` on am, dream, p_dream and hmc, which sample the beta = 1
  posterior whatever beta says.
* #1013 -- ``starting_params`` with the wrong number of values, a value outside its box, or
  beside ``continue_run``; and a start point beside ``continue_run``.
* #1014 -- start_point.txt labelled values set by ``starting_params`` or ``continue_run`` as
  ``sampled``.

Each refusal is tested for the cause its message names, beside the nearest configuration that
must still load. The oracles that do not go through PyBNF are counts and values worked out by
hand: which iterations of a short run record a draw, and the start values a conf writes.
"""

import os

import numpy as np
import pytest

from . import integration_harness as H
from .context import config, parse, printing
from pybnf.algorithms.samplers.base import BETA_READERS
from pybnf.registry import FIT_TYPE_REGISTRY

SAMPLERS = sorted(c for c, e in FIT_TYPE_REGISTRY.items() if e.family == 'sampler')
# The samplers that record a draw at iteration i when burn_in < i <= max_iterations and
# i % sample_every == 0. hmc keeps every post-warmup draw instead.
BURN_IN_SAMPLERS = ['am', 'dream', 'mh', 'p_dream', 'pt']

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'population_size = 4', 'random_seed = 1', 'verbosity = 0', 'output_dir = out']
# A sampling window every burn_in sampler accepts: draws at iterations 21..40.
_WINDOW = ['max_iterations = 40', 'burn_in = 20', 'adaptive = 5', 'sample_every = 1']


def _lines(job_type, *extra, window=True):
    return _HEAD + ['job_type = %s' % job_type] + (_WINDOW if window else []) + list(extra)


def _load(tmp_path, monkeypatch, lines):
    monkeypatch.chdir(tmp_path)
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


def _refusal(tmp_path, monkeypatch, lines):
    with pytest.raises(printing.PybnfError) as info:
        _load(tmp_path, monkeypatch, lines)
    return info.value


def _algorithm(tmp_path, monkeypatch, lines):
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    return _create_algorithm(_load(tmp_path, monkeypatch, lines))


def test_the_sampler_sets_are_the_registry_family():
    """The refusals read the registry, so a sampler added later is covered. If this list
    changes, decide which of the sets below the new sampler belongs to."""
    assert SAMPLERS == ['am', 'dream', 'hmc', 'mh', 'p_dream', 'pt']
    assert sorted(c for c in SAMPLERS
                  if FIT_TYPE_REGISTRY[c].cls.SAMPLES_AFTER_BURN_IN) == BURN_IN_SAMPLERS
    assert BETA_READERS == {'mh', 'pt'}


# =============================================================================================
# #921: a run that can record no draw
# =============================================================================================

@pytest.mark.parametrize('job_type', BURN_IN_SAMPLERS)
def test_max_iterations_not_above_burn_in_is_refused(tmp_path, monkeypatch, job_type):
    """The issue's case: max_iterations = 400 and no burn_in line, so burn_in is 10000."""
    error = _refusal(tmp_path, monkeypatch, _lines(job_type, 'max_iterations = 400',
                                                   'sample_every = 2', window=False))
    assert error.log_message == ('max_iterations (400) must be greater than burn_in (10000), '
                                 'otherwise no samples will be collected.')
    assert 'burn_in defaults to 10000' in error.message


@pytest.mark.parametrize('job_type', BURN_IN_SAMPLERS)
def test_a_window_with_no_multiple_of_sample_every_is_refused(tmp_path, monkeypatch, job_type):
    """max_iterations > burn_in is not enough: iterations 401..450 hold no multiple of 100."""
    error = _refusal(tmp_path, monkeypatch, _lines(
        job_type, 'max_iterations = 450', 'burn_in = 400', 'adaptive = 5',
        'sample_every = 100', window=False))
    assert error.log_message == 'no iteration of this run records a sample'
    assert 'No iteration from 401 to max_iterations (450) is a multiple of 100' in error.message


@pytest.mark.parametrize('job_type', BURN_IN_SAMPLERS)
def test_sample_every_below_one_is_refused(tmp_path, monkeypatch, job_type):
    error = _refusal(tmp_path, monkeypatch, _lines(
        job_type, 'max_iterations = 40', 'burn_in = 20', 'adaptive = 5', 'sample_every = 0',
        window=False))
    assert error.log_message == 'sample_every must be at least 1, got 0'


def test_hmc_does_not_read_burn_in(tmp_path, monkeypatch):
    """hmc keeps every post-warmup draw, so a burn_in above max_iterations means nothing to it
    and must not be refused."""
    conf = _load(tmp_path, monkeypatch, _lines('hmc', 'max_iterations = 20', 'num_warmup = 10',
                                               'num_samples = 10', window=False))
    assert conf.config['burn_in'] == 10000


# Iterations 21..30 with sample_every = 10: only iteration 30 records a draw, so each of the
# four chains writes exactly one row. One iteration fewer and the window holds no multiple of 10.
_EDGE = ['burn_in = 20', 'adaptive = 5', 'sample_every = 10', 'output_hist_every = 1000000']


@pytest.mark.parametrize('job_type', ['am', 'dream', 'mh', 'p_dream'])
def test_the_smallest_accepted_window_is_the_edge(tmp_path, monkeypatch, job_type):
    """max_iterations = 29: iterations 21..29 hold no multiple of 10, so nothing is recorded."""
    error = _refusal(tmp_path, monkeypatch,
                     _lines(job_type, 'max_iterations = 29', *_EDGE, window=False))
    assert error.log_message == 'no iteration of this run records a sample'


# (max_iterations, rows): draws at iterations 30 (one per chain), or 30, 40 and 50 (three per
# chain), counted by hand from burn_in = 20 and sample_every = 10 for the four chains.
@pytest.mark.parametrize('max_iterations, rows', [(30, 4), (50, 12)])
@pytest.mark.parametrize('job_type', ['am', 'dream', 'mh', 'p_dream'])
def test_an_accepted_window_records_the_hand_counted_draws(tmp_path, monkeypatch, job_type,
                                                           max_iterations, rows):
    alg = _algorithm(tmp_path, monkeypatch, _lines(
        job_type, 'max_iterations = %d' % max_iterations, *_EDGE, window=False))
    H.drive(alg)
    lines = [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
             if not line.startswith('#')]
    assert len(lines) == rows


# =============================================================================================
# #935, #862: bootstrap with a sampler
# =============================================================================================

@pytest.mark.parametrize('job_type', SAMPLERS)
def test_bootstrap_is_refused_for_every_sampler(tmp_path, monkeypatch, job_type):
    extra = ['beta_range = 0.5 1'] if job_type == 'pt' else []
    _load(tmp_path, monkeypatch, _lines(job_type, *extra))     # the same job without it loads
    error = _refusal(tmp_path, monkeypatch, _lines(job_type, *extra, 'bootstrap = 2'))
    assert error.log_message == 'bootstrap is not supported for job_type = %s' % job_type
    assert "'bootstrap = 2'" in error.message


def test_bootstrap_still_loads_for_an_optimizer(tmp_path, monkeypatch):
    conf = _load(tmp_path, monkeypatch,
                 _HEAD + ['job_type = de', 'max_iterations = 5', 'bootstrap = 2'])
    assert conf.config['bootstrap'] == 2


# =============================================================================================
# #860: beta on a sampler that does not temper
# =============================================================================================

NON_TEMPERING = [c for c in SAMPLERS if c not in BETA_READERS]


@pytest.mark.parametrize('job_type', NON_TEMPERING)
def test_a_beta_other_than_one_is_refused(tmp_path, monkeypatch, job_type):
    error = _refusal(tmp_path, monkeypatch, _lines(job_type, 'beta = 0.25'))
    assert error.log_message == "'beta' is not read by job_type = %s" % job_type
    assert "'beta = 0.25'" in error.message and 'Only mh and pt read beta' in error.message


@pytest.mark.parametrize('job_type', NON_TEMPERING)
def test_beta_range_is_refused(tmp_path, monkeypatch, job_type):
    error = _refusal(tmp_path, monkeypatch, _lines(job_type, 'beta_range = 0.5 1'))
    assert error.log_message == "'beta_range' is not read by job_type = %s" % job_type


@pytest.mark.parametrize('job_type', NON_TEMPERING)
def test_beta_one_still_loads(tmp_path, monkeypatch, job_type):
    """beta = 1 is the posterior every one of them samples, so saying so is not an error."""
    conf = _load(tmp_path, monkeypatch, _lines(job_type, 'beta = 1'))
    assert conf.config['beta_list'] == [1.0] * 4


def test_the_tempering_samplers_still_read_beta(tmp_path, monkeypatch):
    assert _load(tmp_path, monkeypatch,
                 _lines('mh', 'beta = 0.25')).config['beta_list'] == [0.25] * 4
    pt = _load(tmp_path, monkeypatch, _lines('pt', 'beta_range = 0.5 1')).config['beta_list']
    assert pt[0] == pytest.approx(0.5) and pt[-1] == pytest.approx(1.0) and len(pt) == 4


# =============================================================================================
# #1013: starting_params checked at load
# =============================================================================================

_SP = ['uniform_var = kcat 0.5 50', 'uniform_var = Km 1 500', 'loguniform_var = alpha 0.1 20']


def _sp_lines(job_type, *extra):
    head = [line for line in _HEAD if not line.startswith(('uniform_var', 'objective'))]
    return (head + ['objective = expression',
                    'expression = 0.5*((kcat - 7)/2)^2 + 0.5*((Km - 70)/20)^2'
                    ' + 0.5*((alpha - 3)/1)^2']
            + _SP + ['job_type = %s' % job_type] + _WINDOW + list(extra))


@pytest.mark.petab
@pytest.mark.parametrize('values, count', [('7 70 3 99', 4), ('7 70', 2)])
def test_the_wrong_number_of_values_is_refused(tmp_path, monkeypatch, values, count):
    error = _refusal(tmp_path, monkeypatch, _sp_lines('am', 'starting_params = %s' % values))
    assert error.log_message == ("'starting_params' has %d values for 3 free parameters" % count)
    assert 'declared: kcat, Km, alpha' in error.message


@pytest.mark.petab
@pytest.mark.parametrize('job_type', SAMPLERS)
def test_a_value_outside_its_box_is_refused(tmp_path, monkeypatch, job_type):
    """The issue's line: kcat = 69.99 is above kcat's upper bound of 50."""
    extra = ['beta_range = 0.5 1'] if job_type == 'pt' else []
    error = _refusal(tmp_path, monkeypatch,
                     _sp_lines(job_type, 'starting_params = 69.99 70 3', *extra))
    assert error.log_message == "start point out of bounds for 'kcat'"
    assert "Value 1 of 'starting_params' (69.99), which is for 'kcat'" in error.message
    assert '[0.5, 50]' in error.message and 'declaration order' in error.message


@pytest.mark.petab
@pytest.mark.parametrize('values, cause', [
    ('7 inf 3', "non-finite start point for 'Km'"),
    ('7 70 -3', "non-positive start point for log-scaled parameter 'alpha'"),
    ('7 70 25', "start point out of bounds for 'alpha'"),
])
def test_each_value_gets_the_start_point_checks(tmp_path, monkeypatch, values, cause):
    error = _refusal(tmp_path, monkeypatch, _sp_lines('am', 'starting_params = %s' % values))
    assert error.log_message == cause


@pytest.mark.petab
def test_continue_run_and_starting_params_together_are_refused(tmp_path, monkeypatch):
    error = _refusal(tmp_path, monkeypatch,
                     _sp_lines('am', 'starting_params = 7 70 3', 'continue_run = 1'))
    assert error.log_message == "both 'starting_params' and 'continue_run' are set"


@pytest.mark.petab
@pytest.mark.parametrize('spelling', ['start_point', 'initial_value'])
def test_continue_run_and_a_start_point_together_are_refused(tmp_path, monkeypatch, spelling):
    """continue_run overwrote the start point's chain with MLE_params.txt."""
    lines = _sp_lines('am', 'continue_run = 1')
    if spelling == 'start_point':
        lines.append('start_point = kcat 7')
    else:
        lines = [line for line in lines if not line.startswith('uniform_var = kcat')]
        lines.append('parameter: kcat, lower: 0.5, upper: 50, initial_value: 7')
    error = _refusal(tmp_path, monkeypatch, lines)
    assert error.log_message == 'both start_point and continue_run are set'


@pytest.mark.petab
@pytest.mark.parametrize('job_type', ['am', 'dream', 'mh'])
def test_accepted_values_seed_every_chain_by_declaration_order(tmp_path, monkeypatch, job_type):
    alg = _algorithm(tmp_path, monkeypatch, _sp_lines(job_type, 'starting_params = 7 70 3'))
    os.makedirs(alg.res_dir, exist_ok=True)
    first = alg.start_run()
    assert len(first) == 4
    for pset in first:
        assert [(p.name, p.value) for p in pset] == [('kcat', 7.0), ('Km', 70.0), ('alpha', 3.0)]


# =============================================================================================
# #1014: start_point.txt names where a sampler's start came from
# =============================================================================================

def _start_point_rows(path):
    rows = {}
    for line in open(path):
        if line.startswith('#') or line.startswith('starts'):
            continue
        name, value, source, lo, hi = line.rstrip('\n').split('\t')
        rows[name] = (float(value), source)
    return rows


@pytest.mark.petab
def test_starting_params_rows_are_labelled_starting_params(tmp_path, monkeypatch):
    alg = _algorithm(tmp_path, monkeypatch, _sp_lines('am', 'starting_params = 7 70 3'))
    os.makedirs(alg.res_dir, exist_ok=True)
    alg._emit_start_point(alg.start_run())
    path = tmp_path / 'out' / 'Results' / 'start_point.txt'
    assert _start_point_rows(path) == {'kcat': (7.0, 'starting_params'),
                                       'Km': (70.0, 'starting_params'),
                                       'alpha': (3.0, 'starting_params')}
    text = path.read_text()
    assert 'starts_pinned\t1' in text
    assert '#         starting_params --' in text and '#         continue_run --' in text


@pytest.mark.petab
def test_continue_run_rows_are_labelled_continue_run(tmp_path, monkeypatch):
    adaptive = tmp_path / 'out' / 'adaptive_files'
    adaptive.mkdir(parents=True)
    np.savetxt(adaptive / 'MLE_params.txt', [3.0, 60.0, 0.5])     # kcat, Km, alpha
    np.savetxt(adaptive / 'diff.txt', [0.1])
    np.savetxt(adaptive / 'diffMatrix.txt', np.eye(3))
    alg = _algorithm(tmp_path, monkeypatch, _sp_lines('am', 'continue_run = 1'))
    os.makedirs(alg.res_dir, exist_ok=True)
    alg._emit_start_point(alg.start_run())
    assert _start_point_rows(tmp_path / 'out' / 'Results' / 'start_point.txt') == {
        'kcat': (3.0, 'continue_run'), 'Km': (60.0, 'continue_run'),
        'alpha': (0.5, 'continue_run')}


@pytest.mark.petab
def test_an_unseeded_sampler_still_says_sampled(tmp_path, monkeypatch):
    alg = _algorithm(tmp_path, monkeypatch, _sp_lines('am'))
    os.makedirs(alg.res_dir, exist_ok=True)
    alg._emit_start_point(alg.start_run())
    path = tmp_path / 'out' / 'Results' / 'start_point.txt'
    assert {source for _, source in _start_point_rows(path).values()} == {'sampled'}
    assert 'starts_pinned\t0' in path.read_text()
