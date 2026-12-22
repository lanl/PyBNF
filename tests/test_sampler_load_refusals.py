"""Sampler settings that ran to a wrong or empty result, now refused when a fresh run starts.

The refusals are made by ``Configuration.check_sampler_run_settings``, which ``pybnf.main``
calls when a fresh run starts, not when a configuration loads: a configuration is also loaded to
read a finished run back and to resume one, and a run made before these refusals was valid when
it was made (the precedent is ``check_trajectory_output_job_type``, #990).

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
    w = (['num_warmup = 10', 'num_samples = 10'] if job_type == 'hmc' else _WINDOW) if window else []
    return _HEAD + ['job_type = %s' % job_type] + w + list(extra)


def _configuration(tmp_path, monkeypatch, lines):
    """The configuration as a read-back or a resume loads it: no fresh-run checks."""
    monkeypatch.chdir(tmp_path)
    return config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))


def _load(tmp_path, monkeypatch, lines):
    """The configuration as a fresh run takes it: loaded, then checked."""
    conf = _configuration(tmp_path, monkeypatch, lines)
    conf.check_sampler_run_settings()
    return conf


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
    assert 'If the config file does not set burn_in, it is 10000.' in error.message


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
    """hmc keeps every post-warmup draw, so burn_in means nothing to it and must not be
    refused."""
    conf = _load(tmp_path, monkeypatch, _lines('hmc', 'num_warmup = 10',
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
    """With data to resample. An objective that computes its own score has none, so it is
    refused with an optimizer too (#822, #1015)."""
    (tmp_path / 'decay.bngl').write_text(
        'begin model\nbegin parameters\n  k 0.5\nend parameters\n'
        'begin molecule types\n  A()\nend molecule types\n'
        'begin seed species\n  A() 100\nend seed species\n'
        'begin observables\n  Molecules Atot A()\nend observables\n'
        'begin reaction rules\n  A() -> 0 k\nend reaction rules\nend model\n')
    (tmp_path / 'decay.exp').write_text('# time\tAtot\n0\t100\n1\t61\n2\t37\n')
    optimizer = ['job_type = de', 'population_size = 4', 'max_iterations = 5', 'bootstrap = 2']
    conf = _load(tmp_path, monkeypatch, [
        'edition = 2', 'model: decay.bngl', 'experiment: d, data: decay.exp', 'objective = sos',
        'uniform_var = k 0.1 2'] + optimizer)
    assert conf.config['bootstrap'] == 2
    error = _refusal(tmp_path, monkeypatch, _HEAD + optimizer)
    assert error.log_message == 'bootstrap has nothing to resample with objective = gaussian'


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
# #1013: starting_params checked when a run starts
# =============================================================================================

_SP = ['uniform_var = kcat 0.5 50', 'uniform_var = Km 1 500', 'loguniform_var = alpha 0.1 20']


def _sp_lines(job_type, *extra):
    head = [line for line in _HEAD if not line.startswith(('uniform_var', 'objective'))]
    w = ['num_warmup = 10', 'num_samples = 10'] if job_type == 'hmc' else _WINDOW
    return (head + ['objective = expression',
                    'expression = 0.5*((kcat - 7)/2)^2 + 0.5*((Km - 70)/20)^2'
                    ' + 0.5*((alpha - 3)/1)^2']
            + _SP + ['job_type = %s' % job_type] + w + list(extra))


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


# =============================================================================================
# Review round 1
# =============================================================================================

# One conf per refusal. Each must still LOAD (a finished run's archived conf is reloaded to read
# it back, and -r reloads it to resume), and be refused only when a fresh run starts.
_REFUSED_AT_RUN_START = {
    'bootstrap': _lines('mh', 'bootstrap = 2'),
    'beta': _lines('am', 'beta = 0.25'),
    'beta_range': _lines('dream', 'beta_range = 0.5 1'),
    'window': _lines('dream', 'max_iterations = 400', window=False),
    'starting_params beside continue_run': _sp_lines('am', 'starting_params = 7 70 3',
                                                     'continue_run = 1'),
    'starting_params count': _sp_lines('am', 'starting_params = 7 70 3 99'),
}


@pytest.mark.petab
@pytest.mark.parametrize('case', sorted(_REFUSED_AT_RUN_START))
def test_a_refused_conf_still_loads_for_read_back_and_resume(tmp_path, monkeypatch, case):
    conf = _configuration(tmp_path, monkeypatch, _REFUSED_AT_RUN_START[case])
    with pytest.raises(printing.PybnfError):
        conf.check_sampler_run_settings()


def test_a_fresh_cli_run_is_refused_before_its_output_directory_is_made(tmp_path, monkeypatch):
    """The refusal is wired into pybnf.main: #921's own dream conf stops with exit 1, and the
    output directory is never made."""
    from . import lwf_harness as L
    (tmp_path / 'dream.conf').write_text('\n'.join(
        _lines('dream', 'max_iterations = 400', 'sample_every = 2', window=False)) + '\n')
    assert L.run_main(monkeypatch, tmp_path, tmp_path / 'dream.conf') == 1
    assert not (tmp_path / 'out').exists()


@pytest.mark.parametrize('job_type', ['de', 'pso'])
def test_a_stray_continue_run_on_an_optimizer_keeps_its_start_point(tmp_path, monkeypatch,
                                                                    job_type):
    """continue_run is a sampler key; an optimizer reports it unused and does read its start
    point, so the start point + continue_run refusal does not apply (review F1)."""
    conf = _load(tmp_path, monkeypatch, _HEAD + ['job_type = %s' % job_type,
                                                 'max_iterations = 5', 'continue_run = 1',
                                                 'start_point = g1 1.5'])
    assert conf.start_point == {'g1': 1.5}


def test_am_needs_a_draw_after_burn_in_plus_adaptive(tmp_path, monkeypatch):
    """am's combined_params.txt keeps iterations after burn_in + adaptive = 35. Iterations 36..38
    hold no multiple of 10, so the run is refused (review F4), and the message says which file
    would be empty: samples.txt does get iteration 30 (review 2, finding 2). 36..40 hold 40."""
    combined = 'Results/A_MCMC/Runs/combined_params.txt'
    error = _refusal(tmp_path, monkeypatch, _lines('am', 'max_iterations = 38', 'burn_in = 20',
                                                   'adaptive = 15', 'sample_every = 10',
                                                   window=False))
    assert error.log_message == 'no iteration of this run records a draw into %s' % combined
    assert 'after burn_in + adaptive (35)' in error.message
    assert 'no samples' not in error.message
    error = _refusal(tmp_path, monkeypatch, _lines('am', 'max_iterations = 35', 'burn_in = 20',
                                                   'adaptive = 15', 'sample_every = 1',
                                                   window=False))
    assert error.log_message == ('max_iterations (35) must be greater than burn_in + adaptive '
                                 '(35), otherwise %s gets no draw.' % combined)
    assert 'If the config file does not set burn_in or adaptive, each is 10000.' in error.message
    # am's own rule, which its constructor applies after the output directory is cleared, is
    # applied before it now (review 2, finding 3).
    error = _refusal(tmp_path, monkeypatch, _lines('am', 'max_iterations = 36', 'burn_in = 20',
                                                   'adaptive = 15', 'sample_every = 1',
                                                   window=False))
    assert 'at least 2 more' in error.log_message
    _load(tmp_path, monkeypatch, _lines('am', 'max_iterations = 40', 'burn_in = 20',
                                        'adaptive = 15', 'sample_every = 10', window=False))


@pytest.mark.parametrize('key', ['burn_in', 'adaptive'])
@pytest.mark.parametrize('job_type', ['am', 'dream', 'mh'])
def test_a_negative_iteration_count_is_refused(tmp_path, monkeypatch, job_type, key):
    """A negative burn_in let "iteration" 0 count as a draw (review F3), and a negative burn_in
    or adaptive misplaces where am's combined_params.txt begins (review 3, finding 5). adaptive
    is a window only for am."""
    lines = _lines(job_type, 'max_iterations = 16', 'sample_every = 9', window=False)
    lines += ['burn_in = -1', 'adaptive = 5'] if key == 'burn_in' else ['burn_in = 1',
                                                                        'adaptive = -1']
    if key == 'adaptive' and job_type != 'am':
        _load(tmp_path, monkeypatch, lines)
        return
    error = _refusal(tmp_path, monkeypatch, lines)
    assert error.log_message == '%s must be 0 or more, got -1' % key


@pytest.mark.parametrize('job_type', NON_TEMPERING)
def test_a_list_of_ones_is_refused_because_it_sets_population_size(tmp_path, monkeypatch,
                                                                   job_type):
    """beta = 1 1 1 is the beta = 1 posterior, but the list still set population_size to 3
    (review F5)."""
    error = _refusal(tmp_path, monkeypatch, _lines(job_type, 'beta = 1 1 1'))
    assert "'beta = 1 1 1'" in error.message
    assert 'a list of 3 betas would set population_size to 3' in error.message


# =============================================================================================
# Review round 2
# =============================================================================================

def test_hmc_needs_at_least_one_draw(tmp_path, monkeypatch):
    error = _refusal(tmp_path, monkeypatch, _lines('hmc',
                                                   'num_warmup = 10', 'num_samples = 0',
                                                   window=False))
    assert error.log_message == 'num_samples must be at least 1, got 0'


def test_a_negative_bootstrap_still_means_none(tmp_path, monkeypatch):
    """main bootstraps only when bootstrap > 0, so -1 was never a request for replicates."""
    conf = _load(tmp_path, monkeypatch, _lines('mh', 'bootstrap = -1'))
    assert conf.config['bootstrap'] == -1


def test_a_sampler_started_directly_checks_its_own_budget(tmp_path, monkeypatch):
    """A sampler built and started without pybnf.main (no fresh-run check) still refuses a run
    that would record nothing: start_run applies the class's rule (review 2, finding 4)."""
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    alg = _create_algorithm(_configuration(tmp_path, monkeypatch, _lines(
        'dream', 'max_iterations = 400', window=False)))
    os.makedirs(alg.res_dir, exist_ok=True)
    with pytest.raises(printing.PybnfError, match='must be greater than burn_in'):
        alg.start_run()


def _backup_of_an_unchecked_run(tmp_path, monkeypatch, lines):
    """Pickle a just-started run of ``lines`` as a release before these refusals would have."""
    import pickle
    from pybnf.pybnf import _create_algorithm
    from . import lwf_harness as L
    (tmp_path / 'x.conf').write_text('\n'.join(lines) + '\n')
    alg = _create_algorithm(_configuration(tmp_path, monkeypatch, lines))
    os.makedirs(alg.res_dir)
    os.makedirs(alg.sim_dir)
    with monkeypatch.context() as m:
        m.setattr(type(alg), 'check_run_budget',
                  classmethod(lambda cls, conf, max_iterations=None: None))
        pending = alg.start_run()
    with open(tmp_path / 'out' / 'alg_backup.bp', 'wb') as f:
        pickle.dump((alg, pending), f)
    return lambda *flags: L.run_main(monkeypatch, tmp_path, tmp_path / 'x.conf', '-r', *flags,
                                     overwrite=False)


def test_a_resume_that_would_record_nothing_is_refused_until_iterations_are_added(tmp_path,
                                                                                 monkeypatch,
                                                                                 capsys):
    """burn_in = 10, max_iterations = 9: the resumed run would end empty, so -r alone is
    refused; -r 41 makes it a 50-iteration run, which records iterations 11..50."""
    resume = _backup_of_an_unchecked_run(tmp_path, monkeypatch, _lines(
        'dream', 'max_iterations = 9', 'burn_in = 10', 'sample_every = 1', window=False))
    assert resume() == 1
    # The settings are the pickled run's, so the message points at -r N, not at the file.
    said = capsys.readouterr().out
    assert 'Resume with -r N to add N iterations' in said
    assert 'lower burn_in' not in said
    assert resume('41') == 0
    rows = [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]
    assert len(rows) == 4 * 40                                # iterations 11..50, four chains


# =============================================================================================
# Review round 3
# =============================================================================================

def test_a_run_stopped_before_its_first_draw_ends_with_an_error(tmp_path, monkeypatch):
    """The start check and the R-hat rule keep an accepted run from ending empty in the normal
    course, but the wall-time budget (wall_time_fit) can stop one before its first draw. That
    run wrote "Fitting complete" over an empty samples.txt; now it ends with an error, after the
    usual files (stop_reason.txt among them) are written."""
    from pybnf.budget import FitBudget
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    alg = _create_algorithm(_load(tmp_path, monkeypatch, _lines('dream')))
    alg.budget = FitBudget(10.0, elapsed=11.0)                    # spent before the run starts
    H.drive(alg)                                                  # pybnf.main raises it after
    error = alg.empty_result_error()                              # recording the fit phase
    assert error.log_message == 'the run ended with no recorded draw'
    assert 'after burn_in (20)' in error.message
    assert (tmp_path / 'out' / 'Results' / 'stop_reason.txt').exists()
    rows = [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]
    assert rows == []


def test_a_run_that_records_draws_ends_normally(tmp_path, monkeypatch):
    """The end-of-run check is silent when samples.txt has a draw: iterations 21..40 of the
    standard window, four chains."""
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    alg = _create_algorithm(_load(tmp_path, monkeypatch, _lines('mh')))
    H.drive(alg)
    rows = [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]
    assert len(rows) == 4 * 20
    assert alg.empty_result_error() is None


# =============================================================================================
# Review round 4
# =============================================================================================

def test_a_resumed_run_with_a_list_of_ones_is_not_refused(tmp_path, monkeypatch):
    """beta = 1 1 1 set population_size when the run started, which a fresh run refuses; the
    rest of the run samples the beta = 1 posterior, so a resume of it is not refused."""
    lines = _lines('dream', 'beta = 1 1 1')
    _refusal(tmp_path, monkeypatch, lines)
    conf = _configuration(tmp_path, monkeypatch, lines)
    conf.check_sampler_run_settings(resumed=True, max_iterations=40)


def test_a_resume_that_more_iterations_cannot_cure_does_not_suggest_them(tmp_path, monkeypatch):
    """burn_in = -5 is not fixed by -r N, so the refusal of a resumed run says to start afresh."""
    conf = _configuration(tmp_path, monkeypatch, _lines('dream', 'max_iterations = 40',
                                                        'burn_in = -5', 'sample_every = 1',
                                                        window=False))
    with pytest.raises(printing.PybnfError) as info:
        conf.check_sampler_run_settings(resumed=True, max_iterations=40)
    assert info.value.log_message == 'cannot resume: burn_in must be 0 or more, got -5'
    assert '-r N' not in info.value.message
    assert 'Start a fresh run with a corrected config file.' in info.value.message


@pytest.mark.parametrize('beta, hint', [('0.25', 'use job_type = pt, which tempers by beta'),
                                        ('0.5 1', 'use job_type = pt for a ladder of betas')])
def test_the_beta_hint_does_not_send_a_ladder_to_mh(tmp_path, monkeypatch, beta, hint):
    """mh pools the draws of several betas, and is deprecated, so both point at pt (review 6)."""
    error = _refusal(tmp_path, monkeypatch, _lines('dream', 'beta = %s' % beta))
    assert hint in error.message


# =============================================================================================
# Review round 6
# =============================================================================================

def test_a_resumed_run_refused_at_its_bootstrap_keeps_its_finished_files(tmp_path, monkeypatch,
                                                                         capsys):
    """A run started with bootstrap before #935 and resumed with -r finishes its fit, then is
    refused before the first replicate. The fit is complete and written, so the error exit
    must not run cleanup(), which would add _end copies of it (review 6)."""
    resume = _backup_of_an_unchecked_run(tmp_path, monkeypatch, _lines('dream', 'bootstrap = 1'))
    assert resume() == 1
    said = capsys.readouterr().out
    assert 'The run being resumed was started with' in said
    results = tmp_path / 'out' / 'Results'
    rows = [line for line in open(results / 'samples.txt') if not line.startswith('#')]
    assert len(rows) == 4 * 20                                    # iterations 21..40, 4 chains
    assert (results / 'credible95.0_final.txt').exists()
    assert not [p.name for p in results.rglob('*_end*')]
    assert not (tmp_path / 'out' / 'Results-boot0').exists()
    # The refused phase is recorded, as a skipped refine is (review 7).
    import json
    phases = json.loads((results / 'method_chain.json').read_text())['phases']
    assert [(p['phase'], p['status']) for p in phases] == [('fit', 'completed'),
                                                          ('bootstrap', 'skipped')]
    assert phases[1]['reason'] == 'bootstrap is not supported for a sampler'


# =============================================================================================
# Review round 8
# =============================================================================================

def test_a_resumed_run_with_beta_range_of_ones_is_not_refused(tmp_path, monkeypatch):
    """beta_range = 1 1 gives every chain beta = 1, the posterior a non-tempering sampler
    samples, exactly as beta = 1 1 1 does; a fresh run still refuses the key."""
    lines = _lines('dream', 'beta_range = 1 1')
    error = _refusal(tmp_path, monkeypatch, lines)
    assert error.log_message == "'beta_range' is not read by job_type = dream"
    conf = _configuration(tmp_path, monkeypatch, lines)
    conf.check_sampler_run_settings(resumed=True, max_iterations=40)
    with pytest.raises(printing.PybnfError, match="'beta_range' is not read"):
        _configuration(tmp_path, monkeypatch, _lines('dream', 'beta_range = 0.5 1')
                       ).check_sampler_run_settings(resumed=True, max_iterations=40)


def test_check_fresh_run_makes_every_start_check(tmp_path, monkeypatch):
    """The one method both pybnf.main and the notebook helper call: it refuses the sampler
    settings and the trajectory outputs alike."""
    with pytest.raises(printing.PybnfError, match="'beta' is not read"):
        _configuration(tmp_path, monkeypatch, _lines('dream', 'beta = 0.25')).check_fresh_run()
    with pytest.raises(printing.PybnfError, match='output_trajectory'):
        _configuration(tmp_path, monkeypatch, _HEAD + [
            'job_type = de', 'max_iterations = 5', 'output_trajectory = g1']).check_fresh_run()
    _configuration(tmp_path, monkeypatch, _lines('dream')).check_fresh_run()
