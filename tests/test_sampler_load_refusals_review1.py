"""Independent review of the sampler load refusals (#921, #935/#862, #860, #1013, #1014).

Written by a reviewer that did not write the change (AGENTS.md, "The author does not verify
their own work"). The oracles here do not go through the code under test:

* which iterations of a run record a draw is worked out by ENUMERATING the iterations
  ``1 .. max_iterations`` and keeping those with ``i > burn_in`` and ``i % sample_every == 0``;
  the load-time rule is compared with that count over a grid, and a driven run's samples.txt
  is compared with it at windows that are not aligned with ``sample_every``;
* start values and their order are the ones the test's own conf writes;
* the shipped example confs are scanned as text, not loaded.

The tests marked ``xfail(strict=True)`` each reproduce a finding of the review: a case the
branch gets wrong, or leaves open, at the time of writing. ``strict`` makes each one fail the
suite as soon as the behaviour changes, so the marker is removed with the fix (or the test is
dropped, if the maintainers decide the behaviour is intended).

Author edits after review round 1, each marked "Author edit" where it is made: the refusals
moved from configuration load to the start of a fresh run (finding F2), so ``_load`` now loads
and then runs that check; am's window opens after burn_in + adaptive (F4), so the enumeration
oracle uses that for am; and the xfail markers of F1-F6 are removed with their fixes.
"""

import os
import re
from pathlib import Path

import pytest

from . import integration_harness as H
from .context import config, parse, printing
from pybnf.registry import FIT_TYPE_REGISTRY

SAMPLERS = sorted(c for c, e in FIT_TYPE_REGISTRY.items() if e.family == 'sampler')
BURN_IN_SAMPLERS = ['am', 'dream', 'mh', 'p_dream', 'pt']
NON_TEMPERING = ['am', 'dream', 'hmc', 'p_dream']

_HEAD = ['edition = 2', 'objective = gaussian, mean = 0 0, variance = 1 1',
         'uniform_var = g1 -10 10', 'uniform_var = g2 -10 10',
         'population_size = 4', 'random_seed = 1', 'verbosity = 0', 'output_dir = out',
         'output_hist_every = 1000000']
_WINDOW = ['max_iterations = 40', 'burn_in = 20', 'adaptive = 5', 'sample_every = 1']


def _per_sampler(job_type):
    """The extra lines a job_type needs for a plain, loadable conf."""
    return ['beta_range = 0.5 1'] if job_type == 'pt' else []


def _load(tmp_path, monkeypatch, lines):
    # Author edit (review round 1, F2): the refusals are made when a fresh run starts, so a
    # conf a run accepts is one that loads AND passes check_sampler_run_settings.
    monkeypatch.chdir(tmp_path)
    conf = config.Configuration(parse.ploop(('\n'.join(lines) + '\n').splitlines(keepends=True)))
    conf.check_sampler_run_settings()
    return conf


def _loads(tmp_path, monkeypatch, lines):
    try:
        _load(tmp_path, monkeypatch, lines)
    except printing.PybnfError:
        return False
    return True


def _algorithm(tmp_path, monkeypatch, lines):
    from pybnf.pybnf import _create_algorithm
    H.install(monkeypatch)
    return _create_algorithm(_load(tmp_path, monkeypatch, lines))


def _recorded(max_iterations, burn_in, sample_every):
    """The iterations of a run that record a draw, by enumeration (the oracle)."""
    return [i for i in range(1, max_iterations + 1) if i > burn_in and i % sample_every == 0]


def _sample_rows(tmp_path):
    return [line for line in open(tmp_path / 'out' / 'Results' / 'samples.txt')
            if not line.startswith('#')]


# =============================================================================================
# #921: the load-time rule against an enumeration of the run's iterations
# =============================================================================================

@pytest.mark.parametrize('job_type', BURN_IN_SAMPLERS)
def test_the_window_rule_agrees_with_an_enumeration_of_the_iterations(tmp_path, monkeypatch,
                                                                      job_type):
    """Refused exactly when no iteration records a draw, over every window in a grid.

    The author's cases all have ``burn_in`` a multiple of ``sample_every``. There, a wrong rule
    such as ``max_iterations - burn_in < sample_every`` gives the same answers as the right
    one; it differs when the window is not aligned (burn_in = 25, max_iterations = 31,
    sample_every = 10 records iteration 30). The grid holds every alignment.
    """
    conf = _load(tmp_path, monkeypatch,
                 _HEAD + ['job_type = %s' % job_type] + _WINDOW + _per_sampler(job_type))
    wrong = []
    for max_iterations in range(1, 41):
        for burn_in in range(0, 26):
            for sample_every in range(1, 13):
                conf.config.update(max_iterations=max_iterations, burn_in=burn_in,
                                   sample_every=sample_every)
                try:
                    conf.check_sampler_run_settings()     # Author edit: now public (F2)
                    refused = False
                except printing.PybnfError:
                    refused = True
                # Author edit (review round 1, F4): am's window opens after burn_in + adaptive.
                opens = burn_in + conf.config['adaptive'] if job_type == 'am' else burn_in
                expected = not _recorded(max_iterations, opens, sample_every)
                # Author edit (review round 2): am also keeps its constructor's rule,
                # max_iterations >= burn_in + adaptive + 2, which is now checked before a run.
                if job_type == 'am':
                    expected = expected or opens >= max_iterations - 1
                if refused != expected:
                    wrong.append((max_iterations, burn_in, sample_every, refused))
    assert not wrong, wrong[:10]


# (max_iterations, burn_in, sample_every): windows that are not aligned with sample_every,
# through the whole load path. Each accepted one sits beside the refused one an iteration short.
@pytest.mark.parametrize('window', [(31, 25, 10), (30, 25, 10), (29, 25, 10),
                                    (40, 31, 10), (39, 31, 10), (14, 8, 7), (13, 8, 7)])
@pytest.mark.parametrize('job_type', BURN_IN_SAMPLERS)
def test_a_misaligned_window_loads_exactly_when_it_records_a_draw(tmp_path, monkeypatch,
                                                                  job_type, window):
    max_iterations, burn_in, sample_every = window
    lines = _HEAD + ['job_type = %s' % job_type, 'max_iterations = %d' % max_iterations,
                     'burn_in = %d' % burn_in, 'sample_every = %d' % sample_every,
                     'adaptive = 1'] + _per_sampler(job_type)
    assert _loads(tmp_path, monkeypatch, lines) == bool(
        _recorded(max_iterations, burn_in, sample_every))


# (job_type, extra lines, chains that write to samples.txt). pt records only its max-beta
# replicas: one per ladder, so reps_per_beta = 2 with population_size = 4 gives two.
_DRIVEN = [('mh', [], 4), ('am', ['adaptive = 2'], 4), ('dream', [], 4), ('p_dream', [], 4),
           ('dream', ['n_try = 3'], 4), ('dream', ['snooker_prob = 1'], 4),
           ('pt', ['beta_range = 0.5 1'], 1),
           ('pt', ['beta_range = 0.5 1', 'reps_per_beta = 2', 'exchange_every = 3'], 2)]


@pytest.mark.parametrize('window', [(31, 25, 10), (47, 13, 7)])
@pytest.mark.parametrize('job_type, extra, chains', _DRIVEN,
                         ids=['%s %s' % (j, ' '.join(e)) for j, e, _ in _DRIVEN])
def test_a_driven_run_records_the_enumerated_draws(tmp_path, monkeypatch, job_type, extra,
                                                   chains, window):
    """The rule is only right if each sampler really records at the iterations it assumes.

    (31, 25, 10) records iteration 30 alone; (47, 13, 7) records 14, 21, 28, 35 and 42. The
    author's driven cases leave out pt, a multi-try or snooker dream, and any misaligned
    window."""
    max_iterations, burn_in, sample_every = window
    alg = _algorithm(tmp_path, monkeypatch, _HEAD + [
        'job_type = %s' % job_type, 'max_iterations = %d' % max_iterations,
        'burn_in = %d' % burn_in, 'sample_every = %d' % sample_every] + extra)
    H.drive(alg)
    assert len(_sample_rows(tmp_path)) == chains * len(
        _recorded(max_iterations, burn_in, sample_every))


# Author edit (review round 1): xfail removed with the fix.
@pytest.mark.parametrize('job_type', BURN_IN_SAMPLERS)
def test_a_negative_burn_in_does_not_let_an_empty_run_through(tmp_path, monkeypatch, job_type):
    assert not _recorded(5, -1, 10)                 # iterations 1..5 hold no multiple of 10
    assert not _loads(tmp_path, monkeypatch, _HEAD + [
        'job_type = %s' % job_type, 'max_iterations = 5', 'burn_in = -1', 'sample_every = 10',
        'adaptive = 1'] + _per_sampler(job_type))


# Author edit (review round 1): xfail removed with the fix.
def test_an_accepted_am_run_has_a_draw_in_combined_params(tmp_path, monkeypatch):
    # samples.txt: iteration 30 (> burn_in = 20). combined_params.txt: needs a multiple of 10
    # in 36..38 (> burn_in + adaptive = 35), and there is none.
    # Author edit (review round 1, F4): that conf is now refused, so it is asserted refused and
    # the run is driven one window later (36..40 records 40 into both files).
    assert not _loads(tmp_path, monkeypatch, _HEAD + [
        'job_type = am', 'max_iterations = 38', 'burn_in = 20', 'adaptive = 15',
        'sample_every = 10'])
    alg = _algorithm(tmp_path, monkeypatch, _HEAD + [
        'job_type = am', 'max_iterations = 40', 'burn_in = 20', 'adaptive = 15',
        'sample_every = 10'])
    H.drive(alg)
    assert len(_sample_rows(tmp_path)) == 4 * len(_recorded(40, 20, 10))
    combined = tmp_path / 'out' / 'Results' / 'A_MCMC' / 'Runs' / 'combined_params.txt'
    assert len(combined.read_text().splitlines()) > 1          # more than its header


# Author edit (review round 1): xfail removed with the fix.
@pytest.mark.parametrize('job_type', ['am', 'dream', 'mh'])
def test_a_run_stopped_by_rhat_before_its_first_draw_is_not_silent(tmp_path, monkeypatch,
                                                                   job_type):
    # Loads: iterations 500, 1000, 1500 and 2000 record a draw. A threshold of 1000 is met at
    # the first diagnostics check after burn_in, iteration 30, long before iteration 500.
    assert _recorded(2000, 20, 500) == [500, 1000, 1500, 2000]
    alg = _algorithm(tmp_path, monkeypatch, _HEAD + [
        'job_type = %s' % job_type, 'max_iterations = 2000', 'burn_in = 20', 'adaptive = 20',
        'sample_every = 500', 'rhat_threshold = 1000', 'diagnostics_every = 10'])
    try:
        H.drive(alg)
    except printing.PybnfError:
        return                                      # saying so is the fix
    assert _sample_rows(tmp_path)


# =============================================================================================
# #935 / #862: the value in the issue's own reproduction
# =============================================================================================

def _window_for(job_type):
    return ['num_warmup = 10', 'num_samples = 10'] if job_type == 'hmc' else _WINDOW


@pytest.mark.parametrize('job_type', SAMPLERS)
def test_bootstrap_one_is_refused(tmp_path, monkeypatch, job_type):
    """#862 reproduces with ``bootstrap = 1``; the author's cases use 2 only."""
    lines = _HEAD + ['job_type = %s' % job_type] + _window_for(job_type) + _per_sampler(job_type)
    assert _loads(tmp_path, monkeypatch, lines)
    with pytest.raises(printing.PybnfError, match='bootstrap is not supported'):
        _load(tmp_path, monkeypatch, lines + ['bootstrap = 1'])


# =============================================================================================
# #860: every beta list that is not all ones
# =============================================================================================

@pytest.mark.parametrize('beta', ['2', '1.5 1.5', '1 0.5', '0.5 1', '1 1 1 0.999'])
@pytest.mark.parametrize('job_type', NON_TEMPERING)
def test_any_beta_that_is_not_one_is_refused(tmp_path, monkeypatch, job_type, beta):
    """A beta above 1, and a list with a single value off 1, are ignored just as 0.25 is."""
    with pytest.raises(printing.PybnfError, match="'beta' is not read by job_type"):
        _load(tmp_path, monkeypatch,
              _HEAD + ['job_type = %s' % job_type] + _window_for(job_type) + ['beta = %s' % beta])


# Author edit (review round 1): xfail removed with the fix.
@pytest.mark.parametrize('job_type', NON_TEMPERING)
def test_a_beta_list_does_not_set_the_chain_count_of_a_sampler_that_ignores_beta(
        tmp_path, monkeypatch, job_type):
    lines = [line for line in _HEAD if not line.startswith('population_size')]
    try:
        conf = _load(tmp_path, monkeypatch, lines + [
            'job_type = %s' % job_type, 'population_size = 8', 'beta = 1 1 1'] + _window_for(job_type))
    except printing.PybnfError:
        return                                      # refusing the line is also a fix
    assert conf.config['population_size'] == 8


# =============================================================================================
# #1013 / #1014: every sampler, not only am, dream and mh
# =============================================================================================

# Declared kcat, Km, alpha; the result files sort them Km, alpha, kcat.
# (objective = expression goes through the petab math grammar, hence the petab marks below.)
_SP_HEAD = ['edition = 2', 'objective = expression',
            'expression = 0.5*((kcat - 7)/2)^2 + 0.5*((Km - 70)/20)^2 + 0.5*((alpha - 3)/1)^2',
            'uniform_var = kcat 0.5 50', 'uniform_var = Km 1 500',
            'loguniform_var = alpha 0.1 20', 'population_size = 4', 'random_seed = 1',
            'verbosity = 0', 'output_dir = out']


def _start_point_rows(path):
    rows = []
    for line in open(path):
        if line.startswith('#') or line.startswith('starts'):
            continue
        name, value, source, lo, hi = line.rstrip('\n').split('\t')
        rows.append((name, float(value), source))
    return rows


@pytest.mark.petab
@pytest.mark.parametrize('job_type', SAMPLERS)
def test_every_sampler_starts_every_chain_at_starting_params(tmp_path, monkeypatch, job_type):
    alg = _algorithm(tmp_path, monkeypatch, _SP_HEAD + [
        'job_type = %s' % job_type, 'starting_params = 9 80 2'] + _window_for(job_type)
        + _per_sampler(job_type))
    os.makedirs(alg.res_dir, exist_ok=True)
    first = alg.start_run()
    assert len(first) == 4
    for pset in first:
        assert [(p.name, p.value) for p in pset] == [('kcat', 9.0), ('Km', 80.0), ('alpha', 2.0)]
    alg._emit_start_point(first)
    assert _start_point_rows(tmp_path / 'out' / 'Results' / 'start_point.txt') == [
        ('kcat', 9.0, 'starting_params'), ('Km', 80.0, 'starting_params'),
        ('alpha', 2.0, 'starting_params')]


@pytest.mark.petab
@pytest.mark.parametrize('job_type', SAMPLERS)
def test_a_value_that_fits_another_parameters_box_is_still_refused_by_position(
        tmp_path, monkeypatch, job_type):
    """The pasted-row mistake: the same three numbers in the files' sorted order (Km, alpha,
    kcat). 80 is inside Km's box but lands on kcat, whose box ends at 50."""
    with pytest.raises(printing.PybnfError, match="start point out of bounds for 'kcat'"):
        _load(tmp_path, monkeypatch, _SP_HEAD + [
            'job_type = %s' % job_type, 'starting_params = 80 2 9'] + _window_for(job_type)
            + _per_sampler(job_type))


# Author edit (review round 1): xfail removed with the fix.
@pytest.mark.parametrize('job_type', ['de', 'sim', 'pso'])
def test_a_stray_continue_run_does_not_cost_an_optimizer_its_start_point(tmp_path, monkeypatch,
                                                                        job_type):
    conf = _load(tmp_path, monkeypatch, _HEAD + [
        'job_type = %s' % job_type, 'max_iterations = 5', 'continue_run = 1',
        'start_point = g1 1.5'])
    assert conf.start_point == {'g1': 1.5}


# Author edit (review round 1): xfail removed with the fix.
@pytest.mark.petab
def test_the_archive_of_a_run_made_before_the_refusal_still_reads_back(tmp_path, monkeypatch):
    from pybnf.inference_data import _resolve_variables
    results = tmp_path / 'out' / 'Results'
    results.mkdir(parents=True)
    (results / 'old.conf').write_text('\n'.join(_SP_HEAD + [
        'job_type = am', 'starting_params = 9 80 2', 'continue_run = 1'] + _WINDOW) + '\n')
    monkeypatch.chdir(tmp_path)
    variables = _resolve_variables(str(results), None, None)
    assert {name: v.log_space for name, v in variables.items()} == {
        'kcat': False, 'Km': False, 'alpha': True}


# =============================================================================================
# The shipped confs, scanned as text
# =============================================================================================

_REPO = Path(__file__).resolve().parent.parent


def _conf_keys(path):
    """``{key: value text}`` for the simple ``key = value`` lines of a conf (last one wins)."""
    keys = {}
    for line in path.read_text(encoding='utf-8', errors='replace').splitlines():
        match = re.match(r'\s*([A-Za-z_]\w*)\s*=\s*(.*?)\s*(#.*)?$', line)
        if match:
            keys[match.group(1)] = match.group(2)
    return keys


def test_no_shipped_conf_is_one_these_refusals_reject():
    """Most shipped sampler confs cannot be loaded in a test (they name a BNG2.pl path, or
    model files a run directory away), so the load-time refusals never see them here. Read
    them as text instead and apply each rule from its statement in the docs."""
    confs = sorted(p for sub in ('examples', 'benchmarks')
                   for p in (_REPO / sub).rglob('*.conf'))
    assert len(confs) > 500                                    # the scan found the tree
    seen_samplers = 0
    bad = []
    for path in confs:
        keys = _conf_keys(path)
        job = keys.get('job_type', keys.get('fit_type', 'de'))
        job = {'bmc': 'mh'}.get(job, job)
        if job not in SAMPLERS:
            continue
        seen_samplers += 1
        where = str(path.relative_to(_REPO))
        if 'starting_params' in keys and keys.get('continue_run') == '1':
            bad.append((where, 'starting_params beside continue_run = 1'))
        if 'start_point' in keys and keys.get('continue_run') == '1':
            bad.append((where, 'start_point beside continue_run = 1'))
        if int(keys.get('bootstrap', '0')) != 0:
            bad.append((where, 'bootstrap on a sampler'))
        if job in NON_TEMPERING:
            if 'beta_range' in keys or any(float(b) != 1 for b in keys.get('beta', '1').split()):
                bad.append((where, 'beta on a sampler that does not temper'))
        if job in BURN_IN_SAMPLERS and 'max_iterations' in keys:
            max_iterations = int(float(keys['max_iterations']))
            burn_in = int(keys.get('burn_in', '10000'))
            sample_every = int(keys.get('sample_every', '100'))
            # Author edit (review round 2): am's window opens after burn_in + adaptive, and am
            # needs max_iterations >= burn_in + adaptive + 2.
            if job == 'am':
                burn_in += int(keys.get('adaptive', '10000'))
                if burn_in >= max_iterations - 1:
                    bad.append((where, "am's burn_in + adaptive leaves under 2 iterations"))
            # The first multiple of sample_every above burn_in must be an iteration of the run.
            if sample_every * (burn_in // sample_every + 1) > max_iterations:
                bad.append((where, 'no iteration records a draw'))
    assert seen_samplers > 300
    assert not bad, bad[:10]
