"""Review 9 of the sampler start checks (#921, #935, #862, #860, #1013): the shipped configs.

The likeliest way these refusals hurt a user is by refusing a config that ships with PyBNF. So
this reads every tracked sampler ``.conf`` in the repository and puts its sampler settings, its
parameter lines and its ``starting_params`` through the checks a fresh run makes
(``Configuration.check_fresh_run``).

The oracle does not go through PyBNF. Each file is read by the few lines of ``_read`` below, not
by ``pybnf.parse``, and whether a run records a draw is decided by listing its iterations one by
one (``_recorded``), not by the floor arithmetic ``check_run_budget`` uses. The defaults are
written out from docs/config_keys.rst (burn_in 10000, adaptive 10000, sample_every 100,
num_samples 1000).

A shipped config's model and data files are not loaded: they need BNG2.pl, and several of the
shipped confs name a BNG2.pl path on their author's machine. Its settings are grafted onto the
analytic gaussian target instead, with one coordinate per free parameter, declared in the file's
own order with the file's own priors and bounds, so ``starting_params`` lands on the boxes it
was written for.
"""

import functools
import shutil
import subprocess
from pathlib import Path

import pytest

from .context import config, parse, printing

REPO = Path(__file__).resolve().parents[1]

SAMPLERS = {'mh', 'pt', 'am', 'dream', 'p_dream', 'hmc'}
# docs/config_keys.rst, "For all Bayesian algorithms except sa" and "For Adaptive MCMC".
DEFAULTS = {'burn_in': 10000, 'adaptive': 10000, 'sample_every': 100}
# The settings carried over to the analytic target. Everything a start check reads is here.
CARRIED = ('population_size', 'max_iterations', 'burn_in', 'adaptive', 'sample_every',
           'bootstrap', 'beta', 'beta_range', 'reps_per_beta', 'exchange_every', 'continue_run',
           'starting_params', 'step_size', 'num_samples', 'num_warmup', 'rhat_threshold')


def _read(path):
    """``(settings, var_lines)`` of a conf file: the last value of each ``key = value`` line,
    and the ``*_var`` lines in the order they are declared."""
    settings, var_lines = {}, []
    for line in path.read_text(errors='replace').splitlines():
        line = line.split('#', 1)[0].strip()
        if '=' not in line:
            continue
        key, value = (part.strip() for part in line.split('=', 1))
        if key.endswith('_var'):
            var_lines.append((key, value.split()))
        else:
            settings[key] = value
    return settings, var_lines


def _shipped():
    """Every tracked sampler conf, as ``[(path, job_type, settings, var_lines)]``."""
    if shutil.which('git') is None or not (REPO / '.git').exists():
        pytest.skip('needs the git checkout, to list the tracked .conf files')
    listed = subprocess.run(['git', 'ls-files', '-z', '*.conf'], cwd=REPO, capture_output=True,
                            text=True, check=True).stdout.split('\0')
    found = []
    for name in filter(None, listed):
        settings, var_lines = _read(REPO / name)
        job_type = settings.get('job_type', settings.get('fit_type'))
        if job_type in SAMPLERS:
            found.append((name, job_type, settings, var_lines))
    return found


@functools.lru_cache(maxsize=None)
def _recorded(after, max_iterations, sample_every):
    """The iterations that record a draw, listed one by one."""
    return [i for i in range(1, max_iterations + 1) if i > after and i % sample_every == 0]


def _expected_refusals(job_type, settings, var_lines):
    """Why a fresh run of these settings must be refused, worked out by hand; [] if it runs."""
    def number(key):
        return int(float(settings.get(key, DEFAULTS.get(key, 0))))

    why = []
    if number('bootstrap') > 0:
        why.append('bootstrap')
    if job_type not in ('mh', 'pt'):
        if 'beta_range' in settings:
            why.append('beta_range')
        if [float(b) for b in settings.get('beta', '1').split()] != [1.0]:
            why.append('beta')
    if job_type == 'hmc':
        if 'max_iterations' in settings:
            why.append('max_iterations')
        if int(float(settings.get('num_samples', 1000))) < 1:
            why.append('num_samples')
    else:
        last, burn_in, every = number('max_iterations'), number('burn_in'), number('sample_every')
        if not _recorded(burn_in, last, every):
            why.append('no draw in samples.txt')
        if job_type == 'am':
            adaptive = number('adaptive')
            if not _recorded(burn_in + adaptive, last, every):
                why.append('no draw in combined_params.txt')
            if adaptive + burn_in >= last - 1:
                why.append('adaptive budget')
    continued = settings.get('continue_run', '0') == '1'
    if 'starting_params' in settings:
        values = [float(v) for v in settings['starting_params'].split()]
        if continued:
            why.append('starting_params beside continue_run')
        if len(values) != len(var_lines):
            why.append('starting_params count')
        else:
            for (key, fields), value in zip(var_lines, values):
                if key in ('uniform_var', 'loguniform_var') and not (
                        float(fields[1]) <= value <= float(fields[2])):
                    why.append('starting_params outside its box')
    if continued and 'start_point' in settings:
        why.append('start_point beside continue_run')
    return why


def _grafted(job_type, settings, var_lines):
    """The conf lines of these settings on the analytic gaussian target."""
    n = len(var_lines)
    lines = ['edition = 2',
             'objective = gaussian, mean = %s, variance = %s' % (' '.join(['0'] * n),
                                                               ' '.join(['1'] * n))]
    # A menu target binds a parameter to a coordinate by the index its name ends in. Zero
    # padded, so the names also sort in declaration order.
    for i, (key, fields) in enumerate(var_lines):
        lines.append('%s = q%03d %s' % (key, i + 1, ' '.join(fields[1:])))
    lines.append('job_type = %s' % job_type)
    lines += ['%s = %s' % (key, settings[key]) for key in CARRIED if key in settings]
    lines += ['verbosity = 0', 'output_dir = out']
    return lines


def _fresh_run_refusal(tmp_path, monkeypatch, lines):
    """The refusal ``pybnf -c`` gives these lines when a fresh run starts, or None."""
    monkeypatch.chdir(tmp_path)
    conf = config.Configuration(parse.ploop([line + '\n' for line in lines]))
    try:
        conf.check_fresh_run()
    except printing.PybnfError as error:
        return error
    return None


def test_the_shipped_sampler_confs_are_found():
    """Guards the tests below against passing on an empty list."""
    shipped = _shipped()
    assert len(shipped) >= 400
    assert {job_type for _, job_type, _, _ in shipped} == SAMPLERS
    # The confs whose unused starting_params line was deleted (#1013) keep continue_run = 1.
    continued = [s for _, _, s, _ in shipped if s.get('continue_run') == '1']
    assert len(continued) >= 300
    assert not any('starting_params' in s for s in continued)


def test_no_shipped_sampler_conf_is_refused_when_its_run_starts(tmp_path, monkeypatch):
    """Every shipped sampler conf records a draw and sets nothing its job_type ignores, by the
    hand count, so a fresh run of none of them may be refused."""
    shipped = _shipped()
    checked = {}
    for name, job_type, settings, var_lines in shipped:
        assert _expected_refusals(job_type, settings, var_lines) == [], name
        lines = _grafted(job_type, settings, var_lines)
        signature = '\n'.join(lines)
        if signature not in checked:
            # Hundreds of the shipped confs differ only in their model and data.
            checked[signature] = _fresh_run_refusal(tmp_path, monkeypatch, lines)
        refusal = checked[signature]
        assert refusal is None, '%s is refused: %s' % (name, refusal.message)
    # The grafted configuration really carries the file's free parameters.
    name, job_type, settings, var_lines = next(s for s in shipped if 'starting_params' in s[2])
    monkeypatch.chdir(tmp_path)
    conf = config.Configuration(parse.ploop(
        [line + '\n' for line in _grafted(job_type, settings, var_lines)]))
    assert len(conf.variables) == len(var_lines) == len(settings['starting_params'].split())


@pytest.mark.parametrize('change, cause', [
    # The run the 334 edited confs would be if their starting_params line came back.
    ({'starting_params': None}, 'starting_params beside continue_run'),
    # A user who shortens a shipped run for a first try, leaving burn_in as shipped.
    ({'max_iterations': 'burn_in'}, 'no draw in samples.txt'),
    ({'bootstrap': '5'}, 'bootstrap'),
    ({'beta': '0.5'}, 'beta'),
])
def test_a_shipped_am_conf_changed_into_a_bad_run_is_refused(tmp_path, monkeypatch, change,
                                                             cause):
    """The other direction, so the test above cannot pass by checking nothing: the hand count
    and the fresh-run check agree on four bad edits of a shipped Mallela conf."""
    name, job_type, settings, var_lines = next(
        s for s in _shipped() if s[1] == 'am' and s[2].get('continue_run') == '1')
    settings = dict(settings)
    for key, value in change.items():
        if key == 'starting_params':
            # In-box values, one per parameter: the midpoint of each uniform box.
            value = ' '.join(str((float(f[1]) + float(f[2])) / 2) for _, f in var_lines)
        settings[key] = settings[value] if value in settings else value
    assert cause in _expected_refusals(job_type, settings, var_lines)
    refusal = _fresh_run_refusal(tmp_path, monkeypatch, _grafted(job_type, settings, var_lines))
    assert refusal is not None, 'a %s edit of %s was not refused' % (cause, name)
    named = {'starting_params beside continue_run': "both 'starting_params' and 'continue_run'",
             'no draw in samples.txt': 'must be greater than burn_in',
             'bootstrap': 'bootstrap is not supported',
             'beta': "'beta' is not read"}[cause]
    assert named in refusal.log_message
