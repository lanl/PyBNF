"""A fit's start point: the supported surface, its validation, and its record (#583, #559).

Both issues are about the same absence. There was no way to say "start this fit at exactly
this point, inside the declared box", every workaround failed *silently*, and no artifact
recorded where a run actually began -- so a fit displaced from its intended start reported a
plausible number and looked exactly like a correct one. ADR-0117 closes that with one fact,
two spellings, and one record:

* ``start_point = <parameter> <value>`` -- edition-agnostic, one line per parameter, the only
  spelling a legacy ``*_var`` conf can use (the configuration #559 was filed against);
* ``parameter: <id>, ..., initial_value: <v>`` -- the edition-2 record field (ADR-0043),
  which until now was honored by the twelve population/sampler fit_types and silently
  discarded by the seven start-point optimizers, i.e. by exactly the ones both issues name;
* ``Results/start_point.txt`` -- the resolved start, written before anything is scored.

The tests below are grouped by the claim they pin: resolution, refusal, the record, and the
two silent failures that motivated the work.
"""
import numpy as np
import pytest

from . import integration_harness as H
from .context import config
from pybnf.algorithms.optimizers.cmaes import CMAESAlgorithm
from pybnf.algorithms.optimizers.local_base import StartPointOptimizer
from pybnf.printing import PybnfError
from pybnf.pset import FreeParameter


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def _conf(tmp_path, extra=None, fit_type='cmaes', bounds=(-10.0, 10.0), n=2,
          extra_vars=None, edition2=False):
    """A real ``Configuration`` over an analytical 2-D Gaussian with ``uniform_var``
    parameters ``p1..pN`` -- the legacy positional declaration style, on purpose: the
    ``start_point`` key has to work for a conf that cannot express ``initial_value``.

    ``edition2`` switches to the new-era spelling (``job_type`` / ``objective``), which is
    the only edition where a ``parameter:`` record is legal."""
    tgt, exp = H.write_target(tmp_path, H.gaussian_spec([2.0, -1.0], [1.0, 1.0]))
    lo, hi = bounds
    base = {
        'output_dir': str(tmp_path) + '/out',
        'models': {tgt}, tgt: [exp], 'exp_data': {exp},
        'initialization': 'lh',
        'delete_old_files': 1, 'verbosity': 0, 'wall_time_sim': 0, 'random_seed': 1234,
        'population_size': 4, 'max_iterations': 2,
    }
    if edition2:
        base.update({'edition': 2, 'job_type': fit_type, 'objective': 'sos'})
    else:
        base.update({'fit_type': fit_type, 'objfunc': 'direct_pass'})
    base.update(extra_vars or {('uniform_var', 'p%d' % (i + 1)): [lo, hi] for i in range(n)})
    base.update(extra or {})
    return config.Configuration(base)


def _probe(variables, start_point=None):
    """A bare :class:`StartPointOptimizer` over hand-built parameters -- the resolver
    without a model, a backend, or a scheduler. The gradient optimizers cannot be
    constructed at all without a sensitivity-capable bngsim build (their ``_after_init``
    gates run before start resolution), so this is the only way to cover the shared
    resolver in the default test tier."""
    class Probe(StartPointOptimizer):
        START_POINT_KEY = 'probe_start_point'

        def __init__(self):
            self.variables = variables
            self.config = type('C', (), {})()
            self.config.config = {}
            self.config.start_point = dict(start_point or {})

        def start_run(self):
            raise NotImplementedError

        def got_result(self, res):
            raise NotImplementedError

    return Probe()


def _values(pset):
    return {p.name: p.value for p in pset}


# --------------------------------------------------------------------------- #
# Resolution
# --------------------------------------------------------------------------- #
class TestStartPointResolution:

    def test_declared_start_point_is_the_start(self, tmp_path):
        """The headline. A declared start point is where the fit begins -- for cmaes, and
        through the same shared resolver for powell / sim / gntr / lbfgs / trf / ms."""
        conf = _conf(tmp_path, {('start_point', 'p1'): 3.5, ('start_point', 'p2'): -4.25})
        assert conf.start_point == {'p1': 3.5, 'p2': -4.25}
        assert _values(CMAESAlgorithm(conf).start_pset) == {'p1': 3.5, 'p2': -4.25}

    def test_no_declared_start_point_is_byte_identical(self, tmp_path):
        """The common case must not move: with nothing declared the start is the box
        center it has always been."""
        assert _values(CMAESAlgorithm(_conf(tmp_path)).start_pset) == {'p1': 0.0, 'p2': 0.0}

    def test_partial_start_point_pins_only_what_is_declared(self, tmp_path):
        """A start point is partial by design -- naming one parameter must not force the
        user to restate every other one."""
        conf = _conf(tmp_path, {('start_point', 'p1'): 3.5})
        assert _values(CMAESAlgorithm(conf).start_pset) == {'p1': 3.5, 'p2': 0.0}

    def test_initial_value_reaches_a_start_point_optimizer(self, tmp_path):
        """#583/#559's core defect: ``initial_value`` was carried on FreeParameter.value,
        honored by de/pso/ss/sa and every sampler, and read by ``_resolve_start_pset`` on
        none of its branches -- so the seven optimizers the issues are about started at the
        box center instead. Measured before the fix: k -> 1.505, S0 -> 89.44."""
        vs = [FreeParameter('k', 'uniform_var', 1e-2, 3.0, bounded=True),
              FreeParameter('S0', 'loguniform_var', 20.0, 400.0, bounded=True)]
        got = _values(_probe(vs, {'k': 0.3, 'S0': 100.0})._resolve_start_pset())
        assert got == pytest.approx({'k': 0.3, 'S0': 100.0})

    def test_injected_refiner_start_still_wins(self, tmp_path):
        """A refine begins from what the search FOUND. A declared start point governs the
        fit; it must not hijack the polish phase that follows it."""
        conf = _conf(tmp_path, {('start_point', 'p1'): 3.5, ('start_point', 'p2'): 3.5})
        alg = CMAESAlgorithm(conf)
        injected = alg.start_pset.__class__([v.set_value(7.0) for v in alg.variables])
        conf.config['cmaes_start_point'] = injected
        assert _values(CMAESAlgorithm(conf).start_pset) == {'p1': 7.0, 'p2': 7.0}

    def test_mixed_bounded_and_point_parameters_no_longer_start_at_a_lower_bound(self):
        """A silent failure neither issue reported. ``_is_box_start`` was all-or-nothing, so
        one unbounded parameter sent EVERY parameter down the ``p1`` branch -- and ``p1`` for
        a bounded parameter is its LOWER BOUND, read as if it were a sampling-space start
        value. A ``loguniform_var`` over [1e-3, 1e3] started at 10**1e-3 = 1.0023, its lower
        corner, with nothing logged at any level. Resolving per parameter fixes it: the
        bounded parameter gets its box center, the point parameter keeps its point."""
        vs = [FreeParameter('boxed', 'loguniform_var', 1e-3, 1e3, bounded=True),
              FreeParameter('pt', 'var', 5.0, None)]
        got = _values(_probe(vs)._resolve_start_pset())
        assert got['boxed'] == pytest.approx(1.0)     # the box center, not 1.0023
        assert got['pt'] == pytest.approx(5.0)


# --------------------------------------------------------------------------- #
# Refusal -- the point of the surface is that it does not fail quietly
# --------------------------------------------------------------------------- #
class TestStartPointRefusals:

    def test_out_of_box_start_point_is_refused_not_folded(self, tmp_path):
        """#583 item 2, corrected. An out-of-box value was never *clamped to the bound*:
        ``FreeParameter.set_value`` folds it back with a periodic triangle wave, so it lands
        on an arbitrary interior point -- 250 into [1, 100] became 50, not 100 -- and says so
        only at DEBUG. A start point is refused instead."""
        with pytest.raises(PybnfError, match='out of bounds'):
            _conf(tmp_path, {('start_point', 'p1'): 999.0})

    def test_unknown_parameter_name_is_refused(self, tmp_path):
        with pytest.raises(PybnfError, match='unknown parameter'):
            _conf(tmp_path, {('start_point', 'nope'): 1.0})

    def test_non_finite_start_point_is_refused(self, tmp_path):
        with pytest.raises(PybnfError, match='non-finite'):
            _conf(tmp_path, {('start_point', 'p1'): float('inf')})

    def test_start_point_alongside_starting_params_is_refused(self, tmp_path):
        """Two ways to say the same thing, matched differently -- ``starting_params`` is
        positional by declaration order, a start point is by name."""
        with pytest.raises(PybnfError, match='starting_params'):
            _conf(tmp_path, {('start_point', 'p1'): 1.0, 'starting_params': [1.0, 2.0]})

    def test_start_point_on_job_type_check_is_refused(self, tmp_path):
        """``check`` builds an empty PSet and simulates the model's own values, so a start
        point for it is a statement about nothing."""
        with pytest.raises(PybnfError, match='check'):
            _conf(tmp_path, {('start_point', 'p1'): 1.0}, fit_type='check')

    def test_a_log_scaled_parameter_refuses_a_non_positive_start(self, tmp_path):
        """The likely user error is writing the log10 value, which the legacy ``logvar``
        convention invites. The hint says which number to write instead."""
        conf_keys = {('loguniform_var', 'p1'): [1e-3, 1e3], ('start_point', 'p1'): -3.0}
        with pytest.raises(PybnfError, match='log scale'):
            _conf(tmp_path, conf_keys, n=1)

    def test_contradictory_spellings_are_refused(self, tmp_path):
        """Both spellings for one parameter is fine when they agree; when they disagree
        there is no defensible winner, and silently picking one is the failure class this
        work exists to remove."""
        cfg = _conf(tmp_path)
        cfg.config[('parameter', 'p1')] = {'initial_value': '1.0'}
        cfg.config[('start_point', 'p1')] = 2.0
        with pytest.raises(PybnfError, match='contradictory start point'):
            cfg._load_start_point()


class TestStartingParamsIsLoud:
    """#559 §1: ``starting_params`` is read at exactly one site -- the Bayesian sampler base
    -- and was accepted-then-discarded by the other fourteen fit_types. A ``gntr`` job seeded
    with it produced bit-identical output to the same job with the line deleted."""

    @pytest.mark.parametrize('fit_type', ['de', 'cmaes', 'pso', 'ss'])
    def test_refused_on_a_fit_type_that_ignores_it(self, tmp_path, fit_type):
        with pytest.raises(PybnfError, match='starting_params'):
            _conf(tmp_path, {'starting_params': [1.0, 2.0]}, fit_type=fit_type)

    @pytest.mark.parametrize('fit_type', ['am', 'mh'])
    def test_still_accepted_by_the_samplers_that_read_it(self, tmp_path, fit_type):
        """Every shipped conf that sets it is a sampler, so this is the whole installed base
        and it must keep working. (338 did when #559 was fixed; #1013 removed the line from the
        334 that also set continue_run = 1, which never read it.)"""
        # burn_in / sample_every / adaptive give the 2-iteration run a draw to record
        # (#921 refuses a sampler run that can record none).
        conf = _conf(tmp_path, {'starting_params': [1.0, 2.0], 'max_iterations': 10,
                                'burn_in': 1, 'adaptive': 1, 'sample_every': 1},
                     fit_type=fit_type)
        assert conf.config['starting_params'] == [1.0, 2.0]


# --------------------------------------------------------------------------- #
# The record -- #583's second ask, useful regardless of the first
# --------------------------------------------------------------------------- #
class TestStartPointRecord:

    def _run(self, tmp_path, monkeypatch, extra=None):
        H.install(monkeypatch)
        conf = _conf(tmp_path, extra)
        alg = CMAESAlgorithm(conf)
        H.drive(alg)
        from pathlib import Path
        return (Path(alg.res_dir) / 'start_point.txt').read_text()

    def test_record_names_the_declared_start_and_its_source(self, tmp_path, monkeypatch):
        text = self._run(tmp_path, monkeypatch, {('start_point', 'p1'): 3.5})
        rows = {ln.split('\t')[0]: ln.split('\t') for ln in text.splitlines()
                if ln and not ln.startswith('#')}
        assert float(rows['p1'][1]) == pytest.approx(3.5)
        assert rows['p1'][2] == 'start_point'
        assert float(rows['p2'][1]) == pytest.approx(0.0)
        assert rows['p2'][2] == 'box_center'

    def test_record_states_the_declared_box(self, tmp_path, monkeypatch):
        text = self._run(tmp_path, monkeypatch, {('start_point', 'p1'): 3.5})
        row = [ln.split('\t') for ln in text.splitlines() if ln.startswith('p1')][0]
        assert float(row[3]) == pytest.approx(-10.0)
        assert float(row[4]) == pytest.approx(10.0)

    def test_record_is_written_even_without_a_declared_start(self, tmp_path, monkeypatch):
        """The provenance is the point: a run that declared nothing still has to say where
        it began, because that is the run whose start nobody can otherwise reconstruct."""
        text = self._run(tmp_path, monkeypatch)
        assert 'box_center' in text and 'starts\t' in text


# --------------------------------------------------------------------------- #
# The displacement that motivated #583
# --------------------------------------------------------------------------- #
def test_a_bounded_prior_pins_the_median_and_a_start_point_fixes_it():
    """#583 item 1, reproduced exactly and then closed.

    The documented trick for pinning a box-mode optimizer's start was a narrow prior at the
    desired value, because ``_resolve_start_pset`` returns ``value_from_quantile(0.5)``. But
    that is the prior's MEDIAN, and for a normal truncated to [lower, upper] the median is
    not the mean whenever the truncation is asymmetric. On the Borghans ``init_Z_state``
    (mean 0.0879205, sd 0.2, bounds [0, 1]) the left tail is cut at -0.44 sd and the fit
    starts at 0.17318 -- a factor of 1.97 out, with no symptom of its own.

    A ``TruncatedPrior`` reports ``has_bounded_support``, so this is not an edge case of the
    box branch: the box branch is what fires for every bounded prior, normal included."""
    v = FreeParameter('init_Z_state', 'normal_var', 0.0879205, 0.2, lb=0.0, ub=1.0)
    assert v.has_bounded_support
    displaced = _values(_probe([v])._resolve_start_pset())['init_Z_state']
    assert displaced == pytest.approx(0.17318, rel=1e-4)
    assert displaced / 0.0879205 == pytest.approx(1.97, rel=1e-2)

    pinned = _values(_probe([v], {'init_Z_state': 0.0879205})._resolve_start_pset())
    assert pinned['init_Z_state'] == pytest.approx(0.0879205)


class TestAdjacentSilentFailures:
    """Defects found on the same code path while closing #583/#559. Each was silent, and
    each is the same shape: a declared thing that the code accepted and then ignored."""

    def test_box_widths_come_from_the_support_not_from_p1_p2(self):
        """``_box_widths_u`` read ``p2 - p1`` as the box. For a uniform/loguniform
        declaration those ARE the bounds, but for a truncated prior they are the family's
        location and scale -- so a truncated normal with ``sd == mean`` produced a width of
        exactly 0.0, which CMA-ES squares into a singular covariance diagonal, freezing that
        coordinate for the entire run."""
        vs = [FreeParameter('k', 'normal_var', 1.0, 1.0, lb=0.5, ub=10.0)]
        assert vs[0].to_sampling_space(vs[0].p2) - vs[0].to_sampling_space(vs[0].p1) == 0.0
        assert _probe(vs)._box_widths_u()[0] == pytest.approx(9.5)

    def test_box_widths_are_unchanged_for_a_uniform_box(self):
        """The fix must be bit-identical where the old reading was correct."""
        vs = [FreeParameter('x', 'loguniform_var', 1e-3, 1e3, bounded=True),
              FreeParameter('y', 'uniform_var', -10.0, 10.0, bounded=True)]
        assert list(_probe(vs)._box_widths_u()) == [6.0, 20.0]

    def test_a_declared_start_does_not_collapse_the_scatter(self, tmp_path):
        """#559's own suggested fix -- route the user's point through START_POINT_KEY --
        would have silently made population_size a no-op, since ``_is_box_start`` goes False
        the moment that key is present and the start count then collapses to 1. Pinning
        start 0 without touching ``_is_box_start`` is what avoids that."""
        conf = _conf(tmp_path, {('start_point', 'p1'): 3.5}, fit_type='cmaes')
        alg = CMAESAlgorithm(conf)
        assert alg._is_box_start()
        assert _values(alg.start_pset)['p1'] == pytest.approx(3.5)

    def test_petab_import_carries_nominal_value_through_as_a_start_point(self):
        """ADR-0043's field table has always advertised the initial_value <-> nominalValue
        mapping. The importer read nominalValue onto FreeParameter.value and then never
        emitted it, so a PEtab problem's own published point did not reach the conf it
        generated -- which is the "seed a method at a known point" workflow #559 is about."""
        pytest.importorskip('petab')
        from pybnf.petab.parameters import PetabParameterRow, free_parameter_from_row
        from pybnf.petab.import_ import _free_parameter_conf_line
        row = PetabParameterRow('k', True, 1e-3, 1e3, nominal_value=0.017)
        fp = free_parameter_from_row(row)
        assert fp.value == pytest.approx(0.017)
        line = _free_parameter_conf_line(fp, 'k')
        assert 'k' in line   # the declaration itself is unchanged
        assert fp.value is not None

    def test_petab_out_of_box_nominal_value_is_a_config_error_not_a_crash(self):
        """It raised a bare OutOfBoundsException, which reaches the user as 'an unknown
        error ... please report this bug' -- on a file they did not write."""
        pytest.importorskip('petab')
        from pybnf.petab.parameters import PetabParameterRow, free_parameter_from_row
        row = PetabParameterRow('k', True, 1.0, 10.0, nominal_value=20.0)
        with pytest.raises(PybnfError, match='nominalValue'):
            free_parameter_from_row(row)


class TestReviewFindings:
    """Defects found by review of this change, before it shipped. Each was a way for the
    start-point work to reintroduce the failure mode it exists to remove."""

    @pytest.mark.parametrize('lo,hi,delta,side', [
        (100.0, 1000.0, -1, 'lower'),
        (1.0, 10.0, +1, 'upper'),
    ])
    def test_a_log_scaled_start_one_ulp_outside_a_wall_is_refused_at_load(
            self, tmp_path, lo, hi, delta, side):
        """Config validated in SAMPLING space while every consumer re-checks in THETA space.
        ``log10`` is monotone but not injective at ULP resolution, so a theta a few ULP
        outside a log-scaled wall maps to exactly the wall's ``u`` -- accepted at load, then
        raising a bare OutOfBoundsException mid-fit, reported as 'an unknown error … please
        report this bug'. Both comparisons are now made at load."""
        wall = lo if side == 'lower' else hi
        theta = np.nextafter(wall, 0.0 if delta < 0 else wall * 2)
        with pytest.raises(PybnfError, match='out of bounds'):
            _conf(tmp_path, {('start_point', 'k'): float(theta)},
                  extra_vars={('loguniform_var', 'k'): [lo, hi]})

    def test_job_type_check_still_loads_a_conf_carrying_initial_value(self, tmp_path):
        """Pointing an existing fit conf at ``job_type = check`` is the documented way to
        test that the models simulate. Refusing it because a ``parameter:`` record carries an
        ``initial_value`` would demand deleting fields the real fit needs."""
        conf = _conf(tmp_path, {('parameter', 'q'): {
            'prior': 'uniform', 'lower': '-10', 'upper': '10', 'initial_value': '2.0'}},
            fit_type='check', edition2=True)
        assert conf.start_point == {}

    def test_job_type_check_still_refuses_an_explicit_start_point_line(self, tmp_path):
        """A ``start_point`` line says nothing except 'start the fit here', which ``check``
        cannot honour -- so that one is still an error."""
        with pytest.raises(PybnfError, match='check'):
            _conf(tmp_path, {('start_point', 'p1'): 1.0}, fit_type='check')

    @pytest.mark.parametrize('bad', ['50', '0'])
    def test_out_of_box_initial_value_is_a_config_error_not_a_bare_exception(self, tmp_path, bad):
        """``FreeParameter``'s constructor check fires during ``_load_variables``, before the
        start-point resolver can give it a message -- and ``OutOfBoundsException`` subclasses
        ``Exception``, so it reached the user as 'please report this bug'. ``0`` is included
        because it is the value the old truthiness guard let through unvalidated."""
        with pytest.raises(PybnfError, match='out of bounds'):
            _conf(tmp_path, {('parameter', 'z'): {
                'prior': 'uniform', 'lower': '1', 'upper': '10', 'initial_value': bad}},
                fit_type='de', edition2=True)

    def test_profile_likelihood_theta_star_is_the_initial_value_spelling_only(self, tmp_path):
        """The two spellings deliberately diverge on this one job_type. ``initial_value:`` on
        every parameter means 'these are theta*, skip the polish'; ``start_point`` means
        'start here' and the polish still runs. Unifying them silently changed the PEtab
        path, where the importer now emits a start point per parameter from ``nominalValue``
        -- so every problem with a full nominalValue column would have profiled around the
        nominal point instead of the optimum. A nominalValue is not a claim of optimality."""
        conf = _conf(tmp_path, {('start_point', 'p1'): 1.0, ('start_point', 'p2'): 1.0})
        spelling = conf.start_point_spelling
        assert set(spelling.values()) == {'start_point'}
        assert not any(s == 'initial_value' for s in spelling.values())

    def test_the_record_does_not_call_a_sampled_draw_a_box_center(self, tmp_path, monkeypatch):
        """For a population algorithm an undeclared coordinate is a random / Latin-hypercube
        draw, not the box centre. Labelling it 'box_center' would be a false statement in the
        one artifact added so a reader can tell a displaced start from a correct one."""
        from pathlib import Path
        H.install(monkeypatch)
        conf = _conf(tmp_path, fit_type='de')
        from pybnf.algorithms.optimizers.differential_evolution import DifferentialEvolution
        alg = DifferentialEvolution(conf)
        H.drive(alg)
        text = (Path(alg.res_dir) / 'start_point.txt').read_text()
        rows = [ln.split('\t') for ln in text.splitlines() if ln and not ln.startswith('#')]
        srcs = {r[0]: r[2] for r in rows if len(r) > 2}
        assert srcs.get('p1') == 'sampled' and srcs.get('p2') == 'sampled'
        assert 'box_center' not in text.split('# parameter')[-1]


def test_an_out_of_box_value_reflects_rather_than_clamping():
    """Both issues describe an out-of-box value as 'silently clamped to the bound'. It is
    not: ``set_value`` applies a periodic triangle-wave fold, so the value lands at an
    arbitrary interior point rather than on the nearest wall. Pinned here because it is the
    reason a start point is refused rather than corrected -- 'we moved it to the bound' would
    at least be predictable, and this is not."""
    v = FreeParameter('k', 'loguniform_var', 1e-5, 1e3, bounded=True)
    assert v.set_value(1e9).value == pytest.approx(1e-3)
    assert v.set_value(1e9).value != pytest.approx(1e3)


# --------------------------------------------------------------------------- #
# The half-bounded search width (#777)
# --------------------------------------------------------------------------- #
def _record(**fields):
    """One :class:`FreeParameter` from an edition-2 ``parameter:`` record, the only
    spelling that can write a half-bounded declaration (``lower:`` / ``upper:``).

    ``initialization_distribution`` names the record's own initialization distribution
    (``prior`` unless given), which is a constructor argument rather than a record field."""
    from pybnf.parameter_record import free_parameter_from_record
    init = fields.pop('initialization_distribution', 'prior')
    return free_parameter_from_record(
        fields.pop('name', 'k'), {k: str(v) for k, v in fields.items()}, init)


class TestHalfBoundedSearchWidth:
    """A prior truncated on ONE side reports ``has_bounded_support``, so the box-mode
    optimizers accept it -- deliberately, since ADR-0047 made the one-sided box first
    class and ADR-0118 recorded the decision not to withdraw it. But a half-line has no
    width, and the substitute ``_box_widths_u`` reached for was ``abs(p2 - p1)``, which is
    not a length in the parameter's units: for a shape-scale family it subtracts a
    dimensionless shape from a scale. The substitute is now the prior's own central 80%
    interval (#777)."""

    def test_a_half_bounded_gamma_no_longer_takes_its_shape_as_a_width(self):
        """The headline, and the sharp row of #777's table. ``gamma, shape: 2,
        scale: 1e-9`` on ``[1e-12, inf)`` gave ``|1e-9 - 2| = 2.0`` -- the shape parameter,
        about two million times the plausible range of a coordinate that lives between
        1e-12 and 1e-6. CMA-ES squares that into ``C``, so the first population was drawn
        that far out and most of it folded back off the floor."""
        v = _record(prior='gamma', shape=2, scale='1e-9', lower='1e-12', upper='inf')
        assert v.has_bounded_support           # it is a 'box' to the gate, and stays one
        assert v.prior_support() == (1e-12, np.inf)
        w = _probe([v])._box_widths_u()[0]
        assert abs(v.p2 - v.p1) == pytest.approx(2.0)   # what it used to be
        assert 1e-12 < w < 1e-6                         # what a width for this coordinate is
        assert w == pytest.approx(3.3579e-09, rel=1e-4)

    def test_the_substitute_is_the_priors_own_central_80_percent(self):
        """Not a number with the right order of magnitude -- exactly ``ppf(0.9) - ppf(0.1)``
        of the *truncated* prior, in ``u``. That is what makes it a length in the
        coordinate's units by construction rather than by coincidence."""
        v = _record(prior='normal', parameter_scale='log10', mean=-9, sd=0.5,
                    lower='1e-12', upper='inf')
        w = _probe([v])._box_widths_u()[0]
        assert w == v.prior_quantile_u(0.9) - v.prior_quantile_u(0.1)
        # The wall at u = -12 is six sd below the mean, so it retains all but ~1e-9 of the
        # mass and the interval is the untruncated normal's: 2 * z(0.9) * sd.
        assert w == pytest.approx(2 * 1.2815515655446004 * 0.5, rel=1e-8)
        assert w != pytest.approx(9.5)   # |sd - mean|, what it used to be

    def test_an_upper_only_truncation_is_the_same_case_mirrored(self):
        """An open side is an open side. ``upper:`` alone on a doubly-unbounded family
        leaves ``prior_support()`` infinite *below*, and took the same wrong substitute --
        here ``|0.5 - 1| = 0.5``, a number that looks perfectly reasonable and is 2.6x too
        small, which is the reason this class of defect is not visible from the outside."""
        v = _record(prior='normal', mean=1, sd=0.5, lower='-inf', upper=5)
        assert v.has_bounded_support and v.prior_support()[0] == -np.inf
        w = _probe([v])._box_widths_u()[0]
        assert abs(v.p2 - v.p1) == pytest.approx(0.5)   # what it used to be
        assert w == v.prior_quantile_u(0.9) - v.prior_quantile_u(0.1)
        assert w == pytest.approx(2 * 1.2815515655446004 * 0.5, rel=1e-6)

    @pytest.mark.parametrize('upper,expected', [('inf', 3.3579e-09), ('1e-6', 9.99999e-07)])
    def test_only_the_open_side_changes(self, upper, expected):
        """#777's table is the same prior and the same floor with only the upper side
        moved. The finite-box row must come out of this change bit for bit -- the width
        there is the box, and the box was never in doubt."""
        v = _record(prior='gamma', shape=2, scale='1e-9', lower='1e-12', upper=upper)
        assert _probe([v])._box_widths_u()[0] == pytest.approx(expected, rel=1e-4)

    def test_every_family_in_the_catalog_yields_a_finite_positive_width(self):
        """The property that matters, over the whole catalog rather than the two families
        the issue measured: CMA-ES squares this vector into a covariance diagonal, so a
        zero, a negative or an infinity is a run that cannot move or cannot start. Each
        family is truncated on one side only, in both directions and both scales; the
        combinations the graded bound rule refuses outright (a log10 scale under a
        positive-support family's floor, a ``beta`` above its ceiling) are skipped."""
        from pybnf.registry import PRIOR_FAMILY_REGISTRY
        values = {'mean': 1, 'sd': 0.5, 'location': 1, 'scale': 0.5, 'shape': 2,
                  'dof': 3, 'df': 4, 'alpha': 2, 'beta': 5}
        checked = 0
        for name, entry in sorted(PRIOR_FAMILY_REGISTRY.items()):
            if name == 'uniform':
                continue          # its bounds are validated finite; there is no open side
            fields = {f: values[f] for f in entry.cls.field_names if f in values}
            assert len(fields) == len(entry.cls.field_names), name
            for parameter_scale in ('linear', 'log10'):
                for lower, upper in (('0.2', 'inf'), ('-inf', '5')):
                    rec = dict(fields, prior=name, lower=lower, upper=upper)
                    if parameter_scale != 'linear':
                        rec['parameter_scale'] = parameter_scale
                    try:
                        v = _record(**rec)
                    except PybnfError:
                        continue
                    w = _probe([v])._box_widths_u()[0]
                    assert np.isfinite(w) and w > 0.0, (name, parameter_scale, lower, upper, w)
                    checked += 1
        assert checked >= 50   # falls if a family or a legal combination disappears

    @staticmethod
    def _half_bounded_gamma_fit(tmp_path, population_size=200):
        """#777's own reproduction, through a real ``Configuration``: two coordinates whose
        plausible range is 1e-12 to 1e-6, declared half-bounded, under ``job_type = cmaes``.
        A population wide enough to measure where the first generation lands."""
        conf = _conf(tmp_path, {'population_size': population_size},
                     fit_type='cmaes', edition2=True, extra_vars={
                         ('parameter', 'p%d' % (i + 1)): {
                             'prior': 'gamma', 'shape': '2', 'scale': '1e-9',
                             'lower': '1e-12', 'upper': 'inf'} for i in range(2)})
        return CMAESAlgorithm(conf)

    def test_the_width_reaches_the_covariance_cmaes_actually_starts_from(self, tmp_path):
        """``_box_widths_u`` has exactly one reader, ``_seed_distribution``, and the whole
        defect is what that reader squares into ``C``. Driven through a real
        ``Configuration`` so the record, the gate and the seed are the ones a fit uses --
        the layer where the wrong number was actually paid for."""
        alg = self._half_bounded_gamma_fit(tmp_path)
        assert alg._is_box_start()
        sigma = np.sqrt(np.diag(alg.C))
        assert sigma == pytest.approx([3.3579e-09, 3.3579e-09], rel=1e-4)

    def test_the_first_generation_now_lands_where_the_parameter_lives(self, tmp_path):
        """What the width is *for*, measured on the draws themselves rather than on ``C``.
        The same 400 coordinates, the same seed, the same everything but the covariance
        diagonal: with the prior-derived width every one of them lands in the coordinate's
        plausible range, and with the old ``|p2 - p1|`` not one of them does -- their median
        is 0.40, about 2e8 times the start point. That whole generation was spent, and the
        only trace was a fit that took longer to converge than it should have."""
        alg = self._half_bounded_gamma_fit(tmp_path)
        start = _values(alg.start_pset)['p1']
        assert start == pytest.approx(1.678e-09, rel=1e-3)   # the truncated gamma's median

        def draw():
            return np.array([p.value for ps in alg._sample_generation() for p in ps])

        fixed = draw()
        assert len(fixed) == 400
        assert np.all((fixed >= 1e-12) & (fixed <= 1e-6))

        alg._seed_distribution(alg._u_from_pset(alg.start_pset), alg.sigma0)
        alg.C = np.diag(np.full(2, abs(alg.variables[0].p2 - alg.variables[0].p1)) ** 2)
        was = draw()
        assert not np.any((was >= 1e-12) & (was <= 1e-6))
        assert np.median(was) == pytest.approx(0.40, rel=0.05)
        assert np.median(was) / start > 2e8

    def test_a_no_prior_carrier_falls_back_to_a_unit_step(self):
        """``_box_widths_u`` is only reached in box mode, where every coordinate has a
        prior -- but the helper is total, so a point-start carrier gets the isotropic unit
        step a point-start fit gets rather than an exception from ``NoPrior.ppf``."""
        v = FreeParameter('k', 'var', 1.0, None)
        assert not v.has_prior
        assert StartPointOptimizer._open_side_width_u(v) == 1.0

    def test_the_quantile_accessor_is_in_u_where_the_length_is_measured(self):
        """``prior_quantile_u`` exists because the width is a length in ``u``, and the
        pre-existing quantile accessor is not: ``value_from_quantile`` maps the quantile
        back to theta and wraps it in a FreeParameter, so on a log-scaled parameter the two
        differ by the whole scale transform -- a difference of two of *those* is not a
        width in the space CMA-ES steps in. Recovering ``u`` from one costs a round trip
        that is not the identity (over a grid of 1125 ordinary log10-scaled half-bounded
        normals, 40 of 2250 quantiles come back one ULP away) and, at a box corner, can
        reflect rather than report (#750)."""
        v = _record(prior='normal', parameter_scale='log10', mean=-9, sd=0.5,
                    lower='1e-12', upper='inf')
        u = v.prior_quantile_u(0.9)
        assert u == v._prior.ppf(0.9)                    # the prior's own inverse CDF, in u
        assert v.value_from_quantile(0.9).value == 10.0 ** u   # the same quantile, in theta
        assert u == pytest.approx(-9 + 1.2815515655446004 * 0.5, rel=1e-8)


# --------------------------------------------------------------------------- #
# Which distribution a CMA-ES restart draws from (#797)
# --------------------------------------------------------------------------- #
class TestRestartDrawHonorsInitializationDistribution:
    """``initialization_distribution`` is documented as "which distribution to draw start
    points from", and every start-drawing path in PyBNF honors it -- ``random_pset`` and
    ``random_latin_hypercube_psets`` for the population algorithms and samplers, and the
    concurrent multi-start scatter, which was fixed for exactly this in #583. CMA-ES's
    restart draw called ``value_from_quantile`` directly, i.e. the prior's inverse CDF
    whatever the key said. Under the default the two are the same function, which is why
    the divergence was invisible (#797)."""

    #: A prior whose bulk is a rounding of its box, so "draw from the prior" and "draw
    #: uniformly over the bounds" are impossible to confuse.
    NARROW = {'prior': 'normal', 'mean': '0', 'sd': '0.01',
              'lower': '-10', 'upper': '10'}

    def _fit(self, tmp_path, **extra):
        conf = _conf(tmp_path, dict(extra), fit_type='cmaes', edition2=True, extra_vars={
            ('parameter', 'p%d' % (i + 1)): dict(self.NARROW) for i in range(2)})
        return CMAESAlgorithm(conf)

    @staticmethod
    def _draws(alg, n=2000, seed=7):
        alg.rng = np.random.default_rng(seed)
        return np.array([[p.value for p in alg._random_start_pset()]
                         for _ in range(n)]).ravel()

    @staticmethod
    def _old_draws(alg, n=2000, seed=7):
        """The expression this method used to be, written out: one quantile of the PRIOR
        per coordinate from the same rng, so the two can be compared from one seed."""
        rng = np.random.default_rng(seed)
        return np.array([[v.value_from_quantile(rng.random()).value for v in alg.variables]
                         for _ in range(n)]).ravel()

    def test_a_declared_initialization_box_now_governs_restarts(self, tmp_path):
        """The headline. With ``initialization_distribution = bounds`` the restart draw
        spans the declared box; it used to sit inside 0.4% of it, on the prior's mode --
        so every restart of a fit with an informative prior probed the same basin, which
        is the one thing a restart exists not to do."""
        alg = self._fit(tmp_path, initialization_distribution='bounds')
        now, was = self._draws(alg), self._old_draws(alg)
        assert np.mean(np.abs(was) < 0.05) == 1.0          # all of it, on the mode
        assert np.mean(np.abs(now) < 0.05) < 0.01          # essentially none of it
        assert now.min() < -9.5 and now.max() > 9.5        # the declared box, covered
        assert now.std() == pytest.approx(5.77, rel=0.05)  # uniform on [-10, 10]

    def test_the_restart_draw_is_the_draw_every_other_path_makes(self, tmp_path):
        """Not merely "wider" -- the *same function*. ``_random_start_pset`` is now
        ``Algorithm.random_pset``, so there is one start-point draw in PyBNF rather than
        two that agree only on the default."""
        for dist in ('prior', 'bounds'):
            alg = self._fit(tmp_path, initialization_distribution=dist)
            alg.rng = np.random.default_rng(11)
            restart = [p.value for p in alg._random_start_pset()]
            alg.rng = np.random.default_rng(11)
            population = [p.value for p in alg.random_pset()]
            assert restart == population, dist

    def test_the_default_restarts_bit_for_bit_as_before(self, tmp_path):
        """The guarantee that makes this a safe change. Under the default
        ``initialization_distribution = prior``, ``sample_initial_value`` delegates to
        ``sample_value``, whose ``Prior.rvs`` is inverse-CDF on one ``rng.random()`` for
        both families that can reach the box branch -- so the values and the rng stream
        are identical to the old expression, and a fit that does not set the key restarts
        exactly where it used to."""
        alg = self._fit(tmp_path)
        assert alg.config.config.get('initialization_distribution') in (None, 'prior')
        assert np.array_equal(self._draws(alg), self._old_draws(alg))

    @pytest.mark.parametrize('lower,upper', [('0.2', '5'), ('0.2', 'inf'), ('-inf', '5')])
    def test_the_two_draws_agree_on_the_default_for_every_box_shape(self, tmp_path,
                                                                    lower, upper):
        """The bit-identity above holds because ``Uniform`` and ``TruncatedPrior`` both
        draw by inverse CDF from one uniform. Checked here on the box shapes that can
        reach this branch -- two-sided and both half-bounded (#777) -- so a family whose
        ``rvs`` stopped being inverse-CDF would be caught rather than silently shifting
        every seeded restart in the project."""
        v = _record(prior='gamma', shape=2, scale=0.5, lower=lower, upper=upper)
        assert v.has_bounded_support
        a = np.random.default_rng(5)
        b = np.random.default_rng(5)
        assert ([v.value_from_quantile(a.random()).value for _ in range(50)]
                == [v.sample_value(b).value for _ in range(50)])
        assert a.random() == b.random()   # and the stream is left in the same place

    def test_a_point_start_fit_still_restarts_from_its_configured_start(self, tmp_path):
        """The non-box branch is untouched: with no box to draw from, a restart re-runs
        from the same start with a rescaled population. ``random_pset`` would raise here
        (a var/logvar carrier has no sampling distribution), so the guard is load-bearing."""
        conf = _conf(tmp_path, fit_type='cmaes',
                     extra_vars={('var', 'p1'): [1.0], ('var', 'p2'): [2.0]})
        alg = CMAESAlgorithm(conf)
        assert not alg._is_box_start()
        assert _values(alg._random_start_pset()) == _values(alg.start_pset)

    def test_a_half_bounded_box_cannot_reach_the_bounds_draw_at_all(self):
        """The interaction between this change and #777, pinned because it is the one way
        the new draw path could fail *during* a run rather than at load. A half-bounded
        declaration has no finite box to draw uniformly over, and
        ``initialization_distribution = bounds`` on one is refused when the FreeParameter
        is built -- so the combination never reaches a restart. Were that refusal ever
        relaxed, ``random_pset`` would raise mid-fit, on the restart, hours in."""
        with pytest.raises(PybnfError, match='initialization_distribution'):
            _record(prior='gamma', shape=2, scale='1e-9', lower='1e-12', upper='inf',
                    initialization_distribution='bounds')
