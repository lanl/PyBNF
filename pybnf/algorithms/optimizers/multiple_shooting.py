"""Multiple shooting (``job_type = ms``, #563/ADR-0110): the fit type over ADR-0109's layer.

What the method does is documented in :mod:`pybnf.shooting`; this module is the *fit type*
-- the gates, the configuration surface, the ladder's tunables, and the run.

Why this one overrides ``run()``
--------------------------------
Every other optimizer plugs into the shared propose/score loop: propose a
:class:`~pybnf.pset.PSet`, have the cluster simulate and score it, consume the result,
propose the next. Multiple shooting's unit of work is not a PSet evaluation. A segment is
one span of one experiment integrated **from a state that is not in any parameter set** --
the auxiliary variable ``z_j``, which ADR-0109 keeps structurally out of the reported fit
results -- and one augmented-model evaluation is ``m`` such spans whose forward
sensitivities have to be assembled together, on one machine, before a single step can be
taken. The layer's inner-solver contract is a blocking call for the same reason
(``solve(subproblem, u0, tolerance)``; "the solver never calls back into the outer loop").

So this fit type drives its own search on the master and calls
:meth:`~pybnf.algorithms.base.Algorithm._finalize_run` for the end-of-fit path, exactly as
``job_type = hmc`` does and for the same class of reason (ADR-0059: "the gradient cannot
survive the per-pset dask round-trip"). What it does **not** do is fork the tail: every
certified iterate is entered in the ordinary trajectory at its ordinary single-shoot score,
so ``sorted_params``, the best-fit simulations, the information criteria, the profiled-noise
report, and the inference-data sidecar are produced by the same code every other fit type
uses, from numbers that mean the same thing.

The corollary, stated rather than discovered: this cut runs its segments serially on the
master. Segment simulation is embarrassingly parallel and the interface does not prevent
scheduling it, but nothing here schedules it.

The gates
---------
Beyond the gradient path's own (edition 2, a forward-sensitivity backend, differentiable
dynamics), multiple shooting refuses three further classes of fit, each because the
transcription would otherwise change the quantity being fitted rather than the way it is
searched:

* **a model with no enumerated state to restart from** -- the state at a knot is the ODE
  state vector, which a network-free (NFsim) model never enumerates and a non-bngsim backend
  does not expose. Both bngsim paths are supported, through two backends that differ only in
  what a simulation *returns*: :mod:`pybnf.shooting.bngsim_backend` for SBML/Antimony, whose
  trajectory columns already are the species, and :mod:`pybnf.shooting.net_backend` for
  ``.net``, which asks for the observable and species selector families together so one
  integration serves both the data terms and the continuity block (#577);
* **an experiment that is not a plain measured time course** -- a dose-response scan has no
  time axis to cut, and a pre-equilibration protocol's measured phase already begins from a
  carried state that is not the model's own;
* **a quantity that is a function of a whole series** -- an analytic per-series scale
  (ADR-0066), a ``Data``-level normalization (ADR-0053), or a cumulative-to-incident
  difference (ADR-0051). Cutting the series changes each of them, so the segmented fit would
  not be a transcription of the fit that was requested. An analytically profiled **noise
  scale** (ADR-0108) is deliberately not in this list: it is profiled over the pooled
  residuals of every scored experiment, so cutting one series into ``m`` pieces pools the
  same residuals and yields the same ``sigma_hat`` -- which is also what keeps continuity
  violation out of the reported likelihood.
"""

import copy
import logging
from pathlib import Path
from typing import ClassVar, Literal

import numpy as np
from pydantic import Field, model_validator

from .gradient_base import GradientOptimizer
from ..multistart_report import NOT_STARTED, StartRecord
from ...config_schema import PyBNFConfigModel
from ...output_keys import resolve_output_key
from ...printing import PybnfError, print0, print1, print2
from ...registry import register_fit_type
from ...shooting import (
    EQUAL_TIME,
    EXPLICIT,
    BngsimSegmentBackend,
    GaussNewtonSolver,
    NetSegmentBackend,
    SegmentPool,
    ShootingExperiment,
    feasible_ladder,
    run_multiple_shooting,
)
from ...shooting.grid import KNOT, SegmentGrid
from ...transcription import PenaltySchedule, coarsening_ladder

logger = logging.getLogger('pybnf.algorithms')


def _is_sbml_path(model):
    """Whether this model is on the bngsim SBML/Antimony backend, whose trajectory columns
    *are* its species (:mod:`pybnf.shooting.bngsim_backend`)."""
    return (hasattr(model, '_run_simulation') and hasattr(model, '_result_to_data')
            and hasattr(model, 'species_names'))


def _is_net_path(model):
    """Whether this model is on the bngsim ``.net`` backend -- an expanded reaction network
    whose species this cut reads alongside its observables
    (:mod:`pybnf.shooting.net_backend`, #577).

    A network-free (NFsim) model reuses the same ``_build_data`` but enumerates no species,
    so the engine model's species list is what tells the two apart rather than the class.
    """
    engine = getattr(model, '_engine_model', None)
    if engine is None or not hasattr(model, '_build_data'):
        return False
    try:
        return len(list(engine.species_names)) > 0
    except Exception:
        return False


def _state_names(model):
    """The species a knot carries, whichever bngsim path this model is on.

    The SBML/Antimony wrapper exposes them as a property; the ``.net`` wrapper keeps them on
    its engine model. One accessor so the request-widening and the gate agree on what "the
    state" is.
    """
    if _is_sbml_path(model):
        return list(model.species_names)
    return list(model._engine_model.species_names)


def _flag(sim_params, key, suffix):
    """A scored action's on/off setting, read by the one reader every ``.net`` path uses
    (:func:`~pybnf.bngsim_model.expressions.action_flag`): ``steady_state=>2-1`` is on, and a
    value that is not a number is refused by name rather than taken as off."""
    from ...bngsim_model.expressions import action_flag
    return action_flag(sim_params.get(key, 0), key,
                       "The simulate action scored as '%s'" % suffix)


def _who(config):
    """The setting that chose multiple shooting, for a refusal to name: the job's own
    ``job_type``, or the ``refine_method`` of a fit that refines with it."""
    settings = getattr(config, 'config', None) or {}
    return ('job_type = ms' if settings.get('fit_type', 'ms') == 'ms'
            else 'refine_method = ms')


def _alternative(who):
    """The gradient fit to suggest instead, on the same setting."""
    return 'job_type = gntr' if who.startswith('job_type') else 'refine_method = gntr'


class MSConfig(PyBNFConfigModel):
    """Multiple-shooting config fields, co-located with the method (ADR-0006).

    Three of these carry measurements rather than preferences, and their defaults are the
    #563 prototype's findings rather than round numbers (ADR-0109):

    ``ms_segments`` is the **finest** rung of the ladder, and it defaults to 4 rather than
    to the largest affordable number. Starting with many short segments -- the easiest
    landscape -- is the wrong end on the motivating problem: at ``m = 8``, with one observed
    state of three, the segmented problem is under-determined and the stage routinely
    certifies worse than its own start. ``ms_coarsening`` is the factor between rungs, so
    the default ladder is ``4 -> 2 -> 1`` and always ends at the ordinary unsegmented fit.

    ``ms_penalty`` and ``ms_penalty_growth`` start the augmented Lagrangian **tight**, which
    is the opposite of what the multiple-shooting literature's motivation suggests. Measured
    from one start: ``rho_0 = 0.1, gamma = 3`` reached ``-178.38`` in 124 s while
    ``rho_0 = 10, gamma = 5`` reached ``-200.70`` in 62 s -- better *and* at half the cost,
    because the inner solve on a nearly-unconstrained subproblem never converges and burns
    its whole budget every outer iteration.

    ``ms_optimality_tol`` measures the *augmented Lagrangian's* projected gradient, whose
    penalty term carries a factor of ``rho``, so it is deliberately looser than ``gntr``'s
    ``1e-8`` on the fit's own gradient: the answer is certified by reconstruction, not by a
    KKT residual, so the extra digits buy nothing a certificate does not already establish.
    The unsegmented last rung has no penalty term: it is the ordinary problem, driven by
    ``gntr``'s own step machine, so ``ms_final_grad_tol`` is ``gntr_grad_tol``'s default and
    the rung stops where ``gntr`` stops (#913). At ``ms_optimality_tol`` a start on data of
    small magnitude already met the test and the fit returned it. It cannot be below
    ``1e-10``, the inner solver's own floor (:class:`~pybnf.shooting.solver.GaussNewtonSolver`),
    which would otherwise have raised it without a word.

    ``ms_aux_decades`` is the half-width, in decades, of an auxiliary state's box around its
    own magnitude; ``ms_inner_iterations`` bounds each inner solve (an approximate inner
    minimisation is what the method is designed around, and the outer loop's stall detector
    is what notices a solver that has stopped achieving anything). Like every other local
    method's, ``ms_max_iterations`` is runtime-guarded -- it defaults to the global
    ``max_iterations`` when unset -- and bounds the outer iterations per rung.

    ``ms_parallel_segments`` is how many of a point's segments are integrated at once, and
    it defaults to **1** on a measurement rather than on caution. bngsim releases the GIL
    inside CVODE -- four threads on four warm lanes integrate Borghans segments 2.7x faster
    than one, bit-identically -- but a lane is an engine+simulator pair that has to be built
    at every parameter point, and on that model preparing one (~4.1 ms) costs *more* than
    the integration it saves (~1-2.3 ms). Parallel segments pay when a segment's integration
    is the expensive thing, which is a property of the model's state count rather than of
    the fit; :mod:`pybnf.shooting.parallel` carries the cost model and the numbers.

    ``ms_knot_placement`` and ``ms_knots`` are the "a segment count **or** explicit knots;
    default to generic equal-time **or** equal-observation segments" the issue asks for.
    ``equal_time`` is the default because it uses only the experiment's own time axis;
    ``equal_observations`` uses only its sampling; and ``ms_knots`` names the times outright,
    which *replaces* ``ms_segments`` (the finest rung is then ``len(ms_knots) + 1``). None of
    the three reads a trajectory, which is deliberate: a placement derived from nominal
    dynamics would put the transcription's structure where the fit has not established
    anything, and on the motivating problem those dynamics are exactly what is in question.

    The ranges below are refused when the configuration loads, not met at run time or
    quietly clamped (#915). ``ms_penalty`` has to exceed 1, as ``ms_penalty_growth`` does:
    the schedule tightens its tolerances by ``1/rho`` after each accepted outer iteration,
    so at a penalty of 1 they never tighten, and below 1 they loosen, and each rung ends
    "stalled" short of the optimum (below 1, at its own start) while the run reports that
    it completed. ``ms_coarsening`` has to be at least 2, and ``ms_parallel_segments`` at
    least 1, where a smaller value used to be clamped to 1 without a word.
    """

    ms_segments: int = Field(4, ge=1)
    ms_coarsening: int = Field(2, ge=2)
    ms_penalty: float = Field(10.0, gt=1.0, allow_inf_nan=False)
    ms_penalty_growth: float = Field(5.0, gt=1.0, allow_inf_nan=False)
    ms_max_penalty: float = Field(1e8, gt=1.0, allow_inf_nan=False)
    ms_feasibility_tol: float = Field(1e-6, gt=0.0, allow_inf_nan=False)
    ms_optimality_tol: float = Field(1e-6, gt=0.0, allow_inf_nan=False)
    ms_final_grad_tol: float = Field(1e-8, ge=1e-10, allow_inf_nan=False)
    ms_inner_iterations: int = Field(50, ge=1)
    ms_aux_decades: float = Field(6.0, gt=0.0, allow_inf_nan=False)
    ms_knot_placement: Literal['equal_time', 'equal_observations'] = 'equal_time'
    ms_knots: list = Field(default_factory=list)
    ms_parallel_segments: int = Field(1, ge=1)

    RUNTIME_KEYS: ClassVar[frozenset] = frozenset({'ms_max_iterations'})

    @model_validator(mode='after')
    def _ceiling_is_not_below_the_start(self):
        # A ceiling below the start would be the first raise's cap and the schedule could
        # never reach it; PenaltySchedule refuses the same pair, but only once a run builds it.
        if self.ms_max_penalty < self.ms_penalty:
            raise ValueError('ms_max_penalty (%r) is below ms_penalty (%r); the penalty '
                             'ceiling must be at least the starting penalty'
                             % (self.ms_max_penalty, self.ms_penalty))
        return self


# The same pair of flags `gntr` carries, and for the same reasons.
#
# `refiner=True` makes `refine = 1, refine_method = ms` a search followed by a
# multiple-shooting polish -- the fourth arm of #563's acceptance benchmark, and the shape
# the issue's own motivation argues for: a global search finds a basin, and the
# transcription is what converts it. Nothing in the seam needed adding. `_refine_best_fit`
# injects the search's best fit under `START_POINT_KEY`, which `_resolve_start_pset` already
# prefers over every other source, and `_resolve_n_starts` already returns 1 for an injected
# start (a refine polishes one point; it does not re-scatter). Beyond passing
# `_check_refine_method`, the flag buys the coherent-group config pull-in: an `ms` refiner's
# keys are validated against `MSConfig` on the searching fit's config rather than sitting in
# it as unrecognised extras.
#
# `start_from_box=True` is then required rather than optional, and the first cut of this
# registration was wrong to omit it: `refiner` is what `_load_variables` reads to classify a
# fit_type as *start-point*, and a start-point fit_type that is not also `start_from_box`
# may not be given bounded priors at all. `ms` has always drawn its starts from the box
# (`_is_box_start` reads the priors), so without the second flag adding the first would have
# made every standalone `uniform_var` / `loguniform_var` multiple-shooting fit -- which is
# every one that exists -- a configuration error.
@register_fit_type('ms', family='optimizer', display_name='Multiple Shooting',
                   schema=MSConfig, refiner=True, start_from_box=True)
class MultipleShootingAlgorithm(GradientOptimizer):
    """The multiple-shooting fit type.

    Inherits the gradient path's pre-flight gates, its forward-sensitivity activation and
    per-experiment routing (:meth:`~GradientOptimizer._setup_gradient_path`), its
    ``u`` <-> PSet plumbing, and its start-point resolution (the box centre, then
    ``population_size - 1`` Latin-hypercube starts). It replaces only the search: the
    propose/score loop is not the granularity a segment lives at, so :meth:`run` drives the
    ladder directly (see the module docstring).
    """

    fit_type = 'ms'
    START_POINT_KEY = 'ms_start_point'
    _method_label = 'multiple shooting'

    def __init__(self, config, refine=False):
        super().__init__(config, refine=refine)
        self.max_outer = config.config.get('ms_max_iterations',
                                           config.config['max_iterations'])
        self.knots = tuple(float(t) for t in (config.config.get('ms_knots') or ()))
        self.placement = (EXPLICIT if self.knots
                          else str(config.config.get('ms_knot_placement', EQUAL_TIME)))
        # Explicit knots *are* the finest rung, so they set the segment count rather than
        # sitting alongside it. Refusing a contradictory ms_segments would be pedantic (the
        # knots are unambiguous); silently ignoring it would not be, so it is reported.
        self.n_segments = (len(self.knots) + 1 if self.knots
                           else int(config.config['ms_segments']))
        self.coarsening = int(config.config['ms_coarsening'])
        self.inner_iterations = int(config.config['ms_inner_iterations'])
        self.aux_decades = float(config.config['ms_aux_decades'])
        self.pool = SegmentPool(config.config.get('ms_parallel_segments', 1))
        self.schedule = PenaltySchedule(
            initial_penalty=config.config['ms_penalty'],
            growth=config.config['ms_penalty_growth'],
            max_penalty=config.config['ms_max_penalty'],
            optimality_tol=config.config['ms_optimality_tol'],
            feasibility_tol=config.config['ms_feasibility_tol'],
            unconstrained_tol=config.config['ms_final_grad_tol'])
        self.homotopies = []

    def reset(self, bootstrap=None):
        """Clear the per-start ladder results along with the rest of the run's state.

        A bootstrap replicate reuses the algorithm object, and everything that reports on
        the ladder reads this list: the reported best start (:meth:`_best_homotopy`, behind
        ``continuity_defects.txt`` and the best stage trace) and the per-start summary. Left
        uncleared, a replicate could report a start belonging to the replicate before it,
        fitted to different resampled data.
        """
        super().reset(bootstrap)
        self.homotopies = []

    def _start_banner(self):
        return ('Running multiple shooting: coarsening ladder from %i segment(s) placed by '
                '%s, up to %i outer iteration(s) per rung, from %i start point(s)'
                % (self.n_segments, self.placement.replace('_', ' '), self.max_outer,
                   self.n_starts))

    def _make_runner(self, u0):
        """Never called: this fit type does not drive per-start step machines through the
        propose/score loop (see the module docstring)."""
        raise PybnfError('job_type = ms drives its own search; it builds no step machine '
                         'for the propose/score loop. This is an internal wiring error.')

    # --- the run ----------------------------------------------------------- #
    def run(self, client=None, resume=None, debug=False):
        """Drive the coarsening ladder from every start point, then finalize.

        ``client`` is accepted and ignored: a segment simulation is not a job the cluster
        can be handed (see the module docstring). ``resume`` is refused rather than
        silently ignored -- there is no checkpointed step machine to resume from, and a
        resumed run that quietly restarted from scratch would be worse than one that says
        it cannot.
        """
        del client, debug
        if resume:
            raise PybnfError(
                'job_type = ms cannot resume a stopped run: it drives its own search '
                'rather than the checkpointed propose/score loop, so there is no partial '
                'state to continue from.',
                hint='Start the fit again, seeding it from the best fit the stopped run '
                     'wrote (Results/sorted_params_final.txt).')
        self.stop_reason = None
        self.completed_simulations = 0
        print2(self._start_banner())

        self._setup_gradient_path()
        if self.knots and 'ms_segments' in self.config.config \
                and int(self.config.config['ms_segments']) != self.n_segments:
            # No silent override: ms_knots fixes the finest rung, so an ms_segments that
            # disagrees with it did not take effect and the run says which one won.
            print1('ms_knots supplies %i explicit knot(s), which fixes the finest rung at '
                   '%i segment(s); the configured ms_segments = %s was not used.'
                   % (len(self.knots), self.n_segments,
                      self.config.config['ms_segments']))
        specs = self._build_specs()
        rungs, dropped = feasible_ladder(
            specs, coarsening_ladder(start=self.n_segments, factor=self.coarsening))
        if dropped:
            # No silent caps: a dropped rung changes what ran, so it is reported.
            print1('Segment count(s) %s exceed the shortest experiment\'s measurement count '
                   'and were dropped; running the ladder %s.'
                   % (', '.join(str(m) for m in dropped),
                      '-'.join(str(m) for m in rungs)))
        print1('Multiple-shooting ladder: %s' % '-'.join(str(m) for m in rungs))
        # The transcription's width, stated up front. It scales with the model's *state*
        # (the auxiliary block is (m-1) x n_species per experiment), not with the number of
        # fitted parameters, so on an expanded reaction network it can dwarf the fit's own
        # dimension -- which a user should hear from the run rather than infer from its
        # duration (#577).
        added = sum((spec.grid(rungs[0]).n_knots) * len(spec.backend.state_names)
                    for spec in specs)
        print1('  finest rung adds %i internal auxiliary variable(s) to this fit\'s %i free '
               'parameter(s)' % (added, len(self.variables)))
        for spec in specs:
            print2(spec.grid(rungs[0]).describe())

        print1('  %s' % self.pool.describe())
        try:
            self._run_starts(specs, rungs)
        finally:
            # The thread pool outlives a single start, so it is closed once the ladder is
            # done -- including when a budget or an error ends the run early, since a live
            # pool would keep the interpreter's non-daemon threads alive past the fit.
            self.pool.close()

        self._refuse_no_certified_fit(specs)
        if self._budget_spent():
            self.stop_reason = self._wall_time_stop_reason(self.completed_simulations)
        elif self._reached_min_objective():
            # Said once the ladder has stopped, whichever start reached it -- also the only
            # start of a single-start run, which the start loop never comes back round to.
            logger.info('Minimum objective value achieved')
            print1('Minimum objective value achieved')
        self._finalize_run()
        self._emit_continuity_defects()

    def _run_starts(self, specs, rungs):
        """Drive the ladder from every start point, newest result first in the log."""
        for index, start in enumerate(self.start_psets):
            if self._budget_spent():
                break
            if self._reached_min_objective():
                break
            solver = GaussNewtonSolver(max_iterations=self.inner_iterations,
                                       stop_check=self._should_stop)
            result = run_multiple_shooting(
                specs, self.objective, self.variables, self._pset_from_u,
                self._param_vec(start), ladder=rungs, schedule=self.schedule,
                inner_solver=solver, max_outer=self.max_outer,
                aux_decades=self.aux_decades, stop_check=self._should_stop,
                on_iterate=self._record_iterate, on_stage=self._report_stage,
                pool=self.pool)
            # Segment integrations, not augmented-model evaluations: one evaluation is m
            # integrations plus the certification's, and reporting evaluations would
            # understate the cost by the factor the method is judged on.
            self.completed_simulations = sum(spec.backend.n_simulations for spec in specs)
            self.homotopies.append(result)
            print1('Start %i of %i: %s' % (index + 1, len(self.start_psets),
                                           result.summary()))
            print1('  stage trace: %s' % result.trace())
            for _position, stage, reason in result.skipped:
                # A rung that cannot transcribe the fit at the point it was seeded from is
                # skipped, not the run ended; the ladder's last rung has no knots.
                print1('  %s skipped: %s.' % (stage, reason))
            failures = '; '.join(sorted({spec.backend.last_failure for spec in specs
                                         if spec.backend.last_failure}))
            for position, stage in enumerate(result.stages):
                if stage.outer.stop_reason != 'inner_failed':
                    continue
                # Not silent: the ladder went on past it (or, for the last rung, ended there).
                print1('  %s could not be evaluated where it stopped%s%s.' % (
                    stage.name,
                    '; the next rung started afresh' if position < len(result.stages) - 1
                    else '',
                    (' (the last segment simulation that failed reported: %s)' % failures)
                    if failures else ''))
            if not result.certified:
                # The ladder always ends unsegmented, so this should not happen; say so
                # loudly rather than let an unreconstructed score read as a fit result.
                print0('Warning: some of this run\'s scores did not go through the '
                       'ordinary single-shoot path and are not comparable with an '
                       'ordinary fit\'s.')

    def _refuse_no_certified_fit(self, specs):
        """End the run with the reason when every start ran and none evaluated a fit.

        A failed segment is scored as a failed point, so a model that fails at every point
        (its forward sensitivities cannot be computed where it is evaluated, say) left the run
        with no fit, "Fitting complete", an exit status of 0, and nothing that named why;
        ``job_type = gntr`` on the same model ends with the simulator's message. A start whose
        every rung failed to evaluate may still hold a certified score, of the point it
        started from (its certificate needs no sensitivities); that point is not a fit, and
        reporting it as one was the same failure with a number attached. A run the wall-time
        budget stopped is not refused here: it reports the budget. Nor is one a certified score
        of its own stopped at ``min_objective``: the run met the stop every fit type makes, and
        reports that point as they would.
        """
        if not self.homotopies or self._budget_spent():
            return
        if any(result.best is not None and _evaluated(result) for result in self.homotopies):
            return
        floor = self.config.config.get('min_objective', -np.inf)
        if any(result.best is not None and result.best_score < floor
               for result in self.homotopies):
            return
        held = any(result.best is not None for result in self.homotopies)
        failures = []
        for spec in specs:
            if spec.backend.last_failure and spec.backend.last_failure not in failures:
                failures.append(spec.backend.last_failure)
        who = _who(self.config)
        raise PybnfError(
            '%s certified no fit: %s. %s.%s'
            % (who, ('no start evaluated its fit at any point, so the only scores it holds are '
                     'of the points its starts began from')
               if held else ('no start reached a point whose ordinary single-shoot simulation '
                             'could be scored'),
               ' '.join('Start %i: %s.' % (i + 1, result.summary())
                             for i, result in enumerate(self.homotopies)).rstrip('.'),
               (' The last segment simulation that failed reported: %s'
                % '; '.join(failures)) if failures else ''),
            hint='If the model uses discrete events or other non-differentiable constructs '
                 '(a rate law whose derivative is infinite at a state the model reaches, '
                 'such as L^h with h < 1 at L = 0), forward sensitivities are unavailable '
                 'for it, and a gradient-free job_type (e.g. job_type = de) needs none.')

    def _reached_min_objective(self):
        """Whether a certified iterate has scored below ``min_objective``, the stop every fit
        type that runs the propose/score loop makes; this one drives its own search and used
        to ignore the key."""
        return (len(self.trajectory) > 0
                and self.trajectory.best_score() < self.config.config['min_objective'])

    def _should_stop(self):
        return self._budget_spent() or bool(self._reached_min_objective())

    def multistart_records(self):
        """One row per start for ``Results/multistart_summary.txt`` (#658).

        This fit type drives its own search rather than the per-start step machines the
        base's summary reads, so the numbers come from the homotopy result each start
        produced: its best certified objective, the outer iterations it took over the whole
        ladder, and why the ladder stopped. A start the run never reached -- the loop
        breaks when the wall-time budget goes -- is listed as one that never ran, so the
        table does not read as a complete set of starts when it is not.
        """
        rows = []
        for i in range(max(len(self.start_psets), len(self.homotopies))):
            if i >= len(self.homotopies):
                rows.append(StartRecord(start=i + 1, stop_reason=NOT_STARTED))
                continue
            result = self.homotopies[i]
            rows.append(StartRecord(
                start=i + 1,
                objective=result.best_score,
                iterations=sum(len(stage.outer.iterates) for stage in result.stages),
                evaluations=result.n_evaluations,
                stop_reason=_start_stop_reason(result)))
        return rows

    def _record_iterate(self, record):
        """Enter one certified outer iterate in the ordinary trajectory.

        The certificate *is* an ordinary single-shoot score of the reported parameters, so
        the trajectory holds the same kind of number every other fit type puts there and
        ``trajectory.best_fit()`` is this run's answer -- which is also how the run reports
        its **best certified** iterate rather than its last (ADR-0109 finding 5.3) without
        a ranking rule of its own. An unaccepted certificate (a reconstruction that did not
        simulate, or scored non-finite) is not a fit result and is not entered.
        """
        if not record.certificate.accepted:
            return
        self.probe_counter += 1
        name = '%s_%i' % (self.fit_type, self.probe_counter)
        self.trajectory.add(self._pset_from_u(record.reported, name=name),
                            record.certificate.objective, name)
        if self.probe_counter % self.config.config['output_every'] == 0:
            self.output_results()

    def _report_stage(self, stage):
        print2('  %s' % stage.outer.summary())
        report = stage.outer.defect_report()
        if report:
            print2('    worst scaled continuity defect(s): %s' % report)

    # --- the experiments --------------------------------------------------- #
    def _build_specs(self):
        """One :class:`~pybnf.shooting.problem.ShootingExperiment` per scored experiment.

        Built once for the whole fit -- the backend, the observations, and the routing do
        not depend on the segment count, so every rung of the ladder reuses them.
        """
        self._require_series_are_cuttable()
        who = _who(self.config)
        labels = _experiment_labels(
            (model.name, suffix) for model in self.model_list
            for suffix in self.exp_data.get(model.name, {}))
        specs = []
        for model in self.model_list:
            self._require_carryable_state(model, who=who)
            self._request_state_sensitivities(model)
            for suffix, exp_data in self.exp_data.get(model.name, {}).items():
                backend, start, rows = self._make_backend(model, suffix, who=who)
                label = labels[(model.name, suffix)]
                # Each datum at the time of the row the objective scores it against, so the
                # segments, the knots and the certificate read the rows every other fit type
                # reads, however the data file writes a time.
                exp_data = _at_matched_rows(exp_data, rows, model, suffix)
                routing = self._routings[(model.name, suffix)]
                if routing.is_point_dependent:
                    raise PybnfError(
                        "Multiple shooting (%s) does not yet support a fit whose "
                        "chain-rule factors are point-dependent -- experiment '%s' has a "
                        "seed derivative that reads other model symbols, so its routing has "
                        "to be re-evaluated at every fit point (#530)." % (who, suffix),
                        hint='Fit this model with %s, which resolves the routing per '
                             'evaluation.' % _alternative(who))
                specs.append(ShootingExperiment((model.name, suffix), backend, exp_data,
                                                routing, label=label, start=start,
                                                placement=self.placement,
                                                knots=self.knots or None))
        if not specs:
            raise PybnfError('Multiple shooting found no scored experiment to segment.')
        return specs

    def _initial_value_columns(self, model):
        """Every carried state's initial-value column, which :meth:`_request_state_sensitivities`
        adds after the setup check has run -- the check has to see them."""
        columns = super()._initial_value_columns(model)
        return columns + [state for state in _state_names(model) if state not in columns]

    def _request_state_sensitivities(self, model):
        """Widen this model's forward-sensitivity request to **every carried state**.

        :meth:`~GradientOptimizer._setup_gradient_path` asks for exactly the columns the
        routings read: the parameter axis a free parameter binds, and the initial-condition
        axis only for a species some free parameter *is* an initial condition of. That is
        the right request for an ordinary gradient fit and the wrong one here. Multiple
        shooting reads ``d(anything)/d(z_j)`` for every state it carries across a knot --
        both for the continuity block (which is exactly ``d(end state)/d(start state)``) and
        for the data rows of every segment after the first, whose predictions depend on
        their own segment-start state through the same axis. A state no free parameter
        happens to seed would otherwise come back with no ``ic`` column at all, and the
        assembly would refuse mid-run.

        Widening rather than replacing: the parameter axis and any initial-condition column
        the routings already asked for are kept, so an ordinary route is unaffected. The
        cost is real and inherent -- a full initial-condition axis is one sensitivity system
        per state -- which is the price of carrying the state at a knot.

        The record of which columns each condition's route reads
        (:func:`pybnf.gradient.routing.apply_routings`) is kept too, with every carried
        state's initial-condition column added to each condition, since every segment reads
        them. A fresh request clears the record, and without one each run-time check would
        compare a segment with the whole union request -- refusing a condition that pins what
        another condition's column follows (#991).
        """
        request = getattr(model, '_sensitivity_request', None)
        params = list(getattr(request, 'params', None) or [])
        ic = list(getattr(request, 'ic', None) or [])
        states = _state_names(model)
        for state in states:
            if state not in ic:
                ic.append(state)
        columns = getattr(model, '_experiment_columns', None)
        model.enable_output_sensitivities(params=params, ic=ic)
        if columns is not None:
            model.set_experiment_columns(
                {condition: (read_params, frozenset(read_ic) | frozenset(states))
                 for condition, (read_params, read_ic) in columns.items()})

    def _make_backend(self, model, suffix, who='job_type = ms'):
        """``(segment simulator, start time, output rows)`` for one scored ``(model, condition)``
        pair. The rows are the times the ordinary path writes for the scored action
        (:func:`_net_rows`, :func:`_sbml_rows`), which each datum is read at
        (:func:`_at_matched_rows`).

        Two backends, because the two model paths differ in *what a simulation returns*,
        not in whether they have a state (#577). The SBML/Antimony path reports its species
        as the trajectory's columns with ``species:`` sensitivity selectors on both axes; the
        ``.net`` path reports observables and expressions, so its backend asks for both
        selector families on one run and appends the species columns itself.

        The start time is where the scored action starts integrating from the model's own
        state, which is where segment 0 and the single-shoot certificate start. On the
        ``.net`` path that is the action's first row (:func:`_net_start_and_rows`): its
        ``t_start``, read as the ordinary path reads it, and on a ``sample_times`` grid rounded
        as the bridge rounds it. It used to be taken as 0 whatever the action said, so ms
        integrated the declared initial state over an extra ``[0, t_start]`` and fitted a
        different model, with no message (#911).
        """
        timeout = self.config.config['wall_time_sim']
        if _is_sbml_path(model):
            action, mutant = self._resolve_sbml_action(model, suffix)
            self._require_simple_time_course(model, action, suffix, who=who)
            return (BngsimSegmentBackend(model, action, mutant, suffix, timeout=timeout),
                    0.0, _sbml_rows(action))
        sim_params, mutant = self._resolve_net_action(model, suffix)
        self._require_simple_net_action(sim_params, suffix, who=who)
        self._require_fresh_net_start(model, sim_params, suffix, who=who)
        start, rows = _net_start_and_rows(model, sim_params, suffix)
        return (NetSegmentBackend(model, sim_params, mutant, suffix, timeout=timeout),
                start, rows)

    def _resolve_sbml_action(self, model, suffix):
        """The ``(action, condition)`` pair whose output is scored under ``suffix``.

        The same pairing :meth:`~pybnf.bngsim_sbml_model.BngsimSbmlModelNoTimeout.execute`
        makes -- a mutant simulation's output suffix is ``action.suffix + mutant.suffix`` --
        read back so a segment is simulated under exactly the condition the experiment was
        measured under. Resolved by :func:`pybnf.output_keys.resolve_output_key`, which refuses
        a suffix that two pairs spell rather than take the first (#850). The model as written
        is the backend's own empty ``MutationSet``.
        """
        actions = [(a.suffix, a) for a in getattr(model, 'actions', []) or []
                   if getattr(a, 'suffix', None) is not None]
        try:
            action, mutant = resolve_output_key(model, suffix, actions)
        except PybnfError as exc:
            raise PybnfError(
                "Multiple shooting could not resolve which simulation of model '%s' produces "
                "the scored output '%s': %s" % (getattr(model, 'name', '?'), suffix,
                                                exc.message)) from exc
        return action, mutant if mutant is not None else _model_as_written(model)

    def _resolve_net_action(self, model, suffix):
        """The ``(parsed simulate action, condition)`` pair scored under ``suffix``.

        The ``.net`` peer of :meth:`_resolve_sbml_action`. A net model's actions are raw
        BNGL ``simulate()`` lines rather than objects, so each is parsed the way
        ``_execute_actions`` parses it and matched on the same
        ``action suffix + mutant suffix`` key.

        The wildtype is an empty ``MutationSet`` rather than a member of the mutant list:
        ``BngsimModel.execute`` runs the base actions *before* its mutant loop rather than as
        an empty-suffix member of it (which is where the SBML path puts it), so a model with
        conditions declared still scores its unperturbed run under the bare action suffix.
        """
        from ...bngsim_model.parsing import (
            _parse_bifurcate_action, _parse_parameter_scan_action, _parse_simulate_action)
        actions, scans = [], []
        for line in getattr(model, 'actions', []) or []:
            sim_params = _parse_simulate_action(str(line).strip())
            if sim_params is not None:
                actions.append((sim_params.get('suffix', 'time_course'), sim_params))
            for parse in (_parse_parameter_scan_action, _parse_bifurcate_action):
                scan = parse(str(line).strip())
                if scan is not None:
                    scans.append(scan.get('suffix', 'param_scan'))
        try:
            sim_params, mutant = resolve_output_key(model, suffix, actions)
        except PybnfError as exc:
            if any(suffix == scan or suffix.startswith(scan) for scan in scans):
                # A dose-response: say so, rather than that nothing produces the output.
                raise PybnfError(
                    "Multiple shooting segments a measured time course, and experiment '%s' "
                    "of model '%s' is a parameter scan (a dose-response), which has no time "
                    "axis to cut." % (suffix, getattr(model, 'name', '?')),
                    hint='Fit with job_type = gntr (or refine_method = gntr), which needs no '
                         'segment transcription.') from exc
            raise PybnfError(
                "Multiple shooting could not resolve which simulate() action of model '%s' "
                "produces the scored output '%s': %s" % (getattr(model, 'name', '?'), suffix,
                                                         exc.message)) from exc
        return sim_params, mutant if mutant is not None else _model_as_written(model)

    # --- gates ------------------------------------------------------------- #
    def _require_carryable_state(self, model, who='job_type = ms'):
        """Refuse a model whose state no segment backend can surface.

        Both bngsim paths qualify (#577): the SBML/Antimony one reports species columns and
        ``species:`` sensitivity selectors directly, and the ``.net`` one is a reaction
        network with the same kind of ODE state whose species trajectory and
        ``d(species)/d(species_0)`` bngsim returns when asked -- which
        :mod:`pybnf.shooting.net_backend` does. What is left over is a backend with no
        expanded network to carry at all (network-free NFsim) or no bngsim seam (a
        RoadRunner/SBML model), and the message names that rather than implying the model
        has no state.

        An SBML/Antimony model must also have no state a knot does not carry. A knot is the
        species: a parameter or compartment a rate rule drives is an ODE state too, and a
        segment restarted at a knot would start it from its initial value, so the segmented
        rungs would fit a model nobody wrote; an event's trigger state and what it assigns
        are not carried either.
        """
        if _is_net_path(model):
            return
        if _is_sbml_path(model):
            _require_species_only_state(model, who)
            return
        raise PybnfError(
            "Multiple shooting (%s) restarts a simulation from the model's own "
            "state at each knot, and model '%s' uses a backend that has no such state to "
            "restart from -- a network-free (NFsim) model never enumerates one, and a "
            "non-bngsim backend exposes neither the state nor its forward sensitivities."
            % (who, getattr(model, 'name', '?')),
            hint=['Simulate the model through bngsim -- a generated network (.net) or an '
                  'SBML model with \'sbml_backend = bngsim\' -- whose species and '
                  'initial-condition sensitivities are what a knot carries.',
                  'Or fit with %s, which needs no segment transcription.' % _alternative(who)])

    def _require_fresh_net_start(self, model, sim_params, suffix, who='job_type = ms'):
        """Refuse a ``.net`` experiment whose scored ``simulate()`` does not start from the
        model's own state and parameters (#910).

        A segment lane is the model as declared, with the fit vector and the condition applied
        and nothing else: no earlier action of the list is replayed. The ordinary path runs the
        whole list, so an earlier ``simulate`` / scan whose end state the scored run inherits,
        a ``setParameter`` / ``setConcentration`` / ``addConcentration`` it runs under, or a
        restored snapshot, makes it a different experiment from the one segmented -- the
        pre-equilibration protocol of #910, or two model-file ``simulate`` lines of one suffix
        with no reset between them, whose second ``execute`` keeps. The lines before the scored
        one are walked as the backend runs them: an unlabelled ``resetConcentrations()``
        returns to the default snapshot (the seed, unless a ``saveConcentrations()`` moved it),
        a ``resetParameters`` to its snapshot, and the experiment start PyBNF writes before
        every synthesized experiment (ADR-0151) is such a pair of resets. Anything else that
        can change the state or the parameters, and any action this cannot read, counts.
        """
        import re
        from ...bngsim_model.parsing import (
            _collapse_action_line_continuations, _is_reset_concentrations, _is_reset_parameters,
            _is_save_concentrations, _is_save_parameters, _parse_simulate_action,
            _snapshot_label)
        lines = []
        for raw in getattr(model, 'actions', []) or []:
            line = _collapse_action_line_continuations(str(raw))
            line = re.sub(r'#.*$', '', line.strip()).strip()
            if line:
                lines.append(line)
        wanted = sim_params.get('suffix', 'time_course')
        scored = None
        for i, line in enumerate(lines):
            parsed = _parse_simulate_action(line.rstrip(';').strip())
            if parsed is not None and parsed.get('suffix', 'time_course') == wanted:
                scored = i          # the last one is the output execute keeps
        if scored is None:
            return
        no_ops = ('generate_network', 'generate_hybrid_model', 'setOption', 'version',
                  'substanceUnits', 'setModelName', 'visualize')
        state_by = params_by = None          # the line that last left each changed, if any
        baseline_by = None                   # what the default snapshot holds, if not the seed
        # The default parameter slot holds the parameters the run was given, as the backend
        # seeds it (_initial_parameter_snapshots): an unlabelled resetParameters() with no save
        # before it returns there.
        state_saved, params_saved = {}, {None: None}
        for line in lines[:scored]:
            if _is_reset_concentrations(line):
                label = _snapshot_label(line)
                state_by = baseline_by if label is None else state_saved.get(label, line)
                continue
            if _is_save_concentrations(line):
                label = _snapshot_label(line)
                if label is None:
                    baseline_by = state_by
                else:
                    state_saved[label] = state_by
                continue
            if _is_reset_parameters(line):
                params_by = params_saved.get(_snapshot_label(line), line)
                continue
            if _is_save_parameters(line):
                params_saved[_snapshot_label(line)] = params_by
                continue
            match = re.match(r'(\w+)\s*\(', line)
            name = match.group(1) if match else ''
            if name in no_ops or name.startswith('write'):
                continue
            if name == 'setParameter':
                params_by = line
            elif name in ('setConcentration', 'addConcentration'):
                state_by = line
            else:
                # A simulate or scan advances the state (and a BNG2.pl scan leaves its
                # parameter at the last dose); anything unread is taken to change both.
                state_by = line
                if not name.startswith('simulate'):
                    params_by = line
        culprit = state_by or params_by
        if culprit is None:
            return
        raise PybnfError(
            "Multiple shooting (%s) restarts experiment '%s' from the model's own "
            "initial state and parameters, but its action list runs '%s' before the scored "
            "simulate() with no reset in between, so the run the fit scores starts from what "
            "that action left: a different experiment from the one segmented (#910)."
            % (who, suffix, culprit),
            hint=['Fit with %s, which runs the whole action list.' % _alternative(who),
                  'Or give the scored simulate() a fresh start: resetConcentrations() (and '
                  'resetParameters() after any setParameter) immediately before it.'])

    def _require_simple_net_action(self, sim_params, suffix, who='job_type = ms'):
        """Refuse a ``.net`` ``simulate()`` action that is not a plain measured time course.

        The ``.net`` peer of :meth:`_require_simple_time_course`, on the parsed action rather
        than an action object.
        """
        method = str(sim_params.get('method', 'ode')).strip().strip('"\'')
        reason = None
        if method != 'ode':
            reason = ('it requests method=%r, which is not deterministic ODE integration '
                      'and so carries no forward sensitivities' % method)
        elif _flag(sim_params, 'continue', suffix):
            reason = ("it continues from a previous action's end state rather than from "
                      "the model's own initial conditions")
        elif sim_params.get('stop_if'):
            reason = ('a stop_if condition can end it before its horizon, so its knots are '
                      'not placed on a span it is guaranteed to reach')
        elif _flag(sim_params, 'steady_state', suffix):
            # The SBML gate's steady_state refusal, on the .net path, where it was missing:
            # the ordinary run stops once the state settles, a segment never does.
            reason = ('steady_state=>1 ends it once the state settles, so its knots are not '
                      'placed on a span it is guaranteed to reach')
        if reason is None:
            return
        raise PybnfError(
            "Multiple shooting (%s) segments a measured time course, and "
            "experiment '%s' cannot be segmented: %s." % (who, suffix, reason),
            hint='Fit with %s, which needs no segment transcription.' % _alternative(who))

    def _require_simple_time_course(self, model, action, suffix, who='job_type = ms'):
        """Refuse an experiment that is not a plain measured time course."""
        reason = None
        if type(action).__name__ != 'TimeCourse':
            reason = 'it is a %s, which has no time axis to cut' % type(action).__name__
        elif getattr(action, 'preequilibrate', False):
            reason = ('its measured phase already begins from a carried, equilibrated state '
                      'rather than from the model\'s own initial conditions')
        elif getattr(action, 'steady_state', False):
            reason = 'a relaxation to steady state has no fixed horizon to place knots on'
        elif getattr(action, 'initial_state_only', False):
            reason = 'it measures only t = 0, so there is nothing to segment'
        elif float(getattr(action, 't_start', 0.0) or 0.0) != 0.0:
            # The ordinary bngsim SBML path integrates from t = 0 whatever t_start says
            # (#884), so a segmented fit could not be scored against the same model the
            # unsegmented one runs. Refused until both honour it (#911).
            reason = ('it starts at t_start = %g, which the ordinary bngsim SBML path does '
                      'not yet honour (#884), so the segments and the single-shoot score '
                      'would describe different models' % float(action.t_start))
        elif getattr(model, '_resolve_method', None) is not None \
                and model._resolve_method(action) != 'ode':
            reason = 'it is not integrated as an ODE, so it carries no forward sensitivities'
        if reason is None:
            return
        raise PybnfError(
            "Multiple shooting (%s) segments a measured time course, and "
            "experiment '%s' cannot be segmented: %s." % (who, suffix, reason),
            hint='Fit with %s, which needs no segment transcription.' % _alternative(who))

    @classmethod
    def check_models(cls, models, config):
        """The gradient path's backend check, then the knot's: every model must have a state a
        segment can restart from (network-free and non-bngsim models have none). Asked of a
        refiner before the search it polishes."""
        super().check_models(models, config)
        who = _who(config)
        for model in models:
            cls._require_carryable_state(None, model, who=who)

    def _require_series_are_cuttable(self):
        """The load-time refusals again, against this run's own configuration, so a caller
        that builds the algorithm without going through a loaded
        :class:`~pybnf.config.Configuration` meets them too."""
        self.check_loaded_config(self.config)

    @classmethod
    def check_loaded_config(cls, config):
        """Refuse, as the configuration loads, a fit this transcription would score differently.

        Called by :class:`~pybnf.config.Configuration` once everything below is loaded, both
        for ``job_type = ms`` and for ``refine = 1, refine_method = ms`` -- the refiner is not
        built until the search before it has finished, so a refusal left to the run would
        fire only after that whole search.

        Most of these are a function of a whole series: each is computed *over* the series it
        belongs to, so splitting the series changes it, and a transcription that changes the
        objective is not a transcription of the requested fit. A ``postprocess`` script is in
        that class because it is handed the whole simulated series and may compute anything
        from it, so it cannot be applied segment by segment (#912). An analytically profiled
        noise scale is deliberately absent; see the module docstring. ``ind_var_rounding = 1``
        is refused for a different reason: it scores each datum against the simulated row
        nearest to it, on the action's own output grid, and a segment is simulated at the
        data times themselves, so the two can disagree about which time a datum is compared
        with.
        """
        super().check_loaded_config(config)
        settings = config.config
        who = _who(config)
        other = _alternative(who)
        if getattr(config, 'postprocessing', None):
            suffixes = sorted('%s (model %s)' % (suffix, model)
                              for model, suffix in config.postprocessing)
            raise PybnfError(
                "Multiple shooting (%s) cuts each experiment's time course into "
                "segments and scores each segment separately, and this fit runs a postprocess "
                "script on %s. A postprocess script is handed the whole simulated series and "
                "may compute anything from it, so it cannot be applied to one segment at a "
                "time; until now ms skipped it and fitted the unprocessed simulation (#912)."
                % (who, ', '.join(suffixes)),
                hint='Fit with %s, which runs the script on each whole series.' % other)
        if int(settings.get('ind_var_rounding', 0) or 0):
            raise PybnfError(
                "Multiple shooting (%s) simulates each segment at the measurement "
                "times themselves, and this fit sets ind_var_rounding = 1, which scores each "
                "datum against the nearest row of the action's own output grid -- possibly a "
                "different time. The segmented fit would not score what the requested fit "
                "scores." % who,
                hint=['Set ind_var_rounding = 0 and put the measurement times on the '
                      'output grid (an edition-2 experiment does this for you).',
                      'Or fit with %s.' % other])
        if settings.get('normalization'):
            raise PybnfError(
                "Multiple shooting (%s) cuts each experiment's time course into "
                "segments, and this fit normalizes its data (normalization = %s) -- a "
                "normalizer is computed over the whole series, so the segments would be "
                "normalized differently from the fit that was requested."
                % (who, settings['normalization']),
                hint='Fit with %s, which scores each series whole.' % other)
        objective = getattr(config, 'obj', None)
        if getattr(objective, '_analytic_scale', None):
            raise PybnfError(
                "Multiple shooting (%s) cuts each experiment's time course into "
                "segments, and this fit profiles an analytic per-series scale (ADR-0066) -- "
                "the scale is a property of the whole series, so each segment would be "
                "scaled on its own." % who,
                hint='Fit with %s, which profiles the scale over the whole series.' % other)
        if objective is not None and hasattr(objective, '_is_cumulative'):
            for by_suffix in (getattr(config, 'exp_data', None) or {}).values():
                for suffix, exp_data in by_suffix.items():
                    for column in exp_data.cols:
                        if objective._is_cumulative(column):
                            raise PybnfError(
                                "Multiple shooting (%s) cuts each experiment's "
                                "time course into segments, and column '%s' of experiment "
                                "'%s' is declared cumulative -- its prediction is the "
                                "difference from the previous row, and at a knot that row is "
                                "in another segment." % (who, column, suffix),
                                hint='Fit with %s, which differences the whole series.'
                                     % other)
        if getattr(config, 'constraints', None):
            raise PybnfError(
                "Multiple shooting (%s) does not support a fit with qualitative "
                "or inequality constraints (.con / .prop): a constraint is stated over a "
                "trajectory, and a segmented trajectory does not join up until the run "
                "converges." % who,
                hint='Fit with %s, which evaluates the constraints on the whole '
                     'trajectory.' % other)
        max_outer = settings.get('ms_max_iterations', settings.get('max_iterations'))
        if max_outer is not None and int(max_outer) < 1:
            raise PybnfError(
                "Multiple shooting (%s) caps each rung of its ladder at ms_max_iterations "
                "outer iterations, which defaults to max_iterations, and that is %r here: a "
                "rung needs at least one." % (who, max_outer))
        cls._check_experiments_at_load(config, who)

    @classmethod
    def _check_experiments_at_load(cls, config, who):
        """The per-experiment gates, on the configuration's own models.

        The same gates :meth:`_build_specs` applies to the built models -- the scored action
        is a plain ODE time course that starts from the model's own state, an SBML model's
        state is its species, each datum has a row of the scored action's output to be read
        at, each experiment's data span a time after its start and explicit knots lie inside
        that horizon, every experiment's knots have a name of their own -- asked of the
        action lines and the SBML wrapper the
        configuration has already loaded. Under ``refine_method = ms`` the run-time gates are
        reached only once the search before the refine has finished.
        """
        from ...bngsim_model.grid import unread_grid_options
        from ...pset import BNGLModel
        knots = tuple(float(t) for t in (config.config.get('ms_knots') or ()))
        models = list((getattr(config, 'models', None) or {}).values())
        exp = getattr(config, 'exp_data', None) or {}
        labels = _experiment_labels((model.name, suffix) for model in models
                                    for suffix in (exp.get(model.name) or {}))
        for model in models:
            by_suffix = exp.get(model.name) or {}
            if not by_suffix:
                continue
            if isinstance(model, BNGLModel):
                if config.config.get('bngl_backend') == 'bionetgen':
                    cls._require_carryable_state(None, model, who=who)
                for suffix, exp_data in by_suffix.items():
                    sim_params, _mutant = cls._resolve_net_action(None, model, suffix)
                    cls._require_simple_net_action(None, sim_params, suffix, who=who)
                    cls._require_fresh_net_start(None, model, sim_params, suffix, who=who)
                    if unread_grid_options(sim_params):
                        # An action naming an option the bngsim bridge does not read is not
                        # run on it: bngl_backend = auto sends it to BNG2.pl, which the fit
                        # refuses by name when it sets its models up, and bngsim refuses it as
                        # it loads. That is why the job cannot run, whatever its data, so its
                        # times are not checked here: a refusal of them would give the user a
                        # reason that is not the one.
                        continue
                    start, rows = _net_start_and_rows(model, sim_params, suffix)
                    _check_grid(exp_data, labels[(str(model.name), str(suffix))], start,
                                knots, rows=rows, model=model, suffix=suffix)
            elif _is_sbml_path(model):
                _require_species_only_state(model, who)
                for suffix, exp_data in by_suffix.items():
                    action, _mutant = cls._resolve_sbml_action(None, model, suffix)
                    cls._require_simple_time_course(None, model, action, suffix, who=who)
                    _check_grid(exp_data, labels[(str(model.name), str(suffix))], 0.0, knots,
                                rows=_sbml_rows(action), model=model, suffix=suffix)
            else:
                cls._require_carryable_state(None, model, who=who)

    # --- reporting --------------------------------------------------------- #
    def _best_homotopy(self):
        """The start whose ladder produced this run's best certified fit, or ``None``."""
        finished = [h for h in self.homotopies if h.best is not None]
        if not finished:
            return None
        return min(finished, key=lambda h: h.best_score)

    def best_stage_trace(self):
        """The stage trace of the start that produced the run's best certified fit.

        The single most informative artifact a homotopy produces -- it shows whether the
        coarsening is converting the segmented stages, which is the mechanism the method
        rests on. ``None`` before any start has run.
        """
        homotopy = self._best_homotopy()
        return None if homotopy is None else homotopy.trace()

    def _emit_continuity_defects(self):
        """Write ``Results/continuity_defects.txt``: how nearly the transcription that
        produced the reported fit joined up, per knot.

        The issue asks a multiple-shooting run to "report scaled continuity defects", and
        the plural is the point. The aggregate norm says how far from continuous the run
        ended; this says *which knot* did not close and *in which state* -- which is the
        difference between a fit whose one unobserved species drifts at a single knot and
        one whose whole transcription never converged.

        The numbers are **scaled** (ADR-0109): each defect is divided by its state's own
        magnitude, so one number means the same thing across states spanning orders of
        magnitude, and the norm is comparable across models. The row this describes is the
        run's best *certified* iterate -- the reported fit -- so the file pairs with
        ``sorted_params_final.txt`` rather than describing some other point.

        The unsegmented rung of a ladder has no constraints, and that is where a converged
        run usually finishes; the file says so rather than being absent, because "no
        constraints at the reported fit" and "this run never wrote a report" are different
        facts. Every failure is logged and swallowed: the run has completed, and a report
        must never abort it.
        """
        homotopy = self._best_homotopy()
        if homotopy is None:
            return
        best = homotopy.best
        lines = [
            '# Scaled continuity defects at the best certified iterate (job_type = ms).',
            '# A continuity defect is c_j = Phi_j(z_j, theta) - z_{j+1}, the gap between the',
            '#   state a segment integrates to and the state the next segment starts from,',
            '#   divided by that state\'s own magnitude. Scaling is what makes one number',
            '#   mean one thing across states of different size (ADR-0109), so the norms',
            '#   below are dimensionless and comparable across models.',
            '# The iterate described here is the fit reported in sorted_params_final.txt:',
            '#   its objective is an ordinary single-shoot reconstruction, and these defects',
            '#   say how nearly the transcription it came from joined up.',
            'stage\t%s' % best.stage,
            'outer_iteration\t%i' % best.iteration,
            'certified_objective\t%.10g' % best.certificate.objective,
            'n_constraints\t%i' % best.n_constraints,
            'scaled_defect_norm_inf\t%.10g' % best.defect_norm,
            'scaled_defect_rms\t%.10g' % best.defect_rms,
        ]
        if not best.n_constraints:
            lines.append('# This iterate came from the unsegmented rung (m = 1), which has no')
            lines.append('#   knots and therefore no continuity constraints to violate.')
        else:
            lines.append('# The %i largest of %i, worst first.'
                         % (min(len(best.worst_defects), best.n_constraints),
                            best.n_constraints))
            lines.append('# knot\tstate\tscaled_defect')
            for name, value in best.worst_defects:
                knot, _, state = name.partition('::')
                lines.append('%s\t%s\t%.10g' % (knot, state or '-', value))
        path = str(Path(self.res_dir) / 'continuity_defects.txt')
        try:
            Path(self.res_dir).mkdir(parents=True, exist_ok=True)
            with open(path, 'w') as f:
                f.write('\n'.join(lines) + '\n')
        except Exception:
            logger.exception('Failed to write continuity_defects.txt')
            return
        logger.info('Wrote scaled continuity defects %s' % path)
        report = best.defect_report()
        print1('Scaled continuity defect at the best certified fit (%s): norm %.3g, rms %.3g'
               % (best.stage, best.defect_norm, best.defect_rms))
        if report:
            print1('  worst knot(s): %s' % report)

    def start_run(self):
        raise PybnfError('job_type = ms drives its own search and does not use the '
                         'propose/score loop. This is an internal wiring error.')

    def got_result(self, res):
        del res
        raise PybnfError('job_type = ms drives its own search and does not use the '
                         'propose/score loop. This is an internal wiring error.')


def _net_start_time(model, sim_params, suffix):
    """A scored ``.net`` ``simulate()``'s ``t_start``, read as the ordinary path reads it
    (``continue=>1`` is refused before this is asked), else 0. Where its run starts is its
    first row (:func:`_net_start_and_rows`)."""
    from ...bngsim_model.expressions import _eval_numeric
    if 't_start' not in sim_params:
        return 0.0
    try:
        start = float(_eval_numeric(str(sim_params['t_start'])))
    except Exception as exc:
        raise PybnfError(
            "Model %s: the simulate action scored as '%s' sets t_start=>%s, which does not "
            "evaluate to a number: %s" % (getattr(model, 'name', '?'), suffix,
                                         sim_params['t_start'], getattr(exc, 'message', exc))
        ) from exc
    if not np.isfinite(start):
        raise PybnfError("Model %s: the simulate action scored as '%s' sets t_start=>%s, "
                         "which is not finite." % (getattr(model, 'name', '?'), suffix,
                                                    sim_params['t_start']))
    return start


def _start_stop_reason(result):
    """Why one start's ladder stopped, for ``multistart_summary.txt``: the ladder's own
    reason when it stopped early, and otherwise how its last stage ended -- "completed" alone
    says only that every stage ran, which a last stage that stalled short of its tolerance
    did too."""
    if result.stop_reason != 'completed' or not result.stages:
        return result.stop_reason
    return 'completed, last stage %s' % result.last_stage()


def _require_species_only_state(model, who):
    """Refuse an SBML/Antimony model whose ODE state holds more than its species, or that
    has events: a knot carries the species alone (see
    :meth:`MultipleShootingAlgorithm._require_carryable_state`)."""
    others, events = model.state_beyond_species()
    if not others and not events:
        return
    parts = []
    if others:
        parts.append('its ODE state also holds %s, which a segment restarted at a knot would '
                     'start from its initial value' % ', '.join(
                         "'%s' (driven by %s)" % (name, how.replace('_', ' '))
                         for name, how in others))
    if events:
        parts.append('it has %i event(s), whose trigger state and assignments a knot does not '
                     'carry' % events)
    raise PybnfError(
        "Multiple shooting (%s) restarts each segment from the model's species alone, and "
        "model '%s' cannot be restarted that way: %s. The segmented rungs would fit a model "
        "nobody wrote." % (who, getattr(model, 'name', '?'), '; and '.join(parts)),
        hint='Fit with %s, which integrates the whole time course.' % _alternative(who))


def _evaluated(result):
    """Whether any rung of a start's ladder evaluated the fit at some point: an iterate whose
    augmented model was finite. An iterate recorded where it was not carries an infinite
    optimality (:meth:`~pybnf.transcription.outer.AugmentedLagrangian._certify_unusable`)."""
    return any(np.isfinite(iterate.optimality)
               for stage in result.stages for iterate in stage.outer.iterates)


def _experiment_labels(keys):
    """``{(model name, suffix): label}``: the name each experiment's knots are given
    (``'<label>@<fraction>'``).

    The suffix alone, as the results name an experiment, unless two models score an
    experiment under the same suffix: both are then qualified by their model
    (``'<model>.<suffix>'``). Named by the suffix alone, two models' knots collided in one
    layout and the run ended on an internal error that ``job_type = gntr`` does not meet.
    """
    keys = list(keys)
    owners = {}
    for model_name, suffix in keys:
        owners.setdefault(str(suffix), []).append(str(model_name))
    labels = {}
    for model_name, suffix in keys:
        suffix = str(suffix)
        label = suffix if len(owners[suffix]) == 1 else '%s.%s' % (model_name, suffix)
        if KNOT in label:
            raise PybnfError(
                "Multiple shooting names each knot '<experiment>%s<fraction>', and "
                "experiment '%s' already contains %r." % (KNOT, label, KNOT))
        labels[(str(model_name), suffix)] = label
    named = {}
    for key, label in labels.items():
        named.setdefault(label, []).append(key)
    clashes = {label: found for label, found in named.items() if len(found) > 1}
    if clashes:
        raise PybnfError(
            'Multiple shooting names each experiment\'s knots after it, and %s.'
            % '; '.join("%s all read as '%s'" % (
                ' and '.join("experiment '%s' of model '%s'" % (s, m) for m, s in found),
                label) for label, found in sorted(clashes.items())),
            hint='Rename a model or an experiment so the names differ.')
    return labels


def _net_start_and_rows(model, sim_params, suffix):
    """``(start, rows)`` of a scored ``.net`` ``simulate()``: where the bngsim bridge starts
    integrating it, and the times of the rows it writes (:func:`_net_rows`).

    The start is the first row. On a step grid that is the action's ``t_start`` as read
    (:func:`_net_start_time`). On a ``sample_times`` grid it is ``t_start`` to 15 significant
    digits, where BNG2.pl hands it to run_network and the bridge starts its run
    (:func:`~pybnf.bngsim_model.grid.sample_time_rows`). Segment 0 started at the unrounded
    ``t_start`` instead, a rounding error off the first row: for ``t_start=>1/3`` a datum at
    the start was refused as outside the horizon, and for ``t_start=>8/9`` segment 0 had an
    output a rounding error after its start, which the integrator refused at every point."""
    rows = _net_rows(model, sim_params, _net_start_time(model, sim_params, suffix))
    return float(rows[0]), rows


def _net_rows(model, sim_params, start):
    """The times of the rows a scored ``.net`` ``simulate()`` writes, as the bngsim bridge
    computes them (``_run_prepared_simulate``): the grid
    :func:`~pybnf.bngsim_model.grid.simulate_output_grid` gives, its values read as BNGL
    arithmetic as the bridge reads them, from ``start``. Its ``sample_times`` rows, or
    ``n_steps`` equal steps to ``t_end`` (bngsim's ``n_points = n_steps + 1``).
    ``continue=>1`` is refused before this is asked."""
    from ...bngsim_model.expressions import _eval_numeric
    from ...bngsim_model.grid import describe_action, simulate_output_grid
    sample_times, t_end, n_steps = simulate_output_grid(
        sim_params, describe_action(getattr(model, 'name', '?'), sim_params), 'ode',
        t_start=start, evaluate=lambda value: _eval_numeric(str(value)))
    if sample_times is not None:
        return np.asarray(sample_times, dtype=float)
    return np.linspace(float(start), float(t_end), int(n_steps) + 1)


def _sbml_rows(action):
    """The times of the rows a scored SBML/Antimony ``time_course`` writes, as the bngsim SBML
    path computes them (``BngsimSbmlModel._run_simulation``): its data-derived points when it
    has them, else ``stepnumber`` equal steps from 0 to ``time``. A nonzero ``t_start`` is
    refused on this path before this is asked (#884)."""
    points = getattr(action, 'explicit_points', None)
    if points is not None:
        return np.asarray(points, dtype=float)
    return np.linspace(0.0, float(action.time), int(action.stepnumber) + 1)


def _at_matched_rows(exp_data, rows, model, suffix):
    """``exp_data`` with each datum's time replaced by the time of the simulated row the
    objective scores it against.

    The rule is the objective's (``SummationObjective._sim_row_for``): the nearest row within
    numpy's relative tolerance (:func:`~pybnf.objective.matching_row`), and the last row for a
    datum at ``t = inf`` (a steady state, ADR-0086). Multiple shooting simulates each segment
    at its data's times, and used to take them as the file writes them, so how many digits a
    time was written with decided whether ms could fit a job every other fit type fits: a
    first datum typed ``0.333333`` for ``t_start=>1/3`` lay outside the horizon, and one a
    rounding error after the start left segment 0 an output step the integrator refused. A
    datum no row matches is refused here, naming it, as the objective would refuse it.

    The copy shares everything else (bootstrap weights, the per-measurement table) with
    ``exp_data``, which is left as it is."""
    from ...objective import matching_row
    rows = np.asarray(rows, dtype=float).reshape(-1)
    arr = np.array(exp_data.data, dtype=float, copy=True)
    col = exp_data.cols[exp_data.indvar]
    missing = []
    for i, time in enumerate(arr[:, col]):
        if np.isposinf(time):
            arr[i, col] = rows[-1]
            continue
        row = matching_row(rows, time)
        if row is None:
            missing.append(float(time))
        else:
            arr[i, col] = rows[row]
    if missing:
        name, listed = getattr(model, 'name', '?'), ', '.join('%.15g' % t for t in missing)
        raise PybnfError(
            'Model %s, simulate action with suffix "%s": the data has %s = %s, where the '
            'action writes no row' % (name, suffix, exp_data.indvar, listed),
            'Model %s, simulate action with suffix "%s" writes rows at %s = %s. Its data has '
            '%s = %s, which no row matches, so no fit type can score it. Give the action an '
            'output time there, or remove the data.'
            % (name, suffix, exp_data.indvar, _rows_text(rows), exp_data.indvar, listed))
    out = copy.copy(exp_data)
    # The array is set past the property: its setter notifies the original's observers.
    out._observers = []
    out._data = arr
    return out


def _rows_text(rows):
    """``rows`` for a message: all of a short list, the ends of a long one."""
    rows = [float(t) for t in rows]
    if len(rows) <= 8:
        return ', '.join('%.15g' % t for t in rows)
    return '%s, ..., %s (%i rows)' % (', '.join('%.15g' % t for t in rows[:3]),
                                      '%.15g' % rows[-1], len(rows))


def _check_grid(exp_data, label, start, knots, rows=None, model=None, suffix=None):
    """Refuse an experiment multiple shooting cannot cut, by building, from the times and start
    the run uses (:class:`~pybnf.shooting.problem.ShootingExperiment`), the grids it would.

    With the scored action's ``rows``, each datum is first put at the row it is scored against
    (:func:`_at_matched_rows`), as :meth:`MultipleShootingAlgorithm._build_specs` puts it,
    which refuses a datum no row matches. Then the one-segment grid, which every rung's grid
    checks first: a time that is not finite, and a horizon that does not end after its start
    (an experiment measured only at its start time), are refused at every segment count.
    Then the grid the finest rung would use with explicit ``ms_knots``, which must lie
    strictly inside the horizon. Each under the experiment's knot name
    (:func:`_experiment_labels`, which says which model's when two share a suffix)."""
    if rows is not None:
        exp_data = _at_matched_rows(exp_data, rows, model, suffix)
    times = np.asarray(exp_data.data, dtype=float)[:, exp_data.cols[exp_data.indvar]]
    SegmentGrid(times, 1, label=str(label), start=start)
    if knots:
        SegmentGrid(times, len(knots) + 1, label=str(label), start=start, placement=EXPLICIT,
                    knots=knots)


def _model_as_written(model):
    """The empty ``MutationSet`` a segment of the wildtype runs under: the model's own (the
    SBML backends list it among their mutants), or a fresh one."""
    from ...pset import MutationSet
    for mutant in getattr(model, 'mutants', []) or []:
        if getattr(mutant, 'suffix', '') == '' and not list(mutant.mutations or ()):
            return mutant
    return MutationSet()
