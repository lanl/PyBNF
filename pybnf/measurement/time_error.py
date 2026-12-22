"""Measurement-time uncertainty: marginalize the latent sampling time out of the likelihood
(ADR-0112, issue #587).

A datum ``(t_k, ȳ_k)`` is normally scored at the single prediction ``y(t_k, θ)`` read off the
trajectory at its reported time. When the sampling time is itself uncertain, the latent time
``τ_k ~ p(τ | t_k)`` is integrated out, so the per-observation likelihood becomes

    z_k(θ) = ∫_{t_0}^{t_max}  p(ȳ_k | y(τ, θ))  p(τ | t_k)  dτ            (ADR-0112, Eq. 18)

and the objective is ``J(θ) = −Σ_k log z_k(θ) − log p(θ)``. This module implements the phase-1
(quadrature-over-the-stored-trajectory) engine and the ``time_error`` clause that selects it.

The three pieces mirror the noise surface (ADR-0011/0021/0058) one-for-one:

    noise surface (existing)            time-error surface (this module)
    --------------------------          --------------------------------
    NoiseModel  (family kernel)         TimeErrorPrior  (time-prior shape)
    SigmaSource (fit/fix_at/…)          TimeErrorSource (fit/fix_at)
    LikelihoodObjective                 MarginalizedTimeObjective
    _build_noise_spec                   build_time_error_spec

so the clause reuses the *density* every noise family already computes
(:meth:`pybnf.noise.base.NoiseModel.log_density`) as the integrand, and adds only the outer
one-dimensional integral. Nothing is added to the model file; the truncated-normal ``erf``
normalizer lives here in Python, never in the model language (ADR-0112 "the quadrature engine").

Phase-1 scope (ADR-0112 "ship the quadrature engine first"): a **whole-fit** ``time_error``
clause; a noise scale that is **constant / free / a data column** (``fix_at`` / ``fit`` /
``read_exp_file`` -- σ does not vary with the latent time τ). A **per-observable** time prior, a
**prediction-dependent σ** (``relative`` / ``formula`` / ``prediction_formula``, whose σ would
vary across the integration window), and a **count family** integrand are deferred to follow-ups
and refused at build.

Phase 2 (ADR-0113, issue #588) adds the gradient ``dz_k/dθ`` -- lifting the phase-1 gradient
refusal for ``lbfgs`` / ``gntr`` -- **without** augmenting the ODE. The paper (Vanhoefer et al.)
augments the model with a state ``z_k`` only because its solver (AMICI/CVODES) returns
sensitivities of ODE *states* alone; PyBNF's forward-sensitivity engine (#447) already delivers
``∂y(τ)/∂θ`` at every stored grid node, so ``dz_k/dθ`` is a Python quadrature over the same nodes
this module already integrates. See :meth:`MarginalizedTimeObjective.marginal_gradient` (the
per-experiment gradient) and :func:`pybnf.gradient.marginal_time.assemble_marginal_time_gradient`
(the assembler that routes it into the ``lbfgs`` / ``gntr`` step).

Storage / dispatch. The clause is parsed by ``parse.py`` onto the ``noise_model`` line and
stored under its own ``('time_error', observable)`` structural key -- the ``cumulative`` pattern,
so the ``(family, fields, location)`` noise tuple is untouched. ``config.py``'s ``_load_obj_func``
detects the key, edition-gates it, and (unless ``σ_t`` is a fixed 0 -- the standard-likelihood
limit, kept as an ordinary :class:`~pybnf.objective.LikelihoodObjective`) swaps the built
per-point objective for a :class:`MarginalizedTimeObjective` via :func:`build_time_error_objective`.
"""

from abc import ABC, abstractmethod

import numpy as np

from ..printing import PybnfError
from ..objective import LikelihoodObjective, SummationObjective

#: ``np.trapz`` was renamed ``np.trapezoid`` in numpy 2.0; support both (the gradient quadrature).
_trapz = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz


# ============================================================================================
# The time prior  p(τ | t_k)  -- a small family, abstract on its 2nd member (ADR-0011 bar)
# ============================================================================================

class TimeErrorPrior(ABC):
    """A distribution over the latent sampling time ``τ`` given the reported time ``t_k``,
    truncated to the marginal's support ``[t_0, t_max]`` (ADR-0112, Eq. 15).

    Distinct from a :class:`pybnf.priors.base.Prior`: this is an *integration kernel* evaluated
    at data-driven centres ``t_k`` over a grid of ``τ`` values, never sampled as a search
    coordinate. Two operations are required -- the density over a grid and the truncation
    normalizer -- and every messy special function (the truncated-normal ``erf``) stays here in
    Python, out of the model language.
    """

    #: The clause literal that selects this member (``time_error = <name>``).
    name = None

    @abstractmethod
    def unnormalized_density(self, tau_grid, t_k, sigma_t):
        """The prior's *un-normalized* density ``∝ p(τ | t_k)`` evaluated on ``tau_grid``
        (a 1-D array of quadrature nodes). The normalizer (which folds the ``[t_0, t_max]``
        truncation) is applied separately by :meth:`log_normalizer`, keeping the integrand in the
        kernel-times-normalizer form both the value and its σ_t gradient (phase 2) accumulate.
        """

    @abstractmethod
    def log_normalizer(self, t_k, sigma_t, t0, tmax):
        """``log`` of the constant that turns :meth:`unnormalized_density` into a proper density
        over ``[t_0, t_max]``. For the truncated normal this is where ``erf`` (via
        ``scipy.stats.norm.cdf``) enters, in Python -- never in the model."""

    def d_density_d_sigma_t(self, tau_grid, t_k, sigma_t, t0, tmax):
        """``∂ p(τ | t_k) / ∂ σ_t`` over ``tau_grid`` -- the *normalized* time prior's
        derivative w.r.t. its scale, the term the phase-2 gradient (ADR-0113) needs for a datum
        whose ``sigma_t`` is estimated (``sigma_t = fit``).

        Unlike :meth:`unnormalized_density` (which factors the ``σ_t``-dependent normalizer out
        so the same kernel can feed a phase-2 augmented ODE), this returns the derivative of the
        *whole* density ``p = unnormalized_density · exp(log_normalizer)``, so the truncation's
        own ``σ_t``-dependence (the ``erf`` normalizer, differentiated in Python) is included.
        Only a member whose scale is a smooth parameter of a fixed-support density overrides it;
        the base refuses, so a family whose ``σ_t`` moves the support edges (``uniform``) is a
        gradient-free-only ``sigma_t = fit`` -- caught at build under a gradient ``job_type``."""
        from ..gradient.errors import GradientNotSupported
        raise GradientNotSupported(
            "time_error family '%s' has no analytic ∂p/∂σ_t, so an *estimated* timing scale "
            "(sigma_t = fit) under it cannot be fit by a gradient method (ADR-0113). Hold the "
            "scale (sigma_t = fix_at <w>), use time_error = truncated_normal, or a gradient-free "
            "job_type." % (self.name,))


class TruncatedNormalTimeError(TimeErrorPrior):
    """The paper's default (Eq. 25): ``τ ~ N(t_k, σ_t²)`` truncated to ``[t_0, t_max]``."""

    name = 'truncated_normal'

    def unnormalized_density(self, tau_grid, t_k, sigma_t):
        # Gaussian kernel centred at t_k; the 1/(√(2π) σ_t Z_k) constant is in log_normalizer.
        z = (np.asarray(tau_grid, dtype=float) - t_k) / sigma_t
        return np.exp(-0.5 * z * z)

    def log_normalizer(self, t_k, sigma_t, t0, tmax):
        from scipy.stats import norm
        # 1/(√(2π) σ_t) · 1/(Φ((tmax−t_k)/σ_t) − Φ((t0−t_k)/σ_t)) ; return its log.
        z = norm.cdf((tmax - t_k) / sigma_t) - norm.cdf((t0 - t_k) / sigma_t)
        if z <= 0.0:
            # The reported time's window carries no mass inside the support -- an ill-posed
            # datum, refused rather than divided by zero (ADR-0112 "the refusals").
            raise PybnfError(
                f'time_error: truncated-normal support is empty for t_k={t_k}, sigma_t={sigma_t}',
                'The truncation interval [t_0, t_max] contains no probability mass for this '
                'measurement. Widen the support or check the reported time.')
        return -0.5 * np.log(2.0 * np.pi) - np.log(sigma_t) - np.log(z)

    def d_density_d_sigma_t(self, tau_grid, t_k, sigma_t, t0, tmax):
        """``∂ p(τ | t_k) / ∂ σ_t`` for the truncated normal (ADR-0113). With the kernel
        ``g(τ) = exp(−½ z²)``, ``z = (τ−t_k)/σ_t``, and the normalizer ``C = exp(log_normalizer)
        = 1/(√(2π) σ_t Z)``, ``Z = Φ(a) − Φ(b)``, ``a = (tmax−t_k)/σ_t``, ``b = (t0−t_k)/σ_t``:

            ∂g/∂σ_t     = g · z²/σ_t                              (∂(−½z²)/∂σ_t = z²/σ_t)
            ∂log C/∂σ_t = −1/σ_t − (∂Z/∂σ_t)/Z
            ∂Z/∂σ_t     = −(1/σ_t²)·[ φ(a)(tmax−t_k) − φ(b)(t0−t_k) ]
            ∂p/∂σ_t     = C·[ ∂g/∂σ_t + g·∂log C/∂σ_t ]

        ``φ`` is the standard-normal pdf; every special function stays in Python (ADR-0112). Fully
        vectorized in ``τ`` -- one call over the whole quadrature grid, like the density itself."""
        from scipy.stats import norm
        tau = np.asarray(tau_grid, dtype=float)
        g = self.unnormalized_density(tau, t_k, sigma_t)          # exp(−½ z²)
        log_c = self.log_normalizer(t_k, sigma_t, t0, tmax)       # raises if support is empty
        c = np.exp(log_c)
        z = (tau - t_k) / sigma_t
        a, b = (tmax - t_k) / sigma_t, (t0 - t_k) / sigma_t
        big_z = norm.cdf(a) - norm.cdf(b)                          # > 0 (log_normalizer checked)
        dZ_dsigma = -(norm.pdf(a) * (tmax - t_k) - norm.pdf(b) * (t0 - t_k)) / sigma_t ** 2
        dlogc_dsigma = -1.0 / sigma_t - dZ_dsigma / big_z
        dg_dsigma = g * z ** 2 / sigma_t
        return c * (dg_dsigma + g * dlogc_dsigma)


class UniformTimeError(TimeErrorPrior):
    """A flat timing-error window ``τ ~ U(t_k − w, t_k + w)`` (``σ_t`` read as the half-width
    ``w``), clipped to ``[t_0, t_max]`` -- the second member, for a bounded-but-unknown error."""

    name = 'uniform'

    def unnormalized_density(self, tau_grid, t_k, sigma_t):
        tau = np.asarray(tau_grid, dtype=float)
        return ((tau >= t_k - sigma_t) & (tau <= t_k + sigma_t)).astype(float)

    def log_normalizer(self, t_k, sigma_t, t0, tmax):
        lo, hi = max(t0, t_k - sigma_t), min(tmax, t_k + sigma_t)
        if hi <= lo:
            raise PybnfError(
                f'time_error: uniform window is empty for t_k={t_k}, half-width={sigma_t}',
                'The window [t_k−w, t_k+w] does not intersect [t_0, t_max].')
        return -np.log(hi - lo)


#: ``time_error = <token>`` -> its TimeErrorPrior. Two members clear the ADR-0011 "abstract on
#: the 2nd member" bar; a third (e.g. a log-normal delay) is a one-line addition.
_TIME_ERROR_PRIORS = {
    TruncatedNormalTimeError.name: TruncatedNormalTimeError,
    UniformTimeError.name: UniformTimeError,
}


# ============================================================================================
# The σ_t source  -- fit/fix_at, paralleling SigmaSource but consumed by the time prior
# ============================================================================================

class TimeErrorSource(ABC):
    """Where ``σ_t`` comes from at evaluation time. Parallels
    :class:`pybnf.noise.source.SigmaSource`, but feeds the time prior, not a family's data_fit.
    Only the two search-relevant verbs are meaningful for a time-error scale: estimate it
    (``fit``) or hold it (``fix_at``). A data-column or prediction-dependent σ_t is not defined."""

    #: True iff this source is a searched free parameter (so `k` counts it, ADR-0112).
    estimated = False

    @abstractmethod
    def value(self, pset_values):
        """The scalar ``σ_t`` for the current parameter set (``{name: value}``)."""

    def required_free_param(self):
        """The free-parameter name this source reads, or ``None`` (a fixed source)."""
        return None


class FixedTimeError(TimeErrorSource):
    """``sigma_t = fix_at <number>``. ``fix_at 0`` is the standard likelihood: the dispatch in
    :func:`build_time_error_objective` short-circuits it back to the plain per-point objective."""

    def __init__(self, value):
        self._value = float(value)

    @property
    def is_zero(self):
        return self._value == 0.0

    def value(self, pset_values):
        return self._value


class FreeParameterTimeError(TimeErrorSource):
    """``sigma_t = fit <param__FREE>``. One extra search dimension -- not ``n_t`` -- read from
    the PSet by name, exactly like a :class:`FreeParameterSigma` (ADR-0112 "sigma_t is a new
    measurement parameter")."""

    estimated = True
    is_zero = False

    def __init__(self, param_name):
        self.param_name = param_name

    def required_free_param(self):
        return self.param_name

    def value(self, pset_values):
        return float(pset_values[self.param_name])


def _build_time_error_source(verb, arg):
    """One ``sigma_t = <verb> [<arg>]`` field -> its TimeErrorSource. Only ``fit`` / ``fix_at``."""
    verb = verb.lower()
    if verb == 'fit':
        if arg is None:
            raise PybnfError('time_error: "sigma_t = fit" needs a parameter name',
                             'Use "sigma_t = fit st__FREE" to estimate the timing-error scale.')
        return FreeParameterTimeError(arg)
    if verb == 'fix_at':
        if arg is None:
            raise PybnfError('time_error: "sigma_t = fix_at" needs a number',
                             'Use "sigma_t = fix_at 0.5" to hold the timing-error scale.')
        return FixedTimeError(arg)
    raise PybnfError(f'time_error: unsupported sigma_t source "{verb}"',
                     'A timing-error scale is either estimated ("sigma_t = fit <param__FREE>") '
                     'or fixed ("sigma_t = fix_at <number>"); '
                     f'"{verb}" (a prediction- or data-dependent scale) is not defined for the '
                     'latent measurement time.')


# ============================================================================================
# The objective  -- integrate the datum over the trajectory, datum as a constant
# ============================================================================================

# The σ sources whose value does NOT depend on the (per-τ) prediction, so σ is one scalar over
# the whole integration window (ADR-0112 phase-1 scope). A prediction-dependent σ would make the
# integrand's scale vary with τ -- deferred, and refused when the configuration loads.
_TAU_INDEPENDENT_SIGMA = ('FreeParameterSigma', 'ConstantSigma', 'DataColumnSigma')


class MarginalizedTimeObjective(SummationObjective):
    """The marginal-time likelihood (ADR-0112): per datum, ``−log ∫ p(ȳ_k|y(τ)) p(τ|t_k) dτ``,
    integrated over the *whole* trajectory rather than scored at one matched row.

    Reuses the surrounding surface: it is a ``SummationObjective`` (so constraints, the base
    ``evaluate_multiple`` that sets ``_pset_values`` and applies the measurement layer, and the
    per-observable noise ``overrides`` all apply), and its integrand's observation-likelihood
    factor is ``NoiseModel.log_density`` -- the same density LOO/WAIC consume (ADR-0056). What
    differs from :class:`~pybnf.objective.LikelihoodObjective` is the per-datum loop: ``ȳ_k`` is a
    constant of the integrand and ``y(τ)`` is the full column, so ``_sim_row_for`` is not used.
    """

    #: The marginal per-observation contribution ``log z_k`` *is* a genuine normalized
    #: per-observation log-likelihood, so LOO/WAIC and information_criteria.txt work unchanged
    #: (ADR-0056, ADR-0112): ``evaluate_pointwise`` records ``log z_k`` per datum, and ``k``
    #: already counts an estimated ``σ_t`` (it is a declared free parameter, like a fitted σ).
    supports_pointwise_log_likelihood = True

    def __init__(self, ind_var_rounding=0, overrides=None, noise=None, sigma_source=None,
                 sigma_sources=None, time_prior=None, sigma_t_source=None, support=None):
        super().__init__(ind_var_rounding)
        # Reuse the LikelihoodObjective spec plumbing verbatim for the *noise* half.
        self.overrides = dict(overrides) if overrides else {}
        self.noise = noise
        self.sigma_source = sigma_source
        self._default_source_map = dict(sigma_sources) if sigma_sources is not None else None
        # The time half (this module's addition).
        self.time_prior = time_prior              # TimeErrorPrior
        self.sigma_t_source = sigma_t_source      # TimeErrorSource
        self.support = support                    # (t_0, t_max); None -> infer from the trajectory

    def evaluate(self, sim_data, exp_data, show_warnings=True, data_key=None):
        """Score one (sim, exp) experiment by the marginal-time likelihood.

        Mirrors :meth:`SummationObjective.evaluate`'s outer shape -- iterate exp rows, read the
        family/source per column -- but replaces the single-row prediction with the quadrature
        integral over the trajectory's time axis. Returns ``None`` (an unscoreable point) on a
        NaN/inf prediction or an empty integral, matching the base objective's contract.
        """
        indvar = min(exp_data.cols, key=exp_data.cols.get)          # column 0 = independent var (time)
        comparable = set(sim_data.cols) | set(self._per_measurement_models)
        compare_cols = set(exp_data.cols).intersection(comparable)
        # On every evaluation, as SummationObjective.evaluate does (#817, #1030).
        self._check_columns(exp_data.cols, compare_cols, comparable, indvar)
        compare_cols.discard(indvar)

        tau_grid = np.asarray(sim_data[indvar], dtype=float)        # quadrature nodes = the stored grid
        t0, tmax = self._resolve_support(tau_grid)
        pset_values = getattr(self, '_pset_values', {})
        sigma_t = self.sigma_t_source.value(pset_values)

        func_value = 0.0
        for rownum in range(exp_data.data.shape[0]):
            t_k = exp_data.data[rownum, 0]
            for col_name in compare_cols:
                y_bar = exp_data.data[rownum, exp_data.cols[col_name]]
                if np.isnan(y_bar):
                    continue
                noise_model, sources = self._spec_for(col_name)
                sigma, extra = self._resolve_noise_scalar(sources, noise_model, exp_data, rownum, col_name)
                y_traj = np.asarray(sim_data[col_name], dtype=float)    # the whole prediction column
                if np.any(np.isnan(y_traj)) or np.any(np.isinf(y_traj)):
                    return None
                log_z_k = self._log_marginal_contribution(
                    noise_model, y_traj, y_bar, sigma, extra, tau_grid, t_k, sigma_t, t0, tmax)
                if log_z_k is None or not np.isfinite(log_z_k):
                    return None
                func_value += (-log_z_k) * exp_data.weights[rownum, exp_data.cols[col_name]]
        return func_value

    # -- pointwise log-likelihood: log z_k per datum, for LOO/WAIC/IC (ADR-0056, ADR-0112) -----

    def evaluate_pointwise(self, sim_data_dict, exp_data_dict, pset):
        """The per-observation marginal log-likelihoods ``log z_k`` this fit assigns the data
        under ``pset`` -- the pointwise decomposition LOO/WAIC and information_criteria.txt
        consume (ADR-0056, ADR-0112).

        Returns ``(ids, values)``: ``ids`` the stable per-point labels
        (``model/suffix/observable@indvar=value``, the same format the per-point
        :class:`~pybnf.objective.LikelihoodObjective` emits), ``values`` the matching genuine,
        *unweighted* marginal per-observation log-likelihoods
        ``log ∫ p(ȳ_k | y(τ)) p(τ | t_k) dτ`` -- already normalized (the integrand is
        ``NoiseModel.log_density``), the honest density ``az.loo`` needs. Mirrors ``evaluate``'s
        per-evaluation setup (the ``{name: value}`` map a ``FreeParameterSigma`` /
        ``FreeParameterTimeError`` reads, and the measurement-model layer), so the densities are
        scored against exactly the data ``evaluate`` saw. The emitted point set is fixed by the
        *experimental* data (a NaN observation or one outside the family's observation domain is
        skipped -- both data-only conditions), so every recorded draw yields the same ids in the
        same order: the rectangular ``chain x draw x obs`` array the bridge needs."""
        self._pset_values = {p.name: p.value for p in pset}
        ids, values = [], []
        with np.errstate(all='ignore'):
            if self.measurement:
                self.measurement.apply(sim_data_dict, self._pset_values)
            sigma_t = self.sigma_t_source.value(self._pset_values)
            for model in sim_data_dict:
                for suffix in sim_data_dict[model]:
                    if suffix in exp_data_dict[model]:
                        self._pointwise_suffix(sim_data_dict[model][suffix],
                                               exp_data_dict[model][suffix],
                                               '%s/%s' % (model, suffix), sigma_t, ids, values)
        return ids, np.array(values, dtype=float)

    def _pointwise_suffix(self, sim_data, exp_data, prefix, sigma_t, ids, values):
        """Append ``(id, log z_k)`` for every scored point of one model/suffix -- the pointwise
        twin of :meth:`evaluate`'s loop. Columns are walked in sorted order so the obs axis is
        deterministic across draws; a NaN observation or one outside its family's
        ``observation_in_domain`` (#523) is skipped (both data-only). Unlike ``evaluate``, a
        draw-dependent NaN/inf in the *trajectory* is NOT a skip -- it would change the id set
        between draws -- so the point keeps its id and records whatever (possibly non-finite)
        value the integral yields; the recorder / IC consumer already handle a non-finite row."""
        indvar = min(exp_data.cols, key=exp_data.cols.get)
        comparable = set(sim_data.cols) | set(self._per_measurement_models)
        compare_cols = set(exp_data.cols).intersection(comparable)
        compare_cols.discard(indvar)
        tau_grid = np.asarray(sim_data[indvar], dtype=float)
        t0, tmax = self._resolve_support(tau_grid)
        for rownum in range(exp_data.data.shape[0]):
            t_k = exp_data.data[rownum, exp_data.cols[indvar]]
            for col_name in sorted(compare_cols):
                observation = exp_data.data[rownum, exp_data.cols[col_name]]
                if np.isnan(observation):
                    continue
                noise_model, sources = self._spec_for(col_name)
                if not noise_model.observation_in_domain(observation):
                    continue
                sigma, extra = self._resolve_noise_scalar(sources, noise_model, exp_data, rownum, col_name)
                y_traj = np.asarray(sim_data[col_name], dtype=float)
                log_z_k = self._log_marginal_contribution(
                    noise_model, y_traj, observation, sigma, extra, tau_grid, t_k, sigma_t, t0, tmax)
                values.append(log_z_k)
                ids.append('%s/%s@%s=%g' % (prefix, col_name, indvar, t_k))

    # -- the one-dimensional integral (ADR-0112, phase 1) --------------------------------------

    def _log_marginal_contribution(self, noise_model, y_traj, y_bar, sigma, extra,
                                   tau_grid, t_k, sigma_t, t0, tmax):
        """``log z_k = log ∫ exp(log_density(y(τ), ȳ_k, σ)) · p(τ|t_k) dτ`` over the grid.

        The integrand's observation factor is the family's genuine normalized density
        (:meth:`NoiseModel.log_density`); the time factor is the (un-normalized kernel) ×
        (Python normalizer). Everything is accumulated in log space for underflow safety.
        """
        # log p(ȳ_k | y(τ)) at every node -- one vectorized call over the whole trajectory
        # (log_density is numpy-vectorized in the prediction; a per-node Python loop would be
        # O(n_data x n_grid) scalar scipy calls per evaluation, the marginal's dominant cost).
        log_obs = np.asarray(noise_model.log_density(y_traj, y_bar, sigma, extra), dtype=float)
        kernel = self.time_prior.unnormalized_density(tau_grid, t_k, sigma_t)
        log_norm = self.time_prior.log_normalizer(t_k, sigma_t, t0, tmax)
        with np.errstate(divide='ignore'):
            log_integrand = log_obs + np.log(kernel) + log_norm     # −inf where kernel == 0
        return self._log_trapezoid(tau_grid, log_integrand)

    @staticmethod
    def _log_trapezoid(tau_grid, log_integrand):
        """``log ∫ exp(log_integrand) dτ`` by the trapezoidal rule, evaluated in log space
        (ADR-0112 phase-1 baseline).

        Per interval ``[τ_i, τ_{i+1}]`` the trapezoid contributes
        ``½ Δτ_i (e^{f_i} + e^{f_{i+1}})``; summed via ``logsumexp`` over the log of each
        interval's two-node contribution, so a node whose integrand underflowed (``−inf``,
        e.g. outside a uniform window) drops out cleanly rather than poisoning the sum. Returns
        ``-inf`` when the whole integrand underflowed (an unscoreable point; ``evaluate`` maps it
        to ``None``).
        """
        from scipy.special import logsumexp
        f = np.asarray(log_integrand, dtype=float)
        tau = np.asarray(tau_grid, dtype=float)
        if f.size < 2:
            return float('-inf')
        dtau = np.diff(tau)
        # log( ½ Δτ_i ) + log( e^{f_i} + e^{f_{i+1}} ), guarding a zero-width interval.
        with np.errstate(divide='ignore'):
            log_half_dt = np.log(0.5 * np.abs(dtau))
        pair = np.logaddexp(f[:-1], f[1:])                          # log(e^{f_i}+e^{f_{i+1}})
        terms = log_half_dt + pair
        finite = np.isfinite(terms)
        if not np.any(finite):
            return float('-inf')
        return float(logsumexp(terms[finite]))

    # -- phase-2 gradient: dz_k/dθ by sensitivity-chaining over the stored trajectory (ADR-0113) -

    #: True: this objective assembles its own scalar gradient (and, for ``gntr``, a per-datum-score
    #: Fisher) via :meth:`marginal_gradient`, so a gradient fit routes to
    #: :func:`pybnf.gradient.marginal_time.assemble_marginal_time_gradient` rather than the
    #: matched-row :func:`~pybnf.gradient.assembly.assemble_gaussian_gradient`. The marginal-time
    #: contribution ``−log z_k`` is never a sum of squares (it is the log of an integral), so it
    #: rides the **scalar** gradient path entirely -- ``least_squares_exact`` is always ``False``,
    #: exactly like the Laplace / count families (ADR-0113).
    marginalizes_time = True

    def marginal_gradient(self, sim_data, exp_data, raw_sens, index, n_param, include_fisher=False):
        """This experiment's native-space contribution to ``∇_θ (−Σ_k log z_k)`` -- the phase-2
        gradient (ADR-0113, issue #588), by quadrature over the *stored* trajectory and its
        *stored forward-sensitivity tensor* ``∂y(τ)/∂θ``.

        The paper (Vanhoefer et al.) augments the ODE with a state ``z_k`` because its solver
        (AMICI/CVODES) returns sensitivities of ODE *states* only; PyBNF's forward-sensitivity
        engine (#447) already delivers ``∂y(τ)/∂θ`` at every stored grid node, so ``dz_k/dθ`` is a
        Python quadrature over the same nodes phase 1 integrates -- no model augmentation. Because
        the trapezoid is a θ-independent *linear* functional of the integrand, the vector returned
        here is the **exact** derivative of :meth:`evaluate`'s quadrature value: the optimizer
        walks precisely the surface the objective reports.

        Per scored datum ``(t_k, ȳ_k)`` in column ``c``, with ``w(τ) = p(ȳ_k|y_c(τ)) p(τ|t_k)``
        the phase-1 integrand and ``z_k = ∫ w dτ``::

            ∂z_k/∂θ   = ∫ w · (∂log p(ȳ_k|y)/∂y) · (∂y_c(τ)/∂θ) dτ          # model parameters
                      + Σ_estimated-σ  (∫ w · ∂log p/∂σ dτ) · (∂σ/∂θ)        # a fit noise scale
                      + (∫ exp(log p(ȳ_k|y)) · ∂p(τ|t_k)/∂σ_t dτ) · e[σ_t]   # a fit timing scale
            ∂(−log z_k)/∂θ = −(1/z_k) ∂z_k/∂θ

        The observation factors reuse each family's own derivatives -- ``∂log p/∂y =
        −d_data_fit_d_prediction`` and ``∂log p/∂σ = −d_nll_d_noise_params`` (both already
        vectorized in the prediction, ADR-0056/#454) -- and the timing factor reuses the prior's
        ``∂p/∂σ_t`` (:meth:`TimeErrorPrior.d_density_d_sigma_t`, the erf normalizer differentiated
        in Python, never in the model). ``raw_sens(col, row) -> (n_param,)`` is the assembly's
        forward-sensitivity accessor; ``S = ∂y_c/∂θ`` is read once per column and reused across
        that column's data rows.

        Returns ``(grad, hessian)`` in **native** parameter space (the assembler applies the one
        ``dθ/du`` sampling transform, ADR-0029). ``hessian`` is ``None`` unless ``include_fisher``,
        else the per-datum-score outer product ``Σ_k w_k g_k g_kᵀ`` -- the empirical Fisher /
        Gauss-Newton curvature ``gntr`` consumes (PSD by construction). Returns ``None`` if a datum
        is unscoreable (``z_k`` underflowed), matching :meth:`evaluate`'s ``None`` contract."""
        indvar = min(exp_data.cols, key=exp_data.cols.get)
        comparable = set(sim_data.cols) | set(self._per_measurement_models)
        compare_cols = set(exp_data.cols).intersection(comparable)
        compare_cols.discard(indvar)
        tau_grid = np.asarray(sim_data[indvar], dtype=float)
        t0, tmax = self._resolve_support(tau_grid)
        pset_values = getattr(self, '_pset_values', {})
        sigma_t = self.sigma_t_source.value(pset_values)
        sigma_t_param = self.sigma_t_source.required_free_param()   # None, or the free-param name

        grad = np.zeros(n_param)
        hessian = np.zeros((n_param, n_param)) if include_fisher else None
        sens_cache = {}   # col_name -> (n_grid, n_param) ∂y_c(τ)/∂θ, reused across data rows

        for rownum in range(exp_data.data.shape[0]):
            t_k = exp_data.data[rownum, exp_data.cols[indvar]]
            for col_name in sorted(compare_cols):
                y_bar = exp_data.data[rownum, exp_data.cols[col_name]]
                if np.isnan(y_bar):
                    continue
                weight = exp_data.weights[rownum, exp_data.cols[col_name]]
                noise_model, sources = self._spec_for(col_name)
                sigma, extra = self._resolve_noise_scalar(sources, noise_model, exp_data, rownum, col_name)
                y_traj = np.asarray(sim_data[col_name], dtype=float)
                if np.any(np.isnan(y_traj)) or np.any(np.isinf(y_traj)):
                    return None

                # phase-1 integrand w(τ) = exp(log p(ȳ_k|y(τ))) · p(τ|t_k), in log space then linear
                log_obs = np.asarray(noise_model.log_density(y_traj, y_bar, sigma, extra), dtype=float)
                kernel = self.time_prior.unnormalized_density(tau_grid, t_k, sigma_t)
                log_norm = self.time_prior.log_normalizer(t_k, sigma_t, t0, tmax)
                with np.errstate(divide='ignore'):
                    log_integrand = log_obs + np.log(kernel) + log_norm
                log_z_k = self._log_trapezoid(tau_grid, log_integrand)
                if not np.isfinite(log_z_k):
                    return None                              # unscoreable datum (evaluate -> None)
                z_k = np.exp(log_z_k)
                w = np.exp(log_integrand)                    # the z_k integrand, >= 0

                dz = np.zeros(n_param)
                # (a) model parameters: ∂log p/∂y · ∂y_c(τ)/∂θ, integrated over the window.
                sens = sens_cache.get(col_name)
                if sens is None:
                    sens = np.array([raw_sens(col_name, row) for row in range(tau_grid.size)])
                    sens_cache[col_name] = sens
                dlogp_dy = -np.asarray(
                    noise_model.d_data_fit_d_prediction(y_traj, y_bar, sigma, extra), dtype=float)
                dz += _trapz((w * dlogp_dy)[:, None] * sens, tau_grid, axis=0)

                # (b) an estimated noise scale (fit σ): ∂log p/∂σ · ∂σ/∂θ (σ is τ-independent here,
                #     so its chain factors out of the integral -- phase-1 admits only such σ).
                estimated = [n for n in noise_model.noise_params if sources[n].estimated]
                if estimated:
                    dnll = noise_model.d_nll_d_noise_params(y_traj, y_bar, sigma, extra)
                    for name in estimated:
                        dz_dsigma = float(_trapz(w * (-np.asarray(dnll[name], dtype=float)), tau_grid))
                        dz += dz_dsigma * np.asarray(sources[name].sigma_sensitivity(
                            self, None, None, exp_data, rownum, col_name, raw_sens, index), dtype=float)

                # (c) an estimated timing scale (fit σ_t): only the time prior carries σ_t; the
                #     observation factor exp(log p) does not, so ∂z_k/∂σ_t = ∫ exp(log p) ∂p/∂σ_t dτ.
                if sigma_t_param is not None:
                    dp_dsigmat = self.time_prior.d_density_d_sigma_t(tau_grid, t_k, sigma_t, t0, tmax)
                    dz[index[sigma_t_param]] += float(_trapz(np.exp(log_obs) * dp_dsigmat, tau_grid))

                g_k = -(1.0 / z_k) * dz                      # the per-datum score ∂(−log z_k)/∂θ
                grad += weight * g_k
                if include_fisher:
                    hessian += weight * np.outer(g_k, g_k)
        return grad, hessian

    # -- noise-scalar resolution: share the existing SigmaSource path --------------------------

    def _default_sources(self):
        """The class-default ``{param: SigmaSource}`` mapping (mirrors
        :meth:`LikelihoodObjective._default_sources`): the multi-parameter map if built that
        way, else the single ``sigma_source`` wrapped under the family's primary parameter."""
        if self._default_source_map is not None:
            return self._default_source_map
        if self.sigma_source is None:
            return {}
        return {self.noise.noise_params[0]: self.sigma_source}

    def _spec_for(self, col_name):
        """The ``(NoiseModel, {param: SigmaSource})`` for one observable -- its override or the
        class default (shape mirrors :meth:`LikelihoodObjective._spec_for`)."""
        return self.overrides.get(col_name, (self.noise, self._default_sources()))

    # Borrowed rather than inherited: this is a SummationObjective, whose _check_columns
    # rejects any .exp column absent from the simulation output, so a per-point noise
    # column (``obs_SD``, from ``sigma = read_exp_file _SD``) read as an unmatched
    # observable and every evaluation raised. LikelihoodObjective's version resolves the
    # noise sources through ``_spec_for``, which this class also defines with the same
    # shape, so it exempts the noise column for exactly the same reason (ADR-0021).
    _check_columns = LikelihoodObjective._check_columns

    def required_free_noise_params(self):
        """The free-parameter names this objective estimates -- the noise sources' (exactly as
        :meth:`LikelihoodObjective.required_free_noise_params`) PLUS the time-error scale's, so
        an estimated ``sigma_t`` (``sigma_t = fit st__FREE``) is recognized as a declared
        nuisance rather than flagged an orphan free parameter (ADR-0021, ADR-0112). Without the
        second half a marginalized fit that *estimates* the timing scale is refused at load."""
        names = set()
        specs = [self._default_sources(), *[sources for _f, sources in self.overrides.values()]]
        for sources in specs:
            for source in sources.values():
                names |= source.required_free_params()
        st = self.sigma_t_source.required_free_param()
        if st is not None:
            names.add(st)
        return names

    def refuse_unsupported_noise(self, col_name):
        """Refuse a noise model of ``col_name`` that the time integral cannot evaluate.

        The scale must be one number per datum, read from a source in ``_TAU_INDEPENDENT_SIGMA``.
        A count family's likelihood is written for one prediction, not for the whole column.
        """
        noise_model, sources = self._spec_for(col_name)
        if noise_model.scores_counts:
            raise PybnfError(
                f"time_error is not supported with the count noise model of '{col_name}'",
                f"'{col_name}' is scored with a count noise model (such as neg_bin), whose "
                f"likelihood time_error cannot integrate over the sampling time (#820).",
                hint="Remove 'time_error', or use a continuous noise model such as gaussian, "
                     "lognormal, laplace or student_t.")
        for name, source in sources.items():
            if type(source).__name__ not in _TAU_INDEPENDENT_SIGMA:
                raise PybnfError(
                    f"time_error does not support the noise scale '{name}' of '{col_name}'",
                    f"With time_error, the noise scale '{name}' of '{col_name}' must be a fixed "
                    f"value, a fitted parameter or a data column. A column_mean, relative, formula "
                    f"or prediction_formula scale is not supported (#820).",
                    hint=f"Set '{name}' with fix_at, fit or read_exp_file, or remove 'time_error'.")

    def _resolve_noise_scalar(self, sources, noise_model, exp_data, exp_row, col_name):
        """``(primary σ, {secondary: value})`` for one datum from its noise sources + the PSet,
        reusing each :class:`SigmaSource`'s own ``value`` (ADR-0112: share, do not reimplement).

        A τ-independent source (``fix_at`` / ``fit`` / ``read_exp_file``) yields one scalar over
        the whole window; the base ``evaluate_multiple`` already set ``self._pset_values`` for a
        ``FreeParameterSigma``, and a ``DataColumnSigma`` reads the datum's own ``_SD`` cell. Any
        other source is refused when the configuration loads (:meth:`refuse_unsupported_noise`),
        so it never reaches here; the guard below is the defensive backstop.
        """
        names = noise_model.noise_params
        resolved = {}
        for name in names:
            src = sources[name]
            if type(src).__name__ not in _TAU_INDEPENDENT_SIGMA:
                raise PybnfError(
                    f'time_error: noise scale "{name}" is prediction-dependent',
                    'A time_error marginalization needs a noise scale that does not vary with the '
                    'latent measurement time (fix_at / fit / read_exp_file). A relative / formula / '
                    'prediction_formula σ is deferred to a follow-up (ADR-0112).')
            # sim_data / sim_row are unused by every τ-independent source; pass None.
            resolved[name] = src.value(self, None, None, exp_data, exp_row, col_name)
        primary = resolved[names[0]]
        extra = {n: resolved[n] for n in names[1:]} or None
        return primary, extra

    def _resolve_support(self, tau_grid):
        """``(t_0, t_max)`` -- the declared support, else the trajectory's own span. The base
        model must be simulated over ``[t_0, t_max]`` (ADR-0112 "the grid is explicit")."""
        if self.support is not None:
            return self.support
        return float(np.min(tau_grid)), float(np.max(tau_grid))


# ============================================================================================
# The builders  -- one parsed clause -> the time spec, and the objective swap
# ============================================================================================

def build_time_error_spec(time_error_token, sigma_t_field):
    """``('truncated_normal', ('fit', 'st__FREE'))`` -> ``(TimeErrorPrior, TimeErrorSource)``.

    Parallels :func:`pybnf.objective._build_noise_spec` for the time half; the ploop layer has
    already enforced both-or-neither, so both arguments are present here.
    """
    token = time_error_token.lower()
    if token not in _TIME_ERROR_PRIORS:
        raise PybnfError(
            f'Unknown time_error family "{token}"',
            f'Valid time_error families are: {", ".join(sorted(_TIME_ERROR_PRIORS))}.')
    verb, arg = sigma_t_field
    return _TIME_ERROR_PRIORS[token](), _build_time_error_source(verb, arg)


def build_time_error_objective(base_obj, time_prior, sigma_t_source, support=None):
    """Swap a built per-point :class:`~pybnf.objective.LikelihoodObjective` for a
    :class:`MarginalizedTimeObjective` carrying the same noise spec plus the time prior/source
    (ADR-0112). Returns ``base_obj`` unchanged when ``σ_t`` is a fixed 0 -- the standard
    likelihood is the ``σ_t → 0`` limit, so the two are byte-identical there.

    The caller (``config.py._load_obj_func``) has already checked that ``base_obj`` is a
    per-point likelihood; the time half rides on top of its ``noise`` / ``sigma_source`` /
    ``overrides`` without disturbing them.
    """
    if isinstance(sigma_t_source, FixedTimeError) and sigma_t_source.is_zero:
        return base_obj
    if getattr(base_obj, '_cumulative_cols', None):
        cols = ', '.join(sorted(base_obj._cumulative_cols))
        raise PybnfError(
            'cumulative is not supported with time_error',
            f"The cumulative->incident prediction transform ({cols}) cannot be combined with "
            "time_error marginalization: MarginalizedTimeObjective integrates over the raw "
            "simulated trajectory and does not difference cumulative counts. Remove 'cumulative' "
            "or remove 'time_error'.")
    if getattr(base_obj, '_analytic_scale', None):
        raise PybnfError(
            'analytic scale is not supported with time_error',
            "Analytic per-series scaling ('normalization ... = scale') cannot be combined with "
            "time_error marginalization: MarginalizedTimeObjective does not profile a scale "
            "factor inside the time integral. Remove 'scale' (or declare a free scale parameter "
            "in an 'observable: ..., formula: c * ...' measurement model), or remove 'time_error'.")
    if getattr(base_obj, '_per_measurement_models', None):
        raise PybnfError(
            'a per-measurement observable formula is not supported with time_error',
            f"The measurement formula of {', '.join(sorted(base_obj._per_measurement_models))} "
            f"reads a per-measurement value, which MarginalizedTimeObjective would leave out: it "
            f"integrates each data point over the simulated column.")
    obj = MarginalizedTimeObjective(
        ind_var_rounding=base_obj.rounding,
        overrides=getattr(base_obj, 'overrides', None),
        noise=getattr(base_obj, 'noise', None),
        sigma_source=getattr(base_obj, 'sigma_source', None),
        sigma_sources=getattr(base_obj, '_default_source_map', None),
        time_prior=time_prior,
        sigma_t_source=sigma_t_source,
        support=support)
    # Carry over the observation-layer / structural attributes config sets on any objective
    # (ADR-0036 measurement layer). _cumulative_cols, _analytic_scale and _per_measurement_models
    # are refused above rather than copied, because MarginalizedTimeObjective does not go through
    # SummationObjective._prediction, which applies them (#820).
    for attr in ('measurement', 'constraints'):
        if hasattr(base_obj, attr):
            setattr(obj, attr, getattr(base_obj, attr))
    return obj
