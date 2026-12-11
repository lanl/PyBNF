"""The Beta prior family (ADR-0010; ADR-0057, #438 item 1).

A two-parameter family with finite support ``[0, 1]`` -- the canonical prior for a **fraction**
or **probability** (a binding saturation, a branching ratio, a Hill cooperativity normalized to
[0,1]). Its config values ``alpha``/``beta`` are the two shape parameters ->
``scipy.stats.beta(a=alpha, b=beta)``: ``alpha == beta == 1`` is uniform on [0,1], larger values
concentrate the mass.

Unlike :class:`Uniform`, Beta is **not** a box whose bounds are its config values, so
``has_bounded_support`` stays ``False`` -- its ``p1``/``p2`` are shapes, not the support, and it
samples from its own density rather than a latin-hypercube box. Its support floor is 0
(``support_lo_u``) and its ceiling is 1 (``support_hi_u``), so a truncation is measured against
both (ADR-0047); truncating to a sub-interval of [0,1] via finite ``lower``/``upper`` works
through the family-agnostic :class:`TruncatedPrior`. The ``[0, 1]`` interval is also the
reflecting box every beta parameter carries, declared bounds or not: above 1 and below 0 the
density is exactly 0, so there is nothing there for a fit to find (#711).
"""

from scipy import stats

from ..registry import register_prior_family
from .base import FrozenPrior, require_positive


@register_prior_family('beta')
class Beta(FrozenPrior):
    has_bounded_support = False
    support_lo_u = 0.0   # support [0, 1]: a one-sided truncation floors at 0 (ADR-0047)
    support_hi_u = 1.0   # ... and caps at 1, the only family in the catalog that does (#711)
    field_names = ('alpha', 'beta')

    def __init__(self, alpha, beta):
        require_positive('beta', 'alpha', alpha)
        require_positive('beta', 'beta', beta)
        self.alpha = alpha
        self.beta = beta
        self.frozen = stats.beta(a=alpha, b=beta)

    @classmethod
    def build(cls, p1, p2, scale, p3=None):
        """Build from config ``(alpha, beta)`` -- given in-scale, untransformed."""
        return cls(alpha=p1, beta=p2)

    def logpdf_jax(self, u):
        """The Beta log-density in JAX (ADR-0059), oracle-equal to the scipy
        ``frozen.logpdf`` on ``(0, 1)``:
        ``(alpha-1) log u + (beta-1) log(1-u) - betaln(alpha, beta)``. The bounded
        ``[0, 1]`` support uses the safe-``u`` double-``where`` -- evaluate at the
        in-support midpoint ``0.5`` outside, then mask -- so neither ``log u`` nor
        ``log(1-u)`` ever sees an out-of-support argument and ``jax.grad`` stays
        finite (``0``) outside (ADR-0059 item 4). The ``hmc`` sampler reparameterizes
        ``u = sigmoid(z)`` so the ``0``/``1`` boundaries are sampled divergence-free
        (ADR-0059 item 5)."""
        import jax.numpy as jnp
        from jax.scipy.special import betaln
        al, be = self.alpha, self.beta
        inside = (u > 0.0) & (u < 1.0)
        su = jnp.where(inside, u, 0.5)
        val = (al - 1.0) * jnp.log(su) + (be - 1.0) * jnp.log1p(-su) - betaln(al, be)
        return jnp.where(inside, val, -jnp.inf)
