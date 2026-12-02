- **`qualitative_loss` coercion now preserves valid hinge defaults and refuses unsupported
  static-only clauses.** Coercing a probit or logit constraint to `qualitative_loss = hinge`
  left `min_penalty` as `None`, causing a `TypeError` when violated; it now initializes
  `min_penalty` to `0.0`. Coercing a static constraint that carries `altpenalty` or a nonzero
  `min` penalty to `logit` or `probit` is now refused at load time instead of silently
  dropping those clauses.
