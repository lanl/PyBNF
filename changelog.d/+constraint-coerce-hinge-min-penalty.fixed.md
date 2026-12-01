- **Coercing a probit or logit constraint to `qualitative_loss = hinge` no longer crashes
  with `TypeError` when the constraint is violated.** `Constraint.coerce_penalty_model('hinge')`
  switched `penalty_model` to `'static'` while leaving `min_penalty` as `None`, causing
  `max(self.min_penalty, penalty)` and `_static_penalty_gradient` to raise `TypeError`.
  Coercion to `'hinge'` now initializes `min_penalty` to `0.0`.
