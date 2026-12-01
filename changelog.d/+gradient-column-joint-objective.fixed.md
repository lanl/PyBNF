- **A gradient fit with `profile_objective = kl` or `wasserstein` ended with "an unknown
  error" at its first gradient.** A column-joint objective has no per-point residual to
  differentiate. `trf`, `lbfgs`, `gntr`, `ms`, `profile_likelihood` and `design` now refuse
  it as the configuration loads, naming the objective, as a job type or a `refine_method`.
