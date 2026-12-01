- **A gradient fit of a network-free model ended in "an unknown error".** `job_type = gntr`,
  `trf` or `lbfgs` on a model simulated with NFsim or RuleMonkey, which has no forward
  sensitivities, failed with an `AttributeError`; as a `refine_method`, after the whole
  search. It is now refused by name when the fit sets its models up, before any search, as is
  a gradient refiner given a model `bngl_backend = auto` sent to BNG2.pl.
