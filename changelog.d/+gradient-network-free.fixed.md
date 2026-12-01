- **A gradient fit of a model it cannot differentiate failed late or with "an unknown
  error".** On a network-free model (NFsim, RuleMonkey) `gntr`, `trf` and `lbfgs` ended in an
  `AttributeError`, and a gradient `refine_method` failed only after the whole search, there
  and on a scored stochastic action (`method=>"ssa"`) or a model `bngl_backend = auto` sent to
  BNG2.pl. Each is now refused by name when the fit sets its models up, before any search.
