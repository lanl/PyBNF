- **`job_type = ms` failed on two models that score an experiment under the same suffix.**
  Each experiment's knots were named after its suffix alone, so two models with a `tc`
  experiment collided and the run ended on an internal "Duplicate internal variable block
  name" error that `job_type = gntr` does not meet. A shared suffix is now qualified by its
  model (`model1.tc@1/2`), and a name that still collides is refused when the configuration
  loads, naming both experiments.
