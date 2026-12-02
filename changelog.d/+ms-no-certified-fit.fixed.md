- **A `job_type = ms` run that certified no fit ended with "Fitting complete".** A failed
  segment is scored as a failed point, so a model whose forward sensitivities fail at every
  point (a rate law such as `k L^0.5` at `L = 0`, whose derivative is infinite) left the run
  with no fit, exit status 0, and the simulator's message dropped. The run now ends with an
  error that names each start's outcome and the simulator's last failure, as
  `job_type = gntr` does.
