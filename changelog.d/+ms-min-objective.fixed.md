- **`job_type = ms` ignored `min_objective`.** Every fit type on the shared run loop stops
  once a fit scores below it; multiple shooting drives its own search and ran every start to
  convergence instead. It now stops there too, within the start that reached it.
