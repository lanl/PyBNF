- **`job_type = ms` and `refine_method = ms` now refuse, as the configuration loads, an
  experiment with no finite time course to cut:** one with a datum at `time = inf` (a steady
  state), or one measured only at the time its run starts. Both were refused only when the run
  built its segments, so a refine spent its whole search first. The steady state was refused
  under a message about knot order that never named the datum.
