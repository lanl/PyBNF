- **Multiple shooting reads each datum at the simulated row the objective scores it against**,
  as every other fit type does, instead of at the time the data file writes. How a time was
  written decided whether ms could fit a job gntr fits. A first datum typed `0.333333` for
  `t_start=>1/3` was refused, and one written a rounding error after the start ended the run
  with no fit. A steady-state datum (`time = inf`) is now read at the last row, as the other
  fit types read it, instead of being refused. A datum no row matches is refused at load.
  On a `sample_times` grid, segment 0 starts where the simulator starts it, at `t_start` to
  15 significant digits, so `t_start=>1/3` with `sample_times` fits as it does under gntr.
