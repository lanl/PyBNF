- **Every multiple-shooting segment after the first failed on bngsim 0.17.3 and later.**
  bngsim began refusing a forward-sensitivity run from a state written over one an earlier run
  advanced, which is how a segment restarted from its knot. Each rung then ended at its first
  outer iteration and `job_type = ms` reported its start point. A knot is now written over a
  state no run advanced. A knot carries the species alone, so ms now refuses an SBML model
  whose state also holds a parameter or compartment a rate rule drives, or that has events.
