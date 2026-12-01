- **A multiple-shooting knot could not hold every state the trajectory reaches.** A knot was
  the log10 of each state, so a 0 was written as `1e-12` (an unseeded autocatalyst then
  regrew from it), a value below that or far below its peak was moved up, and a negative one
  (a species counting time up from -10) was floored: the segmented rungs fitted a different
  series. A knot now holds `log10(state + 1e-12)`, so 0 and every positive value are exact. A
  rung whose seed is negative at a knot beyond the solver's noise is skipped, with the reason
  printed, and the ladder goes on.
