- **A multiple-shooting knot could not hold every state the trajectory reaches.** A knot was
  the log10 of each state, so a 0 was written as `1e-12` (an unseeded autocatalyst regrew
  from it), a smaller value was moved up, and a negative one was floored. A knot now holds
  `log10(state + c)`, with `c` 1e-12 of the state's scale, so 0 and every positive value are
  exact at the seed in any units. A species declared at 0 is scaled by what it reaches, not by
  the other declarations. A rung whose seed is negative at a knot is skipped, with the reason.
