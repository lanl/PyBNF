- **A multiple-shooting knot could not hold every state the trajectory reaches.** A knot is
  the log10 of each state. A value below `1e-12`, or more than `ms_aux_decades` below its
  peak, was moved up, and a negative one (a species counting time up from -10) was floored,
  so the segmented rungs fitted a different series. Every positive value is now stored
  exactly. A rung whose seed is negative at a knot beyond the solver's noise, or holds a 0
  the model amplifies, is skipped with the reason printed, and the ladder goes on.
