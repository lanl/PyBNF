- **A multiple-shooting knot could not hold every state the trajectory reaches.** A knot is
  stored as the log10 of each state. A state that had fallen more than `ms_aux_decades` below
  its peak was clipped up to its box, and a state that was negative (a species counting time
  up from -10) was floored to a positive value, so the segmented rungs fitted a different
  series. A knot's box now always holds its own value, and a negative state at a knot is
  refused by name.
