- **Default `job_type = ms` on an ordinary decimal time grid reported its start point as the
  fit.** With data at t = 0, 0.1, ..., 1.2, an equal-time knot fell a rounding error below a
  measurement (`0.75 * 1.2 = 0.8999999999999999`), the integrator refused every segment that
  started there, and a rung that could not be evaluated ended the ladder before the
  unsegmented rung, leaving the start point's score as the reported fit, exit status 0. A knot
  that close to a measurement is now placed on it; a rung that cannot be evaluated is reported
  and the ladder goes on; and a run that never evaluated its fit is refused.
  A start that already meets `min_objective` is reported, not refused.
