- **With the bngsim backend, a `stop_if` run again ends at an output step, and a condition that
  is a number is met where it is nonzero, as on BNG2.pl.** `bngsim >= 0.19` ended an ODE run at
  the crossing between output steps (`Atot<500` stopped at t = 6.93 where BNG2.pl writes its
  last row at 7), and `bngsim >= 0.18` met a number only where it is > 0 (`500-Atot` from
  Atot = 1000 ran on where BNG2.pl stops at t = 0). The bridge now hands bngsim the condition
  as `(condition) != 0`, which it asks at the output steps alone, on every supported bngsim.
