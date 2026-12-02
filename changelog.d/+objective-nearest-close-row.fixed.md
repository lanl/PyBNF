- **On a late time base every fit type scored each datum against the wrong simulated row.**
  A datum is matched to a simulated row whose time equals its own within a relative
  tolerance of 1e-5, and the first such row was taken. From about t = 1e4 sampled every 0.1,
  the row before a datum's own is also within it, so each datum was scored against the row
  before, and the fit reported a wrong best fit with no message (k = 4.11 where the answer is
  3.00, for data from t = 10000). The nearest of the close rows is now taken; a datum no row
  is close to is still refused.
