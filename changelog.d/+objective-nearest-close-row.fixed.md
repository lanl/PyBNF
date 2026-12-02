- **On a late time base every fit type scored data against the wrong simulated rows.** A datum
  was matched to the first row whose time equals its own within a relative tolerance of 1e-5.
  From about t = 1e4 sampled every 0.1 the row before a datum's own is also within it, and
  every datum was scored one step early. Fits reported wrong best fits with no message
  (k = 4.11 where the answer is 3.00, from t = 10000). The nearest row within the tolerance is
  now taken. Which data are accepted is unchanged.
