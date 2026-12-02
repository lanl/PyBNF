- **On a late time base every fit type scored data against the wrong simulated rows.** A datum
  was matched to the first row whose time equals its own within a relative tolerance of 1e-5.
  From about t = 1e4 sampled every 0.1 the row before a datum's own is also within it, and a
  datum with no row of its own was matched to a neighbour instead of refused. Fits reported
  wrong best fits with no message (k = 4.11 where the answer is 3.00, from t = 10000). A row
  now also has to lie within a thousandth of the row spacing, and the nearest is taken. A datum
  with no row is refused at any time base, at load where the output times are known.
