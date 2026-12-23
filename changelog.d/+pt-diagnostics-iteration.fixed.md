- **Under `job_type = pt`, each `diagnostics.txt` row describes the draws up to its own
  iteration.** The row of iteration N is written when the last replica reaches N. A replica at
  the largest beta that was already past N had its later draws, up to the next exchange, counted
  in R-hat and ESS. So the same seed could give different rows, and a different stop on
  `rhat_threshold`, when simulations finished in a different order. The draws themselves were
  not affected.
