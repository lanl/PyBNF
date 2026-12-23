- **A seeded `job_type = dream` or `p_dream` run with `n_try` above 1 gives the same draws
  whatever order its simulations finish in.** A chain picked among its trials by their position
  in the order they came back, so the same seed could give different samples and credible
  intervals from one parallel run to the next. The posterior was not biased. The trials are now
  taken in the order they were submitted, and so are the sums over reference points and, for
  every `n_try`, the distances that set the crossover probabilities, whose last digits could
  differ.
