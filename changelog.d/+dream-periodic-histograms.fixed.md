- **The histograms and credible intervals that `job_type = dream` and `p_dream` write every
  `output_hist_every` samples hold the draw of every chain.** With `n_try` above 1, the draw of a
  chain whose trials all failed was left out if that chain finished last. If every proposal of an
  iteration was out of bounds, its files were not written, for any `n_try`. `samples.txt` and the
  `_final` files were right.
