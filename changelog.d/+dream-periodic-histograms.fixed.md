- **The histograms and credible intervals that `job_type = dream` and `p_dream` write every
  `output_hist_every` samples hold the draw of every chain.** With `n_try` above 1, the draw of a
  chain whose trials all failed was left out if that chain finished last. If no chain had a
  proposal it could use, because all were out of bounds or, with `n_try` above 1, all had failed,
  the files of that iteration were not written. `samples.txt` and the `_final` files were right.
