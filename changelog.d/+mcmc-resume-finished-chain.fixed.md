- **`-r N` on an `mh` or `pt` run continues the chains that had finished with the draws a longer
  run would have made.** When some chains had finished at the last checkpoint, a resume counted
  each one's last point a second time. Under `pt`, when `max_iterations` was a multiple of
  `exchange_every`, such a chain also passed the exchange due there. The extended run could then
  stop up to `exchange_every` iterations early, keep the credible intervals and histograms of the
  run before it, and still report "Fitting complete". If you extended such a `pt` run with an
  earlier version, start it again; a run left that way is now refused when it is resumed.
