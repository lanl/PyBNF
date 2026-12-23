- **`-r N` on an `mh` or `pt` run continues the chains that had finished as if the run had been
  longer from the start.** When some chains had finished at the last checkpoint, a resume
  recorded each one's last point a second time. Under `pt`, when `max_iterations` was a multiple
  of `exchange_every`, such a chain also passed the exchange due there. The extended run could
  then stop up to `exchange_every` iterations early, keep the credible intervals and histograms
  of the run before it, and still report "Fitting complete". With `-r 0`, the extra row was past
  `max_iterations`. If you extended a `pt` run, check that `samples.txt` reaches the last
  iteration you asked for.
