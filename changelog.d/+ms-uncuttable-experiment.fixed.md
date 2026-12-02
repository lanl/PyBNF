- **`job_type = ms` and `refine_method = ms` now refuse, as the configuration loads, an
  experiment measured only at the time its run starts**, which has no time course to cut. It
  was refused only when the run built its segments, so a refine spent its whole search first.
