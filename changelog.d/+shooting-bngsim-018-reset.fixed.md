- **Multiple shooting (`job_type = ms`) now resets a reused `bngsim` engine before saving a
  knot's initial state, restoring compatibility with `bngsim >= 0.18`.** Previously,
  `BngsimSegmentBackend` and `NetSegmentBackend` called `save_concentrations()` on an engine
  whose live state had just been advanced by the preceding segment's `run()`, causing
  `bngsim >= 0.18` to treat the saved knot snapshot as a carried-over state and refuse the
  next sensitivity run. Resetting to the clean baseline before overwriting the knot species
  clears the carried-over flag while preserving exact segment independence on both
  `bngsim 0.17` and `0.18`.
