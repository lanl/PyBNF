- **A whole-fit `normalization` setting on a job with no measured `.exp` columns (such as a
  constraint-only fit) is now refused at load time.** Previously `_resolve_normalization_grid`
  iterated only over `exp_data`, produced an empty map, and silently cleared `normalization`
  to `None` while scoring raw trajectories against normalized thresholds.
