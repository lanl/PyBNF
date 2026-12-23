- **`-r N` on a `job_type = sa` run runs every chain it restarts.** A chain that had finished at
  `max_iterations` was restarted only when another chain proposed its next step. If the only other
  chain still running reached `beta_max` first, the run ended without the added iterations, with
  exit code 0. Also, `-r` without a number no longer gives a finished chain one more iteration.
