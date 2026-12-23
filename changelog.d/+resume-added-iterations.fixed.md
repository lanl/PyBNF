- **The iterations added with `-r N` are no longer lost if the run is resumed again.** If a run
  extended with `-r N` ended or was stopped before it wrote a checkpoint, its saved state still had
  the old `max_iterations`. A second `-r N` then counted from there: 60 iterations and `-r 5` twice
  gave 65, with exit code 0. This affected every `job_type` that `-r` can resume, mostly with
  `backup_every` or `smoothing` above 1. The run is now saved with the added iterations before it
  starts. So if it is interrupted at any point after that, finish it with `-r` alone; another
  `-r N` adds N more.
