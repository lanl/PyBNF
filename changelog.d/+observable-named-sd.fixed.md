- **An observable whose own name ends in ``_SD`` was taken for a noise column.** Normalization left
  its simulated and measured values as they were, and the PEtab exporter left it out. A column
  ``X_SD`` is now a noise column only when the same data file has a column ``X`` and the job has no
  observable named ``X_SD``.
