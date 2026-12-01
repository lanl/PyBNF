- **`t_start:` on an `experiment:` line with `.exp` data was dropped without a word.** The
  simulation of such an experiment starts at t = 0 and outputs at the data's times, so every
  fit type scored the model run from 0, a different model when the author meant it to start
  late. The line is now refused as the configuration loads. A constraint-only or `time_error`
  experiment, which reads it, is unaffected.
