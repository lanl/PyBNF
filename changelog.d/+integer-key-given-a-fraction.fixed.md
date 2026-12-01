- **A whole-number key given a fraction (`population_size = 2.5`) ended the run with "an
  unknown error".** The parser converted it with `int()` after the grammar accepted it. It now
  stops with a message naming the key and the value.
