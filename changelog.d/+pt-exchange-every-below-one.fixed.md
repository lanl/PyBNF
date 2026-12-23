- **`exchange_every` below 1 is refused when a `pt` run starts or is resumed.**
  `exchange_every = 0` stopped the run with a `ZeroDivisionError`, and a negative number was taken
  as a positive one.
