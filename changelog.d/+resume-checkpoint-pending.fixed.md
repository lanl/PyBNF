- **`-r` continues with every parameter set that was being evaluated at the checkpoint.** If two of
  them had the same values, the checkpoint kept only one. A resumed `de` run then waited for a
  result that never came, and ended early with exit code 0. On a stochastic model, a resumed
  `cmaes` run missed some of the repeated simulations of a candidate. A checkpoint from an earlier
  version may already lack one, so start a `de` run again if it ends early after `-r`. A checkpoint
  with no parameter set left to evaluate is now refused, because resuming it silently started the
  fit again from the beginning.
