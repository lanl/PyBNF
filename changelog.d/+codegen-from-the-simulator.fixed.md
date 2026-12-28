- **Fits of `.net` models keep using compiled code on bngsim's new ODE engine.** bngsim is
  replacing the engine that handles a model's switches and events, and the new one will become
  the default in a later release. PyBNF looked for a model's compiled code in a place the new
  engine leaves empty, so every simulation without sensitivities would have run uncompiled. The
  results were right but slower, by about 15% on `egfr_ground`. Fits on bngsim 0.20.0 and 0.21.0 are
  not affected, because PyBNF uses the current engine there.
