- **An action's on/off setting written as arithmetic was read two ways.** On a `.net` model the
  ordinary path read `print_functions=>2-1` as on and multiple shooting read it as off, so ms
  refused a valid fit with the wrong cause. A value that is not a number (`steady_state=>1/0`)
  failed every simulation as if the parameters were at fault. One reader now serves every
  `.net` path and refuses such a value by name.
