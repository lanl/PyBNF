- **An action's on/off setting or number written as arithmetic was read several ways.** On a
  `.net` model multiple shooting read `print_functions=>2-1` as off where the ordinary path
  read it as on, and `steady_state=>1/0` failed every simulation as if the parameters were at
  fault. The network-free bridge read every action number with `float()`, so `t_end=>"5*2"`
  failed. All now read BNGL arithmetic, a setting is on when not zero (as for BNG2.pl), and a
  value that is not a number is refused by name.
