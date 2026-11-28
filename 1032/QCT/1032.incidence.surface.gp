d1032_surface(t, z) = {
  [0, 0, 0, d1032_polynomial(concat(d1032_fixed_low, z[1..5]), t),
            d1032_polynomial(z[6..18], t)]
};
surface = eval(Str("(T='T,", d1032_defaults, ")->d1032_surface(T,[", d1032_args, "])"));
