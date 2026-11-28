\\ The seventeen marked polynomial sections in the order of the coefficient tuple.
independent_section_count = 17;

d1032_sections(t, z) = {
  vector(17, i, my(h = 19 + 12*(i-1));
    [d1032_polynomial(z[h..h+4], t), d1032_polynomial(z[h+5..h+11], t)])
};
sections = eval(Str("(T='T,", d1032_defaults, ")->d1032_sections(T,[", d1032_args, "])"));
