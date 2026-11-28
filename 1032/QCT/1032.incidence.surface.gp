\\ y^2 = x^3 + A*x + B on the component specified in the curve file.
\\ The incidence tuple uses ascending powers. The public coefficient vectors descend.
d1032_A_coefficients(z) = Vecrev(d1032_a_terms(z));
d1032_B_coefficients(z) = Vecrev(d1032_b_terms(z));
d1032_A(t, z) = d1032_polynomial(d1032_a_terms(z), t);
d1032_B(t, z) = d1032_polynomial(d1032_b_terms(z), t);

A_coefficients = eval(Str("(", d1032_defaults, ")->d1032_A_coefficients([", d1032_args, "])"));
B_coefficients = eval(Str("(", d1032_defaults, ")->d1032_B_coefficients([", d1032_args, "])"));
A = eval(Str("(T='T,", d1032_defaults, ")->d1032_A(T,[", d1032_args, "])"));
B = eval(Str("(T='T,", d1032_defaults, ")->d1032_B(T,[", d1032_args, "])"));

d1032_surface(t, z) = [0, 0, 0, d1032_A(t, z), d1032_B(t, z)];
surface = eval(Str("(T='T,", d1032_defaults, ")->d1032_surface(T,[", d1032_args, "])"));
