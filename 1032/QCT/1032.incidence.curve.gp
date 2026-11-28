\\ C is the unique component of the incidence equations through parameter_points[1].
\\ The distinguished point contains the coefficients of the fixed Q(T) model.
read("../QT/1032.surface.gp");
read("../QT/1032.sections.gp");

{
  my(t = 'T, w = surface(t), pts = sections(t));
  d1032_fixed_low = vector(4, j, polcoef(w[4], j-1, t));
  parameter_points = [concat([
    vector(5, j, polcoef(w[4], j+3, t)),
    vector(13, j, polcoef(w[5], j-1, t)),
    concat(vector(17, i, concat(vector(5, j, polcoef(pts[i][1], j-1, t)),
                                vector(7, j, polcoef(pts[i][2], j-1, t)))))
  ])];
}
{
  coefficient_generators = concat([
    vector(5, j, Str("a", j+3)), vector(13, j, Str("b", j-1)),
    concat(vector(17, i, concat(vector(5, j, Str("x", i, "_", j-1)),
                                vector(7, j, Str("y", i, "_", j-1)))))
  ]);
}

\\ Multiply ascending coefficient vectors, retaining the prescribed length.
d1032_product(f, g) = {
  vector(#f+#g-1, k, sum(j = max(1, k+1-#g), min(#f, k), f[j]*g[k+1-j]))
};
d1032_a_terms(z) = concat(d1032_fixed_low, z[1..5]);
d1032_b_terms(z) = z[6..18];
d1032_relations(z) = {
  my(a = d1032_a_terms(z), b = d1032_b_terms(z));
  concat(vector(17, i,
    my(h = 19 + 12*(i-1), x = z[h..h+4], y = z[h+5..h+11]);
    d1032_product(y, y) - d1032_product(x, d1032_product(x, x) + a) - b
  ))
};
d1032_polynomial(f, t) = sum(j = 1, #f, f[j]*t^(j-1));

\\ Generate the 222 named arguments of the catalogue interface from their labels.
d1032_comma(v) = concat(vector(#v, i, Str(if(i == 1, "", ","), v[i])));
parameter_coordinates = coefficient_generators;
d1032_args = d1032_comma(parameter_coordinates);
d1032_defaults = d1032_comma(apply(n -> Str(n, "='", n), coefficient_generators));
parameter_relation = eval(Str("(", d1032_defaults, ")->d1032_relations([", d1032_args, "])"));
