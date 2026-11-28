parameter_coordinates = ["u", "v"];
\\ The genus-2 parameter u is denoted l in the source data.
\\ The generic K3 has geometric Picard number 19 and NS discriminant 1032.
\\ Reductions at 163 and 167 certify Picard number 19 at parameter_points[1].
\\ Reduction at 1009 detects variation in the family.
{parameter_points = [
  [14/15, 19937/3375], [14/15, -19937/3375],
  [-14/15, 19937/3375], [-14/15, -19937/3375]
];}
parameter_relation(u = 'u, v = 'v) = v^2 - 4*u^6 - 32*u^4 - 8*u^2 - 1;
