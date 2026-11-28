\\ Affine coefficient curve C over Q, defined by parameter_relation(u,v) = 0.
parameter_coordinates = ["u", "v"];
parameter_relation(u = 'u, v = 'v) =
{
  -v^4 + (-2*u + 2)*v^3 + (u^2 + 2*u + 1)*v^2 + (2*u^3 - 2*u^2 + 2*u - 2)*v
    + (-2*u^3 - 2*u^2 - 2*u)
}

\\ Saved rational points on C in [u,v] order. T remains the K3 base coordinate.
parameter_points = [[4, 4], [4, -7], [1/4, -1], [1/4, 7/4]];
