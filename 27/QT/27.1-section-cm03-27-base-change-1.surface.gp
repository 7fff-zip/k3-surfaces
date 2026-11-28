\\ y^2 = x^3 + A*x + B over Q(T). Coefficients are in descending T-degree.

surface(T = 'T) = [0, 0, 0, A(T), B(T)];

A(T = 'T) = {
  my(c = A_coefficients());
  sum(k = 0, 8, c[9-k]*T^k)
};

B(T = 'T) = {
  my(c = B_coefficients());
  sum(k = 0, 12, c[13-k]*T^k)
};

A_coefficients() = {
  [0, 0, 0, 0, 0, 0, 0, 0, 0]
};

B_coefficients() = {
  [0, 0, 0, 0, 0, -80621568, 40794513408, -725594112, 0, 0, 0, 0, 0]
};
