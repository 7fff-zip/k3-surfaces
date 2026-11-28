\\ y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6 over Q(T).

surface(T = 'T) = {
  my(c = weierstrass_coefficients());
  apply(row -> sum(k = 1, #row, row[k]*T^(#row-k)), c)
};

\\ Short coordinates: X = x + (a1^2+4*a2)/12, Y = y + (a1*x+a3)/2.
A(T = 'T) = {
  my([a1,a2,a3,a4,a6] = surface(T));
  (24*(a1*a3 + 2*a4) - (a1^2 + 4*a2)^2)/48
};

B(T = 'T) = {
  my([a1,a2,a3,a4,a6] = surface(T), b2 = a1^2 + 4*a2);
  (b2^3 - 36*b2*(a1*a3 + 2*a4) + 216*(a3^2 + 4*a6))/864
};

A_coefficients() = Vec(A('T), -9);

B_coefficients() = Vec(B('T), -13);

\\ Rows are a1, a2, a3, a4, a6 in descending T-degree (bounds 2, 4, 6, 8, 12).
weierstrass_coefficients() = {
  [
    [15, 1920, -240],
    [159076, 3990813, -13267065, 13211750, -3770250],
    [0, 0, 0, 0, 0, 0, 0],
    [
      -21027558656,
      29570739744,
      2906493504816,
      -21951293443910,
      63045652211625,
      -89139042817500,
      65797327708750,
      -24171972618750,
      3465487265625
    ],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
  ]
};
