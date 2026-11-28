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
    [1744, -8532, -607],
    [33573006, 171531070, -159279583, 36652367, -1943510],
    [0, 0, 0, 0, 0, 0, 0],
    [
      9497873586033,
      923927236717842,
      1945236295342908,
      -10314241996937130,
      8732618565025023,
      -3002029480076616,
      482705901373140,
      -35255785053600,
      929265984000
    ],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
  ]
};
