\\ X588, rank 15 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = 12315*T^2 + 64058*T + 12991);
  my(a3 = 36*T*(256546099095*T^4 + 1815431197924*T^3 + 1569200225510*T^2 + 45465117564*T + 18133171875));
  my(n = 54*T*(6461*T^3 + 13847859*T^2 + 20236811*T - 7898811));
  my(h = 2*(405996855*T^3 + 376892041*T^2 - 24651647*T + 3032575));
  [a1, n+h, a3, n*h, 0]
};

weierstrass_coefficients() = {
  my(c = surface('T), lengths = [3,5,7,9,13]);
  vector(5,i,Vec(c[i],-lengths[i]))
};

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
