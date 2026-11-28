\\ X588, rank 14 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = 1886*T^2 - 6266*T + 34869);
  my(a3 = -9*T*(324095338*T^4 - 2333338285*T^3 - 21431094736*T^2 + 80548819735*T + 317736881148));
  my(n = -(2351993*T^3 + 4575679*T^2 - 55932872*T + 132770000));
  my(h = -9*T*(37000*T^3 - 859467*T^2 + 2218691*T + 9523608));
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
