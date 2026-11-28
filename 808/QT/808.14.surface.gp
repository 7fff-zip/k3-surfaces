\\ X808, rank 14 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = -2*(29548*T^2 + 20063*T - 8423));
  my(a3 = -54*T*(627468681680*T^4 - 831055361378*T^3 + 454088140239*T^2 - 188987107888*T + 25625228239));
  my(n = 9*T*(46676080*T^3 - 149079287*T^2 + 120597182*T - 15205723));
  my(h = -9*(194652060*T^3 - 431114165*T^2 + 133270127*T - 10687424));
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
