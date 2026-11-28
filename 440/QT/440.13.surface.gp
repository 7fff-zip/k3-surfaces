\\ X440, rank 13 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(d = T*(T-12));
  my(a1 = 2*(3099*T^2 + 35890*T - 14586));
  my(a3 = 12*d*(7831775952*T^3 - 16980184929*T^2 + 864021932*T + 6942869036));
  my(n = 32*(2238159*T^3 - 9029516*T^2 + 12312546*T - 5351500));
  my(h = 3*d*(14171625*T^2 + 5120196*T - 3492652));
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
