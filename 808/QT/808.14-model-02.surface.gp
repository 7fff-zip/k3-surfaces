\\ X808, rank 14 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = -2*(26409*T^2 - 150851*T + 111556));
  my(a3 = 162*T*(32*T - 67)*(13985417160*T^3 - 49996532733*T^2 + 58874621588*T - 23796596320));
  my(n = (32*T - 67)*(43882449*T^2 - 92747240*T + 31494400));
  my(h = 567*T*(13416645*T^3 - 58792826*T^2 + 73890731*T - 26529560));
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
