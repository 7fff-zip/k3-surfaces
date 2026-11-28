\\ X808, rank 15 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = -2*(20258*T^2 + 3487018*T - 32105263));
  my(a3 = 23364*T*(627340188160*T^4 + 1525135764952*T^3 - 2668223327135070*T^2 + 11280087550278823*T +
    151131439393757620));
  my(n = -1062*(74265680*T^3 - 2034689694*T^2 + 71334409905*T + 680021370224));
  my(h = 144*T*(21685048*T^3 + 7035118110*T^2 + 315591261252*T + 899086621405));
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
