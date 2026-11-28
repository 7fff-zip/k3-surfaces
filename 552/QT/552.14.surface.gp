\\ X552, rank 14 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = 985*T^2 - 72198*T + 1219411);
  my(a3 = T*(3519978*T^4 - 307198091*T^3 + 8322606900*T^2 - 81961468417*T + 308305775190));
  my(n = -(232960*T^4 - 34677978*T^3 + 1874487017*T^2 - 43503498939*T + 366940361970));
  my(h = 15*T*(437*T^2 - 13057*T + 147658));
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
