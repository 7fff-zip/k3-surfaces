\\ X588, rank 13 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = 7107*T^2 + 11356*T - 15362);
  my(a3 = -(T - 4)*T*(66461182920*T^3 - 131088194262*T^2 + 78309123059*T - 11051345635));
  my(n = -(28481640*T^3 - 60336454*T^2 - 29772629*T + 51881445));
  my(h = -(T - 4)*T*(7542072*T^2 - 9689709*T + 1593335));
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
