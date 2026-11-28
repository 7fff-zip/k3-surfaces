\\ X808, rank 14 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = -(372729*T^2 + 7634332*T - 899703));
  my(a3 = 361*T*(40735385276040*T^4 + 151921123450506*T^3 - 318819889982581*T^2 - 151374505938300*T +
    95101043191947));
  my(n = -(1130574060*T^4 + 22669685904*T^3 - 29286797893*T^2 - 23188658517*T + 5535578880));
  my(h = -1444*T*(1491920274*T^2 + 9578176223*T - 2723938101));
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
