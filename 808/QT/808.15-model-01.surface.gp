\\ X808, rank 15 over Q(T). The cubic on the right is x(x+n)(x+h).
surface(T = 'T) = {
  my(a1 = 3072*T^2 - 75054*T + 449117);
  my(a3 = -T*(109315001964*T^4 - 4629380102495*T^3 + 71644310086622*T^2 - 483291549216299*T +
    1203889656353580));
  my(n = -T*(83000*T^3 + 33285637*T^2 - 649706563*T + 3068932860));
  my(h = -(33794103*T^3 - 583395905*T^2 + 2460053344*T + 413543832));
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
