\\ Recover the new pencil from the ten marked points of the original 440.gp.
\\ t is the original base, T is the new base, and w^2 = f(t,T) is the
\\ common quartic model. Use t of higher PARI variable priority than T.
x440_pencil(t, T, source, marked) = {
  my(a = source[2] + source[1]^2/4, b = source[4]);
  my(E = ellinit([0,a,0,b,0]));
  my(S = apply(R -> [R[1], R[2] + source[1]*R[1]/2], marked));
  my(P = elladd(E,S[1],S[8]));
  foreach([2,3,6], i, P = ellsub(E,P,S[i]));
  my(k = t^2 - 179/572*t - 225/208, X = k^2*P[1], Y = k^3*P[2]);
  my(c = lift(-Mod(Y,k^2)/Mod(X,k^2)));
  my(L = c + k^2*(3432/5*T - 13093/110));
  my(f = ((L^2 - 3*X - a*k^2)^2 - 4*(3*X^2 + 2*a*X*k^2 + b*k^4 + 2*Y*L))/k^6);
  if(type(f) != "t_POL" || poldegree(f,t) != 4, error("X440 pencil quartic"));
  [f, k, L/k, P]
};

\\ Return original long Weierstrass coordinates over the original base t.
x440_quartic_to_original(w, pencil, source) = {
  my([f,k,z,P] = pencil, a = source[2] + source[1]^2/4);
  my(x = (k*w + z^2 - P[1] - a)/2);
  [x, z*(x-P[1]) - P[2] - source[1]*x/2]
};

x440_original_to_quartic(point, T, pencil, source) = {
  my([f,k,z,P] = pencil, a = source[2] + source[1]^2/4);
  my([x,y] = point, slope = (y + source[1]*x/2 + P[2])/(x-P[1]));
  [(slope-subst(z,T,0))/(3432/5*k), (2*x + P[1] + a - slope^2)/k]
};

\\ Translate t=3/4 to h=0. The point (h,w)=(0,q) becomes the zero section.
x440_quartic_coefficients(t, T, f) = {
  my(shifted = subst(f,t,t+3/4));
  my([e,d,c,b,a] = vector(5,i,polcoef(shifted,i-1,t)));
  my(q = -355212*T^2 - 1182753/2*T + 781638);
  if(q^2 != e, error("X440 pencil origin"));
  [q,d,c,b,a]
};

\\ The following maps use the dense affine charts of the two models.
x440_quartic_to_rank13(t, w, coefficients, target) = {
  my([q,d,c,b,a] = coefficients, h = t-3/4);
  my(X = (2*q*(w+q) + d*h)/h^2);
  my(Y = ((X^2 - 4*q^2*a)*h - d*X - 2*q^2*b)/(2*q));
  my(u = -3432/25, [a1,a2,a3,a4,a6] = target);
  my(x = (X+c/3)/u^2 - (a1^2+4*a2)/12);
  [x, Y/u^3 - (a1*x+a3)/2]
};

x440_rank13_to_quartic(point, coefficients, target) = {
  my([q,d,c,b,a] = coefficients, [x,y] = point);
  my(u = -3432/25, [a1,a2,a3,a4,a6] = target);
  my(X = u^2*(x+(a1^2+4*a2)/12) - c/3, Y = u^3*(y+(a1*x+a3)/2));
  my(h = (2*q*Y + d*X + 2*q^2*b)/(X^2 - 4*q^2*a));
  [h+3/4, (X*h^2-d*h)/(2*q)-q]
};
