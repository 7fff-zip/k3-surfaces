\\ Complete the square in the source equation and take lines through -P.
\\ A model supplies [section weights, offset, slope, t0, q, u].
\\ The new zero section is (t0,q) on w^2=f(t,T), and u scales the
\\ resulting Weierstrass coordinates. Give t higher GP priority than T.
neighbor_pencil(t, T, source, marked, params) = {
  my([weights,offset,slope,t0,q,u] = params);
  my([a1,a2,a3,a4,a6] = source, a = a2+a1^2/4, b = a4+a1*a3/2);
  my(E = ellinit([0,a,0,b,a6+a3^2/4]));
  my(P = [0]);
  for(i = 1, #weights, if(weights[i],
    my([x,y] = marked[i]);
    P = elladd(E,P,ellmul(E,[x,y+(a1*x+a3)/2],weights[i]))));
  my(den = denominator(P[1]), k);
  if(!issquare(den/pollead(den),&k), error("pencil denominator"));
  k /= pollead(k);
  my(X = k^2*P[1], Y = k^3*P[2], c = lift(-Mod(Y,k^2)/Mod(X,k^2)));
  my(L = c + k^2*(offset+slope*T));
  my(f = ((L^2 - 3*X - a*k^2)^2 - 4*(3*X^2 + 2*a*X*k^2 + b*k^4 + 2*Y*L))/k^6);
  if(type(f) != "t_POL" || poldegree(f,t) != 4, error("pencil quartic"));
  [f, k, L/k, P]
};

neighbor_to_original(w, pencil, source) = {
  my([f,k,z,P] = pencil, a = source[2] + source[1]^2/4);
  my(x = (k*w + z^2 - P[1] - a)/2);
  [x, z*(x-P[1]) - P[2] - (source[1]*x+source[3])/2]
};

neighbor_from_original(point, T, pencil, source, slope) = {
  my([f,k,z,P] = pencil, a = source[2] + source[1]^2/4);
  my([x,y] = point, line = (y + (source[1]*x+source[3])/2 + P[2])/(x-P[1]));
  [(line-subst(z,T,0))/(slope*k), (2*x + P[1] + a - line^2)/k]
};

neighbor_quartic_coefficients(t, f, t0, q) = {
  my(shifted = subst(f,t,t+t0));
  my([e,d,c,b,a] = vector(5,i,polcoef(shifted,i-1,t)));
  if(q^2 != e, error("pencil zero section"));
  [q,d,c,b,a]
};

\\ On the dense affine charts, X and Y are unscaled short coordinates
\\ before removal of the quadratic term of the cubic.
neighbor_to_weierstrass(t, w, coefficients, target, t0, u) = {
  my([q,d,c,b,a] = coefficients, h = t-t0);
  my(X = (2*q*(w+q) + d*h)/h^2);
  my(Y = ((X^2 - 4*q^2*a)*h - d*X - 2*q^2*b)/(2*q));
  my([a1,a2,a3,a4,a6] = target, x = (X+c/3)/u^2 - (a1^2+4*a2)/12);
  [x, Y/u^3 - (a1*x+a3)/2]
};

neighbor_from_weierstrass(point, coefficients, target, t0, u) = {
  my([q,d,c,b,a] = coefficients, [x,y] = point, [a1,a2,a3,a4,a6] = target);
  my(X = u^2*(x+(a1^2+4*a2)/12) - c/3, Y = u^3*(y+(a1*x+a3)/2));
  my(h = (2*q*Y + d*X + 2*q^2*b)/(X^2 - 4*q^2*a));
  [h+t0, (X*h^2-d*h)/(2*q)-q]
};
