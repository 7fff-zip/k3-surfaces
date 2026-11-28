\\ Load from the repository root or from 440/QT.
iferr(read("two-neighbor.gp"),err,read("../../two-neighbor.gp"),errname(err)=="e_FILE");

pencil_parameters(T = 'T) = {
  [[1,-1,-1,0,0,-1,0,1,0,0], -13093/110, 3432/5, 3/4,
   -355212*T^2 - 1182753/2*T + 781638, -3432/25]
};

x440_pencil(t,T,source,marked) = neighbor_pencil(t,T,source,marked,pencil_parameters(T));
x440_quartic_to_original(w,pencil,source) = neighbor_to_original(w,pencil,source);
x440_original_to_quartic(point,T,pencil,source) = neighbor_from_original(point,T,pencil,source,3432/5);
x440_quartic_coefficients(t,T,f) = neighbor_quartic_coefficients(t,f,3/4,pencil_parameters(T)[5]);
x440_quartic_to_rank13(t,w,coefficients,target) = neighbor_to_weierstrass(t,w,coefficients,target,3/4,-3432/25);
x440_rank13_to_quartic(point,coefficients,target) = neighbor_from_weierstrass(point,coefficients,target,3/4,-3432/25);
