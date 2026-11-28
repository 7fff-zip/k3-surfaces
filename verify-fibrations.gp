\\ Loaded by verify-ranks.gp. All coordinates use NS = U + W(-1), with W positive definite.
cartan_A(n) = matrix(n,n,i,j, if(i == j, 2, -(abs(i-j) == 1)));

\\ F = (p, w'Gw/(2p), w) specifies the new pencil up to root reflections.
\\ Split off a hyperbolic plane through F and enumerate every root of its complement.
check_pencil(label, G, determinant, p, w, expected) = {
  my(NS = matconcat([[0,1;1,0],0;0,-G]), F = concat([p,w*G*w~/(2*p)],w)~);
  my(pairing = F~*NS);
  if(matdet(G) != determinant || denominator(F) != 1 || pairing*F || content(pairing) != 1,
     error("invalid fiber class for ",label));
  my(a = matsolvemod(Mat(pairing),0,[1]~), b = a - (a~*NS*a/2)*F);
  if(pairing*b != 1 || b~*NS*b || denominator(b) != 1, error("invalid U for ",label));
  my(B = matkerint(Mat([pairing,b~*NS]~)), frame = -B~*NS*B);
  if(matdet(frame) != determinant, error("frame determinant for ",label));
  my(U = qflllgram(frame), roots = qfminim(U~*frame*U,2,,2), r = #w-matrank(roots[3]));
  if(r != expected, error("rank mismatch for ",label));
  print(label,"  |disc NS| ",determinant,"  norm-2 vectors ",roots[1],
        "  root rank ",#w-r,"  new MW rank ",r)
};

\\ Test saturation of the nine sections on the I2^8 models. At ell=2 include
\\ the torsion point and use the Kummer character of each rational cubic root.
\\ At ell=7 use finite groups for which the 7-primary part has order seven.
check_saturation(E, S, ell) = {
  my(n = #S, rows = matrix(0,n));
  for(t=1,12,
    my(a = subst(E[1..5],'T,t), fiber = ellinit(a), pts);
    if(!#fiber, next);
    iferr(pts = subst(S,'T,t), exc, next, errname(exc) == "e_INV");
    forprime(p=11,401,
      if(valuation(fiber.disc,p) || denominator(pts)%p == 0 || denominator(a)%p == 0, next);
      my(e = ellinit(a,p), newrows);
      if(ell == 2,
        my(A = -e.c4/48, zs = polrootsmod('x^3+A*'x-e.c6/864,p));
        my(xs = apply(P -> Mod(P[1],p)+e.b2/12,pts));
        newrows = matrix(#zs,n,i,j,
          my(z = zs[i], u = if(xs[j] == z, 3*z^2+A, xs[j]-z));
          (1-kronecker(lift(u),p))/2),
        my(order = ellcard(e));
        if(valuation(order,ell) != 1, next);
        my(points = apply(P -> ellmul(e,P,order/ell),pts), gens = select(P -> #P > 1,points));
        if(!#gens, next);
        newrows = Mat(apply(P -> if(#P == 1,0,elllog(e,P,gens[1],ell)),points)));
      rows = Mod(matconcat([rows;newrows]),ell);
      if(matrank(rows) == n, return(1))));
  error("saturation test failed at ",ell)
};

check_two_torsion_pencil(stem, d, indices, w, r) = {
  load_model(stem);
  my(E = ellinit(surface('T)), S = vecextract(sections('T),indices), tor = [0,0]);
  my(nodes = node_corrections(E));
  if(#nodes != 8 || !ellisoncurve(E,tor) || ellmul(E,tor,2) != [0] ||
     !vecmin(apply(v -> v[3] == 1/2 && meets_node(tor,v),nodes)),
     error("expected 2-torsion through all eight I2 nodes"));
  my(C = matrix(8,9,i,j,meets_node(S[j],nodes[i])), heights = height_matrix(E,S,nodes));
  my(G = matconcat([2*matid(8),-C;-C~,heights+C~*C/2]));
  \\ The projected torsion section adjoins half the sum of the eight roots.
  my(L = matid(17)); L[,1] = vector(17,i,if(i<=8,1/2,0))~;
  G = L~*G*L;
  if(denominator(G) != 1 || matdet(G) != d, error("initial determinant for ",stem));
  check_saturation(E,concat([tor],S),2);
  if(d%49 == 0, check_saturation(E,S,7));
  check_pencil(stem,G,d,19,w,r)
};

\\ Minimum rank of the roots surviving a mod-2 character of E7 or E8.
min_even_E_roots(n) = {
  my(G = cartan_A(n)); G[n-1,n] = G[n,n-1] = 0; G[3,n] = G[n,3] = -1;
  my(roots = qfminim(G,2,,2)[3], lowest = n);
  for(mask=0,2^n-1,
    my(chi = vector(n,j,bittest(mask,j-1)), kept = select(j -> (chi*roots[,j])%2 == 0,
                                                           vector(matsize(roots)[2],j,j)));
    lowest = min(lowest,matrank(vecextract(roots,vector(n,j,j),kept))));
  lowest
};

check_small_pencils() = {
  \\ X8 has the two A-chains and the marked section on component 3 of each.
  my(R = matconcat([cartan_A(6),0;0,cartan_A(10)]), c = vector(16,i,-(i==3 || i==9))~);
  my(G = matconcat([R,c;c~,4]));
  if(matsnf(G)[1] != 8 || min_even_E_roots(7) != 6 || min_even_E_roots(8) != 8,
     error("X8 upper bound"));
  check_pencil("X8",G,8,13,[1,4,1,11,11,0,8,0,2,10,12,3,9,12,3,10,12],2);
  \\ Schuett's discriminant -27 Q-model. At T=1 the difference of the
  \\ marked section and the torsion section is smooth, so their labels agree.
  R = matconcat([cartan_A(8),0,0;0,cartan_A(8),0;0,0,Mat(2)]);
  c = vector(17,i,-(i==3 || i==17))~;
  my(tor = R^-1*vector(17,i,-(i==3 || i==11))~);
  G = matconcat([R,c;c~,4]);
  my(L = mathnf(concat(3*matid(18),3*concat(tor,[0]~)))/3);
  check_pencil("X27 (Schuett Q-model)",L~*G*L,27,13,[1,0,2,10,3,0,8,2,4,7,9,8,2,3,12,8,12,1],4)
};

check_disc163(stem, point) = {
  load_model(stem);
  my(args = concat(['T],point), E = ellinit(call(surface,args)), nodes = node_corrections(E));
  my(G = height_matrix(E,call(sections,args),nodes), ix = Vec(matindexrank(G)[2]));
  my(minor = vecextract(G,ix,ix), coords = minor^-1*vecextract(G,ix,vector(matsize(G)[2],j,j)));
  my(den = denominator(coords), L = mathnf(den*coords)/den);
  my(detR = 1);
  for(i=1,#nodes,
    my(n = denominator(nodes[i][3]));
    if(n == 3 && !issquare(subst(-E.c6,'T,nodes[i][1])),error("nonsplit I3"));
    detR *= n);
  if(matdet(L)^2*matdet(minor)*detR != 163, error("expected prime NS determinant"));
  print(stem," ",point,"  |disc NS| 163  MW rank ",#ix,"  genus maximum 11 (Elkies)")
};

check_fibration_comparison() = {
  check_small_pencils();
  my(defaults = [2..10]);
  check_two_torsion_pencil("440/QT/440",440,defaults,[9,1,9,8,9,3,10,15,9,16,12,5,4,10,0,4,13],13);
  check_two_torsion_pencil("552/QT/552",552,defaults,[18,16,0,0,14,18,16,3,8,4,4,6,10,17,10,10,2],14);
  check_two_torsion_pencil("588/QT/588",588,defaults,[13,3,7,5,3,14,1,4,3,3,5,3,11,13,1,13,11],14);
  check_two_torsion_pencil("808/QT/808",808,defaults,[14,16,10,18,18,12,1,2,4,14,12,11,7,0,2,4,5],15);
  check_two_torsion_pencil("808/QT/808.9-sections-model-01",808,[1,2,3,4,5,6,7,8,13],
                           [1,3,16,13,4,4,2,0,6,11,10,17,9,4,2,6,5],15);
  check_two_torsion_pencil("808/QT/808.9-sections-model-02",808,[1,2,3,4,5,6,7,16,17],
                           [13,18,4,9,16,4,17,7,6,16,5,10,3,2,8,0,2],15);
  check_disc163("1020/QCT/1020",[-18,0]);
  check_disc163("1152/QCT/1152",[1/4,-1]);
  check_disc163("1152/QCT/1152",[1/4,7/4])
};
