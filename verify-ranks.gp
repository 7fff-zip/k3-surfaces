\\ Run from the repository root with gp -q -s 128M verify-ranks.gp.

\\ For a section meeting every identity component, this is its K3 height.
degree_height(P) = {
  if(#P == 1, return(0));
  if(!P[1], return(4));
  max(poldegree(numerator(P[1])), 4 + poldegree(denominator(P[1])))
};

\\ Record the nonidentity height correction at each I2 or I3 fiber.
\\ In native coordinates the node has x = -3B/(2A) - b2/12.
node_corrections(E) = {
  my(f = factor(E.disc), nodes = List(), a = -E.c4/48, b = -E.c6/864);
  for(i = 1, matsize(f)[1],
    my(n = f[i,2], linear = f[i,1]);
    if(n == 1, next);
    if(n > 3 || poldegree(linear) != 1, error("expected a rational I2 or I3"));
    my(t = -polcoef(linear,0)/pollead(linear));
    if(!subst(a,'T,t), error("expected multiplicative reduction"));
    listput(nodes, [t, subst(-3*b/(2*a) - E.b2/12,'T,t), (n-1)/n]));
  my(n = 24 - poldegree(E.disc));
  if(n > 1,
    if(n > 3 || !polcoef(a,8), error("expected an I2 or I3 at infinity"));
    listput(nodes, [oo, -3*polcoef(b,12)/(2*polcoef(a,8)) - polcoef(E.b2,4)/12, (n-1)/n]));
  Vec(nodes)
};

meets_node(P, node) = {
  my([t,center,cost] = node, num = numerator(P[1]), den = denominator(P[1]));
  if(t != oo, return(subst(num-center*den,'T,t) == 0));
  \\ In the chart at infinity the affine x coordinate is x/T^4.
  my(d = poldegree(den) + 4);
  poldegree(num) <= d && polcoef(num,d) == center*pollead(den)
};

section_height(P, nodes) = {
  if(#P == 1, return(0));
  degree_height(P) - sum(i=1,#nodes, nodes[i][3]*meets_node(P,nodes[i]))
};

height_matrix(E, S, nodes) = {
  if(!vecmin(apply(P -> ellisoncurve(E,P), S)), error("section off the surface"));
  my(h = apply(P -> section_height(P,nodes), S), G = matdiagonal(h));
  for(i = 1, #S, for(j = 1, i-1,
    G[i,j] = G[j,i] = (h[i] + h[j] - section_height(ellsub(E,S[i],S[j]),nodes))/2));
  G
};

\\ A single F_p count suffices at the selected primes. The known section
\\ span has rational rank r and the trivial lattice has geometric rank 19-r.
reduction_class(E, r, p) = {
  my(a = -E.c4/48, b = -E.c6/864, d = E.disc, deg = poldegree(d));
  my(aa = Mod(1,p)*a, bb = Mod(1,p)*b, dd = 4*aa^3 + 27*bb^2);
  if(poldegree(dd) != deg || poldegree(gcd(aa,bb)) > 0 ||
     (deg < 24 && !polcoef(aa,8)) ||
     poldegree(gcd(dd,deriv(dd))) != poldegree(gcd(d,deriv(d))),
     error("singular fibers collide or change type at ",p));
  my(trace = -r*p);
  for(t = 0, p,
    my(av = if(t == p,polcoef(aa,8),subst(aa,'T,t)));
    my(bv = if(t == p,polcoef(bb,12),subst(bb,'T,t)));
    my(fiber = ellinit([av,bv],p));
    trace -= if(#fiber, ellap(fiber), kronecker(lift(864*bv),p)));
  if(abs(trace) <= p, error("ambiguous Frobenius sign at ",p));
  my(s = trace - sign(trace)*p);
  if(s%p == 0 || s^2 >= 4*p^2, error("no ordinary quadratic factor at ",p));
  core(s^2 - 4*p^2)
};

\\ In a semistable K3, the Euler numbers sum to 24. An I_n contributes
\\ n-1 to the root rank, so subtract the number of distinct bad fibers.
root_rank(E) = {
  my(d = E.disc, deg = poldegree(d));
  if(poldegree(gcd(E.c4,d)) > 0 || (deg < 24 && !polcoef(E.c4,8)),
     error("expected a semistable K3"));
  24 - (deg-poldegree(gcd(d,deriv(d)))) - (deg < 24)
};

certify(label, E, r, primes) = {
  my(rho = 2 + root_rank(E) + r);
  if(rho == 20 && !#primes, print(label,"  rank ",r,"  Picard 20"); return());
  if(rho != 19 || #primes != 2, error("unmatched bounds for ",label));
  my(c = apply(p -> reduction_class(E,r,p),primes));
  if(c[1] == c[2], error("equal reduction squareclasses for ",label));
  print(label,"  rank ",r,"  Picard 19  primes ",primes,"  squareclasses ",c)
};

load_model(stem) = {
  read(Str(stem,".surface.gp"));
  read(Str(stem,".sections.gp"))
};

check_model(stem, prime_pairs, family = 0) = {
  load_model(stem);
  my(params = [[]]);
  if(family, read(Str(stem,".curve.gp")); params = parameter_points);
  for(i = 1, #params,
    my(args = concat(['T],params[i]), E = ellinit(call(surface,args)), S = call(sections,args));
    my(r = matrank(height_matrix(E,S,node_corrections(E))));
    certify(Str(stem," ",params[i]), E, r, prime_pairs[i]))
};

check_x27() = {
  load_model("27/QT/27");
  my(t = 'T, E = ellinit(surface(t)), P = sections(t)[1], Q = [(3*t^3+1)/4,(9*t^3-1)/8]);
  if(!ellisoncurve(E,Q) || E.c4 || -E.c6/864 != -27/64*t^3*(t^3-1)^2, error("X27 equation"));
  \\ Multiplication by 6 clears the I0* and IV component groups.
  my(G = height_matrix(E,apply(R -> ellmul(E,R,6),[P,Q]),[])/36);
  if(G != [2/3,1;1,3], error("X27 height pairing"));
  my(z = Mod('z,'z^2+'z+1), rotated = subst(P,t,z*t));
  my(orbit = [P,rotated,[z*P[1],P[2]],[z*rotated[1],rotated[2]]]);
  if(!vecmin(apply(R -> ellisoncurve(E,R),orbit)) ||
     4^2*3^3*matdet(height_matrix(E,apply(R -> ellmul(E,R,6),orbit),[])/36) != 27,
     error("X27 geometric determinant"));
  print("27/QT/27  saved rank 1  rational rank 2  geometric rank 4  Gram ",G);
  load_model("27/QT/27.1-section-cm03-27-base-change-1");
  E = ellinit(surface(t));
  my(b = -E.c6/864, residual = b/t^5);
  if(E.c4 || type(residual) != "t_POL" || poldegree(residual) != 2 ||
     !polcoef(residual,0) || !poldisc(residual), error("expected two II* and two II fibers"));
  P = sections(t)[1];
  if(matdet(height_matrix(E,[P,[z*P[1],P[2]]],[])) != 27, error("CM determinant"));
  print("27/QT/27 CM base change  rational rank 1  geometric rank 2");
  load_model("27/QT/27.1-section-schuett-torsion-3");
  E = ellinit(surface(t));
  my(S = sections(t));
  if(!vecmin(apply(R -> ellisoncurve(E,R),S)) || ellmul(E,S[1],3) != [0] ||
     ellorder(ellinit(surface(2)),sections(2)[2]), error("Schuett section orders"));
  certify("27/QT/27 Schuett",E,1,[])
};

check_x8() = {
  my(stem = "8/QCT/8");
  load_model(stem); read(Str(stem,".curve.gp"));
  my(generic = ellinit(surface('T,varlower("coefficient_u",'T))));
  if(root_rank(generic) != 16 || valuation(generic.disc,'T) != 7 ||
     poldegree(generic.disc) != 13, error("expected generic I7 and I11 fibers"));
  my(primes = [[5,11],[5,17],[17,29]]);
  for(i = 1, #parameter_points,
    my(u = parameter_points[i][1], E = ellinit(surface('T,u)));
    if(root_rank(E) != 16 || !ellisoncurve(E,sections('T,u)[1]) ||
       ellorder(ellinit(surface(2,u)),sections(2,u)[1]), error("X8 lower bound"));
    my(c = apply(p -> picard_reduction(54*u,p)[6],primes[i]));
    if(c[1] == c[2], error("X8 reduction comparison"));
    print(stem," point ",i,"  rank 1  Picard 19  primes ",primes[i],"  squareclasses ",c))
};

check_neighbor_model(source_stem, stem, disc, rank, finite_nodes, primes) = {
  read(Str(stem,".pencil.gp"));
  my(T = 'T, t = varhigher("old_base",T), v = varhigher("quartic_w",t));
  my(params = pencil_parameters(T), [weights,offset,slope,t0,q,u] = params);
  load_model(source_stem);
  my(source = surface(t), pencil = neighbor_pencil(t,T,source,sections(t),params));
  \\ Test both maps in the function field, with both bases indeterminate.
  my(w = Mod(v,v^2-pencil[1]), P = neighbor_to_original(w,pencil,source));
  if(!ellisoncurve(ellinit(source),P) || neighbor_from_original(P,T,pencil,source,slope) != [T,w],
     error("original birational map for ",stem));

  load_model(stem);
  my(target = surface(T), E = ellinit(target), S = sections(T));
  my(coeff = neighbor_quartic_coefficients(t,pencil[1],t0,q));
  P = neighbor_to_weierstrass(t,w,coeff,target,t0,u);
  if(!ellisoncurve(E,P) || neighbor_from_weierstrass(P,coeff,target,t0,u) != [t,w],
     error("new birational map for ",stem));

  \\ Each specified finite fiber and infinity is I2; the other zeros are simple.
  my(R = #finite_nodes+1, repeated = prod(i=1,#finite_nodes,T-finite_nodes[i]));
  my(residual = E.disc/repeated^2);
  if(type(residual) != "t_POL" || poldegree(residual) != 24-2*R ||
     poldegree(gcd(residual,repeated)) > 0 || poldegree(gcd(residual,deriv(residual))) > 0 ||
     root_rank(E) != R || 17-R != rank, error("fiber configuration for ",stem));
  my(G = height_matrix(E,S,node_corrections(E)));
  if(#S != rank || 2^R*matdet(G) != disc, error("basis determinant for ",stem));
  certify(stem,E,rank,primes)
};

run_audit() = {
  check_x8(); check_x27();
  check_model("440/QT/440",[[103,229]]);
  check_neighbor_model("440/QT/440","440/QT/440.13",440,13,[0,12,13/14],[103,229]);
  check_model("552/QT/552",[[127,137]]);
  check_neighbor_model("552/QT/552","552/QT/552.14",552,14,[0,26],[127,137]);
  check_model("588/QT/588",[[107,109]]);
  check_neighbor_model("588/QT/588","588/QT/588.13",588,13,[0,4,1/5],[107,109]);
  check_neighbor_model("588/QT/588.13","588/QT/588.14",588,14,[0,-14],[107,109]);
  check_neighbor_model("588/QT/588.13","588/QT/588.15",588,15,[0],[107,109]);
  for(i = 1, 3,
    my(model = ["808","808.9-sections-model-01","808.9-sections-model-02"][i]);
    check_model(Str("808/QT/",model),[[163,191]]));
  check_neighbor_model("808/QT/808","808/QT/808.14",808,14,[0,8/19],[163,191]);
  check_neighbor_model("808/QT/808.14","808/QT/808.15",808,15,[0],[163,191]);
  check_neighbor_model("808/QT/808.14","808/QT/808.16",808,16,[],[163,191]);
  for(i = 1, 2,
    my(suffix = Str("-model-0",i), mid = Str("808/QT/808.14",suffix));
    check_neighbor_model(Str("808/QT/808.9-sections",suffix),mid,808,14,[0,[42/29,67/32][i]],[163,191]);
    check_neighbor_model(mid,Str("808/QT/808.15",suffix),808,15,[0],[[163,191],[137,191]][i]));
  check_model("1008/QT/1008",[[137,151]]);
  check_model("1020/QCT/1020",[[139,157],[131,139],[],[131,139]],1);
  check_model("1032/QT/1032",[[167,181]]);
  check_model("1032/QCT/1032",vector(4,i,[167,181]),1);
  check_model("1092/QCT/1092",vector(4,i,[233,241]),1);
  check_model("1152/QT/1152.17-u4-v4",[[229,233]]);
  check_model("1152/QT/1152.17-u4-vm7",[[229,233]]);
  check_model("1152/QCT/1152",[[229,233],[229,233],[],[]],1);
  read("curves/neighbors/1152-data.gp");
  my(models = [published_4239,published_3900,published_6782]);
  for(i = 1, #models,
    my(E = ellinit(models[i]('T)));
    print("X1152 neighbor #",[4239,3900,6782][i],"  rank ",19-2-root_rank(E)));
  check_fibration_comparison()
};
read("two-neighbor.gp");
read("verify-fibrations.gp");
iferr(run_audit(), err, print(err); quit(1));
