\\ Candidate reconstruction for nonfree_search.py.  PARI is a proposal
\\ engine: every returned vector is independently checked over Q in Python.
\\ No completeness or certified-class-group claim is made for this script.

rumor_init(n, p, root, conjugate_root) = {
  rumor_pol = x^n + 1;
  rumor_bnf = bnfinit(rumor_pol, 1);
  rumor_nf = rumor_bnf.nf;
  rumor_conj = Mod(-x^(n-1), rumor_pol);
  rumor_p = idealhnf(rumor_nf, p, Mod(x-root, rumor_pol));
  rumor_pb = idealhnf(rumor_nf, p, Mod(x-conjugate_root, rumor_pol));
  rumor_input_ideal = idealdiv(rumor_nf, rumor_p, rumor_pb);
  rumor_fu = rumor_bnf.fu;
  rumor_allocations = 0;
  rumor_principal_proposals = 0;
  rumor_unit_proposals = 0;
  return(1);
};

rumor_bar(a) = nfgaloisapply(rumor_nf, rumor_conj, a);

rumor_generator(a, sigma) = {
  my(answer = bnfisprincipal(rumor_bnf,
                           idealmul(rumor_nf, a, rumor_input_ideal), 1));
  my(gamma, u, coordinates, halfunit = Mod(1, rumor_pol), v);
  rumor_allocations++;
  if(answer[1] != 0*answer[1], return([]));
  rumor_principal_proposals++;
  gamma = nfbasistoalg(rumor_nf, answer[2]);
  if(!gamma, return([]));
  u = sigma/(gamma*rumor_bar(gamma));
  coordinates = bnfisunit(rumor_bnf, u);
  if(#coordinates != #rumor_fu+1, return([]));
  for(j=1, #rumor_fu,
    if(coordinates[j] % 2, return([]));
    halfunit *= rumor_fu[j]^(coordinates[j]/2);
  );
  v = gamma*halfunit;
  if(v*rumor_bar(v) != sigma, return([]));
  rumor_unit_proposals++;
  return(v);
};

rumor_walk_allocations(pairs, i, a, sigma) = {
  my(v, next);
  if(i > #pairs, return(rumor_generator(a, sigma)));
  for(e=0, pairs[i][3],
    next = idealmul(rumor_nf, a,
      idealmul(rumor_nf, idealpow(rumor_nf, pairs[i][1], e),
               idealpow(rumor_nf, pairs[i][2], pairs[i][3]-e)));
    v = rumor_walk_allocations(pairs, i+1, next, sigma);
    if(v != [], return(v));
  );
  return([]);
};

rumor_candidate(coefficients, width_budget) = {
  my(sigma = Mod(Polrev(coefficients), rumor_pol));
  my(factors = idealfactor(rumor_nf, sigma));
  my(pairs = List(), base = idealhnf(rumor_nf, 1), q, qb, other, v);
  my(seen = vector(matsize(factors)[1]), total = 1, forced = 0, width = 0);
  for(i=1, #seen,
    if(seen[i], next);
    q = idealhnf(rumor_nf, factors[i,1]);
    qb = idealhnf(rumor_nf, rumor_bar(q));
    if(q == qb,
      if(factors[i,2] % 2, return([[], #pairs, total, forced, width, 0]));
      base = idealmul(rumor_nf, base,
                      idealpow(rumor_nf, q, factors[i,2]/2));
      seen[i] = 1; forced++;
    ,
      other = 0;
      for(j=i+1, #seen,
        if(idealhnf(rumor_nf, factors[j,1]) == qb, other=j; break));
      if(!other || factors[i,2] != factors[other,2],
        error("Conjugate factor pairing failed"));
      seen[i] = 1; seen[other] = 1;
      listput(pairs, [q, qb, factors[i,2]]);
      total *= factors[i,2]+1;
      width += factors[i,2];
    );
  );
  if(width > width_budget, return([[], #pairs, total, forced, width, 1]));
  v = rumor_walk_allocations(Vec(pairs), 1, base, sigma);
  if(v == [], return([[], #pairs, total, forced, width, 0]));
  return([Vecrev(lift(v), poldegree(rumor_pol)), #pairs, total, forced, width, 0]);
};

rumor_emit(coefficients, width_budget) = {
  my(result = rumor_candidate(coefficients, width_budget), den, num);
  if(result[1] == [],
    print("RUMOR ", [-result[6], result[2], result[3], result[4],
           rumor_allocations, rumor_principal_proposals, rumor_unit_proposals,
           result[5]]);
  ,
    den = denominator(result[1]); num = den*result[1];
    print("RUMOR ", [1, result[2], result[3], result[4],
           rumor_allocations, rumor_principal_proposals, rumor_unit_proposals,
           result[5], den, num]);
  );
};
