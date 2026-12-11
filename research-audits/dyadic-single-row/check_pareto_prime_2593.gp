\\ Exact degree-16 check. Run: gp -q check_pareto_prime_2593.gp
\\ A field element is totally positive iff its negation's characteristic
\\ polynomial has all positive coefficients, since all roots are real here.
z = Mod(x, x^16+1);
star(a) = subst(lift(a), x, z^-1);
profile(a) = a*star(a);
totpos(a) = vecmin(Vec(charpoly(-a))) > 0;
require(ok, msg) = if(!ok, error(msg));

{
  w = -1 + z^9 - z^10 + z^14 - z^15;
  f = 1 + z^15;
  v = 1 + z^5 + z^15;
  hw = profile(w);
  p = norm(w);
  require(p == 2593 && isprime(p), "wrong norm or composite norm");
  require(valuation(p-1, 2) == 5, "wrong residue-degree tower");
  require(polcoef(lift(hw), 0) == 5, "wrong coefficient-energy cap");

  \\ Every nonzero coefficient word of squared length at most four is
  \\ either a single coefficient of magnitude two, or at most four signs.
  \\ Its signed rotation orbit has a representative with +1 at index zero
  \\ in the latter case. Rotation preserves the entire Hermitian profile.
  readings = List([4]);
  for(k = 1, 4,
    forsubset([15, k-1], positions,
      for(mask = 0, 2^(k-1)-1,
        a = 1 + sum(i = 1, k-1, (1-2*bittest(mask,i-1))*z^positions[i]);
        listput(readings, lift(profile(a)));
      );
    );
  );
  distinct = Set(Vec(readings));
  strict = 0;
  for(j = 1, #distinct, strict += totpos(hw-Mod(distinct[j],x^16+1)));
  require(#distinct == 594 && strict == 0, "Pareto enumeration mismatch");

  delta = 160*hw - 21*(1 + 6*profile(f) + profile(v));
  require(totpos(delta), "convex domination failed");
  cp = charpoly(-delta);
  fac = factor(cp);
  require(matsize(fac) == [1,2] && fac[1,2] == 2, "unexpected polynomial");
  for(e = 5, 17,
    require(znorder(Mod(p,2^e))==2^(e-5), "residue-degree check failed");
  );
  print("degree=16, N(w)=",p,", q0(w)=5, low signed patterns=",#readings);
  print("distinct low profiles=",#distinct,", strict dominators=",strict);
  print("5% gap certified. charpoly(-delta) is the square of ",fac[1,1]);
}
