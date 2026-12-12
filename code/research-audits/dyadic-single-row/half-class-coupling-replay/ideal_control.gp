\\ PARI/GP control. Only the F corner is sent to the general shell enumerator.
check(ok, msg) = if(!ok, error(msg));

run() = {
  my(n = 64, p = 257, K = nfinit(x^64 + 1), z = Mod(x, K.pol));
  my(roots = [9,248,200,57], P = vector(4,j,idealhnf(K,p,z-roots[j])));
  check(isprime(p) && vector(4,j,idealnorm(K,P[j])) == [p,p,p,p], "prime ideals");
  my(UF = idealdiv(K,idealmul(K,P[1],P[2]),idealmul(K,P[3],P[4])));
  my(UE = idealdiv(K,idealmul(K,P[1],P[4]),idealmul(K,P[3],P[2])));
  my(mixed = idealmul(K,UF,UE), cube = matid(n), cases = [cube,UF,UE,mixed]);
  check(mixed == idealpow(K,idealdiv(K,P[1],P[3]),2), "product identity");
  my(coords = matrix(n,n,i,j,polcoef(lift(K.zk[j]),i-1)), first = 0);
  for(j=1,4,
    my(T = coords*cases[j], G = T~*T);
    check(denominator(G)==1 && matdet(G)==1, "integral unimodular Gram");
    if(j==2, my(B = T*qflll(T)); first = B~*B);
  );
  print("PARI ",version()," prime norms ",vector(4,j,idealnorm(K,P[j])));
  print("product ideal equality passed, four physical Grams integral of determinant one");
  my(words=[-1+z^6-z^21-z^53,-1+z^7+z^30-z^40]);
  for(i=1,2,
    my(w=words[i], in_ideal=vector(4,j,idealadd(K,cases[j],w)==cases[j]));
    check(in_ideal==[1,0,0,1], "specific witness membership");
    check(norml2(coords*nfalgtobasis(K,w))==4, "witness energy");
    print("witness ",i," literal membership [R,F,E,FE] ",in_ideal," energy 4");
  );
  my(c2=qfminim(first,2,0)[1], c3=qfminim(first,3,0)[1]);
  check([c2,c3]==[0,2048], "independent F ball");
  print("F ordinary PARI nonzero signed count through 2,3 ",[c2,c3]);
};
iferr(run(), err, print(err); quit(1)); quit;
