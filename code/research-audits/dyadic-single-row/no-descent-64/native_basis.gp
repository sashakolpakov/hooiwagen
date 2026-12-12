\\ Alexander Kolpakov. Exact construction only; no lattice reduction or search.
check(ok, msg) = if(!ok, error(msg));
run() = {
  my(n=64, p=257, K=nfinit(x^64+1), z=Mod(x,K.pol));
  my(roots=[9,248,200,57], P=vector(4,j,idealhnf(K,p,z-roots[j])));
  check(isprime(p), "prime");
  check(vector(4,j,idealnorm(K,P[j]))==[p,p,p,p], "prime norms");
  my(UF=idealdiv(K,idealmul(K,P[1],P[2]),idealmul(K,P[3],P[4])));
  my(UE=idealdiv(K,idealmul(K,P[1],P[4]),idealmul(K,P[3],P[2])));
  my(I=idealpow(K,idealdiv(K,P[1],P[3]),2));
  check(I==idealmul(K,UF,UE), "product identity");
  my(coords=matrix(n,n,i,j,polcoef(lift(K.zk[j]),i-1)));
  my(T=coords*I, d=denominator(T), A=d*T);
  check(denominator(T~*T)==1 && matdet(T~*T)==1, "Gram");
  print("PARI_VERSION ",version());
  print1("{\"basis_denominator\":",d,",\"basis_numerator\":[");
  for(i=1,n,
    if(i>1,print1(","));print1("[");
    for(j=1,n,if(j>1,print1(","));print1(A[i,j]));
    print1("]");
  );
  print("]}");
};
iferr(run(),err,print(err);quit(1));quit;
