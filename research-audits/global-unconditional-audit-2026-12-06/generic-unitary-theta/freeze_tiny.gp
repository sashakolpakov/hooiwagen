\\ Independent ideal-arithmetic fixture generation: no shortest-vector routine.
check(ok, message) = if(!ok, error(message));
emit(name,n,K,I,N) = {
  my(C=matrix(n,n,i,j,polcoef(lift(K.zk[j]),i-1)), T=C*I, d=denominator(T), G=T~*T);
  check(denominator(G)==1 && matdet(G)==1,"integral unimodular physical Gram");
  check(idealnorm(K,idealintersect(K,I,matid(n)))==N,"intersection index");
  print("BEGIN ",name); print(n); print(d); print(N);
  for(i=1,n,print(Vec((d*T)[i,])));
  print("END");
};
run() = {
  my(K=nfinit(x^4+1),z=Mod(x,K.pol));
  my(P17=idealhnf(K,17,z-2),B17=idealhnf(K,17,1/z-2));
  my(P41=idealhnf(K,41,z-3),B41=idealhnf(K,41,1/z-3));
  emit("n4_distinct_primes_17_41",4,K,idealmul(K,idealdiv(K,P17,B17),idealdiv(K,P41,B41)),697);
  my(Q17=idealhnf(K,17,z-8),C17=idealhnf(K,17,1/z-8));
  emit("n4_two_pairs_p17",4,K,idealmul(K,idealdiv(K,P17,B17),idealdiv(K,Q17,C17)),289);
  K=nfinit(x^8+1);z=Mod(x,K.pol);
  my(f=x^2+x+6,P=idealhnf(K,7,subst(f,x,z)),Pbar=idealhnf(K,7,subst(f,x,1/z)));
  check(idealnorm(K,P)==49 && idealnorm(K,Pbar)==49 && P!=Pbar,"residue-degree-two pair");
  emit("n8_residue_degree_two_p7",8,K,idealdiv(K,P,Pbar),49);
};
iferr(run(),err,print(err);quit(1));quit;
