\\ Generate the norm-one test matrices used by unimodular_neighbor_fold.py.
\\ The integral basis of E=Q(z-z^-1) is computed without a class group.
\\ The automorphism z -> -z^-1 fixes precisely the integer vectors spanned
\\ by 1 and b_j=z^j-(-1)^j z^(n-j), 1<=j<n/2, in Z[z]. Their squared
\\ lengths are 1,2,...,2. Since O_E=O_K intersect E, this basis is complete.

basisvalues(z,n) = vector(n/2, j, if(j==1, 1, z^(j-1)-(-1)^(j-1)*z^(n-j+1)));

\\ Basis of the kernel of one nonzero row modulo p.
rowkernel(check,p) = {
  my(size=#check, pivot=1, change=matid(size));
  while(pivot<=size && check[pivot]%p==0, pivot++);
  if(pivot>size, error("degenerate residue check"));
  for(j=1,size,
    if(j!=pivot, change[pivot,j]=lift(-Mod(check[j],p)/Mod(check[pivot],p)))
  );
  change[pivot,pivot]=p;
  return(change);
};

emitgram(n,p,root) = {
  my(m=n/2, w=Mod(root,p), signs, evals, delta, pivot, first, liftroot);
  my(weights, second, basis, gram, red);
  \\ On E the exponents u and n-u give equal evaluation. The following
  \\ list chooses one representative of every pair, starting at Q. The
  \\ first representative in its second half is -w, conjugate to Q on E.
  signs=vector(m,i,if(i<=m/2,2*i-1,n+2*(i-m/2)-1));
  evals=Mat(vector(m,i,basisvalues(w^signs[i],n)~))~;
  if(matdet(evals)==0, error("duplicate or missing embedding"));
  delta=lift((evals^(-1))[,m/2+1]);
  pivot=1; while(delta[pivot]%p==0,pivot++);
  delta=lift(Mod(1,p)/delta[pivot]*delta);
  if(delta[pivot]!=1,error("delta normalization"));
  \\ Mod p all components of p*(Q/bar Q) vanish except at bar Q.
  first=p*matid(m);first[,pivot]=delta;
  \\ The remaining condition is order two at Q. Its p-adic embedding
  \\ lifts the native root through X^n+1. Evaluate the columns of first
  \\ there, divide exactly by p and impose one additional mod-p check.
  liftroot=lift(w)+p*lift(-Mod((lift(Mod(root,p^2)^n)+1)/p,p)/(n*w^(n-1)));
  if(lift(Mod(liftroot,p^2)^n)!=p^2-1,error("Hensel lift"));
  weights=lift(basisvalues(Mod(liftroot,p^2),n)*first);
  if(denominator(weights/p)!=1,error("required divisibility by p"));
  second=rowkernel(weights/p,p);basis=first*second;
  if(abs(matdet(basis))!=p^m,error("ideal index"));
  gram=basis~*matdiagonal(concat([1],vector(m-1,j,2)))*basis/p^2;
  if(denominator(gram)!=1 || matdet(gram)!=2^(m-1),error("norm Gram"));
  red=qflllgram(gram);
  if(abs(matdet(red))!=1,error("non-unimodular reduction"));
  gram=red~*gram*red;
  print([p,root,vector(m,j,Vec(gram[j,]))])
};

{forprime(p=2^16,2^17,
  if((p-1)%128==0, emitgram(64,p,lift(znprimroot(p)^((p-1)/128))))
)};

\\ A separate positive control checks the very same lattice construction.
emitgram(64,47001601,1191336);
