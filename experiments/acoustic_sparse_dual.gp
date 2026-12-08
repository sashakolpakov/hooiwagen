\\ Exact dual first shells of the protected nearest-neighbor family.
\\ From the repository root: gp -q -f -s 256M experiments/acoustic_sparse_dual.gp
read("experiments/exact_gram_ball.gp");

primal_from_probe(n,cap,G,J,z)={
  my(W=matrix(n,n),v=z);
  for(j=1,n,W[,j]=v;v=J*v);
  my(reverse=matrix(n,n,i,j,if(i+j==n+1,1,0)),V=(W~)^-1*reverse);
  if(matdet(W)==0,error("dependent rotation orbit"));
  reduction=matid(n);tri=qfgaussred(V~*G*V);
  coords=vector(n)~;hits=List();visit(n,cap);
  my(leaves=Vec(hits),physical=select(x->denominator(x)==1,apply(a->V*a,leaves)));
  if(Set(physical)!=Set(ball(G,cap)),error("native ball mismatch"));
  print("n=",n,"  primal cap=",cap,"  dual-orbit index=",abs(matdet(W)),"  reciprocal leaves=",#leaves,
        "  native full-ball words=",#physical);
};

dual_shell(n,A)={
  my(B=2^n,eye=matid(n),J=matconcat([eye[,2..n],-eye[,1]]),D=eye-J);
  my(G=A*eye-B*(J+J~),Q=B*G^-1,Qint=Q*denominator(Q));
  my(U=qflllgram(Qint),inc=vecmin(vector(n,j,U[,j]~*Q*U[,j])));
  my(words=ball(Qint,inc*denominator(Q)),best=inc,rows=List());
  for(j=1,#words,
    my(z=words[j]);
    if(z!=0*z,best=min(best,z~*Q*z)));
  my(phys=D^-1,detG=matdet(G),probe=0);
  for(j=1,#words,
    my(z=words[j]);
    if(z~*Q*z!=best,next);
    my(r=phys~*z);
    if(D~*r!=z,error("wrong difference-dual coordinates"));
    if(r~*r>best,error("coefficient lower bound"));
    if(type(probe)=="t_INT",probe=z);
    listput(rows,[r~*r,#select(t->t!=0,Vec(r)),denominator(r)]));
  my(f=10^6*best/B);
  my(normalized=sqrtnint((numerator(f)^n*detG)\denominator(f)^n,n));
  print("n=",n,"  floor(1e6*normalized_dual_min)=",normalized,
        "  orbit_words=",#rows,"  [coefficient norm, support, denominator]=",Set(Vec(rows)));
  if(n==8,primal_from_probe(n,2*B,G,J,probe);primal_from_probe(n,167,G,J,2*probe));
};

dual_shell(8,475);
dual_shell(16,128555);
dual_shell(32,8548571711);
