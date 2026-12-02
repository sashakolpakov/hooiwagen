\\ Run from the repository root with gp -q experiments/relevant_pair_budget.gp.
default(parisizemax,134217728);
read("experiments/agreement_window.gp");

native_signed_pool(p,omega,Bas) = {
  my(d=matsize(Bas)[1],z=Mod(x,x^d+1),Ib=matid(d));
  my(synd=vector(d,i,lift(Mod(omega,p)^(i-1))));
  if(abs(matdet(Bas))!=p || (synd*Bas)%p!=0,error("wrong starting basis"));
  \\ A two-coordinate, input-only Gauss/LLL search supplies a certifiably admissible rank-one frame.
  my(block=matrix(d,2));block[1,1]=p;block[1,2]=-centerlift(Mod(omega,p));block[2,2]=1;
  my(R=block*qflll(block,1),v=R[,1],a=Mod(Polrev(Vec(v)),x^d+1),T2=norml2(v));
  if(T2<=0 || T2>(16*d)^2,error("finite substitute for short first word failed")); \\ mu >=1
  my(Y=matrix(d,d,i,j,polcoef(lift(z^(j-1)*a),i-1)));
  if(!matdet(Y) || (synd*Y)%p!=0,error("frame membership or independence"));
  for(j=1,d,if(norml2(Y[,j])!=T2,error("rotation length")));
  my(C2=16*d^4*T2,t=1);while(t^2<C2,t*=2);
  if(t^2>=4*C2,error("orthogonal target interval"));
  my(A=Y*round(Y^-1*(t*Ib)),G=A~*A,Ai=A^-1);
  if((synd*A)%p!=0 || qfsign(4*G-C2*Ib)[2] || qfsign(9*C2*Ib-G)[2],error("physical singular values"));
  my(N=abs(matdet(A))/p);
  if(denominator(N)!=1 || N<1,error("sublattice index"));
  my(J=if(N==1,0,logint(N-1,2)+1),m0=d*J,H=(35*m0*d+20*d)*C2);
  my(bins=vector(d,i,vector(J,j,0)),used=List(),w=0,rep=0);
  for(i=1,d,
    for(j=1,J,
      w=2^(j-1)*Bas[,i];rep=w-A*round(Ai*w);
      if((synd*rep)%p!=0 || 4*norml2(rep)>9*C2*d,error("representative bound or membership"));
      if(vecmax(apply(abs,Vec(Ai*rep)))>1/2,error("not coordinate centered"));
      bins[i][j]=rep;if(rep!=0,listput(used,rep);listput(used,-rep));
    );
    listput(used,A[,i]);listput(used,-A[,i]);
  );
  return([A,Ai,N,J,m0,H,bins,Set(Vec(used)),C2,T2]);
};
verify_pool(pool,Bas,targets) = {
  my(A=pool[1],Ai=pool[2],N=pool[3],J=pool[4],m0=pool[5],H=pool[6],bins=pool[7],atoms=pool[8],C2=pool[9]);
  my(d=matsize(A)[1],Bi=Bas^-1,maxcost=0,maxt=0,used_residual=0);
  foreach(targets,f,
    my(coeff=Bi*f,partial=0*f,cost=0,number=0);
    if(denominator(coeff)!=1,error("nonintegral original labels"));
    for(i=1,d,my(k=coeff[i]%N);
      for(j=1,J,if(bittest(k,j-1),my(u=bins[i][j]);if(u!=0 && !setsearch(atoms,u),error("missing digit"));
        partial+=u;cost+=norml2(u);number++;
      ));
    );
    my(beta=Ai*(f-partial));
    if(denominator(beta)!=1 || number>m0,error("wrong modular representation"));
    my(L1=vecsum(apply(abs,Vec(beta))));used_residual+=L1>0;
    if(max(0,L1-3*m0*d)^2>4*d,error("residual coefficient bound"));
    my(total=partial);
    for(j=1,d,if(beta[j],my(u=sign(beta[j])*A[,j]);if(!setsearch(atoms,u),error("missing signed residual"));
      total+=abs(beta[j])*u;cost+=abs(beta[j])*norml2(u);
    ));
    if(total!=f || cost>H,error("exact equality or cap failed"));
    maxcost=max(maxcost,cost);maxt=max(maxt,number+L1);
  );
  print("PASS: distinct signed atoms ",#atoms,", largest tested expression cost ",maxcost,", largest number of terms ",maxt,", nonzero residual count ",used_residual);
};
run_fixture() = {
  my(d=16,p=1889,omega=1456,B=matid(d));B[1,1]=p;
  for(j=2,d,B[1,j]=-centerlift(Mod(omega,p)^(j-1)));
  my(Bt=B);Bt[,2]+=2^150*Bt[,1];
  \\ Both pools and the numerical cap are fixed before the target search.
  my(pool=native_signed_pool(p,omega,B),sheared=native_signed_pool(p,omega,Bt));
  if(pool[9]!=sheared[9] || pool[6]!=sheared[6] || pool[3]!=sheared[3],error("height changed cap"));
  my(LL=B*qflll(B,1),sv=window_shortest(LL,norml2(LL[,1])),targets=sv[2]);
  if(#targets!=64 || sv[1]!=5,error("native minimum or shell count failed"));
  print("input-only T^2=",pool[10],", C^2=",pool[9],", log2 index ceil=",pool[4],", m0=",pool[5],", H=",pool[6]);
  verify_pool(pool,B,targets);verify_pool(sheared,Bt,targets);
  print("PASS: ",#targets," original minima and a 150-bit unimodular shear; exact index N=",pool[3]);
};
iferr(run_fixture(),E,print(E);quit(1));
