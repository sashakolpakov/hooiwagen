\\ GP inputs are only the two supplied integer matrices G and J.
must(ok,msg)=if(!ok,error(msg));
rows(M)=vector(matsize(M)[1],j,Vec(M[j,]));
descend(level,slack)={
  nnodes++;if(level==0,listput(leaves,red*coordDigits);return());
  my(off=sum(j=level+1,dim,tri[level,j]*coordDigits[j]),b=denominator(off),a=numerator(off));
  my(r=sqrtint(floor(slack*b^2/tri[level,level])));
  my(lo=ceil((-r-a)/b),hi=floor((r-a)/b));
  if(hi<lo,ndead++);
  for(v=lo,hi,coordDigits[level]=v;descend(level-1,slack-tri[level,level]*(v+off)^2));
};
decode(G,J)={
  my(N=matsize(G)[1],ident=matid(N),p=2,s=60,rho=49/50,cap=9/50);
  must(G==G~ && denominator(G)==1 && qfsign(G)==[N,0],"invalid Gram");
  must(J^4==-ident && J~*G*J==G,"invalid action");
  my(Q=matconcat([G/(p*s),-rho*ident;-rho*ident,p*s*G^-1]));
  dim=2*N;must(qfsign(Q)==[dim,0],"pair Gram not positive definite");
  red=qflllgram(Q);must(abs(matdet(red))==1,"unimodular LLL");
  tri=qfgaussred(red~*Q*red);coordDigits=vector(dim)~;leaves=List();nnodes=0;ndead=0;descend(dim,cap);
  my(V=Set(Vec(leaves)));must(#V==#leaves,"duplicate leaf");must(setsearch(V,vector(dim)~),"missing zero");
  my(X=Mat(V),U=vecextract(X,vector(N,i,i),vector(#V,i,i)),Z=vecextract(X,vector(N,i,N+i),vector(#V,i,i)));
  my(inds=List(),Us=matrix(N,0),rk=0,attempts=0);
  for(j=1,#V,if(rk<N,attempts++;my(tryU=matconcat([Us,U[,j]]),nr=matrank(tryU));
    if(nr>rk,listput(inds,j);Us=tryU;rk=nr)));
  my(price=vector(#V,j,V[j]~*Q*V[j]));must(vecmax(price)<=cap,"over cap");
  my(ann=matrank(X),answer=[],checks=0);
  if(rk==N,
    my(Zs=vecextract(Z,vector(N,i,i),Vec(inds)),T=p*Zs*Us^-1);
    checks=sum(j=1,#V,T*U[,j]==p*Z[,j]);
    if(ann==N && checks==#V && T==T~ && denominator(T)==1 && qfsign(T)==[N,0] && J~*T*J==T,answer=rows(T)));
  print([nnodes,ndead,#V,ann,rk,attempts,Vec(inds),checks,answer]);
  for(j=1,#V,print([Vec(V[j]),numerator(price[j]),denominator(price[j])]));
};
