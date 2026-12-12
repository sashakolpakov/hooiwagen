\\ gp -q -f -s 512M experiments/hidden_band_metric_recovery.gp
\\ Only the scrambled Gram, scalar and written target enter recover().
read("experiments/exact_gram_ball.gp");
ck(v,msg)=if(!v,error(msg));
sh(n)={my(M=matid(n));matconcat([M[,2..n],-M[,1]])};
multpow(v)={my(n=#v,M=matrix(n,n));M[,1]=v;for(j=2,n,M[,j]=concat([-M[n,j-1]],Vec(M[1..n-1,j-1]))~);M};
aspoly(v)=Polrev(Vec(v),'x);
asvec(f,n)=Vecrev(lift(f),n)~;
atmat(f,T)={my(result=0*T);forstep(j=poldegree(f),0,-1,result=result*T+polcoef(f,j)*matid(matsize(T)[1]));result};
scramble(n)={
  my(S=matid(n));
  forstep(j=1,n-1,2,
    S[j,j]=2; S[j+1,j]=1; S[j,j+1]=3; S[j+1,j+1]=2);
  for(j=1,n,S[,j]+=(-1)^j*S[,1+(j+6)%n]);
  my(order=vecsort(vector(n,j,(13*j)%n),,1));matrix(n,n,i,j,S[i,order[j]])
};

\\ For a hidden unimodular coordinate chart S and G=S' mult(h) S,
\\ p(J)G^-1 integral iff mult(p/h) is integral iff p belongs to hR.
\\ Extract that slice by congruences on only m+1 unknown coefficients.
slice(G,T,m)={
  my(n=matsize(T)[1],Y=matid(n),X=Mod('x,'x^n+1));
  for(j=2,n,Y[,j]=T*Y[,j-1]);
  my(alpha=aspoly((Y~*G*Y)[,1]),invAlpha=1/subst(alpha,'x,X));
  my(V=Y*multpow(asvec(invAlpha,n))*Y~, F=matid(m+1),I=F);
  ck(G*V==matid(n),"field inverse of hidden Gram");
  for(j=1,n,
    my(A=matrix(n,m+1)); A[,1]=V[,j];
    for(k=1,m,A[,k+1]=T*A[,k]);
    my(W=A*F,D=denominator(W));
    if(D!=1,
      my(U=mathnf(concat(D*I,D*W~)));
      F=mathnf(F*(D*U~^-1))));
  my(red=qflll(F),Z=F*red);
  my(Q=Z~*Z,s=ball(Q,Q[1,1]),best=0,bestcost=Q[1,1]+1);
  for(i=1,#s,if(s[i]!=0*s[i] && s[i]~*Q*s[i]<bestcost,best=s[i];bestcost=s[i]~*Q*s[i]));
  ck(type(best)=="t_COL","exact slice SVP");
  aspoly(Z*best)
};

\\ Exact small-degree substitute for the general Lenstra--Silverberg routine.
\\ LLL proposes an orthonormal basis, whose Gram and orbit we verify.
try_model(pol,T,G,w)={
  my(n=matsize(T)[1],X=Mod('x,'x^n+1),h=subst(pol,'x,X)/X^w);
  if(h!=subst(lift(h),'x,X^-1),return(0));
  my(H=atmat(lift(h),T),V=G*H^-1);
  if(denominator(V)!=1 || V!=V~ || qfsign(V)!=[n,0],return(0));
  my(U=qflllgram(V)); if(U~*V*U!=matid(n),return(0));
  my(O=matid(n));O[,1]=U[,1];for(k=2,n,O[,k]=T*O[,k-1]);
  ck(abs(matdet(O))==1 && O~*G*O==multpow(asvec(h,n)),"checked marked generator");
  [h,O]
};

\\ An exact translated-box search under a certified scalar lower bound.
box_cvp(Q,y,lb)={
  my(n=#y,z0=round(y),delta=y-z0,cap=delta~*Q*delta,bs=vector(n));
  for(j=1,n,
    my(D=denominator(y[j]),a=numerator(y[j]),radius=sqrtint(floor(cap*D^2/lb)));
    bs[j]=[ceil((a-radius)/D),floor((a+radius)/D)]);
  my(count=prod(j=1,n,bs[j][2]-bs[j][1]+1),best=cap+1,arg=0,ties=0);
  ck(count<=10000,"finite comparator window too large");
  forvec(z=bs,my(v=y-z~,val=v~*Q*v);
    if(val<best,best=val;arg=z~;ties=1,if(val==best,ties++)));
  [best,arg,ties,count]
};

\\ Finite run of the cyclic width-one trellis on the recovered physical Gram.
band_one(Q,y,lb,nonzero)={
  my(n=#y,e=y-round(y),cap=if(nonzero,Q[1,1],e~*Q*e),bs=vector(n));
  for(j=1,n,
    my(D=denominator(y[j]),a=numerator(y[j]),r=sqrtint(floor(cap*D^2/lb)));
    bs[j]=[ceil((a-r)/D),floor((a+r)/D)]);
  my(best=[]);
  for(first=bs[1][1],bs[1][2],
    my(prev=Map()); mapput(prev,[first,first!=0],Q[1,1]*(first-y[1])^2);
    for(j=2,n,
      my(nextmap=Map(),keys=Vec(prev));
      for(k=1,#keys,
        my(key=keys[k],prior=key[1]-y[j-1],old=mapget(prev,key));
        for(v=bs[j][1],bs[j][2],
          my(z=v-y[j],tag=[v,key[2] || v!=0]);
          my(cost=old+Q[j,j]*z^2+2*Q[j-1,j]*prior*z,earlier);
          if(!mapisdefined(nextmap,tag,&earlier) || cost<earlier,mapput(nextmap,tag,cost))));
      prev=nextmap);
    my(keys=Vec(prev));
    for(k=1,#keys,
      my(key=keys[k]); if(nonzero && !key[2],next);
      my(cost=mapget(prev,key)+2*Q[n,1]*(key[1]-y[n])*(first-y[1]));
      if(type(best)=="t_VEC" || cost<best,best=cost)));
  best
};

\\ Bounded reconstruction, trying small rational polynomial factors g/v
\\ in height order, with coefficient bound 1 in the collision fixture.
recover(G,T,y,w)={
  my(n=matsize(T)[1],m=2*w,X=Mod('x,'x^n+1),p=slice(G,T,m));
  my(vs=List(),gs=List(),trials=0,found=0,bestg,bestv,seen=Map());
  forvec(a=vector(m+1,j,[-1,1]),
    my(u=aspoly(a)); if(u && pollead(u)>0,listput(gs,u);if(p%u==0,listput(vs,u))));
  for(i=1,#vs,
    my(v=vs[i]);
    for(j=1,#gs,
      my(g=gs[j],cand=(p\v)*g);
      if(poldegree(cand)>m || poldegree(cand)<m,next);
      if(polcoef(cand,0)<0,cand=-cand);
      if(Vec(cand)!=Vecrev(Vec(cand)) || mapisdefined(seen,cand),next);
      mapput(seen,cand,1);trials++;
      my(candidate=try_model(cand,T,G,w));
      if(type(candidate)=="t_VEC",found=candidate;bestg=g;bestv=v;break(2))));
  ck(type(found)=="t_VEC","no candidate recovered");
  my(h=found[1],O=found[2],physY=O^-1*y,B=multpow(asvec(h,n)));
  \\ Exact independent costs in the input Gram, without the recovered coordinates.
  \\ With these near-cube fixtures LLL achieves an A I+small Gram in each basis.
  my(U=qflllgram(G),reduced=U~*G*U);
  my(LB=vecmin(vector(n,i,reduced[i,i]-sum(j=1,n,if(j==i,0,abs(reduced[i,j]))))));
  my(UB=vecmin(vector(n,i,reduced[i,i])));
  ck(LB>0 && 2*LB>UB,"independent length-one certificate");
  my(orig=box_cvp(reduced,U^-1*y,LB),CV=orig[1]);
  \\ Physical chart often still needs basis reduction before the same certificate.
  my(W=qflllgram(B),Q=W~*B*W);
  my(LB2=vecmin(vector(n,i,Q[i,i]-sum(j=1,n,if(i==j,0,abs(Q[i,j]))))));
  my(SV=vecmin(vector(n,i,Q[i,i]))); ck(LB2>0 && 2*LB2>SV,"chart SVP certificate");
  my(dec=box_cvp(Q,W^-1*physY,LB2),physZ=W*dec[2]);
  ck(SV==UB && dec[1]==CV && dec[3]==1 && orig[3]==1 && O*physZ==U*orig[2],
     "SVP/CVP and physical witness");
  if(w==1,
    ck(round(physY)!=physZ,"non-rounding CVP instance");
    my(lb=B[1,1]-2*abs(B[1,2]));
    ck(lb>0 && band_one(B,0*physY,lb,1)==SV && band_one(B,physY,lb,0)==CV,
       "cyclic width-one trellises disagree"));

  print("  slice degree=",poldegree(p),", numerator=",bestg,", denominator=",bestv,
        ", palindrome candidates tested=",trials);
  print("  SVP=",SV,", unique CVP squared=",CV,", exact original/chart boxes=",orig[4],"/",dec[4]);
  print("  coordinate rounding optimal in chart: ",round(physY)==physZ);
  if(w==2,ck(poldegree(bestg)>0 && poldegree(bestv)>0,"nontrivial numerator AND denominator")); h
};

run(n,w,C)={
  my(X=Mod('x,'x^n+1),s=1+X+X^-1,h=if(w==1,C+X+X^-1,C*s^2+s));
  my(S=scramble(n),T=S^-1*sh(n)*S,G=S~*multpow(asvec(h,n))*S);
  my(center=vector(n,j,(j%5)-2)~,noise=vector(n,j,if(j==2,1/16,if(j==7,-1/32,0)))~);
  if(w==1,noise=vector(n,j,if(j==2,1/2-1/(10*C),if(j==3,1/2-1/(6*C),0)))~);
  print("n=",n,", width=",w,", parameter bits=",logint(C,2)+1);
  ck(recover(G,T,S^-1*(center+noise),w)==h,"blind recovered metric versus fixture")
};
run(64,1,2^89+17);
run(128,2,2^71+11);
