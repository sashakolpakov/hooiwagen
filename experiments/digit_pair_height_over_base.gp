\\ gp -q -f -s 256000000 experiments/digit_pair_height_over_base.gp
\\ Exact cycle-window CVP against independent physical-basis translated LDL.
require(ok,msg)=if(!ok,error(msg));
norm2(v)=v~*v;
negashift(n)=matrix(n,n,i,j,(i==j+1)-(j==n && i==1));
centered(a,q)=(a+q\2)%q-q\2;

gauss_pair(q,c)={
  my(u=[1,centered(c,q)]~,v=[0,q]~);
  while(1,
    if(norm2(u)>norm2(v),my(tmp=u);u=v;v=tmp);
    my(s=u~*v);
    if(2*abs(s)<=norm2(u),break);
    v-=round(s/norm2(u))*u);
  if(u[1]<0,u=-u);u;
};

short_slope(n,t,A)={
  my(q=t^n+1,result=[],best=q);
  for(j=0,n-1,
    my(pair=gauss_pair(q,A*t^j),M=norm2(pair));
    if(M<best && gcd(pair[1],pair[2])==1,
      require((pair[2]-pair[1]*A*t^j)%q==0 && gcd(pair[1],q)==1,"primitive projective lift");
      best=M;result=[j,pair[1],pair[2]]));
  result;
};

\\ Return cost, number of tied points, and one point at this site.
site(a,b,bez,z,X,Y)={
  my(e=z*bez[1],f=z*bez[2],M=a^2+b^2,c=(b*(X-e)-a*(Y-f))/M);
  my(k=floor(c),ties=1);
  if(c-k>1/2,k++,if(c-k==1/2,ties=2));
  my(u=e+b*k,v=f-a*k);
  require(a*u+b*v==z,"local equation");
  [(X-u)^2+(Y-v)^2,ties,u,v];
};

decode(n,t,A,s,target,param)={
  my(q=t^n+1,J=negashift(n),D=t*matid(n)-J);
  my(j=param[1],a=param[2],b=param[3],M=a^2+b^2,bez=bezout(a,b));
  my(X=target[1..n],Y=J^(-j)*target[n+1..2*n]);
  my(s0=centered(a*s,q),aff=vector(n,i,if(i==1,s0,0))~);
  my(center=D^-1*(a*X+b*Y-aff),k=ceil(M/(t+1)));
  my(rad=(k*(t^2+1)/2+M^2/(4*k))/(t-1)^2);
  my(lo=vector(n,i,ceil(center[i]-rad)),w=vector(n,i,floor(center[i]+rad)-lo[i]+1));
  my(table=vector(n,i,
    my(h=if(i==1,n,i-1));
    matrix(w[h],w[i],P,U,
      my(l=lo[h]+P-1,r=lo[i]+U-1,z=t*r+if(i==1,l+s0,-l));
      site(a,b,bez,z,X[i],Y[i]))));
  my(best=-1,ties=0,winner=[]);
  for(anchor=1,w[n],
    my(prev=vector(w[n],i,-1),ways=vector(w[n]),parents=vector(n));
    prev[anchor]=0;ways[anchor]=1;
    for(i=1,n,
      my(cost=vector(w[i],h,-1),cnt=vector(w[i]),par=vector(w[i]));
      for(P=1,#prev,if(prev[P]<0,next);
        for(U=1,w[i],
          my(entry=table[i][P,U],candidate=prev[P]+entry[1]);
          if(cost[U]<0 || candidate<cost[U],
            cost[U]=candidate;cnt[U]=0;par[U]=P);
          if(candidate==cost[U],cnt[U]+=ways[P]*entry[2])));
      parents[i]=par;prev=cost;ways=cnt);
    my(value=prev[anchor]);
    if(best<0 || value<best,
      best=value;ties=0;
      my(Xw=vector(n)~,Yw=vector(n)~,U=anchor);
      forstep(i=n,1,-1,my(P=parents[i][U],z=table[i][P,U]);Xw[i]=z[3];Yw[i]=z[4];U=P);
      require(U==anchor,"closed signed cycle");
      winner=concat(Xw,J^j*Yw));
    if(value==best,ties+=ways[anchor]));
  require(norm2(winner-target)==best,"returned rational energy");
  require(sum(i=1,n,t^(i-1)*(winner[i]+A*winner[n+i]))%q==s%q,"original syndrome");
  my(u=D^-1*(a*winner[1..n]+b*J^(-j)*winner[n+1..2*n]-aff));
  require(denominator(u)==1 && vecmax(abs(u-center))<=rad,"carry window witness");
  [best,ties,vecmax(w),winner,vecmax(abs(u-center))>1/2];
};

ldl_visit(k,spent)={
  if(k==0,
    if(spent<dbest,dbest=spent;dcount=0);
    if(spent==dbest,dcount++);return());
  my(off=-dcenter[k]+sum(h=k+1,#dpoint,dtri[k,h]*(dpoint[h]-dcenter[h])));
  my(a=numerator(off),b=denominator(off),diag=dtri[k,k]);
  my(r=sqrtint(floor((dbest-spent)*b^2/diag)));
  for(v=ceil((-r-a)/b),floor((r-a)/b),
    my(cost=spent+diag*(v+off)^2);
    if(cost<=dbest,dpoint[k]=v;ldl_visit(k-1,cost)));
};

direct(n,t,A,s,target)={
  my(q=t^n+1,L=matid(2*n),aff=vector(2*n,i,if(i==1,s%q,0))~);
  L[1,1]=q;
  for(i=2,2*n,L[1,i]=centered(-t^((i-1)%n)*if(i<=n,1,A),q));
  require(abs(matdet(L))==q,"physical lattice index");L=L*qflll(L);
  local(dtri=qfgaussred(L~*L),dcenter=L^-1*(target-aff),dpoint=vector(2*n)~);
  forstep(k=2*n,1,-1,
    dpoint[k]=round(dcenter[k]-sum(j=k+1,2*n,dtri[k,j]*(dpoint[j]-dcenter[j]))));
  local(dbest=norm2(aff+L*dpoint-target),dcount=0);ldl_visit(2*n,0);[dbest,dcount];
};

case_checked(n,t,A,s,targets,expected_j)={
  my(param=short_slope(n,t,A));require(#param && param[1]==expected_j,"blind rotation");
  my(maxw=0,summary=List(),nonnearest=0);
  for(k=1,#targets,
    my(r=decode(n,t,A,s,targets[k],param),d=direct(n,t,A,s,targets[k]));
    require([r[1],r[2]]==d,"window vs translated full lattice CVP");
    maxw=max(maxw,r[3]);nonnearest+=r[5];listput(summary,d));
  print("n=",n," t=",t," qbits=",logint(t^n+1,2)+1," j,a,b=",param," M=",param[2]^2+param[3]^2,
        " max window=",maxw," nonnearest=",nonnearest," distance/ties=",Vec(summary));
};
scrambled(n,seed)={
  my(k=seed);
  vector(2*n,i,k=(1103515245*k+12345)%2^31;
    (if(i%3==0,-1,1)*(10^50+seed*i^4)+k)/(7+(i+seed)%11))~;
};
run()={
  my(n=4,t=33,q=t^n+1,A=lift(Mod(7,q)/Mod(3*t,q)));
  case_checked(n,t,A,19281,[scrambled(n,7),scrambled(n,34)],1);
  t=2^20;q=t^n+1;A=lift(Mod(1025,q)/Mod(1024*t^2,q));
  case_checked(n,t,A,-(10^65+39),[scrambled(n,81),scrambled(n,6)],2);
  case_checked(2,3,0,1,[[1,0,1/2,-3/2]~],0);
  my(bad=short_slope(2,3,5));
  require(!#bad,"no primitive under the area threshold");
  my(d=direct(2,3,5,7,[1/3,-1/4,5/7,1/2]~));
  print("no short primitive pair: n=2 t=3 A=5 full-dimensional fallback distance/ties=",d);
};
iferr(run(),err,print(err);quit(1));
quit;
