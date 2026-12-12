\\ Run with gp -q -f -s 256000000 experiments/dyadic_norm_support.gp.
\\ The finite solver checks the original norm fiber by all sixteen allocations.

ck(ok,msg)=if(!ok,print("FAILED ",msg);quit(1));
act(t,e,z)=subst(lift(t),'z,z^(e%128));
mat_act(e)=matrix(n,n,i,j,polcoef(lift(act(z^(j-1),e,z)),i-1,'z));
ideal_act(C,E)=idealhnf(nf,zb^-1*E*zb*C);
powcol(t)=vector(n,j,polcoef(lift(t),j-1,'z))~;

support_run()={
  n=64;my(pol='z^n+1);z=Mod('z,pol);nf=nfinit(pol);
  zb=matrix(n,n,i,j,polcoef(nf.zk[j],i-1,'z));
  my(bar=mat_act(-1),rho=mat_act(-(n+1)),p=641,q=193,r=Mod(243,p),s=Mod(105,q));
  ck(isprime(p) && isprime(q) && r^64==-1 && s^32==-1,"primitive roots");
  my(P=vector(4),B=vector(4),roots=List(),A=matid(n));
  for(j=1,3,P[j]=idealhnf(nf,p,'z-lift(r^(2*j-1)));
    listput(roots,r^(2*j-1));listput(roots,r^(-(2*j-1))));
  for(j=1,#roots,ck(!setsearch(Set(Vec(roots)),-roots[j]),"no root half-turn at 641"));
  ck(s!=-s && s!=-1/s,"no root half-turn at 193 in degree 32");
  P[4]=idealhnf(nf,q,'z^2-lift(s));
  for(j=1,4,B[j]=ideal_act(P[j],bar);A=idealmul(nf,A,P[j]);
    ck(idealnorm(nf,P[j])==if(j==4,q^2,p) && P[j]!=B[j],"individual prime norm"));
  my(I=idealinv(nf,A),D=idealinv(nf,idealmul(nf,I,ideal_act(I,bar))));
  my(J=idealmul(nf,I,ideal_act(I,rho)),T=idealmul(nf,P[4],B[4]));
  ck(idealmul(nf,A,ideal_act(A,bar))==D,"supplied cofactor product");
  my(X=p^3*q^2);ck(idealnorm(nf,D)==X^2 && X^2>2^n,"raw threshold above two");
  ck(40^64>21^64*(p^3)^2 && 40^32>21^32*q^2,"two moving radius tests");
  my(base=zb*idealmul(nf,J,T),unit=powcol(z^0));
  my(shift=base*lift(Mod(base^-1*unit,2)),invd=(2*base)^-1);
  \\ A unit-norm parent generator would have a unit-norm relative norm below.
  my(low=nfinit('y^32+1),lb=matrix(32,32,i,j,polcoef(low.zk[j],i-1,'y)));
  my(lp=vector(4),lq=vector(4),la=matid(32));
  for(j=1,4,my(ell=if(j==4,q,p),at=if(j==4,s,r^(2*(2*j-1))),f=if(j==4,2,1));
    lp[j]=idealpow(low,idealhnf(low,ell,'y-lift(at)),f);
    lq[j]=idealpow(low,idealhnf(low,ell,'y-lift(1/at)),f);la=idealmul(low,la,lp[j]));
  my(wins=0,words=0,tags=List(),rejected=0);
  for(mask=0,15,
    my(C=matid(n));for(j=1,4,C=idealmul(nf,C,if(bittest(mask,j-1),B[j],P[j])));
    my(quot=idealdiv(nf,idealmul(nf,C,ideal_act(C,rho)),T));
    ck(denominator(quot)==1 && idealnorm(nf,quot)==p^6,"forced tag factors for every allocation");
    my(c0=matid(32));for(j=1,4,c0=idealmul(low,c0,if(bittest(mask,j-1),lq[j],lp[j])));
    my(v0=lb*idealdiv(low,c0,la),l0=v0*qflll(v0));
    if(qfminim(l0~*l0,1,,2)[1]==0,rejected++;next);
    my(V=zb*idealmul(nf,I,C),u=qflll(V),L=V*u,gram=L~*L);
    ck(denominator(gram)==1 && matdet(gram)==1,"reference unit-norm lattice");
    my(out=qfminim(gram,1,,2),rays=out[3]);
    if(out[1],wins++;ck(out[1]==2*n,"one signed rotation orbit in an allocated ideal"));
    for(k=1,matsize(rays)[2],
      my(x=Mod(Polrev(L*rays[,k],'z),pol),y=x*act(x,-(n+1),z));
      ck(x*act(x,-1,z)==1 && denominator((zb*I)^-1*powcol(x))==1,"original word");
      ck(y*act(y,-1,z)==1 && denominator(invd*(powcol(y)-shift))==1,"enlarged tag coset");
      ck(x==y*act(x,n+1,z),"half-field line");listput(tags,y));words+=out[1]);
  ck(rejected==15 && wins==1 && words==128,"root word count");
  print("degree=64 raw_X=",X," original_above_2=1 moving_X=[",p^3,",",q,
    "] gamma=21/20 raw_allocations=16 lower_norm_exclusions=",rejected,
    " feasible_allocations=",wins," words=",words,
    " distinct_true_root_tags=",#Set(Vec(tags)));
};

local_run(nloc)={
  my(poly=Mod(1,2)*('z^nloc+1),z0=Mod('z,poly),pi=1+z0);
  my(rows=List(),vals=List());
  forstep(k=5,nloc-3,4,
    my(a=1+pi^k,t=a/(1+(1+z0^-1)^k),dt=z0*subst(deriv(lift(t),'z),'z,z0)/t);
    my(v=vector(nloc,i,Mod(polcoef(lift(dt),i-1,'z),2))~);
    listput(rows,v);listput(vals,dt);
    my(p4=Mod(1,4)*('z^nloc+1),z4=Mod('z,p4),a4=1+(1+z4)^k);
    my(invexp=2^(2*nloc-1)-1,abar4=1+(1-z4^(nloc-1))^k);
    my(t4=a4*abar4^invexp,y4=t4*subst(lift(t4),'z,-z4)^invexp);
    ck(y4==1+2*Mod(liftall(lift(dt)),p4),"actual mod-4 tag equals the logarithmic derivative"));
  my(rank=matrank(Mat(Vec(rows))));ck(rank==nloc/4-1,"independent local classes");
  print("local_degree=",nloc," certified_mod4_residues_at_least=",2^rank);
};

support_run();
for(k=3,6,local_run(2^k));
