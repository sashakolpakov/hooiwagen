\\ Run with gp -q -f experiments/frobenius_allocation_support.gp.
\\ The degree-128 minimum is independently certified in native_extended_divisor_cut.py.

check(ok,msg)=if(!ok,print("FAILED ",msg);quit(1));

price_norm(n,p0,root,h)={
  my(poly='x^n+1,hN=norm(h),a=sqrtint(hN),fac,paired=List(),fixed=1);
  check(isprime(p0) && Mod(root,p0)^n==-1 && a^2==hN && a%p0==0,"native norm");
  my(X=a/p0);fac=factor(X);
  for(i=1,matsize(fac)[1],
    my(q=fac[i,1],e=fac[i,2]);
    if(q==2,fixed*=q^e;next);
    check(q!=p0 && (q-1)%(2*n)==0,"foreign split prime");
    my(r=znprimroot(q)^((q-1)/(2*n)),support=List());
    forstep(j=1,2*n-1,2,if(subst(lift(h),'x,r^j)==0,listput(support,j)));
    check(#support==2*e,"distinct prime factors account for the entire norm");
    for(j=1,#support,check(setsearch(Set(Vec(support)),2*n-support[j]),"conjugate pair"));
    for(j=1,e,listput(paired,q)));
  my(qs=vecsort(Vec(paired),,4),res=X/fixed,pins=0);
  while(30^n<=11^n*res^4,pins++;res/=qs[pins]);
  check(pins==2 && qs[1]==67303937 && qs[2]==83969 && #qs==7,"chosen pair count");
  check(res==257^4*11777 && 3^n<X^4 && fixed==2,"before and after radii");
  print("native_degree=",n," raw_cofactor=",X," forced_factor=",fixed,
    " binary_pairs=",#qs," raw_allocations=",2^#qs," boxes=",2^pins,
    " residual=",res," gamma=11/10");
};

local_aut(t,j,z)=subst(lift(t),'x,z^(j%8));
tag(t,rr,z)=t^rr[1]*local_aut(t,3,z)^rr[2];
residue_key(invrel,u)={my(v=invrel*u~);vector(2,i,v[i]-floor(v[i]));};

local_test(p)={
  my(poly=Mod(1,p)*('x^4+1),z=Mod('x,poly),place=factor(poly)[1,1],ts=List());
  for(i=0,p^4-1,
    my(t=Mod(Mod(1,p)*Polrev(vector(4,j,(i\p^(j-1))%p),'x),poly));
    if(t*local_aut(t,7,z)==1,listput(ts,t)));
  my(U=[1,3],s=matrix(2,2));
  for(j=1,2,my(k=(p*U[j])%8,sign=if(k>4,-1,1));
    s[if(k==1 || k==7,1,2),j]=sign);
  my(rel=p*matid(2)-s,invrel=rel^-1,checks=0);
  check(abs(matdet(rel))==#ts,"order of the full local phase group");
  for(a=-6,6,for(b=-(6-abs(a)),6-abs(a),
    my(u=[a,b],one=1,all=1);
    for(i=1,#ts,
      my(y=tag(ts[i],u,z));
      if(y!=1,all=0);if(Mod(lift(y),place)!=1,one=0);
      if(!one && !all,break));
    check(all==one && all==(denominator(invrel*u~)==1),"single prime and signed relation");
    checks++));
  my(bank=[[1,0],[2,0],[3,0],[4,1],[3,2]],geom=List([[0,0]]));
  my(evalmat=matrix(#ts,1+4*#bank));
  for(j=1,#bank,
    my(u=bank[j],v=[u[2],u[1]]);
    listput(geom,u);listput(geom,-u);listput(geom,v);listput(geom,-v));
  check(#Set(Vec(geom))==1+4*#bank,"geometric rows are distinct in characteristic zero");
  for(i=1,#ts,
    evalmat[i,1]=Mod(1,p);
    for(j=1,#bank,
      my(y=lift(tag(ts[i],bank[j],z)));
      for(k=1,4,evalmat[i,1+4*(j-1)+k]=Mod(polcoef(y,k-1),p))));
  my(geomkeys=Set(vector(#geom,i,residue_key(invrel,geom[i]))),rank=matrank(evalmat));
  check(rank==#geomkeys,"affine character rank including the constant coordinate");
  print("p=",p," norm_one_phases=",#ts," single_place_rows=",checks,
        " joint_rank_with_constant=",rank," joint_defect=",#geom-rank);
};

run()={
  my(n=128,z=Mod('x,'x^128+1),f=1+z^4+z^24+z^43-z^99-z^107);
  price_norm(n,7901737729,7763696855,f*subst(lift(f),'x,z^-1));
  forprime(p=3,13,local_test(p));
};
run();
