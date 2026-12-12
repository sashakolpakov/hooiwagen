\\ Run from repository root: gp -q -f -s 256000000 research-audits/sparse-prime-charts/check.gp
read("experiments/exact_gram_ball.gp");
must(ok,msg)=if(!ok,error(msg));
coeff(x)=Vecrev(lift(x),n)~;
elt(v)=Mod(Polrev(v,'z),phi);
bar(x)=subst(lift(x),'z,1/root);
mult(x)=matconcat(vector(n,j,coeff(x*root^(j-1))));
barideal(A)=idealhnf(field,cb^-1*conjmat*cb*A);

setup(d)={
  n=d;phi='z^n+1;root=Mod('z,phi);field=nfinit(phi);
  cb=matrix(n,n,i,j,polcoef(field.zk[j],i-1));conjmat=matconcat(vector(n,j,coeff(root^(1-j))));
};

\\ Build all integral probes of squared norm three up to a (possibly
\\ repeated) rotation representative, factor every norm, and collect exactly
\\ the prime divisors of every probe. One reproducible anchor per prime.
probe_catalog()={
  my(primes=Map(),profiles=Map(),probeCount=0,trivial=0,norms=Map());
  for(a=1,n-2,for(b=a+1,n-1,forstep(sa=-1,1,2,forstep(sb=-1,1,2,
    my(f=1+sa*root^a+sb*root^b,N=abs(polresultant(phi,lift(f))),fac);
    probeCount++;mapput(profiles,lift(f*bar(f)),1);
    if(!mapisdefined(norms,N,&fac),fac=factor(N);mapput(norms,N,fac));
    if(N==1,trivial++;next);
    my(prod=1);
    for(k=1,matsize(fac)[1],
      my(p=fac[k,1],part=factormod(gcd(Mod(1,p)*phi,Mod(1,p)*lift(f)),p)[,1]);
      prod*=p^fac[k,2];
      for(j=1,#part,
        my(h=lift(part[j]),key=[p^poldegree(h),p,Vec(h)]);
        if(!mapisdefined(primes,key),mapput(primes,key,lift(f)))
      )
    );
    must(prod==N,"rational norm factorization")
  ))));
  print("signed_normalized_probes=",probeCount," unit_norm_probes=",trivial,
        " distinct_norms=",#norms," prime_ideal_divisors=",#primes," norm_profiles=",#profiles);
  [primes,profiles];
};

\\ Solve I = w U, alpha w bar(w)=1. Instead of Lenstra-Silverberg, we
\\ enumerate an exact degree-n ellipsoid in Hom(U,I) for this finite test.
\\ A rejection is complete: every valid w has cost exactly one there.
try_chart(I,alpha,U)={
  my(A=idealdiv(field,I,U),basis=cb*A,H=basis~*mult(alpha)*basis);
  must(denominator(H)==1 && matdet(H)==1,"integral unimodular Hom lattice");
  my(tests=ball(H,1));
  for(i=1,#tests,
    my(w=elt(basis*tests[i]));
    if(w && alpha*w*bar(w)==1 && idealmul(field,w,U)==I,return([w,#tests-1]))
  );0;
};

\\ The selector receives only the scrambled Gram and the scalar action.
select_from_input(G,J)={
  my(C=matid(n));for(j=2,n,C[,j]=J*C[,j-1]);
  must(matdet(C)!=0 && J*C==C*mult(root) && J~*G*J==G,"input field chart");
  my(I=idealhnf(field,cb^-1*C^-1),alpha=elt((C~*G*C)[,1]));
  must(alpha==bar(alpha) && C~*G*C==mult(alpha),"intrinsic metric");
  my(catalog=probe_catalog(),primes=catalog[1],profiles=catalog[2],entries=Mat(primes),keys=vecsort(entries[,1]));
  for(idx=1,#keys,
    my(key=keys[idx],p=key[2],h=Pol(key[3],'z),P=idealhnf(field,p,Mod(h,phi)));
    must(idealnorm(field,P)==key[1],"residue prime norm");
    my(f=Mod(mapget(primes,key),phi),U=idealdiv(field,P,barideal(P)));
    must(denominator((cb*P)^-1*coeff(f))==1,"prime divides the individual probe");
    my(solution=try_chart(I,alpha,U));if(!solution,next);
    my(w=solution[1]);must(solution[2]==2*n,"complete Hom unit shell");
    my(trans=C*mult(w),basis=cb*U,K=trans*basis,anchor=trans*coeff(f));
    must(denominator(K)==1 && abs(matdet(K))==1 && K~*G*K==basis~*basis,
         "marked integral isometry");
    must(J*trans==trans*mult(root) && denominator(anchor)==1 && anchor~*G*anchor==3,
         "physical anchor");
    \\ Search exactly the integral products y=bar(f)x, using this sublattice's
    \\ coefficient basis and the precise metric q(y/bar(f)). Test all outputs.
    my(Y=mult(bar(f))*basis, invf=mult(1/bar(f)),Hchart=Y~*invf~*invf*Y);
    must(denominator(Y)==1 && Hchart==basis~*basis,"integral product lattice");
    my(chartPts=select(v->v!=0,ball(Hchart,3)),transported=List(),nativeIntegral=0,inCatalog=0,minSeen=4);
    for(j=1,#chartPts,
      my(y=Y*chartPts[j],x=invf*y,phys=trans*x,energy=phys~*G*phys);
      must(denominator(y)==1 && mult(bar(f))*x==y && denominator(phys)==1
           && energy==x~*x && energy<=3,"checked product-quotient transport");
      minSeen=min(minSeen,energy);listput(transported,phys);
      if(denominator(x)==1,nativeIntegral++);
      if(mapisdefined(profiles,lift(elt(x)*bar(elt(x)))),inCatalog++);
    );
    my(physical=Set(select(v->v!=0,ball(G,3))));
    must(Set(Vec(transported))==physical && setsearch(physical,anchor),"whole signed physical ball equality");
    print("selected_prime=",p," selected_degree=",poldegree(h)," selected_factor_mod_p=",h,
          " anchor=",lift(f)," anchor_abs_norm=",abs(nfeltnorm(field,f)));
    print("rejected_models=",idx-1," accepted_model=",idx," norm1_Hom_points=",solution[2],
          " anchor_physical_sq=",anchor~*G*anchor);
    print("minimum=",minSeen," through_three=",#physical," actually_integral_in_selected_chart=",nativeIntegral,
          " with_integral_norm_profile=",inCatalog," without_integral_norm_profile=",#physical-inCatalog);
    return([minSeen,#physical,inCatalog,nativeIntegral])
  );error("no certified chart");
};

\\ The private coefficient basis is used solely to manufacture G,J.
fixture()={
  setup(32);
  my(P=idealhnf(field,193,root-94),U=idealdiv(field,P,barideal(P)),raw=cb*U);
  my(B=qflllgram(raw~*raw),S=matid(n));setrand(20261207);
  for(k=1,3,my(order=vecsort(vector(n,j,random(2^32)),,1));
    for(j=1,n,S[,order[j]]+=(2*random(2)-1)*S[,order[j%n+1]]));
  my(secret=raw*B*S,G=secret~*secret,J=secret^-1*mult(root)*secret);
  must(denominator(G)==1 && denominator(J)==1,"physical fixture");
  my(out=select_from_input(G,J));
  must(out[1]==3 && out[2]==1024 && out[3]==448,"independent fixture totals");
};
iferr(fixture(),err,print(err);quit(1));quit;
