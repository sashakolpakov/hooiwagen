\\ Run from the repository root with PARI/GP:
\\ gp -q -f -s 256000000 research-audits/sparse-prime-charts/golden_fold.gp
\\ The inputs are explicit ideal allocations, not scrambled Gram matrices.
check(ok,msg)=if(!ok,error(msg));
field_data(n)={
  my(phi='z^n+1,z=Mod('z,phi),K=nfinit(phi));
  my(basis=matrix(n,n,i,j,polcoef(K.zk[j],i-1)));
  my(tau=basis^-1*matdiagonal(vector(n,j,(-1)^(j-1)))*basis);
  my(conj=basis^-1*matconcat(vector(n,j,Vecrev(lift(z^(1-j)),n)~))*basis);
  [n,phi,z,K,basis,tau,conj];
};
apply_autom(k,I,S)=idealhnf(k[4],S*I);

\\ Compute the projected child in power coordinates, then check that its
\\ literal extension equals the full ideal sum. The generators need not
\\ be ordered compatibly with the power basis in PARI's number field.
contract_and_check(k,F,G)={
  my(n=k[1],d=F[1],cols=k[5]*G,even=matrix(d,n,i,j,cols[2*i-1,j]));
  my(C=idealhnf(F[4],F[5]^-1*mathnf(even)),Z=F[5]*C);
  my(liftC=matrix(n,n,i,j,if(i%2,if(j<=d,Z[(i+1)/2,j],0),
                         if(j>d,Z[i/2,j-d],0))));
  check(idealhnf(k[4],k[5]^-1*liftC)==G,"child does not extend to full gcd");
  C;
};

run_degree(n)={
  my(k=field_data(n),F=field_data(n/2),E=field_data(n/4),K=k[4],z=k[3]);
  my(f=1+z-z^2,h=f*subst(lift(f),'z,1/z),fideal=idealhnf(K,f));
  my(Nf=idealnorm(K,fideal),Lucas=sqrtint(Nf),rats=factor(Lucas),primes=List(),groups=List());
  check(Nf==Lucas^2 && h==3-z^2-z^-2 && Nf^2>2^n,"golden index or profile");
  my(hF=idealhnf(F[4],3-F[3]-1/F[3]));
  check(idealadd(F[4],hF,apply_autom(F,hF,F[6]))==matid(n/2),"second support overlap");
  my(rebuild=matid(n));
  for(i=1,matsize(rats)[1],
    my(p=rats[i,1],e=rats[i,2],H=gcd(Mod(1,p)*k[2],Mod(1,p)*lift(f)),fac=factormod(H,p),start=#primes+1);
    check(isprime(p) && poldegree(H)==2,"golden prime roots");
    for(j=1,matsize(fac)[1],
      my(g=lift(fac[j,1]),P=idealhnf(K,p,Mod(g,k[2])));
      check(idealnorm(K,P)==p^poldegree(g) && fac[j,2]==1,"prime residue degree");
      listput(primes,P);rebuild=idealmul(K,rebuild,idealpow(K,P,e)));
    my(stop=#primes,rho=k[6]*k[7]);
    check(stop-start==0 || stop-start==1,"golden prime pairing");
    check(apply_autom(k,primes[start],rho)==primes[stop],"rho orbits");
    listput(groups,[p,e,start,stop])
  );
  check(rebuild==fideal,"complete principal ideal factorization");
  my(hi=vector(#primes));for(i=1,#groups,my(g=groups[i]);for(j=g[3],g[4],hi[j]=g[2]));
  my(boxsize=prod(j=1,#hi,hi[j]+1),total=vector(3),seen=Map());
  print("n=",n," Nf=",Nf," prime_groups=[p,e,first site,last site] ",Vec(groups));
  for(code=0,boxsize-1,
    my(remain=code,b=vector(#hi));
    for(j=1,#hi,b[j]=remain%(hi[j]+1);remain=remain\(hi[j]+1));
    my(B=matid(n));for(i=1,#b,if(b[i],B=idealmul(K,B,idealpow(K,primes[i],b[i]))));
    my(I=idealdiv(K,B,apply_autom(k,B,k[7])),A=idealdiv(K,fideal,I));
    check(denominator(A)==1 && idealmul(K,A,apply_autom(k,A,k[7]))==idealhnf(K,h),"actual initial cofactor");
    my(tA=apply_autom(k,A,k[6]),G=idealadd(K,A,tA),D=idealdiv(K,tA,G),ND=idealnorm(K,D));
    my(pred=1);
    for(i=1,#groups,
      my(g=groups[i],p=g[1],e=g[2],first=g[3],last=g[4]);
      pred*=p^(2*abs(e-b[first]-b[last]))
    );
    check(ND==pred && idealnorm(K,A)==Nf,"independent top defect formula");
    my(C=contract_and_check(k,F,G),NC=idealnorm(F[4],C),tC=apply_autom(F,C,F[6]));
    my(childg=idealadd(F[4],C,tC),D2=idealdiv(F[4],tC,childg));
    check(NC^2*ND==Nf && denominator(idealdiv(F[4],hF,C))==1,"child norm and support");
    check(childg==matid(n/2) && idealnorm(F[4],D2)==NC,"full second defect");
    check(contract_and_check(F,E,childg)==matid(n/4),"all remaining defects trivial");
    \\ Both true phase gates use the same pre-specified rational slack
    \\ c=7/5, with c<sqrt(2). The two fixture degrees separate equally
    \\ at the exact sqrt(2) threshold and at this fixed-slack bound.
    my(top=ND*5^n<7^n,child=NC*5^(n/2)<7^(n/2));
    check(top==(ND^2<2^n) && child==(NC^2<2^(n/2)),"fixed-slack vs exact boundary");
    my(which=if(!top,1,if(!child,2,3)));total[which]++;
    if(b==[0,1,0] || (n==128 && b==[1,0,0]),
      my(NB=idealnorm(K,B));
      check(B!=matid(n) && idealadd(K,B,apply_autom(k,B,k[7]))==matid(n)
             && NB*100^n<123^n, "nonprincipal example denominator certificate");
      print("  nonprincipal certificate b=",b," NB=",NB," less than 1.23^n; gate_class=",which));
    my(old);if(!mapisdefined(seen,which,&old),
      mapput(seen,which,[b,ND,NC]);
      print("  ",["top-fail","child-fail","both-pass"][which],
            " b=",b," top_ND=",ND," child_ND=",NC," grandchild_N=1"));
  );
  print("  allocation counts [top-fail,child-fail,both-pass]=",total);
  total;
};
run()={
  check(run_degree(64)==[4,0,4],"degree 64 outcomes");
  check(run_degree(128)==[4,4,0],"degree 128 outcomes");
};
iferr(run(),err,print(err);quit(1));quit;
