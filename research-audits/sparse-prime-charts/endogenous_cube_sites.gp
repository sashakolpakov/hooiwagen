\\ Run from root: gp -q -f -s 256000000 research-audits/sparse-prime-charts/endogenous_cube_sites.gp
\\ Preselected degrees 16 and 32. Use the two smallest completely split
\\ rational primes and the least primitive residue root at each prime.
\\ Four allocation patterns, one fixed choice within each type.
read("experiments/exact_gram_ball.gp");
must(ok,msg)=if(!ok,error(msg));
basis(nf,n)=matrix(n,n,i,j,polcoef(nf.zk[j],i-1));
galoisideal(nf,B,M)=idealhnf(nf,M*B);

test_degree(n)={
  my(phi='z^n+1,z=Mod('z,phi),K=nfinit(phi),U=basis(K,n),id=matid(n),d=n/2);
  my(F=nfinit('z^d+1),UF=basis(F,d),y=Mod('z,'z^d+1));
  my(tau=U^-1*matdiagonal(vector(n,j,(-1)^(j-1)))*U);
  my(tauF=UF^-1*matdiagonal(vector(d,j,(-1)^(j-1)))*UF);
  my(bar=U^-1*matconcat(vector(n,j,Vecrev(lift(z^(1-j)),n)~))*U);
  my(top=List(),bottom=List(),pr=List(),rs=List(),v=1);
  for(i=1,2,
    while(!isprime(2*n*v+1),v++);my(p=2*n*v+1);v++;listput(pr,p);
    my(r=1);while(Mod(r,p)^n!=-1,r++);listput(rs,r);
    my(Q=idealhnf(K,p,z-r),tQ=galoisideal(K,Q,tau),bQ=galoisideal(K,Q,bar),
       tbQ=galoisideal(K,bQ,tau),P=idealhnf(F,p,y-r^2));
    must(#Set([Q,tQ,bQ,tbQ])==4 && idealnorm(K,Q)==p && idealnorm(F,P)==p,"four distinct sites");
    listput(top,[Q,tQ,bQ,tbQ]);listput(bottom,P)
  );
  my(D0=matid(d));
  for(i=1,2,
    my(P=bottom[i],Bbar=idealhnf(F,pr[i],y-lift(Mod(rs[i],pr[i])^-2)));
    D0=idealmul(F,D0,idealmul(F,P,Bbar))
  );
  must(idealadd(F,D0,galoisideal(F,D0,tauF))==matid(d),"disjoint lower translate");
  my(V=UF*D0,ext=matrix(n,n,i,j,if(i%2,if(j<=d,V[(i+1)/2,j],0),if(j>d,V[i/2,j-d],0))));
  my(D=idealhnf(K,U^-1*ext));
  print("n=",n," primes=",Vec(pr)," roots=",Vec(rs)," expected_cube_min=1 expected_cube_shell=",2*n);
  for(mask=0,3,
    my(A=id,expectDelta=1,expectC=1);
    for(i=1,2,
      my(qs=top[i],m=bitand(mask,2^(i-1))!=0);
      A=idealmul(K,A,idealmul(K,qs[1],if(m,qs[4],qs[2])));
      if(m,expectDelta*=pr[i]^2,expectC*=pr[i])
    );
    my(I=idealinv(K,A),P=U*I,Q=P~*P,NA=idealnorm(K,A));
    must(idealmul(K,A,galoisideal(K,A,bar))==D && NA==(pr[1]*pr[2])^2,"allocated norm product");
    must(idealinv(K,I)==A && denominator(P)==pr[1]*pr[2] && denominator(P^-1)==1,
         "endomorphism denominator, least integer denominator and cube inclusion");
    my(tA=galoisideal(K,A,tau),common=idealadd(K,A,tA),defect=idealdiv(K,tA,common));
    my(commonPower=U*common,even=matrix(d,n,i,j,commonPower[2*i-1,j]),C=idealhnf(F,UF^-1*mathnf(even)),c=idealnorm(F,C));
    my(W=UF*C,extC=matrix(n,n,i,j,if(i%2,if(j<=d,W[(i+1)/2,j],0),if(j>d,W[i/2,j-d],0))));
    must(idealhnf(K,U^-1*extC)==common && idealnorm(K,defect)==expectDelta && c==expectC
         && NA==expectDelta*c^2 && idealadd(F,C,galoisideal(F,C,tauF))==matid(d),"two literal defects");
    my(scale=denominator(Q),res=qfminim(scale*Q,,1,2),v0=res[3][,1],cap=v0~*Q*v0);
    must(cap<=1 && round(res[2])==cap*scale,"qfminim candidate");
    my(words=select(w->w!=0,ball(Q,cap)),norms=vector(#words,i,words[i]~*Q*words[i]),mu=vecmin(norms));
    my(shell=select(w->w~*Q*w==mu,words),native=vector(#shell,j,P*shell[j]),denoms=Set(vector(#native,j,denominator(native[j]))));
    my(axes=Set(concat(vector(n,j,id[,j]),vector(n,j,-id[,j]))),same=Set(native)==axes);
    must(cap==mu && res[1]==#shell,"independent exact shell and qfminim count");
    my(remaining=Set(native),idealdenoms=List());
    while(#remaining,
      my(w=remaining[1],a=Mod(Polrev(w,'z),phi),den=idealinv(K,idealadd(K,id,idealhnf(K,a))));
      must(denominator(idealdiv(K,A,den))==1,"actual word denominator divides A");
      my(vden=denominator(w),vpoly=Polrev(vden*w,'z),recover=1);
      for(i=1,2,
        my(p=pr[i],r=Mod(rs[i],p),other=if(bitand(mask,2^(i-1)),-1/r,-r),used=0);
        if(vden%p==0,
          forstep(j=1,2*n-1,2,
            my(v=r^j);if(subst(vpoly,'z,v),
              must(v==r || v==other,"CRT active site lies outside A");used++));
          must(used>0,"least scalar denominator did not cancel");recover*=p^used)
      );
      must(recover==idealnorm(K,den),"CRT active sites recover actual denominator ideal norm");
      listput(idealdenoms,recover);
      my(orbit=Set(vector(2*n,j,Vecrev(lift(a*z^(j-1)),n)~)));
      must(#setintersect(remaining,orbit)==2*n,"signed orbit of shortest words");
      remaining=setminus(remaining,orbit)
    );
    print("  cross_mask=",mask," NA=",NA," ND=",expectDelta," NC=",c,
          " gates[original,top,child]=", [NA^2<2^n,expectDelta^2<2^n,c^2<2^d],
          " physical_min=",mu," shell=",#shell," least_denominators=",denoms," denominator_ideal_norm_per_orbit=",Vec(idealdenoms)," same_cube_shell=",same)
  )
};
run()={test_degree(16);test_degree(32)};
iferr(run(),err,print(err);quit(1));quit;
