\\ From repository root:
\\ gp -q -f -s 128000000 research-audits/sparse-prime-charts/endogenous_pole_blocks.gp
must(ok,msg)=if(!ok,error(msg));
power(nf,n)=matrix(n,n,i,j,polcoef(nf.zk[j],i-1));
value(v,z)=subst(Polrev(v,'z),'z,z);
prime_at(nf,z,p,r)=idealhnf(nf,p,z-lift(r));
coeff_idempotent(j,m,p,sites)=lift(sum(i=1,#sites,Mod(m,p)^-1*sites[i]^(-j)));
embed_ideal(C,e)={
  my(d=matsize(C)[1],n=d*e);
  matrix(n,n,i,j,if((i-1)%e==(j-1)\d,C[(i-1)\e+1,(j-1)%d+1],0))
};

\\ Compute the literal contraction by taking the dual of the coefficient
\\ rows for the conditions A^-1 E v integral, where E embeds the subfield.
contract(A,e)={
  my(n=matsize(A)[1],d=n/e,E=matrix(n,d,i,j,i==1+e*(j-1)));
  my(T=matconcat([matid(d),(A^-1*E)~]),b=denominator(T));
  ((mathnf(b*T)/b)^-1)~
};

replay(sites,{supplied=0})={
  my(n=32,p=193,q=257,r=Mod(11,p),s=Mod(11,q),sitesp=if(sites==1,[r],[r,-1/r]));
  my(z=Mod('z,'z^n+1),K=nfinit('z^n+1),U=power(K,n),A=matid(n),id=matid(n));
  for(i=1,#sitesp,A=idealmul(K,A,prime_at(K,z,p,sitesp[i])));
  my(Aq=idealmul(K,prime_at(K,z,q,s),prime_at(K,z,q,-s)));
  my(L=nfinit('z^(n/2)+1),zL=Mod('z,'z^(n/2)+1),UL=power(L,n/2),Pq=prime_at(L,zL,q,s^2));
  must(idealhnf(K,U^-1*embed_ideal(UL*Pq,2))==Aq,"q sites literally extend the level-one prime");
  A=idealmul(K,A,Aq);
  my(v=vector(n,i,
    coeff_idempotent(i-1,n,p,sitesp)/p
    +if((i-1)%2,0,coeff_idempotent((i-1)/2,n/2,q,[s^2])/q))~);
  \\ Reducing by integral coefficient rotations changes no local poles.
  v-=apply(x->round(x),v);
  if(type(supplied)=="t_VEC",v=supplied~/(p*q));
  my(x=value(v,z),I=idealinv(K,A),m=denominator(v),num=Polrev(m*v,'z),energy=v~*v);
  must(m==p*q && denominator((U*I)^-1*v)==1,"actual A^-1 membership and least scalar denominator");
  must(idealinv(K,idealadd(K,id,idealhnf(K,x)))==A,"exact whole-word denominator ideal");
  if(type(supplied)=="t_VEC",must(energy==36275/49601,"previously certified short word"));
  print("model ",if(type(supplied)=="t_VEC","prior_minimum","centered_idempotents")," top_p_sites=",lift(sitesp)," lower_q_site=",lift(s^2)," NA=",idealnorm(K,A),
        " least_integer_den=",m," q(x)=",energy," numerator=",Vec((m*v)~));
  for(exp=1,3,
    my(e=2^exp,d=n/e,F=nfinit('z^d+1),Y=Mod('z,'z^d+1),UF=power(F,d));
    my(S=Set(vector(#sitesp,i,lift(sitesp[i]^e))));
    must(#S==#sitesp,"every p pole has its own evaluation fiber");
    my(Dp=matid(d),Dq=prime_at(F,Y,q,s^e));for(i=1,#S,Dp=idealmul(F,Dp,prime_at(F,Y,p,S[i])));
    my(C=idealmul(F,Dp,Dq),Cactual=idealhnf(F,UF^-1*contract(U*A,e)));
    must(C==Cactual && idealnorm(F,C)==p^#S*q,"exact ideal contraction");
    my(Ec=idealhnf(K,U^-1*embed_ideal(UF*C,e)));
    must(denominator(idealdiv(K,Ec,A))==1 && idealnorm(K,Ec)==idealnorm(F,C)^e,
         "contracted denominator extended back into A");
    my(norms=vector(e),dn=vector(e),nonzero=0);
    for(j=0,e-1,
      my(w=vector(d,i,v[j+1+e*(i-1)])~,a=value(w,Y),am=w~*w);
      my(qlambda=(subst(num,'z,s)/s^j+subst(num,'z,-s)/(-s)^j)/e);
      my(actual=idealinv(F,idealadd(F,matid(d),idealhnf(F,a))),wanted=if(qlambda,C,Dp));
      must(actual==wanted,"exact fractional block denominator");
      dn[j+1]=idealnorm(F,actual);norms[j+1]=am;
      my(blocknum=Polrev(m*w,'z));
      must(subst(blocknum,'z,s^e)==qlambda,"two-root fiber above q");
      for(k=1,#sitesp,
        my(R=sitesp[k],alpha=subst(num,'z,R));
        must(alpha!=0 && subst(blocknum,'z,R^e)==alpha/(e*R^j),
             "exact inverse Fourier value in single-active-root fiber");
      );
      must(am>0,"nonzero block");nonzero++;
      my(an=abs(nfeltnorm(F,a)),denominatorNorm=dn[j+1]);
      must(an*denominatorNorm>=1 && denominator(an*denominatorNorm)==1
         && am^d>=an^2 && am^d*denominatorNorm^2>=1,"block ideal norm and arithmetic-geometric mean");
    );
    must(vecsum(norms)==energy && energy^d*(p^#S*q)^2>=e^d,
         "additive coefficient energy and aggregate coarse lower bound");
    print("  e=",e," d=",d," contracted_p_sites=",S," N(A cap lower)=",idealnorm(F,C),
          " block_Nden=",dn," nonzero=",nonzero," exact_Fourier_and_AMGM=1");
  )
};
run()={
  replay(1);replay(2);
  replay(2,[-6564,4955,10230,-12654,-9074,20294,-5969,8842,-15121,8450,6111,-1298,
    -8679,1321,3316,869,9855,124,1256,-2261,6446,-1943,3184,-12728,5812,-7178,373,2105,
    1201,-452,-4255,-231])
};
iferr(run(),err,print(err);quit(1));quit;
