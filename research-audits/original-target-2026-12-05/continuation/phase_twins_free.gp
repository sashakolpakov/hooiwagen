\\ Independent 97-coset certificate in the standard free-module chart.
check(v,msg)=if(!v,error(msg));
run()={
  my(n=16,p=97,w=Mod(28,p),z=Mod('x,'x^n+1),f=1-z+z^6);
  my(barf=1-z^-1+z^-6,c=97/(f*barf),beta=1+p*c);
  check(norm(f)==p && subst(lift(f),'x,w)==0,"prime factor");
  check(subst(lift(barf),'x,1/w)==0 && subst(lift(barf),'x,w)!=0,"conjugate prime");
  check(denominator(lift(c))==1 && lift(Mod(norm(beta),p))==1,"integral metric unit locally");
  my(r=vector(n,j,lift(w^(j-1))),rows=List());
  for(k=1,p-1,my(v=vector(n,j,centerlift(Mod(k*r[j],p))));
    check((v*v~)%p==0 && v*v~>=p^2,"fractional energy");
    if(v*v~==p^2,listput(rows,Mod(Polrev(v,'x),'x^n+1)/p)));
  my(rot=vector(2*n,j,z^(j-1)*f/barf));
  check(Set(Vec(rows))==Set(rot),"fractional orbit");
  my(mu=polcoef(lift(beta*f*barf),0));
  check(mu==p^2+3 && gcd(mu,p)==1,"minimum energy");
  print("degree=",n," p=",p," root=",lift(w)," fractional minimum cosets=",#rows,
    " integral minimum words=",2*n," mu=",mu," detGram mod p=",lift(Mod(norm(beta),p)));
};
run();
quit;
