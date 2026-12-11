\\ Run with gp -fq check_trace_map_identity_profiles.gp.
galois_action(u,g,zeta) = subst(lift(u),'x,zeta^g);

check_profiles(n) = {
  my(nf=nfinit(x^n+1), zeta=Mod(x,x^n+1), v=2+zeta);
  my(alpha=1/(v*galois_action(v,-1,zeta)), primes=idealprimedec(nf,5));
  my(z_small=1+2*zeta^(n/2), z_large=7+zeta+zeta^(-1));
  if(#primes!=2 || nfeltnorm(nf,z_small)^2!=5^n, error("Gaussian norm"));
  if(nfelttrace(nf,z_small)!=n, error("Gaussian trace projector"));
  if(nfelttrace(nf,z_large^2)!=51*n, error("large-profile cost"));
  my(norm_squared=nfeltnorm(nf,z_large)^2);
  if(norm_squared<=25^n || norm_squared>=51^n, error("profile cutoff"));
  forstep(g=1,2*n-1,2,
    my(gamma=alpha/galois_action(alpha,g,zeta));
    my(b_small=v*galois_action(z_small/v,g,zeta));
    my(shift=galois_action(z_small,g,zeta), ell=z_small*shift);
    my(divisor=idealdiv(nf,b_small,v/galois_action(v,g,zeta)));
    if(gamma*b_small*galois_action(b_small,-1,zeta)!=5, error("Gaussian profile"));
    if(idealhnf(nf,divisor)!=idealhnf(nf,shift), error("Gaussian divisor"));
    if(1+min(idealval(nf,ell,primes[1]),idealval(nf,ell,primes[2]))!=if(g%4==1,1,2), error("overlap"));
    my(b_large=v*galois_action(z_large/v,g,zeta));
    my(profile=gamma*b_large*galois_action(b_large,-1,zeta));
    if(profile!=galois_action(z_large^2,g,zeta), error("large profile"));
    if(nfeltnorm(nf,profile)!=norm_squared, error("profile field norm"));
  );
  my(lambda=v/z_large, weight=alpha*z_large^2);
  if(weight*lambda*galois_action(lambda,-1,zeta)!=1, error("polarization"));
  if(idealhnf(nf,lambda)!=idealdiv(nf,v,z_large), error("upper ideal endpoint"));
  print("PASS degree ",n,": both examples at all ",n," shifts");
};

conjelt(u,z)=subst(lift(u),'x,z^(-1));
idealgram(n,z,w,g) = matrix(n,n,i,j,trace(w*g*conjelt(g,z)*z^(i-j))/n);
check_packets(n)={
 my(z=Mod(x,x^n+1), e=n/2, eta=Mod(x,x^e+1), pi=1-z, piE=1-eta);
 my(w=5+z^2+z^(-2), wE=5+eta+eta^(-1), v=2+z);
 my(alpha=w/(v*conjelt(v,z)));
 my(G0=idealgram(n,z,alpha,v), G1=idealgram(n,z,alpha,pi*v));
 my(g0=idealgram(e,eta,wE,1), g1=idealgram(e,eta,wE,piE));
 my(M0=qfminim(G0), M1=qfminim(G1), m0=qfminim(g0), m1=qfminim(g1));
 if(M0[2]!=m0[2] || M1[2]!=min(m1[2],2*m0[2]),error("minimum transfer"));
 print("PASS half packets n=",n," minima ",M0[2],",",M1[2]," base ",m0[2],",",m1[2]);
};

iferr(for(k=2,4,check_profiles(2^k)), E, print(E); quit(1));
iferr(for(k=2,4,check_packets(2^k)), E, print(E); quit(1));
quit(0)
