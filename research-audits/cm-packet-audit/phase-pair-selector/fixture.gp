freshphase(n,ucoeff)={
  my(p=3,X=Mod('z,'z^n+1),Z=Mod('z,Mod(1,p)*('z^n+1)),Y=X^(n/16));
  my(a=1+Y+Y^2+Y^3+Y^4+Y^6+Y^9,up=Polrev(ucoeff,'z));
  my(fo=(1+Z^(n/2))*subst(up,'z,Z)/subst(up,'z,Z^-1));
  check(fo*subst(lift(fo),'z,Z^-1)==-1,"fresh norm minus one");
  my(f=Polrev(vector(n,i,lift(chinese(Mod(cf(a,n)[i],2),Mod(cf(fo,n)[i],p)))),'z)+0*X);
  my(I=matid(n),O=matrix(n,n),A=matconcat([I,O;cm(a,X,n),2*I]));
  my(L=matconcat([I,O;cm(f,X,n),2*p*I]),d=2*n,S=matid(d));
  for(t=1,3,for(i=1,d,my(k=1+(7*i+11*t)%d);if(k!=i,S[,i]+=(-1)^(i+t)*S[,k])));
  my(G,J);check(abs(matdet(S))==1,"fresh scramble");L=L*S;
  G=L~*L/(2*p);J=L^-1*blockdiag(cm(X,X,n),cm(X,X,n))*L;
  check(denominator(G)==1 && matdet(G)==1 && denominator(J)==1 && J~*G*J==G &&
      !vecmax(vector(d,i,G[i,i]%2)),"fresh integral even unimodular input");
  [G,J,0,[L,A,0]]
};
asrows(m)=vector(matsize(m)[1],i,Vec(m[i,]));
emit(f,p)={
  my(N=f[4][1]^-1*(p*f[4][2]),d=matsize(N)[1]);
  check(denominator(N)==1 && abs(matdet(N))==p^(d/2),"reference");
  print("G ",asrows(f[1]));print("J ",asrows(f[2]));print("SEALED ",asrows(N))
};
reducepub(G,J)={
  my(U=qflllgram(G),Q=U~*G*U,K=U^-1*J*U,n=matsize(G)[1]/2);
  check(abs(matdet(U))==1 && denominator(K)==1 && K^n==-matid(2*n) && K~*Q*K==Q,"public LLL");
  print("U ",asrows(U));print("Q ",asrows(Q));print("K ",asrows(K));
  for(i=1,2,my(p=[3,11][i],ff=factormod('z^n+1,p));
    check(matsize(ff)[1]==2 && poldegree(ff[1,1])==n/2,"CRT factors");
    print("F",p," ",Vec(Vecrev(lift(ff[1,1])))))
};
price(Q,E,p)={
  my(d=matsize(Q)[1],n=d/2,F=Mod(E,p),W=matker(F),N=mathnf(matconcat([p*matid(d),lift(W)])));
  check(matrank(F)==n && abs(matdet(N))==p^n,"priced class index");
  my(A=N~*Q*N/p);check(denominator(A)==1 && matdet(A)==1,"priced neighbor metric");
  my(B=qflllgram(A),T=B~*A*B,R=qfminim(T,2,,2),words=select(v->v~*T*v==2,Vec(R[3])),k=#words);
  my(Z=if(k,Mat(words),matrix(d,0)));
  print("ROOTS ",[2*k,if(k,matrank(Z),0),if(k==d,Z~*T*Z==2*matid(d),0),R[1]-2*k])
};
