check(ok,msg)=if(!ok,error(msg));
cf(a,n)=Vecrev(liftall(lift(a)),n)~;
cm(a,X,n)=matconcat(vector(n,j,cf(a*X^(j-1),n)));
blockdiag(A,B)={my(n=matsize(A)[1]);matconcat([A,matrix(n,n);matrix(n,n),B])};
fresh32()={
  my(n=32,d=2*n,p=3,X=Mod('z,'z^n+1),Z=Mod('z,Mod(1,p)*('z^n+1)),Y=X^2);
  my(a=1+Y+Y^2+Y^3+Y^4+Y^6+Y^9,w=1+Z+Z^3,fo=Z^5*(1+Z^16)*w/(1+Z^-1+Z^-3));
  check(fo*subst(lift(fo),'z,Z^-1)==-1,"fresh odd slope");
  my(f=Polrev(vector(n,i,lift(chinese(Mod(cf(a,n)[i],2),Mod(cf(fo,n)[i],p)))),'z)+0*X);
  my(I=matid(n),O=matrix(n,n),A=matconcat([I,O;cm(a,X,n),2*I]));
  my(L=matconcat([I,O;cm(f,X,n),2*p*I]),S=matid(d));
  for(t=1,3,for(i=1,d,my(k=1+(7*i+11*t)%d);if(k!=i,S[,i]+=(-1)^(i+t)*S[,k])));
  check(abs(matdet(S))==1,"fresh scramble");L=L*S;
  my(G=L~*L/(2*p),J=L^-1*blockdiag(cm(X,X,n),cm(X,X,n))*L);
  check(denominator(G)==1 && matdet(G)==1 && denominator(J)==1 && J~*G*J==G &&
        !vecmax(vector(d,i,G[i,i]%2)),"fresh integral marked even unimodular Gram");
  [G,J,0,[L,A,0]]
};


f=fresh32();
print(vector(2,k,vector(matsize(f[k])[1],i,vector(matsize(f[k])[2],j,f[k][i,j]))));
