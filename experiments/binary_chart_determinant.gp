\\ gp -q -f experiments/binary_chart_determinant.gp
ck(b,m)=if(!b,error(m));
bar(q)=subst(lift(q),'x,1/z);
hpair(u,v,hmat)=sum(i=1,#u,sum(j=1,#v,bar(u[i])*hmat[i,j]*v[j]));
ct(q)=polcoef(lift(q),0);
positive(g)=qfsign(g)==[matsize(g)[1],0];
run()={
  my(n=8,N=2*n,pol='x^n+1);z=Mod('x,pol);
  my(pi=1-z,rho=pi*bar(pi),h=5+z^2+z^-2,eps=1/1024);
  my(H=h*[1,eps;eps,1+eps*(z+z^-1)],b=matdet(H));
  my(C=[pi^3,pi;pi^3,2*pi],X=matrix(2,N,i,j,C[i,1+(j-1)\n]*z^((j-1)%n)));
  my(G0=matrix(N,N,i,j,ct(hpair(X[,i],X[,j],H))));
  my(J0=matrix(N,N,i,j,if((j-1)\n!=(i-1)\n,0,if((i-j-1)%n,0,if((j%n)==0,-1,1)))));
  my(U=matid(N));for(t=1,3*N,my(i=1+(7*t)%N,j=1+(11*t+1)%N);if(i!=j,U[,i]+=(1+t%3)*(-1)^t*U[,j]));
  my(G=U~*G0*U,J=U^-1*J0*U);ck(J~*G*J==G && J^n==-matid(N),"mark");
  my(B=0*G,Jk=matid(N));for(k=0,n-1,B+=z^k*(Jk~*G);Jk=Jk*J);
  my(Y=X*U);ck(B==matrix(N,N,i,j,hpair(Y[,i],Y[,j],H)),"intrinsic trace recovery");
  my(d=b*rho^4,nf=nfinit(pol),ideal=0,one=matid(n),count=0);
  for(i=1,N,for(j=i+1,N,for(k=1,N,for(l=k+1,N,
    my(q=(B[i,k]*B[j,l]-B[i,l]*B[j,k])/d);count++;
    ck(denominator(lift(q))==1,"minor denominator");
    if(q && ideal!=one,ideal=if(ideal==0,idealhnf(nf,q),idealadd(nf,ideal,q)))))));
  ck(ideal==one,"determinant ideal quotient");
  my(v=Mod(10,pol));for(k=1,5,v=(v+b/v)/2);
  my(E=matrix(2,N,i,j,if(i==1+(j-1)\n,z^((j-1)%n),0)));
  my(G1=matrix(N,N,i,j,ct(hpair(E[,i],E[,j],H/v))));
  ck(positive(G1-(99/100)*matid(N)) && positive((101/100)*matid(N)-G1),"corrected shape");
  ck((1-3/1024)^2*(100/23)>17/4,"all-chart obstruction margin");
  print("degree=",n," rank=2 scrambled Hermitian pairing recovered; minors=",count," dyadic_exponent=4 determinant ideal exact");
  print("given its true determinant candidate, five field Newton steps give 0.99 I < H/v < 1.01 I by exact rational inertia");
};
run();
