base()={
  my(n=32,p=449,r=24,poly='z^n+1,z=Mod('z,poly),K=nfinit(poly));
  my(T=matrix(n,n,i,j,(i==j+1)-(i==1 && j==n)));
  my(P=idealhnf(K,p,z-r),C=idealhnf(K,p,z-lift(1/Mod(r,p))),U=idealdiv(K,P,C));
  my(ZK=matconcat(vector(n,i,Vecrev(lift(K.zk[i]),n)~)),A=ZK*U,Q=A~*A,J=A^-1*T*A);
  if(!isprime(p) || znorder(Mod(r,p))!=2*n || denominator(Q)!=1 || matdet(Q)!=1 || denominator(J)!=1 || J~*Q*J!=Q,error("invalid base"));
  my(all=ball(Q,3),roots=List());for(i=1,#all,if(all[i]!=0,if(all[i]~*Q*all[i]!=3,error("lower grade"));listput(roots,Vec(all[i]))));
  if(#roots!=1024 || #Set(Vec(roots))!=1024,error("base shell"));
  print("Q ",vector(n,i,Vec(Q[i,])));print("J ",vector(n,i,Vec(J[i,])));print("ROOTS ",Vec(roots));
};
iferr(base(),e,print("ERROR ",e);quit(1));quit;
