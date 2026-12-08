\\ gp -fq -s 256000000 experiments/mixed_shear_ball.gp
ck(ok,msg)=if(!ok,error(msg));
col(z,n)=Vecrev(lift(z),n)~;
mult(z,X,n)=matconcat(vector(n,j,col(z*X^(j-1),n)));
diag2(A,B)=matconcat([A,matrix(matsize(A)[1],matsize(B)[2]);matrix(matsize(B)[1],matsize(A)[2]),B]);
hnf0(M)={my(q=denominator(M));mathnf(q*M)/q};
shorts(G,cap=0)={
  my(U=qflllgram(G),Q=U~*G*U,V=if(cap,qfminim(Q,cap),qfminim(Q)));
  my(W=U*V[3],e=if(V[1],vecmax(vector(matsize(W)[2],j,W[,j]~*G*W[,j])),0));
  ck(V[1]==2*matsize(W)[2] && (!cap || e<=cap),"shell count or bound");[V[1],e,W]
};

fixture()={
  my(n=32,p=449,r=24,Y=Mod('X,'X^n+1),nf=nfinit('X^n+1),id=matid(n));
  my(P=idealhnf(nf,p,Y-r),Pb=idealhnf(nf,p,Y-lift(1/Mod(r,p))));
  my(A=matconcat(vector(n,j,col(nf.zk[j],n)))*idealdiv(nf,P,Pb));
  A=A*qflllgram(A~*A);
  my(v=1+Y^2+Y^22,Z=mult(Y,Y,n),B=matconcat([A,mult(v,Y,n)/3;matrix(n,n),id]));
  my(d=2*n,C=matid(d));
  for(k=1,3,for(i=1,d,my(j=1+(7*i+11*k)%d);if(i!=j,C[,i]+=(-1)^(i+k)*C[,j])));
  my(G=9*(B*C)~*(B*C),J=C^-1*diag2(A^-1*Z*A,Z)*C);
  ck(denominator(G)==1 && denominator(J)==1 && J~*G*J==G,"invalid fixture");
  [G,J]
};

run(G,J)={
  my(d=matsize(G)[1],n=d/2,id=matid(d),c=sqrtnint(matdet(G),d),H=G/c);
  ck(c^d==matdet(G),"nonexact determinant scale");
  \\ Form (L+L#)# in the original coordinates. Exact SVP on this auxiliary
  \\ Gram is a finite substitute for the general orthogonal-decomposition call.
  my(M=H^-1*(hnf0(matconcat([id,H^-1]))~)^-1,mg=M~*H*M);
  ck(denominator(M)==1 && denominator(mg)==1,"intersection integrality");
  my(mins=shorts(mg),Y=matimage(M*mins[3]));
  ck(matsize(Y)[2]==n,"auxiliary first shell does not expose a full line");
  my(P=Y*(Y~*H*Y)^-1*Y~*H);
  ck(P^2==P && P*J==J*P,"incorrect marked projector");
  my(D=denominator(P),U=mathnf(D*P,1)[2],A=U[,1..n],liftB=U[,n+1..d],B=P*liftB);
  ck(P*A==matrix(d,n) && abs(matdet(U))==1,"projection basis");
  my(ga=A~*H*A,gb=B~*H*B);
  ck(denominator(ga)==1 && denominator(gb)==1 && matdet(ga)==1 && matdet(gb)==1,"wrong block order");
  my(no1=shorts(ga,1),bb=shorts(gb));
  ck(no1[1]==0 && bb[2]==1 && bb[1]==2*n,"unit tests");
  my(w=bb[3][,1],b=B*w,base=liftB*w,t=-(ga^-1*A~*H*(base-b)));
  \\ A classical exact finite translated-ball enumeration is used here in
  \\ place of the growing-degree quantum list decoder.
  my(V=qflllgram(ga),Q=V~*ga*V,cv=qfcvp(Q,V^-1*t,1/2),x=base+A*V*cv[3][,1],z=x-b);
  my(res=z~*H*z,ordz=denominator(ga^-1*A~*H*z),orbit=List());
  ck(cv[1]==1 && 2*res<1 && denominator(x)==1,"affine certificate");
  for(i=1,n,listput(orbit,x);listput(orbit,-x);x=J*x);
  my(direct=shorts(G,c*(1+res)),truth=List());
  for(i=1,matsize(direct[3])[2],listput(truth,direct[3][,i]);listput(truth,-direct[3][,i]));
  ck(Set(Vec(orbit))==Set(Vec(truth)) && #Set(Vec(truth))==2*n,"different direct physical shell");
  ck(c==9 && res==1/3 && ordz==3 && direct[2]==12,"unexpected fixture values");
  print("degree=",n," scale=",c," intersection_min=",mins[2]," auxiliary_span=",matsize(Y)[2],
        " residual=",res," additive_order=",ordz," dual_probe_energy=",ordz^2*res,
        " parent_min=",direct[2]," signed_ties=",direct[1])
};
iferr(my(input=fixture());run(input[1],input[2]),E,print(E);quit(1));
quit;
