check(ok,msg)=if(!ok,error(msg));
probe(G,J)={
  my(n=matsize(G)[1],E=matid(n),H=E,step=E-J,weak=logint(n,2)^2,near=logint(n,2));
  check(J~*G*J==G && J^n==-E,"bad action");
  for(j=0,n-1,
    check(abs(matdet(H))==2^j,"wrong flag index");
    print("START ",j);my(ms=getwalltime(),D=H~*G*H,U=qflllgram(D,1));
    check(denominator(U)==1 && abs(matdet(U))==1,"bad Gram reduction");
    print("REDUCED ",j," ",getwalltime()-ms);
    my(V=H*U,A=V~*G*V,v0=0,b0=0,cut0=0,near0=0,q30=0,v1=0,b1=0,cut1=0,near1=0,q31=0);
    for(i=1,n,my(q=A[i,i]);cut0+=(q<=weak);near0+=(q<=near);q30+=(q==3);
      if(!b0 || q<b0,b0=q;v0=V[,i]));
    for(i=1,n-1,for(k=i+1,n,forstep(sign=-1,1,2,my(q=A[i,i]+A[k,k]+2*sign*A[i,k]);
      cut1+=(q<=weak);near1+=(q<=near);q31+=(q==3);
      if(!b1 || q<b1,b1=q;v1=V[,i]+sign*V[,k]))));
    check(v0~*G*v0==b0 && v1~*G*v1==b1,"returned word scoring");
    print("LAYER ",[j,b0,b1,cut0,cut1,near0,near1,q30,q31,Vec(v0),Vec(v1)]);
    H=mathnf(step*H));
  check(H==2*E,"flag endpoint");print("DONE");
};
