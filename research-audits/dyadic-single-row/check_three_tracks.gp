\\ Load with gp -q -s 64000000 check_three_tracks.gp.
\\ result contains [Q,H1,H2,integral graph-generating matrix,exact minimum].
check(b,msg)=if(!b,error(msg));
up(a,b,c)=[1,a,b;0,1,c;0,0,1];
lo(a,b,c)=[1,0,0;a,1,0;b,c,1];
l1(t)=vecsum(abs(Vec(lift(t))));
energy(t)=vecsum(apply(z->z^2,Vec(lift(t))));
size3(v)=sum(i=1,3,energy(v[i]));
red(t,q,pol)=Mod(lift(Mod(1,q)*lift(t)),pol);

roundentry(t,D,needunit,pol)={
  my(p=Polrev(apply(z->round(D*z),Vecrev(lift(t)))));
  if(needunit && subst(p,x,1)%2==0,p+=1);
  if(needunit,check(subst(p,x,1)%2==1,"nonunit adjacent numerator"));
  return(Mod(p,pol))
};

rounded(B,D,isupper,pol)={
  my(A=D*matid(3));
  for(i=1,3,for(j=1,3,
    if(if(isupper,i<j,i>j),A[i,j]=roundentry(B[i,j],D,abs(i-j)==1,pol))
  ));
  return(A)
};

unitinverse(a,bits,pol,n)={
  my(inv=Mod(1,pol),step=1,z=red(a,2,pol));
  \\ Since a^n=1 in R/2, its inverse is a^(n-1).
  for(i=1,logint(n,2),inv=red(inv*z,2,pol);z=red(z*z,2,pol));
  check(z==1 && red(inv*a,2,pol)==1,"singular pivot");
  while(step<bits,step=min(2*step,bits);inv=red(inv*(2-a*inv),2^step,pol));
  check(red(inv*a,2^bits,pol)==1,"pivot inverse modulo Q");
  return(inv)
};

\\ For the original T, z!=0 costs >=36. At z=0 a pure first-lane word
\\ costs 4/9, so only y of squared norm <=7 could improve. Each nonzero y
\\ has coordinatewise nearest x, including all half-integer ties.
firstshell(T,pol,n)={
  my(mu=4/9,words=List(),yc=0,xc=0,f,h,near,choices,src,val);
  for(i=0,2*n-1,listput(words,[Mod(x,pol)^i,0,0]~));
  forvec(y=vector(n,i,[-2,2]),
    my(qy=y*y~);
    if(qy==0 || qy>7,next);
    yc++;
    f=Mod(Polrev(y),pol); h=Vecrev(lift(-T[1,2]*f/T[1,1]),n);
    near=vector(n,j,round(h[j]));
    choices=vector(n,j,if(2*abs(h[j]-near[j])==1,
                          [floor(h[j]),ceil(h[j])],[near[j],near[j]]));
    forvec(a=choices,
      xc++;
      src=[Mod(Polrev(a),pol),f,0]~; val=size3(T*src);
      if(val<mu,mu=val;words=List());
      if(val==mu,listput(words,src))
    )
  );
  print("source y within cap=",yc," nearest x (all ties)=",xc);
  return([mu,Vec(words)])
};

run()={
  my(n=4,pol=x^n+1,X=Mod(x,pol),alpha=2/3,beta=1/4,s=alpha*beta);
  my(T=[alpha,(7+3*X)/15,X/7;0,beta,(1-X)/11;0,0,1/s]);
  my(Tinv=T^-1,common=denominator(lift(T),1),C=lo(0,1,1));
  my(U0=up(T[1,2]/beta,s*T[1,3],s*T[2,3]));
  my(blocks=[up(0,0,0),lo(0,-1,-1),U0*up(alpha,0,0),lo(-1/alpha,0,0),
      up(alpha-1,0,0),lo(1,0,0),up(-1,0,0)*up(0,0,s),
      lo(0,0,-1/s),up(0,0,s-1),lo(0,0,1),up(0,0,-1)]);
  my(m=#blocks,M=C,orig,mu,winners,orbit,eps,k=8,D,bits,Q,minor,di,adj,H);
  my(images=List(),win,graphmin,imap,delta,idx,bitbound);
  for(j=1,m,M=M*blocks[j]);
  check(M==T && matdet(T)==1 && denominator(lift(common*T),1)==1,"exact factorization");
  orig=firstshell(T,pol,n);mu=orig[1];winners=orig[2];
  orbit=Set(vector(2*n,i,[-X^(i-1),X^(i-1),0]~));
  check(mu==57/400 && Set(winners)==orbit,"unexpected source shell");

  while(1,
    D=2^k;M=C;
    for(j=1,m,M=M*rounded(blocks[j],D,j%2,pol));
    delta=(M/D^m)*Tinv-matid(3);
    eps=sum(i=1,3,sum(j=1,3,l1(delta[i,j])));
    if(eps<1/(16*common^2),break);
    k*=2
  );
  check(0<eps && (1-eps)^2/common^2>4*mu*eps,"insufficient original-grade separation");
  Q=D^(3*m);bits=3*m*k;
  check(matdet(M)==Q && denominator(lift(M),1)==1,"graph determinant");
  minor=M[1..2,2..3];di=matdet(minor);
  adj=[minor[2,2],-minor[1,2];-minor[2,1],minor[1,1]];
  H=apply(z->red(z,Q,pol),M[3,2..3]*adj*unitinverse(di,bits,pol,n));
  check(red(H[1],2,pol)==1 && red(H[2],2,pol)==1,"bad mod-two multipliers");
  for(j=1,3,check(red(M[3,j]-H[1]*M[1,j]-H[2]*M[2,j],Q,pol)==0,"generator check"));
  \\ Both ordinary indices equal Q^n, one by determinant norm and the
  \\ other by surjectivity of e-H1*x1-H2*x2 onto R/Q.
  idx=Q^n;check(logint(idx,2)==n*bits,"index");
  for(i=1,#winners,
    win=M*winners[i];
    check(red(win[3]-H[1]*win[1]-H[2]*win[2],Q,pol)==0,"image not in graph");
    listput(images,win)
  );
  graphmin=size3(images[1]);
  check(#Set(Vec(images))==2*n,"image orbit length");
  for(i=1,#images,check(size3(images[i])==graphmin,"rounded shell split"));
  bitbound=logint(1/eps,2);
  print("n=",n," rank=3; source mu=",mu," original orbit size=",#winners,
    " grid=1/",common^2);
  print("blocks=",m," precision=",k," Q=2^",bits," index=2^",n*bits,
    "; relative operator error <=2^-",bitbound);
  print("H1,H2 in R/2=",[1,1],"; nonnegative lifts at 17 modulo 65537=",
    vector(2,j,lift(subst(lift(H[j]),x,Mod(17,65537)))));
  print("graph minimum bits=",logint(graphmin,2)+1,"; graph shell size=",#images);
  return([Q,H[1],H[2],M,graphmin])
};

result=run();
