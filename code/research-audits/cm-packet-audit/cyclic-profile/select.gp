\\ Inputs G,J,h only; population budget Wcap is fixed by the protocol.
ck(ok,msg)=if(!ok,error(msg));
rows(M)=vector(matsize(M)[1],i,Vec(M[i,]));
put(key,v)=print(key," ",v);
vis(k,slack)={
  nodes++;if(nodes%10000==0,put("NODE_MARK",nodes));if(nodes>2000000,error("two-million-node limit"));
  if(k==0,if(xx!=0,listput(hits,RU*xx));return());
  my(off=sum(j=k+1,#xx,tri[k,j]*xx[j]),a=numerator(off),b=denominator(off),rad=sqrtint(floor(slack*b^2/tri[k,k])));
  for(i=ceil((-rad-a)/b),floor((rad-a)/b),xx[k]=i;vis(k-1,slack-tri[k,k]*(i+off)^2));
};
ball(Q)={
  RU=qflllgram(Q,1);ck(abs(matdet(RU))==1,"nonunimodular submodule LLL");
  my(n=matsize(Q)[1],G0=RU~*Q*RU);tri=qfgaussred(G0);
  my(upper=matrix(n,n,i,j,if(i==j,1,if(i<j,tri[i,j],0))),diag=matdiagonal(vector(n,i,tri[i,i])));
  ck(vecmin(vector(n,i,diag[i,i]))>0 && upper~*diag*upper==G0,"LDL check");
  xx=vector(n)~;hits=List();vis(n,1);Vec(hits)
};
selectall(G,J,h,Wcap)={
  my(N=matsize(G)[1],I=matid(N),n=1,powerJ=J,t0=getwalltime());
  while(powerJ!=-I && n<=N,powerJ=powerJ^2;n*=2);
  ck(powerJ==-I && n==32 && J~*G*J==G && denominator(G)==1,"bad input");
  put("START",[N,n,h]);my(U=qflllgram(G,1));ck(abs(matdet(U))==1,"ambient reduction");
  my(Q=U~*G*U,K=U^-1*J*U,energies=vector(N,i,Q[i,i]));
  put("BASELINE",[getwalltime()-t0,vecmin(energies),sum(i=1,N,energies[i]==h),energies]);
  my(ts=getwalltime(),D=mathnfmodid(Q,h),Z=h*D~^-1,Zinv,idx);
  ck(denominator(Z)==1 && denominator(Q*Z/h)==1,"bad integral pairing kernel");
  Zinv=Z^-1;idx=abs(matdet(Z));ck(idx*abs(matdet(D))==h^N,"wrong dual lattice");
  my(JZ=Zinv*K*Z);ck(denominator(JZ)==1 && denominator(JZ^-1)==1,"unstable Z");
  put("INDEX",[getwalltime()-ts,idx]);
  my(odd=List(),classes=Map(),lines=List(),family=List(),attempts=0);
  \\ Code enumerates every rational odd prime of possible residue norm, not just the anticipated one.
  forprime(p=3,Wcap,my(f=znorder(Mod(p,2*n)));if(p^f<=Wcap,listput(odd,[p,f])));
  put("ODD_SUPPORT",Vec(odd));ck(idx%2,"input has dyadic quotient torsion");
  my(dyd=1);while(dyd<=Wcap,put("DYADIC",[dyd,1]);dyd*=2);
  mapput(classes,[],0);put("CLASS",[0,0,[]]);listput(lines,[0,0,0,vector(N)~]);
  for(ii=1,#odd,my(p=odd[ii][1],f=odd[ii][2]);ck(f==1 && p*2>Wcap,"fixture has unexpected small higher/compound ideal");
    my(T=matker(Mod(Z,p)),tors=matsize(T)[2]);put("P_TORSION",[p,tors]);
    for(r=0,p-1,if(Mod(r,p)^n!=-1,next);
      my(ker=matker(Mod(JZ-r*I,p)*T),d=matsize(ker)[2],e=T*ker);
      put("SITE",[p,r,d,p^d]);attempts++;
      if(!d,next);
      my(byline=Map());forvec(v=vector(d,i,[0,p-1]),
        if(v==0,next);my(c=e*v~,key=Vec(lift(c)),j=1);
        while(c[j]==0,j++);my(std=lift(c/c[j]),lk=Vec(std));
        ck(!mapisdefined(classes,key),"duplicate nonzero class");mapput(classes,key,1);put("CLASS",[p,r,key]);
        if(!mapisdefined(byline,lk),mapput(byline,lk,1);listput(lines,[p,r,j,std]))));
  );
  put("CLASS_TOTAL",[matsize(Mat(classes))[1],#lines,attempts]);
  my(words=Map(),seenidx=Map(),powers=vector(n,i,J^(i-1)),workms=getwalltime());nodes=0;
  for(l=1,#lines,my(spec=lines[l],p=spec[1],r=spec[2],j=spec[3],M=Z);
    if(p,M[,j]=Z*spec[4]/p);ck(denominator(M)==1 && abs(matdet(M))*max(1,p)==idx,"wrong overgroup index");
    ck(denominator(M^-1*K*M)==1,"nonstable overgroup");
    my(A=M~*Q*M/h,den=denominator(A),n0=nodes,st=getwalltime());put("GROUP",[l,p,r,den]);
    if(den!=1,put("REJECT_NONINTEGRAL",[l,den]);next);
    my(hs=ball(A),occ=Map(),accepted=0,rejected=0);
    for(i=1,#hs,my(w=M*hs[i],z=Zinv*w,key,order=denominator(z));
      if(order==1,key=[],ck(order==p,"wrong coset denominator");key=Vec(lift(Mod(p*z,p))));
      ck(mapisdefined(classes,key),"unlisted qualifying class");
      if(order!=max(1,p),rejected++;next);
      my(x=U*w,row=x~*G);ck(row*x==h && vector(n-1,j,row*(powers[j+1]*x))==vector(n-1),"original Hermitian profile");
      ck(!mapisdefined(words,Vec(x)),"duplicate accepted word");mapput(words,Vec(x),1);mapput(occ,key,1);accepted++;
      put("WORD",[l,order,key,Vec(x)]));
    put("PRICED",[l,#hs,accepted,rejected,matsize(Mat(occ))[1],nodes-n0,getwalltime()-st]));
  put("DONE",[matsize(Mat(words))[1],nodes,getwalltime()-workms,getwalltime()-t0]);
};
