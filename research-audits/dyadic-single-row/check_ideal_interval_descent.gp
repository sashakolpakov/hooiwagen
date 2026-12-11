\\ Small-degree replay of the interval descent, using exhaustive ratio balls.
default(parisizemax, 600000000);
embedelt(x,z)=subst(lift(x),'x,z);
land(x,t,n,Kt)={
  my(step=n/t,f=Polrev(vector(t,i,polcoef(lift(x),(i-1)*step)),'x));
  if(lift(x)!=subst(f,'x,'x^step),return(0)); Mod(f,Kt.pol)
};
embedding(K,Kt,z)={
  my(n=poldegree(K.pol),t=poldegree(Kt.pol),e=z^(n/t));
  matrix(n,t,i,j,nfalgtobasis(K,embedelt(nfbasistoalg(Kt,matid(t)[,j]),e))[i])
};
contract(Kt,H,emb)={
  my(n=matsize(emb)[1],t=matsize(emb)[2],s=denominator(H));
  my(ker=matkerint(concat(s*H,-emb)));
  mathnf(vecextract(ker,vector(t,j,n+j),vector(t,j,j)))/s
};
extendideal(K,Kt,A,z)={
  my(n=poldegree(K.pol),t=poldegree(Kt.pol),eta=z^(n/t),H);
  for(i=1,t,my(v=embedelt(nfbasistoalg(Kt,A[,i]),eta)); if(i==1,H=idealhnf(K,v),H=idealadd(K,H,v)));
  H
};
subset(K,A,B)=idealadd(K,A,B)==B;
solve_node(K,z,P,V,alpha,frame,t,fixture)={
  my(n=poldegree(K.pol),Kt=nfinit('x^t+1),u=Mod('x,Kt.pol),emb=embedding(K,Kt,z));
  my(weight=land(alpha*frame*subst(lift(frame),'x,1/z),t,n,Kt));
  if(!weight,return([0,0]));
  my(Vt=contract(Kt,idealdiv(K,V,frame),emb));
  my(Pt=idealinv(Kt,contract(Kt,idealinv(K,idealdiv(K,P,frame)),emb)));
  if(!subset(Kt,Pt,Vt),return([0,0]));
  if(idealnorm(Kt,Pt)^n*idealnorm(K,V)^t>idealnorm(K,P)^t*idealnorm(Kt,Vt)^n,error("width increased"));
  if(t==2,my(W=idealmul(K,frame,extendideal(K,Kt,Vt,z)));
     if(!subset(K,P,W)||!subset(K,W,V),error("endpoint witness failed"));
     return([1,if(fixture,land(fixture/frame,t,n,Kt)!=0,0)]));
  my(tau(x)=nfgaloisapply(Kt,-u,x),Va=idealdiv(Kt,Vt,tau(Pt)),h=subst(lift(weight),'x,-u)/weight);
  if(t>=8,forprime(p=2,3,my(pr=idealprimedec(Kt,p));for(j=1,#pr,
     my(v=idealval(Kt,Va,pr[j])); if(v,Va=idealmul(Kt,Va,idealpow(Kt,pr[j],-v))))));
  my(bas=vector(t,i,nfbasistoalg(Kt,Va[,i])));
  my(gram=matrix(t,t,i,j,nfelttrace(Kt,bas[i]*subst(lift(bas[j]),'x,1/u)/h)/t));
  my(den=denominator(gram),hits=qfminim(den*gram,den,,2),out=[0,0]);
  for(j=1,matsize(hits[3])[2],forstep(sign=-1,1,2,
     my(a=nfbasistoalg(Kt,Va*(sign*hits[3][,j])));
     if(a*subst(lift(a),'x,1/u)!=h||a*subst(lift(a),'x,-u)!=1,next);
     my(f=if(a==-1,u,1+a),f0=frame*embedelt(f,z^(n/t)));
     out+=solve_node(K,z,P,V,alpha,f0,t/2,fixture)));
  out
};
check_case(mode)={
  my(n=8,K=nfinit('x^n+1),z=Mod('x,K.pol),id=matid(n));
  my(bar(x)=subst(lift(x),'x,1/z),c=(2+z+z^3)/(1+z^2),alpha=4/(c*bar(c)));
  my(base=c*(3+z^4),d=if(mode==1,2,1+z-z^3),J,P,V,out);
  if(mode==3,
     P=id;V=id;alpha=3+z+1/z;c=0;
     if(abs(nfeltnorm(K,alpha))!=47^2,error("negative certificate norm")),
     J=idealmul(K,base,if(mode==1,1-z,d/bar(d)));
     P=idealmul(K,bar(d),J); V=idealdiv(K,J,d));
  out=solve_node(K,z,P,V,alpha,Mod(1,K.pol),n,c);
  if((mode==3&&out[1]!=0)||(mode<3&&out[2]==0),error("wrong decision or lost hidden line"));
  print("case ",mode,"  index=",idealnorm(K,P)/idealnorm(K,V),"  verified witnesses=",out[1],"  original-line witnesses=",out[2])
};
for(mode=1,3,check_case(mode));

\\ A singleton interval containing no polarized extension, yet at exact
\\ multiplicative distance 17 from one. The prime at z=3 has residue degree 1.
check_soft_singleton()={
  my(n=8,K=nfinit('x^n+1),z=Mod('x,K.pol),Kt=nfinit('x^2+1),one=matid(n));
  my(conj(x)=subst(lift(x),'x,1/z),c=(2+z+z^3)/(1+z^2),alpha=1/(c*conj(c)));
  my(C=idealhnf(K,c*(3+z^4)), prime=idealadd(K,17,z-3), I=idealmul(K,C,prime));
  if(idealnorm(K,prime)!=17,error("expected a split prime"));
  my(profile=idealmul(K,alpha,idealmul(K,I,nfgaloisapply(K,1/z,I))));
  my(emb=embedding(K,Kt,z),lower=contract(Kt,profile,emb));
  if(extendideal(K,Kt,lower,z)==profile,error("singleton unexpectedly descended"));
  my(tau=nfgaloisapply(K,-z,profile), delta=idealdiv(K,profile,tau));
  my(primes=idealprimedec(K,17),prid=select(p->idealhnf(K,p)==prime,primes));
  if(#prid!=1 || idealval(K,delta,prid[1])!=1,error("missing witness at prime over 17"));
  if(idealdiv(K,I,C)!=prime,error("positive extension at distance 17 failed"));
  print("soft singleton  hard witness impossible at 17; minimum distance product=17")
};
check_soft_singleton();

check_triangular_frame()={
  my(z=Mod('x,'x^8+1),i=z^4);
  my(star(M)=mattranspose(subst(lift(M),'x,1/z)));
  my(a=2+z,b=1+z^3,c=1-z^2,B=[a,b;0,c],H0=[5,1+i;1-i,2]);
  my(H=star(B^-1)*H0*B^-1,Q=[1,-H[1,2]/H[1,1];0,1]);
  my(S=[1,-H0[1,2]/H0[1,1];0,1],D=matdiagonal([a,c]));
  if(Q^-1*B*S!=D,error("unknown triangular frame did not diagonalize"));
  my(C=star(D)*star(Q)*H*Q*D);
  if(C!=[5,0;0,8/5],error("base metric failed to descend"));
  print("two-track frame  corrected Hermitian diagonal=",lift(C[1,1]),", ",lift(C[2,2]))
};
check_triangular_frame();

check_dense_gap()={
  my(z=Mod('x,'x^8+1),star(M)=mattranspose(subst(lift(M),'x,1/z)));
  my(B=[1+z,2;z^3,1+z^2],S=[1,0;1/2,1],C=matdiagonal([1,10000]));
  my(H=star(B^-1)*C*B^-1,first=2*B[,1],second=B[,2]/2);
  if(denominator(2*S)!=1||denominator(2*S^-1)!=1,error("guard inclusion"));
  if(star(Mat(first))*H*Mat(first)!=Mat(4),error("first scale"));
  if(star(Mat(second))*H*Mat(second)!=Mat(2500),error("quotient scale"));
  if(B[1,1]==0||B[2,1]==0||2500<=16*4,error("dense flag or gap failed"));
  print("dense two-track flag  first scale 4, quotient scale 2500, guard gap factor 16")
};
check_dense_gap();
