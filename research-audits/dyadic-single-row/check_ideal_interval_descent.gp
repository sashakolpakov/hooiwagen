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
