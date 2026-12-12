\\ Run gp -fq experiments/cyclic_discriminant_glue.gp
\\ L=Z[zeta_8], q_L=3 q_0, B=2q_L=6 q_0, exponent of B#/B=6.
\\ Small literal Gram first; then full support-distance certificate.
reducepoly(a,h,m)=liftall(lift(Mod(a*Mod(1,m),h*Mod(1,m))));
reciprocal(a,h)=lift(Mod(subst(a,x,Mod(x^(poldegree(h)-1)*-1,h)),h));
combine(a,m,b,k,maxdeg)=sum(i=0,maxdeg-1,lift(chinese(Mod(polcoef(a,i),m),Mod(polcoef(b,i),k)))*x^i);
inverseprime(a,h,p)=liftall(lift(1/Mod(a*Mod(1,p),h*Mod(1,p))));
twoinv(a,h,two)={
  my(b=inverseprime(a,h,2),modulus=2);
  while(modulus<two,modulus=min(two,modulus^2);b=reducepoly(b*(2-a*b),h,modulus));
  b
};
mixedinv(a,h,two,odd)=combine(twoinv(a,h,two),two,inverseprime(a,h,odd),odd,poldegree(h));
sidoncheck(S,t)={
  my(d=Set(),u);
  for(i=1,#S,for(j=1,#S,if(i!=j,
     u=(S[i]-S[j])%t;if(setsearch(d,u),error("Sidon difference repeats")); d=setunion(d,[u])
  )));
  \\ For wrapped sums track unordered pairs directly, including equal taps.
  d=Set();
  for(i=1,#S,for(j=i,#S,u=(S[i]+S[j])%t;
     if(setsearch(d,u),error("unordered Sidon sum repeats")); d=setunion(d,[u])
  )); 1
};
smallgraph(t,dscale)={
  my(n=4,N=n*t,h=x^N+1,two=2^(1+valuation(dscale,2)),ell=3);
  my(S=[0,1,3],g=sum(i=1,#S,x^S[i]),sg=x^t,rt=reducepoly(sg+reciprocal(sg,h),h,two));
  my(c=1+sg-sg^2+2*sg^3,v=if(two==8,1+2*rt,1));
  my(u2=reducepoly(c*twoinv(v,h,two),h,two));
  my(u=combine(u2,two,1+sg^2,ell,N));
  my(f=reducepoly(u*g*mixedinv(reciprocal(g,h),h,two,ell),h,2*dscale));
  if(reducepoly(1+f*reciprocal(f,h),h,2*dscale)!=0,error("incorrect composite norm"));
  if(t>=8,sidoncheck(S,t));
  my(F=matrix(N,N,i,j,if(i>=j,polcoef(f,i-j),-polcoef(f,N+i-j))));
  my(T=matid(N)+F~*F,G=matconcat([T/dscale,F~;F,dscale*matid(N)]));
  if(denominator(G)!=1 || sum(i=1,2*N,G[i,i]%2)!=0 || matdet(G)!=1,error("actual Gram fails"));
  my(J=matrix(N,N,i,j,if(j<N,i==j+1,-(i==1))),JJ=matconcat([J,matrix(N,N);matrix(N,N),J]));
  if(JJ~*G*JJ!=G,error("mark failed"));
  if(dscale==2,
    my(num=0,wt,cols=vector(N,j,sum(i=1,N,(F[i,j]%2)*2^(i-1))));
    \\ A binary graph of nonzero weight four is the only possible extra
    \\ norm-two word. Invertibility excludes a zero second word.
    for(i=1,N,
      if(hammingweight(cols[i])==3,num++);
      for(j=i+1,N,
        wt=bitxor(cols[i],cols[j]);if(hammingweight(wt)==2,num++);
        for(k=j+1,N,if(hammingweight(bitxor(wt,cols[k]))==1,num++))
      )
    );
    print("literal d=2, t=",t,", dim=",2*N,", binary weight-four graph words=",num,", minimum=2, signed shell=",4*N+16*num);
    return()
  );
  if(N>=32,print("literal Gram d=",dscale," t=",t," dimension=",2*N," det=1, integral/even, marking verified; ellipsoid omitted");return());
  my(red=qflllgram(G),res=qfminim(red~*G*red,,1000),z=red*res[3][,1]);
  if(z~*G*z!=res[2],error("bad min"));
  my(v1=z[1..N],v2=F*v1+dscale*z[N+1..2*N]);
  if((norml2(v1)+norml2(v2))/dscale!=res[2],error("original coordinates"));
  print("literal Gram d=",dscale," t=",t," dimension=",2*N," det=1, integral/even, marking verified; minimum=",res[2],", signed count=",res[1],", source marked-block minimum=",dscale)
};
{
  smallgraph(8,2);
  smallgraph(4,6);
  smallgraph(4,12);
  smallgraph(8,6);
  smallgraph(8,12)
}
{
  \\ Full bound for d=6 at the source minimum 6: K=6/(1/6)=36.
  my(K=36,w=2*K+1,l=nextprime(w),S=vector(w,i,2*l*(i-1)+((i-1)^2)%l));
  my(t=2^(1+logint(2*vecmax(S),2)),n=4,N=n*t);
  sidoncheck(S,t);
  \\ Phi_{8t} mod 3 has two irreducibles of degree 2t.  Hence a nonzero
  \\ tap polynomial of degree below t and its unit reciprocal are invertible.
  if(znorder(Mod(3,2*N))!=2*t || vecmax(S)>=t || w%2!=1,error("unit test"));
  for(s=1,K,for(a=1,s,if(w-(a-1)-2*(s-a)<=0,error("no exposed tap"))));
  print("full support-bound fixture: n=4,d=6,K=",K,", taps=",w,", t=",t,", output dimension=",2*N,", odd residue degrees=",2*t,", certified minimum=6, signed shell=",4*N);
  print("large symbolic graph: exact unit, cyclic sums/differences and support bound checked; dense Gram omitted")
}
