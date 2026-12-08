\\ Run with gp -q -f experiments/phased_near_divisor_return.gp .
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,error(msg));

physical(n,t,A,T)={
  my(Q=t^n+1,h=vector(2*n,j,if(j<=n,t^(j-1),A*t^(j-n-1))%Q),B=matid(2*n));
  B[1,1]=Q;for(j=2,2*n,B[1,j]=(-h[j])%Q);
  require(abs(matdet(B))==Q && h*B%Q==0,"basis");
  my(v=ball(B~*B,T));Set(vector(#v,i,B*v[i]));
};
grade_map(V)={
  my(m=Map());for(i=1,#V,my(k=V[i]~*V[i],c=0);mapisdefined(m,k,&c);mapput(m,k,c+1));
  Mat(m);
};
radix(v,t)=sum(i=1,#v,v[i]*t^(i-1));

\\ Exhaust all w of l1 <= 3 and s of l1 <= 1, with delta=0.
charts(n,t,A)={
  my(Q=t^n+1,ws=select(w->w!=0 && vecsum(abs(w))<=3,ball(matid(n),9)),
     ss=ball(matid(n),1),ans=List());
  for(i=1,#ws,for(j=1,#ss,
    my(w=ws[i],s=ss[j],a=lift(centerlift(Mod(A*radix(w,t)-radix(s,t),Q))),g=vector(n));
    for(k=1,n,g[k]=(a+t\2)%t-t\2;a=(a-g[k])/t);
    if(a==0 && g!=0,
      my(H=gcd(t,content(g)),rho=g/H);
      if(vecsum(abs(rho))<=3,
        require((A*radix(w,t)-H*radix(rho,t)-radix(s,t))%Q==0,"acquired identity");
        listput(ans,[w,s,H,rho])))));
  Vec(ans);
};

check(n,H,doSearch)={
  my(t=H*(H+1),m=t^(n/2),Q=m^2+1,A=H+1+H*m,inv=lift(1/Mod(A,Q)),T=3*H^2/2);
  my(expected=[0,1;H^2+1,2*n;H^2+2*H+3,2*n]);
  my(dir=physical(n,t,A,T),rev=physical(n,t,inv,T));
  require(grade_map(dir)==expected && grade_map(rev)==expected,"critical interval");
  require(Set(vector(#dir,i,vector(2*n,j,dir[i][1+(j-1+n)%(2*n)])~))==rev,"swap");
  require((inv*(1+2*t)-H*(1-m)-1)%Q==0,"polynomial denominator");
  print("n=",n," H=",H," t=",t," cap=",T," both complete histograms=",expected);
  if(doSearch,
    my(c=charts(n,t,inv),w=vector(n,i,if(i==1,1,if(i==2,2,0)))~,
       s=vector(n,i,i==1)~,rho=vector(n,i,if(i==1,1,if(i==n/2+1,-1,0))));
    require(setsearch(Set(c),[w,s,H,rho]),"planted denominator chart missing");
    print("  acquired ",#c," charts from reciprocal; includes w=1+2X and s=1"));
};

nonunit()={
  my(n=4,t=3,Q=82,A=42,z=Mod('x,'x^n+1),w=1+z,rho=1,s=3);
  my(pool=ball(matid(2*n),4),kept=List(),falsecount=0);
  for(j=1,#pool,
    my(v=pool[j],x=sum(k=1,n,v[k]*z^(k-1)),y=sum(k=1,n,v[n+k]*z^(k-1)));
    if(subst(lift(w*x+(rho+s)*y),'x,t)%Q==0,
      my(u=(w*x+(rho+s)*y)/(t-z),v1=3*u-rho*y);
      require(denominator(lift(u))==1 && w*x+s*y==v1-z*u,"nonunit reconstruction");
      if(subst(lift(x+A*y),'x,t)%Q==0,listput(kept,v),falsecount++)));
  require(Set(Vec(kept))==physical(n,t,A,4) && falsecount>0,"nonunit filter");
  print("nonunit w(t)=",1+t," mod ",Q," physical ball=",#kept,
        " rejected after both integral divisions=",falsecount);
};

run()={check(4,34,1);check(8,514,0);nonunit()};
iferr(run(),e,print(e);quit(1));
quit;
