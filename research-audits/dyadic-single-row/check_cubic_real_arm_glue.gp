\\ Run at the repository root with gp -q -f -s 160000000 followed by this path.
read("experiments/exact_gram_ball.gp");
ck(condition,message)=if(!condition,error(message));
ratH(A)={my(d=denominator(A)); mathnf(d*A)/d};
coefcol(a,n)=vector(n,j,polcoef(lift(a),j-1))~;

\\ Small end-to-end check with an actual residue table and two reversal pairs.
\\ Infinity is cap+1, and each entry after the first column has a nonzero flag.
smalljoin(n,q,r0,cap)={
  my(m=n/2,M=q,r=Mod(r0,M));
  my(gamma=lift(-r^m),lambda=(1+r)^2/(n*r));
  my(d=vector(m,j,lift((r^j+r^(1-j))/(1+r))),v=lift(lambda*d));
  my(aa=0,bb=0);
  for(u=0,sqrtint(M),my(y=sqrtint(M-u^2));
    if(u^2+y^2==M,forstep(sign=-1,1,2,
      if(gcd(u,y)==1 && (u+sign*y*gamma)%M==0,aa=u;bb=sign*y;break))));
  ck(aa^2+bb^2==M,"square grid for small DP");
  my(inf=2*M*cap+1,answer=inf,rng=sqrtint(2*cap)+2,attempts=0);
  for(h=0,M-1,
    my(menus=vector(m),dp=matrix(M,2,row,col,inf),relaxed=[0]); dp[1,1]=0;
    for(j=1,m,
      my(k=(-2*gamma*h*v[j])%M,A=round(k*bb/M),B=round(k*aa/M),menu=List());
      for(a=-rng,rng,for(b=-rng,rng,
        my(x=aa*(a-A)-bb*(b-B),y=k+bb*(a-A)+aa*(b-B),w=x^2+y^2);
        if(w<inf,listput(menu,[x,y,w]))));
      menus[j]=Vec(menu));
    for(j=1,m/2,
      my(l=m+1-j,ndp=matrix(M,2,row,col,inf),active=List(),scores=List());
      for(a=1,M,for(f=1,2,if(dp[a,f]<inf,listput(active,[a-1,f-1,dp[a,f]]))));
      for(i1=1,#menus[j],for(i2=1,#menus[l],
        my(A=menus[j][i1],B=menus[l][i2],w=A[3]+B[3]);
        if((A[2]-B[1])%2==0 && (B[2]-A[1])%2==0 && w<inf,
          my(key=(d[j]*A[1]+d[l]*B[1])%M);
          for(e=1,#relaxed,if(w+relaxed[e]<inf,listput(scores,w+relaxed[e])));
          for(k=1,#active,my(c=active[k],z=(c[1]+key)%M+1,f=1+(c[2]||w!=0));
            attempts++;ndp[z,f]=min(ndp[z,f],c[3]+w)))));
      dp=ndp;relaxed=Set(Vec(scores)));
    if(n==8 && q==17 && cap==1 && h!=0,
      ck(relaxed==[24,26,30,32,34],"unconstrained unit-label energy set");
      ck(dp[h+1,2]==34,"true unit-label energy"));
    answer=min(answer,dp[h+1,2]));
  print("join n=",n," q=",q," cap=",cap," nonzero=",if(answer==inf,"empty",answer/(2*M)),
        " transitions=",attempts);
  if(answer==inf,-1,answer/(2*M));
};

checkcase(n,q,r0)={
  my(m=n/2,M=q,nf=nfinit('x^n+1),z=Mod('x,nf.pol),ii=z^m);
  my(r=Mod(r0,M)); ck(r^n==-1,"pencil root");
  my(gamma=-r^m,lambda=(1+r)^2/(n*r));
  my(d=vector(m,j,(r^j+r^(1-j))/(1+r)));
  ck(lambda*(d*d~)==1,"normalized reflection row");
  my(Hodd=lift(gamma*(matid(m)-2*lambda*d~*d)));
  ck((Hodd~*Hodd+matid(m))%M==0*matid(m),"orthogonal times square root of minus one");
  my(rev=matrix(m,m,j,k,j+k==m+1),H=Hodd+M*((rev-Hodd)%2));
  my(A=matconcat(vector(m,j,coefcol(z^j+z^(1-j),n))));
  my(Ai=matconcat(vector(m,j,coefcol(ii*(z^j+z^(1-j)),n))));
  my(iso=matconcat([A,Ai])/2);
  ck(2*iso~*iso==matid(n),"cube normalization");
  my(graph=matconcat([matid(m),0*matid(m);H,2*M*matid(m)]),got=iso*graph);
  my(B=idealhnf(nf,q,z-r0),Bbar=idealhnf(nf,q,1/z-r0));
  my(a=0);
  for(u=0,sqrtint(q),my(v=sqrtint(q-u^2));
    if(u^2+v^2==q,
      forstep(sign=-1,1,2,if((u-sign*v*lift(gamma))%q==0,a=u+sign*v*ii;break)));
    if(a,break));
  ck(a!=0,"small test Gaussian generator");
  my(abar=subst(lift(a),'x,1/z),W=idealmul(nf,idealdiv(nf,B,Bbar),abar));
  ck(a*abar==q,"polarizing scalar");
  if(n==32,
    my(t=2*abar/(1+z),tbar=subst(lift(t),'x,1/z));
    my(X=(t+tbar)/2,Y=(t-tbar)/(2*ii));
    my(xs=vector(m,j,polcoef(lift((1+z)*X),j))~,ys=vector(m,j,polcoef(lift((1+z)*Y),j))~);
    ck(ys%2==(rev*xs)%2 && lift(gamma*xs)%q==ys%q,"zero-label local checks");
    ck(xs~*xs+ys~*ys==2*q && d*xs!=0,"relaxed zero-label false grade one");
    my(f=z^13+z^(1-13)-ii*(z+1),fcol=coefcol(f,n));
    ck(d[13]-gamma*d[1]==0 && fcol~*fcol==4,"Gaussian annihilator word");
    ck(subst(lift(f),'x,1/r)==0,"Gaussian annihilator belongs to conjugate B"));
  my(power=matconcat(vector(n,j,coefcol(nf.zk[j],n))));
  ck(ratH(power*W)==ratH(got),"native ideal equals paired graph");
  ck(abs(matdet(got))==q^m && denominator(got~*got/q)==1,"weighted unimodular integral Gram");
  my(red=got*qflll(got),g=red~*red/q,ans=qfminim(g,,1,2),w=red*ans[3][,1]);
  my(mu=w~*w/q,all=ball(g,mu-1));
  for(j=1,#all,if(all[j]~*g*all[j]>0,mu=min(mu,all[j]~*g*all[j])));
  print("n=",n," q=",q," r0=",r0," native-HNF=OK exact-mu=",mu);
};

\\ Enlarged pencil b=6+z in degree four. Compute the address independently.
largepencil()={
  my(n=4,cap=4,q=6^4+1,z=Mod('x,'x^4+1),r=Mod(-6,q),ii=z^2);
  my(b=6+z,bbar=6+1/z,abar=36+ii,generator=b/bbar);
  my(basis=matconcat(vector(n,j,coefcol(b*z^(j-1),n))),ibasis=basis^-1);
  my(t=2*abar*generator/(1+z),X=(t+subst(lift(t),'x,1/z))/2);
  my(h1=subst(lift(X),'x,r),words=List(),winnercount=0);
  my(dualgram=ibasis*ibasis~,prefixgrams=vector(n,j,dualgram[1..j,1..j]^-1));
  my(projected=vector(n),independent=0,atom=coefcol(generator,n));
  ck(gcd(lift(h1),q)==1,"generator for the reflection address");
  ck(qfsign(basis~*basis-4*cap*matid(n))==[n,0],"certified coarse basis");
  ck(gcd(Vec(basis~*atom))==1,"all labels project to the zero coset for the source axis");
  for(h=0,q-1,
    my(v=lift(h/h1)*coefcol(generator,n),w=v-basis*round(ibasis*v),energy=w~*w);
    my(measured=ibasis*v);measured-=round(measured);
    for(k=1,n,my(zz=measured[1..k]);if(zz~*prefixgrams[k]*zz<=cap,projected[k]++));
    if(measured[1]^2<=cap*dualgram[1,1] && measured[2]^2<=cap*dualgram[2,2],independent++);
    ck(denominator(atom~*v)==1,"zero projection has a lift at every label");
    if(energy<=cap,
      my(wpoly=sum(j=1,n,w[j]*z^(j-1)),source=coefcol(wpoly/generator,n));
      ck(denominator(source)==1 && source~*source==energy,"original word and energy");
      t=2*abar*wpoly/(1+z);X=(t+subst(lift(t),'x,1/z))/2;
      ck(subst(lift(X),'x,r)==h,"rounded word has the named address");
      if(energy==1,winnercount++);listput(words,Vec(source))));
  my(reference=ball(matid(n),cap));reference=Set(vector(#reference,j,Vec(reference[j])));
  ck(Set(Vec(words))==reference && #words==#reference,"every source word once");
  ck(projected[n]==#reference && projected[2]<independent,"full and joint projection controls");
  print("large pencil n=",n," q=",q," cap=",cap," labels=",q," words=",#words,
        " shortest=",winnercount," empty=",q-#words);
  print("common projections through 4 ranks 1..4=",projected," two independent=",independent,
        " source-axis zero-projection labels=",q);
};

checkcase(4,17,2);
checkcase(8,17,3);
checkcase(4,697,lift(chinese(Mod(2,17),Mod(3,41))));
checkcase(4,289,155);
checkcase(32,193,94);
ck(smalljoin(8,17,3,0)==-1,"zero cap");
ck(smalljoin(8,17,3,1)==1,"two-cycle joint optimizer");
largepencil();
