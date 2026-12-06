\\ Run with gp -fq experiments/affordable_component_listing.gp
\\ Each prefix uses one homogeneous SVP witness. The independent exhaustive
\\ boxes at the end of each fixture verify both the list and the whole trie.

check(ok, msg) = if(!ok, print("FAIL ",msg);quit(1));
coeffs(z, m) = vector(m, i, polcoef(lift(z), i-1))~;
elem(v, pol) = Mod(Polrev(Vec(v),X), pol);
atroot(v, root, modulus) = lift(subst(Polrev(Vec(v),X),X,Mod(root,modulus)));

\\ In the basis g*eta^i of a principal A=gS, reduction in A/l^j A
\\ evaluates the coefficient word at a lifted split root modulo p^j.
rowkernel(row, modulus) = {
  my(H=matid(#row));
  check(row[1]==1, "unit pivot");
  H[1,1]=modulus;
  for(i=2,#row,H[1,i]=-lift(Mod(row[i],modulus)));
  H
};

shortest(H, G) = {
  my(B=H*qflllgram(H~*G*H), ans=qfminim(B~*G*B,,1,2));
  my(v=B*ans[3][,1], value=v~*G*v);
  check(value==round(ans[2]) && v!=0*v, "SVP witness");
  [value,v]
};

rootrow(m, root, modulus) = vector(m,i,lift(Mod(root,modulus)^(i-1)));

pickprime(m, G, cap, tagcap) = {
  my(p=2*m+1, root, H);
  while(1,
    if(isprime(p),
      root=lift(znprimroot(p)^((p-1)/(2*m)));
      H=rowkernel(rootrow(m,root,p),p);
      if(shortest(H,G)[1]>cap && shortest(H,matid(m))[1]>tagcap,
        return([p,root])));
    p+=2*m)
};

liftroot(m, root, modulus, p) = {
  my(c=lift(Mod(root,p*modulus)^m+1));
  check(c%modulus==0, "root at previous depth");
  my(d=lift(-Mod(c/modulus,p)/Mod(m*root^(m-1),p)));
  my(r=root+d*modulus);
  check(lift(Mod(r,p*modulus)^m+1)==0, "Hensel root");
  r
};

\\ Compare mu to C*(1+sqrt(m*K))^2 exactly.
isolated(mu, C, m, K) = {
  my(d=mu/C-1-m*K);
  d>0 && d^2>4*m*K
};

boxwords(G, C) = {
  my(m=matsize(G)[1], dual=G^-1, out=List(), bounds);
  bounds=vector(m,i,my(b=sqrtint(floor(C*dual[i,i])));[-b,b]);
  forvec(v=bounds,if(v!=0*v && v*G*v~<=C,listput(out,v~)));
  Vec(out)
};

replay(G, C, K) = {
  my(m=matsize(G)[1], pol=X^m+1, Iden=matid(m), lam=C/(K-1), cap=C+lam);
  my(pair=pickprime(m,G,cap,K), p=pair[1], root=pair[2], modulus=p);
  my(J=matrix(2*m,2*m,i,j,if(i<=m && j<=m,G[i,j],
                              if(i>m && j>m,lam*Iden[i-m,j-m],0))));
  my(scale=denominator(J), parents=[0], history=List(), answer=List());
  my(falseleaves=0, fractions=0, callsbydepth=List(), positives=List());
  while(1,
    my(row=rootrow(m,root,modulus), H=rowkernel(row,modulus));
    my(last=isolated(shortest(H,G)[1],C,m,K), good=List(), count=0);
    for(i=1,#parents,for(d=0,p-1,
      my(u=parents[i]+d*(modulus/p));
      if(u%p==0,next);
      count++;
      my(graph=rowkernel(concat(row,-u*row),modulus), sol=shortest(graph,scale*J));
      if(sol[1]>scale*cap,next);
      my(v=sol[2], y=vecextract(v,vector(m,j,j)), t=vecextract(v,vector(m,j,m+j)));
      check(y!=0*y && y~*G*y<=C && t~*t<=K && atroot(t,root,p)!=0,"tag bounds");
      check((atroot(y,root,modulus)-u*atroot(t,root,modulus))%modulus==0,"tag");
      listput(good,u);
      if(last,
        my(x=coeffs(elem(y,pol)/elem(t,pol),m));
        if(denominator(x)!=1,fractions++;
          check(t~*t>1,"nonintegral lift requires a non-root tag"));
        if(denominator(x)==1 && x~*G*x<=C && atroot(x,root,modulus)==u,
          listput(answer,x),falseleaves++))));
    listput(callsbydepth,count); listput(positives,#good);
    listput(history,[root,modulus,Set(Vec(good))]);
    if(last,break);
    parents=Vec(good); root=liftroot(m,root,modulus,p); modulus*=p);

  my(words=boxwords(G,C), tags=boxwords(Iden,K));
  \\ Check the selected prime and strict terminal bound without an SVP oracle.
  my(small=boxwords(G,cap));
  for(i=1,#small,check(atroot(small[i],root,p)!=0,"first component kernel"));
  for(i=1,#tags,check(atroot(tags[i],root,p)!=0,"first tag kernel"));
  small=boxwords(G,C*(2+sqrtint(m*K))^2);
  for(i=1,#small,if(!isolated(small[i]~*G*small[i],C,m,K),
    check(atroot(small[i],root,modulus)!=0,"terminal kernel")));
  check(Set(Vec(answer))==Set(words) && #answer==#words,"complete affordable list");
  for(i=1,#history,
    my(r=history[i][1], M=history[i][2], expected=List());
    for(y=1,#words,for(t=1,#tags,
      if(words[y]~*G*words[y]+lam*(tags[t]~*tags[t])<=cap,
        my(u=lift(Mod(atroot(words[y],r,M),M)/Mod(atroot(tags[t],r,M),M)));
        listput(expected,u))));
    check(Set(Vec(expected))==history[i][3],"all positive prefixes"));
  print("PASS degree=",m," p=",p," lambda=",lam," calls=",Vec(callsbydepth),
        " positive=",Vec(positives)," rejected leaves=",falseleaves," words=",#words);
  [fractions,#words]
};

{
  my(gauss=replay(matid(2),2,3));
  check(gauss[1]>0 && gauss[2]==8,"Gaussian false leaf and all eight words");
  \\ Q(x)=Tr((3+eta+eta^-1)*x*xbar)/4 on Z[eta], eta^4=-1.
  my(R=matrix(4,4,i,j,if(i==j+1,1,if(i==1 && j==4,-1,0))));
  replay(3*matid(4)+R+R~,7,3);
}
