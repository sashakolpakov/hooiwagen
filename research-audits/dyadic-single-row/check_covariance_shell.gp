\\ Run from the repository root with gp -q -f -s 128000000 followed by this path.
read("experiments/exact_gram_ball.gp");
main()={
  my(n=32,p=193,q=2^96,a=2^26,r=94,phi='z^n+1,root=Mod('z,phi),nf=nfinit(phi));
  my(P=idealhnf(nf,p,root-r),Pbar=idealhnf(nf,p,root-lift(1/Mod(r,p))));
  my(U=idealdiv(nf,P,Pbar),cb=matrix(n,n,i,j,polcoef(nf.zk[j],i-1)),basis=cb*U);
  my(RR=13797,zz=Mod(RR,p^2),zn=Mod(n,p^2),d=p^2,v,parity);
  my(check=vector(n,j,v=(zz^(1-j)+p*((j==1)*zn-zz^(1-j)-zz^(j-1)))/zn;lift(v)/d));
  my(h=vector(n,j,parity=(j==1);2*floor((q*check[j]-parity+1)/2)+parity+a*parity));
  my(rho=Mod(Polrev(h-q*check,'z),phi));
  my(rmat=matrix(n,n,i,j,polcoef(lift(rho*root^(j-1)),i-1)));
  my(candidates=ball(basis~*basis,3),lowest=0,ties=0,sources=0);
  for(i=1,#candidates,
    my(u=basis*candidates[i],x=p*u,y=rmat*x);
    if(u==0,next);
    if(u~*u!=3 || denominator(x)!=1 || denominator(y)!=1,error("source shell or integrality"));
    sources++;
    my(c=x~*x+y~*y);
    if(!lowest || c<lowest,lowest=c;ties=0);
    if(c==lowest,ties++);
  );
  if(sources!=1024 || !ties,error("incomplete shell"));
  print("source signed shortest words=",sources," compiled graph minimum=",lowest," signed ties=",ties);
};
iferr(main(),e,print(e);quit(1));quit;
