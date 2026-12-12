\\ gp -q -f -s 128000000 experiments/ratio_to_sum_filter.gp
\\ Fixed filters, public fractional ideal, independent exact scoring.
real_field(n)={
  my(p='y);for(i=1,logint(n,2)-1,p=p^2-2);nfinit(p);
};
tau(F,a)=Mod(subst(lift(a),'y,-'y),F.pol);
average(F,a)=nfelttrace(F,a)/poldegree(F.pol);
positive(F,a)=a && vecmin(nfeltsign(F,a))>0;
has_point(points,w)=sum(i=1,#points,points[i]==w)>0;
in_ideal(F,I,a)=denominator(I^-1*nfalgtobasis(F,a))==1;

fixture(F,f)={
  my(n=#f,z=Mod('z,'z^n+1),x=subst(Polrev(f,'x),'x,z));
  my(val=Mod('y,F.pol),an=2,bn=val,h=f*f~);
  for(k=1,n-1,
    h+=bn*sum(j=1,n-k,f[j]*f[j+k]);[an,bn]=[bn,val*bn-an]);
  if(subst(lift(h),'y,z+1/z)!=x*subst(lift(x),'z,1/z),error("physical norm"));
  (37/19)*h;
};

\\ Public operations in F. Extending to K sends the basis of I to I + zeta I.
public_ratio(F,V)={
  my(l=poldegree(F.pol),tv=matrix(l,l));
  for(i=1,l,tv[,i]=nfalgtobasis(F,tau(F,nfbasistoalg(F,V[,i]))));
  my(A=idealdiv(F,V,idealhnf(F,tv)),den=denominator(A),I=den*A);
  if(idealnorm(F,A)!=1 || den%2==0 || matdet(I)%2==0,error("CRT inputs"));
  my(one=nfalgtobasis(F,1),r=I*lift(Mod(I,2)^-1*Mod(den*one,2))/den);
  if(denominator(A^-1*r)!=1 || lift(Mod(den*r-den*one,2))!=0,error("CRT lift"));
  [A,nfbasistoalg(F,r)];
};

\\ On the true ratio branch this is a real-field version of the exact
\\ second-stage ball: normalized traces are the same over F and K.
sum_ball(F,V,y)={
  my(l=poldegree(F.pol),W=idealmul(F,1+1/y,V),NW=idealnorm(F,W));
  my(s=sqrtnint(floor(1024^l*NW),l)/1024,c=4*s/3);
  if(((2*l)*s)^l<((2*l-1)^l)*NW,error("insufficient relative center precision"));
  my(H=matrix(l,l,i,j,average(F,F.zk[i]*F.zk[j])),center=nfalgtobasis(F,c));
  my(mesh=lcm(denominator(W),denominator(center)),squared=mesh^2);
  my(cap=sqrtnint(floor((400*squared/441)^l*NW^2),l)/squared);
  my(B=matconcat([W,-center]),G=B~*H*B,m=l+1);G[m,m]+=cap+1;
  my(den=denominator(G),red=qflllgram(den*G,1),sol=List());
  if(abs(matdet(red))!=1,error("lift basis"));
  my(raw=qfminim(red~*(den*G)*red,floor(den*(2*cap+1)),,2));
  for(i=1,matsize(raw[3])[2],
    my(v=red*raw[3][,i],k=v[m]);if(abs(k)!=1,next);
    my(z=nfbasistoalg(F,W*v[1..l]/k));
    if(average(F,(z-c)^2)>cap,error("spurious ball vector"));
    if(positive(F,z) && tau(F,z)==z && idealhnf(F,z)==W,listput(sol,z)));
  [W,Set(Vec(sol)),c,NW];
};

\\ Small fixed Chebyshev polynomial lattices on the full integer module
\\ over K. Only F, the public pair (A,r), and k enter the calculation.
lll_ratios(F,A,r,k)={
  my(l=poldegree(F.pol),n=2*l,z=Mod('z,'z^n+1),root=z+1/z);
  my(bas=vector(l,j,subst(lift(nfbasistoalg(F,matid(l)[,j])),'y,root)));
  my(E=matrix(n,n,i,j,polcoef(lift(bas[(j-1)%l+1]*z^((j-1)\l)),i-1)));
  if(abs(matdet(E))!=1,error("bad cyclotomic basis"));
  my(zero=matrix(l,l),eye=matid(n),pows=vector(k,i,idealpow(F,2*A,1-i)));
  my(blocks=matrix(k,k,i,j,matrix(n,n)));
  for(j=1,k,for(i=1,j,
    my(a=binomial(j-1,i-1)*(-r)^(j-i),L=matrix(l,l));
    for(b=1,l,L[,b]=nfalgtobasis(F,a*nfbasistoalg(F,pows[j][,b])));
    blocks[i,j]=E*matconcat([L,zero;zero,L])));
  my(B=matconcat(blocks));
  my(C=matrix(k,k,i,j,polcoef(simplify((1+'x)^(k-1)*subst(polchebyshev(j-1,1,'x),'x,('x-1)/('x+1))),i-1)));
  if(abs(matdet(C))!=2^((k-1)^2),error("Chebyshev determinant"));
  my(Q=(C*C~)^-1,G=B~*matconcat(matrix(k,k,i,j,Q[i,j]*eye))*B);
  my(reduced=qflllgram(denominator(G)*G,1));
  if(abs(matdet(reduced))!=1,error("LLL transformation"));
  my(P=B*reduced,rels=List(),cf=vector(k),cg=vector(k),inv=E^-1);
  for(i=1,n*k,for(j=1,k,
    my(v=inv*P[(j-1)*n+1..j*n,i]);cf[j]=nfbasistoalg(F,v[1..l]);cg[j]=nfbasistoalg(F,v[l+1..n]));
    my(p=gcd(Polrev(cf,'x),Polrev(cg,'x)));
    if(poldegree(p)>0,listput(rels,p/pollead(p))));
  my(candidates=List());rels=Set(Vec(rels));
  for(i=1,#rels,
    my(rs=nfroots(F,rels[i]));
    for(j=1,#rs,my(y=Mod(lift(rs[j]),F.pol));
      if(subst(rels[i],'x,y)!=0,error("factorization check"));
      if(positive(F,y) && y*tau(F,y)==1 && idealhnf(F,y)==A && in_ideal(F,2*A,y-r),
        listput(candidates,y))));
  Set(Vec(candidates));
};

run_cell(n,ternary)={
  my(F=real_field(n),l=n/2,stats=vector(6),recover=vector(4),runs=0);
  for(sample=1,8,
    setrand(2026120600+100*n+sample);
    my(f=if(ternary,vector(n,i,random(3)-1),vector(n,i,2*random(2)-1)));
    if(!f,next);runs++;
    my(h=fixture(F,f),V=idealhnf(F,h),pub=public_ratio(F,V),A=pub[1],r=pub[2]);
    my(found=Set([]));
    if(n<=16,for(k=2,3,
      my(ys=lll_ratios(F,A,r,k));found=setunion(found,ys);
      recover[k-1]+=has_point(ys,h/tau(F,h))));
    \\ The following scores the actual ratio, including inputs where LLL missed.
    my(y=h/tau(F,h),z=h+tau(F,h),is_found=has_point(found,y));
    if(y*tau(F,y)!=1 || idealhnf(F,y)!=A || !in_ideal(F,2*A,y-r),error("true ratio residue"));
    my(sb=sum_ball(F,V,y),W=sb[1],zs=sb[2],c=sb[3],NW=sb[4],Nh=idealnorm(F,V));
    if(W!=idealhnf(F,z) || z/(1+1/y)!=h || nfeltnorm(F,1+y)!=NW/Nh,error("sum branch"));
    my(gate=(NW/Nh)^16256<2^(23809*l));
    my(ballhit=has_point(zs,z),cost=average(F,(z-c)^2));
    if(ballhit!=((441*cost)^l<=400^l*NW^2),
      error("lift and exact radius disagree: ",[n,ternary,sample,z,zs,c,cost,NW]));
    my(trace=(10*average(F,z))^l<17^l*NW);
    my(chi=average(F,h)*average(F,1/h),fp=(chi<=3*logint(2*n,2)));
    stats+=[gate,ballhit,trace,fp,gate&&ballhit&&fp,gate&&(ballhit||trace)&&fp];
    recover[3]+=is_found;recover[4]+=is_found&&ballhit&&fp);
  printf("%2d  %7s   %d     %d    %d    %d   %d    %d       %d     %s\n",
    n,if(ternary,"ternary","sign"),runs,stats[1],stats[2],stats[3],stats[4],stats[5],stats[6],
    if(n<=16,Str(recover)," --"));
};

main()={
  print(" n   law     inputs  k128 ball trace FP  joint  +trace  LLL[k2,k3,union,ball+FP]");
  for(k=3,5,for(t=0,1,run_cell(2^k,t)));
};
iferr(main(),E,print(E);quit(1));
