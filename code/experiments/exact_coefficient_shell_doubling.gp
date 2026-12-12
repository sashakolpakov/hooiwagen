\\ Run from the repository root with gp -fq experiments/exact_coefficient_shell_doubling.gp
\\ The inputs supply the exact four-square representations; the replay tests
\\ the concentration, exact identities, complete source and target balls.
read("experiments/exact_gram_ball.gp");
fieldpol = x^8+1; upRoot=Mod(x,fieldpol); downRoot=upRoot^2; imunit=downRoot^2; realRoot=downRoot+downRoot^-1;
gal(u,k)=Mod(subst(lift(u),x,upRoot^k),fieldpol);
ct(u)=polcoef(lift(u),0);
embed(u,k)=real(subst(lift(u),x,exp(I*Pi*k/8)));
posreal(u)=u==gal(u,-1) && u==gal(u,9) && ct(u)>0 && ct(u*gal(u,3))>0;
qprod(a,b)=[a[1]*b[1]-a[2]*b[2]-a[3]*b[3]-a[4]*b[4],a[1]*b[2]+a[2]*b[1]+a[3]*b[4]-a[4]*b[3],a[1]*b[3]-a[2]*b[4]+a[3]*b[1]+a[4]*b[2],a[1]*b[4]+a[2]*b[3]-a[3]*b[2]+a[4]*b[1]];
rounded(u,d)=round(d*u)/d;
concentrate(z)={
  my(h=sum(j=1,4,z[j]^2), den=2^16, ts=matrix(2,3), vals, sg, t, w, a,b,f);
  for(k=1,2,
    vals=vector(4,j,embed(z[j],2*k-1)/sqrt(embed(h,2*k-1)));
    sg=if(vals[1]>=0,1,-1);
    for(j=1,3,ts[k,j]=-sg*vals[j+1]/(1+sg*vals[1]))
  );
  t=vector(3,j,rounded((ts[1,j]+ts[2,j])/2,den)+realRoot*rounded((ts[1,j]-ts[2,j])/(2*sqrt(2)),den));
  my(t2=sum(j=1,3,t[j]^2));
  w=qprod(z,concat([(1-t2)/(1+t2)],2*t/(1+t2)));
  a=w[1]+imunit*w[2]; b=w[3]+imunit*w[4]; f=a+upRoot*b;
  if(a*gal(a,-1)+b*gal(b,-1)!=h || !posreal(h/1024-b*gal(b,-1)),error("concentration"));
  my(ff=f*gal(f,-1));
  if((ff+gal(ff,9))/2!=h,error("relative trace"));
  [h,f]
};
gramat(B,h)=matrix(#B,#B,i,j,ct(sum(k=1,#h,h[k]*gal(B[i][k],-1)*B[j][k])));
checkmodel(name,B,zs)={
  my(r=#zs,c=vector(r,j,concentrate(zs[j])),h=vector(r,j,c[j][1]),f=vector(r,j,c[j][2]));
  my(P=vector(#B,i,vector(r,j,f[j]*B[i][j])));
  my(G=gramat(B,h),GG=gramat(concat(P,vector(#P,i,upRoot*P[i])),vector(r,j,1)));
  my(first=ball(G,vecmin(vector(#B,j,G[j,j]))),mu=vecmin(select(t->t>0,vector(#first,i,first[i]~*G*first[i]))));
  my(cap=7*mu/4,small=ball(G,cap),large=ball(GG,cap),s0=Map(),s1=Map(),zero=vector(#B));
  for(i=1,#small,
    my(v=small[i], val=v~*G*v);
    mapput(s0,Str(concat(Vec(v),zero)),val);
    mapput(s0,Str(concat(zero,Vec(v))),val)
  );
  for(i=1,#large,mapput(s1,Str(Vec(large[i])),large[i]~*GG*large[i]));
  if(Mat(s0)!=Mat(s1), error("full signed balls or exact grades differ"));
  my(c0=sum(i=1,#small,small[i]~*G*small[i]==mu));
  print(name,": dim=",#B,"->",2*#B,", mu=",mu,", signed minima=",c0,"->",2*c0,", cap=",cap,", nonzero ball=",#small-1,"->",#large-1);
};
checkmodel("quartic (1-downRoot)R",vector(4,j,[(1-downRoot)*downRoot^(j-1)]),[[1/2,1/2,1/2,1/2]]);
checkmodel("same-conductor obstructed 3+sqrt2",vector(4,j,[downRoot^(j-1)]),[[1+realRoot/2,1,realRoot/2,0]]);
Zrows=[[1,realRoot/2,1+realRoot,-1/2],[realRoot-1,realRoot+1,1/2,1]];
base=concat(vector(4,j,[(1-downRoot)*downRoot^(j-1),0]),vector(4,j,[downRoot^j/2,(1+downRoot)*downRoot^(j-1)]));
checkmodel("coupled fractional rank two",base,Zrows);
