\\ Exact full-ring determinant certificate on the predeclared mixed fixture.
read("experiments/exact_gram_ball.gp");
n=8; f=X^n+1; nf=nfinit(f); Q=16; cap=28;
S=Polrev([3,1,0,2,0,6,2,2],X);
mulmat(a)=matrix(n,n,i,j,polcoef(lift(Mod(a*X^(j-1),f)),i-1));
star(a)=polcoef(a,0)-sum(j=1,n-1,polcoef(a,j)*X^(n-j));
{
sm=mulmat(S); km=lift(Mod((matid(n)-sm)^(-1)*sm,8));
H=1+2*Polrev(Vec(km[,1]),X); hm=mulmat(H);
B=matconcat([matid(n),matrix(n,n);hm,Q*matid(n)]);
G=B~*B; pts=ball(G,cap);
shell=select(w->w~*G*w==cap,pts);
if(#pts!=17 || #shell!=16,error("unexpected full graph ball"));
norms=List(); hn=List(); off_reject=0; zero_possible=0; tested=0;
for(a=1,#shell,
  vv=B*shell[a]; v1=Polrev(Vec(vv[1..n]),X);v2=Polrev(Vec(vv[n+1..2*n]),X);
  zv=lift(Mod((v2-H*v1)/Q,f));
  if(denominator(zv)!=1,error("nonintegral free coordinate"));
  hv=lift(Mod(v1*star(v1)+v2*star(v2),f)); if(polcoef(hv,0)!=cap,error("wrong Hermitian profile")); nh=abs(polresultant(f,hv));
  listput(hn,nh);
  jbase=idealadd(nf,idealhnf(nf,v1),idealhnf(nf,2*zv));
  for(mask=0,2^n-1,
    x0=Polrev(vector(n,i,bittest(mask,i-1)),X);
    d0=lift(Mod(zv*x0,f));
    jj=idealadd(nf,jbase,idealhnf(nf,d0));nj=idealnorm(nf,jj);
    listput(norms,nj);
    off_reject+=(Q^(2*n)*nj^2>cap^n*nh);
    zero_possible+=(denominator(jbase^(-1)*nfalgtobasis(nf,d0))==1);
    tested++;
  );
);
print("physical_ball=",#pts," anchors=",#shell," tested=",tested);
print("ideal_norms=",Set(Vec(norms)));
print("profile_norms=",Set(Vec(hn)));
print("off_line_rejections=",off_reject," zero_determinant_possible=",zero_possible);
print("slope_coeff=",vector(n,i,polcoef(H,i-1)));
print("last_v1=",vector(n,i,polcoef(v1,i-1)));
print("last_v2=",vector(n,i,polcoef(v2,i-1)));
print("last_hv=",vector(n,i,polcoef(hv,i-1)));
}
quit;
