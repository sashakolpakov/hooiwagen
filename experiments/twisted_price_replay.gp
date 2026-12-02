\\ Direct exact fixtures for PROJECTIVE_RESIDUE_DESCENT and DENSE_PROJECTIVE_PRICING.
\\ Run: gp -q experiments/twisted_price_replay.gp
\\ Lists below are PLANTED, not a construction of an independent predictor.
\\ The twisted finite fixture uses exact short-vector enumeration in place of
\\ the released canonical-filtration algorithm, then verifies the entire K-line.
\\ The interpolation fixture constructs its one coefficient lattice without
\\ selecting correct positions, and actually factors over the number field.

default(parisize, 64000000);
ck(test, message) = if(!test, print("FAIL: ",message);quit(1));
N = 8; T = z^N+1; nf = nfinit(T); zz = Mod(z,T);
p0 = 257; p = 553*2^256+1; mu = 5; sig = 5;
ck(553 < 2^256 && lift(Mod(3,p)^((p-1)/2)) == p-1, "Proth certificate");
om = lift(Mod(3,p)^((p-1)/(2*N)));
ck(lift(Mod(om,p)^N) == p-1 && gcd(p,p0)==1, "independent split prime");
f = 2-zz; sf = 2-zz^sig; true_ratio = f/sf;

cv(a) = vector(N,j,polcoef(lift(a),j-1))~;
mm(a) = matrix(N,N,i,j,polcoef(lift(a*zz^(j-1)),i-1));
aut(a) = matrix(N,N,i,j,polcoef(lift(zz^(a*(j-1))),i-1));
ev(a,rho) = lift(subst(lift(a),z,Mod(rho,p)));
en(v) = v~*v;
J = matrix(N,N,i,j,polcoef(lift(zz^j),i-1));
Sg = aut(sig); Si = J^lift(1/Mod(sig,2*N));
B = mm(f); Id = matid(N); fv = cv(f);
ck(Sg^(N/2)==Id && Sg^(N/4)!=Id && matrank(Sg-Id)==N-2,"sigma5 fixes exactly Q(i)");
ck(abs(matdet(B))==p0 && lift(Mod(2,p0)^N)==p0-1, "native ideal");
origred = B*qflll(B); original = qfminim(origred~*origred);
ck(original[2]==mu && original[1]==2*N, "independent original exact SVP");

kernel_row(basis,row) = {
  my(d=matsize(basis)[2], a=row*basis, pivot=0, inv, C=matid(d));
  a=vector(d,j,lift(Mod(a[j],p)));
  for(j=1,d,if(a[j] && !pivot,pivot=j));
  ck(pivot>0,"redundant fixture constraint"); inv=1/Mod(a[pivot],p);
  for(j=1,d,if(j==pivot,C[j,j]=p,C[pivot,j]=-lift(a[j]*inv)));
  mathnf(basis*C)
};

saturated_intersection(basis,span) = {
  my(eq=matker(span~)~*basis);
  mathnf(basis*matkerint(denominator(eq)*eq))
};

exact_leaf(leaf) = {
  my(reduced,answer,w);
  ck(matsize(leaf)[2]==2,"Gaussian leaf must have dimension two");
  reduced=leaf*qflll(leaf); answer=qfminim(reduced~*reduced);
  w=reduced*answer[3][,1];
  ck(en(w)==answer[2] && denominator(B^-1*w)==1,"original membership/energy");
  [answer[2],w]
};

twisted_row(u,v,rho) = {
  vector(2*N,j,if(j<=N,lift(Mod(v,p)*Mod(rho,p)^(j-1)),
   -lift(Mod(u,p)*Mod(rho,p)^(sig*(j-N-1)))))
};

\\ Twisted scalar action diag(J,J^(5^-1)), not the ordinary diagonal action.
{
BD=matrix(2*N,2*N,i,j,if(i<=N && j<=N,B[i,j],
   if(i>N && j>N,B[i-N,j-N],0)));
ST=matrix(2*N,2*N,i,j,if(i<=N && j<=N,J[i,j],
   if(i>N && j>N,Si[i-N,j-N],0)));
rho=om; common_scale=1234567;
u=lift(Mod(common_scale*ev(f,rho),p));
v=lift(Mod(common_scale*ev(f,lift(Mod(rho,p)^sig)),p));
twisted_choices=[[u,v],[1,1]];
M=kernel_row(BD,twisted_row(twisted_choices[1][1],twisted_choices[1][2],rho));
ck(abs(matdet(M))==p*p0^2,"twisted sieve exact index");
ck(denominator(M^-1*ST*M)==1,"twisted R-module stability");
ck(p>(4*N)^N && p*p0^2>(2*mu)^N,"both exact isolation tests");
MR=M*qflll(M); small=qfminim(MR~*MR,2*mu,,2);
ck(small[1]==2*N && small[2]==2*mu,"twisted short signal shell");
s=MR*small[3][,1];
Kline=matrix(2*N,N,i,j,(ST^(j-1)*s)[i]);
signal=concat(fv,fv);
expected=matrix(2*N,N,i,j,(ST^(j-1)*signal)[i]);
ck(matrank(Kline)==N && matrank(matconcat([Kline,expected]))==N,
   "entire twisted K-line equals K.(f,f)");
ck(mathnf(Kline)==saturated_intersection(M,Kline),"twisted line saturation");
top=matrix(N,N,i,j,Kline[i,j]); bottom=matrix(N,N,i,j,Kline[i+N,j]);
diagspan=top*matker(top-bottom);
leaf=saturated_intersection(B,diagspan);
ck(mathnf(leaf)==mathnf(matconcat([fv,cv(zz^(N/2)*f)])),"diagonal is f Z[i]");
twisted_answer=exact_leaf(leaf);
ck(twisted_answer[1]==mu,"twisted Gaussian leaf recovers original SVP");
wrong=kernel_row(BD,twisted_row(twisted_choices[2][1],twisted_choices[2][2],rho)); wrong=wrong*qflll(wrong);
ck(qfminim(wrong~*wrong,2*mu,,2)[1]==0,"incorrect local line rejected at signal cap");
print("twisted: PASS; exact index p, K-line dimension 8, Gaussian leaf dimension 2, minimum 5; incorrect branch NOPE");

\\ One homogeneous interpolation lattice; all listed points are imposed.
k=3; bmax=2; good=6; DD=N*(k+1); C=matid(DD);
lists=vector(N,h,if(h<=good,
   [[lift(Mod(common_scale*ev(f,lift(Mod(om,p)^(2*h-1))),p)),
     lift(Mod(common_scale*ev(sf,lift(Mod(om,p)^(2*h-1))),p))],[1,1]],
   [[1,1],[-1,1]]));
agreement=0;
for(h=1,N,
  rho=lift(Mod(om,p)^(2*h-1));
  if(sum(jj=1,#lists[h],
       lift(Mod(ev(f,rho)*lists[h][jj][2]-ev(sf,rho)*lists[h][jj][1],p))==0),agreement++)
);
ck(agreement==good,"exactly six of eight root lists contain the true ratio");
for(h=1,N,
  rho=Mod(om,p)^(2*h-1);
  for(jj=1,#lists[h],
    u=Mod(lists[h][jj][1],p); v=Mod(lists[h][jj][2],p);
    row=vector(DD,c,my(j=(c-1)\N, a=(c-1)%N);lift(rho^a*u^j*v^(k-j)));
    C=kernel_row(C,row)
  )
);
ck(abs(matdet(C))==p^(N*bmax),"interpolation exact lattice index");
CR=C*qflll(C); which=1;
for(j=2,DD,if(en(CR[,j])<en(CR[,which]),which=j));
hv=CR[,which]; hnorm=en(hv);
H=sum(j=0,k,Mod(sum(a=0,N-1,hv[j*N+a+1]*z^a),T)*x^j);
ck(H!=0,"nonzero formal interpolant");
for(h=1,N,
  rho=lift(Mod(om,p)^(2*h-1));
  for(jj=1,#lists[h],
    u=Mod(lists[h][jj][1],p); v=Mod(lists[h][jj][2],p);
    ck(sum(j=0,k,Mod(ev(polcoef(H,j),rho),p)*u^j*v^(k-j))==0,
       "every supplied homogeneous interpolation equation")
  )
);
\\ Square and raise to N: this is the exact finite norm-bound test in the theorem.
bound2=(k+1)^2*N*(N*mu)^k*hnorm;
ck(bound2^N<p^(2*good),"strict finite-input interpolation norm bound");
ck(subst(H,x,true_ratio)==0,"annihilates f/sigma(f) in characteristic zero");
fac=nffactor(nf,H); recovered=0; leaf_energies=List(); best=10^20;
for(j=1,matsize(fac)[1],
  if(poldegree(fac[j,1])==1,
    ratio=Mod(lift(-polcoef(fac[j,1],0)/polcoef(fac[j,1],1)),T);
    if(ratio==true_ratio,recovered=1);
    eq=(Id-mm(ratio)*Sg)*B;
    KZ=matkerint(denominator(eq)*eq);
    if(matsize(KZ)[2],
      answer=exact_leaf(mathnf(B*KZ));
      listput(leaf_energies,answer[1]); best=min(best,answer[1])
    )
  )
);
ck(recovered && best==mu,"field factorization plus original Gaussian SVP");
print("interpolation: PASS; degree 3, dimension 32, 6/8 correct root lists, coefficient norm^2 ",hnorm,
      "; factored field roots ",matsize(fac)[1],", Gaussian leaf minima ",vecsort(Vec(leaf_energies)));
print("PASS: both actual constructions, original prime ideal, certified 266-bit auxiliary prime; planted lists and finite filtration substitute explicitly scoped");
}
quit;
