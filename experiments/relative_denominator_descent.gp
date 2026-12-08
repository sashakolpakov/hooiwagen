\\ Run at repository root: gp -q -f -s 256000000 experiments/relative_denominator_descent.gp
need(v,msg)=if(!v,error(msg));
hnf(B)={my(d=denominator(B));mathnf(d*B)/d;};
cent(a,p)={my(r=a%p);if(2*r>p,r-p,r);};

\\ Coefficients (real x, imaginary x, real y, imaginary y) of a Gaussian D4.
base()=matrix(4,4,i,j,if(j==1,2*(i==1),(i==1)+(i==j)));
positions(n,k)=[k+1,k+1+n/2,k+n+1,k+1+3*n/2];
extend(n,U)={
  my(B=matrix(2*n,2*n));
  for(k=0,n/2-1,my(pos=positions(n,k));
    for(i=1,4,for(j=1,4,B[pos[i],4*k+j]=U[i,j])));
  B;
};
rot(x)=concat(-x[#x],x[1..#x-1]);
rotateword(x)={my(n=#x/2);concat(rot(x[1..n]),rot(x[n+1..2*n]));};
energy(x,mixed)={
  my(n=#x/2,a=x[1..n],b=x[n+1..2*n]);
  if(!mixed,return(x~*x));
  4*x~*x+2*(a~*rot(b)+b~*rot(a));
};

fixture(n,p,mixed)={
  my(U=base(),C=extend(n,U),e=n/2,order=if(p==2,2,p));
  my(delta=if(mixed,1/2,1),mu=if(mixed,8,2),omega);
  if(p==2,omega=1,omega=lift(znprimroot(p)^((p-1)/(2*n)));need(znorder(Mod(omega,p))==2*n,"split root"));
  my(h=vector(n,i,if(p==2,1/2,lift(Mod(omega,p)^(1-i))/p))~);
  my(o=concat(h,h),L=hnf(matconcat([C,o])),pos=positions(n,0));
  \\ The full basis is literal. Compute contraction as the integral nullspace
  \\ of every off-base physical coefficient, without using the planted U.
  my(other=select(i->!setsearch(Set(pos),i),[1..2*n]));
  my(Z=matkerint(denominator(L)*vecextract(L,other,[1..2*n])));
  my(con=hnf(vecextract(L*Z,pos,[1..4])));
  need(con==hnf(U),"base contraction");
  my(Cext=extend(n,con),D=L^-1*Cext);
  need(denominator(D)==1 && abs(matdet(D))==order,"extension index");
  \\ From this prime-order quotient identify its annihilator by rotation.
  my(Cinv=Cext^-1);
  need(denominator(Cinv*o)==order && denominator(Cinv*(rotateword(o)-omega*o))==1,"cyclic action");
  \\ Hence ann=(p,X-omega). In the ramified case this is (1-X);
  \\ relative f=1 in both cases; v(ann)=1, so local concentration c=1.
  need(order^(4*2*2*denominator(delta))<=2^(numerator(delta)*n),"W gate");
  need(2*2*2^2*denominator(delta)<=numerator(delta)*n,"c gate");
  my(best=0,in_min_cosets=0);
  if(p==2,best=n/2;in_min_cosets=1,
    \\ L/UR_n has p classes. Within each class the two lanes have the
    \\ same residues. Choosing identical nearest integers in them makes
    \\ every Gaussian block sum even, so gives the true least energy.
    for(z=1,p-1,
      my(score=2*sum(i=1,n,cent(z*numerator(h[i]*p),p)^2)/p^2);
      if(!best || score<best,best=score;in_min_cosets=0);
      if(score==best,in_min_cosets++)
    )
  );
  my(outsider_lower=if(mixed,2*best,best));
  need(outsider_lower>mu,"outside window");
  my(base_hits=List());
  forvec(z=[[-1,1],[-1,1],[-1,1],[-1,1]],
    if(z*z~==2 && sum(j=1,4,z[j])%2==0,listput(base_hits,z)));
  need(#base_hits==24,"D4 shell");
  my(count=0);
  for(k=0,e-1,my(ii=positions(n,k));
    for(j=1,#base_hits,
      my(v=vector(2*n,i,0)~);for(g=1,4,v[ii[g]]=base_hits[j][g]);
      need(energy(v,mixed)==mu,"parent root energy");count++));
  \\ Every base block has even q0 and a nonzero block costs at least 2.
  \\ For mixed H all eigenvalues are strictly >2: eigenvalues of J+J*
  \\ have modulus <2. Thus q_H<=8 implies q0<4 and the loop is exhaustive.
  printf("n=%d m=2 r=2 p=%d omega=%d contraction_index=2 quotient=%d W=log2(%d) c=1 delta=%s\n",n,p,omega,order,order,delta);
  printf("  base_mu=%d base_ties=24 ambient_mu=%d signed_ties=%d outsider_q0_min=%s minimizing_nonzero_cosets=%d\n",mu,mu,count,best,in_min_cosets);
  printf("  outsider_energy_lower=%s example_outsider_energy=%s\n",outsider_lower,energy(o,mixed));
};

decline()={
  my(n=16,x=vector(n,i,if(i<=6,(-1)^(i-1),0))~,q0=x~*x);
  my(q=3*q0+2*x~*rot(x));
  need(q==8 && 2*q<3*q0,"delta declines");
  print("L=R,n=16,H=3+X+X^-1: W=c=0, q(x)=8, beta(x)=18, delta<=4/9; decline");
};

runall()={fixture(16,2,0);fixture(32,2,1);fixture(256,7681,0);decline();};
iferr(runall(),err,print(err);quit(1));quit;
