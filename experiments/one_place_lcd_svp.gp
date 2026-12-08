\\ Run from the repository root: gp -q -f -s 256000000 experiments/one_place_lcd_svp.gp
\\ Exact finite replay. The lattice oracle traverses rational
\\ ellipsoids and returns every point, including all ties and both signs.
read("experiments/exact_gram_ball.gp");
ensure(ok,why)=if(!ok,error(why));
energy(u)=u~*u;
iceilroot(t)={my(z=sqrtint(floor(t)));if(z^2<t,z+1,z)};

\\ Coefficient order is increasing within each track. Evaluation at omega
\\ uses the columns of E, with F_p^2 written in the basis 1,i (i^2=-1).
coefs(f,n)=vector(n,j,polcoef(f,j-1))~;
mulfield(u,v)=[u[1]*v[1]-u[2]*v[2],u[1]*v[2]+u[2]*v[1]]~;
fnorm(u)=u[1]^2+u[2]^2;
fpow(u,k)={
  my(v=[1,0]~);
  while(k,if(k%2,v=mulfield(v,u));u=mulfield(u,u);k=k\2);
  v;
};

evaluation(n,p)={
  if(n==4,
    my(o=1/sqrt(Mod(2,p)));return([1,o,0,-o;0,o,1,o]*Mod(1,p)));
  my(w,k=0);
  while(1,
    \\ (k+i)/(k-i) is a norm-one element of F_p[i].
    my(z=Mod(1,p)*[k^2-1,2*k]~ / Mod(k^2+1,p));
    w=fpow(z,(p+1)/(2*n));
    if(fpow(w,n)==[-1,0]~,break);
    k++;
    ensure(k<p,"norm-one group enumeration"));
  matconcat(vector(n,j,Mod(1,p)*fpow(w,j-1)));
};

linekey(u)=if(u[1], [1,lift(u[2]/u[1])], if(u[2],[0,1],[]));
lines(u,E)=Set(vector(matsize(E)[2],j,linekey(mulfield(u,E[,j]))));
orbit_ok(orb,old,n)=(#orb==n && !setsearch(orb,[]) && !#setintersect(orb,old));

\\ Integer coefficient matrix for multiplication by a polynomial matrix.
operator(U,n)={
  my(r=matsize(U)[1],S=matrix(n,n,i,j,(i==j+1)-(j==n && i==1)),powers=vector(n,t,S^(t-1)));
  my(A=matrix(r*n,r*n));
  for(i=1,r,for(j=1,r,
    my(piece=sum(t=1,n,polcoef(U[i,j],t-1)*powers[t]));
    for(a=1,n,for(b=1,n,A[(i-1)*n+a,(j-1)*n+b]=piece[a,b]))));
  A;
};

\\ The parity-check columns are raw F_p^2 values; projectivization is only
\\ for rejecting proportional columns. Generator G is a full polynomial
\\ GRS evaluation matrix for the resulting coefficient code itself.
verify_code(P,p)={
  my(N=matsize(P)[2],Pdual=P*P~);
  ensure(matdet(Pdual)!=0,"LCD Gram of parity checks");
  for(i=1,N,for(j=1,i-1,ensure(matdet(matconcat([P[,i],P[,j]]))!=0,"distance below three")));
  my(lambda=0);
  while(prod(i=1,N,P[1,i]+lambda*P[2,i])==0,lambda++);
  my(a=vector(N,i,P[1,i]+lambda*P[2,i]),v=vector(N,i,P[2,i]/a[i]));
  my(w=vector(N,i,1/(a[i]*prod(j=1,N,if(i==j,1,v[i]-v[j])))));
  my(G=matrix(N-2,N,i,j,w[j]*v[j]^(i-1)));
  ensure(matrank(G)==N-2 && P*G~==0,"polynomial GRS generator");
  \\ Any three distinct columns give a dependence; pairwise independence
  \\ makes all three coefficients nonzero. This certifies distance exactly 3.
  my(h=matker(P[,1..3])[,1]);ensure(prod(i=1,3,h[i])!=0,"weight-three witness");
  N;
};

kernel_basis(P,p)={
  my(N=matsize(P)[2], piv=P[,1..2], B=matid(N));
  B[1,1]=p;B[2,2]=p;
  for(j=3,N,
    my(v=centerlift(-piv^-1*P[,j]));
    B[1,j]=v[1];B[2,j]=v[2]);
  ensure(matdet(B)==p^2 && P*B==0,"full integer preimage of the single check");
  B;
};

\\ Verify the entire ordinary automorphism group, using only the parity
\\ checks and the intrinsic cube. A row-space map is determined by the
\\ ordered images of two independent columns. Distinct projective columns
\\ ensure that each map preserving all signed columns gives one signed
\\ permutation. Compare the complete set of maps to the scalar rotations.
full_aut(P,E,p)={
  my(n=matsize(E)[2],N=matsize(P)[2],K=kernel_basis(P,p));
  ensure(mathnf(concat(K,p*(K~)^-1))==matid(N),"intrinsic ambient cube");
  my(points=Set(concat(vector(N,i,lift(P[,i])),vector(N,i,lift(-P[,i])))));
  ensure(#points==2*N,"all signs and coordinate columns distinct");
  my(inv=P[,1..2]^-1,maps=List(),tested=0);
  for(i=1,#points,for(j=1,#points,
    my(A=Mod(1,p)*matconcat([points[i],points[j]])*inv);
    if(!matdet(A),next);
    tested++;my(ok=1);
    for(t=1,N,if(!setsearch(points,lift(A*P[,t])),ok=0;break));
    if(ok,listput(maps,lift(A)))));
  my(expected=List());
  for(i=1,n,
    my(w=E[,i],A=[w[1],-w[2];w[2],w[1]]);
    listput(expected,lift(A));listput(expected,lift(-A)));
  ensure(Set(Vec(maps))==Set(Vec(expected)) && #maps==2*n,"entire signed group equals <J>");
  [tested,#maps];
};

build(U,d,B,n=4,strong=0)={
  my(r=matsize(U)[1],g=2*r*n+if(strong,2*n+8*r^2+6,4),c=r*n+2*r*g,a=1);
  ensure(!strong || n>4*r,"strict orbit counting condition");
  while(a<16*c*(B+2),a*=2);
  my(T=(1+a^2)*(B+1/2),M=d*(1+a+c)*iceilroot(T),base=2*(1+g)*M+1);
  my(bound=((1+g)*M*sum(i=1,r,base^(i-1)))^n);
  my(p=nextprime(max(sqrtint(bound)+1,16*g+1)));
  while(p%(2*n)!=2*n-1 || d%p==0,p=nextprime(p+1));
  ensure(isprime(p) && p^2>bound && p>16*g && base>2*(1+g)*M,"certified prime or separation parameters");
  my(E=evaluation(n,p));
  ensure(mulfield(E[,n],E[,2])==[-1,0]~ && fnorm(E[,2])==1,"degree-two primitive root");
  my(t=vector(r),old=[],norms=[],ells=List());
  for(i=1,r,
    my(found=0);
    for(ell=0,g-1,
      my(v=base^(i-1)*(E[,1]+ell*E[,2]),orb=lines(v,E));
      my(key=lift(fnorm(v)^(2*r)));
      if(!orbit_ok(orb,old,n) || (strong && setsearch(norms,key)),next);
      listput(ells,ell);t[i]=v;old=setunion(old,orb);norms=setunion(norms,[key]);found=1;break);
    ensure(found && (i>1 || ells[1]==0),"output orbit selection"));
  my(H=matrix(r,r,i,j,a*(i==j)+sum(k=0,n-1,floor(p*polcoef(U[i,j],k)+1/2)*x^k)));
  my(vin=vector(r),fixes=List(),normsum=sum(i=1,r,fnorm(t[i])));
  for(j=1,r,
    my(v0=-sum(i=1,r,mulfield(t[i],E*coefs(H[i,j],n))),found=0);
    for(s=0,g-1,
      for(z=0,g-1,
        my(v=v0-mulfield(t[1],s*E[,1]+z*E[,2]),orb=lines(v,E));
        if(!orbit_ok(orb,old,n) || (j==r && normsum+fnorm(v)==0),next);
        my(key=lift(fnorm(v)^(2*r)));
        if(strong && setsearch(norms,key),next);
        \\ bar(v)/v belongs to mu_{2n} iff the two powers coincide.
        if(strong && j==r && fpow([v[1],-v[2]]~,2*n)==fpow(v,2*n),next);
        H[1,j]+=s+z*x;vin[j]=v;listput(fixes,[s,z]);
        normsum+=fnorm(v);old=setunion(old,orb);norms=setunion(norms,[key]);found=1;break);
      if(found,break));
    ensure(found,"input orbit or norm selection"));
  my(coeff=concat(vin,t),P=matrix(2,2*r*n,i,j,mulfield(coeff[1+(j-1)\n],E[,1+(j-1)%n])[i]));
  ensure(#old==2*r*n && normsum!=0,"distinct orbit lines and nonzero norm sum");
  verify_code(P,p);
  my(A=operator(U,n),D=operator(H,n)-p*A);
  my(error=D-a*matid(r*n));
  ensure(denominator(d*A)==1,"rational source denominator");
  ensure(vecmax(vector(r*n,i,sum(j=1,r*n,abs(error[i,j]))))<=c &&
         vecmax(vector(r*n,j,sum(i=1,r*n,abs(error[i,j]))))<=c,"certified perturbation norm bound");
  ensure(!strong || #norms==2*r,"all powered norm labels distinct");
  [P,p,a,c,base,T,A,D,Vec(ells),Vec(fixes),E,g];
};

extreme(words)={
  my(nonzero=select(v->v!=0,words));
  if(!#nonzero,return([0,[]]));
  my(best=vecmin(vector(#nonzero,i,energy(nonzero[i]))));
  [best,Set(select(v->energy(v)==best,nonzero))];
};

test_case(name,U,d,B,n=4,strong=0)={
  my(stamp=getwalltime(),data=build(U,d,B,n,strong),P=data[1],p=data[2],a=data[3],T=data[6]);
  my(A=data[7],D=data[8],m=matsize(A)[1],N=2*m,K=kernel_basis(P,p));
  my(source=Set(select(v->denominator(A*v)==1,ball(matid(m),B))));
  my(raw=ball(K~*K,T),target=Set(vector(#raw,i,K*raw[i])));
  my(expected=Set(vector(#source,i,concat(source[i],D*source[i]))));
  ensure(target==expected,"all low words must be exactly the source lifts");
  my(smin=extreme(source),tmin=extreme(target),projections=Set(vector(#tmin[2],i,tmin[2][i][1..m])));
  ensure(#projections && #setminus(projections,smin[2])==0,"all target minima project to source minima");
  for(i=1,#source,ensure(denominator(D*source[i])==1 && P*concat(source[i],D*source[i])==0,"graph lift syndrome"));
  my(below=(1+a^2)*(smin[1]-1/2));
  ensure(sum(i=1,#target,energy(target[i])<=below)==1,"negative cutoff below source minimum");
  print(name," n=",n," r=",m\n," d=",d," B=",B," a=",a," c=",data[4]," b=",data[5]," p=",p);
  print("  prime bits=",logint(p,2)+1," ell=",data[9]," (s,z)=",data[10]," code=[",N,",",N-2,",3] LCD; GRS rank=",N-2);
  print("  source ball=",#source," target ball=",#target," source minimum=",smin[1]," (",#smin[2]," ties), target minimum=",tmin[1]," (",#tmin[2]," ties), distinct minimizer projections=",#projections);
  if(strong,
    my(res=full_aut(P,data[11],p));
    print("  g=",data[12]," independent signed basis images=",res[1]," ordinary automorphisms=",res[2]," exactly <J>; indecomposable=1"));
  print("  entire ball agrees=1; negative cutoff nonzero count=0; ms=",getwalltime()-stamp);
};

test_lll_prefix()={
  my(n=8,d=2,U=Mat((1+x^4)/d),A=operator(U,n),N=2*n);
  my(integrality=matkerint(matconcat([d*A,-d*matid(n)])));
  my(source=mathnf(integrality[1..n,]),Bspan=vecmax(vector(n,i,energy(source[,i]))));
  my(B=2^(N+1)*Bspan,data=build(U,d,B,n,1),K=kernel_basis(data[1],data[2]));
  my(S=matid(N));
  for(i=1,N-1,S[,i+1]+=(-1)^i*(i+1)*S[,i]);
  forstep(i=N,2,-1,S[,i-1]+=(-1)^i*(N+2-i)*S[,i]);
  S=matrix(N,N,i,j,S[i,1+(j+n-1)%N]);
  ensure(abs(matdet(S))==1,"input scrambling is unimodular");
  my(written=K*S,G=written~*written);
  \\ The selector here receives only the written Gram.
  my(red=qflllgram(G),half=matsize(G)[1]/2,prefix=red[,1..half]);
  ensure(abs(matdet(red))==1,"LLL returns a basis");
  my(found=written*prefix,xpart=found[1..n,]);
  ensure(found[n+1..N,]==data[8]*xpart,"recovered the graph plane");
  ensure(mathnf(xpart)==source,"LLL prefix spans the full integral source");
  my(peak=vecmax(vector(n,j,energy(found[,j]))));
  ensure(peak<data[6],"all acquired basis vectors below separation threshold");
  print("Gram-only LLL prefix: ambient=",N," rank=",half," basis cap=",Bspan,
        " inflated cap=",B," prime bits=",logint(data[2],2)+1,
        " max prefix energy=",peak," saturated graph and source HNF both agree=1");
};

{
  test_case("one track",Mat((1+x+x^2+x^3)/2),2,4);
  test_case("two coupled rows",[(1+x)/3,-x*(1+x)/3;(1+x+x^2)/3,1-x*(1+x+x^2)/3],3,4);
  \\ Here the unperturbed input orbit equals the output orbit, so a
  \\ nonconstant correction is necessary for the coefficient code to be MDS.
  test_case("forced correction",Mat(1),1,2);
  test_case("cyclic ordinary group",Mat((1+x^4)/2),2,2,8,1);
  test_case("coupled cyclic ordinary group",[(1+x)/3,-x*(1+x)/3;(1+x+x^2)/3,1-x*(1+x+x^2)/3],3,2,16,1);
  test_lll_prefix();
}
quit;
