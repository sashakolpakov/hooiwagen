\\ Exact fixed-seed finite replay. From the repository root:
\\ gp -q -f -s 256000000 experiments/dyadic_winding_reconstruction.gp

wind_shift(m)=matrix(m,m,i,j,(i==j+1)-(i==1 && j==m));
ratbasis(M)=mathnf(denominator(M)*M)/denominator(M);

\\ The public input has no marked generator, winding, coefficients, or scale.
\\ All entries of the Hermitian form on pairs of the supplied integer basis
\\ span its pairing ideal. Multiplication by zeta is the supplied action J.
public_value_ideal(G,J)={
  my(m=matsize(G)[1],S=wind_shift(m),powers=vector(m,k,G*J^(k-1)));
  if(J~*G*J!=G || J^m!=-matid(m),error("invalid public action"));
  my(V=ratbasis(matrix(m,m*m,k,l,powers[k][1+(l-1)\m,1+(l-1)%m])));
  if(ratbasis(S*V)!=V,error("pairing ideal not stable"));
  V;
};

\\ For a power-basis column theta modulo the ideal P, solve theta = t mod P
\\ with an integer t. The Bezout functional on D P^-1 e_1 returns t mod D.
integer_residue(D,Pinv,theta)={
  my(first=D*Pinv[,1],value=D*Pinv*theta,g=D,t=0);
  if(denominator(first)!=1 || denominator(value)!=1,error("wrong annihilator"));
  for(j=1,#first,
    my(z=gcdext(g,first[j]));
    t=(z[1]*t+z[2]*value[j])%D;g=z[3]);
  if(g!=1,error("claimed scalar order not exact"));
  if(denominator(Pinv*(theta-t*matid(#theta)[,1]))!=1,return([]));
  [t];
};

\\ Return one bounded rational r/s lifting h modulo D, or the empty list.
\\ Both signs of s occur in Euclid; sign and magnitude are screened separately.
rational_lift(h,D,H)={
  if(2*H^2>=D,error("uniqueness range absent"));
  my(a=D,b=h%D,c=0,d=1);
  while(b>H,my(q=a\b);[a,b]=[b,a-q*b];[c,d]=[d,c-q*d]);
  if(!d || abs(d)>H || gcd(b,d)!=1 || (b-h*d)%D,return([]));
  [b/d];
};

recover(G,J)={
  my(m=matsize(G)[1],S=wind_shift(m),Id=matid(m));
  my(nf=nfinit('x^m+1),V=public_value_ideal(G,J));
  if(nf.zk!=vector(m,i,'x^(i-1)),error("PARI did not select the power basis"));
  my(tau=matdiagonal(vector(m,j,(-1)^(j-1))),tV=ratbasis(tau*V));
  \\ The positive numerator of V/tau(V) is V/(V+tau(V)); no factorization.
  my(P=idealdiv(nf,V,idealadd(nf,V,tV),1),Pinv=P^(-1),D=denominator(Pinv[,1]));
  if(denominator(D*Pinv)!=1 || abs(matdet(P))!=D^2,error("wrong complex index"));
  my(H=2*(1+sqrtnint(2*D,m/2)),out=List(),nr=0,nscalar=0);
  forstep(a=1,m-1,2,
    my(U=S^a,T=U+U~,v=integer_residue(D,Pinv,T[,1]));
    if(!#v,next);
    nscalar++;
    my(rr=rational_lift(-v[1],D,H));
    if(!#rr,next);
    nr++;
    my(A=numerator(rr[1]),B=denominator(rr[1]));
    if(A<4*B || B<=0,next);
    my(F=A*Id+B*T,Ft=A*Id-B*T);
    if(ratbasis(Ft*V)==ratbasis(F*tV),listput(out,[a,A,B])));
  [Vec(out),D,nscalar,nr];
};

fixture(m,bits,parity)={
  my(S=wind_shift(m),Id=matid(m),a=1+2*random(m/2));
  my(B=2^(bits-1)+2*random(2^(bits-2))+1);
  my(A=4*B+2*random(2^(bits-1))+parity);
  while(gcd(A,B)!=1,A+=2);
  my(U=S^a,F=A*Id+B*(U+U~),S2=S^2);
  \\ The old scalar weight and fractional ideal are both extended from
  \\ the degree-m/2 field, hence cancel in the quotient. Hide this chart.
  my(old=3*Id+S2+S2~,frac=(3*Id-S2)^(-1),P=Id);
  for(j=1,m-1,P[j+1,j]=1+j%4);
  my(G=P~*frac~*old*F*frac*P,J=P^(-1)*S*P);
  my(r=recover(G,J),normreal=sqrtint(matdet(F)));
  if(normreal^2!=matdet(F) || normreal/r[2]!=if(parity,1,2),
     error("incorrect rational intersection or dyadic cancellation"));
  if(r[1]!=[[a,A,B]],error("lost true parameters or accepted a false triple"));
  printf("m=%d planted_a=%d A_bits=%d B_bits=%d D_bits=%d normreal/D=%d tested=%d scalar=%d rational=%d accepted=%d false=%d\n",
    m,a,logint(A,2)+1,logint(B,2)+1,logint(r[2],2)+1,normreal/r[2],m/2,r[3],r[4],#r[1],m/2-#r[1]);
};

run()={
  setrand(2026120619);
  fixture(16,128,1);fixture(16,256,0);
  fixture(32,128,0);fixture(32,256,1);
};
iferr(run(),err,print(err);quit(1));
quit(0);
