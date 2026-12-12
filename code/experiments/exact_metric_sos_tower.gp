\\ Run with gp -q -f experiments/exact_metric_sos_tower.gp .
\\ Exact identities in Q[X]/(X^n+1); no floating Gram tests.

require(ok,message)=if(!ok,error(message));
star(A,z)=matrix(matsize(A)[2],matsize(A)[1],i,j,subst(lift(A[j,i]),'x,1/z));
galois(A,z,k)=matrix(matsize(A)[1],matsize(A)[2],i,j,subst(lift(A[i,j]),'x,z^k));
ct(v)=polcoef(lift(v),0);

four_squares(d)={
  require(d>0,"terminal pivot is not positive");
  my(v=qfsolve(matdiagonal([1,1,1,1,-d])));
  require(type(v)=="t_COL" && v[5]!=0,"rational four-square solver failed");
  my(a=vector(4,j,v[j]/v[5]));
  require(a*a~==d,"invalid four-square certificate"); a;
};

tower(input,n,z)={
  my(A=input,r=matsize(A)[1],k=valuation(n,2),b=1/(2*k),pieces=List());
  require(2^k==n && k>=1 && A==star(A,z),"input must be dyadic and Hermitian");
  forstep(d_exp=k,1,-1,
    my(d=2^d_exp,conjA=galois(A,z,1+d),S=(A+conjA)/2,D=(A-conjA)/2);
    my(V=b*matid(r)+D/(2*b),nextA=S-b^2*matid(r)-D^2/(4*b^2));
    require(V==star(V,z) && nextA==star(nextA,z),"lost Hermitian symmetry");
    require(nextA==galois(nextA,z,1+d),"residual did not descend");
    require(A==star(V,z)*V+nextA,"one-step SOS identity failed");
    listput(pieces,V); A=nextA);
  my(H=matrix(r,r,i,j,ct(A[i,j])));
  require(A==H,"terminal matrix is not rational");
  my(L=qfgaussred(H),U=matrix(r,r,i,j,if(i==j,1,if(j>i,L[i,j],0))));
  require(U~*matdiagonal(vector(r,i,L[i,i]))*U==H,"terminal LDL failed");
  for(i=1,r,
    my(s=four_squares(L[i,i]));
    listput(pieces,matrix(4,r,l,j,s[l]*U[i,j])));
  my(C=matconcat(Vec(pieces)~));
  require(star(C,z)*C==input,"global SOS identity failed");
  forstep(j=1,2*n-1,2,
    my(Cj=galois(C,z,j));
    require(star(Cj,z)*Cj==galois(input,z,j),"embedding identity failed"));
  C;
};

\\ Construct one near-identity input without giving its decomposition to tower().
\\ This seeds the terminal rational pivots so the finite check is reproducible.
fixture(n,z)={
  my(k=valuation(n,2),b=1/(2*k),e=1/10^7,a=1-k*b^2,
     A=[a,e;e,a+e^2/a],prev=0,noncommuting=0);
  for(j=1,k,
    my(xi=z^(n/2^j),D=e*[xi+1/xi,xi;1/xi,0],V=b*matid(2)+D/(2*b));
    if(j>1 && D*prev!=prev*D,noncommuting=1);
    A+=star(V,z)*V; prev=D);
  require(noncommuting,"example is simultaneously diagonal at all steps");
  my(E=A-matid(2),bound=vecmax(vector(2,i,sum(j=1,2,sum(l=0,n-1,
    abs(polcoef(lift(E[i,j]),l)))))));
  require(bound<1/(100*k^3),"fixture does not pass the spectral bound"); A;
};

gram_cost(x,A,z)=ct((star(Mat(x),z)*A*x)[1]);
column_cost(v)=sum(i=1,#v,vecsum(vector(#Vec(lift(v[i])),j,Vec(lift(v[i]))[j]^2)));

check_grades(n,z,A,C)={
  my(d=1,r=matsize(C)[2]);
  for(i=1,matsize(C)[1],for(j=1,r,for(k=0,n-1,
    d=lcm(d,denominator(polcoef(lift(C[i,j]),k))))));
  my(units=vector(r*n,k,vector(r,j,if(j==(k-1)\n+1,z^((k-1)%n),0))~));
  my(words=0);
  for(i=1,#units,
    require(column_cost(d*C*units[i])==d^2*gram_cost(units[i],A,z),"unit grade");
    words++;
    for(j=i+1,#units,forstep(s=-1,1,2,
      my(v=units[i]+s*units[j]);
      require(column_cost(d*C*v)==d^2*gram_cost(v,A,z),"two-site grade");
      words++)));
  print("n=",n," rank=",r," exact rows=",matsize(C)[1],
        " embeddings=",n," physical words=",words," integral scale bits=",logint(d,2)+1);
};

\\ Recompute the rounded split-prime parameters from single_split_syndrome.gp
\\ on its equal-minimum fixture. The two chosen words are in the source kernel.
split_comparison()={
  my(n=2,r=2,z=Mod('x,'x^n+1),A=matid(r),C=tower(A,n,z));
  my(U=[1/(2+z),0;0,2/(2+z)],B=6,d=5,m=n*r,a=16*m*(B+2),cap=(1+a^2)*(B+1/2));
  my(W=(1+a+m)*(sqrtint(floor(cap))+1),radix=2*d*W+1,V=d*W*(1+radix));
  my(start=2^(logint(max(max(d,V^n),2^(4*n)),2)+1),p=1+2*n*ceil(start/(2*n)));
  while(!isprime(p),p+=2*n);
  my(H=matrix(r,r,i,j,a*(i==j)+sum(k=0,n-1,round(p*polcoef(lift(U[i,j]),k))*z^k)));
  my(words=[[2+z,0]~,[0,2+z]~],exact=vector(2),rounded=vector(2));
  for(j=1,2,
    my(v=words[j]);
    require(column_cost(v)==5 && denominator(lift((U*v)[j]))==1,"source membership");
    exact[j]=column_cost(C*v);
    rounded[j]=column_cost(v)+column_cost((H-p*U)*v));
  require(exact==[5,5] && rounded[1]!=rounded[2],"rounded grade split not reproduced");
  print("equal native grades: ",exact,"  rounded prime-packing grades: ",rounded,"  prime=",p);
};

run()={
  forstep(n_exp=3,4,1,
    my(n=2^n_exp,z=Mod('x,'x^n+1),A=fixture(n,z),C=tower(A,n,z));
    check_grades(n,z,A,C));
  \\ Independent forward fixture, with no choices made at the bottom of the tower.
  my(n=8,z=Mod('x,'x^n+1),e=1/100000,A=[1,e;e,1]);
  for(j=1,3,my(xi=z^(n/2^j));A+=e*[0,xi;1/xi,0]);
  require(4*e<1/(100*3^3),"forward spectral bound");
  print1("forward input: "); check_grades(n,z,A,tower(A,n,z));
  split_comparison();
};

iferr(run(),err,print(err);quit(1));
quit;
