\\ Exact marked Gram height compression. From the repository root run
\\ gp -fq -s 256000000 experiments/marked_height_compression.gp
\\ Dependencies: PARI/GP and the existing exact rational ball enumerator.
read("experiments/exact_gram_ball.gp");

check(ok,msg)=if(!ok,error(msg));
energ(G,v)=v~*G*v;
infnorm(v)=vecmax(apply(abs,Vec(v)));
bitlen(x)=if(x,logint(abs(x),2)+1,0);
matbits(M)=vecmax(vector(matsize(M)[2],i,bitlen(infnorm(M[,i]))));
leftinv(P)=(P~*P)^-1*P~;
nint(t)=floor(t+1/2);
negashift(n)=matrix(n,n,i,j,if(j<n,i==j+1,-(i==1)));
uppergram(G,B)={
  my(a=List(),n=matsize(G)[1]);
  for(i=1,n,for(j=i,n,listput(a,G[i,j])));
  listput(a,B);Vec(a)~
};
unpack(w,n)={
  my(G=matrix(n,n),k=0);
  for(i=1,n,for(j=i,n,k++;G[i,j]=G[j,i]=w[k]));
  check(k+1==#w,"Gram dimension");
  [G,w[#w]]
};

\\ A simultaneous rational approximant, with a universal LLL fallback.
\\ For a nonzero bounded functional, p fixes its sign whenever p.c != 0.
approxrow(w,F,force)={
  my(d=#w, scale=(2^(d+2)*8*F)^(d+1), den=denominator(w),q,p,r);
  if(!force,
    for(k=1,d+2,
      p=apply(nint,k*w);r=k*w-p;
      if(4*F^2*(r~*r)<1,return([p,k,0])));
    if(den<=scale,return([den*w,den,1])));
  my(L=matid(d+1));
  for(i=1,d,L[i,d+1]=w[i]);L[d+1,d+1]=1/scale;
  my(T=qflllgram(L~*L),v=T[,1]);
  check(abs(matdet(T))==1,"LLL transform");
  q=v[d+1];p=-vecextract(v,[1..d]);
  if(q<0,q=-q;p=-p);
  r=q*w-p;
  check(q>0 && q<=scale && 4*F^2*(r~*r)<1,"simultaneous LLL certificate");
  [p,q,2]
};

\\ w is an arbitrary rational column. The returned integer weight preserves
\\ sign(w.c) for every integral c of one-norm <= F. All projections use the
\\ original w; the small integer p-columns control intermediate height.
compress(w,F,force=0)={
  my(d=#w,P=matrix(d,0),how=[0,0,0],res=w,k=0,p,row,z);
  check(F>=1 && denominator(F)==1,"integral functional bound");
  while(res!=0,
    res=res/infnorm(res);
    row=approxrow(res,F,force);p=row[1];how[row[3]+1]++;
    z=row[2]*res-p;
    check(denominator(p)==1 && row[2]>0 && 4*F^2*(z~*z)<1,"row accuracy");
    P=matconcat([P,p]);k++;
    check(matrank(P)==k,"dependent approximation row");
    res=w-P*((P~*P)^-1*(P~*w)));
  if(k==0,return([0*w,how,0,1]));
  my(M=vecmax(vector(k,i,infnorm(P[,i]))),base=2*F*M+1,out=0*w);
  for(i=1,k,out=base*out+P[,i]);
  check(denominator(out)==1,"compressed weight integrality");
  [out,how,k,base]
};

\\ Saturated J-closure of all affordable columns in an LLL basis. The
\\ integer kernel of the integer orthogonal equations is the saturation.
visiblepart(G,J,ringdeg)={
  my(n=matsize(G)[1],U=qflllgram(G),B=energ(G,U[,1]));
  check(abs(matdet(U))==1 && J~*G*J==G,"input Gram action");
  my(cut=2^(2*n)*B,small=select(i->energ(G,U[,i])<=cut,[1..n]));
  my(W=vecextract(U,[1..n],small),span=W);
  for(k=1,ringdeg-1,W=J*W;span=matconcat([span,W]));
  my(eqs=matkerint(span~),P);
  if(matsize(eqs)[2]==0,P=matid(n),P=matkerint(eqs~));
  check(matrank(P)==matrank(span) && eqs~*P==0,"saturated span");
  my(T=qflllgram(P~*G*P));
  check(abs(matdet(T))==1,"second LLL");P=P*T;
  my(G0=P~*G*P,J0=leftinv(P)*J*P);
  check(denominator(J0)==1 && J*P==P*J0 && J0~*G0*J0==G0,"restricted marking");
  [P,G0,J0,B,#small]
};

budget(G,J,B,ambient)={
  my(d=matsize(G)[1],A=G/B,tau=trace(A^-1));
  my(D=floor(2*ambient*tau)+1,br=0);
  check(ambient>=d && D>2*ambient*tau,"grid denominator bound");
  for(i=1,d,for(j=i,d,br=max(br,abs(floor(D*A[i,j]))+1)));
  my(col=vecmax(vector(d,j,sum(i=1,d,abs(J[i,j])))));
  \\ The grid functionals have norm <=D+br. The mark equations have
  \\ norm <=1+col^2. A word with either normalized energy <=3 has
  \\ coefficient norm squared <=6*tau; word differences cost <=12*d*tau.
  my(F=ceil(vecmax([D+br,1+col^2,12*d*tau+3,3]))+1);
  [D,F,tau]
};

fixture(pow)={
  my(n=4,J=negashift(n),Id=matid(n),N=3*n,H=2^pow,C=J+J~,Z=matrix(n,n));
  my(L0=matconcat([H*Id+C,Id+J,Z;Id+J~,(H+1)*Id-C,Z;Z,Z,2^(2*N+16)*H*Id]));
  my(J0=matconcat([J,Z,Z;Z,J,Z;Z,Z,J]),S=matid(N),k,i,j);
  \\ Unimodular changes mix the marked lanes before the solver sees them.
  for(k=1,3*N,
    i=1+(7*k+2)%N;j=1+(5*k+4)%N;
    if(i==j,j=j%N+1);S[,j]=S[,j]+(-1)^k*S[,i]);
  my(perm=concat([3,1,2],[4..N]));S=vecextract(S,[1..N],perm);
  check(abs(matdet(S))==1,"hidden basis");
  [S~*L0*S,S^-1*J0*S,H]
};

runfixture(pow)={
  my(input=fixture(pow),G=input[1],J=input[2],N=matsize(G)[1],phys=input[3]);
  my(v=visiblepart(G,J,4),P=v[1],T=v[2],K=v[3],B=v[4],d=matsize(T)[1]);
  check(d==8 && d<N && K^4==-matid(d),"nontrivial rank drop");
  my(bu=budget(T,K,B,N),D=bu[1],F=bu[2],w=uppergram(T,B));
  my(result=compress(w,F),out=unpack(result[1],d),R=out[1],Bc=out[2]);
  check(Bc>0 && K~*R*K==R,"compressed marking");
  my(A=T/B,Ac=R/Bc);
  for(i=1,d,for(j=i,d,
    my(lo=floor(D*A[i,j]));
    check(sign(D*Ac[i,j]-lo)==sign(D*A[i,j]-lo),"lower grid bracket");
    check(sign(D*Ac[i,j]-lo-1)==sign(D*A[i,j]-lo-1),"upper grid bracket")));
  check(qfsign(Ac-A/2)==[d,0] && qfsign(3*A/2-Ac)==[d,0],"spectral grid sandwich");
  my(full=Set(ball(G,3*B)),original=Set(ball(T,3*B)),compressed=Set(ball(R,3*Bc)));
  check(Set(apply(x->P*x,original))==full,"original-ball saturation loss");
  check(original==compressed,"physical cap mismatch");
  my(grades=Set(apply(x->energ(T,x),original)),vals=vector(#grades,i,-1));
  my(counts=vector(#grades));
  for(i=1,#original,
    my(x=original[i],g=energ(T,x),h=energ(R,x),j=setsearch(grades,g));
    if(vals[j]<0,vals[j]=h,check(vals[j]==h,"original tie broken"));
    counts[j]++;check(sign(g-3*B)==sign(h-3*Bc),"boundary sign"));
  for(i=2,#vals,check(vals[i]>vals[i-1],"distinct grade ordering"));
  check(grades[2]==phys && grades[3]==phys+1 && counts[2]==8 && counts[3]==8,"native near-tie");
  print("marked rank=",N," restricted_rank=",d," J_order=8 LLL_low_columns=",v[5],
        " starting_gram_bits=",matbits(G)," restricted_gram_bits=",matbits(T),
        " compressed_gram_bits=",matbits(R)," B_bits=",bitlen(B)," compressed_B=",Bc);
  print("grid_D=",D," functional_one_norm=",F," approximation_rows=",result[3],
        " row_methods_small_exact_LLL=",result[2]," coefficient_radix=",result[4],
        " whole_ball_words=",#full," grades=",#grades);
  print("first_two_nonzero_original_grades=2^",pow,",2^",pow,"+1 compressed_first_two=",
        [vals[2],vals[3]]," grade_counts=",counts," compressed_grades=",vals);
};

\\ Force the arbitrary-rational simultaneous-approximation LLL entry point.
\\ Exhaust all bounded integer functionals independently in dimension three.
testrows()={
  my(F=5,w=[2^220+31,-2^218+19,2^214-107]~,r=compress(w,F,1));
  my(cnt=0);
  forvec(c=vector(3,i,[-F,F]),if(sum(i=1,3,abs(c[i]))<=F,
    check(sign(c*w)==sign(c*r[1]),"standalone sign comparison");cnt++));
  check(r[2][3]>0,"LLL fallback not exercised");
  print("standalone dim=3 one_norm=",F," checked_functionals=",cnt,
        " input_bits=",bitlen(infnorm(w))," output_bits=",bitlen(infnorm(r[1])),
        " LLL_rows=",r[2][3])
};
iferr(testrows();runfixture(4096),E,print(E);quit(1));quit;
