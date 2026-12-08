\\ Exact two-track compiler, including a full unrestricted 8-dimensional check.
\\ Run from the repository root: gp -q -f -s 256M experiments/exact_two_track_metric.gp
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,error(msg));
mulmat(x,S)=sum(j=1,#x,x[j]*S^(j-1));
bitlen(x)=if(x==0,0,logint(abs(x),2)+1);
maxbits(M)=vecmax(vector(matsize(M)[2],j,vecmax(apply(bitlen,M[,j]))));

\\ Test the entire integer domain on which multiplication by F is integral.
domain_hnf(F)={
  my(n=matsize(F)[1],d=denominator(F));
  mathnf(matkerint(matconcat([d*F,-d*matid(n)]))[1..n,]);
};

\\ The only lattice data here are the written Gram and the written marking.
\\ Normalize the orbit of the first written basis vector, then clear the
\\ denominator in its coefficient chart. A dual basis column suffices in both
\\ fixtures; domain equality is certified, rather than assumed from its index.
recover(G,J,S)={
  my(n=matsize(G)[1],O=matid(n));
  for(j=2,n,O[,j]=J*O[,j-1]);
  require(matdet(O)!=0 && J*O==O*S,"inconsistent cyclic orbit");
  my(den=denominator(O^-1),P=den*O^-1,alpha=O~*G*O/den^2);
  require(P~*alpha*P==G && alpha==alpha~ && alpha==mulmat(alpha[,1],S),
          "coefficient Gram recovery failed");
  my(C=mathnf(P),V=C^-1);
  for(j=1,n,
    my(e=mulmat(V[j,]~,S)~);
    if(domain_hnf(e)==C,return([P,alpha,e]))
  );
  error("no generating dual basis column in this fixture");
};

\\ The two real places in degree four give a short square-root calculation.
\\ Numerical square roots only propose integer coefficients; the inequalities
\\ below independently certify the achieved margins using rational matrices.
slope(alpha,e,S,A)={
  my(n=4,E=matid(n),a=alpha[1,1],b=alpha[2,1],s=sqrt(2.));
  require(alpha==a*E+b*(S+S~),"unexpected real field basis");
  my(hi=sqrt(a+b*s),lo=sqrt(a-b*s),root=(hi+lo)/2*E+(hi-lo)/(2*s)*(S+S~));
  my(v=apply(round,(A*root-3*n*E-e)[,1]),F=e+mulmat(v,S));
  require(denominator(F-e)==1,"rounded slope changed coefficient domain");
  my(realpart=(F+F~)/2,lower=realpart+(3*n-n)*E,upper=realpart+(3*n+n)*E);
  require(qfsign(lower)==[n,0] && qfsign(A^2*alpha-lower^2)==[n,0] &&
          qfsign(upper^2-A^2*alpha)==[n,0],"slope outside certified real interval");
  F;
};

full_twists(F,S)={
  my(n=matsize(F)[1]);
  for(j=0,n-1,my(W=S^j*F);
    if(matrank(matrix(n,n,i,k,(W^(k-1))[i,1]))<n,return(0))
  );
  1;
};

compile(G,J,B,full=0)={
  my(n=4,E=matid(n),E2=matid(2*n),S=matconcat([E[,2..n],-E[,1]]));
  my(src=recover(G,J,S),P=src[1],alpha=src[2],e=src[3],A=if(full,2^27,2^17),F=slope(alpha,e,S,A));
  if(full,
    F-=9*n*E;
    for(j=0,3*n,if(full_twists(F+j*(E+S),S),F+=j*(E+S);break()));
    require(full_twists(F,S),"no full-degree slope")
  );
  require(domain_hnf(F)==mathnf(P),"full recovered graph domain differs");
  my(delta=A^2*alpha-E-F~*F,w=delta*(F~*F)^-1);
  require(w==w~ && qfsign(w)==[n,0],"weight is not positive");
  my(T=A^2*B,L=128,seed=(2*E+S+S~)/3,embed=matconcat([P;F*P]));
  require(denominator(embed)==1 && S*P==P*J,"graph not integral or not marked");
  while(1,
    my(V=seed^L,Q=2^32*denominator(V)^2,U=V+E/Q);
    my(row=matconcat([-U*F,E+U]),den=denominator(row),R=den*row,W=w/den^2);
    my(H=E2+R~*W*R,graphG=embed~*H*embed);
    require(denominator(R)==1 && H==H~ && qfsign(H)==[2*n,0],"invalid target");
    require(graphG==A^2*G && R*embed==den*F*P,"graph grades or residuals differ");
    my(extra=w*((U*F)~*(U*F)+(E+U)~*(E+U)));
    require(extra==extra[1,1]*E+extra[2,1]*(S+S~) && extra[2,1]>0 &&
            qfsign(H-(1+2^-8)*E2)==[2,2*n-2],"cold-place relative bound failed");
    my(residual=mathnf(R),small=residual^-1*(R*embed)/Q);
    require(denominator(small)==1,"a Qth residual is outside the actual row image");
    \\ Affine quotient x,y -> z=y-Fx. The metric Schur complement below is in
    \\ rational z-coordinates; the primitive quotient index is included by the
    \\ determinant ratio on full integral bases.
    my(tograph=matconcat([E,0*E;F,E]),Z=tograph~*H*tograph);
    my(Cxy=Z[1..n,n+1..2*n],schur=Z[n+1..2*n,n+1..2*n]-Cxy~*Z[1..n,1..n]^-1*Cxy);
    my(ratio=matdet(H)/matdet(graphG));
    require(schur*(A^2*alpha)==E+extra && qfsign(schur)==[n,0] &&
            matdet(schur)/matdet(P)^2==ratio,"quotient formula or determinant disagrees");
    if(ratio>(if(full,2^(2*n)*T,T))^n,return([P,F,embed,H,R,Q,A,L,ratio,residual,small,alpha,e,den]));
    L*=2;require(L<=4096,"could not certify off-graph exclusion")
  );
};

full_degree_fixture(S)={
  my(n=matsize(S)[1],I=matid(n),Z=0*I,S2=matconcat([S,Z;Z,S]));
  my(out=compile(I,S,2,1),A=out[7],H=out[4]);
  my(U=matrix(2*n,2*n,i,j,if(i==j,1,if(i<j,(i+3*j)%7-3,0))));
  my(G=U~*H*U,J=U^-1*S2*U,integral=denominator(G)*G);
  default(realbitprecision,max(256,2*maxbits(integral)+128));
  my(v=qflllgram(integral)[,1],orb=matrix(2*n,n,i,j,(J^(j-1)*v)[i]));
  my(rel=matker(orb~)~,M=matkerint(denominator(rel)*rel),MGram=M~*G*M);
  require(matrank(M)==n && (v~*G*v)^n*matdet(MGram)<matdet(G),"uncertified recovered line");
  require(mathnf(U*M)==mathnf(out[3]),"wrong saturated line after hiding the target");
  my(words=ball(MGram,A^2));
  require(#words==2*n+1 && #select(x->x~*MGram*x==A^2,words)==2*n,"wrong intrinsic shell");
  print("full-degree fixture: ",n,"/ ",n," signed-rotation representatives generate K; ",
        "LLL line recovered from scrambled target, signed minima=",2*n);
};

hist(words,G)={
  my(bag=Map());
  for(j=1,#words,my(k=words[j]~*G*words[j],old=0);mapisdefined(bag,k,&old);mapput(bag,k,old+1));
  Mat(bag);
};

fixture(name,Bnative,anative,S,scramble,cap)={
  my(n=4,M=Bnative*scramble,J=M^-1*S*M,G=M~*anative*M);
  require(abs(matdet(scramble))==1 && denominator(J)==1 && J^n==-matid(n) && J~*G*J==G,
          "fixture is not an integral marked lattice");
  my(out=compile(G,J,cap),P=out[1],F=out[2],embed=out[3],H=out[4],R=out[5],Q=out[6]);
  my(A=out[7],L=out[8],ratio=out[9],res=out[10],alpha=out[12],T=A^2*cap);
  require(P==M && alpha==anative,"recovered chart differs from fixture truth");
  \\ The independent source and ambient calls see only their own Gram and cap.
  \\ Increase precision for PARI's lattice basis preconditioner. The subsequent
  \\ triangular enumeration uses rational arithmetic and integer endpoints.
  my(Hint=denominator(H)*H);default(realbitprecision,max(256,2*maxbits(Hint)+128));
  my(source=Set(ball(G,cap)),ambient=Set(ball(H,T)));
  my(expected=Set(apply(x->embed*x,source)));
  require(ambient==expected,"unrestricted eight-dimensional ball differs from lifted source");
  my(tally=hist(source,G),ambient_hist=hist(ambient,H/A^2));
  require(tally==ambient_hist && matsize(tally)[1]>=4,"too few or differing exact grades");
  my(mu=tally[2,1],mcount=tally[2,2],mingrade=Set(select(x->x~*H*x==A^2*mu,ambient)));
  require(#mingrade==mcount && #select(y->R*y==0*R[,1],mingrade)==0,
          "a minimum has zero residual or the shell count differs");
  for(j=1,#ambient,
    my(y=ambient[j],z=y[1..n],decoded=P^-1*z);
    require(denominator(decoded)==1 && y[n+1..2*n]==F*z && decoded~*G*decoded*A^2==y~*H*y,
            "an ambient word failed source decoding");
    require(denominator(res^-1*(R*y)/Q)==1,"ambient residual failed Q-divisibility")
  );
  if(name=="dyadic",require(mu==2 && mcount==24,"expected the 24 dyadic minima"));
  print(name,"  A=",A,"  L=",L,"  bits(Q)=",bitlen(Q),"  row-denominator bits=",bitlen(out[14]));
  print("  input dimension=4  unrestricted target dimension=8  source cap=",cap,
        "  signed ball=",#ambient,"  minimum=",mu,"  signed minima=",mcount);
  print("  exact source grades and multiplicities: ",Vec(tally~));
  print("  quotient ratio > cap^4: ",ratio>T^n,"  full row-image Qth parts integral: yes",
        "  distinct strictly cheaper positive multiples per winning residual: Q-1");
};

main()={
  my(E=matid(4),S=matconcat([E[,2..4],-E[,1]]));
  my(D=[2,1,1,1;0,1,0,0;0,0,1,0;0,0,0,1]);
  my(P=[17,-2,-4,-8;0,1,0,0;0,0,1,0;0,0,0,1]);
  my(U=[1,2,-1,3;0,1,1,0;0,0,1,2;0,0,0,1],
     V=[1,-2,3,-1;0,1,0,0;0,2,1,0;0,1,-1,1]);
  require(domain_hnf((matid(4)-S)^-1)==mathnf(D) && abs(matdet(P))==17,"fixture ideals");
  default(realbitprecision,256);
  fixture("dyadic",D,E,S,U,6);
  fixture("split",P,3*E+S+S~,S,V,24);
  full_degree_fixture(S);
};
main();
