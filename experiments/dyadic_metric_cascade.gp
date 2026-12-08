\\ Standalone finite replay from repository root:
\\ gp -q -f experiments/dyadic_metric_cascade.gp
\\ ball uses full rational LDL enumeration, independent of the recursive shell prediction.
read("experiments/exact_gram_ball.gp");

negacyclic_shift(n)=matrix(n,n,i,j,(i==j+1)-(i==1 && j==n));
raise_gram(H)=matrix(2*matsize(H)[1],2*matsize(H)[1],i,j,if((i-j)%2,0,H[(i+1)\2,(j+1)\2]));
lift_word(x,parity)=vector(2*#x,i,if((i-1)%2==parity,x[(i+1)\2],0))~;
nonzero_shell(G,mu)={
  my(points=ball(G,mu), nonzero=select(x->x!=vector(#x)~,points));
  if(!#nonzero || !vecprod(vector(#nonzero,i,(nonzero[i]~*G*nonzero[i])==mu)),
     error("enumeration contained shorter word or missed claimed minimum"));
  Set(nonzero);
};

\\ r=2+sqrt(3) has r+r^-1=4.  This computes det(4+J^a+J^-a)
\\ as (1+r^-m)^2*r^m = r^m+2+r^-m, using integers alone.
filter_determinant(m)={
  my(t=4);
  for(i=1,logint(m,2),t=t^2-2);
  t+2;
};

\\ Positive definiteness by exact symmetric pivots.
positive(A)={my(U=qfgaussred(A)); vecmin(vector(matsize(A)[1],i,U[i,i]))>0;};

check_edge(name,H,old_mu,old_shell,a)={
  my(m=2*matsize(H)[1],J=negacyclic_shift(m),Id=matid(m),U=J^a,C=4*Id+U+U~);
  if(!bitand(a,1) || !positive(C-2*Id) || !positive(6*Id-C),
     error("filter strict spectral interval"));
  my(lifted=raise_gram(H),G=lifted*C,mu=4*old_mu);
  if(G!=G~ || J~*G*J!=G || matdet(G)!=matdet(H)^2*filter_determinant(m),
     error("exact Gram or determinant identity"));
  my(tau=matdiagonal(vector(m,j,(-1)^(j-1))));
  if(tau*C*tau!=8*Id-C || tau*lifted*tau!=lifted,error("tau pairing"));
  my(pred=Set(concat(vector(#old_shell,i,lift_word(old_shell[i],0)),
                     vector(#old_shell,i,lift_word(old_shell[i],1)))));
  my(actual=nonzero_shell(G,mu));
  if(actual!=pred,error("independent full shell mismatch"));
  for(i=1,#actual,if(tau*actual[i]!=actual[i] && tau*actual[i]!=-actual[i],error("cofactor not fixed")));
  \\ Every shell word is a tau eigenvector, so its cofactor is tau invariant.
  \\ The exact spectral tests give |log(C/tau C)|<log 3. Then E|L-L'|
  \\ = 2 integral F(1-F) <= log 3 and hence score <= 3^(1/4).
  \\ Only the displayed decimals below use floating-point arithmetic.
  my(logs=vector(m,j,my(w=2*cos(Pi*a*(2*j-1)/m));log((4+w)/(4-w))));
  my(score=exp(sum(i=1,m,sum(j=1,m,abs(logs[i]-logs[j])))/(4*m^2)));
  my(mu_g=mu/exp(log(matdet(G))/m));
  printf("%s m=%d a=%d mu=%d shell=%d filter_det=%d gram_det=%d mu/g=%.9f score=%.9f\n",
         name,m,a,mu,#actual,filter_determinant(m),matdet(G),mu_g,score);
  [G,mu,actual];
};

rational_hnf(M)=mathnf(denominator(M)*M)/denominator(M);

\\ Hermitian pairings in the standard field power coordinates.  The kth
\\ coefficient is <e_i, J^k e_j> (choosing the conjugate convention gives
\\ the conjugate ideal, which is the same here). No ideal chart is supplied.
marked_pairing_ideal(G,J)={
  my(n=matsize(G)[1],A=G,readings=List());
  if(J~*G*J!=G || J^n!=-matid(n),error("invalid marked input"));
  for(k=1,n,listput(readings,A);A=A*J);
  rational_hnf(matrix(n,n*n,k,l,readings[k][1+(l-1)\n,1+(l-1)%n]));
};

\\ Contract to Q(zeta^2) by integral saturation of the odd-indexed
\\ coefficient constraints (those coefficients have even GP row numbers).
even_contraction(V)={
  my(n=matsize(V)[1],even=vector(n/2,j,2*j-1),odd=vector(n/2,j,2*j));
  my(O=vecextract(V,odd,[1..n]),ker=matkerint(denominator(O)*O));
  rational_hnf(vecextract(V,even,[1..n])*ker);
};

\\ Public algorithm: each record gives degree, candidates tested and winners.
\\ No minimum, planted multiplier, chain length or terminal ideal is supplied.
recover_windings(G,J)={
  my(V=marked_pairing_ideal(G,J),n=matsize(G)[1],out=List());
  while(n>=4,
    my(S=negacyclic_shift(n),Id=matid(n),tau=matdiagonal(vector(n,i,(-1)^(i-1))));
    my(tv=tau*V,winners=List(),stripped);
    forstep(a=1,n-1,2,
      my(U=S^a,F=4*Id+U+U~,Ft=8*Id-F);
      if(rational_hnf(Ft*V)==rational_hnf(F*tv),
        listput(winners,a);stripped=rational_hnf(F^(-1)*V)));
    listput(out,[n,n/2,Vec(winners)]);
    if(!#winners,break);
    if(#winners!=1,error("nonunique winding on test input"));
    my(child=even_contraction(stripped));
    if(rational_hnf(raise_gram(child))!=stripped,error("stripped ideal does not descend"));
    V=child;n=n/2);
  [Vec(out),V];
};

\\ Truth is used only after the call. The unimodular change of physical
\\ basis conceals the power basis and changes the image of its first word.
check_marked(name,G,expected,baseV)={
  my(n=matsize(G)[1],S=negacyclic_shift(n),P=matid(n));
  for(i=1,n-1,P[i+1,i]=1+i%3);
  my(g=P~*G*P,j=P^(-1)*S*P,found=recover_windings(g,j));
  my(rec=found[1],accepted=List(),tested=0);
  for(i=1,#rec,tested+=rec[i][2];if(#rec[i][3],listput(accepted,rec[i][3][1])));
  if(Vec(accepted)!=expected || found[2]!=rational_hnf(baseV),error("marked winding or terminal ideal mismatch"));
  printf("%s marked-only records=%s accepted=%s rejected=%d terminal_degree=%d\n",
         name,Str(rec),Str(Vec(accepted)),tested-#accepted,matsize(found[2])[1]);
};

run()={
  my(G=matid(2),s=nonzero_shell(G,1),state=[G,1,s],odd=[1,3,5]);
  for(i=1,#odd,state=check_edge("cube",state[1],state[2],state[3],odd[i]));
  check_marked("cube",state[1],[5,3,1],matid(2));
  my(J=negacyclic_shift(4),H=2*matid(4)+J+J~,t=nonzero_shell(H,2));
  my(z=Mod('x,'x^4+1),cofactor_norms=Set(vector(#t,i,abs(norm(sum(j=1,4,t[i][j]*z^(j-1)))))));
  if(#t!=24 || !setsearch(cofactor_norms,2),error("missing nongenerating base minimizer"));
  printf("nongenerator-base m=4 mu=2 shell=%d gram_det=%d cofactor_norms=%s\n",
         #t,matdet(H),Str(cofactor_norms));
  state=[H,2,t]; odd=[-1,7];
  for(i=1,#odd,state=check_edge("nongenerator-base",state[1],state[2],state[3],odd[i]));
  check_marked("nongenerator-base",state[1],[7,1],H);
};
iferr(run(),err,print(err);quit(1));
quit(0);
