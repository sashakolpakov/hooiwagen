\\ Blind recovery from a rational Gram and a marked dyadic scalar, at modulus 2.
\\ Run at the repository root: gp -q -f -s 256M experiments/hidden_binary_metric_graph.gp
read("experiments/exact_gram_ball.gp");

check(ok,msg)=if(!ok,error(msg));
pd(Q)=qfsign(Q)==[matsize(Q)[1],0];
first_positive(v)={for(i=1,#v,if(v[i],return(v[i]>0)));0};
order_degree(J)={
  my(n=1,V=J,E=matid(matsize(J)[1]));
  while(V!=-E && n<matsize(J)[1],V=V*V;n*=2);
  check(V==-E,"scalar does not give a dyadic action");n;
};
det_scale(G)={
  my(N=matsize(G)[1],d=matdet(G),u=1);
  while((2*u)^N<=d,u*=2);while(u^N>d,u/=2);
  my(tick=u/1024);tick*sqrtnint(floor(d/tick^N),N);
};

\\ At scale one the binary hull is D={v integral : C v = 0 mod 2}.
\\ Its norm-four vectors are precisely the roots for the Gram C/2.
binary_frame(C,J,n)={
  my(N=matsize(C)[1],E=matid(N),roots);
  my(D=mathnf(matconcat([2*E,lift(matker(Mod(1,2)*C))])));
  my(vs=ball(D~*C*D,4));
  roots=select(v->v~*C*v==4,apply(v->D*v,vs));
  my(F=matrix(N,0),orb=matrix(N,n));
  for(i=1,#roots,
    my(v=roots[i]);if(!first_positive(v),next);
    for(j=1,n,orb[,j]=v;v=J*v);
    if(orb~*C*orb!=4*matid(n),next);
    if(matsize(F)[2] && F~*C*orb!=matrix(matsize(F)[2],n),next);
    F=matconcat([F,orb/2]);
    if(matsize(F)[2]==N,break));
  if(matsize(F)[2]!=N,return([]));
  if(F~*C*F!=E || denominator(2*F)!=1 || denominator(F^-1)!=1,return([]));
  my(P=F^-1*J*F);
  check(denominator(P)==1 && P~*P==E,"frame not permuted up to sign");
  [F,#roots,abs(matdet(D))];
};

\\ The pair-ball span is the only finite substitute for canonical filtration.
\\ Every candidate and its separation certificate are checked from G and J.
recover(G,J)={
  my(N=matsize(G)[1],n=order_degree(J),E=matid(N),Gi=G^-1);
  my(rho=63/64,cap=1/10,base=det_scale(G)/2,history=List());
  check(J~*G*J==G && pd(G),"invalid public presentation");
  for(t=0,40,
    my(k=if(t%2,(t+1)/2,-t/2),s=base*(33/32)^k);
    my(M=matconcat([G/(2*s),-rho*E;-rho*E,2*s*Gi]));
    my(points=ball(M,cap),V=matimage(matconcat(points)),rank=matsize(V)[2]);
    listput(history,[#points,rank]);
    if(rank!=N,next);
    my(top=vecextract(V,vector(N,i,i),vector(N,i,i)));
    if(!matdet(top),next);
    my(bottom=vecextract(V,vector(N,i,N+i),vector(N,i,i)),C=2*bottom*top^-1);
    if(C!=C~ || denominator(C)!=1 || !pd(C) || J~*C*J!=C,next);
    my(rec=binary_frame(C,J,n));if(!#rec,next);
    my(F=rec[1],H=F~*G*F,As=H/s+s*H^-1-2*rho*E);
    my(axis_cap=2*vecmax(vector(N,i,As[i,i])));
    \\ Quotient cost dominates cap*||u-z||^2, and all doubled graph axes fit.
    if(axis_cap>cap || !pd((1-rho^2)*E-2*cap*As),next);
    my(chi=trace(H)*trace(H^-1)/N^2);if(chi>17/16,next);
    return([C,F,rec[2],rec[3],chi,s,axis_cap,Vec(history)]));
  error("finite scale grid found no certified graph");
};

\\ Choose the nonzero coefficient positions in increasing order. A bit mask
\\ maintains the recovered code's parity checks, independent of its dimension.
coefficient_words(first,left,syndrome)={
  if(!syndrome,
    my(u=hb_F*hb_word);check(denominator(u)==1,"false code residue");
    if(u~*hb_G*u<=hb_cap,listput(hb_hits,u)));
  for(j=first,hb_N,for(a=1,sqrtint(left),
    my(follow=if(a%2,bitxor(syndrome,hb_columns[j]),syndrome));
    hb_word[j]=a;coefficient_words(j+1,left-a^2,follow);
    hb_word[j]=-a;coefficient_words(j+1,left-a^2,follow);hb_word[j]=0));
};
price_from_frame(G,F)={
  my(N=matsize(G)[1],E=matid(N),H=F~*G*F,ub=4*vecmax(vector(N,i,H[i,i])));
  my(lb=trace(H)/N);while(!pd(H-lb*E),lb*=7/8);
  my(K=floor(ub/lb),dual=lift(matker(Mod(1,2)*(F^-1)~)),codim=matsize(dual)[2],k=N-codim);
  local(hb_N=N,hb_F=F,hb_G=G,hb_cap=ub,hb_word=vector(N)~,hb_hits=List());
  local(hb_columns=vector(N,j,sum(i=1,codim,2^(i-1)*dual[j,i])));
  coefficient_words(1,K,0);
  [Set(Vec(hb_hits)),ub,K,k];
};
successive(G,words)={
  my(N=matsize(G)[1],grades=vecsort(vector(#words,i,[words[i]~*G*words[i],words[i]]),1));
  my(W=matrix(N,0),values=List(),shell=List(),mu=0);
  for(i=1,#grades,
    my(v=grades[i][2],g=grades[i][1]);if(!g,next);
    if(!mu,mu=g);if(g==mu,listput(shell,v));
    my(nextW=matconcat([W,v]));
    if(matsize(W)[2]<N && matrank(nextW)>matsize(W)[2],W=nextW;listput(values,g)));
  check(matsize(W)[2]==N,"incomplete successive-minimum witnesses");
  [Set(Vec(shell)),Vec(values),W];
};

\\ Only the fixture builder below sees the planted code, axes, or distortion.
fixture(n,power,multiple)={
  my(E=matid(n),N=2*n,S=matconcat([E[,2..n],-E[,1]]),Z=0*E);
  my(J0=matconcat([S,Z;Z,S]),D=(E-S)^power,a=E+S+if(n==4,S^2,Z));
  my(B0=matconcat([D,Z;a*D,2*E]),mix=matid(N),A=S+S~);
  for(passno=1,3,for(j=1,N,
    my(i=1+(j-1+n+passno)%N);mix[,j]+=(-1)^(j+passno)*mix[,i]));
  check(abs(matdet(mix))==1,"bad scramble");
  my(B=B0*mix,b=if(n==4,24,32),d=if(n==4,0,1));
  my(H=multiple*matconcat([b*E+A,E+S;E+S~,(b+d)*E-A]));
  my(G=B~*H*B,J=B^-1*J0*B);
  check(denominator(J)==1 && J!=J0 && H*J0==J0*H,"bad hidden action");
  check(H!=matid(N)*H[1,1] && H[1,n+1]!=0,"missing lane mixing");
  [G,J,B~*B,abs(matdet(B))];
};
run_case(n,power,multiple)={
  my(sample=fixture(n,power,multiple),G=sample[1],J=sample[2]);
  my(model=recover(G,J),priced=price_from_frame(G,model[2]));
  my(got=successive(G,priced[1]),reference=Set(ball(G,priced[2])));
  check(model[1]==sample[3],"recovered coefficient Gram differs from planting");
  check(priced[1]==reference,"recovered and direct native balls differ");
  my(grade=got[2][1],first_shell=select(v->v~*G*v==grade,reference));
  check(got[1]==first_shell,"direct signed shell differs");
  my(grades=Set(got[2]),ranks=List());
  for(i=1,#grades,grade=grades[i];
    my(below=select(v->v~*G*v<grade,reference),through=select(v->v~*G*v<=grade,reference));
    my(lo=matrank(matconcat(below)),hi=matrank(matconcat(through)));
    check(lo==#select(g->g<grade,got[2]) && hi==#select(g->g<=grade,got[2]),"direct rank thresholds differ");
    listput(ranks,[grade,lo,hi]));
  check(vector(2*n,j,got[3][,j]~*G*got[3][,j])==got[2],"bad physical witnesses");
  print("n=",n," rank=2 index=",sample[4]," code_dimension=",priced[4],
        " pair_trials_[points,rank]=",model[8]);
  print("  accepted_scale=",model[6]," upper_graph_axes=",ceil(10000*model[7])/10000,
        " upper_trace_product=",ceil(10000*model[5])/10000);
  print("  hull_index=",model[4]," hull_dimension=",priced[4]-valuation(model[4],2)," signed_roots=",model[3],
        " physical_cap=",priced[2]," coefficient_cap=",priced[3]," ball=",#reference);
  print("  minimum=",got[2][1]," signed_minimizers=",#got[1],
        " successive_squared=",got[2]," direct_[grade,rank_below,rank_through]=",Vec(ranks));
};

run_case(4,0,1);
run_case(8,3,3);
