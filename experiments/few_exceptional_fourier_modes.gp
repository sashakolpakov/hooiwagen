\\ Exact known-chart solver and independent native-lattice cross-check.
\\ Run from the repository root: gp -q -f -s 256M experiments/few_exceptional_fourier_modes.gp
read("experiments/exact_gram_ball.gp");

ensure(ok,msg)=if(!ok,error(msg));

\\ Visit the coefficient ball subject to y = A*x (mod 2). All matrices in
\\ the energy test are integral after one common denominator is cleared.
extend_word(position,remaining)={
  if(position>2*fm_n,
    fm_tested++;
    if(fm_word~*fm_num*fm_word<=fm_cut*fm_den,listput(fm_accepted,fm_word));
    return());
  my(bound=sqrtint(remaining),lo=-bound,step=1);
  if(position==fm_n+1,fm_parity=lift(Mod(1,2)*fm_A*fm_word[1..fm_n]));
  if(position>fm_n,step=2;if((lo-fm_parity[position-fm_n])%2,lo++));
  forstep(v=lo,bound,step,
    fm_word[position]=v;extend_word(position+1,remaining-v^2));
};

known_chart_search(H,A)={
  my(n=matsize(A)[1],N=2*n,den=denominator(H),progress=List());
  ensure(qfsign(H-matid(N))[2]==0,"coefficient lower bound fails");
  local(fm_n=n,fm_A=A,fm_num=den*H,fm_den=den,fm_cut=0);
  local(fm_tested,fm_word=vector(N)~,fm_accepted,fm_parity);
  while(1,
    fm_cut++;fm_tested=0;fm_accepted=List();extend_word(1,fm_cut);
    my(words=Set(Vec(fm_accepted)),dim=matrank(matconcat(words)));
    listput(progress,[fm_cut,fm_tested,#words,dim]);
    if(dim==N,return([fm_cut,words,Vec(progress)])));
};

\\ Ordinary coordinate-order Fincke--Pohst. Count precisely the feasible
\\ prefixes before filtering the binary code. There is no basis reduction.
raw_visit(level,slack)={
  fr_counts[level+1]++;
  if(!level,
    my(delta=fr_word[fr_n+1..2*fr_n]-fr_A*fr_word[1..fr_n]);
    if(content(delta)%2==0,listput(fr_hits,fr_word));return());
  my(off=sum(j=level+1,2*fr_n,fr_tri[level,j]*fr_word[j]));
  my(b=denominator(off),a=numerator(off),rad=sqrtint(floor(slack*b^2/fr_tri[level,level])));
  for(x=ceil((-rad-a)/b),floor((rad-a)/b),
    fr_word[level]=x;raw_visit(level-1,slack-fr_tri[level,level]*(x+off)^2));
};
raw_full_rank(H,A)={
  my(n=matsize(A)[1],N=2*n,cap=1,progress=List());
  local(fr_n=n,fr_A=A,fr_tri=qfgaussred(H),fr_word=vector(N)~,fr_hits,fr_counts);
  while(1,
    fr_hits=List();fr_counts=vector(N+1);raw_visit(N,cap);
    my(words=Set(Vec(fr_hits)),dim=matrank(matconcat(words)));
    listput(progress,[cap,vecsum(fr_counts),fr_counts[1],#words,dim]);
    if(dim==N,return([cap,words,Vec(progress)]));cap*=2);
};

successive_report(H,words,ref)={
  my(N=matsize(H)[1],prices=vecsort(vector(#words,i,[words[i]~*H*words[i],words[i]]),1));
  my(W=matrix(N,0),values=List());
  for(i=2,#prices,
    if(matsize(W)[2]==N,break);
    my(candidate=matconcat([W,prices[i][2]]));
    if(matrank(candidate)>matsize(W)[2],W=candidate;listput(values,prices[i][1])));
  ensure(matrank(W)==N && vector(N,j,W[,j]~*H*W[,j])==Vec(values),"invalid physical witnesses");
  my(grades=vecsort(Set(Vec(values))),ranks=List(),first=grades[1]);
  for(i=1,#grades,my(g=grades[i]);
    my(lo=matrank(matconcat(select(v->v~*H*v<g,ref))),hi=matrank(matconcat(select(v->v~*H*v<=g,ref))));
    ensure(lo==#select(v->v<g,Vec(values)) && hi==#select(v->v<=g,Vec(values)),"incorrect rank thresholds");
    listput(ranks,[g,lo,hi]));
  my(minimizers=select(v->v~*H*v==first,ref));
  print("direct_signed_ball=",#ref," minimum=",first," signed_minimizers=",#minimizers,
        " minimizer_coefficient_norms_squared=",Set(apply(norml2,minimizers)));
  print("[grade,rank_below,rank_through]=",Vec(ranks));
  [first,#minimizers,Set(apply(norml2,minimizers)),Vec(ranks)];
};

run()={
  my(n=8,N=2*n,E=matid(n),S=matconcat([E[,2..n],-E[,1]]));
  my(A=E+S+S^2,row=matconcat([E,E+S]),w=(E+S+S~)^16/2^18);
  my(H=matid(N)+row~*w*row,J=matconcat([S,0*E;0*E,S]));
  ensure(H~==H && H*J==J*H,"wrong Hermitian form");
  ensure(qfsign(w)==[n,0] && qfsign(H-matid(N))==[n,0],"wrong unit eigenspace");
  for(i=1,2,my(t=[6/5,340][i]);ensure(qfsign(H-t*matid(N))==[2,N-2],"wrong outlier count"));
  ensure(qfsign(350*matid(N)-H)==[N,0],"outlier exceeds upper bound");

  my(sol=known_chart_search(H,A),cap=sol[1],words=sol[2]);
  my(B=matconcat([E,0*E;A,2*E]));
  for(j=1,N,my(i=1+(j+n)%N);B[,j]+=(-1)^j*B[,i]);
  ensure(abs(matdet(B))==2^n,"wrong independent lattice index");
  my(ref=Set(apply(v->B*v,ball(B~*H*B,cap))));
  ensure(words==ref,"direct physical ball differs");

  print("degree=8 ring_rank=2 binary_dimension=8; 14 eigenvalues in [1,6/5], two in (340,350), tau^2>85");
  print("[cap,coefficient_lattice_words,physical_words,rank]=",sol[3]);
  my(report=successive_report(H,words,ref));
  ensure(cap==9 && #ref==81 && report[1]==223163/32768 && report[2]==16,"unexpected first fixture");

  \\ Move a reciprocal copy of the spike to a different conjugate pair.
  my(V=S^7,cold=(E+4*(E+V+V~)^16/2^18)^-1,Hpm=matconcat([cold,0*E;0*E,cold])*H);
  ensure(Hpm==Hpm~ && Hpm*J==J*Hpm,"invalid two-sided form");
  my(cuts=[1/300,1/250,4/5,6/5,340,350],positive=[16,12,12,2,2,0]);
  for(i=1,#cuts,ensure(qfsign(Hpm-cuts[i]*matid(N))==[positive[i],N-positive[i]],"wrong two-sided spectrum"));
  sol=raw_full_rank(Hpm,A);cap=sol[1];words=sol[2];
  ref=Set(apply(v->B*v,ball(B~*Hpm*B,cap)));
  ensure(words==ref,"raw coordinate-prefix and physical balls differ");
  print("two-sided: four eigenvalues in (1/300,1/250), ten in (4/5,6/5), two in (340,350)");
  print("[cap,all_prefixes,ambient_leaves,lattice_words,rank]=",sol[3]);
  report=successive_report(Hpm,words,ref);
  ensure(cap==2 && #ref==65 && report[2]==16 && report[3]==[118],"unexpected two-sided shell");
  ensure(sol[3][2]==[2,1181921,16929,65,16],"unexpected unreduced prefix count");
};

run();
