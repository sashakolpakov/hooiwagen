need(q,msg)=if(!q,error(msg));
rational_pair(x)=[numerator(x),denominator(x)];
zigvisit(level,slack)={
  rsNodes++;if(!level,listput(rsHits,rsRot*rsWords);return());
  my(off=sum(j=level+1,rsN,rsTri[level,j]*rsWords[j]),den=denominator(off));
  my(rad=sqrtint(floor(slack*den^2/rsTri[level,level])));
  my(lo=ceil((-rad-numerator(off))/den),hi=floor((rad-numerator(off))/den));
  if(lo>hi,rsEmpty++);
  for(digit=lo,hi,rsWords[level]=digit;zigvisit(level-1,slack-rsTri[level,level]*(digit+off)^2));
};
exactball(Q,cap,reduce)={
  rsN=matsize(Q)[1];rsRot=if(reduce,qflllgram(Q),matid(rsN));need(abs(matdet(rsRot))==1,"bad basis");
  rsTri=qfgaussred(rsRot~*Q*rsRot);rsHits=List();rsWords=vector(rsN)~;rsNodes=0;rsEmpty=0;
  zigvisit(rsN,cap);my(hits=Set(Vec(rsHits)));need(#hits==#rsHits,"duplicate leaf");
  [hits,rsNodes,rsEmpty];
};
canonical_line(w)={for(j=1,#w,if(w[j],return(w[j]>0)));0};
\\ Lowest energy first; lexicographic list index breaks ties.
choose_span(words,Q,N)={
  my(keys=vecsort(vector(#words,i,[words[i]~*Q*words[i],i])),used=matrix(N,0),ids=List(),levels=List(),tested=0);
  for(j=1,#keys,if(#ids==N,break);my(idx=keys[j][2]);tested++;
    my(new=matconcat([used,words[idx]]));
    if(matrank(new)>#ids,used=new;listput(ids,idx);listput(levels,keys[j][1])));
  [Vec(ids),used,Vec(levels),tested];
};
one_attempt(variant,roots,G,C)={
  my(N=matsize(G)[1],Gi=G^-1);
  my(cov=apply(w->C*w/2,roots));
  for(j=1,#roots,my(v=Gi*cov[j]);
    need(denominator(roots[j])==1 && denominator(cov[j])==1 && G*v==cov[j] && v~*G*v==cov[j]~*Gi*cov[j],"physical primal/dual verification"));
  my(pr=choose_span(roots,G,N),du=choose_span(cov,Gi,N));
  print(["spans",variant,#roots,#pr[1],#du[1],pr[4],du[4],apply(i->Vec(roots[i]),pr[1]),apply(i->Vec(cov[i]),du[1])]);
  if(#pr[1]<N || #du[1]<N,print(["rank_reject",variant]);return());
  my(T=pr[3][N],S=du[3][N],prod=T*S);
  if(prod>=7,print(["cap_reject",variant,rational_pair(T),rational_pair(S),rational_pair(prod)]);return());
  my(Z=du[2],Zrev=vecextract(Z,vector(N,i,i),vector(N,i,N+1-i)),Y=(Zrev~)^-1,Gr=Y~*G*Y);
  my(tr=qfgaussred(Gr));for(i=1,N,need(tr[i,i]>=1/S,"dual basis Gram-Schmidt floor"));
  my(res=exactball(Gr,T,0),physical=List(),rejected=0);
  for(j=1,#res[1],my(x=Y*res[1][j]);need(x~*G*x<=T,"over cap");
    if(denominator(x)==1,listput(physical,x),rejected++));
  my(V=Set(Vec(physical)),nr=select(x->x!=0*x,V),success=choose_span(nr,G,N));
  need(#V==#physical && #nr && #success[1]==N,"incomplete physical rank");
  my(mu=success[3][1],shell=select(x->x~*G*x==mu,nr));
  print(["accepted",variant,rational_pair(T),rational_pair(S),rational_pair(prod),abs(matdet(Z)),res[2],res[3],#res[1],rejected,#V,mu,#shell,success[3],apply(i->Vec(nr[i]),success[1]),success[4]]);
  for(i=1,#V,print(["word",variant,Vec(V[i])]));
};
decode(G,J,C)={
  my(N=matsize(G)[1],id=matid(N));
  need(G==G~ && qfsign(G)==[N,0] && denominator(G)==1 && J~*G*J==G && J^4==-id,"bad public input");
  need(C==C~ && qfsign(C)==[N,0] && denominator(C)==1 && J~*C*J==C,"bad G0");
  my(M=lift(matker(Mod(C,2))),D=mathnf(matconcat([2*id,M])),Q=D~*C*D/2);
  need(abs(matdet(D))==2^matrank(Mod(C,2)) && denominator(C*D/2)==1 && denominator(Q)==1,"wrong hull");
  my(B=exactball(Q,2,1),roots=Set(apply(t->D*t,select(t->t~*Q*t==2,B[1]))));
  for(j=1,#roots,my(w=roots[j]);need(w~*C*w==4 && denominator(C*w/2)==1,"spurious root"));
  my(positive=select(canonical_line,roots));need(2*#positive==#roots,"signs");
  print(["hull",abs(matdet(D)),B[2],B[3],#B[1],#roots,#positive]);
  for(j=1,#roots,print(["root",Vec(roots[j])]));
  one_attempt("all_roots",roots,G,C);
  my(thin=vector(#positive-#positive\3),kk=0);
  for(i=1,#positive,if(i%3,kk++;thin[kk]=positive[i]));
  one_attempt("omit_every_third_line",thin,G,C);
  one_attempt("first_seven_lines",vector(min(7,#positive),j,positive[j]),G,C);
};
