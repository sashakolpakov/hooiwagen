\\ Run from any directory with gp -fq -s 256000000 on this file.
check(ok,msg)=if(!ok,error(msg));
bar(z)=subst(lift(z),'y,1/zz);
act(z)=subst(lift(z),'y,zz^41);
move(I,C)=idealhnf(K,C*idealhnf(K,I));
prop(A)=lift(bnfisprincipal(K,A,0)[1]);
principal(A)={
  my(res=bnfisprincipal(K,A,1), w=nfbasistoalg(K,res[2]));
  check(idealhnf(K,w)==idealhnf(K,A),"uncertified principal relation");w
};

\\ Use the fundamental class generator to propose actual integer digits,
\\ then certify the proposal by a literal principal-ideal identity.
digit(A)={
  my(d=lift(Mod(mult*prop(A),17)));
  principal(idealdiv(K,A,idealpow(K,clsgen,d)));
  d
};
liftbox(weights,t)={
  my(k=#weights,rows=matrix(0,k),rhs=[],C=1);
  for(z=1,6,
    my(w=vector(k,i,centerlift(Mod(C*weights[i],17))));
    my(a=sum(i=1,k,min(0,w[i])),b=sum(i=1,k,max(0,w[i])));
    my(T=C*t%17,lo=ceil((a-T)/17),hi=floor((b-T)/17));
    if(b-a<17 && matrank(matconcat([rows;Mat(w)]))>matsize(rows)[1],
      if(lo>hi,return([]));
      rows=matconcat([rows;Mat(w)]);rhs=concat(rhs,T+17*lo));
    if(matsize(rows)[1]==k,break);
    C=2*C%17);
  check(matsize(rows)[1]==k,"insufficient narrow rows");
  my(ds=rows^-1*rhs~);
  if(denominator(ds)>1 || vecmin(ds)<0 || vecmax(ds)>1,return([]));
  check(weights*ds%17==t,"wrong full syndrome");
  Vec(ds)
};

go()={
  K=bnfinit('y^32+1,1);zz=Mod('y,'y^32+1);
  my(C=matrix(32,32,i,j,nfalgtobasis(K,bar(K.zk[j]))[i]));
  my(S=matrix(32,32,i,j,nfalgtobasis(K,act(K.zk[j]))[i]));
  my(P=idealhnf(K,193,zz-94),U=idealdiv(K,P,move(P,C)));
  my(Q=vector(4),Qbar=vector(4),charges=vector(4));
  Q[1]=idealhnf(K,31,zz^2+3*zz-1);
  for(i=2,4,Q[i]=move(Q[i-1],S));
  for(i=1,4,Qbar[i]=move(Q[i],C);charges[i]=idealdiv(K,Q[i],Qbar[i]));
  clsgen=charges[1];
  check(prop(clsgen)%17!=0,"zero proposed charge");
  mult=lift(1/Mod(prop(clsgen),17));
  principal(idealpow(K,clsgen,17));
  check(digit(U)!=0 && idealnorm(K,P)==193 && 193<2^8,"nontrivial reference class");
  my(weights=vector(4,i,digit(charges[i])));
  check(weights==[1,2,4,8],"Galois class multipliers");
  my(primes=idealprimedec(K,31),used=concat(Q,Qbar),I0=matid(32),D=matid(32));
  for(i=1,4,D=idealmul(K,D,idealmul(K,Q[i],Qbar[i])));
  for(i=1,#primes,
    my(H=idealhnf(K,primes[i]),Hb=move(H,C));
    if(!setsearch(Set(used),H),
      I0=idealmul(K,I0,H);used=concat(used,[H,Hb])));
  my(V=idealmul(K,I0,move(I0,C)));
  check(idealmul(K,V,D)==idealhnf(K,31),"prescribed cofactor");
  my(rows=matrix(4,4,i,j,centerlift(Mod(2^(i-1)*weights[j],17))));
  print("field_degree=32 group_order=17 charges=",weights," narrow_rows=",rows);
  print("row_width_numerators=",vector(4,i,sum(j=1,4,abs(rows[i,j]))),
        " denominator=17 determinant=",matdet(rows));
  my(yes=List(),no=List(),tseen=List(),words=0,idealchecks=0);
  for(k=0,16,
    my(I=idealmul(K,I0,idealpow(K,clsgen,k)));
    check(idealmul(K,I,move(I,C))==V,"value ideal changed");
    my(A0=I);for(j=1,4,A0=idealmul(K,A0,Qbar[j]));
    my(t=(-digit(A0))%17,ds=liftbox(weights,t),brute=List());
    for(mask=0,15,my(b=vector(4,j,bittest(mask,j-1)));if(weights*b~%17==t,listput(brute,b)));
    check(#brute==(ds!=[]) && (!#brute||brute[1]==ds),"allocation comparison");
    listput(tseen,t);
    if(ds==[],listput(no,t);next);
    my(A=A0);for(j=1,4,if(ds[j],A=idealmul(K,A,charges[j])));
    my(w=principal(A),rs=nfroots(K,'x^2-31/(w*bar(w))));
    check(#rs==2,"unit square");w=w*rs[1];
    check(w*bar(w)==31 && idealhnf(K,w)==A,"physical norm-prescribed generator");
    check(idealadd(K,I,A)==I,"physical membership");
    my(B=idealdiv(K,A,I));
    check(idealmul(K,B,move(B,C))==D,"conjugate cofactor");
    for(i=1,4,check(idealhnf(K,idealadd(K,B,Q[i]))==if(ds[i],Q[i],matid(32)),"prime digit"));
    for(j=0,63,my(z=w*zz^j);check(z*bar(z)==31 && idealhnf(K,z)==A,"rotated word");words++);
    listput(yes,t);idealchecks++);
  check(Set(Vec(tseen))==[0..16] && Set(Vec(yes))==[0..15] && Vec(no)==[16],"target coverage");
  print("physical_ideals=",#tseen," Hermitian_value=31 feasible_targets=",Set(Vec(yes)),
        " infeasible_targets=",Vec(no)," verified_generators=",idealchecks," verified_rotations=",words)
};
iferr(go(),E,print(E);quit(1));quit;
