\\ Run from the repository root with gp -q -f experiments/galois_class_relations_quartic.gp
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
col(a)=Vecrev(lift(a),4)~;
elt(v)=Mod(Polrev(v,'z),mod_);
apply_g(a,e)=subst(lift(a),'z,zz^e);
bar(a)=apply_g(a,7);
tag(a,e)=(a*apply_g(a,e))^2;
onideal(A,S)=idealhnf(nf_,S*idealhnf(nf_,A));

\\ Every B divides D, whose support in this example is the single prime
\\ over 2. Extract the fourth root and verify the whole ideal, including units.
root4(Y)={
  if(denominator(Y)!=1,return(0));
  my(N=idealnorm(nf_,Y),v=valuation(N,2));
  if(N!=2^v || v%4,return(0));
  my(B=idealpow(nf_,ram_,v/4));
  if(idealpow(nf_,B,4)!=Y,return(0));B;
};

tag_sphere(H,PF)={
  my(cost=col(H)~*col(H),vs=ball(matid(4),cost),ans=List(),sphere=0,absok=0);
  foreach(vs,v,if(v~*v==cost,sphere++;
    my(u=elt(v));if(u*bar(u)==H^2,absok++;
      my(F=idealdiv(nf_,u,PF));if(denominator(F)==1,listput(ans,[u,F])))));
  [sphere,absok,Vec(ans)];
};

candidates(h)={
  my(D=idealdiv(nf_,h,polar));
  if(denominator(D)!=1,return([0,0,0,0,0,0,[]]));
  my(H1=h*apply_g(h,5),H2=h*apply_g(h,3));
  my(a=tag_sphere(H1,PF1),b=tag_sphere(H2,PF2),cert=Map(),result=Map(),
     pairs=0,allocated=0,matched=0,counts=List());
  for(i=1,#a[3],for(j=1,#b[3],pairs++;
    my(first=a[3][i],second=b[3][j],F1=first[2],F2=second[2]);
    \\ F1 F2 = B^4 sigma5(D)^2 since sigma3 = conjugation * sigma5.
    my(Y=idealdiv(nf_,idealmul(nf_,F1,F2),idealpow(nf_,onideal(D,S5),2)),B=root4(Y));
    if(B==0,next);
    if(idealmul(nf_,B,onideal(B,S7))!=D,next);
    if(idealpow(nf_,idealmul(nf_,B,onideal(B,S5)),2)!=F1,next);
    if(idealpow(nf_,idealmul(nf_,B,onideal(B,S3)),2)!=F2,next);
    allocated++;
    my(J=idealmul(nf_,ram_,B),points,listkey=Vec(B));
    if(!mapisdefined(cert,listkey,&points),
      my(base=coeffbasis*J,raw=ball(base~*base,2),keep=List());
      foreach(raw,v,my(x=elt(base*v));
        if(x!=0 && x*bar(x)==h && idealhnf(nf_,x)==J,listput(keep,x)));
      points=Vec(keep);mapput(cert,listkey,points));
    my(hit=0);
    foreach(points,x,if(tag(x,5)==first[1] && tag(x,3)==second[1],
      hit++;mapput(result,Vec(col(x)),1)));
    if(hit,matched++;listput(counts,hit));
  ));
  check(a[1]==24 && b[1]==24 && a[2]==8 && b[2]==8 && #a[3]==8 && #b[3]==8,
        "exhaustive tagged spheres");
  check(pairs==64 && allocated==64 && #cert==1 && matched==2 && Set(Vec(counts))==[4],
        "matched and rejected element tuples");
  [a[1],#a[3],pairs,allocated,matched,#cert,Set(Mat(result)[,1])];
};

run()={
  mod_='z^4+1;zz=Mod('z,mod_);nf_=nfinit(mod_);ram_=idealhnf(nf_,1-zz);
  coeffbasis=matrix(4,4,i,j,col(nf_.zk[j])[i]);
  S5=matrix(4,4,i,j,nfalgtobasis(nf_,apply_g(nf_.zk[j],5))[i]);
  S3=matrix(4,4,i,j,nfalgtobasis(nf_,apply_g(nf_.zk[j],3))[i]);
  S7=matrix(4,4,i,j,nfalgtobasis(nf_,apply_g(nf_.zk[j],7))[i]);
  polar=idealmul(nf_,ram_,onideal(ram_,S7));
  my(M1=idealmul(nf_,ram_,onideal(ram_,S5)),M2=idealmul(nf_,ram_,onideal(ram_,S3)));
  check(M1==onideal(M1,S7) && M2==onideal(M2,S7),"unit t=1 for both operators");
  PF1=idealmul(nf_,polar,onideal(polar,S5));PF2=idealmul(nf_,polar,onideal(polar,S3));
  \\ Conjugation fixes I, so the identity operator also admits a relation.
  \\ We use two individually singular operators to test joint ideal recovery.
  my(swap=[0,1;1,0],op1=matid(2)+swap,op2=matid(2)-swap);
  check(matrank(op1)==1 && matrank(op2)==1 && matrank(matconcat([op1;op2]))==2,
        "distinct minus kernels and joint injectivity");
  my(realroot=zz+1/zz,profiles=List(),total=[],allwords=List());
  \\ O^+ = Z[sqrt(2)]. A totally positive a+b sqrt(2) has mean a and a^2>2b^2.
  for(a=1,2,for(b=-a,a,if(a^2>2*b^2,listput(profiles,a+b*realroot))));
  check(#profiles==4,"all totally positive integral profiles through mean two");
  foreach(Vec(profiles),h,my(ans=candidates(h));
    if(h==1,check(#ans[7]==0,"excluded unit profile");next);
    check(#ans[7]==8 && ((h*apply_g(h,5))^2==if(h==2,16,4)),"eight words at profile");
    total=setunion(total,ans[7]);
    print("h=",lift(h)," tag_squared_norm=",lift((h*apply_g(h,5))^2),
      " sphere_points_each=",ans[1]," accepted_tags_each=",ans[2]," tuples=",ans[3],
      " ideal_consistent=",ans[4]," element_consistent=",ans[5]," recovered_words=",#ans[7]));
  my(input=coeffbasis*ram_,raw=ball(input~*input,2));
  foreach(raw,v,if(v!=0,my(w=input*v);check(w~*w==2,"unseen shorter input");listput(allwords,Vec(w))));
  check(#total==24 && total==Set(Vec(allwords)),"complete physical shell");
  print("profiles=4 viable_profiles=3 squared_minimum=2 full_shell=",#total,
        " individual_minus_ranks=1,1 joint_minus_rank=2");
};

iferr(run(),err,print(err);quit(1));
quit;
