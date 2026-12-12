\\ Exact block recovery on the B=2^n rail. Run from the repository root.
\\ gp -q -f -s 256M experiments/acoustic_block_recovery.gp
read("experiments/exact_gram_ball.gp");
require(test,reason)=if(!test,error(reason));
shift_matrix(n)=matconcat([matid(n)[,2..n],-matid(n)[,1]]);

\\ ab-prefixed state is shared with the recursive affine search.
affine_visit(level,slack)={
  if(level==0,
    my(remaining=abReduction*abDigits,y=vector(abN)~);
    for(j=1,#abFree,y[abFree[j]]=remaining[j]);
    for(j=1,#abFixed,y[abFixed[j]]=abBlock[j]);
    my(x=abInverse*y);
    if(denominator(x)!=1,return());
    require(x~*abGram*x<=abCap,"incorrect affine lift");
    listput(abLifts,x);return());
  my(offset=-abCenter[level]+sum(j=level+1,#abDigits,abTri[level,j]*(abDigits[j]-abCenter[j])));
  my(den=denominator(offset),num=numerator(offset));
  my(radius=sqrtint(floor(slack*den^2/abTri[level,level])));
  for(digit=ceil((-radius-num)/den),floor((radius-num)/den),
    abDigits[level]=digit;
    affine_visit(level-1,slack-abTri[level,level]*(digit+offset)^2));
};

check_block_recovery(n,a,expected)={
  my(b=2^n,blocks=2,d=n/blocks,shift=shift_matrix(n),diff=matid(n)-shift);
  abN=n;abGram=a*matid(n)-b*(shift+shift~);abCap=2*b;abInverse=diff^-1;
  require(qfsign(abGram-matid(n))==[n,0],"gap at least one");
  abFixed=vector(d,j,1+(j-1)*blocks);abFree=vector(d,j,2+(j-1)*blocks);
  my(h=abInverse~*abGram*abInverse,h0=h/b);
  require(qfsign(matid(n)-h0)[2]==0,"contraction after first differences");
  my(involution=matdiagonal(vector(n,j,(-1)^(j-1))));
  my(product=h0*involution*h0*involution,coarse=vecextract(product,abFixed,abFixed));
  require(qfsign(coarse)==[d,0],"positive relative norm");
  my(folded=matrix(n,n,j,k,if((j-k)%2==0,coarse[(j+1)\2,(k+1)\2],0)));
  require(folded==product && qfsign(h0-product)[2]==0,"exact norm bound on both blocks");
  my(candidates=ball(coarse,2/blocks));
  my(hf=vecextract(h,abFree,abFree));
  my(cross=vecextract(h,abFree,abFixed),centerMap=-hf^-1*cross);
  my(schur=vecextract(h,abFixed,abFixed)+cross~*centerMap);
  abReduction=qflllgram(hf);abTri=qfgaussred(abReduction~*hf*abReduction);
  my(reducedMap=abReduction^-1*centerMap);
  abLifts=List();abDigits=vector(d)~;
  for(j=1,#candidates,
    abBlock=candidates[j];my(slack=abCap-abBlock~*schur*abBlock);
    if(slack<0,next);
    abCenter=reducedMap*abBlock;affine_visit(d,slack));
  \\ Either residue class may be good. A single shift exchanges the classes.
  my(lifts=Vec(abLifts),words=Set(concat(lifts,apply(x->shift*x,lifts))));
  my(reference=Set(ball(abGram,abCap)));
  require(words==reference,"block reconstruction differs from direct complete ball");
  my(energies=apply(x->x~*abGram*x,words),shell=select(energy->energy==expected,energies));
  require(vecmin(select(energy->energy>0,energies))==expected && #shell==2*n,"minimum");
  print("n=",n,"  coarse blocks=",#candidates,"  recovered ball=",#words,"  minimum=",expected,"  shortest vectors=",#shell);
};
check_block_recovery(8,475,167);
check_block_recovery(16,128555,56502);

block_product(a,b)={
  my(rows=matsize(b)[1],cols=matsize(b)[2]);
  matrix(matsize(a)[1]*rows,matsize(a)[2]*cols,j,k,a[1+(j-1)\rows,1+(k-1)\cols]*b[1+(j-1)%rows,1+(k-1)%cols]);
};
check_coupling(n,a,r)={
  my(b=2^n,diff=matid(n)-shift_matrix(n),lap=diff~*diff,dinv=diff^-1);
  abN=n*r;abCap=2*r*b;
  abInverse=block_product(matid(r),dinv);
  abGram=r*b*block_product(matid(r),lap)-(2*b-a)*block_product(matrix(r,r,j,k,1),matid(n));
  my(h=abInverse~*abGram*abInverse,coarse=matid(n)-((2*b-a)/b)*lap^-1);
  abFixed=vector(n,j,j);abFree=vector(n*(r-1),j,n+j);
  my(hf=vecextract(h,abFree,abFree),cross=vecextract(h,abFree,abFixed));
  require(qfsign(h/(r*b)-block_product(matid(r),coarse))[2]==0,"track lower bound");
  require(qfsign(hf/(r*b)-matid(n*(r-1))/r)[2]==0,"conditional floor");
  my(centerMap=-hf^-1*cross,schur=vecextract(h,abFixed,abFixed)+cross~*centerMap);
  abReduction=qflllgram(hf);abTri=qfgaussred(abReduction~*hf*abReduction);
  my(reducedMap=abReduction^-1*centerMap,candidates=ball(coarse,2/r));
  abLifts=List();abDigits=vector(#abFree)~;
  for(j=1,#candidates,
    abBlock=candidates[j];my(slack=abCap-abBlock~*schur*abBlock);
    if(slack<0,next);
    abCenter=reducedMap*abBlock;affine_visit(#abFree,slack));
  my(lifts=Vec(abLifts),words=List());
  for(j=1,#lifts,for(t=0,r-1,listput(words,vector(abN,k,lifts[j][1+(k-1+t*n)%abN])~)));
  my(allWords=Set(Vec(words)),reference=Set(ball(abGram,abCap)));
  require(allWords==reference,"coupled reconstruction differs from direct ball");
  my(energies=apply(x->x~*abGram*x,allWords),minimum=vecmin(select(v->v>0,energies)));
  print("tracks=",r," n=",n,"  scalar blocks=",#candidates,"  recovered ball=",#allWords,"  minimum=",minimum,"  shortest vectors=",#select(v->v==minimum,energies));
};
check_coupling(8,475,5);
