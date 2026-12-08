\\ Independent ordinary-Gram enumeration by coordinate-prefix Schur complements.
refneed(q,msg)=if(!q,error(msg));
prefix_step(k)={
  refNodes++;if(k>refN,listput(refList,refBase*refDigits);return());
  my(H=refSchur[k],a=H[k,k],b=sum(j=1,k-1,H[k,j]*refDigits[j]));
  my(c=sum(i=1,k-1,sum(j=1,k-1,refDigits[i]*H[i,j]*refDigits[j]))-refCap);
  my(h=b/a,scale=denominator(h),d=h^2-c/a);
  if(d<0,refEmpty++;return());
  my(rad=sqrtint(floor(d*scale^2)),lo=ceil((-numerator(h)-rad)/scale),hi=floor((-numerator(h)+rad)/scale));
  if(hi<lo,refEmpty++);
  for(j=lo,hi,refDigits[k]=j;prefix_step(k+1));
};
compare_original(G,T)={
  refN=matsize(G)[1];refCap=T;refBase=qflllgram(G);refneed(abs(matdet(refBase))==1,"nonunimodular");
  my(inv=(refBase~*G*refBase)^-1);
  refSchur=vector(refN,k,vecextract(inv,vector(k,i,i),vector(k,i,i))^-1);
  refNodes=0;refEmpty=0;refDigits=vector(refN)~;refList=List();prefix_step(1);
  my(W=Set(Vec(refList)),energies=apply(x->x~*G*x,W),sorts=Set(energies),mu=sorts[2]);
  my(grades=List(),last=0);
  for(j=2,#sorts,my(pts=select(x->x~*G*x<=sorts[j],W),r=matrank(Mat(pts)));
    for(i=last+1,r,listput(grades,sorts[j]));last=r;if(r==refN,break));
  refneed(#W==#refList && vecmax(energies)<=T && last==refN,"original ball invalid");
  print(["summary",refNodes,refEmpty,#W,mu,#select(x->x==mu,energies),Vec(grades)]);
  for(j=1,#W,print(["word",Vec(W[j])]));
};
