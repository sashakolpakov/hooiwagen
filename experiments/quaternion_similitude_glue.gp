\\ Exact finite check of norm-three similitudes via a rank-four residue graph.
\\ From the repository root: gp -fq -s 256000000 experiments/quaternion_similitude_glue.gp
\\ Requires only PARI/GP. All coordinates are in the two coefficient bases of
\\ A=R+R*S, S^2=-1, S*a=bar(a)*S. The target has two copies of A.

check(ok,msg)=if(!ok,error(msg));
first(v,m)=vecextract(v,[1..m]);
last(v,m)=vecextract(v,[m+1..2*m]);
qvec(a,b,n)=concat(vectorv(n,j,polcoef(lift(a),j-1)),vectorv(n,j,polcoef(lift(b),j-1)));
lane(q,n,k,X)=sum(i=1,n,q[k*n+i]*X^(i-1));
qnorm(q,n,X)=sum(k=0,1,lane(q,n,k,X)*lane(q,n,k,X^-1));
qbar(q,n,X)=qvec(lane(q,n,0,X^-1),-lane(q,n,1,X),n);
qmul(q,r,n,X)={
  my(a=lane(q,n,0,X),b=lane(q,n,1,X),c=lane(r,n,0,X),d=lane(r,n,1,X));
  qvec(a*c-b*lane(r,n,1,X^-1),a*d+b*lane(r,n,0,X^-1),n)
};

\\ Left multiplication by 1,X,... and S,XS,...; their signed products stay in the list.
leftops(n)={
  my(J=matrix(n,n,i,j,if(j<n,i==j+1,-(i==1))));
  my(C=matrix(n,n,i,j,if(j==1,i==1,-(i==n-j+2))),Z=matrix(n,n));
  my(J2=matconcat([J,Z;Z,J]),S2=matconcat([Z,-C;C,Z]),ops);
  check(J2^n==-matid(2*n) && S2^2==-matid(2*n) && S2*J2==J2~*S2,"left order");
  ops=vector(2*n,j,if(j<=n,J2^(j-1),J2^(j-n-1)*S2));
  ops
};
orbit(q,ops)=Mat(vector(#ops,j,ops[j]*q));
duplicate(M)={my(Z=0*M);matconcat([M,Z;Z,M])};
integer2(q)={
  check(denominator(q)%2,"residue of a dyadically nonintegral element");
  vectorv(#q,i,lift(Mod(q[i],2)))
};

\\ A vector (a,b) lies in 2*Gamma iff a=0 mod 2 and b-Fa=0 mod 4.
gluekey(v,F)={
  my(m=matsize(F)[1],a=first(v,m),b=last(v,m)-F*a);
  fromdigits(Vec(a%2),2)+2^m*fromdigits(Vec(b%4),4)
};

\\ Full physical norm-four shell: a doubled axis, or four signed odd sites.
\\ Scan all binary inputs to the systematic graph, then all signs of every
\\ weight-four support. The independent positive-form search checks the count.
shellfour(F,basis)={
  my(m=matsize(F)[1],ambient=2*m,v,x,c,sites,words=List(),four=0,distance=ambient);
  for(i=1,ambient,v=vectorv(ambient,j,2*(i==j));listput(words,v);listput(words,-v));
  for(mask=1,2^m-1,
    x=vectorv(m,j,bittest(mask,j-1));c=concat(x,(F*x)%2);
    my(w=hammingweight(mask)+sum(j=1,m,c[m+j]));
    distance=min(distance,w);
    if(w==4,
      four++;sites=select(j->c[j],[1..ambient]);
      for(s=0,15,v=0*c;for(j=1,4,v[sites[j]]=1-2*bittest(s,j-1));listput(words,v))));
  my(G=basis~*basis,short=qfminim(G,4,,2),checked=0);
  for(j=1,matsize(short[3])[2],v=basis*short[3][,j];if(v~*v==4,checked+=2));
  check(checked==#words && #words==4*m+16*four,"qfminim versus physical shell count");
  [Vec(words),four,distance]
};

\\ A separate source enumeration, by the reduced norm in the full field.
signedtriples(n,X,residue)={
  my(m=2*n,q,out=List(),allnorm=0,seen=0);
  forsubset([m,3],s,
    for(b=0,7,
      q=vectorv(m);for(j=1,3,q[s[j]]=1-2*bittest(b,j-1));seen++;
      if(qnorm(q,n,X)==3,allnorm++;if(q%2==residue,listput(out,q)))));
  check(seen==8*binomial(m,3),"complete signed triples");
  \\ Two occupied tracks require a diameter pair; one track uses three square corners.
  check(allnorm==8*n^2+if(n>=4,8*n,0),"closed ternary source count");
  [Set(Vec(out)),allnorm,seen]
};

\\ At n=2 try every ordered image pair as a full rational matrix, without
\\ reducing orthogonality to one row or using the residue-key lookup.
directtiny(blocks,basis)={
  my(d=matsize(basis)[1],Id=matid(d),bi=basis^-1,total=0,W);
  for(i=1,#blocks,for(j=1,#blocks,
    W=matconcat([blocks[i],blocks[j]])/2;
    if(W~*W==Id && denominator(bi*W*basis)==1,total++)));
  total
};

replay(n,label,localword)={
  my(X=Mod('x,'x^n+1),m=2*n,one=qvec(1,0,n),ops=leftops(n),f=integer2(localword));
  check(qnorm(localword,n,X)==3,"specified dyadic lift has norm three");
  my(F=orbit(f,ops),Z=matrix(m,m),Id=matid(m),basis=matconcat([Id,Z;F,2*Id]));
  check((F~*F-Id)%2==0*Id,"binary graph residue is orthogonal");
  my(targetops=apply(duplicate,ops),leftf=duplicate(sum(j=1,m,f[j]*ops[j])));
  my(shell=shellfour(F,basis),words=shell[1],blocks=vector(#words),buckets=Map(),key,indices);
  my(eligible=0,matched=0,autos=0,lifts=List(),fullchecks=0);
  for(i=1,#words,
    blocks[i]=orbit(words[i],targetops);
    if(words[i]~*blocks[i]==4*one~,
      eligible++;key=gluekey(words[i],F);
      if(!mapisdefined(buckets,key,&indices),indices=List());
      listput(indices,i);mapput(buckets,key,indices)));
  for(j=1,#words,
    my(v=words[j]);
    if(v~*blocks[j]!=4*one~,next);
    \\ Gamma is generated as a left A-module by (1,f),(0,2).
    if(!mapisdefined(buckets,gluekey(-leftf*v,F),&indices),next);
    for(k=1,#indices,
      my(i=indices[k],u=words[i]);matched++;
      if(u~*blocks[j]!=0*one~,next);
      \\ All other orbit pairings follow since the left basis is a signed group.
      autos++;
      my(w=last(u,m),shape=first(u,m)==one && last(v,m)==-one);
      if(shape,shape=first(v,m)==qbar(w,n,X));
      if(shape || fullchecks<1,
        my(W=matconcat([blocks[i],blocks[j]])/2,ambient=matid(2*m));
        check(W~*W==ambient,"full orthogonal matrix");
        check(denominator(basis^-1*W*basis)==1,"full graph integrality");
        check(W*targetops[2]==targetops[2]*W && W*targetops[n+1]==targetops[n+1]*W,
              "full commutation with X,S");
        fullchecks++;
        if(shape,
          my(T=orbit(w,ops),pred=matconcat([Id,T~;T,-Id])/2);
          check(W==pred && W^2==ambient,"similitude dilation shape");listput(lifts,w)))));
  my(expected=signedtriples(n,X,f),actual=Set(Vec(lifts)));
  check(#actual==#lifts && actual==expected[1],"independent source and target lifts");
  check((label=="positive")==(#actual>0),"positive/negative fixture");
  if(n==2,check(directtiny(blocks,basis)==autos,"all ordered pairs by full matrices"));
  print("n=",n," ",label," residue_weight=",hammingweight(Vec(f))," dyadic_den=",denominator(localword),
        " binary_distance=",shell[3]," norm4=",#words," eligible_images=",eligible,
        " glue_pairs=",matched," marked_aut=",autos," W_lifts=",#actual,
        " source_norm3=",expected[2],"/",expected[3]);
};

run()={
  for(k=1,3,
    my(n=2^k,X=Mod('x,'x^n+1),i=X^(n/2),f=qvec(1+i,1,n));
    replay(n,"positive",f);
    if(n==4,
      my(w7=qvec(X-X^2+X^3,1+X+X^2+X^3,n),u=qvec(1+2*i,4,n)/7);
      check(qnorm(w7,n,X)==7 && qnorm(u,n,X)==3/7,"rational local norm adjustment");
      my(w=qmul(w7,u,n,X));check(integer2(w)==integer2(w7),"negative residue");
      replay(n,"negative-weight-seven",w));
    if(n==8,
      my(t=X+X^-1,psi=(1+t^2*X)/(1+t^2/X));
      my(w=qmul(f,qvec(psi,0,n),n,X));
      check(qnorm(qvec(psi,0,n),n,X)==1,"unitary field twist");
      replay(n,"negative-unitary-twist",w)));
};
run();
quit
