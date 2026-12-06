\\ Run from the repository root: gp -q -f -s 128000000 experiments/small_hull_cube.gp
\\ search takes only G. The finite replay tries p=2,3 and hull dimension <=2.
\\ RREF lists the small Grassmannian exactly; ellipsoid enumeration replaces ZLIP.
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
rh(A)={my(d=denominator(A));mathnf(d*A)/d};
positive(v)={for(i=1,#v,if(v[i],return(v[i]>0)));0};

planes(p,h)={
  if(!h,return([0]));
  my(d=2*h,ans=List());
  for(mask=1,2^d-1,
    if(hammingweight(mask)!=h,next);
    my(piv=select(i->bittest(mask,i-1),vector(d,i,i)),free=List());
    for(j=1,h,for(i=piv[j]+1,d,if(!bittest(mask,i-1),listput(free,[i,j]))));
    for(code=0,p^#free-1,
      my(B=matrix(d,h,i,j,i==piv[j]),v=code);
      for(k=1,#free,B[free[k][1],free[k][2]]=v%p;v=v\p);
      listput(ans,B)));
  Vec(ans);
};

\\ Construct the code in recovered signed axes, certify its entire preimage
\\ by HNF, and transport its minimum including both signs of every binary tie.
cube_shell(axes,p)={
  my(X=axes^-1,n=matsize(X)[1],Id=matid(n));
  check(denominator(X)==1 && denominator(p*axes)==1,"code sandwich");
  my(C=matimage(Mod(1,p)*X),k=matsize(C)[2],words=List(),best=p^2);
  check(mathnf(concat(p*Id,lift(C)))==mathnf(X),"entire membership in recovered code");
  for(i=1,n,listput(words,p*Id[,i]);listput(words,-p*Id[,i]));
  for(m=1,p^k-1,
    my(v=centerlift(C*vector(k,i,(m\p^(i-1))%p)~),q=v~*v);
    if(q>best,next);
    if(q<best,words=List();best=q);
    my(ties=if(p==2,select(i->v[i],vector(n,i,i)),[]));
    for(mask=0,2^#ties-1,
      my(u=v);
      for(i=1,#ties,if(bittest(mask,i-1),u[ties[i]]=-u[ties[i]]));
      listput(words,u)));
  [best,Set(vector(#words,i,axes*words[i])),k];
};

try_scale(G,p,c)={
  my(n=matsize(G)[1],Id=matid(n),H=G/c);
  if(denominator(H)!=1,return([]));
  my(M=rh(concat(Id,p*H^-1)),W=M~*H*M);
  if(denominator(W)!=1 || denominator(p*W^-1)!=1,return([]));
  my(D=matimage(Mod(1,p)*(p*W^-1)),d=matsize(D)[2]);
  if(d%2 || d>4 || matdet(W)!=p^d,return([]));
  my(h=d/2,U,P,alt=1);
  if(h,
    U=lift(D)/p;
    check(denominator(W*U)==1 && denominator(p*U~*W*U)==1,"discriminant lifts");
    P=Mod(1,p)*(p*U~*W*U);
    check(matdet(P)!=0,"nondegenerate discriminant form");
    alt=vector(d,i,lift(P[i,i]))==vector(d));
  my(all=planes(p,h),iso=0,sandwich=0,counts=List(),cubes=List());
  for(i=1,#all,
    my(F=all[i],A=M);
    if(h,
      if(F~*P*F!=0,next);
      A=rh(concat(M,M*U*F)));
    iso++;
    my(Q=A~*H*A);
    check(denominator(Q)==1 && matdet(Q)==1,"integral unimodular neighbor");
    if(denominator(A^-1)!=1 || denominator(p*A)!=1,next);
    sandwich++;
    my(units=select(v->v!=0,ball(Q,1)));listput(counts,#units);
    if(#units!=2*n,next);
    my(T=matconcat(select(positive,units)));
    check(abs(matdet(T))==1 && T~*Q*T==Id,"verified cubic basis");
    my(shell=cube_shell(A*T,p));
    listput(cubes,[A,c*shell[1],shell[2],shell[3]]));
  [p,c,h,alt,#all,iso,sandwich,Vec(counts),Vec(cubes)];
};

search(G)={
  my(s=content(G),results=List());
  forprime(p=2,3,for(i=0,2,
    my(row=try_scale(G,p,s/p^i));
    if(#row,listput(results,row))));
  Vec(results);
};

direct_shell(G)={
  my(U=qflllgram(G/content(G)),H=U~*G*U,n=matsize(G)[1]);
  my(words=select(v->v!=0,ball(G,vecmin(vector(n,i,H[i,i])))));
  my(best=vecmin(vector(#words,i,words[i]~*G*words[i])));
  [best,Set(select(v->v~*G*v==best,words))];
};

fixture(p,C,c,expected_iso,expected_cubes)={
  my(n=matsize(C)[1],k=matsize(C)[2],Id=matid(n),S=Id);
  check(matrank(Mod(1,p)*C)==k && k-matrank(Mod(1,p)*C~*C)==2,"planted hull");
  for(i=1,n-1,S[,i]+=(-1)^i*(1+i%3)*S[,i+1]);
  S[,n]+=3*S[,1];S[,2]-=2*S[,n];
  my(B=mathnf(concat(p*Id,C))*S,G=c*B~*B,native=rh(B^-1));
  my(results=search(G),truth=direct_shell(G),matched=0,total=0);
  for(i=1,#results,
    my(row=results[i],cubes=row[9]);
    for(j=1,#cubes,
      check(cubes[j][2]==truth[1] && cubes[j][3]==truth[2],"independent full Gram shell");
      total++);
    if(row[1]!=p || row[2]!=c,next);
    check(row[3]==2 && row[6]==expected_iso && #cubes==expected_cubes,"isotropic and cubic counts");
    check(sum(j=1,#cubes,cubes[j][1]==native && cubes[j][4]==k)==1,"literal planted ambient cube");
    matched++;
    print("p=",p," n=",n," k=",k," hull=",row[3]," scale=",c," alternating=",row[4],
          " all planes=",row[5]," maximal isotropic=",row[6]," sandwich=",row[7]);
    print("  unit counts by tested neighbor=",vecsort(row[8])," cubes=",#cubes,
          " planted cube recovered=1  squared minimum=",truth[1]," signed minima=",#truth[2]));
  check(matched==1,"correct parameter guess reached");
  print("  validated cube presentations across both primes and all scale guesses=",total,
        "  original Gram shell agreement=1");
};

{
  \\ Hull-generated binary blocks of lengths (4,4) and (2,4) exercise both
  \\ types of symmetric form in characteristic two. The first has E8 neighbors.
  fixture(2,[1,0;1,0;1,0;1,0;0,1;0,1;0,1;0,1],11/13,15,9);
  fixture(2,[1,0;1,0;0,1;0,1;0,1;0,1;0,0;0,0],5/7,3,3);
  fixture(3,[1,0,1;1,0,-1;1,0,0;0,1,1;0,1,-1;0,1,0;0,0,1;0,0,0],4/5,8,8);
}
quit;
