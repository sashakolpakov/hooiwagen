\\ Four integral preimages on a nonfree, rank-two dyadic input.
\\ Run at repo root: gp -fq -s 512000000 experiments/profile_isotropic_cover.gp
\\ PARI/GP plus the in-repository exact rational ellipsoid enumerator.
read("experiments/exact_gram_ball.gp");

check(ok,msg)=if(!ok,error(msg));
coeff(a,n)=Vecrev(lift(a),n)~;
cmat(a,X,n)=matconcat(vector(n,j,coeff(a*X^(j-1),n)));
block(A,B)={my(s=matsize(A),t=matsize(B));matconcat([A,matrix(s[1],t[2]);matrix(t[1],s[2]),B])};
colbasis(M)={my(d=denominator(M));mathnf(d*M)/d};
leftinv(A)=(A~*A)^-1*A~;
orbit(x,J,n)={my(w=x);Mat(vector(n,j,my(v=w);w=J*w;v))};
signedcols(M)={my(v=List());for(j=1,matsize(M)[2],listput(v,M[,j]);listput(v,-M[,j]));Vec(v)};
\\ A component is spanned by reachable words. Once that span ceases growing,
\\ the words meeting it nonorthogonally are exactly the component.
mincomponents(V)={
  my(N=matsize(V)[2],n=matsize(V)[1],rest=[1..N],out=List());
  while(#rest,
    my(B=V[,rest[1]],done=0);B=Mat(B);
    while(!done,
      my(old=matsize(B)[2]);
      for(k=1,#rest,
        my(v=V[,rest[k]],r=matsize(B)[2]);
        if(r==n,break);
        if(norml2(B~*v)>0 && matrank(matconcat([B,v]))>r,B=matconcat([B,v])));
      done=matsize(B)[2]==old);
    my(nextids=select(i->norml2(B~*V[,i])==0,rest));
    listput(out,[#rest-#nextids,matsize(B)[2]]);rest=nextids);
  Vec(out)
};
wordvalue(v,n,X,h,scale,weight)={
  my(a=Polrev(Vec(vecextract(v,[1..n])),'z)+0*X);
  my(b=Polrev(Vec(vecextract(v,[n+1..2*n])),'z)+0*X);
  scale*(a*subst(lift(a),'z,1/X)+weight*h*b*subst(lift(b),'z,1/X))
};

\\ Certificate using abstract source coordinates, the mark, and one recovered word.
\\ The projected rank-one determinant is the global outside-line lower bound.
linecertificate(G,J,x,n,scale)={
  my(V=orbit(x,J,n),eq=matker(V~)~,C=matkerint(denominator(eq)*eq));
  check(matrank(C)==n && matrank(matconcat([C,V]))==n,"saturated marked line");
  my(cinv=leftinv(C),cx=cinv*x,Jc=cinv*J*C,Q=C~*G*C/scale);
  check(denominator(cx)==1 && denominator(Jc)==1 && denominator(Q)==1 &&
        matdet(Q)==1 && cx~*Q*cx==3,"integral unimodular rescaled line");
  my(proj=matid(2*n)-C*(scale*Q)^-1*C~*G,P=colbasis(proj),detproj=matdet(P~*G*P));
  my(perp=matkerint(C~*G),splitIndex=abs(matdet(matconcat([C,perp]))));
  check(matsize(P)[2]==n && detproj>(3*scale)^n,"projected norm bound");
  \\ All n dual readings are integral and independent. HNF imposes the exact
  \\ score lattice before Fincke-Pohst, rather than enumerating its saturation.
  my(D=orbit(cx,Jc,n),readings=D~*Q,score=colbasis(readings));
  my(T=readings^-1*score,scGram=score~*(D~*Q*D)^-1*score);
  check(denominator(readings)==1 && abs(matdet(T))==1 && denominator(T)==1 &&
        scGram==T~*Q*T && vector(n,j,D[,j]~*Q*D[,j])==vector(n,j,3),
        "independent norm-three dual rotations");
  my(short=ball(scGram,3),out=List(),v);
  for(i=1,#short,if(short[i]!=0,v=C*T*short[i];
    check(v~*G*v==3*scale,"line search detects lower grades");listput(out,v)));
  [Set(Vec(out)),detproj,abs(matdet(D)),splitIndex]
};

run(wide)={
  my(n=32,p=449,r=24,X=Mod('z,'z^n+1),nf=nfinit('z^n+1),Id=matid(n));
  my(J=cmat(X,X,n),pi=Id-J,Id2=matid(2*n),v=1+X^2+X^22);
  my(h=v*(1+X^-2+X^-22),H=cmat(h,X,n),mp=minpoly(h));
  check(poldegree(mp)==8 && polcoef(mp,0)==p && matdet(H)==p^4,"named profile norm");
  my(P=idealhnf(nf,p,X-r),Pbar=idealhnf(nf,p,X-lift(1/Mod(r,p))));
  my(U=matconcat(vector(n,j,coeff(nf.zk[j],n)))*idealdiv(nf,P,Pbar));
  check(abs(matdet(U))==1 && denominator(U~*U)==1 && denominator(U^-1*coeff(v,n))==1,
        "historical norm-one ideal and named word");
  my(den=if(wide,2*Id,pi),um=if(wide,p*(Id+J+J^2),p*Id),scale=if(wide,4,2));
  my(weight=if(wide,16,4),e=if(wide,n,1),ad=abs(matdet(den)),cap=3*scale);
  my(cube=block(U,Id),mix=matconcat([um*den^-1;den^-1]),L=colbasis(matconcat([cube,mix])));
  check(abs(matdet(L))*ad==1 && ad==2^e,"physical glue index");
  my(Li=L^-1,Jl=Li*block(J,J)*L,G=L~*block(scale*Id,scale*weight*H)*L);
  my(B=L~*block(H^-1,weight*Id)*L);
  check(denominator(Jl)==1 && Jl^n==-Id2 && denominator(G)==1 &&
        Jl~*G*Jl==G && Jl~*B*Jl==B,"input mark and Grams");
  my(rad=(colbasis(matconcat([Id2,B]))~)^-1);
  check(denominator(rad)==1 && denominator(B*rad)==1 && abs(matdet(rad))==ad^2*p^4,
        "radical by exact dual intersection");

  \\ Find prime roots from the profile itself, then pair by conjugation.
  my(zeros=List(),pairs=List());
  for(k=1,p-1,
    if(lift(Mod(k,p)^n)==p-1 && !lift(subst(lift(h),'z,Mod(k,p))),listput(zeros,k)));
  for(i=1,#zeros,my(a=zeros[i],b=lift(1/Mod(a,p)));if(a<b,listput(pairs,[a,b])));
  check(#zeros==4 && #pairs==2 && valuation(p-1,2)==6,"two reciprocal prime pairs");
  my(dyad=vector(2,j,abs(matdet(colbasis(matconcat([rad,(Id2-Jl)^if(j==1,1,2*e)]))))));
  check(dyad==[2,ad^2],"one dyadic generator of the asserted length");
  for(i=1,#zeros,
    check(abs(matdet(colbasis(matconcat([rad,p*Id2,Jl-zeros[i]*Id2]))))==p,
          "one generator at the named odd place"));
  print("n=",n," glue=",if(wide,"2","pi")," original_rank=2 ordinary_dim=",2*n,
        " pairs=",Vec(pairs)," dyadic_quotient_sizes=",dyad," local_lengths=",
        [2*e,1,1,1,1]," radical_index=",abs(matdet(rad)));
  my(gu=if(wide,2*Id2,Id2-Jl));
  my(recovered=List(),boxcounts=List());
  for(i=1,2,for(j=1,2,
    my(a=pairs[1][i],b=pairs[2][j],g=(Jl-a*Id2)*(Jl-b*Id2));
    \\ The local choice is the glue denominator at two and one prime of each
    \\ reciprocal pair. Construct its entire preimage from the radical in L.
    my(Bx=colbasis(matconcat([rad,p*gu,gu*g])));
    check(abs(matdet(Bx))==ad*p^2 && denominator(Bx^-1*rad)==1,"box index");
    my(Gram=Bx~*B*Bx);
    check(denominator(Gram)==1 && denominator(Bx^-1*Jl*Bx)==1,"integral marked box");
    \\ Independently identify its orthogonal coordinates, including the dyadic condition.
    my(Ub=colbasis(matconcat([p*U,(J-a*Id)*(J-b*Id)*U])),native=block(Ub,Id));
    my(change=(L*Bx)^-1*native,Q=Ub~*H^-1*Ub);
    check(denominator(change)==1 && abs(matdet(change))==1 &&
          change~*Gram*change==block(Q,weight*Id) && matdet(Q)==1,"full physical preimage");
    my(ll=qflllgram(Q),plain=qfminim(block(ll~*Q*ll,weight*Id),1,,2));
    my(roots=select(z->z!=0,ball(Q,1)),full=List(),factored=List());
    for(k=1,#roots,listput(factored,Li*native*concat(roots[k],vectorv(n))));
    my(M=Bx*change*block(ll,Id));
    my(signs=signedcols(plain[3]));
    for(k=1,#signs,listput(full,M*signs[k]));
    check(#roots==plain[1] && Set(Vec(full))==Set(Vec(factored)),
          "full 64-dimensional qfminim and exact rational unit enumeration");
    for(k=1,#full,
      my(w=full[k]);check(denominator(w)==1 && w~*G*w==cap &&
        wordvalue(L*w,n,X,h,scale,weight)==scale*h,"unit at the requested profile");
      listput(recovered,w));
    listput(boxcounts,#roots);
    print(" primes=",a,",",b," rank=",matsize(Bx)[2]," box_index=",abs(matdet(Bx)),
          " units=",#roots)));
  my(found=Set(Vec(recovered)));
  check(#found==64 && #recovered==#found && vecsum(Vec(boxcounts))==64,"four boxes are exhaustive");
  my(xx=found[1],read=orbit(xx,Jl,n)~*B,wx=1/abs(matdet(colbasis(matconcat([Id,read])))));
  check(wx==ad*p^2,"observed cyclic index at the selected profile");

  my(cert=linecertificate(G,Jl,xx,n,scale),shell=cert[1],allwanted=List(),allW=Map());
  for(i=1,#shell,
    my(phys=L*shell[i],hh=wordvalue(phys,n,X,h,scale,weight));
    my(ww=ad*abs(norm(Polrev(Vec(vecextract(phys,[1..n])),'z)+0*X)));
    check(vecextract(phys,[n+1..2*n])==vectorv(n),"every optimum is on the first line");
    my(mult=0);mapisdefined(allW,ww,&mult);mapput(allW,ww,mult+1);
    if(hh==scale*h,listput(allwanted,shell[i])));
  check(Set(Vec(allwanted))==found && #shell==1024,"complete shell and selected profile");
  check(cert[2]==(scale*weight)^n*p^4/ad^2 && cert[3]==p^2 && cert[4]==ad,
        "exact projected determinant, unary cofactor, and line coupling");
  check(vecmin(Vec(Mat(allW)[,1]))==961*ad,"smallest measured cyclic index");
  if(wide,
    my(nativewords=Mat(vector(#shell,i,vecextract(L*shell[i],[1..n]))));
    print(" base_min_graph_components_[words,rank]=",mincomponents(nativewords)));
  \\ A separate physical all-source search includes the glue words in its input.
  my(ll=qflllgram(G),all=qfminim(ll~*G*ll,cap,,2));
  check(Set(signedcols(ll*all[3]))==shell,"independent full ambient first shell");
  print(" first_min=",cap," first_shell=",#shell," requested_profile=",#found,
        " positive_boxes=",sum(i=1,#boxcounts,boxcounts[i]>0)," empty_boxes=",
        sum(i=1,#boxcounts,boxcounts[i]==0)," selected_cyclic_index=",wx,
        " min_cyclic_index=",vecmin(Vec(Mat(allW)[,1])));
  print(" projected_gram_det=",cert[2]," >first_min^32 certificate=",cert[2]>cap^n,
        " saturated_line_dim=",n," dual_rotation_index=",cert[3]," line_coupling=",cert[4],
        " direct_source_qfminim=",all[1]);
};
iferr(run(0);run(1),err,print(err);quit(1));
quit;
