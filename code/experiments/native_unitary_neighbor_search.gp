\\ Exact Q(i)-matrix specialization of NATIVE_UNITARY_NEIGHBOR_SEARCH.md.
\\ Run gp -q experiments/native_unitary_neighbor_search.gp.

iF = Mod(t,t^2+1);
rotation = [0,iF;1,0];
quartic = bnfinit(x^4+1);

fieldconj(z) = subst(lift(z),t,-iF);
adjoint(M) = matrix(matsize(M)[2],matsize(M)[1],j,k,fieldconj(M[k,j]));
den(M) = denominator(liftall(M));
scalar(z) = [z[1],iF*z[2];z[2],z[1]];
energy(z) = polcoef(lift((adjoint(Mat(z))*z)[1]),0,t);
isnative(z,p,om) = lift(Mod(subst(lift(z[1]),t,om^2)+om*subst(lift(z[2]),t,om^2),p))==0;

physicalshell(r) = {
  my(words=List(),limit=sqrtint(r));
  for(a=-limit,limit,for(b=-limit,limit,for(c=-limit,limit,
    my(rem=r-a^2-b^2-c^2,w);
    if(rem<0,next);
    w=sqrtint(rem);
    if(w^2==rem,
      listput(words,[a+b*iF,c+w*iF]~);
      if(w,listput(words,[a+b*iF,c-w*iF]~))
    )
  )));
  return(Vec(words))
};

nativegenerator(p,om) = {
  my(q=idealadd(quartic,p,x-om),principal=bnfisprincipal(quartic,q),pol,z);
  if(principal[1]!=0,error("nonprincipal control"));
  pol=lift(nfbasistoalg(quartic,principal[2]));
  z=[polcoef(pol,0,x)+iF*polcoef(pol,2,x),polcoef(pol,1,x)+iF*polcoef(pol,3,x)]~;
  if(!isnative(z,p,om) || lift(norm(matdet(scalar(z))))!=p,error("wrong native generator"));
  return(z)
};

primitive(z) = {
  my(w=den(z)*z,a=subst(lift(w[1]),t,I),b=subst(lift(w[2]),t,I),g=gcd(a,b));
  return([real(a/g)+imag(a/g)*iF,real(b/g)+imag(b/g)*iF]~)
};

priceline(M,p,om) = {
  my(z,primegen);
  if(M==0,error("scalar matrix slipped into line test"));
  if(M[1,1] || M[1,2],z=[-M[1,2],M[1,1]]~,z=[-M[2,2],M[2,1]]~);
  z=primitive(z);
  if(!isnative(z,p,om),
    primegen=gcd(p,I-om^2);
    if(norm(primegen)!=p,error("wrong Gaussian prime"));
    z=(real(primegen)+iF*imag(primegen))*z
  );
  if(M*z!=[0,0]~ || !isnative(z,p,om),error("incorrect physical lift"));
  return(z)
};

inventory(p,om,d,neighbor) = {
  my(first=physicalshell(d^4),targets=physicalshell(d^2),nj=0,nu=0,nmix=0,best=0,winner);
  for(i=1,#first,
    my(a=first[i][1],c=first[i][2],b,A,B);
    if(c==0,next);
    b=(d^4*iF-a^2)/c; A=[a,b;c,-a]/d^2;
    if(den(d^2*A)!=1 || adjoint(A)*A!=matid(2),next);
    nj++; B=[1,A[1,1];0,A[2,1]];
    for(j=1,#targets,
      \\ neighbor multiplies the unitary generator of V. y=d U z fixes U.
      my(U=B*scalar(B^-1*targets[j]/d)*neighbor^-1);
      if(adjoint(U)*U!=matid(2) || den(d*U*neighbor)!=1 || den(d*(U*neighbor)^-1)!=1,next);
      if(U*rotation!=A*U,error("lost the rotation"));
      nu++;
      if(U[1,1]*U[1,2]==0 || den(U)%p!=0 || U*rotation==rotation*U,next);
      nmix++;
      for(k=0,7,
        my(M=U-rotation^k,z,q);
        if(matdet(M)!=0,next);
        z=priceline(M,p,om); q=energy(z);
        if(den(U*z)!=1 || !isnative(U*z,p,om),error("inadmissible output"));
        if(best==0 || q<best,best=q;winner=z)
      )
    )
  );
  return([nj,nu,nmix,best,winner])
};

audit(p,om,cap) = {
  for(q=1,cap,
    my(words=physicalshell(q),count=0);
    for(j=1,#words,if(isnative(words[j],p,om),count++));
    if(count,return([q,count]))
  );
  error("empty independent audit")
};

\\ Independent check at p=73. Use the two column images of z and Xz
\\ to list all maps, then test actual native words against their rotations.
directminimum(p,om,d,neighbor,cap) = {
  my(cols=physicalshell(d^2),maps=List(),Dinv=neighbor^-1/d);
  for(i=1,#cols,for(j=1,#cols,
    my(T=matconcat([Mat(cols[i]),Mat(cols[j])]));
    if(adjoint(T)*T!=d^2*matid(2),next);
    my(U=T*Dinv);
    if(U[1,1]*U[1,2]!=0 && den(U)%p==0 && U*rotation!=rotation*U,listput(maps,U))
  ));
  for(q=1,cap,my(words=physicalshell(q));
    for(i=1,#words,my(z=words[i],orbit);
      if(!isnative(z,p,om),next);
      orbit=Set(vector(8,j,rotation^(j-1)*z));
      for(j=1,#maps,if(setsearch(orbit,maps[j]*z),return([#maps,q])))
    )
  );
  error("direct column check found no hit")
};

run(p,om,depths,want) = {
  my(generator=nativegenerator(p,om),M=scalar(generator),neighbor=M*adjoint(M)^-1,results=List());
  for(j=1,#depths,
    my(d=depths[j],r=inventory(p,om,d,neighbor));
    if(r[1..4]!=want[j],error("inventory mismatch at ",[p,d,r]));
    print("p=",p,", d=",d,", rotations/maps/mixing polar maps/best line energy=",r[1..4]);
    if(p==73 && directminimum(p,om,d,neighbor,r[4])!=[r[3],r[4]],error("independent map audit"));
    listput(results,r)
  );
  my(actual=audit(p,om,energy(generator)),winner=results[#results][5]);
  if(actual[1]!=results[#results][4],error("winning line missed the true shell"));
  print("independent first shell=",actual,", winning representative=",winner,
        ", native generator energy=",energy(generator));
  if(p==41 && prod(i=1,2,polcoef(lift(winner[i]),0,t)*polcoef(lift(winner[i]),1,t))==0,
    error("expected both arms to use both coefficients"))
};

run(41,27,[2,3,5],[[12,96,88,10],[36,416,392,10],[148,1888,1864,7]]);
run(73,10,[2,3],[[12,96,88,22],[36,416,392,9]]);
