\\ Exact dual-array and prefix computation for R=Z[zeta_16], P=(2+i).
require(test, msg) = if(!test, error(msg));

prefixFixture(depth) = {
  my(n=8, m=5^depth, cap=16, gaussian=Mod(2-y,y^2+1)^depth);
  my(direction=vector(n,j,if(j==1,polcoef(lift(gaussian),0),if(j==5,polcoef(lift(gaussian),1),0)))~);
  my(array=concat(direction,m*matid(n)), hull=matrix(0,0), profile=vector(n));
  my(calls=0,maxRank=0);
  require(direction~*direction==m,"dual-array scaling");
  for(j=1,n,
    my(projected=mathnf(array[1..j,]), old=matsize(hull)[2]);
    my(extend=matrix(j,old+1,a,b,if(a<j && b<=old,hull[a,b],a==j && b==old+1)));
    my(ker=matkerint(concat(projected,-extend)));
    my(basis=mathnf(extend*ker[j+1..j+old+1,]), k=matsize(basis)[2]);
    my(change=qflll(basis), kept=List());
    require(abs(matdet(change))==1,"unimodular prefix reduction");
    basis=basis*change;
    my(gram=basis~*basis);
    require(gram==matdiagonal(vector(k,i,gram[i,i])),"orthogonal fixture prefix");
    maxRank=max(maxRank,k);
    for(mask=0,2^k-1,
      my(z=vector(k,i,bittest(mask,i-1))~, rep=basis*z);
      \\ Diagonality proves 0 or 1 is a closest coefficient of each parity.
      calls++;
      if(rep~*rep<=cap*m,listput(kept,rep));
    );
    hull=mathnf(Mat(Vec(kept)));
    profile[j]=matsize(hull)[2];
  );
  require(profile==[1,1,1,1,2,2,2,2],"affordable prefix ranks");
  my(indices=[1,5],planar=matrix(2,2,i,j,hull[indices[i],j]),emb=matrix(n,2,i,j,i==indices[j]));
  require(hull==emb*planar && abs(matdet(planar))==m,"Gaussian array sublattice");
  my(a=direction[1],b=direction[5],inverse=[a,b;-b,a]/m,source=inverse*planar);
  require(denominator(source)==1 && abs(matdet(source))==1,"Gaussian source pullback");
  print("residues ",m,", prefix ranks ",profile,", parity solves ",calls,", max solve rank ",maxRank,", first grade 1, ties 4");
};

aggregateFixture() = {
  my(n=16,cap=32,gamma=3,determinant=(64^8-1)^2);
  require(determinant%5==0 && determinant%13==0,"determinant candidates");
  require(5^2<=gamma^2*cap && 13^2<=gamma^2*cap && 5^2*13>gamma^2*cap,"aggregate crossing");
  my(orders=vector(2,j,znorder(Mod([5,13][j],2*n))));
  require(orders==[8,8],"residue degrees");
  my(hits=[0..2*n-1],kernelSize=1);
  forprime(ell=5,13,
    if(ell==5 || ell==13,
      my(factors=factormod(y^n+1,ell)[,1]);
      for(site=1,if(ell==5,2,1),
        my(f=factors[site],degree=poldegree(f),z=Mod(Mod(1,ell)*y,f));
        my(cols=vector(degree,j,lift(z^(5*(j-1))+64*z^(j-1))));
        my(action=Mod(1,ell)*matrix(degree,degree,i,j,polcoef(cols[j],i-1)));
        my(nullity=matsize(matker(action))[2]);
        require(nullity==1,"one fixed-field kernel dimension");
        kernelSize*=ell^nullity;
        hits=select(k->z^(5*k)+64*z^k==0,hits);
      );
    );
  );
  require(kernelSize==325,"CRT kernel size");
  require(hits==[0,8,16,24],"first shell in three prime ideals");
  print("aggregate kernel residues ",kernelSize,", first-word exponents ",hits,", characteristic-zero kernel dimension 0");
};

prefixFixture(40);
aggregateFixture();
