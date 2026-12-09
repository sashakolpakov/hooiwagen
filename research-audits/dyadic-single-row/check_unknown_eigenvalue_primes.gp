\\ Exact norm discovery in a binary-height semilinear example.
require(condition, message) = if(!condition, error(message));

reading_search(a) = {
  my(digits=[0,1,-1,I,-I], primes=List(), norms=List(), factors);
  for(i=1,#digits, for(j=1,#digits,
    my(u=digits[i], v=digits[j]);
    my(relative_norm=4*(u^2-a*u*v+I*v^2));
    if(relative_norm, listput(norms,norm(relative_norm)));
  ));
  norms=Set(Vec(norms));
  for(i=1,#norms,
    factors=factor(norms[i]);
    require(factorback(factors)==norms[i],"incomplete norm factorization");
    for(j=1,matsize(factors)[1],listput(primes,factors[j,1]));
  );
  [norms,Set(Vec(primes))];
};

check_prime(a,p) = {
  my(roots_i=polrootsmod(x^2+1,p),hits=Set([]));
  for(j=1,#roots_i,
    my(ii=roots_i[j], aa=real(a)+imag(a)*ii);
    my(mat=[aa,-2*ii;2,-aa], scalars=polrootsmod(x^2-(aa^2-4*ii),p));
    if(matdet(mat)==0,next);
    for(c=1,#scalars,
      my(word=[Mod(1,p),Mod(1,p)]~);
      for(t=0,7,
        if(mat*word==scalars[c]*word, hits=setunion(hits,[t]));
        word=[ii*word[2], word[1]]~;
      );
    );
  );
  hits;
};

main() = {
  my(ell=170141183460469231731687303715884116341, a=ell+1+I);
  require(isprime(ell) && ell%8==5,"invalid fixture");
  my(answer=reading_search(a),total=Set([]));
  require(setsearch(answer[2],ell)>0,"original prime missing");
  print("distinct nonzero reading norms: ",#answer[1],", rational prime factors: ",answer[2]);
  for(j=1,#answer[2],
    my(p=answer[2][j]);
    if(p%8!=5,next);
    my(hits=check_prime(a,p));
    print("prime bit length ",logint(p,2)+1,", affordable root exponents ",hits);
    total=setunion(total,hits);
  );
  require(total==vector(8,i,i-1),"incomplete first shell in this fixture");
  print("least physical grade 1, all eight roots recovered");
  my(beta=2-2*I, matrix_a=[a,-2*I;2,-a], w=[1,1]~, b=beta*w);
  my(resolvents=(x^2-(a^2-4*I))*w+(matrix_a+x*matid(2))*b);
  require(resolvents[1]-resolvents[2]==2*beta*ell,"affine prime identity");
  require(matdet(matconcat([b,matrix_a*b]))!=0,"full cyclic offset");
  my(ii_roots=polrootsmod(x^2+1,ell));
  for(j=1,#ii_roots,
    my(ii=ii_roots[j],aa=real(a)+imag(a)*ii,c=ii-1);
    my(local_mat=[aa,-2*ii;2,-aa]-c*matid(2));
    require(matdet(local_mat)==0 && local_mat*w==(2-2*ii)*w,"singular affine solution");
  );
  print("singular affine solutions checked at ",#ii_roots," places, cyclic offset rank 2");
};
iferr(main(),err,print(err);quit(1));
