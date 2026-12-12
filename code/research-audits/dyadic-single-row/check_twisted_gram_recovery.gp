\\ Run with gp -q -f check_twisted_gram_recovery.gp.
colpol(v) = Polrev(Vec(v), 'x);
coeffs(a,n) = Col(vector(n,i,polcoef(lift(a),i-1)));
powerbasis(K,n) = matrix(n,n,i,j,nfalgtobasis(K,'x^(j-1))[i]);

\\ Coefficient vectors z for which V*z is in the integral span of A.
section(V,A) = {
  my(rank = matsize(V)[2], equations = concat(V,-A));
  equations *= denominator(equations);
  return(mathnf(matkerint(equations)[1..rank,]));
}

extract_shape(K,A,n,degree) = {
  my(root=Mod('x,K.pol), t=root+1/root);
  my(columns=matrix(n,degree+1,i,j,nfalgtobasis(K,t^(j-1))[i]));
  my(basis=section(columns,A), reduced=basis*qflll(basis));
  my(output=qfminim(reduced~*reduced,,1,2));
  my(shape=reduced*output[3][,1]);
  if(shape[1]<0, shape=-shape);
  return(shape);
}

check_degree(n) = {
  my(K=nfinit('x^n+1), root=Mod('x,'x^n+1), power=powerbasis(K,n));
  my(cubic=100+10*root+root^2-10*root^3);
  my(twist=cubic*if(n==32,3+root^2,1));
  my(rotate=matrix(n,n,i,j,coeffs(root^j,n)[i]));
  my(mult=matrix(n,n,i,j,coeffs(twist*root^(j-1),n)[i]));
  my(change=matid(n));
  for(k=1,2*n,
    my(i=1+(5*k+2)%n, j=1+(3*k+1)%n);
    if(i!=j,change[,i]+=(-1)^k*change[,j])
  );
  my(mark=change^-1*rotate*change, gram=change~*mult~*mult*change);
  my(anchor=Col(vector(n,i,if(i<=3,i,0))));
  my(orbit=matrix(n,n,i,j,(mark^(j-1)*anchor)[i]));
  my(ideal=idealhnf(K,power*orbit^-1));
  my(conjugate=nfgaloisapply(K,1/root,ideal));
  my(weight=colpol(Col(vector(n,j,anchor~*gram*orbit[,j]))));
  my(invariant=idealmul(K,idealmul(K,ideal,conjugate),weight));
  if(invariant!=idealhnf(K,twist*subst(lift(twist),'x,1/root)),error("wrong intrinsic ideal"));
  my(stable=idealadd(K,invariant,nfgaloisapply(K,-root,invariant)));
  my(shape=extract_shape(K,idealdiv(K,invariant,stable),n,3));
  if(shape!=[10201,4000,0,-1000]~,error("wrong real cubic"));
  my(product_shape=subst(colpol(shape),'x,root+1/root));
  if(n==32,
    my(child=idealdiv(K,invariant,product_shape));
    my(columns=matrix(n,n/2,i,j,nfalgtobasis(K,root^(2*(j-1)))[i]));
    my(child_power=section(columns,child));
    my(K0=nfinit('x^(n/2)+1), eta=Mod('x,'x^(n/2)+1));
    child=idealhnf(K0,powerbasis(K0,n/2)*child_power);
    stable=idealadd(K0,child,nfgaloisapply(K0,-eta,child));
    shape=extract_shape(K0,idealdiv(K0,child,stable),n/2,1);
    if(shape!=[10,3]~,error("wrong real binomial"));
    product_shape*=subst(colpol(shape),'x,root^2+root^-2);
  );
  my(restored=gram*sum(j=0,n-1,polcoef(lift(1/product_shape),j)*mark^j));
  if(restored!=change~*change,error("wrong restored Gram"));
  my(expected=if(n==32,10,1)*10201, candidate=qfminim(gram,,1,2)[3][,1]);
  if(candidate~*gram*candidate!=expected,error("direct enumeration disagrees"));
  if(qfminim(gram,expected-1,1,2)[1]!=0,error("occupied smaller grade"));
  print("degree ",n,": recovered shapes and restored Gram; minimum ",expected);
}
check_degree(16);
check_degree(32);
