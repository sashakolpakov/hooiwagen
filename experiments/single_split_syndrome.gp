\\ Run with gp -q -f experiments/single_split_syndrome.gp .
\\ The source box and the target lattice ball are enumerated independently.
\\ All exclusions in the target ball use rational squares and integer roots.

check(ok, message) = if(!ok, error(message));

coefficient_matrix(U,z,n) = {
  my(r=matsize(U)[1]);
  matrix(r*n,r*n,i,j,
    polcoef(lift(U[ceil(i/n),ceil(j/n)]*z^((j-1)%n)),(i-1)%n));
};

box_source(U, cap) = {
  my(m=matsize(U)[2], bound=sqrtint(cap), words=List());
  forvec(row=vector(m,i,[-bound,bound]),
    my(v=row~);
    if(v!=0 && row*v<=cap && denominator(U*v)==1, listput(words,v)));
  Set(Vec(words));
};

\\ qfgaussred writes x'Gx as sum_k D_kk (x_k+sum_{j>k}D_kj x_j)^2.
visit_ball(k, slack, D, x, basis) = {
  if(k==0, if(x!=0,listput(ball_words,basis*x));return());
  my(offset=sum(j=k+1,#x,D[k,j]*x[j]), a=numerator(offset));
  my(b=denominator(offset), radius=sqrtint(floor(slack*b^2/D[k,k])));
  for(v=ceil((-radius-a)/b),floor((radius-a)/b),
    x[k]=v; visit_ball(k-1,slack-D[k,k]*(v+offset)^2,D,x,basis));
};

target_ball(basis, cap) = {
  local(ball_words=List());
  my(V=qflll(basis), m=matsize(basis)[1]);
  check(abs(matdet(V))==1,"LLL did not return a unimodular basis change");
  my(reduced=basis*V, D=qfgaussred(reduced~*reduced));
  visit_ball(m,cap,D,vector(m)~,reduced); Set(Vec(ball_words));
};

minimum_shell(words) = {
  my(mu=vecmin(vector(#words,i,words[i]~*words[i])));
  [mu,select(v->v~*v==mu,words)];
};

fixture(name, n, U, source_index, B) = {
  my(r=matsize(U)[1], m=r*n, z=Mod('x,'x^n+1));
  my(coef=coefficient_matrix(U,z,n), d=denominator(coef));
  my(ker=matkerint(matconcat([d*coef,-d*matid(m)])));
  check(abs(matdet(matrix(m,m,i,j,ker[i,j])))==source_index,"source index");
  my(C=m,a=16*C*(B+2),scale=1+a^2,cap=scale*(B+1/2));
  my(W=(1+a+C)*(sqrtint(floor(cap))+1), radix=2*d*W+1);
  my(t=vector(r,i,radix^(i-1)), V=d*W*vecsum(t));
  my(start=2^(logint(max(max(d,V^n),2^(4*n)),2)+1));
  my(p=1+2*n*ceil(start/(2*n)));
  while(!isprime(p),p+=2*n);
  my(g=1, omega=Mod(1,p));
  while(omega^n!=-1,g++; omega=Mod(g,p)^((p-1)/(2*n)));
  my(H=matrix(r,r,i,j,a*(i==j)+sum(k=0,n-1,
    round(p*polcoef(lift(U[i,j]),k))*z^k)));
  my(lift_map=coefficient_matrix(H,z,n)-p*coef);
  my(lanes=concat(vector(r,j,-sum(i=1,r,t[i]*subst(lift(H[i,j]),'x,omega))),t));
  my(row=vector(2*m,j,lift(Mod(lanes[ceil(j/n)],p)*omega^((j-1)%n))));
  my(pivot=m+1,basis=matid(2*m));
  check(row[pivot]==1,"syndrome pivot");
  for(j=1,2*m,basis[pivot,j]=if(j==pivot,p,(-row[j])%p));
  check(abs(matdet(basis))==p && row*basis%p==0,"index and check");
  my(source=box_source(coef,B), target=target_ball(basis,ceil(cap)-1));
  check(#source>0,"infeasible stated incumbent");
  my(lifts=Set(vector(#source,i,concat(source[i],lift_map*source[i]))));
  check(lifts==target,"complete signed low balls differ");
  my(s=minimum_shell(source), gmin=minimum_shell(target));
  my(projected=Set(vector(#gmin[2],i,vector(m,j,gmin[2][i][j])~)));
  check(setminus(projected,Set(s[2]))==[],"minimizer projection");
  check(floor(gmin[1]/scale+1/2)==s[1],"recovered value");
  print(name,"  n=",n," rank=",r," source_index=",source_index," d=",d);
  print("  p=",p," (",logint(p,2)+1," bits), omega=",lift(omega));
  print("  B=",B," complete nonzero source/target ball=",#source,"/",#target);
  print("  source min=",s[1]," (",#s[2]," words), target min=",gmin[1],
        " (",#gmin[2]," words), decoded min=",floor(gmin[1]/scale+1/2));
};

run() = {
  my(z=Mod('x,'x^2+1));
  fixture("two mixed Gaussian checks",2,
    [1/(2+z),z/(2+z);(1+z)/(3+2*z),1/(3+2*z)],65,12);
  fixture("equal input minima",2,[1/(2+z),0;0,2/(2+z)],25,6);
  z=Mod('x,'x^4+1);
  fixture("native degree-four prime",4,Mat(1/(2-z)),17,8);
};

iferr(run(), err, print(err); quit(1));
quit;
