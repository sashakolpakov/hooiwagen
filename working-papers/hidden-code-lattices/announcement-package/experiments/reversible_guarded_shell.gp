\\ Run from the repository root: gp -q -f -s 256000000 experiments/reversible_guarded_shell.gp
\\ The lower shells are enumerated exactly. The parent-shell certificate uses
\\ the support bound and guard runs, and checks a lifted word at every check.
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));

\\ h monic modulo p: p times the first d monomials and shifts of h
\\ give an integral basis of the kernel of all d distinct evaluations.
check_basis(m,p,roots)={
  my(d=#roots,h=lift(prod(j=1,d,'y-Mod(roots[j],p))),B=matrix(m,m));
  for(j=1,d,B[j,j]=p);
  for(j=d+1,m,B[,j]=Vecrev('y^(j-d-1)*h,m)~);
  check(abs(matdet(B))==p^d,"index of lower check ideal");
  for(i=1,d,
    my(row=vector(m,j,Mod(roots[i],p)^(j-1)));
    check(row*B==0*row,"basis satisfies lower checks"));
  B;
};

shell(B)={
  my(U=qflll(B),reduced=B*U,G=reduced~*reduced);
  check(abs(matdet(U))==1,"unimodular reduction");
  my(answer=qfminim(G,,1,2),v=reduced*answer[3][,1],cap=v~*v);
  my(words=select(x->x!=0,ball(G,cap)),costs=vector(#words,i,words[i]~*G*words[i]));
  my(mu=vecmin(costs),best=select(x->x~*G*x==mu,words));
  check(mu==cap,"exact enumeration agrees with integer cost of qfminim witness");
  [mu,#best,reduced*best[1]];
};

\\ Both members of each selected top reciprocal pair are checks. Rank the
\\ unforced positions by an invertible affine map so the rest are spread.
selected_sites(e,T,tag)={
  my(rest=e-T,step=2*tag+9,start=3*tag+5);
  while(gcd(step,rest)!=1,step++);
  my(sites=Set(concat(vector(T,i,i-1),
                      vector(e/2-T,i,T+((step*(i-1)+start)%rest)))));
  check(#sites==e/2 && setminus(Set(vector(T,i,i-1)),sites)==[],"balanced run");
  sites;
};

run(n,m,full_pairs,variable_pairs)={
  my(p=65537,e=n/m,k=2*#full_pairs,b=#variable_pairs);
  check(isprime(p) && (p-1)%(2*n)==0 && k==m/2-b,"parameters");
  my(w=Mod(3,p)^((p-1)/(2*n)),beta=w^e);
  check(w^n==-1 && beta^m==-1,"full and lower primitive roots");
  my(old=Set(concat(full_pairs,vector(#full_pairs,i,2*m-full_pairs[i]))));
  my(added=Set(concat(variable_pairs,vector(b,i,2*m-variable_pairs[i]))));
  my(both=setunion(old,added));
  check(#old==k && #both==k+2*b,"distinct reciprocal pairs");
  my(d0=shell(check_basis(m,p,vector(k,i,lift(beta^old[i])))));
  my(d=shell(check_basis(m,p,vector(#both,i,lift(beta^both[i])))));
  my(T=d[1]\d0[1]);
  print("n=",n," m=",m," e=",e," p=",p," k=",k," b=",b,
        " omega=",lift(w)," beta=",lift(beta));
  print("mu0=",d0[1]," #min(D0)=",d0[2]," E=",d[1]," #min(D)=",d[2],
        " T=",T," run capacity=",e/2);
  check(T>0 && T<=e/2,"guard fits the balanced fiber");
  my(checks=List());
  for(j=1,#old,for(i=0,e-1,listput(checks,old[j]+2*m*i)));
  for(j=1,b,
    my(sites=selected_sites(e,T,j));
    for(i=1,#sites,
      my(u=variable_pairs[j]+2*m*sites[i]);
      listput(checks,u);listput(checks,2*n-u)));
  checks=Set(Vec(checks));
  check(#checks==n/2 && Set(vector(#checks,i,2*n-checks[i]))==checks,"half-rate and reversible");
  my(v=d[3],word=Polrev(v,'y),offset=e-1,nonzero=select(i->v[i]!=0,vector(m,i,i)));
  check(v~*v==d[1] && offset+e*(m-1)<n,"lift length and degree");
  for(j=1,#checks,
    my(r=w^checks[j]);
    check(sum(i=1,#nonzero,v[nonzero[i]]*r^(offset+e*(nonzero[i]-1)))==0,
          "direct evaluation of lifted physical word"));
  my(free=binomial(e-T,e/2-T)^b);
  print("complete_exponents=",old," variable_pair_representatives=",variable_pairs);
  print("witness=X^",offset," f(X^",e,"), f=",word);
  print("whole-parent minima=",e*d[2]," #original checks tested=",#checks,
        " E/p=",d[1]/p," completions=binom(",e-T,",",e/2-T,")^",b,
        " floor(log2(completions))=",logint(free,2));
};

run(8192,32,[1,5,9,15,17,21,27],[3,13]);
run(32768,16,[1,5,11],[3,13]);
quit;
