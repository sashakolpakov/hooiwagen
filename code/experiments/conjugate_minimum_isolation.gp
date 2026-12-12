\\ Both source equations are evaluated at the same split rational prime.
\\ Run: gp -q -f experiments/conjugate_minimum_isolation.gp
read("experiments/exact_gram_ball.gp");
ensure(test, msg)=if(!test,error(msg));
basedata()={
  my(n=16,p=2017,w=Mod(500,p),z=Mod(x,x^n+1));
  ensure(isprime(p) && w^16==-1,"source place");
  my(H=matrix(2,n,i,j,w^(if(i==1,1,-1)*(j-1))),B=matid(n));
  B[1,1]=p;B[2,2]=p;
  for(j=3,n,my(v=lift(-H[,1..2]^-1*H[,j]));B[1,j]=v[1];B[2,j]=v[2]);
  ensure(matdet(B)==p^2 && H*B==matrix(2,n),"full kernel");
  my(f=2*x-x^4+x^7+2*x^8+x^10+x^11-x^12-x^13,
     a=subst(f,x,z),b=subst(f,x,z^-1),gamma=a/b);
  my(raw=ball(B~*B,14),physical=Set(vector(#raw,j,B*raw[j])));
  my(orb1=Set(vector(2*n,j,Vecrev(lift(a*z^(j-1)),n)~)),
     orb2=Set(vector(2*n,j,Vecrev(lift(b*z^(j-1)),n)~)));
  ensure(#orb1==2*n && #orb2==2*n && #setintersect(orb1,orb2)==0,"disjoint orbits");
  ensure(physical==setunion([vector(n)~],setunion(orb1,orb2)),"entire closed ball");
  ensure(orb1[1]~*orb1[1]==14 && orb2[1]~*orb2[1]==14,"energies");
  ensure(gamma*subst(lift(gamma),x,z^-1)==1,"unitary ratio");
  ensure(norm(a)==2*97*p^2 && denominator(Vec(lift(gamma)))==97 && denominator(Vec(lift(1/gamma)))==97,"two directions and their exceptional prime");
  my(v=Mod(52,97)); ensure(v^16==-1 && subst(f,x,v)==0 && subst(f,x,v^-1)==81,"distinguishing place");
  my(good=select(c->subst(Polrev(c),x,v)==0,physical));
  ensure(good==setunion([vector(n)~],orb1),"one homogeneous restriction leaves just the f orbit");
  my(no=select(c->subst(Polrev(c),x,v^-1)==0,good));
  ensure(no==[vector(n)~],"additional conjugate restriction has an empty ball");
  ensure(norm(a)/matdet(B)==194,"downstairs ideal for full line isolation");
  ensure(poldegree(minpoly(gamma))==16,"full conductor of phase");
  print("base n=16: ",#physical," words through grade 14; two disjoint orbits of ",2*n,"; degree of f/bar(f)=",poldegree(minpoly(gamma)),"; phase denominator 97");
  for(j=0,6,my(e=2^j);ensure(znorder(Mod(97,32*e))==e,"residue degree");
    print("degree ",16*e,": residue degree ",e,", binary digits of exact isolating index ",logint(97^e,2)+1))
};
basedata();
quit;
