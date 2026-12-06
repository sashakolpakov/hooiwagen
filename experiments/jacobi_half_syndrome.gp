\\ Run from the repository root with gp -q -f experiments/jacobi_half_syndrome.gp
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
col(a)=Vecrev(lift(a),n)~;

setup(degree,prime)={
  n=degree;p=prime;z=Mod('x,'x^n+1);
  my(g=znprimroot(p));root_=lift(g^((p-1)/(2*n)));
  check(isprime(p) && Mod(root_,p)^n==-1,"check prime and root");
  my(characters=vector(p),t=Mod(1,p));
  for(i=0,p-2,characters[lift(t)+1]=z^i;t*=g);
  jac=sum(t=0,p-1,characters[t+1]*characters[lift(Mod(1-t,p))+1]);
  action=matrix(n,n,i,j,col(jac*z^(j-1))[i]);
  invol_=matdiagonal(vector(n,j,(-1)^(j-1)));
  check(action~*action==p*matid(n),"Jacobi similarity");
};

kernel(k)={
  my(f=lift(prod(j=1,k,'x-Mod(root_,p)^(2*j-1))),B=matid(n));
  for(i=1,k,B[i,i]=p);
  for(j=k+1,n,B[,j]=col(Mod(f*'x^(j-1-k),'x^n+1)));
  check(abs(matdet(B))==p^k,"syndrome index");mathnf(B);
};

same(A,B)={my(u=A^-1*B);denominator(u)==1 && abs(matdet(u))==1};
shell(base,cap)={
  my(pts=ball(base~*base,cap),cost=cap,count=0);
  for(i=1,#pts,if(pts[i]!=0,my(v=base*pts[i],e=v~*v);
    if(e<cost,cost=e;count=0);if(e==cost,count++)));
  check(count>0,"ball returned no nonzero vector");[cost,count];
};

small()={
  setup(8,17);my(m=n/2,base=kernel(1),low=kernel(m-1),half=kernel(m),high=kernel(m+1));
  check(same(action,half),"middle ideal");
  check(same(action*invol_*base,high),"upper window ideal");
  check(same(action*invol_*(base~)^-1,low),"lower window dual");
  my(upper=shell(base,3),dual=shell((base~)^-1,1));
  my(a=shell(low,p*dual[1]),b=shell(half,p),c=shell(high,p*upper[1]));
  check(a==[p*dual[1],dual[2]] && b==[p,2*n] && c==[p*upper[1],upper[2]],"three independent parent minima");
  print("degree=",n," prime=",p," k=3,4,5 minima=",[a[1],b[1],c[1]],
        " minimizer_counts=",[a[2],b[2],c[2]]);
};

large()={
  setup(64,257);my(s=3,k=n/2+s,base=kernel(s),high=kernel(k));
  check(same(action,kernel(n/2)) && same(action*invol_*base,high),"large similarity");
  \\ The published fixture uses root 9. Transport its sparse word if the
  \\ primitive-root choice in this PARI version yields a different root_.
  my(power=0);
  forstep(t=1,2*n-1,2,if(Mod(root_,p)^t==9,power=t;break));
  check(power!=0,"root transport");
  my(f=-1-'x-'x^3-'x^12+'x^39+'x^50-'x^59,v=col(subst(f,'x,z^power)));
  my(w=action*invol_*v);
  check(denominator(base^-1*v)==1 && v~*v==2*s+1,"short native certificate");
  my(F=Mod(1,p),H=0,root=Mod(root_,p),recovered=vector(n)~);
  for(i=1,n,if(v[i],F*=1-'t/root^(2*(i-1))));
  check(issquare((1-F)/'t,&H),"equality locator square");
  for(i=1,n,if(v[i],
    my(value=-1/subst(H,'t,root^(2*(i-1))));
    recovered[i]=centerlift(value/root^(i-1))));
  check(recovered==v || recovered==-v,"sign reconstruction");
  check(denominator(high^-1*w)==1 && w~*w==p*(2*s+1),"lifted minimum");
  print("degree=",n," prime=",p," checks=",k," squared_minimum=",w~*w,
        " determinant_ratio=",(2*s+1)/p^(2.*s/n));
};

iferr(small();large(), err, print(err);quit(1));
quit;
