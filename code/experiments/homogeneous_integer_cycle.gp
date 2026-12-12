\\ gp -q -f -s 256000000 experiments/homogeneous_integer_cycle.gp
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,error(msg));
q(x)=x~*x;
ceilroot(x)={my(k=sqrtint(floor(x)));if(k^2<x,k+1,k)};
center(x,m)=(x+m\2)%m-m\2;

\\ The two local integer lifts are (x,y), with x+h*y=z.
price(z,h)={
  my(m=1+h^2,s=center(h*z,m),x=(z+h*s)/m,y=(h*z-s)/m);
  require(denominator(x)==1 && denominator(y)==1 && x+h*y==z,"local lift");
  [x^2+y^2,x,y];
};
operator(U,z,n)={
  my(r=matsize(U)[1]);matrix(r*n,r*n,i,j,
    polcoef(lift(U[1+(i-1)\n,1+(j-1)\n]*z^((j-1)%n)),(i-1)%n));
};
physical(n,t,w)={
  my(Q=t^n+1,N=n*#w,D=matid(N),row=vector(N,j,(w[1+(j-1)\n]*t^((j-1)%n))%Q));
  require(row[1]==1,"unit pivot");
  D[1,1]=Q;
  for(j=2,N,D[1,j]=center(-row[j],Q));
  require(abs(matdet(D))==Q && row*D%Q==0,"congruence basis");D;
};
pack(y,w,n)=vector(n,j,sum(i=1,#w,w[i]*y[(i-1)*n+j]))~;
cycle(z,t,n)={
  my(xi=Mod(x,x^n+1),u=Vecrev(lift(Mod(Polrev(Vec(z)),x^n+1)/(t-xi)),n)~);
  require(denominator(u)==1,"nonintegral cycle state");
  require(z==vector(n,j,t*u[j]-if(j==1,-u[n],u[j-1]))~,"negacyclic recurrence");u;
};
\\ On separated rows every local lift through cap is unique by descending
\\ rounding. Distinct arbitrary lifts outside the cutoff may still exist.
unpack(z,w)={
  my(digits=vector(#w),s=z);
  forstep(i=#w,1,-1,digits[i]=round(s/w[i]);s-=digits[i]*w[i]);
  require(s==0,"packed remainder");digits;
};
test_reduction(n,U,B)={
  my(r=matsize(U)[1],m=r*n,xi=Mod(x,x^n+1),A=operator(U,xi,n),d=denominator(A));
  my(C=m,a=16*C*(B+2),K=1+a^2,T=K*(B+1/2),W=(1+a+C)*ceilroot(T));
  my(radix=2*d*W+1,c=vector(r,i,radix^(i-1)),V=d*W*vecsum(c));
  \\ Odd t divisible by the odd d, so Q is demonstrably composite.
  require(d%2==1,"odd denominator fixture");
  my(t=d*(2*(V\(2*d))+1));if(t<=V,t+=2*d);
  my(Q=t^n+1);
  require(t>V && t%d==0 && Q>2 && Q%2==0 && gcd(Q,d)==1,"composite modulus");
  my(H=matrix(r,r,i,j,a*(i==j)+sum(l=0,n-1,round(Q*polcoef(lift(U[i,j]),l))*xi^l)));
  my(F=operator(H,xi,n)-Q*A);
  my(slopes=concat(c,vector(r,j,-sum(i=1,r,c[i]*subst(lift(H[i,j]),x,t)))));
  my(w=vector(2*r),D=2*ceilroot(T));w[1]=1;
  for(i=2,2*r,my(lo=D*sum(j=1,i-1,w[j])+1);w[i]=lo+(slopes[i]-lo)%Q);
  my(source=Set(select(y->denominator(A*y)==1,ball(matid(m),B))));
  my(lifts=Set(vector(#source,j,concat(F*source[j],source[j]))));
  my(L=physical(n,t,w),raw=ball(L~*L,ceil(T)-1));
  my(target=Set(vector(#raw,j,L*raw[j])));
  require(lifts==target,"independent source and physical target balls");
  my(states=List(),loc=0,largest=0);
  for(i=1,#target,
    my(y=target[i],z=pack(y,w,n),u=cycle(z,t,n));
    require((z==0)==(y==0),"packed zero fiber");
    for(j=1,n,my(v=unpack(z[j],w),expected=vector(2*r,i,y[(i-1)*n+j]));
      require(v==expected,"decoded separated local digits");
      if(r==1,require(price(z[j],w[2])==[v*v~,v[1],v[2]],"centered price")));
    listput(states,u);loc+=n;largest=max(largest,vecmax(abs(u))));
  require(#Set(Vec(states))==#source,"distinct cycles");
  my(seed=select(z->z!=0,source),pts=select(z->z!=0,target));
  my(ms=vecmin(vector(#seed,i,q(seed[i]))),mt=vecmin(vector(#pts,i,q(pts[i]))));
  require(round(mt/K)==ms,"recovered optimum");
  for(i=1,#pts,if(q(pts[i])==mt,require(q(pts[i][m+1..2*m])==ms,"minimizer")));
  print("reduction n=",n," r=",r," d=",d," t=",t," composite Q bits=",logint(Q,2)+1,
        " largest weight bits=",logint(w[#w],2)+1," ball incl zero=",#target,
        " max state bits=",logint(largest,2)+1," local sites=",loc," source minimum=",ms," target minimum=",mt);
};

\\ Enumerate initial states and perform an integer min-plus DP for the actual
\\ signed cycle. A flag requires nonzero physical u. Only small-state fixtures
\\ use this routine. Cyclic=true intentionally removes the negative seam.
cycle_dp(n,t,h,cap,cyclic=0)={
  my(R=sqrtint((1+h^2)*cap)\(t-1),k=2*R+1,inf=cap+1,best=inf);
  my(prices=matrix(k,k,i,j,price(t*(j-R-1)-(i-R-1),h)[1]));
  for(initial=1,k,
    my(costs=matrix(k,2,i,j,inf));costs[initial,1]=0;
    for(site=1,n,
      my(least=matrix(k,2,i,j,inf));
      for(i=1,k,for(flag=1,2,if(costs[i,flag]==inf,next);
        for(j=1,k,
          my(f=if(j==R+1,flag,2),s=costs[i,flag]+prices[i,j]);
          if(s<least[j,f],least[j,f]=s))));
      costs=least);
    best=min(best,costs[if(cyclic,initial,k+1-initial),2]));
  [best,R];
};
control(n,t,h)={
  my(Q=t^n+1,cap=price(t,h)[1]+price(1,h)[1],w=[1,h]);
  my(L=physical(n,t,w),raw=ball(L~*L,cap),pts=vector(#raw,i,L*raw[i]));
  my(valid=select(y->pack(y,w,n)!=0,pts),mu=vecmin(vector(#valid,i,q(valid[i]))));
  my(dp=cycle_dp(n,t,h,cap),other=cycle_dp(n,t,h,cap,1));
  require(dp[1]==mu,"small-state DP vs direct physical Gram");
  my(limit=(t+1)*dp[2],ties=0);
  for(z=-limit,limit,
    my(val=price(z,h),best=vecmin(vector(2*abs(z)+1,i,
      my(b=i-abs(z)-1);(z-h*b)^2+b^2)));
    require(best==val[1],"centered formula vs independent local enumeration");
    ties+=(sum(b=-abs(z),abs(z),(z-h*b)^2+b^2==best)>1));
  if(h==-3,require(ties>0,"expected tied local prices"));
  my(minima=select(y->q(y)==mu,valid),U=Set(vector(#minima,i,cycle(pack(minima[i],w,n),t,n))));
  for(i=1,#U,my(u=U[i]);require(sum(j=1,n,price(t*u[j]-if(j==1,-u[n],u[j-1]),h)[1])==mu,"local prices at optimum"));
  if(n==2 && t==3 && h==1,require(other[1]<mu,"unsigned seam should disagree"));
  print("cycle n=",n," t=",t," h=",h," Q=",Q," state radius=",dp[2]," minimum=",mu,
        " distinct minimizing cycles=",#U," tied local prices=",ties," unsigned-seam control=",other[1]);
};
growing_family(n,k,full_ball)={
  my(h=2*k,t=2*k^2+1,cap=k^2+2,dp=cycle_dp(n,t,h,cap));
  require(dp==[cap,1],"three-state recursion at growing height");
  require(price(t,h)==[k^2+1,1,k] && price(-1,h)==[1,-1,0],"unique local lifts");
  if(full_ball,
    my(L=physical(n,t,[1,h]),raw=ball(L~*L,cap),pts=Set(vector(#raw,i,L*raw[i])));
    my(expected=List());listput(expected,vector(2*n,i,0)~);
    for(j=1,n,forstep(e=-1,1,2,
      my(u=vector(n,i,e*(i==j))~,v=vector(n,i,if(i==1,-u[n],u[i-1]))~);
      listput(expected,concat(u-v,k*u))));
    require(pts==Set(Vec(expected)),"complete physical shell at growing height"));
  print("growing family n=",n," k bits=",logint(k,2)+1," minimum bits=",logint(cap,2)+1,
        " state radius=",dp[2]," direct physical ball=",full_ball);
};
run()={
  my(z=Mod(x,x^4+1));test_reduction(4,Mat(1/(2-z)),8);
  z=Mod(x,x^2+1);test_reduction(2,[1/(2+z),z/(2+z);(1+z)/(3+2*z),1/(3+2*z)],12);
  control(2,3,1);control(4,3,10);control(4,5,-3);
  growing_family(4,2,1);growing_family(8,5,1);growing_family(128,2^256,0);
};
iferr(run(),err,print(err);quit(1));
quit;
