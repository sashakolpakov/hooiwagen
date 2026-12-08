\\ gp -q -f -s 256000000 experiments/full_field_balanced_svp.gp
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,error(msg));
sq(v)=v~*v;
centered(a,m)=(a+m\2)%m-m\2;
recover_digits(n,t,A)={
  my(Q=t^n+1,s=centered(A,Q),c=vector(n));
  for(j=1,n,c[j]=centered(s,t);s=(s-c[j])/t);
  require(denominator(s)==1,"integral digit extraction");c[1]-=s;c~;
};
gauss_shortest(D,A)={
  my(u=[1,centered(A,D)]~,v=[0,D]~);
  while(1,
    if(sq(u)>sq(v),my(z=u);u=v;v=z);
    if(2*abs(u~*v)<=sq(u),break);
    v-=round((u~*v)/sq(u))*u);u;
};
fixture(n,H,k,check_full)={
  my(l=n\2,t=H^k-H,m=t^l,Q=m^2+1,A=(H^k*(1+m))%Q,r=Mod(x,x^n+1));
  my(f=Mod(Polrev(Vec(recover_digits(n,t,A))),x^n+1),want=(H+r)*(1+r^l));
  require(f==want,"blind centered expansion");
  my(M=2*H^2+3,U=1+2*(H+1)^2,L=1+2*(H-1)^2);
  require(U*M<(t-1)^2 && 2*L>M,"residual and coefficient energy gaps");
  my(ab=[m/H^k,m-1],best=sq(ab~),low=Q^2,prim=0);
  require(gcd(ab[1],ab[2])==1 && (A*ab[1]-ab[2])%Q==0,"explicit primitive representative");
  for(j=0,n-1,
    my(v=gauss_shortest(Q,(A*t^j)%Q));
    low=min(low,sq(v));
    if(gcd(v[1],v[2])==1,best=min(best,sq(v));prim++));
  require(16*low>=Q-1 && best<=2*(Q-1),"all rotation minima balanced");
  if(check_full,
    my(B=matid(2*n));B[1,1]=Q;
    for(j=2,2*n,B[1,j]=centered(-t^((j-1)%n)*if(j<=n,1,A),Q));
    require(matdet(B)==Q,"kernel index");
    my(raw=ball(B~*B,M),got=Set(vector(#raw,j,B*raw[j])));
    my(pos=vector(n,j,concat(Vecrev(lift(-f*r^(j-1)),n)~,Vecrev(lift(r^(j-1)),n)~)));
    require(Set(concat(concat(pos,-pos),[vector(2*n)~]))==got,"full physical ellipsoid differs");
    require(pos[1]~*pos[2]==2*H,"nonorthogonal shortest directions"));
  print("n=",n," H=",H," k=",k," base bits=",logint(t,2)+1," Q bits=",logint(Q,2)+1,
        " mu=",M," signed minima=",2*n," all-rotation min squared/Q=",round(10000*low/Q),"/10000",
        " primitive shortest at ",prim," rotations; full Gram enumerated=",check_full);
};
{
  fixture(8,4,3,1);
  fixture(16,4,4,1);
  fixture(64,8,16,0);
}
quit;
