\\ Run from the repository root with gp -q -f experiments/near_divisor_cycle_return.gp .
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,error(msg));
coeff(v,n)=vector(n,i,polcoef(lift(v),i-1))~;
poly(v,z)=sum(i=1,#v,v[i]*z^(i-1));
norm2(v)=v~*v;
energy(v,n)=norm2(coeff(v,n));

\\ Build the physical 2n-dimensional congruence lattice from A,t,n only.
physical(n,t,A,T)={
  my(Q=t^n+1,h=vector(2*n,j,if(j<=n,t^(j-1),A*t^(j-n-1))%Q));
  my(B=matid(2*n)); B[1,1]=Q;
  for(j=2,2*n,B[1,j]=(-h[j])%Q);
  require(abs(matdet(B))==Q && h*B%Q==0,"physical graph basis");
  my(v=ball(B~*B,T)); Set(vector(#v,i,B*v[i]));
};

histogram(words)={
  my(h=Map());for(i=1,#words,my(e=norm2(words[i]),c=0);mapisdefined(h,e,&c);mapput(h,e,c+1));
  Mat(h);
};

folded_case(n,H,K)={
  my(t=H*K,A=H*(1+t^(n/2)),eta=min(H^2,K^2/2),T=ceil(9*eta/4)-1);
  my(M=histogram(physical(n,t,A,T)),a=1+2*H^2,
     b=if(K%2,K^2+2,1+K^2/2),d=1+H^2+(K-1)^2/2);
  my(terms=if(K%2,[[0,1],[a,2*n],[b,2*n],[d,2*n],[d+K,4*n],[d+2*K,2*n]],
    [[0,1],[a,2*n],[b,2*n],[2*b,2*n*(n-1)]]),got=Map());
  for(i=1,#terms,
    my(e=terms[i][1],v=terms[i][2],c=0);
    if(e<=T,mapisdefined(got,e,&c);mapput(got,e,v+c)));
  require(M==Mat(got),"critical theta polynomial disagrees with the physical ball");
  print("balanced n=",n," H=",H," K=",K," cutoff=",T," histogram=",M);
};

\\ Recover a divisor and its top-field polynomial, before constructing any words.
chart(n,t,A,shiftLimit,coeffLimit)={
  my(Q=t^n+1,rem=lift(centerlift(Mod(A,Q))),digits=vector(n));
  for(i=1,n,digits[i]=(rem+t\2)%t-t\2;rem=(rem-digits[i])/t);
  require(rem==0,"centered digit expansion needs more than n coefficients");
  for(delta=1-shiftLimit,shiftLimit-1,
    my(h=gcd(t-delta,content(digits)),g=digits/h);
    if(h>0 && (t-delta)>0 && vecsum(abs(g))<=coeffLimit,
      return([h,(t-delta)/h,delta,g])));
  error("no small polynomial chart");
};

general_case()={
  my(n=4,z=Mod('x,'x^n+1),t=17*69-1,Q=t^n+1,A=17*(1+2*t+t^3)%Q);
  my(c=chart(n,t,A,2,4),H=c[1],K=c[2],delta=c[3],rho=poly(c[4],z),J=z-delta);
  my(S=vecsum(abs(c[4])),D=1+abs(delta),gamma=1-D*S/K-1/(H*S));
  my(T=min(1+H^2*energy(rho,n),K^2+energy(J*rho,n)),eta=min(H^2,K^2/S^2));
  my(digit_bound=floor(T/(gamma*eta)),digits=ball(matid(n),digit_bound),hits=List(),tested=0);
  my(polys=vector(#digits,k,poly(digits[k],z)),qs=vector(#digits,k,norm2(digits[k])));
  for(j=1,#digits,for(l=1,#digits,
    if(qs[j]+qs[l]<=digit_bound,
      tested++;
      my(u=polys[j],v=polys[l],y=coeff((K*u-v)/rho,n),x=coeff(H*v-J*u,n));
      if(denominator(y)==1 && norm2(x)+norm2(y)<=T,listput(hits,concat(x,y))))));
  my(p=physical(n,t,A,T));
  require(Set(Vec(hits))==p,"closed target ball and chart enumeration differ");
  print("top-field n=",n," public t=",t," chart=",c," digit_bound=",digit_bound,
        " candidate_pairs=",tested," physical_histogram=",histogram(p));
};

run()={
  folded_case(4,12,17); \\ positive Pell family, only the mixed branch wins
  folded_case(8,10,20); \\ pure branches tie
  folded_case(8,15,20); \\ second shell of the pure u branch
  general_case();
};
iferr(run(),e,print(e);quit(1));
quit;
