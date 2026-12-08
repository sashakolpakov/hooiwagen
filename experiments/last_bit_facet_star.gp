\\ From repository root: gp -q experiments/last_bit_facet_star.gp
\\ Independent check of shortest parity representatives in the FULL predecessor factor.
read("experiments/exact_gram_ball.gp");
ck(test,msg)=if(!test,error(msg));
rnd(z,b)=b+2*floor((z-b)/2+1/2);
mult(z,n)=matrix(n,n,i,j,if(i>=j,z[1+i-j],-z[1+n+i-j]));
facetcase(n)={
  my(d=n/2-1,N=64*n^2,g=N^2+d,eta=1/8,s=1024*(g+2)/eta+1);
  my(t=sqrtint(floor(s^2*(g+1/4)/(1+2*eta))),h=sqrtint(floor(t^2*(1+5*eta/2))));
  if(h^2<t^2*(1+5*eta/2),h++);if(h%2==0,h++);
  my(B=4*t^2,C=3*n,a=1);while(a<16*C*(B+2),a*=2);
  my(K=1+a^2,Delta=2*a*C+C^2,extra=4*K*n*s^2*(N+d)^2,coef=vector(n,i,if(i==1,N,if(i<=d+1,-1,0)))~);
  my(M=mult(coef,n),idx=abs(matdet(s*M))*(2*t*h)^n,Q=2);
  while(Q^(2*n)<=idx^2*(4*(1+a+C)^2*extra)^n,Q*=2);
  my(unit=vector(n,i,i==1)~,U=(s*M)^(-1),H=mult(vector(n,i,rnd(Q*U[i,1],i==1)+a*(i==1)),n));
  my(E=H-a*matid(n)-Q*U,G=matconcat([matid(n),matrix(n,n);H,Q/2*matid(n)]));
  my(X=matconcat([s*M; (a*matid(n)+E)*(s*M)]),Icoords=G^(-1)*X);
  ck(denominator(Icoords)==1,"line points absent");
  my(targets=Map(),mx=0);
  for(mask=1,2^(n/2)-1,
     my(v=vector(n,i,bittest(mask,i-1))~,f=X*v,k=Vec((Icoords*v)%2));
     ck(!mapisdefined(targets,k),"expected distinct parity classes");
     mapput(targets,k,[f~*f,f,mask]);mx=max(mx,f~*f));
  my(xs=ball(G~*G,mx),counts=Map(),norms=Map());
  for(j=1,#xs,
    my(key=Vec(xs[j]%2),rec);
    if(mapisdefined(targets,key,&rec),
      my(word=G*xs[j],grade=word~*word);
      if(grade<=rec[1],ck(word==rec[2] || word==-rec[2],"not uniquely minimized up to sign");my(cnt=0);mapisdefined(counts,key,&cnt);mapput(counts,key,1+cnt))));
  ck(#counts==#targets,"missing parity classes");
  foreach(Vec(counts),key,ck(mapget(counts,key)==2,"wrong number of winners"));
  my(anchorE=rnd(Q/(2*t),1)-Q/(2*t),hE=rnd(Q/h,1)-Q/h);
  my(b=t^2*(1+(a+anchorE)^2),hinc=h^2*(1+(a+hE)^2));
  my(cheap=select(z->my(q=(G*z)~*(G*z));q>0 && q<=(1+2*eta)*b,xs));
  ck(#cheap==2*n,"unexpected first-track challenger count");
  ck((1+eta)*b<vecmin(vector(#cheap,j,(G*cheap[j])~*(G*cheap[j]))) && (1+2*eta)*b<hinc,"guard failed");
  print("n=",n," Qbits=",logint(Q,2)+1," saturated-line signed facet pairs=",#targets," full first-graph words priced=",#xs," challenger words=",#cheap);
};
facetcase(8);
quit;
