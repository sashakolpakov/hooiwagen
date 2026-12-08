\\ Classical finite graph acquisition. Run from the repository root.
\\ gp -q -f -s 256M experiments/hidden_ideal_metric_graph.gp
check(test,reason)=if(!test,error(reason));
signed_shift(n)=matconcat([matid(n)[,2..n],-matid(n)[,1]]);
lag_sign(j)={while(!(j%2),j=j/2);if(j%4==1,-1,1)};
\\ LLL proposes a graph. Its exact subdeterminant certifies the line.
acquire(g,jmat)={
  my(n=matsize(g)[1],jdual=(jmat~)^-1,rho=99/100);
  my(proxy=2^(logint(matdet(g),2)\n),id=matid(n),ginv=g^-1,seen=0);
  for(k=4,24,
    my(scale=k*proxy/16,pair=matconcat([g/scale,-rho*id;-rho*id,scale*ginv]));
    my(red=qflllgram(pair));
    for(col=1,2*n,
      my(v=red[,col],u=v[1..n],w=v[n+1..2*n]);
      if(u==0*u,next);
      my(top=matrix(n,n),bottom=matrix(n,n));
      for(t=1,n,top[,t]=u;bottom[,t]=w;u=jmat*u;w=jdual*w);
      my(slope=bottom/top);seen++;
      if(denominator(slope)!=1 || slope!=slope~,next);
      my(cg=g/scale-2*rho*slope+scale*slope*ginv*slope);
      if(matdet(cg)^2>=(1-rho^2)^n,next);
      if(qfsign(slope)!=[n,0] || matdet(slope)>=(2^n),next);
      return([slope,scale,seen])));
  error("LLL proposal exhausted");
};

make_case(n,p,root,signum,den)={
  my(j0=signed_shift(n),id=matid(n),h=den*n*id);
  for(i=1,n/2-1,my(pow=j0^i);h+=signum*lag_sign(i)*(pow+pow~));
  my(basis=matid(n));basis[1,1]=p;
  for(i=2,n,basis[1,i]=-lift(Mod(root,p)^(i-1)));
  my(scramble=matid(n));
  for(i=1,3*n,my(k=1+(i-1)%n,l=1+(3*i+7)%n);if(k!=l,scramble[,k]+=(1+i%3)*(-1)^i*scramble[,l]));
  basis=basis*scramble;
  my(g=basis~*h*basis,jmat=basis^-1*j0*basis);
  check(denominator(jmat)==1 && jmat~*g*jmat==g,"marked input");
  my(found=acquire(g,jmat),canonical=found[1]);
  check(canonical==basis~*basis,"canonical graph recovered incorrectly");
  check(canonical^-1*g==basis^-1*h*basis,"hidden operator mismatch");
  print("n=",n,"  p=",p,"  sign=",signum,"  graph proposals=",found[3],"  scale=",found[2],"  index=",sqrtint(matdet(canonical)));
};
make_case(32,7489,14,1,1000);
make_case(32,7489,14,-1,1000);
