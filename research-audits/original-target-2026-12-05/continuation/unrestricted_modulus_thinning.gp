\\ Run gp -q -f research-audits/original-target-2026-12-05/continuation/unrestricted_modulus_thinning.gp
default(parisizemax,512000000);
replay(n,m,mask)={
  my(k=ceil(16*(n+m)/m)*m, q=2^logint(4*(k+n+m)^2,2)*2, id=matid(n));
  my(j=matrix(n,n,i,t,if(i==t+1,1,if(i==1&&t==n,-1,0))));
  my(b=vector(n,i,bittest(mask,i-1))~, g=k*id+sum(i=1,n,b[i]*j^(i-1)), f=g+m*id);
  my(h=lift(Mod(1,q)*(f*g^-1)), basis=matconcat([id,0*id;h,q*id]), gg=basis~*basis);
  my(red=qflllgram(gg), reduced=red~*gg*red, sh=qfminim(reduced), first=g[,1], second=f[,1]);
  my(mu=first~*first+second~*second, got=Set(vector(matsize(sh[3])[2],i,basis*red*sh[3][,i])));
  my(axis=concat(first,second), rot=matconcat([j,0*id;0*id,j]), predicted=Set(vector(2*n,i,rot^(i-1)*axis)));
  if(#got!=n||sh[1]!=2*n||sh[2]!=mu||setminus(got,predicted)!=[],error("parent shell"));
  if(lift(Mod(1,m)*(h-id))!=0*id,error("child slope"));
  if(centerlift(Mod(1,q/m)*((h-id)/m)^-1)!=g,error("adaptive inverse"));
  print("n=",n," M=",m," Q=",q," mask=",mask," parent energy=",mu," shell=",sh[1]," child minimum=2; target class energy=",2*vecsum(b));
}
replay(8,2,7);
replay(8,2,37);
replay(8,4,73);
quit
