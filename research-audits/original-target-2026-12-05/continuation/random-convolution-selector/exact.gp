checkcase(filters)={
  my(n=#filters[1],G=0*matid(n));
  for(i=1,#filters,my(v=filters[i],M=matrix(n,n,b,j,if(b>=j,v[b-j+1],-v[n+b-j+1])));G+=M~*M);
  if(qfsign(G)!=[n,0],error("nonpositive Gram"));
  my(D=G^-1,t=G[1,1],d=D[1,1],c=vecmax(vector(n-1,j,abs(D[1,j+1]))),f=vecmax(vector(n-1,j,abs(G[1,j+1]))));
  my(B=0,status="tc_ge_1");
  if(t*c<1,B=t*(d-c)/(1-t*c);status=if(B<2,"pass_cap_2",if(B>=3,"cap_ge_3",if(2*(t-f)>t,"pass_pair_check","pair_check_failed"))));
  my(pts=ball(G,t),nz=select(w->w!=0*w,pts),en=apply(w->w~*G*w,nz),mu=vecmin(en),shell=Set(select(w->w~*G*w==mu,nz)));
  my(E=matid(n),axes=Set(concat(vector(n,i,E[,i]),vector(n,i,-E[,i]))),yes=shell==axes);
  if((status=="pass_cap_2" || status=="pass_pair_check") && !yes,error("incorrect exact certificate"));
  print([status,apply(x->[numerator(x),denominator(x)],[t*c,B,f/t,t*d,mu/t]),#pts,#shell,yes]);
};
