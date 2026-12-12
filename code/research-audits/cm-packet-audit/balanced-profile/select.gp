selectline(G,J)={
  my(N=matsize(G)[1],I=matid(N),n=1,K=J);
  while(K!=-I && n<=N,K=K^2;n*=2);
  if(K!=-I || J~*G*J!=G,error("invalid public mark"));
  my(U=qflllgram(G,1),R=U~*G*U);if(abs(matdet(U))!=1,error("invalid reduction"));
  my(energies=vector(N,i,R[i,i]),j=1);for(i=2,N,if(energies[i]<energies[j],j=i));
  my(best=U[,j],orbit=matrix(N,n),w=best);
  for(i=1,n,orbit[,i]=w;w=J*w);
  if(w!=-best || matrank(orbit)!=n,error("incomplete scalar orbit"));
  print("ENERGIES ",energies);print("COLUMNS ",vector(N,i,Vec(U[,i])));
  print("SELECTED ",[j,energies[j],matrank(orbit)]);print("ORBIT ",vector(n,i,Vec(orbit[,i])));
};
