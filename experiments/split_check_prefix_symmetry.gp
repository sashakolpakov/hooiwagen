\\ Run from the repo root: gp -q experiments/split_check_prefix_symmetry.gp
\\ The certificate uses only a split check and its cutoff. Afterward a separate
\\ rational ellipsoid enumeration counts every physical word through that cutoff.
read("experiments/exact_gram_ball.gp");

isinvariant(B,U)={
  my(V=matinverseimage(B,U*B));
  matsize(V)==[matsize(B)[2],matsize(B)[2]] && denominator(V)==1
};

certificate(n,p,w,row,T)={
  my(s=#row,D=s*n,v=vector(D,j,row[1+(j-1)\n]*w^((j-1)%n)%p));
  if(!isprime(p)||Mod(w,p)^n!=-1||s%2,error("invalid split check"));
  my(H=matid(D),iv=Mod(v[1],p)^-1);
  H[1,1]=p;for(j=2,D,H[1,j]=lift(-v[j]*iv));
  my(red=qflll(H),B=H*red,J=matrix(D,D),S=matid(D));
  if(abs(matdet(red))!=1,error("invalid basis change"));
  for(k=0,s-1,for(j=1,n,J[k*n+1+j%n,k*n+j]=if(j==n,-1,1)));
  forstep(k=0,s-3,2,for(j=1,n,
    S[k*n+j,k*n+j]=0; S[(k+1)*n+j,(k+1)*n+j]=0;
    S[(k+1)*n+j,k*n+j]=1; S[k*n+1+j%n,(k+1)*n+j]=if(j==n,-1,1)));
  if(isinvariant(B,S),error("fixture unexpectedly has the global symmetry"));
  my(triangular=qfgaussred(B~*B));
  for(k=1,D-1,
    if(vecmin(vector(D-k,j,triangular[k+j,k+j]))<=T,next);
    my(C=B[,1..k]);
    if(!isinvariant(C,J)||!isinvariant(C,S),next);
    my(fixed=C*matkerint(C[1..(s-2)*n,]));
    if(matsize(fixed)[2]!=n,next);
    my(projection=fixed[(s-2)*n+1..(s-1)*n,]);
    if(abs(matdet(projection))!=1,next);
    my(chart=fixed*projection^-1,gram=chart~*chart,h=gram[1,1]);
    if(gram!=h*matid(n)||T>=2*h,next);
    return([T>=h,k,h,vecmin(vector(D-k,j,triangular[k+j,k+j])),B])
  );
  error("no certificate")
};

{
  my(n=4,p=2^224-2^96+1,w);
  for(g=2,100,w=lift(Mod(g,p)^((p-1)/(2*n)));if(Mod(w,p)^n==-1,break));
  my(radix=257,row=[-3,-3*radix,1,radix,-4*radix^2,radix^2]);
  for(T=16,17,
    my(out=certificate(n,p,w,row,T),B=out[5]);
    my(physical=ball(B~*B,T),energies=vector(T+1));
    for(j=1,#physical,
      my(v=B*physical[j],e=v~*v,check=Mod(0,p));
      for(k=1,#row,for(i=1,n,check+=row[k]*w^(i-1)*v[(k-1)*n+i]));
      if(check,error("wrong residue"));energies[e+1]++);
    my(words=vecsum(energies)-1,orbits=words/(2*n));
    if(energies[11]!=16||energies[1]!=1||words!=if(T==16,16,24)||
       orbits%2!=out[1],error("whole-ball comparison failed"));
    print("T=",T," split_prime_bits=",logint(p,2)+1," dimension=",matsize(B)[1],
          " LLL_prefix=",out[2]," tail_GS_squared_floor=",floor(out[4]),
          " surviving_cube_grade=",out[3]," physical_nonzero_words=",words,
          " scalar_orbits=",orbits," computed_bit=",out[1])
  )
}
