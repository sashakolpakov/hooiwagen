\\ Run in the repository root with gp -q experiments/integral_filter_certificate.gp
\\ Finite native-chart test of the exact terminal predicate. No filtration or
\\ hidden-chart recovery is used. The same seeded pair is used at both weights.
read("experiments/exact_gram_ball.gp");

filter_matrix(f)={
  my(n=#f);
  matrix(n,n,i,j,if(i>=j,f[i-j+1],-f[n+i-j+1]));
};

signed_axes(n)={
  my(identity=matid(n));
  Set(concat(vector(n,j,identity[,j]),vector(n,j,-identity[,j])));
};

passes(gram)={
  my(n=matsize(gram)[1], inv=gram^-1, T=gram[1,1], D=inv[1,1]);
  my(a=0,c=0);
  for(i=1,n,
    if(gram[i,i]!=T || inv[i,i]!=D,error("nonconstant diagonal"));
    for(j=1,i-1,a=max(a,abs(gram[i,j])); c=max(c,abs(inv[i,j]))));
  if(T*c>=1,return(0));
  a*floor(T*(D-c)/(1-T*c))<T;
};

full_shell(gram)={
  my(raw=qfminim(gram), reps=raw[3], k=matsize(reps)[2]);
  my(pari=Set(concat(vector(k,j,reps[,j]),vector(k,j,-reps[,j]))));
  if(#pari!=raw[1],error("incomplete antipodal representatives"));

  \\ Independent complete rational LDL traversal through the axis incumbent,
  \\ with original-basis coordinates and energies for each visited vector.
  my(points=ball(gram,gram[1,1]), mu=gram[1,1], exact=List());
  for(i=1,#points,
    my(v=points[i], energy=v~*gram*v);
    if(!energy,next);
    if(energy<mu,mu=energy;exact=List());
    if(energy==mu,listput(exact,v)));
  if(mu!=raw[2] || Set(Vec(exact))!=pari,error("sphere and qfminim disagree"));
  [mu,pari];
};

run_degree(n)={
  my(axes=signed_axes(n), table=matrix(2,4), denoms=[1,1000]);
  for(sample=1,32,
    setrand(2026120600+100*n+sample);
    my(f=vector(n,j,2*random(2)-1),g=vector(n,j,2*random(2)-1));
    my(F=filter_matrix(f),G=filter_matrix(g));
    for(i=1,2,
      \\ Gram is scaled by denom, which cancels from both predicate tests.
      my(gram=denoms[i]*F~*F+G~*G, accepted=passes(gram), sol=full_shell(gram));
      my(exact_axes=(sol[2]==axes), axis_grade=gram[1,1]);
      if(accepted && !exact_axes,error("false certificate at ",[n,sample,denoms[i]]));
      if(sol[1]>axis_grade || (sol[1]==axis_grade && #setminus(axes,sol[2])),
        error("shell misses axis of equal energy"));
      my(bucket=if(accepted,1,if(exact_axes,2,if(sol[1]==axis_grade,3,4))));
      table[i,bucket]++));
  for(i=1,2,
    if(vecsum(Vec(table[i,]))!=32,error("accounting"));
    printf("%2d  %6s   %3d       %3d        %3d        %3d\n",
      n,Str(1/denoms[i]),table[i,1],table[i,2],table[i,3],table[i,4]));
};

main()={
  print(" n       t   accepted  reject:axes  extra ties   below axes");
  for(s=2,4,run_degree(2^s));
  print("192 exact comparisons; each row accounts for all 32 seeds.");
};
iferr(main(),E,print(E);quit(1));
