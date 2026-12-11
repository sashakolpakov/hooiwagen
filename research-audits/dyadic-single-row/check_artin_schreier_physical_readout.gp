\\ Compare a nonlinear additive-shift readout with a bounded coefficient search.
{
  my(p=11, cap=4, k=3, V='v, T='t, Z='x);
  my(xi=ffgen(Mod(1,p)*(V^p-V-1),'b));
  my(roots=polrootsmod((Z^p-Z-1)^2-4*Z,xi));
  my(keepers=List(), exhaustive=List());
  if(xi^p!=xi+1 || #roots!=12,error("extension or root count"));
  for(i=1,#roots,
    my(rep=lift(roots[i].pol));
    if(poldegree(rep)<k,
      my(f=sum(j=0,k-1,centerlift(Mod(polcoef(rep,j),p))*T^j));
      if(vecmax(vector(k,j,abs(polcoef(f,j-1))))<=cap &&
          (subst(f,T,T+1)-f-1)^2==4*f,listput(keepers,f))
    )
  );
  for(a=-cap,cap,for(b0=-cap,cap,for(c=-cap,cap,
    my(f=a+b0*T+c*T^2);
    if((subst(f,T,T+1)-f-1)^2==4*f,listput(exhaustive,f))
  )));
  if(Set(Vec(keepers))!=Set(Vec(exhaustive)) || #keepers!=5,error("bounded readout"));
  print("12 extension-field roots, 5 bounded physical solutions, all 729 coefficient tuples checked.");
}

\\ Repeat with bounded values at 0,1,2; the power coefficients may be rational.
{
  my(p=11,cap=4,k=3,T='t,Z='x);
  my(xi=ffgen(Mod(1,p)*('v^p-'v-1),'b));
  my(rs=polrootsmod((Z^p-Z-1)^2-4*Z,xi), keep=List(), truth=List());
  for(i=1,#rs,
    my(poly=lift(rs[i].pol));
    if(poldegree(poly)<k,
      my(vals=vector(k,j,centerlift(Mod(subst(poly,'b,j-1),p))));
      my(f=polinterpolate([0,1,2],vals,T));
      if(vecmax(vector(k,j,abs(vals[j])))<=cap &&
        (subst(f,T,T+1)-f-1)^2==4*f,listput(keep,f))
    )
  );
  for(a=-cap,cap,for(b=-cap,cap,for(c=-cap,cap,
    my(f=polinterpolate([0,1,2],[a,b,c],T));
    if((subst(f,T,T+1)-f-1)^2==4*f,listput(truth,f))
  )));
  if(Set(Vec(keep))!=Set(Vec(truth)) || #keep!=3,error("bounded evaluation chart"));
  print("3 consecutive-value solutions, all 729 integer value tuples checked.");
}
