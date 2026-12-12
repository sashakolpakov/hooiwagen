\\ Run from the research workspace root with gp -fq -s 256M on this file.
\\ This finite census uses exact ellipsoid enumeration solely for ground truth.
read("experiments/exact_gram_ball.gp");

conj_at(z,k)=subst(lift(z),'x,root^k);
partial(z)=conj_at(z,5)/z;
local_unit(z)=Mod(lift(z)*Mod(1,modulus),'x^n+1);
coeffs(z)=Vecrev(liftall(lift(z)),n);

\\ The least standard subfield up to multiplication by any root of unity.
field_width(z)={
  my(v=coeffs(z),indices=select(i->v[i]%modulus!=0,[1..n]));
  if(!#indices,error("zero residue"));
  my(stride=n);
  for(i=2,#indices,stride=gcd(stride,indices[i]-indices[1]));
  n/stride;
};

\\ Compute the fixed group in the finite unit group modulo all root rotations.
\\ This also tests nonstandard subfields and fixed units in the residue ring.
projective_degree(z)={
  my(orbit=Map(),w=z,count=0,rotation=local_unit(root));
  for(j=1,2*n,mapput(orbit,coeffs(w),1);w*=rotation);
  forstep(k=1,2*n-1,2,
    if(mapisdefined(orbit,coeffs(local_unit(conj_at(z,k)))),count++);
  );
  if(count==0 || n%count,error("Galois stabilizer order"));
  n/count;
};

\\ A rationally certified shortest shell in the power basis. PARI's
\\ floating-point proposal supplies only an actual upper-bound witness.
shell(basis)={
  my(gram=basis~*basis);
  if(denominator(gram)!=1 || matdet(gram)!=1,error("expected unimodular integral Gram"));
  my(change=qflllgram(gram),reduced=change~*gram*change);
  if(abs(matdet(change))!=1,error("basis change"));
  my(candidate=qfminim(reduced,,1,2)[3][,1],upper=candidate~*reduced*candidate);
  if(candidate==0,error("zero proposal"));
  my(words=select(v->v!=0,ball(reduced,upper)),grade=vecmin(vector(#words,i,words[i]~*reduced*words[i])));
  words=select(v->v~*reduced*v==grade,words);
  [grade,vector(#words,i,basis*change*words[i])];
};

root_orbits(words)={
  my(pool=Set(words),rem=Map(),reps=List());
  for(i=1,#pool,mapput(rem,pool[i],1));
  for(i=1,#pool,if(mapisdefined(rem,pool[i]),
    listput(reps,pool[i]);
    my(v=pool[i]);
    for(j=1,2*n,
      if(!mapisdefined(rem,v),error("incomplete or repeated root orbit"));
      mapdelete(rem,v);
      v=vector(n,k,if(k==1,-v[n],v[k-1]))~;
    );
  ));
  if(#reps*2*n!=#words,error("orbit count"));
  Vec(reps);
};

run()={
  n=32; modulus=256; root=Mod('x,'x^n+1);
  my(field=nfinit('x^n+1),p=193,a=94);
  if(znorder(Mod(a,p))!=2*n,error("invalid split prime"));
  my(chart=matrix(n,n,i,j,polcoef(lift(field.zk[j]),i-1)));
  my(plus=idealhnf(field,p,root-a),minus=idealhnf(field,p,root-lift(Mod(a,p)^-1)));
  my(base=idealdiv(field,plus,minus));
  my(periodbasis=chart*idealpow(field,base,17),anchor=shell(periodbasis));
  if(anchor[1]!=1,error("class period unavailable"));
  my(g=Mod(Polrev(Vec(anchor[2][1])),'x^n+1));
  if(g*conj_at(g,-1)!=1 || idealhnf(field,g)!=idealpow(field,base,17),error("period generator"));
  my(exponent=2^(n*valuation(modulus,2)-1), oddinv=lift(Mod(17,exponent)^-1));
  my(phi=local_unit(g/conj_at(g,-1))^oddinv);
  my(dphiinv=phi*local_unit(conj_at(phi,5))^(exponent-1));
  if(phi^17!=local_unit(g/conj_at(g,-1)),error("odd root"));
  my(a_chart=2+root,phase_a=local_unit(a_chart/conj_at(a_chart,-1)));
  my(alpha_a=1/(a_chart*conj_at(a_chart,-1)));
  my(weighted_phase_a=phase_a*local_unit(1/alpha_a));
  my(adjust=local_unit(partial(a_chart))^2*weighted_phase_a*local_unit(conj_at(weighted_phase_a,5))^(exponent-1));
  if(adjust!=1,error("weighted frame transport"));
  my(tilt=1+8*(root+root^-1)/65537,tilt_shift=local_unit(partial(tilt)));
  print("j mu words orbits raw_square_width corrected_square_width raw_hits_at_4 corrected_hits_at_4 corrected_projective_degree");
  for(j=0,16,
    my(data=shell(chart*idealpow(field,base,j)),reps=root_orbits(data[2]));
    my(raw=n,corr=n,rawhits=0,corrhits=0,projective=n);
    my(tilt_best=4,tilt_orbits=0,tilt_stab_degree=n,tilt_all_degree=n);
    for(i=1,#reps,
      my(z=Mod(Polrev(Vec(reps[i])),'x^n+1),s=local_unit(partial(z))^2);
      my(framed=s*dphiinv^j,b=field_width(s),c=field_width(framed));
      projective=min(projective,projective_degree(framed));
      if(j==1,
        my(grade=polcoef(lift(tilt*z*conj_at(z,-1)),0));
        my(degree=projective_degree(framed*tilt_shift));
        tilt_all_degree=min(tilt_all_degree,degree);
        if(grade<tilt_best,tilt_best=grade;tilt_orbits=0;tilt_stab_degree=n);
        if(grade==tilt_best,tilt_orbits++;tilt_stab_degree=min(tilt_stab_degree,degree));
      );
      raw=min(raw,b);corr=min(corr,c);rawhits+=(b<=4);corrhits+=(c<=4);
    );
    print(j," ",data[1]," ",#data[2]," ",#reps," ",raw," ",corr," ",rawhits," ",corrhits," ",projective);
    if(j==1,print("tilted: grade ",tilt_best,", words ",2*n*tilt_orbits,", projective degree ",tilt_stab_degree,", least degree over original shell ",tilt_all_degree));
  );
};

iferr(run(),err,print(err);quit(1));
quit;
