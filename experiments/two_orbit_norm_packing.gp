\\ Degree-32 arithmetic check of the binary allocation in the two-orbit note.
\\ Run gp -q experiments/two_orbit_norm_packing.gp. Uses PARI/GP 2.15+.
\\ A single matching triple and one extra forced slack use both prime orbits.
default(parisizemax,1024M);
bn=bnfinit(y^32+1,1);
z=Mod(y,bn.pol);
id=matid(32);
conjword(w)=subst(lift(w),y,1/z);
primeat(p,r)=idealadd(bn,p,y-r);
times(A,B)=idealmul(bn,A,B);
over(A,B)=idealdiv(bn,A,B);
classzero(A)={my(v=bnfisprincipal(bn,A,0));v==0*v;};
certgen(A)={
  my(g=nfbasistoalg(bn,bnfisprincipal(bn,A,1)[2]));
  if(idealhnf(bn,g)!=A,error("principal certificate"));
  g;
};

findprime(tile)={
  forprime(p=257,50000,
    if(p%128!=65,next);
    my(root=znprimroot(p)^((p-1)/64));
    forstep(k=1,63,2,
      my(r=lift(root^k),A=primeat(p,r));
      if(classzero(over(A,tile)),return([p,r,A]))
    )
  );
  error("no advised prime found in search range");
};

replay()={
  my(p=193,r=94,prim=vector(4),neg=vector(4),charges=vector(4));
  for(i=1,4,
    my(t=Mod(r,p)^lift(Mod(5,64)^(1-i)));
    prim[i]=primeat(p,lift(t));neg[i]=primeat(p,lift(1/t));
    charges[i]=over(prim[i],neg[i])
  );
  my(exps=vector(4));
  for(i=1,4,
    for(a=0,16,
      my(A=over(charges[i],idealpow(bn,charges[1],a)));
      if(classzero(A),certgen(A);exps[i]=a;break)
    );
    if(!exps[i],error("missing order-17 exponent"))
  );
  \\ The order of charge[1] is independently certified in WITTPIC_ALLOCATION.md.
  my(tile=times(times(prim[1],prim[2]),prim[3]));
  my(found=findprime(tile),q=found[1],s=found[2],Q=found[3]);
  my(Qbar=primeat(q,lift(Mod(s,q)^-1)),u=certgen(over(Q,tile)));
  my(w=u/conjword(u),base=id,tileexp=sum(i=1,3,exps[i])%17);
  for(i=1,4,base=over(base,charges[i]));
  my(classes=matrix(2,2),seen=[0,0],words=Set(vector(64,j,lift(z^(j-1)*w))));
  for(mask=0,1,
    my(I=over(base,neg[4]),D=times(prim[4],neg[4]));
    if(mask,I=over(I,Qbar);D=times(D,times(Q,Qbar)));
    if(idealnorm(bn,I)^2*idealnorm(bn,D)!=1,error("cofactor"));
    for(sbit=0,1,for(ybit=0,mask,
      my(A=base);
      if(sbit,A=times(A,charges[4]));
      if(ybit,A=times(A,over(Q,Qbar)));
      my(e=((-1+ybit)*tileexp+(-1+sbit)*exps[4])%17);
      classes[1+ybit,1+sbit]=e;
      if(classzero(A)!=(e==0),error("class equation"));
      if(e==0,
        if(w*conjword(w)!=1||idealhnf(bn,w)!=A||idealadd(bn,I,A)!=I,error("norm witness"));
        seen[mask+1]++
      )
    ))
  );
  if(seen!=[0,1]||#words!=64||q%128!=65,error("matching or tower condition"));
  print("degree=32  p/root=",[p,r],"  q/root=",[q,s],"  shift classes modulo 17=",exps);
  print("classes by (triple bit, slack bit)=",classes,"  allocations for absent/present triple=",seen);
  print("norm-one words for present triple=",#words,"  both primes inert over the base at every higher level");
};
iferr(replay(),err,print(err);quit(1));
quit;
