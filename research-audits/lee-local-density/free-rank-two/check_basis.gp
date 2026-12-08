\\ Run with gp -q -s 256000000 check_basis.gp.
\\ All ideals and generators are computed inside the degree-128 field.
must(b,msg)=if(!b,error(msg));

checkbasis(nf,block,odd_count,g)={
  my(pp=257,nn=128,cc=514,pol=nf.pol,ii,expected,inv,unit);
  my(left,right,z,a,b,gen,reverse,theta,shear,phys,back,ord);
  my(lambda,pr,pi_term,Aden,Bden,maxnum,moved,coords,testvec);

  must(lift(Mod(1,2)*(g-(1-x^block)))==0,"wrong binary CRT generator");
  pr=prod(j=1,odd_count,x-Mod(3^(2*j-1),pp));
  must(lift(Mod(1,pp)*(g-pr))==0,"wrong odd CRT generator");
  ii=idealhnf(nf,cc,g);
  pi_term=idealhnf(nf,1-x^block);
  expected=pi_term;
  for(j=1,odd_count,
    expected=idealmul(nf,expected,idealhnf(nf,pp,x-lift(Mod(3,pp)^(2*j-1))))
  );
  must(ii==expected,"explicit CRT ideal differs from primary-factor product");
  inv=idealinv(nf,ii);
  unit=idealhnf(nf,1);
  must(idealmul(nf,ii,inv)==unit,"not inverse ideals");
  must(idealnorm(nf,ii)==2^block*pp^odd_count,"wrong absolute index");

  left=idealmul(nf,cc,inv);
  right=idealmul(nf,g,inv);
  must(idealadd(nf,left,right)==unit,"summand ideals do not generate one");
  z=idealaddtoone(nf,left,right);
  a=nfbasistoalg(nf,z[1])/cc;
  b=nfbasistoalg(nf,z[2])/Mod(g,pol);
  must(cc*a+g*b==1,"Bezout identity");
  must(denominator(lift(cc*a),1)==1 && denominator(lift(g*a),1)==1,"A outside inverse");
  must(denominator(lift(cc*b),1)==1 && denominator(lift(g*b),1)==1,"B outside inverse");
  gen=[cc,Mod(g,pol);-b,a];
  reverse=[a,-Mod(g,pol);b,cc];
  must(gen*reverse==matid(2) && reverse*gen==matid(2),"inverse matrix");

  \\ Test a nonintegral shear and its exact inverse on the whole free basis.
  lambda=Mod(1+x,pol)/2;
  shear=[1,-lambda;0,1];
  phys=shear*gen;
  back=reverse*[1,lambda;0,1];
  must(phys*back==matid(2) && back*phys==matid(2),"sheared matrix");
  \\ Every Z-basis generator of I plus I^-1 maps to integral R-coordinates.
  for(j=1,nn,
    for(which=1,2,
      testvec=if(which==1,[nfbasistoalg(nf,ii[,j]),0]~,
                            [0,nfbasistoalg(nf,inv[,j])]~);
      moved=shear*testvec;
      coords=back*moved;
      must(denominator(lift(coords[1]),1)==1 && denominator(lift(coords[2]),1)==1,
           "nonintegral free coordinates");
      must(phys*coords==moved,"failed reverse inclusion")
    )
  );
  Aden=denominator(lift(a),1); Bden=denominator(lift(b),1);
  maxnum=max(vecmax(abs(Vec(lift(a)*Aden))),vecmax(abs(Vec(lift(b)*Bden))));
  print("n=128 p=257 Q=",block," checks=",odd_count," g=",g);
  print("  index=",idealnorm(nf,ii)," normalization det=1; denominators A,B=",
    Aden,",",Bden,"; coefficient numerator bits<=",logint(maxnum,2)+1,
    "; sheared generators verified=256");
};

nf=nfinit(x^128+1);
checkbasis(nf,2,1,-3-256*x+257*x^2);
gp2=lift((x-Mod(3,257))*(x-Mod(27,257)));
g2=gp2+257*lift(Mod(1,2)*(1-x^4-gp2));
checkbasis(nf,4,2,g2);
quit;
