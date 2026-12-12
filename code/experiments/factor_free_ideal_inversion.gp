\\ Recover an unknown integral ideal from three group-ring images in Q(zeta_8).
nf0=nfinit(x^4+1);
unitideal=matid(4);
dyadic=idealhnf(nf0,x-1);
check(q,message)=if(!q,error(message));
aut(I,k)=idealhnf(nf0,nfgaloisapply(nf0,Mod(x^k,nf0.pol),I));
product(A,B)=idealmul(nf0,A,B);
quotient(A,B)=idealdiv(nf0,A,B);
power(A,k)=idealpow(nf0,A,k);

rootideal(A,k)={
  my(norm=idealnorm(nf0,A), v=valuation(norm,2), oddpart, snf, diag, basis, out);
  if(v%k,return(0));
  oddpart=quotient(A,power(dyadic,v));
  snf=matsnf(oddpart,1);
  diag=vector(4,j,sqrtnint(snf[3][j,j],k));
  for(j=1,4,if(diag[j]^k!=snf[3][j,j],return(0)));
  basis=snf[1]^-1*matdiagonal(diag);
  out=idealhnf(nf0,basis);
  if(out!=mathnf(basis),return(0));
  out=product(out,power(dyadic,v/k));
  if(power(out,k)!=A,return(0));
  out;
};

coprimebase(inputs)={
  my(atoms=setminus(Set(inputs),[unitideal]), changed=1, left,right,g, keep);
  while(changed,
    changed=0;
    for(i=1,#atoms,for(j=i+1,#atoms,
      g=idealadd(nf0,atoms[i],atoms[j]);
      if(g!=unitideal,left=i;right=j;changed=1;break(2))
    ));
    if(changed,
      keep=select(h->h!=atoms[left] && h!=atoms[right],atoms);
      atoms=setminus(Set(concat(keep,[quotient(atoms[left],g),quotient(atoms[right],g),g])),[unitideal])
    )
  );
  atoms;
};

exponents(A,atoms)={
  my(out=vector(#atoms),trial);
  for(i=1,#atoms,
    while(1,trial=quotient(A,atoms[i]);if(denominator(trial)!=1,break());
      A=trial;out[i]++)
  );
  check(A==unitideal,"input ideal not represented by coprime base");
  out;
};

\\ The prime-free reconstruction begins after these fixture and image generators.
P17=idealadd(nf0,17,x-2); P41=idealadd(nf0,41,x-3);
hidden=product(power(dyadic,3),product(power(P17,3),product(power(aut(P17,5),2),aut(P17,3))));
hidden=product(hidden,product(power(P41,2),idealhnf(nf0,13)));
evenimage=product(hidden,aut(hidden,7));
minuspart=quotient(hidden,aut(hidden,7));
plusimage=power(product(minuspart,aut(minuspart,5)),2);
minusimage=power(quotient(minuspart,aut(minuspart,5)),2);
images=[evenimage,plusimage,minusimage];
den=vector(3,i,idealinv(nf0,idealadd(nf0,images[i],unitideal)));
num=vector(3,i,product(images[i],den[i]));
atoms=coprimebase(concat(num,den));
exps=vector(3,i,exponents(num[i],atoms)-exponents(den[i],atoms));
\\ T0/2+(Tplus+Tminus)/8=1 in Q[G].
rationalexps=exps[1]/2+(exps[2]+exps[3])/8;
reconstruct()={
  my(out=unitideal,z,base);
  for(i=1,#atoms,z=rationalexps[i];
    check(z>=0,"negative cofactor exponent");
    base=rootideal(atoms[i],denominator(z));
    check(base!=0,"invalid root");
    out=product(out,power(base,numerator(z))));
  out;
};
recovered=reconstruct();
check(recovered==hidden,"group-ring inversion failed");
mixed=product(power(dyadic,5),product(power(P17,2),product(aut(P17,5),power(P41,3))));
check(rootideal(power(mixed,5),5)==mixed,"mixed-valuation fifth root failed");
check(rootideal(product(power(mixed,5),P17),5)==0,"invalid fifth power accepted");
print("atoms=",#atoms," rational_exponents=",rationalexps," recovered_norm=",idealnorm(nf0,recovered));
print("mixed_fifth_root=True invalid_power_rejected=True");
