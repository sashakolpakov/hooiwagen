\\ Run from the repository root with gp -q -f -s 128000000 experiments/galois_class_relations.gp
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
coeff(a)=Vecrev(lift(a),n)~;
galois(a,e)=subst(lift(a),'z,root_z^e);
bar(a)=galois(a,-1);
automatrix(e)=matrix(n,n,i,j,nfalgtobasis(field,galois(field.zk[j],e))[i]);
onideal(a,action)=idealhnf(field,action*idealhnf(field,a));
psi_element(a)=a^2*galois(a,-sigma_exp);
psi_ideal(A)=idealmul(field,idealpow(field,A,2),onideal(A,conjmat*sigmat));

\\ This function receives only the two visible ideals and the automorphism.
\\ From v(D)=b+j b and v(U)/2=2b+j sigma b it follows that
\\ (2-sigma)b=v(U)/2-sigma v(D).
recover_allocation(D,U)={
  my(candidate=matid(n),rational=factor(idealnorm(field,D))[,1]);
  for(i=1,#rational,
    my(primes=idealprimedec(field,rational[i]),d=#primes,hnfs=vector(d,j,idealhnf(field,primes[j])));
    my(perm=matrix(d,d));
    for(j=1,d,my(moved=onideal(hnfs[j],sigmat),pos=select(k->hnfs[k]==moved,vector(d,k,k)));
      check(#pos==1,"prime permutation");perm[pos[1],j]=1);
    my(vd=vector(d,j,idealval(field,D,primes[j]))~,vu=vector(d,j,idealval(field,U,primes[j]))~);
    my(b=(2*matid(d)-perm)^-1*(vu/2-perm*vd));
    check(denominator(b)==1 && vecmin(b)>=0 && vecmin(vd-b)>=0,"decoded prime exponents");
    for(j=1,d,if(b[j],candidate=idealmul(field,candidate,idealpow(field,primes[j],b[j]))));
  );
  check(idealmul(field,candidate,onideal(candidate,conjmat))==D,"decoded conjugate product");
  check(idealpow(field,psi_ideal(candidate),2)==U,"decoded absolute ideal");
  candidate;
};

run()={
  n=32;modulus='z^n+1;root_z=Mod('z,modulus);field=bnfinit(modulus,1);
  my(coeffbasis=matrix(n,n,i,j,coeff(field.zk[j])[i]),p=193,r=94);
  my(P=idealhnf(field,p,root_z-r));conjmat=automatrix(-1);
  my(I0=idealdiv(field,P,onideal(P,conjmat)));
  check(idealmul(field,I0,onideal(I0,conjmat))==matid(n),"norm-one input ideal");
  sigma_exp=lift(Mod(5,64)^14);sigmat=automatrix(sigma_exp);
  my(M=psi_ideal(I0),principal=bnfisprincipal(field,M,1));
  my(m=nfbasistoalg(field,principal[2]),t=bar(m)/m);
  check(idealhnf(field,m)==M,"principal relation certificate");
  check(idealdiv(field,idealpow(field,I0,2),onideal(I0,sigmat))==M,"sigma class relation");
  check(idealhnf(field,t)==idealdiv(field,onideal(M,conjmat),M) && t*bar(t)==1,"norm-one multiplier");

  my(base=coeffbasis*I0,words=ball(base~*base,3),least=4);
  for(j=1,#words,if(words[j]!=0,my(v=base*words[j],energy=v~*v);
    least=min(least,energy)));
  check(least==3 && #words==1025,"original minimum and shell");
  my(witness=1-root_z^3+root_z^13);
  check(denominator(base^-1*coeff(witness))==1 && coeff(witness)~*coeff(witness)==least,"explicit minimizer");
  my(h=witness*bar(witness),D=idealhnf(field,h),U=t*psi_element(witness)^2,ui=idealhnf(field,U));
  check(denominator(coeff(U))==1,"integral tagged element");
  check(U*bar(U)==(h^2*galois(h,sigma_exp))^2,"tagged absolute square");
  my(rec=recover_allocation(D,ui),actual=idealdiv(field,witness,I0));
  check(rec==actual && idealmul(field,rec,I0)==idealhnf(field,witness),"recover principal solution ideal");
  my(normB=idealnorm(field,rec),normD=idealnorm(field,D),normU=idealnorm(field,ui));
  check(normD==normB^2 && normU==normB^6 && nfeltnorm(field,witness)==normB,"absolute norms");
  print("degree=",n," sigma_exp=",sigma_exp," sigma_order=",znorder(Mod(sigma_exp,64)),
        " class_relation=[sigma I]=[I]^2 multiplier_unitary=1");
  print("witness=",lift(witness)," squared_minimum=",least," minimum_vectors=",#words-1," cofactor_norm=",normB,
        " norm_D=",normD," norm_U=",normU," cofactor_recovered=1");
  print("mean_abs_U=",nfelttrace(field,h^2*galois(h,sigma_exp))/n," tagged_coefficient_energy=",coeff(U)~*coeff(U));
};

iferr(run(),err,print(err);quit(1));
quit;
