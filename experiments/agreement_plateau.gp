\\ Run from the repository root with gp -q experiments/agreement_plateau.gp.
read("experiments/agreement_window.gp");

\\ Recover an integral intermediate for a specified endpoint outside the core.
intersection_basis(first,reverse) = {
  my(d=matsize(first)[2]);
  my(relations=matkerint(matconcat([first,-reverse])));
  my(common=first*relations[1..d,]);
  if(matsize(common)[2],common=common*qflll(common,1));
  return(common);
};

uphill_preimage(n,p,omega,first,partner,endpoint,offsets) = {
  my(reverse=window_basis(n,p,omega,[1,partner,endpoint],offsets));
  my(core=window_basis(n,p,omega,[1,partner],offsets));
  my(common=intersection_basis(first,reverse));
  for(j=1,matsize(common)[2],
    if(matrank(matconcat([core,common[,j]]))>matsize(core)[2],return(common[,j]))
  );
  return([]);
};

\\ Price all possible intermediates through a cap by reversing the second
\\ operation. All representatives are taken modulo multiplication by ±1, ±i.
exclude_lower_intermediates(n,p,omega,a,h,partners,targets,cap) = {
  my(z=Mod(x,x^n+1), rep=v->Set(vector(4,j,v*z^((n/2)*(j-1))))[1]);
  my(words=Set(apply(rep,partners)), ends=Set(apply(rep,targets)));
  my(patterns=[]);
  for(i=1,4,for(j=i+1,5,for(k=j+1,6,patterns=concat(patterns,[[0,i,j,k]]))));
  my(firsts=Set(apply(J->mathnf(window_basis(n,p,omega,[1,a,h],J)),patterns)));
  foreach(words,c,foreach(patterns,J,
    my(core=window_basis(n,p,omega,[1,c],J),annihilator=matker(core~)~);
    foreach(ends,f,
      my(reverse=window_basis(n,p,omega,[1,c,f],J));
      if(matsize(reverse)[2]==matsize(core)[2],error("target already belongs to the core"));
      foreach(firsts,first,
        my(common=intersection_basis(first,reverse));
        if(#window_shortest(common,cap,annihilator)[2],error("smaller uphill witness exists"));
      );
    );
  ));
  print("PASS: all first children, ",#words," retained partner classes, 20 second patterns and ",
        #ends," target classes exclude every intermediate through ",cap);
};

plateau_replay() = {
  my(n=16, p=1889, omega=1456, z=Mod(x,x^n+1));
  my(a=-1-z-z^2+z^4-z^8+z^12, h=-1-z-z^5+z^9-z^10+z^11-z^14);
  my(c=-z^12+z^10+z^9+z^8+z^4-1, f=-z^10-z^5+z^4+z+1);
  my(v=2*z^15-4*z^14+5*z^12-2*z^11-4*z^9+5*z^8+2*z^7-4*z^6-4*z^4+2*z^2-5);
  my(J1=[0,2,4,6],J2=[0,1,4,5], cv=t->vector(n,i,polcoef(lift(t),i-1))~);
  my(energy=t->cv(t)~*cv(t), eval=t->subst(lift(t),x,omega)%p);
  my(member=(basis,t)->(!eval(t)&&matrank(matconcat([basis,cv(t)]))==matrank(basis)));
  if(!isprime(p)||znorder(Mod(omega,p))!=2*n,error("bad original prime or root"));
  foreach([a,h],t,if(eval(t)||sum(j=0,n-1,subst(lift(t),x,lift(Mod(omega,p)^(2*j+1)))%p==0)!=1,error("bad regularity")));
  if(energy(a)!=6||energy(h)!=7||gcd(abs(norm(a)),abs(norm(h)))!=p,error("generation certificate failed"));
  my(A=vector(n,j,if(j<=n/2,z^(j-1)*a,z^(j-1-n/2)*h)));
  my(orbs=setunion(Set(vector(2*n,j,z^(j-1)*a)),Set(vector(2*n,j,z^(j-1)*h))),windows=0,lowest=7);
  if(#orbs!=64,error("bad orbit count"));
  for(i=1,n,for(j=i,n,
    my(result=window_refresh(n,p,omega,A[i],A[j]));
    if(result[1]<6 || #setminus(result[2],orbs),error("plateau escaped"));
    lowest=min(lowest,result[1]); windows+=20;
  ));
  if(lowest!=6 || windows!=2720,error("incomplete plateau test"));
  my(full=matid(n));full[1,1]=p;
  for(j=2,n,full[1,j]=-centerlift(Mod(omega,p)^(j-1)));
  my(original=window_shortest(full*qflll(full,1),6));
  if(original[1]!=5||#original[2]!=64,error("full lattice search failed"));
  my(first=window_refresh(n,p,omega,a,h),C1=window_basis(n,p,omega,[1,a,h],J1),C2=window_basis(n,p,omega,[1,c,v],J2));
  if(!setsearch(first[2],c)||!member(C1,v)||!member(C2,f),error("unavailable intermediate or partner"));
  if(window_shortest(C1,6)[1]!=6||energy(v)!=155||energy(c)!=6||energy(f)!=5||window_shortest(C2,6)[1]!=5,error("wrong energies"));
  my(preimage=uphill_preimage(n,p,omega,C1,c,f,J2));
  if(!#preimage,error("no intermediate reconstructed"));
  my(restored=Mod(Polrev(Vec(preimage)),x^n+1));
  if(!member(C1,restored)||!member(window_basis(n,p,omega,[1,c,restored],J2),f),
     error("reconstructed intermediate fails a child condition"));
  exclude_lower_intermediates(n,p,omega,a,h,concat(first[2],[a,h]),
                             apply(t->Mod(Polrev(Vec(t)),x^n+1),original[2]),154);
  print("PASS: regular generating anchors of energy 6,7; norms ",norm(a),", ",norm(h),"; gcd ",p);
  print("PASS: 136 Gaussian pair classes, ",windows," exact children, every minimizing tie stays in 64-word plateau of energies 6,7");
  print("PASS: global minimum 5, 64 original ties; first retained companion has energy 6; first child admits uphill 155, second child reaches 5");
};
iferr(plateau_replay(),E,print(E);quit(1));
