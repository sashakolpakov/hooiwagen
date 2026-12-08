\\ Run at the repository root with gp -fq.
center_mod(c,p) = lift(Mod(c+(p-1)/2,p))-(p-1)/2;
coefficient_energy(a) = norml2(Vec(lift(a)));

checked_lift(v,z,n,p,q) = {
  my(residue=(v-1)/(q*v));
  my(l=sum(i=0,n-1,center_mod(polcoef(lift(residue),i),p)*z^i));
  my(k=(v-1-q*v*l)/p, U=[v-p*k,p*l;q*k,1-q*l]);
  if(denominator(Vec(lift(k)))!=1,error("nonintegral cofactor"));
  if(matdet(U)!=1 || [q,p]*U!=[q*v,p],error("orbit identity"));
  if(denominator(Vec(lift(U[1,2]/p)))!=1 || denominator(Vec(lift(U[2,1]/q)))!=1,error("group membership"));
  U;
};

run() = {
  for(k=3,6,
    my(n=2^k,z=Mod(x,x^n+1),v=1-z);
    checked_lift(v,z,n,3,5);
    if(norm(v)!=2 || coefficient_energy(2/v)!=n || coefficient_energy((2/v)*v)!=4,error("dyadic energies"));
    print([n,coefficient_energy(2/v)+1,5,norm(v)%3])
  );
  my(n=64,z=Mod(x,x^n+1),v=z^10+z^9-z^7-z^6-z^5-z^4-z^3+z+1);
  if(norm(v)!=127^2 || 127^2>=2^(n/4),error("odd norm guard"));
  if(denominator(Vec(lift(127/v)))!=1 || coefficient_energy(127/v)!=1523529,error("odd generator energy"));
  if(43^2 * 127^2 <= 4*(1523529+1),error("escape height"));
  if(norm(v)%43!=4 || znorder(Mod(4,43))!=7,error("odd norm obstruction"));
  checked_lift(v,z,n,43,5);
  print("Odd control [degree, cofactor norm, source incumbent, minimum]: ",[n,norm(v),coefficient_energy(127/v),127^2]);
};
run();
