\\ Two marked lanes in Q(zeta_8), packed into Q(zeta_16).
xi16 = Mod(x, x^8+1);
ii = xi16^4;
pi5 = 2+ii;
precision5 = 16;
modulus5 = 5^precision5;
cap = 3;
lambda5 = (2-ii)^precision5;
sigma5(z) = subst(lift(z),x,xi16^5);
reflect(z) = subst(lift(z),x,xi16^-1);
reading(z) = (lambda5*sigma5(z)*reflect(z)+reflect(lambda5*sigma5(z))*z)/(z*reflect(z)+modulus5*sigma5(z)*reflect(sigma5(z)));

\\ At P=(2+i), i reduces to 3 mod 5. Use that lift at full precision.
ilocal = Mod(3,modulus5);
for(j=1,precision5, ilocal=(ilocal-1/ilocal)/2);
localcoords(z) = vector(4,j,lift(Mod(polcoef(lift(z),j-1),modulus5)+ilocal*polcoef(lift(z),j+3)));
packed(j) = if(j<=4,xi16^(2*(j-1)),xi16^(2*(j-5)+1));
firstarm(j) = if(j<=4,packed(j),-(1+xi16^2)*xi16^(2*(j-5)));
twogram = matrix(8,8,j,k,2*sum(t=0,3,polcoef(lift(firstarm(j)),2*t)*polcoef(lift(firstarm(k)),2*t))+(j==k && j>4));
unpackword(v) = sum(j=1,8,v[j]*packed(j));

\\ The form is ||x1-(1+zeta)x2||²+||x2||²/2. Its minimum is 1/2.
winner = 1+xi16^2+xi16;
truequot = sigma5(winner)/winner;
falsequot = truequot+5^(precision5-1);

decode(quotient) = {
  my(eqs, lattice, reduced, gsgram, prefix=0, determinant=1, nextdet);
  my(cols, smallgram, minima, shortest, matches);
  eqs = matrix(4,8,k,j,localcoords(sigma5(packed(j))-quotient*packed(j))[k]);
  lattice = matsolvemod(eqs,modulus5,Col([0,0,0,0]),1)[2];
  reduced = lattice*qflllgram(lattice~*twogram*lattice,1);
  gsgram = reduced~*twogram*reduced;
  for(j=1,8,
    nextdet=matdet(gsgram[1..j,1..j]);
    if(nextdet<=2*cap*determinant, prefix=j);
    determinant=nextdet
  );
  if(prefix==0,return([0,0,0,0]));
  if(prefix>2,error("large prefix"));
  cols=reduced[,1..prefix];
  smallgram=cols~*twogram*cols;
  minima=qfminim(smallgram);
  shortest=unpackword(cols*minima[3][,1]);
  matches=(localcoords(reading(shortest)-lambda5*quotient)==[0,0,0,0]);
  return([prefix,minima[2]/2,minima[1],matches])
};

runcheck() = {
  my(good,bad,emptycase);
  if(5^(precision5/2)<=2^9*cap*12^2,error("insufficient norm margin"));
  if(localcoords(reading(winner)-lambda5*truequot)!=[0,0,0,0],error("wrong true label"));
  if(reading(pi5^2*winner)!=reading(winner),error("Gaussian scaling"));
  good=decode(truequot);
  bad=decode(falsequot);
  emptycase=decode(0);
  if(good!=[2,1/2,4,1] || bad!=[2,5/2,4,0] || emptycase!=[0,0,0,0],error([good,bad,emptycase]));
  print("true label: ",good,"; imprimitive false match: ",bad,"; empty prefix: ",emptycase)
};
iferr(runcheck(),err,print(err);quit(1));
