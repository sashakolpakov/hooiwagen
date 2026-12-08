\\ From the repository root: gp -fq experiments/arakelov_log_nearest.gp
read("experiments/exact_gram_ball.gp");

mult(a,n)=matrix(n,n,i,j,polcoef(lift(a*zz^(j-1)),i-1));
orbit(a,n)=Set(concat(vector(n,i,mult(a,n)[,i]),vector(n,i,-mult(a,n)[,i])));

{
  my(n=8);
  zz=Mod('X,'X^n+1);
  my(gen=3+zz-2*zz^2-zz^3);
  my(sq=zz^2-zz^6, unit=1+sq, conjgen=subst(lift(gen),'X,zz^-1));
  my(h=gen*conjgen, p=h*subst(lift(h),'X,zz^7));
  if(sq^2!=2 || norm(unit)!=1 || p!=287-192*sq,error("field identities"));
  my(contrast=(287+192*sq)-(1+sq)^4*(287-192*sq));
  if(contrast!=16+12*sq,error("strict logarithmic comparison"));

  my(g=mult(h,n), c=8641*g^-1, charge=vector(n,i,polcoef(lift(unit),i-1))~);
  if(norm(gen)!=8641 || denominator(c)!=1 || charge~*g*charge!=17,error("Grams"));
  my(bound=5*g-9*matid(n));
  if(vecmin(vector(n,i,matdet(bound[1..i,1..i])))<=0,error("spectral bound"));
  my(raw=ball(matid(n),8));
  my(unitaxes=orbit(1+0*zz,n), dualaxes=orbit(unit^-1,n));
  my(shell=Set(select(v->v~*g*v==15,raw)), next=select(v->v~*g*v==16,raw));
  if(#raw!=21697 || #select(v->v~*g*v<15,raw)!=1 || shell!=unitaxes || #next!=32,
    error("primal shell"));
  my(dr=ball(c,1368), ds=Set(select(v->v~*c*v==1367,dr)));
  if(#select(v->v~*c*v<1367,dr)!=1 || ds!=dualaxes || c[1,1]!=1617,
    error("reciprocal shell"));
  print("degree 8, N(g) = ",norm(gen),", q(g) = ",g[1,1],", q(g(1+sqrt(2))) = ",charge~*g*charge);
  print("primal words searched = ",#raw,", minimum orbit = ",#shell,", next shell at 16 = ",#next);
  print("reciprocal minimum times 8641 = 1367, orbit size = ",#ds,", root-of-unity multiplier gives ",c[1,1]);
  print("signed log comparison reduces to 16+12 sqrt(2) > 0");

  my(m=100000);
  if(1367*(m+2)^2>=1368*(m-2)^2,error("perturbation bound"));
  print("common perturbation (100000+sqrt(2)) has weight distortion < 1368/1367");
}
quit
