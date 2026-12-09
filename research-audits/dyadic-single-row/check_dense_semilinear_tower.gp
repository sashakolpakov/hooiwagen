\\ Dense two-track descent at a semistable node, in the original trace metric.
\\ This checks the finite fixture and the hidden witness in exact arithmetic.
demand(ok, msg) = if(!ok, error(msg));
run_dense() = {
  my(n=64, z=Mod(x,x^64+1), tau,wconj,apply_field,star);
  tau=(v->subst(lift(v),x,-z));
  wconj=(v->subst(lift(v),x,z^-1));
  apply_field=((T,op)->matrix(matsize(T)[1],matsize(T)[2],i,j,op(T[i,j])));
  star=(T->mattranspose(apply_field(T,wconj)));
  my(d=z^10+z^9-z^7-z^6-z^5-z^4-z^3+z+1, nd=abs(norm(d)));
  my(h=1+z, G=[1,0;h,d], B=[1+z,2;z^3,1+z^2], S=B*G);
  my(H=star(B^-1)*B^-1, U=B*apply_field(B,tau)^-1);
  demand(nd==16129 && nd^4<2^n, "guard or normalized threshold");
  demand(gcd(abs(norm(h)),nd)==1,"coordinate lines need h a unit mod d");
  demand(star(B)*H*B==matid(2), "hidden metric");
  demand(U*apply_field(U,tau)==matid(2) && U!=matid(2),"nontrivial cocycle");
  demand(star(U)*H*U==apply_field(H,tau),"Hermitian isometry");
  my(D=S^-1*U*apply_field(S,tau), T=(D-matid(2))*d/2);
  for(i=1,2,for(j=1,2,demand(denominator(lift(T[i,j]))==1,"dyadic residue")));
  demand(D==G^-1*apply_field(G,tau),"frame transport");
  demand(star(S)*H*S==star(G)*G,"original Gram");
  my(e=1-z, h2=z, G2=[1,0;h2,e], S2=B*G2/e);
  my(f=e*wconj(e), D2=S2^-1*U*apply_field(S2,tau));
  my(pr=(D2-matid(2))*tau(f)/2, du=(mattranspose(D2^-1)-matid(2))*f/2);
  for(i=1,2,for(j=1,2,demand(denominator(lift(pr[i,j]))==1 && denominator(lift(du[i,j]))==1,"ramified primal or dual residue")));
  demand(abs(norm(e))==2,"ramified guard norm");
  print("ramified guard norm 2, primal and dual residues verified");
  print("degree ",n,", guard norm ",nd,", strict rank-two threshold, nonidentity isometric cocycle and local residue verified");
}
run_dense();

\\ At the degree-four threshold each diagonal has two forced odd coefficients.
\\ Their four unit costs exhaust the squared coefficient cap; off-diagonals vanish.
run_closed_case() = {
  my(z=Mod(x,x^4+1), e=1-z, tau=(v->subst(lift(v),x,-z)));
  my(star=(v->subst(lift(v),x,z^-1)), s=e*tau(star(e)), f=e*star(e));
  my(candidates=0,cocycles=0);
  demand(s*star(s)==2 && abs(norm(e))==2,"closed cap normalization");
  forstep(a=-1,1,2,forstep(b=-1,1,2,forstep(c=-1,1,2,forstep(d=-1,1,2,
    my(v=a*z+b*z^3, w=c*z+d*z^3, u=v/s, h=w/s);
    demand(denominator(lift((v-tau(f))/2))==1 && denominator(lift((w-tau(f))/2))==1,"modulo twice the integral Hom");
    demand(u*star(u)==1 && h*star(h)==1,"Hermitian isometry");
    candidates++;
    if(u*tau(u)==1 && h*tau(h)==1,cocycles++);
  ))));
  demand(candidates==16 && cocycles==4,"closed cap list width");
  print("degree 4 closed cap: ",candidates," affine isometries, ",cocycles," cocycles");
}
run_closed_case();
