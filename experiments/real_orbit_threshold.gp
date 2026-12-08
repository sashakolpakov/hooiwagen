\\ Complete degree-16 free example and its two twisted-real children.
\\ Run: gp -q -f experiments/real_orbit_threshold.gp
run()={
  my(n=16,z=Mod('x,'x^n+1),p=97,f=1-z+z^6,barf=1-z^-1+z^-6);
  my(alpha=p/(f*barf),G=matrix(n,n,i,j,polcoef(lift(alpha*z^(j-i)),0)));
  my(J=matrix(n,n,i,j,polcoef(lift(z^j),i-1)));
  my(C=matrix(n,n,i,j,polcoef(lift(z^(1-j)),i-1)));
  if(denominator(G)!=1 || matdet(G)!=p^14 || qfsign(G)!=[n,0],
    error("invalid Gram"));
  my(full=qfminim(G),orbits=Set(concat(vector(2*n,j,z^(j-1)*f),
                                    vector(2*n,j,z^(j-1)*barf))));
  my(reps=vector(matsize(full[3])[2],j,Mod(Polrev(full[3][,j],'x),'x^n+1)));
  if(full[2]!=97 || full[1]!=64 || Set(concat(reps,-reps))!=orbits,
    error("unexpected full shell"));
  my(child=vector(2,k,my(V=matkerint(matid(n)-J^(k-1)*C)); qfminim(V~*G*V)[2]));
  if(child!=[116,98],error("unexpected twisted-real minima"));
  if(polcoef(lift(alpha*(1-z^5)*(1-z^-5)),0)!=98,error("missing cost-98 word"));
  print("degree ",n,", full squared minimum ",full[2],", signed minimizers ",full[1],
        ", even/odd twisted-real minima ",child,", normalized determinant^16 = 97^14");
};
run();
