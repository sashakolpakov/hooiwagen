\\ Exact child search for repeated modular comparisons. Run with gp -q.
\\ Features use elements of Q[X]/(X^n+1); offsets are distinct and start at 0.

window_basis(n, p, omega, features, offsets) = {
  my(z = Mod(x, x^n+1), r = #features, s = #offsets);
  if(!r || s<=r || offsets[1]!=0 || offsets[s]>=n/2, error("invalid window size"));
  for(j=2,s,if(offsets[j]<=offsets[j-1],error("offsets must increase")));
  my(powers = vector(s, j, lift(Mod(5, 2*n)^offsets[j])));
  my(rows = matrix(s, r, j, i, subst(lift(features[i]), x, z^powers[j])));
  my(relations = matker(rows~));
  if(matsize(relations)[2] == 0, error("window has no left relation"));
  my(a = relations[,1], op = matrix(n, n));
  for(j = 0, n-1,
    my(image = lift(sum(i = 1, s, a[i] * z^((powers[i]*j)%(2*n)))));
    op[,j+1] = vector(n, i, polcoef(image, i-1))~;
  );
  my(kernel = matkerint(denominator(op)*op), d = matsize(kernel)[2]);
  if(d > 2*vecmax(offsets), error("difference-operator dimension bound failed"));
  if(d == 0, return(kernel));

  \\ Impose the original ideal exactly, inside the saturated integer kernel.
  my(evals = vector(n, j, lift(Mod(omega,p)^(j-1))) * kernel);
  my(congruence = Mat(concat(evals, [-p])));
  my(lifts = matkerint(congruence));
  my(basis = kernel * lifts[1..d,]);
  return(basis*qflll(basis,1));
};

\\ Enumerate an exact rational Gram-Schmidt ellipsoid. At a leaf all entries
\\ of the physical vector are integers. The initial cap can be any integer.
window_visit(basis, upper, diag, i, coeffs, spent, best) = {
  if(i == 0,
    if(spent > 0 && spent < best[1], return([spent, basis*coeffs~]));
    return(best)
  );
  my(offset = sum(j=i+1,#coeffs,upper[i,j]*coeffs[j]));
  my(remaining = (best[1]-1-spent)/diag[i]);
  if(remaining < 0, return(best));
  my(den = denominator(offset), num = numerator(offset));
  my(radius = sqrtint(floor(remaining*den^2)));
  for(t = ceil((-radius-num)/den), floor((radius-num)/den),
    coeffs[i] = t;
    best = window_visit(basis,upper,diag,i-1,coeffs,spent+diag[i]*(t+offset)^2,best);
  );
  return(best);
};

window_min(basis, cap) = {
  my(d = matsize(basis)[2]);
  if(d == 0, return([cap+1, []]));
  my(gram = basis~*basis, v = qfgaussred(gram,1));
  my(result = window_visit(basis,v[1],v[2],d,vector(d),0,[min(cap+1,gram[1,1]+1),[]]));
  if(!#result[2], return([cap+1, []]));
  if(result[1] != result[2]~*result[2], error("energy verification failed"));
  return(result);
};

window_fixture() = {
  my(n=32, a=132, p=a^n+1, cap=a^2+1, z=Mod(x,x^n+1));
  if(!isprime(p) || znorder(Mod(a,p))!=2*n, error("invalid split prime"));
  my(features=[1+z^(1+n/4), z], w=5, r=#features);
  \\ In each length-five window the fourth-root twist z^(n/4) alternates
  \\ between two values. Every window therefore has three agreeing rows.
  my(minor_bound = 12*(1+sqrtint(n*cap)));
  if(p^ceil(n/binomial(w,r+1)) <= minor_bound^n, error("insufficient lifting margin"));
  my(best=cap+1, winning=[], direct=0, tested=0);
  for(j=1,w-2, for(k=j+1,w-1,
    my(offsets=[0,j,k], basis=window_basis(n,p,a,features,offsets));
    my(result=window_min(basis,cap));
    tested++;
    if(j==1 && k==2, direct=result[1]);
    if(result[1]<best,
      if(subst(Polrev(Vec(result[2])),x,a)%p, error("native congruence failed"));
      best=result[1]; winning=offsets;
    );
  ));
  if(direct<=cap || best!=cap, error("unexpected child minima"));
  print("PASS: ", tested, " window patterns, consecutive offsets miss the minimum, ",
        "winning offsets ", winning, ", squared minimum ", best);
};

iferr(window_fixture(), E, print(E); quit(1));

dual_residue_fixture() = {
  my(n=8, p=17, omega=3, pole=lift(Mod(omega,p)^(-1)), z=Mod(x,x^n+1));
  my(checks=0);
  for(c=1,p-1,
    my(num=Polrev(vector(n,j,centerlift(Mod(c*omega^(j-1),p)))));
    my(cleared=lift((z-pole)*Mod(num,x^n+1)/p));
    if(denominator(cleared)!=1, error("fractional feature has an extra pole"));
    for(j=0,n-1,
      my(root=lift(Mod(omega,p)^(2*j+1)), value=subst(num,x,root));
      if(root==pole, if(value%p==0,error("missing pole")); next);
      my(correction=lift(Mod((root^n+1)/p,p)/Mod(n*root^(n-1),p)));
      my(lifted=root-p*correction, numerator_value=subst(num,x,lifted));
      if((lifted^n+1)%p^2 || numerator_value%p, error("invalid Hensel lift"));
      my(residue=Mod(numerator_value/p,p));
      if(residue*(root-pole)!=Mod(subst(cleared,x,root),p),error("invalid residue"));
      checks++;
    );
  );
  print("PASS: ", checks, " dual-feature residues verified after clearing the one pole");
};

iferr(dual_residue_fixture(), E, print(E); quit(1));
