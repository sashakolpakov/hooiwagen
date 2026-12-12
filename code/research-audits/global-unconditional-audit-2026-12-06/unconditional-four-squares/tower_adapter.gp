\\ Exact replay for SATURATED_COEFFICIENT_EMBEDDING.md.
\\ Run: gp -q experiments/dyadic_four_squares.gp
\\ F_d inside Q(zeta_16), for d=1,2,4.  All arithmetic is rational.
top_d = 4;
pol = 'x^(2*top_d) + 1;
zz = Mod('x, pol);
calls = vector(3);
splits = vector(3);
normal_steps = 0;

require(b, msg) = if(!b, error(msg));
basis(d) = concat([1], vector(d-1,j,zz^(j*top_d/d)+zz^(-j*top_d/d)));
coords(a,d) = vector(d,j,polcoef(lift(a),(j-1)*top_d/d));
involution(a,d) = subst(lift(a),'x,zz^(1+2*d));
quart_norm(v) = sum(j=1,4,v[j]^2);
quart_bar(v) = [v[1],-v[2],-v[3],-v[4]];
quart_mul(u,v) = {
  my(a=u[1], b=u[2], c=u[3], h=u[4], w=v[1], x=v[2], y=v[3], z=v[4]);
  [a*w-b*x-c*y-h*z, a*x+b*w+c*z-h*y,
   a*y-b*z+c*w+h*x, a*z+b*y-c*x+h*w]
};
field_norm(a,d) = {
  my(bs=basis(d));
  matdet(matrix(d,d,i,j,coords(a*bs[j],d)[i]))
};
denom_coords(v,d) = denominator(concat(apply(a->coords(a,d),v)));
bitlen(z) = if(z,logint(abs(z),2)+1,0);

\\ Isolated adapter: unconditional Section 4 randomized integer leaves.
four_leaf_counter = 0;
four_integer(m) = {
  four_leaf_counter++;
  extern(Str("/Users/sasha/.venvs/global/bin/python3 -B /Users/sasha/morerumor/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/leaf_worker.py ", m, " --seed ", 202612070413+four_leaf_counter,
             " --record ", "/Users/sasha/morerumor/research-audits/global-unconditional-audit-2026-12-06/unconditional-four-squares/frozen_run/leaves/leaf_", four_leaf_counter, ".json"))
};

\\ Normalize a supplied four-square solution for an integral field element.
\\ D is an algebraic denominator after a reflection. No reduction/cancellation
\\ of (P,D) is required; its absolute field norm is what must decrease.
normalize_integral(a,v,d,show=0) = {
  require(quart_norm(v)==a,"invalid initial solution");
  my(k=4*d, scale=(2^k*64*d)^(k+1), D=denom_coords(v,d), P=D*v);
  my(bs=basis(d), ns=0, bit_history=List());
  listput(bit_history, bitlen(field_norm(D,d)));
  while(1,
    my(coeff=concat(apply(b->coords(b,d),v)));
    my(H=matid(k+1));
    H[1,1]=1/scale;
    for(i=1,k,H[1+i,1]=coeff[i]);
    my(T=qflll(H*denominator(H)), col=T[,1], q=col[1]);
    require(q!=0,"LLL gave q=0");
    if(q<0,col=-col; q=-q);
    require(q<scale,"LLL denominator bound");
    my(p=vector(4,j,-sum(i=1,d,col[1+(j-1)*d+i]*bs[i])));
    my(err=q*v-p);
    if(err==[0,0,0,0],
      require(quart_norm(p)==q^2*a,"final norm identity");
      if(show,print("  field-norm denominator bits: ",Vec(bit_history),
                    "; reflections=",ns,", final rational q=",q));
      return(p/q));
    for(j=1,4,
      my(b=coords(err[j],d));
      require(abs(b[1])+2*sum(i=2,d,abs(b[i]))<1/8,"embedding error bound"));
    my(Delta=quart_norm(p)-a*q^2, B=sum(i=1,4,P[i]*p[i])-a*D*q);
    my(Dnext=Delta*D-2*B*q, Pnext=Delta*P-2*B*p);
    require(Dnext==D*quart_norm(err),"reflection denominator identity");
    require(denom_coords(concat(Pnext,[Dnext]),d)==1,"integrality lost");
    require(quart_norm(Pnext)==a*Dnext^2,"homogeneous norm identity");
    my(newnorm=abs(field_norm(Dnext,d)));
    require(newnorm>0 && 16^d*newnorm<abs(field_norm(D,d)),"no strict descent");
    P=Pnext; D=Dnext; v=P/D; ns++; normal_steps++;
    listput(bit_history,bitlen(newnorm)));
};

four_tower(delta,d) = {
  my(level=valuation(d,2)+1);
  calls[level]++;
  if(d==1,
    my(r=coords(delta,1)[1]);
    require(r==delta && r>0,"invalid rational base");
    return(four_integer(numerator(r)*denominator(r))/denominator(r)));
  my(tau=involution(delta,d), ans);
  if(delta==tau,
    ans=four_tower(delta,d/2),
    splits[level]++;
    my(u=four_tower(delta*tau,d/2));
    my(h=delta+tau+2*u[1]);
    require(involution(h,d)==h,"trace outside lower field");
    my(v=four_tower(h,d/2));
    ans=quart_mul(u+[delta,0,0,0],quart_bar(v))/h);
  require(quart_norm(ans)==delta,"tower norm identity");
  my(c=denom_coords([delta],d));
  normalize_integral(c^2*delta,c*ans,d)/c
};

run() = {
  my(d=4, t=basis(d)[2], delta=4+t);
  require(poldegree(minpoly(delta))==4,"target has smaller degree");
  my(v=four_tower(delta,d));
  require(quart_norm(v)==delta,"quartic norm identity");
  print("degree 4 target 4+zeta_16+zeta_16^-1; exact equality verified");
  print("  calls for d=(1,2,4): ",calls,"; nontrivial splits: ",splits);
  print("  common rational denominator=",denom_coords(v,d),
        "; reflection steps during recursion=",normal_steps);

  \\ Rotate the solution by an explicitly norm-one rational quaternion.
  my(big=2^650+7, rot=[big^2-1,2*big,0,0]/(big^2+1));
  my(tilted=quart_mul(v,rot), start_count=normal_steps);
  require(quart_norm(tilted)==delta,"large-denominator rotation");
  print("same quartic target, supplied solution with denominator bits=",
        bitlen(denom_coords(tilted,d)));
  my(w=normalize_integral(delta,tilted,d,1));
  require(normal_steps>start_count && quart_norm(w)==delta,"stress case failed");
  print("all exact checks passed")
};
run();

\\ Additional frozen high-height targets. Return exact coefficient certificates.
emit_field(label,delta,v) = {
  print("FIELD ", [label, vector(8,k,Str(polcoef(lift(delta),k-1))),
        vector(4,j,vector(8,k,Str(polcoef(lift(v[j]),k-1))))])
};
run_added() = {
  my(delta=(2^128+51)/(2^64+13), v, begin_calls=calls,
     begin_splits=splits, begin_steps=normal_steps, begin_leaves=four_leaf_counter);
  v=four_tower(delta,1);
  require(quart_norm(v)==delta,"large rational identity");
  emit_field("large_rational",delta,v);
  print("ADAPTER_RATIONAL_WORK ", [calls-begin_calls,splits-begin_splits,
        normal_steps-begin_steps,four_leaf_counter-begin_leaves]);
  delta=2^160+basis(4)[2];
  require(poldegree(minpoly(delta))==4,"high target has smaller degree");
  begin_calls=calls; begin_splits=splits;
  begin_steps=normal_steps; begin_leaves=four_leaf_counter;
  v=four_tower(delta,4);
  require(quart_norm(v)==delta,"high quartic norm identity");
  emit_field("nonrational_quartic",delta,v);
  print("ADAPTER_QUARTIC_WORK ", [calls-begin_calls,splits-begin_splits,
        normal_steps-begin_steps,four_leaf_counter-begin_leaves]);
  print("ADAPTER_ALL_CHECKS_PASSED")
};
run_added();
