\\ Run with gp -q -f experiments/complementary_norm_lift.gp .
\\ Exact finite replay of both relative norm selectors. Both ideals supply
\\ their own tags at the same cutoff. Direct square roots and F-line search
\\ are each compared with an independent parent enumeration.

default(parisize, 96000000);

check(ok, message) = if(!ok, error(message));
coeffs(a) = Vecrev(lift(a), degree)~;
element(v) = Mod(Polrev(v), modulus);
tower_sigma(a) = subst(lift(a), 'x, -root_z);
rho(a) = subst(lift(a), 'x, -1/root_z);
field_bar(a) = subst(lift(a), 'x, 1/root_z);
mulmat(a) = matrix(degree, degree, i, j, coeffs(a*root_z^(j-1))[i]);
prime_at(nf, p, a) = idealhnf(nf, p, 'x-a);

reduced(basis, metric) = {
  my(u=qflllgram(basis~*metric*basis));
  check(abs(matdet(u))==1, "basis reduction changed the lattice");
  basis*u;
};

\\ Rational triangular enumeration. PARI's qfminim is used only to propose
\\ an upper bound in shortest(); all exclusions here use integer square roots.
ball_visit(k, slack) = {
  if(k==0, if(ball_point!=0, ball_emit(ball_point)); return());
  my(offset=-ball_center[k]);
  for(j=k+1,#ball_point,offset+=ball_squares[k,j]*(ball_point[j]-ball_center[j]));
  my(a=numerator(offset), b=denominator(offset), w=ball_squares[k,k]);
  my(r=sqrtint(floor(slack*b^2/w)));
  for(v=ceil((-r-a)/b),floor((r-a)/b),
    ball_point[k]=v; ball_visit(k-1,slack-w*(v+offset)^2));
};

visit_ball(squares, center, cap, emit) = {
  ball_squares=squares; ball_center=center; ball_point=vector(#center)~;
  ball_emit=emit; if(cap>=0, ball_visit(#center,cap));
};

ball(squares, center, cap) = {
  ball_hits=List(); visit_ball(squares,center,cap,v->listput(ball_hits,v)); Vec(ball_hits);
};

shortest(basis, metric) = {
  my(b=reduced(basis,metric), gram=b~*metric*b, v=qfminim(gram,,1,2)[3][,1]);
  my(points=ball(qfgaussred(gram),0*v,v~*gram*v));
  my(cost=vector(#points,j,points[j]~*gram*points[j]), least=vecmin(cost));
  my(j=select(k->cost[k]==least,vector(#points,k,k)));
  [least, b*points[j[1]], #j, vector(#j,i,b*points[j[i]])];
};

fixed_lattice(b) = b*matkerint((rho_matrix-matid(degree))*b);

\\ The real quarter field has integral basis 1, half_root^j+half_root^(-j), 1<=j<d.
\\ In the parent power basis their leading even coefficients recover them.
quarter_coordinates(a) = vector(quarter_degree,j,polcoef(lift(a),2*(j-1)))~;
to_quarter(a) = {
  my(u=quarter_coordinates(a));
  check(quarter_basis*u==coeffs(a),"element outside the real quarter field");
  sum(j=1,quarter_degree,u[j]*quarter_powers[j]);
};
from_quarter(a) = subst(lift(a),'y,half_root+1/half_root);

\\ D has positive embeddings. Starting above sqrt(D), arithmetic Newton
\\ gives exact field lower bounds D/u. Rounding in the integral cosine
\\ basis loses at most 2d/256 at every embedding, allowed for explicitly.
lower_center(weighted_square, tag_energy) = {
  my(upper=sqrtint(ceil(quarter_degree*tag_energy))+1);
  for(iter=1,3,upper=(upper+weighted_square/upper)/2);
  my(raw=quarter_coordinates(weighted_square/upper));
  my(down=vector(quarter_degree,j,floor(256*raw[j])/256)~);
  down[1]-=2*quarter_degree/256;
  quarter_basis*down;
};

norm_key(t) = Vec(quarter_coordinates(t*field_bar(t)));

\\ Enumerate all s in N_sigma(I) through the common cap. For a fixed t,
\\ multiplication of v by root_z^2 preserves t and rotates s by half_root^2.
\\ Count every signed s, while retaining one square-root trial per such orbit.
record_standard(point) = {
  if(lex(point,-point)<0,return());
  standard_count+=2;
  my(s=element(standard_basis*point), key=norm_key(s), count);
  if(!mapisdefined(link_counts,key,&count),return());
  mapput(link_counts,key,count+2);
  my(orbit_key=Vec(coeffs(s)), rotated=s);
  for(j=2,degree/2,rotated*=half_root^2;
    my(v=Vec(coeffs(rotated))); if(lex(v,orbit_key)<0,orbit_key=v));
  if(!mapisdefined(standard_orbits,orbit_key),
    mapput(standard_orbits,orbit_key,1);
    mapput(standard_by_norm,key,concat(mapget(standard_by_norm,key),[s])));
};

direct_square_roots(t,h,companions,cap) = {
  for(j=1,#companions,
    my(s=companions[j], square=h*s/field_bar(t), root);
    if(!nfeltissquare(parent_nf,square,&root),next);
    my(v=nfbasistoalg(parent_nf,root), point=coeffs(v));
    if(denominator(parent_inverse*point)!=1 || v*field_bar(v)!=h,next);
    if(v*rho(v)!=t || v*tower_sigma(v)!=s,next);
    my(energy=point~*parent_metric*point);
    if(energy<=0 || energy>cap,next);
    check(v^2==square && energy==coeffs(alpha*h)[1],"field root or parent energy");
    if(!mapisdefined(joint_words,Vec(point)),
      for(k=1,2*degree,mapput(joint_words,Vec(coeffs(v)),energy); v*=root_z)));
};

\\ Recover F-lines for a sign-representative t. Multiplying a parent word
\\ by root_z negates t and preserves its length, so one sign suffices for SVP.
process_tag(tag, cap, lines) = {
  my(t=element(tag), product=t*field_bar(t), wt=alpha*t, wt_energy=coeffs(wt)~*coeffs(wt));
  my(companions=mapget(standard_by_norm,norm_key(t)));
  my(center=lower_center(alpha^2*product,wt_energy), excess=cap-center[1]);
  if(excess<0,return(lines));
  \\ For each admissible H=alpha*P_F(v*vbar), all (H-center)_i >= 0;
  \\ their mean <= excess, hence mean-square <= d*excess^2.
  my(shift=quarter_left_inverse*center);
  my(candidates=ball(quarter_squares,shift,quarter_degree*excess^2));
  my(pmod=vector(quarter_degree,j,lift(subst(lift(product),'x,split_roots[j]))));
  my(qq=to_quarter(product));
  for(i=1,#candidates,
    my(mean_h=quarter_trace_row*candidates[i]); if(mean_h<=0 || mean_h>cap,next);
    \\ If (u^2-product)/real_theta^2 is a field square, its reductions are squares.
    my(values=quarter_mod_matrix*candidates[i], passes=1);
    for(j=1,quarter_degree,
      if(!is_split_square[1+(values[j]^2-pmod[j])%split_prime],passes=0;break));
    if(!passes,next);
    my(u=element(unweighted_quarter*candidates[i]));
    my(delta=(to_quarter(u)^2-qq)/(quarter_generator+2), root);
    if(!nfeltissquare(quarter_nf,delta,&root),next);
    my(off=real_theta*from_quarter(nfbasistoalg(quarter_nf,root)));
    forstep(sign=-1,1,2,
      if(sign==1 && off==0,next);
      my(h=u+sign*off);
      check(h*rho(h)==product,"quadratic completion failed");
      direct_square_roots(t,h,companions,cap);
      my(k=t/rho(h)); if(k*tower_sigma(k)!=1,next);
      my(d=if(k==-1,root_z,1+k)); check(d/tower_sigma(d)==k,"Hilbert-90 line failed");
      my(key=Vec(coeffs(k)));
      if(!mapisdefined(lines,key),mapput(lines,key,d))));
  lines;
};

run_case(n,p,a,ratio_case) = {
  degree=n; quarter_degree=n/4; modulus='x^n+1; root_z=Mod('x,modulus);
  half_root=root_z^2; real_theta=root_z+1/root_z; my(nf=nfinit(modulus), ai=lift(1/Mod(a,p)));
  parent_nf=nf;
  my(ii=idealmul(nf,prime_at(nf,p,a),prime_at(nf,p,p-ai)));
  if(ratio_case,ii=idealdiv(nf,ii,idealmul(nf,prime_at(nf,p,ai),prime_at(nf,p,p-a))));
  my(zk=matrix(n,n,i,j,polcoef(nf.zk[j],i-1)), parent=zk*ii);
  parent_inverse=parent^-1;
  check(denominator(parent~*parent)==1,"canonical Hermitian values must be integral");
  rho_matrix=matrix(n,n,i,j,coeffs(rho(root_z^(j-1)))[i]);
  my(sigma_matrix=matdiagonal(vector(n,i,(-1)^(i-1))));
  check(denominator(parent^-1*rho_matrix*parent)==1,"ideal is not rho-stable");
  my(child=fixed_lattice(parent), square_child=fixed_lattice(zk*idealpow(nf,ii,2)));
  check(abs(matdet(matconcat([child,mulmat(root_z)*child])))==abs(matdet(parent)),"extended ideal index");
  alpha=1+0*root_z;
  if(ratio_case,
    my(b=-6+root_z^2-root_z^30-2*root_z^4+2*root_z^28-2*root_z^6+2*root_z^26+root_z^8-root_z^24+2*root_z^12-2*root_z^20+root_z^14-root_z^18);
    check(field_bar(b)==b && tower_sigma(b)==b,"metric weight outside quarter field"); alpha=1+b^2);
  my(metric=mulmat(alpha), single=shortest(child,metric), incumbent=single[1]);
  parent_metric=metric;
  my(square_metric=metric^2, first=shortest(square_child,square_metric));
  my(source=reduced(square_child,square_metric), source_gram=source~*square_metric*source);
  my(raw=ball(qfgaussred(source_gram),vector(n/2)~,2*first[1]));
  my(tags=select(v->lex(v,-v)>0,raw)); check(2*#tags==#raw,"missing norm sign partner");

  quarter_basis=matrix(n,quarter_degree,i,j,coeffs(if(j==1,1+0*root_z,half_root^(j-1)+half_root^(-(j-1))))[i]);
  my(w=half_root+1/half_root); quarter_nf=nfinit(minpoly(w,'y)); quarter_generator=Mod('y,quarter_nf.pol);
  quarter_powers=vector(quarter_degree,j,if(j==1,1,if(j==2,quarter_generator,0)));
  if(quarter_degree>=3,quarter_powers[3]=quarter_generator^2-2);
  for(j=4,quarter_degree,quarter_powers[j]=quarter_generator*quarter_powers[j-1]-quarter_powers[j-2]);
  weighted_quarter=reduced(metric*quarter_basis,matid(n));
  unweighted_quarter=metric^-1*weighted_quarter; quarter_trace_row=weighted_quarter[1,];
  my(qg=weighted_quarter~*weighted_quarter);
  quarter_left_inverse=qg^-1*weighted_quarter~; quarter_squares=qfgaussred(qg);
  split_prime=257; my(pr=split_prime, omega=znprimroot(pr)^((pr-1)/(2*n)));
  split_roots=vector(quarter_degree,j,omega^(2*j-1));
  is_split_square=vector(pr,j,issquare(Mod(j-1,pr)));
  quarter_mod_matrix=matrix(quarter_degree,quarter_degree,i,j,
    lift(subst(Polrev(unweighted_quarter[,j]),'x,split_roots[i])));

  my(sigma_ideal=idealhnf(nf,zk^-1*sigma_matrix*parent));
  my(extended_norm=zk*idealmul(nf,ii,sigma_ideal));
  my(standard=extended_norm*matkerint((matid(n)-sigma_matrix)*extended_norm));
  check(matsize(standard)[2]==n/2,"standard norm ideal dimension");
  standard_basis=reduced(standard,square_metric); standard_count=0;
  link_counts=Map(); standard_by_norm=Map(); standard_orbits=Map(); joint_words=Map();
  my(keys=vector(#tags,j,norm_key(element(source*tags[j]))));
  for(j=1,#keys,mapput(link_counts,keys[j],0);mapput(standard_by_norm,keys[j],[]));
  visit_ball(qfgaussred(standard_basis~*square_metric*standard_basis),
    vector(n/2)~,2*first[1],record_standard);
  my(linked_pairs=0, matched_tags=0);
  for(j=1,#keys,my(count=mapget(link_counts,keys[j]));
    check(count==(n/2)*#mapget(standard_by_norm,keys[j]),"incomplete standard norm orbit");
    linked_pairs+=count; if(count,matched_tags++));
  my(lines=Map()); for(j=1,#tags,lines=process_tag(source*tags[j],incumbent,lines));
  my(pairs=Mat(lines), best=incumbent, best_source=0);
  for(j=1,matsize(pairs)[1],
    my(d=pairs[j,2], k=d/tower_sigma(d));
    my(sub=parent*matkerint((matid(n)-mulmat(k)*sigma_matrix)*parent));
    check(matsize(sub)[2]==n/2,"incorrect F-line dimension");
    my(answer=shortest(sub,metric), x=element(answer[2]));
    check(denominator(parent^-1*answer[2])==1 && x/tower_sigma(x)==k,"lift outside parent or line");
    check(answer[2]~*metric*answer[2]==answer[1],"incorrect original energy");
    if(answer[1]<best || !best_source,best=min(best,answer[1]);
      if(answer[1]==best,my(wt=coeffs(alpha*x*rho(x))); best_source=wt~*wt)));
  my(independent=shortest(parent,metric));
  check(best==independent[1] && best_source,"norm list did not cover a shortest word");
  my(direct=Mat(joint_words));
  check(matsize(direct)[1]>0,"no direct square-root words");
  my(root_min=vecmin(direct[,2]), indices=select(j->direct[j,2]==root_min,vector(matsize(direct)[1],j,j)));
  my(direct_set=Set(vector(#indices,j,direct[indices[j],1])));
  my(parent_set=Set(vector(independent[3],j,Vec(independent[4][j]))));
  check(root_min==independent[1] && direct_set==parent_set,"direct roots differ from the complete parent minimum shell");
  my(winner_tags=List());
  for(j=1,independent[3],my(v=element(independent[4][j]), t=coeffs(v*rho(v)));
    listput(winner_tags,Vec(if(lex(t,-t)>0,t,-t))));
  winner_tags=Set(Vec(winner_tags)); check(#winner_tags==1,"different winner norm classes");
  my(winner=winner_tags[1]~, wt=metric*winner);
  check(wt~*wt==best_source && best_source>first[1],"winner norm was lower-ideal shortest");
  check(sum(j=1,#tags,source*tags[j]==winner || source*tags[j]==-winner)==1,"source omitted winning norm");
  my(observed=[#tags,#lines,incumbent,first[1],best,best_source,independent[3]]);
  check(observed==if(ratio_case,[256,40,107,3527,105,6559,128],[4,3,5,19,5,33,16]),"fixture counts");
  check([standard_count,matched_tags,linked_pairs]==if(ratio_case,[96832,83,5344],[32,4,32]),"joint norm counts");
  print("degree=",n," norm_candidates=enumerated_from_lower_ideal supplied_norms=0 source_min=",first[1],
        " source_cap=",2*first[1]," norm_sign_pairs=",#tags," fixed_min=",incumbent,
        " recovered_F_lines=",#lines," best=",best," winning_norm_energy=",best_source,
        " independent_parent_min=",independent[1]," parent_minimizers=",independent[3],
        " parent_minimizer_norm_sign_pairs=",#winner_tags,
        " enumerated_standard_norms=",standard_count," matched_complementary_sign_pairs=",matched_tags,
        " linked_pairs=",linked_pairs," direct_root_min=",root_min," direct_minimizers=",#direct_set);
};

run_case(8,17,3,0);
run_case(32,193,94,1);
