\\ Run from the repository root: gp -q -f -s 256000000 experiments/reversible_hidden_chart.gp
\\ Only the scrambled Gram and marked scalar action enter recover_chart.
\\ Exact small-dimensional ball enumeration substitutes for Lenstra--Silverberg.
read("experiments/exact_gram_ball.gp");
check(ok,message)=if(!ok,error(message));
element(v)=Mod(Polrev(v,'z),pol);
coeffs(x)=Vecrev(lift(x),degree)~;
conj_elt(x)=subst(lift(x),'z,root_z^-1);
mult(x)=matrix(degree,degree,i,j,coeffs(x*root_z^(j-1))[i]);
bar_ideal(I)=idealhnf(field,to_power^-1*conj_matrix*to_power*I);
integer_intersection(I)=1/content(I^-1*nfalgtobasis(field,1));

set_field(n)={
  degree=n; pol='z^n+1; root_z=Mod('z,pol); field=nfinit(pol);
  to_power=matrix(n,n,i,j,polcoef(field.zk[j],i-1));
  conj_matrix=matrix(n,n,i,j,coeffs(root_z^(1-j))[i]);
};

make_ideal(p,roots)={
  my(I=matid(degree));
  for(j=1,#roots,I=idealmul(field,I,idealhnf(field,p,'z-roots[j])));
  I;
};

defining_polynomial(J,p)={
  my(g=Mod(1,p)*pol,basis=to_power*J);
  for(j=1,degree,g=gcd(g,Mod(1,p)*Polrev(basis[,j],'z)));
  lift(g/pollead(g));
};

\\ Finite substitute for prescribed-norm enumeration on the small mixed
\\ cofactor. Verify each candidate without choosing an orientation in advance.
mixed_charts(I,alpha,scale,written,F,V)={
  my(M=idealdiv(field,I,F),mb=to_power*M,points=ball(mb~*mult(alpha)*mb,scale));
  my(models=List(),charts=List());
  for(i=1,#points,
    my(z=element(mb*points[i]));
    if(!z || alpha*z*conj_elt(z)!=scale,next);
    my(J=idealdiv(field,I,z));
    if(denominator(J)!=1 || denominator(J^-1*F)!=1,next);
    if(idealmul(field,J,bar_ideal(J))!=V || setsearch(Set(Vec(models)),J),next);
    listput(models,J);listput(charts,mult(1/z)*written));
  check(#models>0,"verified mixed chart");
  [Vec(models),Vec(charts),#points];
};

recover_chart(G,T)={
  my(n=matsize(G)[1]); set_field(n);
  check(T^n==-matid(n) && T~*G*T==G,"marked isometry");
  my(orbit=matid(n));
  for(j=2,n,orbit[,j]=T*orbit[,j-1]);
  my(written=orbit^-1,I=idealhnf(field,to_power^-1*written));
  my(alpha=element((orbit~*G*orbit)[,1]));
  check(alpha==conj_elt(alpha) && written~*mult(alpha)*written==G,"normalized trace metric");
  my(value=idealmul(field,alpha,idealmul(field,I,bar_ideal(I))));
  my(scale=content(value),V=value/scale,p);
  check(issquare(integer_intersection(V),&p) && isprime(p) && p%(2*n)==1,
        "recover split p from primitive value ideal");
  my(F=idealadd(field,V,p),A=idealdiv(field,V,F));
  my(middle=idealdiv(field,F,A),g=defining_polynomial(F,p));
  check(F==bar_ideal(F) && A==bar_ideal(A) && denominator(middle)==1,
        "conjugate-stable valuation layers");
  if(middle!=matid(n),
    my(charts=if(idealnorm(field,middle)<2^n,mixed_charts(I,alpha,scale,written,F,V),[]));
    return([scale,p,g,defining_polynomial(middle,p),charts]));
  check(idealmul(field,F,F)==V,"recover the literal square root ideal");
  my(M=idealdiv(field,I,F),mb=to_power*M,mgram=mb~*mult(alpha)*mb);
  my(points=ball(mgram,scale),unit_count=0,chart);
  for(j=1,#points,
    my(z=element(mb*points[j]));
    if(!z || alpha*z*conj_elt(z)!=scale,next);
    check(idealhnf(field,z)==M,"prescribed generator");
    unit_count++;
    if(unit_count==1,chart=mult(1/z)*written));
  check(unit_count==2*n && #points==1+2*n,"cube unit shell");
  check(idealhnf(field,to_power^-1*chart)==F &&
        scale*chart~*chart==G && chart*T==mult(root_z)*chart,
        "recover physical marked isometry");
  [scale,p,g,1,F,chart,unit_count];
};

\\ PARI supplies a short incumbent; exact rational LDL covers that whole
\\ radius, returning every minimizer and guarding against a poor incumbent.
shortest_shell(G)={
  my(q=G/content(G),u=qflllgram(q),ans=qfminim(u~*q*u,,1,2));
  my(seed=u*ans[3][,1],all=select(v->v!=0,ball(G,seed~*G*seed)));
  my(lengths=vector(#all,i,all[i]~*G*all[i]),best=vecmin(lengths));
  [best,select(v->v~*G*v==best,all)];
};

fixture(n,p,full_pairs,singletons,scale)={
  set_field(n);
  my(w=znprimroot(p)^((p-1)/(2*n)));
  my(exps=Set(concat(concat(full_pairs,vector(#full_pairs,j,2*n-full_pairs[j])),singletons)));
  my(roots=Set(vector(#exps,j,lift(w^exps[j]))),J=make_ideal(p,roots));
  my(shear=matid(n));
  for(j=1,n-1,shear[,j]+=(-1)^j*(1+j%3)*shear[,j+1]);
  shear[,n]+=2*shear[,2];shear[,1]-=shear[,n];
  my(hidden=to_power*J*shear,Gram=scale*hidden~*hidden,action=hidden^-1*mult(root_z)*hidden);
  check(abs(matdet(shear))==1 && denominator(action)==1,"scrambled lattice");
  my(out=recover_chart(Gram,action));
  check(out[1]==scale && out[2]==p,"blind scale and modulus");
  my(envelope=Set(concat(exps,vector(#exps,j,2*n-exps[j]))));
  my(extract=poly->Set(select(i->subst(poly,'z,w^i)==0,vector(n,j,2*j-1))));
  check(extract(out[3])==envelope,"recovered check envelope");
  if(#singletons,
    my(asym=Set(concat(singletons,vector(#singletons,j,2*n-singletons[j]))));
    check(extract(out[4])==asym,"asymmetric locations and no others");
    print("mixed n=",n," p=",p," scale=",scale," asymmetric exponents=",asym);
    if(#out[5],
      my(models=out[5][1],maps=out[5][2]);
      check(setsearch(Set(models),J),"actual check ideal among blind models");
      my(direct=shortest_shell(Gram));
      for(j=1,#models,
        my(chart=maps[j],basis=to_power*models[j],local=shortest_shell(basis~*basis));
        check(scale*chart~*chart==Gram && chart*action==mult(root_z)*chart &&
              Set(vector(#local[2],k,chart^-1*basis*local[2][k]))==Set(direct[2]),
              "transport whole mixed shell"));
      print("  norm-ball points=",out[5][3]," distinct verified models=",#models,
            " physical minimum=",direct[1]," minimizers=",#direct[2]));
    return());
  my(basis=to_power*out[5],chart=out[6],local=shortest_shell(basis~*basis));
  my(written=Set(vector(#local[2],i,chart^-1*basis*local[2][i])));
  check(denominator(written)==1,"integral physical witnesses");
  my(direct=shortest_shell(Gram));
  check(out[1]*local[1]==direct[1] && written==Set(direct[2]),"whole input-Gram shell");
  print("reversible n=",n," p=",p," scale=",scale," check exponents=",exps,
        " unitary charts=",out[7]," coefficient minimum=",local[1],
        " physical minimum=",direct[1]," minimizers=",#written);
};

fixture(16,97,[1,5,11],[],11/13);
fixture(32,193,[3,11],[],17/15);
fixture(16,97,[1,11],[7,13],19/7);
fixture(16,97,[3,9],[13],5/9);
quit;
