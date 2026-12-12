\\ Run from the repository root: gp -q -f -s 256000000 experiments/hidden_envelope_chart.gp
\\ Only (G,J,F) enter recover_chart. The marked field and its integral basis are public.
\\ The exact ellipsoid search is a finite stand-in for quantum norm completion.
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
coordinates(a)=Vecrev(lift(a),degree)~;
element(v)=Mod(Polrev(v,'z),pol);
conjugate_element(a)=subst(lift(a),'z,root_z^-1);
multiply(a)=matrix(degree,degree,i,j,coordinates(a*root_z^(j-1))[i]);
conjugate_ideal(I)=idealhnf(field,to_power^-1*bar_matrix*to_power*I);
rational_content(I)=1/content(I^-1*nfalgtobasis(field,1));

setup(n)={
  degree=n;pol='z^n+1;root_z=Mod('z,pol);field=nfinit(pol);
  to_power=matrix(n,n,i,j,polcoef(field.zk[j],i-1));
  bar_matrix=matrix(n,n,i,j,coordinates(root_z^(1-j))[i]);
};

\\ Increase the exact search radius until a nonzero word appears. Take the
\\ rational determinant scale as the initial energy for these self-dual codes.
minimum_shell(gram,step)={
  my(cap=step,words=select(v->v!=0,ball(gram,cap)));
  while(#words==0,cap+=step;words=select(v->v!=0,ball(gram,cap)));
  my(costs=vector(#words,j,words[j]~*gram*words[j]),best=vecmin(costs));
  [best,#select(c->c==best,costs)];
};

check_ideal(p,root_,exponents)={
  my(I=matid(degree));
  for(i=1,#exponents,my(r=lift(root_^exponents[i]));
    I=idealmul(field,I,idealhnf(field,p,'z-r)));
  I;
};

recover_chart(gram,action,envelope)={
  my(n=degree,p=rational_content(envelope),primitive=znprimroot(p)^((p-1)/(2*n)));
  check(isprime(p) && primitive^n==-1,"split rational prime from envelope");
  my(orbit=matid(n));
  for(j=2,n,orbit[,j]=action*orbit[,j-1]);
  my(written=orbit^-1,I=idealhnf(field,to_power^-1*written));
  my(alpha=element((orbit~*gram*orbit)[,1]));
  check(alpha==conjugate_element(alpha) && written~*multiply(alpha)*written==gram,
        "recover hidden rational Hermitian Gram from cyclic basis");
  my(V=idealdiv(field,I,envelope),basis=to_power*V,GV=basis~*multiply(alpha)*basis);
  my(nu=idealmul(field,alpha,idealmul(field,V,conjugate_ideal(V))));
  my(c=rational_content(nu),X);
  check(issquare(c^n/matdet(GV),&X) && denominator(X)==1 && X^2<2^n,
        "prescribed cofactor and norm-completion threshold");
  my(points=ball(GV,c),models=List(),ncharts=0);
  for(j=1,#points,
    my(w=element(basis*points[j]));
    if(!w || alpha*w*conjugate_element(w)!=c,next);
    ncharts++;
    my(K=idealdiv(field,I,w));
    if(denominator(K)!=1 || matdet(K)!=p^(n/2) || denominator(K^-1*envelope)!=1,next);
    my(exps=List(),power_basis=to_power*K);
    forstep(u=1,2*n-1,2,
      my(t=primitive^u,ev=vector(n,j,t^(j-1))*power_basis);
      if(ev==0*ev,listput(exps,u)));
    exps=Vec(exps);
    if(#exps!=n/2 || #setintersect(Set(exps),Set(vector(#exps,j,2*n-exps[j])))>0,next);
    check(check_ideal(p,primitive,exps)==K,"reconstruct candidate from roots");
    if(!setsearch(Set(Vec(models)),exps),listput(models,exps)));
  models=Set(Vec(models));check(#models>0,"a valid recovered model");
  my(common=0);
  for(j=1,#models,
    my(t=to_power*check_ideal(p,primitive,models[j]),s=minimum_shell(c*t~*t,c*p));
    if(common==0,common=s,check(common==s,"all recovered models agree on shell")));
  [c,X,#points,ncharts,models,common];
};

fixture(n,p,ambiguous,switched,scale)={
  setup(n);
  my(root_=znprimroot(p)^((p-1)/(2*n)),base=vector(n/2,j,2*j-1));
  my(add=vector(#ambiguous,j,2*n-ambiguous[j]),allowed=setunion(Set(base),Set(add)));
  my(planted=Set(concat(setminus(Set(base),Set(switched)),vector(#switched,j,2*n-switched[j]))));
  my(F=check_ideal(p,root_,allowed),K=check_ideal(p,root_,planted));
  my(shear=matid(n));
  for(j=1,n-1,shear[,j]+=(-1)^j*shear[,j+1]);
  shear[,n]+=shear[,2];
  my(secret=to_power*K*shear,G=scale*secret~*secret,J=secret^-1*multiply(root_z)*secret);
  check(abs(matdet(shear))==1 && denominator(J)==1,"scrambled input");
  my(out=recover_chart(G,J,F));
  check(out[1]==scale && out[2]==p^#ambiguous,"recover planted scale and cofactor");
  check(setsearch(out[5],planted),"all actual checks occur among recovered models");
  check(out[6]==minimum_shell(G,scale*p),"independent minimum on input Gram");
  print("n=",n," p=",p," envelope_exponents=",allowed," planted=",planted);
  print("scale=",out[1]," X=",out[2]," ball_points=",out[3]," norm_charts=",out[4],
        " recovered_models=",out[5]);
  print("hidden_squared_minimum=",out[6][1]," half_rate_normalized_minimum=",out[6][1]/(p*scale),
        " minimizers=",out[6][2]);
};

fixture(16,97,[1],[1],7/5);
fixture(32,193,[1,3],[3],11/7);
quit;
