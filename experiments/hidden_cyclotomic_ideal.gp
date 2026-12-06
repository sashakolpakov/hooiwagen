\\ Recover a scaled conductor-15 ideal from a scrambled Gram and scalar action.
\\ Run with gp -q -f experiments/hidden_cyclotomic_ideal.gp
read("experiments/exact_gram_ball.gp");
check(ok, msg) = if(!ok, error(msg));
element(v) = Mod(Polrev(v, 'z), modulus);
coefficients(a) = Vecrev(lift(a), degree)~;
field_bar(a) = subst(lift(a), 'z, root_z^-1);
multiply(a) = matrix(degree, degree, i, j, coefficients(a*root_z^(j-1))[i]);
ideal_bar(a) = idealhnf(field, to_power^-1 * bar_matrix * to_power * a);

recover(gram, action, cap) = {
  my(orbit=matid(degree));
  for(j=2,degree, orbit[,j]=action*orbit[,j-1]);
  my(written=orbit^-1, input_ideal=idealhnf(field,to_power^-1*written));
  my(alpha=element(trace_gram^-1*(orbit~*gram*orbit)[,1]));
  check(alpha==field_bar(alpha) && written~*trace_gram*multiply(alpha)*written==gram,
        "trace form in recovered field coordinates");
  my(pair=idealmul(field,input_ideal,ideal_bar(input_ideal)));
  my(delta=matdet(trace_gram/degree));
  for(h=1,cap,
    my(ratio=matdet(gram)/(delta*h^2), top, bottom);
    if(!ispower(numerator(ratio),degree,&top) || !ispower(denominator(ratio),degree,&bottom),next);
    my(d=top/bottom, w=degree*alpha/d, product_ideal=idealmul(field,w,pair));
    if(denominator(product_ideal)!=1 || matdet(product_ideal)!=h^2,next);
    for(code=0,h^2-1,
      my(rest=code, representative=vector(degree)~);
      for(j=1,degree,
        representative[j]=rest%product_ideal[j,j];
        rest=rest\product_ideal[j,j]);
      my(a=idealadd(field,product_ideal,nfbasistoalg(field,representative)));
      if(matdet(a)!=h || idealmul(field,a,ideal_bar(a))!=product_ideal,next);
      my(v=idealdiv(field,a,input_ideal), basis=to_power*v);
      \\ Finite exact substitute for the Lenstra-Silverberg prescribed-generator call.
      my(candidates=ball(basis~*trace_gram*basis,nfelttrace(field,w)));
      for(k=1,#candidates,
        my(u=element(basis*candidates[k]));
        if(u*field_bar(u)!=w || idealhnf(field,u)!=v,next);
        my(chart=multiply(u)*written);
        check(denominator(chart)==1 && abs(matdet(chart))==h,"integral ideal and index");
        check(chart~*(d/degree)*trace_gram*chart==gram,"scaled isometry");
        check(chart*action==multiply(root_z)*chart,"scalar action");
        return([d,chart,code+1])));
  );
  0;
};

run() = {
  degree=8; modulus=polcyclo(15,'z); root_z=Mod('z,modulus); field=nfinit(modulus);
  to_power=matrix(degree,degree,i,j,polcoef(field.zk[j],i-1));
  bar_matrix=matrix(degree,degree,i,j,coefficients(root_z^(1-j))[i]);
  trace_gram=matrix(degree,degree,i,j,nfelttrace(field,root_z^(i-j)));
  my(shear=matid(degree));
  for(j=1,degree-1,shear[,j]+=2*shear[,j+1]);
  shear[,degree]-=shear[,1];
  my(secret=multiply(1-root_z^3)*shear, gram=secret~*(7*trace_gram)*secret);
  my(action=secret^-1*multiply(root_z)*secret);
  check(recover(gram,action,24)==0,"spurious smaller-index chart");
  my(result=recover(gram,action,25));
  check(result!=0 && result[1]==56,"scale and coordinates");
  my(unmap=result[2]^-1, ambient=ball(trace_gram,20), found=List());
  for(i=1,#ambient,
    my(v=unmap*ambient[i]);
    if(v!=0 && denominator(v)==1,listput(found,v)));
  my(direct=select(v->v!=0,ball(gram,140)));
  check(Set(Vec(found))==Set(direct) && #direct==60,"complete minimum shell");
  check(vecmin(vector(#direct,i,direct[i]~*gram*direct[i]))==140,"input minimum");
  print("m=15 index=25 scale=",result[1]," trace_classes_tested=",result[3],
        " squared_minimum=140 minimizers=",#direct," no_chart_through=24");
};
run();
quit;
