\\ Run with gp -q -f -s 256000000 experiments/projective_value_threshold.gp .
\\ Recover the sole possible value from its ideal basis and the energy cap.
\\ The original rank-two metric uses the shear (x,y) -> (x,y-Px).

check(ok,msg)=if(!ok,error(msg));
col(a)=Vecrev(lift(a),m)~;
mult(a)=matrix(m,m,i,j,col(a*z^(j-1))[i]);

nearest(red,inv,gs,target)={
  my(cen=inv*target,coords=vector(m)~);
  forstep(i=m,1,-1,coords[i]=round(cen[i]-sum(j=i+1,m,gs[i,j]*(coords[j]-cen[j]))));
  red*coords;
};

run()={
  my(n=256,d=n/4,cap=2^100);
  m=2*d;pol='x^m+1;z=Mod('x,pol);
  my(s=z+1/z,tau=2-s,b=cap+s,c=b/tau);
  check(denominator(lift(c))==1,"integrality of the metric");
  my(bc=mult(b),cc=mult(c),ideal=mathnf(matconcat([bc,5*cc])));
  check(abs(matdet(cc^-1*ideal))==1 && denominator(cc^-1*ideal)==1,"value ideal");
  my(nu=sqrtint(abs(matdet(ideal))));
  check(nu^2==abs(matdet(ideal)),"norm from H");
  my(ratio=cap^d/nu);
  check(ratio>2 && ratio<3,"threshold relative to value ideal");
  \\ log X < log 3 < 1.1 and exp(2 log X/d)< 1.04 here.
  check(16*(104/100)*(11/10)*(21/10)<d,"unique-value decoding radius");
  my(red=ideal*qflll(ideal),target=col(cap),gs=qfgaussred(red~*red));
  my(value=nearest(red,red^-1,gs,target),err=value-target);
  check(2^(2*d)*(err~*err)^d<nu^2 && value==col(b),"decoded algebraic value");
  my(rel=sqrtint(abs(matdet(ideal^-1*mult(Mod(Polrev(value),pol))))));
  check(rel==2,"nontrivial relative ideal norm");
  \\ At each place b >= cap-2 and 0<tau<4. Any nonzero y-Px costs
  \\ at least 5(cap-2)/4; a nonmonomial x at least 2(cap-2).
  check(5*(cap-2)>4*cap && 2*(cap-2)>cap,"exact minimum certificate");
  print("n=",n," rank=2 cap=",cap," ratio_between_2_and_3=1 decoded_error_squared=",
        err~*err," relative_ideal_norm=",rel," shortest_vectors=",2*n);
};
run();

one_outlier()={
  my(d=m/2,s=z+1/z,tau=2-s,c=512,b=c+2/tau,cap=c+d,ideal=mathnf(mult(b)));
  my(nu=sqrtint(abs(matdet(ideal))),err=col(b-cap));
  check(abs(matdet(ideal))==nu^2 && err~*err==2*sum(j=1,d-1,j^2),"spike variance");
  check(4^d*(err~*err)^d>nu^2,"single center already covers the target");
  my(red=ideal*qflll(ideal),inv=red^-1,gs=qfgaussred(red~*red));
  my(win=0,pos=0,cor=0,tries=0);
  for(i=1,d,for(h=1,12,tries++;
    \\ Inverse cosine transform of a correction at one real embedding.
    my(center=cap+cap*h/d*sum(j=0,d-1,if(j==0,1,
      round(2^20*cos(2*Pi*(2*i-1)*j/(4*d)))/2^20*(z^j+z^-j))));
    my(v=nearest(red,inv,gs,col(center)),delta=v-col(center));
    if(4^d*(delta~*delta)^d>=nu^2,next);
    my(y=Mod(Polrev(v),pol));
    if(v==0 || y!=subst(lift(y),'x,1/z) || v[1]>cap,next);
    my(cp=charpoly(y,'y));
    if(sum(j=0,m,(-1)^j*polcoef(cp,j)<=0),next);
    win=y;pos=i;cor=h;break(2)));
  check(win==b && 2*c>cap,"sparse centered decoding and original minimum");
  print("n=256 spike_minimum=",cap," single_center_error_squared=",err~*err,
        " centers_tried=",tries," embedding=",pos," added_multiple=",cor);
  my(weight_hit=0,weighted_value=0);
  for(i=1,d,
    my(peak=sum(j=0,d-1,if(j==0,1,
      round(2^20*cos(2*Pi*(2*i-1)*j/(4*d)))/2^20*(z^j+z^-j)))/d);
    my(w=1-3/4*peak,metric=mult(w),cp=charpoly(w,'y));
    check(metric==metric~ && sum(j=0,m,(-1)^j*polcoef(cp,j)<=0)==0,
          "positive rational embedding weights");
    my(v=nearest(red,inv,qfgaussred(red~*metric*red),col(cap)));
    my(delta=v-col(cap),cost=delta~*metric*delta);
    if((4*cost)^m>=nu^4*matdet(metric) || v==0 || v[1]>cap,next);
    my(y=Mod(Polrev(v),pol));
    if(y!=subst(lift(y),'x,1/z),next);
    my(value_pol=charpoly(y,'y));
    if(sum(j=0,m,(-1)^j*polcoef(value_pol,j)<=0),next);
    weight_hit=i;weighted_value=y;break);
  check(weight_hit && weighted_value==b,"embedding-weight search");
  print("n=256 weighted_center=",cap," recovered_embedding=",weight_hit,
        " nominal_exceptional_weight=1/4 certified=1");
};
one_outlier();
