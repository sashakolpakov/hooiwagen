\\ Run with gp -q -f -s 256000000 experiments/dyadic_norm_completion.gp
check(ok,msg)=if(!ok,print("FAILED ",msg);quit(1));
col(x)=Vecrev(lift(x),n)~;
elt(v)=Mod(Polrev(v,'z),pol);
aut(x,e)=subst(lift(x),'z,zz^e);
mult(x)=matrix(n,n,i,j,col(x*zz^(j-1))[i]);
autmat(e)=matrix(n,n,i,j,col(zz^(e*(j-1)))[i]);
ideal_aut(I,A)=idealhnf(nf_,zi^-1*A*zi*I);

\\ Enumerate every point in a rational centered ellipsoid, including both signs.
visit(level,slack)={
  nodes++;
  if(level==0,listput(hits,search_shift+red*coords);return());
  my(o=sum(j=level+1,#coords,tri[level,j]*(coords[j]-target[j]))-target[level]);
  my(b=denominator(o),a=numerator(o),radius=sqrtint(floor(slack*b^2/tri[level,level])));
  for(k=ceil((-radius-a)/b),floor((radius-a)/b),
    coords[level]=k;visit(level-1,slack-tri[level,level]*(k+o)^2));
};
ball(base,metric,offset,cap)={
  my(g=base~*metric*base,u=qflllgram(g),rg=u~*g*u);
  check(abs(matdet(u))==1,"LLL basis change");
  red=base*u;search_shift=offset;target=-rg^-1*red~*metric*offset;
  my(perp=offset+red*target,slack=cap-perp~*metric*perp);
  tri=qfgaussred(rg);coords=vector(matsize(base)[2])~;hits=List();nodes=0;
  if(slack>=0,visit(#coords,slack));Vec(hits);
};

recover_words(I,h)={
  my(bi=zi*I,sI=ideal_aut(I,sg),J=idealmul(nf_,I,ideal_aut(sI,cj)),bj=zi*J);
  my(C=zi*idealdiv(nf_,I,sI),u=0);
  for(j=1,n,my(t=elt(bi[,j]));
    if(denominator(bi^-1*mult(t))==1 && matdet(bi^-1*mult(t))%2,u=t;break));
  check(u!=0,"dyadic local generator");
  my(rc=C^-1*col(u/aut(u,1+n)));check(denominator(rc)%2,"integral dyadic multiplier coordinates");
  my(r=elt(C*lift(Mod(rc,2))),bi2=(2*bi)^-1);
  for(j=1,n,my(x=elt(bi[,j]));
    check(denominator(bi2*col(x-r*aut(x,1+n)))==1,"multiplier on ideal basis"));
  my(sh=bj^-1*col(r*aut(h,1+n)));check(denominator(sh)==1,"global shifted ideal");
  my(eta=h*aut(h,1+n),ys=ball(2*bj,mult(1/eta),bj*lift(Mod(sh,2)),1),tag_nodes=nodes);
  my(words=List(),children=0,tags=0,nh=mult(1/h),child_counts=List());
  for(j=1,#ys,my(y=elt(ys[j]));if(y*aut(y,-1)!=eta,next);tags++;
    my(a=y/aut(h,1+n),line=(matid(n)-mult(a)*sg)*bi);
    my(ker=matkerint(denominator(line)*line));if(matsize(ker)[2]==0,next);
    my(child=bi*ker,cg=child~*nh*child);
    check(matsize(child)[2]==n/2,"half-degree line");
    if(matdet(cg)>1,next);children++;
    my(ws=ball(child,nh,0*bi[,1],1),here=0);
    for(t=1,#ws,my(x=elt(ws[t]));if(!x || x*aut(x,-1)!=h,next);
      check(x*aut(x,-1-n)==y && denominator(bi^-1*ws[t])==1,"parent witness");
      listput(words,x);here++);
    listput(child_counts,here));
  print("degree=",n," residue_basis_checks=",n," tag_ball_points=",#ys,
        " tag_nodes=",tag_nodes," norm_tags=",tags," child_lines=",children,
        " child_word_counts=",Vec(child_counts));
  Set(Vec(words));
};

run()={
  n=64;pol='z^n+1;zz=Mod('z,pol);nf_=nfinit(pol);
  zi=matrix(n,n,i,j,polcoef(nf_.zk[j],i-1));sg=autmat(n+1);cj=autmat(-1);
  my(p=43050881,r=lift(Mod(3,p)^((p-1)/(2*n))));
  check(isprime(p) && Mod(r,p)^n==-1,"split test prime");
  my(P=idealhnf(nf_,p,'z-r),w=(2+zz)/3,I=idealdiv(nf_,w,P),h=w*aut(w,-1));
  check(idealnorm(nf_,P)==p && p>3^(n/4) && p*1000^(n/2)<1733^(n/2),
        "cofactor above cubic radius and below scalar threshold");
  my(gram=p*(zi*I)~*mult(1/h)*(zi*I));
  check(denominator(gram)==1 && matdet(gram)==p^(n-2),"integral original Gram");
  my(words=recover_words(I,h));
  check(words==Set(vector(2*n,j,w*zz^(j-1))),"signed rotation set");
  print("cofactor=",p," original_energy=",p," original_words=",#words,
        " cubic_radius_below_one=1");
};
run();
