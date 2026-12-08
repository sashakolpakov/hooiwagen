\\ Run: gp -q -f -s 512000000 experiments/adaptive_switch_location.gp
\\ Locate unknown signed primes after each quadratic norm. The solver
\\ receives (G,J), p and the public birth cylinders, never the top roots.
\\ Exact rational ellipsoid enumeration replaces the quantum shell primitive.
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,print("FAILED: ",msg);quit(1));
setup_level(d)={
  deg=d;pol='z^deg+1;root_z=Mod('z,pol);nf_=nfinit(pol);
  basis_change=matrix(deg,deg,i,j,polcoef(nf_.zk[j],i-1));
};
col(a)=Vecrev(lift(a),deg)~;
elt(c)=Mod(Polrev(c,'z),pol);
bar_(a)=subst(lift(a),'z,root_z^-1);
mult_(a)=matrix(deg,deg,i,j,col(a*root_z^(j-1))[i]);
\\ If tR lies in A, then tR lies in its conjugate, also for fractional A.
bar_fractional(A)={
  my(t=denominator(A^-1),C=basis_change^-1*matrix(deg,deg,i,j,col(root_z^(1-j))[i])*basis_change*A);
  my(q=denominator(C));mathnfmodid(q*C,q*t)/q;
};
pideal(p,omega,u)=idealhnf(nf_,p,'z-lift(omega^u));
signed_ideal(p,omega,u)=idealdiv(nf_,pideal(p,omega,u),pideal(p,omega,-u));
\\ For a superlattice of the integral ring one may adjoin its identity basis.
super_hnf(A)=mathnfmodid(denominator(A)*A,denominator(A))/denominator(A);

hidden_input(G,J)={
  my(orb=matid(deg));for(j=2,deg,orb[,j]=J*orb[,j-1]);
  my(B=orb^-1,alpha=elt((orb~*G*orb)[,1]));
  require(B~*mult_(alpha)*B==G && B*J==mult_(root_z)*B,"marked Hermitian chart");
  [deg,basis_change*super_hnf(basis_change^-1*B),col(alpha)];
};

\\ In a dyadic quadratic step the ideal I*sigma(I) extends the relative
\\ norm ideal. Projection onto even coefficients recovers it in the child.
norm_down(input_)={
  my(d=input_[1]);setup_level(d);
  my(B=input_[2],A=elt(input_[3]),signs=matdiagonal(vector(d,i,(-1)^(i-1))));
  my(I=super_hnf(basis_change^-1*B),sI=super_hnf(basis_change^-1*signs*B));
  my(full=basis_change*idealmul(nf_,I,sI));
  my(ev=matrix(d/2,d,i,j,full[2*i-1,j]),half=super_hnf(ev));
  my(ext=matrix(d,d,i,j,if((i-j)%2,0,half[(i+1)\2,(j+1)\2])));
  require(super_hnf(full)==super_hnf(ext),"norm ideal equals full extension of projection");
  my(na=col(A*subst(lift(A),'z,-root_z)));
  require(vector(d/2,i,na[2*i])==vector(d/2),"scalar norm in lower field");
  [d/2,half,vector(d/2,i,na[2*i-1])~];
};

\\ For larger simultaneous menus, first try an exact chart in a proposed
\\ principal-ideal generator lattice. Once it is verified, M=w*(F/K)^-1:
\\ the odd-denominator theorem in SMALL_DENOMINATOR_SVP.md proves the entire
\\ degree-d ball contains only 0 and the 2d rotations of w if NF/K < (6/5)^d.
\\ LLL here only proposes a witness; failure falls back to exact enumeration.
try_small_odd_chart(I,F,models,tuples,alpha,c,X)={
  if(X%2==0 || 5^deg*X>=6^deg,return([]));
  for(h=1,#models,
    my(candidate=models[h],B=basis_change*idealdiv(nf_,I,candidate));
    my(G=B~*mult_(alpha)*B,T=qflllgram(G),reduced=T~*G*T);
    for(k=1,deg,if(reduced[k,k]==c,
      my(w=elt(B*T[,k]));
      if(alpha*w*bar_(w)!=c || idealdiv(nf_,I,w)!=candidate,next);
      my(cofactor=idealdiv(nf_,F,candidate),charts=Map());
      require(denominator(cofactor)==1 && matdet(cofactor)==X,"odd cofactor of verified chart");
      mapput(charts,tuples[h],col(w));
      return([[tuples[h]],c,X,2*deg+1,2*deg,charts,#tuples]))));
  [];
};

\\ A known root contributes its full signed ideal to F. An unresolved
\\ parent's two lifts contribute both positive primes and neither reciprocal.
price_parent(level,p,g,births,parent)={
  my(d=level[1],omega=g^((p-1)/(2*d)),F=matid(d),tuples=[[]],models=[matid(d)],splits=0);
  for(i=1,#births,
    my(choices);
    if(d<=births[i][1],
      choices=[births[i][2]%(2*d)];F=idealmul(nf_,F,signed_ideal(p,omega,choices[1])),
      splits++;choices=[parent[i],parent[i]+d];
      for(j=1,2,F=idealmul(nf_,F,pideal(p,omega,choices[j]))));
    my(parts=vector(#choices,j,signed_ideal(p,omega,choices[j])),next_t=List(),next_m=List());
    for(h=1,#tuples,for(j=1,#choices,
      listput(next_t,concat(tuples[h],[choices[j]]));listput(next_m,idealmul(nf_,models[h],parts[j]))));
    tuples=Vec(next_t);models=Vec(next_m));
  my(I=super_hnf(basis_change^-1*level[2]),alpha=elt(level[3]),M=idealdiv(nf_,I,F));
  my(nu=idealmul(nf_,alpha,idealmul(nf_,M,bar_fractional(M))));
  my(c=1/content(nu^-1*nfalgtobasis(nf_,1)),B=basis_change*M,GM=B~*mult_(alpha)*B);
  my(X);require(issquare(c^d/matdet(GM),&X) && X==p^(2*splits),"cofactor");
  if(#models>=4,my(quick=try_small_odd_chart(I,F,models,tuples,alpha,c,X));if(#quick,return(quick)));
  my(good=List(),valid=0,points=ball(GM,c),seen=Map(),charts=Map());
  for(j=1,#points,
    my(w=elt(B*points[j]));if(!w || alpha*w*bar_(w)!=c,next);
    valid++;
    if(mapisdefined(seen,col(w)),next);
    for(k=0,2*d-1,mapput(seen,col(w*root_z^k),1));
    my(K=idealdiv(nf_,I,w));
    for(h=1,#tuples,if(K==models[h] && !mapisdefined(charts,tuples[h]),
      listput(good,tuples[h]);mapput(charts,tuples[h],col(w)))));
  [Set(Vec(good)),c,X,#points,valid,charts,#tuples];
};

\\ When p^12 < 2^n, the sharp denominator energy gap makes every word
\\ through energy 3 integral in P/bar(P). Its integral part is P. A unit
\\ coefficient or a binomial cannot vanish at a primitive 2n-th root.
\\ Thus any ternary supplied below is a certified shortest vector.
transport_ternary(G,J,p,g,u,w,c)={
  my(r=g^((p-1)/(2*deg)*u),orbit=matid(deg));
  for(j=2,deg,orbit[,j]=J*orbit[,j-1]);
  for(a=1,deg-2,for(b=a+1,deg-1,forstep(s=-1,1,2,forstep(t=-1,1,2,
    if(1+s*r^a+t*r^b!=0,next);
    my(v=orbit*col(elt(w)*(1+s*root_z^a+t*root_z^b)));
    require(denominator(v)==1 && v~*G*v==3*c,"transported shortest word in written basis");
    return([[1,s,a,t,b],3*c,v])))));
  [];
};

locate(G,J,p,births)={
  my(n=matsize(G)[1],g=znprimroot(p),levels=List(),v);
  setup_level(n);v=hidden_input(G,J);listput(levels,v);
  my(birth=vecmin(vector(#births,i,births[i][1])));
  while(v[1]>birth,v=norm_down(v);listput(levels,v));
  my(parents=[vector(#births,i,births[i][2]%(2*birth))],answers=List());
  forstep(t=#levels-1,1,-1,
    v=levels[t];setup_level(v[1]);
    my(children=[],logs=List(),example=[]);
    for(j=1,#parents,
      my(out=price_parent(v,p,g,births,parents[j]));
      children=setunion(children,out[1]);
      if(#births==1 && v[1]==n && #out[1] && p^12<2^n && !#example,
        my(u=out[1][1]);example=transport_ternary(G,J,p,g,u[1],mapget(out[6],u),out[2]));
      listput(logs,[parents[j],out[1],out[2],out[3],out[4],out[5],out[7]]));
    listput(answers,[v[1],Vec(logs),children,example]);
    parents=children);
  Vec(answers);
};

fixture(n,p,births,planted,scale)={
  setup_level(n);
  my(g=znprimroot(p),omega=g^((p-1)/(2*n)));
  require(isprime(p) && omega^n==-1,"top split prime");
  my(U=matid(n),T=matid(n));
  for(i=1,#planted,U=idealmul(nf_,U,signed_ideal(p,omega,planted[i])));
  for(j=1,n-1,T[,j]+=(-1)^j*T[,j+1]);T[,n]+=T[,2];
  my(B=basis_change*U*T,G=scale*B~*B,J=B^-1*mult_(root_z)*B);
  require(abs(matdet(T))==1 && denominator(J)==1,"scrambled input");
  my(results=locate(G,J,p,births));
  print("n=",n," p=",p," public_births=",births);
  for(i=1,#results,
    my(d=results[i][1],rows=results[i][2],pub=results[i][3],seen=0);
    my(parent=vector(#planted,j,planted[j]%d),u=vector(#planted,j,planted[j]%(2*d)));
    for(j=1,#rows,my(row=rows[j]);
      if(row[1]==parent && setsearch(row[2],u),seen=1;
        require(row[3]==scale^(n/d),"planted scale at relative norm level")));
    require(seen && setsearch(pub,u),"true child from true parent at every stage");
    print("degree=",d," norm_threshold_pass=",(rows[1][4]^2<2^d),
          " rows(parent,children,c,X,ball,norm_words,templates)=",rows));
  print("planted_top=",planted," recovered_top=",results[#results][3]);
  require(results[#results][3]==[planted],"unique top template for this fixture");
  if(#births==1 && p^12<2^n,my(w=results[#results][4]);require(#w>0,"physical minimum witness");
    print("public_ternary(1,s,a,t,b)=",w[1]," written_dimension=",#w[3]," written_energy=",w[2]));
};

fixture(32,193,[[8,5]],[53],7/5);
fixture(64,257,[[16,21]],[117],11/7);
fixture(128,257,[[32,53]],[245],3/2);
fixture(128,257,[[32,53],[64,93]],[245,221],3/2);
quit;
