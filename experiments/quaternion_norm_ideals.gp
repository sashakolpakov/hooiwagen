\\ Run with gp -q -f -s 256000000 experiments/quaternion_norm_ideals.gp .
\\ A coefficient column denotes both a cyclotomic number and its image
\\ in the quaternion algebra. Only qm uses quaternion multiplication.

ck(ok,msg)=if(!ok,error(msg));
col(a)=Vecrev(lift(a),n)~;
elt(v)=Mod(Polrev(v),pol);
barof(a)=subst(lift(a),'x,1/z);
sig(a)=subst(lift(a),'x,-z);
ev(a)=(a+sig(a))/2;
qn(a)=ev(a*barof(a));
qm(a,b,scale=1)={
  my(f=ev(a),g=(a-f)/z,h=ev(b),k=(b-h)/z);
  f*h-scale*g*barof(k)+z*(f*k+g*barof(h));
};
mult(a)=matrix(n,n,i,j,col(a*z^(j-1))[i]);
ql(a)=matrix(n,n,i,j,col(qm(a,z^(j-1)))[i]);
qr(a)=matrix(n,n,i,j,col(qm(z^(j-1),a))[i]);
bas(a)={my(c=denominator(a));mathnf(c*a)/c;};
inside(a,v)=denominator(a^-1*v)==1;
reduced(a,g)={my(u=qflllgram(a~*g*a));ck(abs(matdet(u))==1,"basis change");a*u;};

\\ Exhaustive triangular search using rational arithmetic. All norm-one
\\ calls use cap one. A reduced basis bounds the independent parent search.
visit(k,slack)={
  if(k==0,if(pt!=0,listput(hits,pt));return());
  my(offset=sum(j=k+1,n,tri[k,j]*pt[j]),a=numerator(offset),b=denominator(offset));
  my(rad=sqrtint(floor(slack*b^2/tri[k,k])));
  for(v=ceil((-rad-a)/b),floor((rad-a)/b),
    pt[k]=v;visit(k-1,slack-tri[k,k]*(v+offset)^2));
};
ball(a,g,cap)={
  my(red=reduced(a,g),gram=red~*g*red);
  tri=qfgaussred(gram);pt=vector(n)~;hits=List();visit(n,cap);
  vector(#hits,j,red*hits[j]);
};
minimum(a)={
  my(red=reduced(a,id),cap=vecmin(vector(n,j,red[,j]~*red[,j])));
  my(words=ball(red,id,cap),mu=vecmin(vector(#words,j,words[j]~*words[j])));
  [mu,select(v->v~*v==mu,words)];
};
setup(deg)={
  n=deg;pol='x^n+1;z=Mod('x,pol);id=matid(n);
  halfz=z^2;tau=2-halfz-1/halfz;qt=mult(tau);
  fb=matrix(n,n/2,i,j,col(halfz^(j-1))[i]);om=(1+z)/tau;
  mo=bas(matconcat([fb,mult(om)*fb]));
  ck(abs(matdet(mo))==1/4 && denominator(mo^-1)==1,"maximal index");
  ck(inside(mo,col(qm(om,om))) && denominator(mo^-1*ql(halfz)*mo)==1
     && denominator(mo^-1*ql(om)*mo)==1,"maximal order closure");
  ck(qm(z,z)==-1 && qm(z,halfz)==z/halfz,"crossed product");
  ck(qm(z-1/z,z-1/z)==-tau,"complementary CM embedding");
};

weighted_check()={
  my(a=7,e=2,alpha=a+e*(z+1/z),c=e*(1+halfz)/a,delta=1-c*barof(c));
  my(phi=(v)->v+c*(v-ev(v))/z);
  my(weightnorm=(v)->ev(v)*barof(ev(v))+delta*((v-ev(v))/z)*barof((v-ev(v))/z));
  my(u=z-1/z,ue=phi(u));
  ck(qm(ue,ue,delta)==-tau,"weighted complementary subfield");
  for(i=0,n-1,
    ck(phi(z^i*u)==qm(phi(z^i),ue,delta),"weighted right action");
    for(j=i,n-1,
      my(v=z^i+z^j);
      ck(ev(alpha*v*barof(v))==a*weightnorm(phi(v)),"weighted form")));
};

\\ Enumerate the dyadic quotient of the rank-four module.
residues(sub)={
  my(inv=sub^-1,rs=[0*id[,1]]);
  for(j=1,n,
    if(sum(k=1,#rs,denominator(inv*(id[,j]-rs[k]))==1),next);
    rs=concat(rs,vector(#rs,k,rs[k]+id[,j])));
  ck(#rs==16 && abs(matdet(sub))==16 && denominator(2*inv)==1,"dyadic quotient");
  rs;
};
prescribed(a,b)={
  my(sub=a^-1*qt*a,rs=residues(sub),g=a~*mult(1/b)*a,ans=Map());
  my(odd=select(v->(v~*g*v)%2,rs),used=vector(#odd));
  ck(#odd==6,"unit residues in the split quaternion algebra");
  for(i=1,#odd,if(used[i],next);
    my(j=0);for(k=i+1,#odd,if(!used[k] && denominator(odd[i]~*g*odd[k])==1,j=k;break));
    ck(j!=0,"matching the six residues");used[i]=1;used[j]=1;
    my(piece=mathnf(matconcat([sub,odd[i],odd[j]])),gram=piece~*g*piece);
    ck(abs(matdet(piece))==4 && denominator(gram)==1,"index-four integral cover");
    my(words=ball(id,gram,1));
    for(k=1,#words,my(v=a*piece*words[k]);ck(qn(elt(v))==b,"prescribed norm");
      mapput(ans,Vec(v),1)));
  if(#ans,Set(Mat(ans)[,1]),[]);
};

\\ The column space of a local left ideal is an F_(31^2)-line in
\\ F_(31^2)^2 that is preserved by the quaternion generator.
neighbors(a,b,leftj)={
  my(p=31,sub=a^-1*mult(b)*a,c=matker(Mod(sub,p)~)~,ix=matindexrank(c)[2]);
  ck(matsize(c)==[4,n] && #ix==4,"norm-31 quotient");
  my(sec=matrix(n,4)*Mod(1,p));for(i=1,4,sec[ix[i],i]=1);sec=sec*(c*sec)^-1;
  my(e=c*Mod(a^-1*ql(halfz)*a,p)*sec,jm=c*Mod(a^-1*ql(leftj)*a,p)*sec);
  my(std=matid(4)*Mod(1,p),v=std[,1],w);
  for(i=2,4,if(matrank(matconcat([v,e*v,std[,i]]))==3,w=std[,i];break));
  ck(matrank(matconcat([v,e*v,w,e*w]))==4,"unramified quadratic basis");
  my(out=List(),dir);
  for(i=0,p^2,dir=if(i==p^2,w,v+(i%p)*w+(i\p)*(e*w));
    my(line=matconcat([dir,e*dir]));
    if(matrank(matconcat([line,jm*line]))!=2,next);
    my(subideal=mathnf(matconcat([sub,lift(sec*line)])));
    ck(abs(matdet(subideal))==p^2,"local left ideal index");
    listput(out,a*subideal));
  ck(#out==p+1,"local projective lines");Vec(out);
};

\\ Construct small positive norm-31 targets from the real field alone.
sparse_targets()={
  my(h=minpoly(halfz+1/halfz,'y),t=Mod('y,h),cs=vector(7,j,2*polchebyshev(j,1,t/2)));
  my(out=List());forvec(v=vector(7,j,[-1,1]),
    my(a=3+sum(j=1,7,v[j]*cs[j]));if(norm(a)!=31,next);
    my(cp=charpoly(a,'x));if(sum(j=0,8,(-1)^j*polcoef(cp,j)<=0),next);
    listput(out,subst(lift(a),'y,halfz+1/halfz)));
  ck(#out==32,"positive sparse target count");Vec(out);
};

degree32()={
  setup(32);my(nf=nfinit(pol),coord=matrix(n,n,i,j,polcoef(nf.zk[j],i-1)));
  my(p94=idealhnf(nf,193,'x-94),p154=idealhnf(nf,193,'x-154));
  my(p99=idealhnf(nf,193,'x-99),p39=idealhnf(nf,193,'x-39));
  my(raw=coord*idealdiv(nf,idealdiv(nf,p94,p154),idealdiv(nf,p99,p39)));
  my(reflect=matrix(n,n,i,j,col((-1/z)^(j-1))[i]),e=raw*matkerint((reflect-id)*raw));
  my(gauge=(2+halfz)/(2+1/halfz),parent=mult(gauge)*raw);
  my(envelope=bas(matconcat(vector(n/2,j,mult(gauge*elt(e[,j]))*mo))));
  my(left=bas(ql(gauge)*qr(1/gauge)*mo));
  ck(abs(matdet(envelope^-1*parent))==4 && denominator(envelope^-1*parent)==1,
     "maximal connecting ideal index");
  ck(denominator(envelope^-1*ql(elt(left[,1]))*envelope)==1,"left ideal");
  my(orig=minimum(parent),profile=Map());
  for(j=1,#orig[2],my(b=qn(elt(orig[2][j])),nr=polresultant(pol,lift(b)),normval=sqrtnint(nr,4));
    ck(normval^4==nr,"field norm");
    my(count=0);mapisdefined(profile,normval,&count);mapput(profile,normval,count+1));
  ck(orig[1]==3 && #orig[2]==1024,"canonical shortest shell");
  print("n=32 minimum=",orig[1]," shortest=",#orig[2]," reduced_norms=",Mat(profile));
  my(roots=prescribed(envelope,1));
  ck(#roots==0,"the maximal connecting ideal has no norm-one word");
  my(targets=sparse_targets(),seen=Map(),awards=[],tries=0,winning);
  my(leftj=qm(qm(gauge,z),1/gauge),inv=parent^-1);
  for(k=1,#targets,
    my(b=targets[k],pk=Vec(mathnf(mult(b))));if(mapisdefined(seen,pk),next);
    mapput(seen,pk,1);tries++;
    my(ideals=neighbors(envelope,b,leftj),gen=List());
    for(i=1,#ideals,my(found=prescribed(ideals[i],b));
      for(j=1,#found,if(denominator(inv*found[j]~)==1,listput(gen,found[j]))));
    if(#gen,awards=Set(gen);winning=b;break));
  ck(#awards>0,"no feasible quaternion norm");
  my(compare=Set(vector(#orig[2],i,Vec(orig[2][i]))));
  compare=select(v->qn(elt(v~))==winning,compare);
  ck(tries==2 && #awards==64 && mapget(profile,31)==256,"degree-32 recovery counts");
  ck(compare==awards,"compare full prescribed norm with independent parent shell");
  print("n=32 envelope_unit_words=0 field_candidates=",#targets," prime_ideals_tried=",tries,
        " left_ideals_per_prime=32 integral_calls_per_ideal=3 recovered_at_first_target=",#awards);
};

setup(8);
weighted_check();
myroots=prescribed(mo,1);
ck(#myroots==48,"degree-eight maximal-order units");
print("n=8 maximal_index=4 integral_calls=3 unit_words=",#myroots);
degree32();
