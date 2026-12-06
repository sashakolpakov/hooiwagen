\\ Run from the repository root with gp -q -f -s 256000000 experiments/invariant_search_to_value.gp
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
elt(v)=Mod(Polrev(v,'z),pol);
col(z)=Vecrev(lift(z),n)~;
bar(z)=subst(lift(z),'z,zz^-1);
nfideal(a)=idealhnf(nf_,to_nf*a);
coeffideal(a)=to_nf^-1*idealhnf(nf_,a);

\\ The written chart is (t1+t2,t1+zeta*t2), with t1,t2 in the native ideal.
measure(v)={
  my(t1=elt(base*v[1..n]),t2=elt(base*v[n+1..2*n]),a=t1+t2,b=t1+zz*t2);
  2*concat([col(a*bar(a))~,col(b*bar(a))~,col(a*bar(b))~,col(b*bar(b))~]);
};
pack(digits)=sum(j=1,#digits,digits[j]*radix^(j-1));
unpack(w,m)={
  my(digits=vector(m));
  for(j=1,m,digits[j]=centerlift(Mod(w,radix));w=(w-digits[j])/radix);
  check(w==0,"unconsumed high digits");digits;
};

\\ Simulate only equality at the packed minimum on the restricted input.
\\ The unperturbed energy on the selected line with first field coordinate z is ||z||^2.
line_hits(ideal)={
  my(a=coeffideal(ideal),vs=ball(a~*a,B),hits=List());
  for(j=1,#vs,my(z=a*vs[j]);if(z==0,next);
    my(u=base^-1*z,v=if(slope==1,concat(u,0*u),concat(0*u,u)));
    check(denominator(v)==1,"line inclusion");
    if(v~*packed*v==E,listput(hits,elt(z))));
  Vec(hits);
};

\\ Discard the preceding perturbation at every halving. C is the physical
\\ basis of the retained line's first K-coordinate, with its original metric.
halving(C,d)={
  my(m=d/2,smallpol='y^m+1,ygen=Mod('y,smallpol),u=zz^(n/m),chart=matrix(n,0));
  for(j=1,d,
    my(z=elt(C[,j]),block=matrix(n,m,i,k,col(z*u^(k-1))[i]));
    if(matrank(concat(chart,block))>matsize(chart)[2],chart=concat(chart,block));
    if(matsize(chart)[2]==d,break));
  check(matsize(chart)[2]==d,"quadratic subfield chart");
  my(A=matinverseimage(chart,C),g=C~*C,mult=2*denominator(A)^2);
  my(bound=max(1,ceil(mult*trace(A*g^-1*A~))),b=4*B*bound+1);
  my(count=4*m,U=bound*(b^count-1)/(b-1),T=(8*B+4)*U+1);
  my(fieldelt=v->Mod(Polrev(v,'y),smallpol),star=z->subst(lift(z),'y,ygen^-1));
  my(pair=v->[fieldelt(v[1..m]),fieldelt(v[m+1..d])]);
  my(encode=arr->mult*concat(vector(4,j,
      Vecrev(lift(arr[1+(j-1)%2]*star(arr[1+(j-1)\2])),m))));
  my(vs=ball(g,B),vals=List());
  foreach(vs,v,if(v!=0,my(ds=encode(pair(A*v)));
    check(denominator(ds)==1,"integer lower-field digits");
    listput(vals,T*(v~*g*v)+sum(j=1,count,b^(j-1)*ds[j]))));
  my(val=vecmin(Vec(vals)),mu=round(val/T),tag=val-T*mu,ds=vector(count));
  for(j=1,count,ds[j]=centerlift(Mod(tag,b));tag=(tag-ds[j])/b);
  check(tag==0 && mu==B,"halved value oracle");
  my(h11=fieldelt(ds[1..m]~)/mult,h21=fieldelt(ds[m+1..2*m]~)/mult);
  my(relation=matrix(m,d));
  for(j=1,d,my(s=pair(A[,j]),h=if(h11,h11*s[2]-h21*s[1],s[1]));
    relation[,j]=Vecrev(lift(h),m)~);
  my(ker=matkerint(denominator(relation)*relation),next=C*ker);
  check(matsize(next)[2]==m,"saturated lower-field line");next=next*qflll(next);
  print("subfield_degree=",m," input_dimension=",d," original_minimizers_at_step=",#vs-1,
        " retained_dimension=",m," value_bits=",logint(val,2)+1);
  next;
};

run()={
  n=32;pol='z^n+1;zz=Mod('z,pol);nf_=nfinit(pol);
  to_nf=matrix(n,n,i,j,nfalgtobasis(nf_,zz^(j-1))[i]);
  my(p=193,r=125);check(isprime(p) && Mod(r,p)^n==-1,"primitive root");
  base=matid(n);base[1,1]=p;for(j=2,n,base[1,j]=-centerlift(Mod(r,p)^(j-1)));
  base=base*qflll(base);
  my(g=base~*base,G=matconcat([g,0*g;0*g,g]),id=matid(2*n));B=G[1,1];
  check(B==3,"initial bound");
  my(T=matrix(n,n,i,j,i==j+1));T[1,n]=-1;
  my(J=base^-1*T*base,action=matconcat([J,0*J;0*J,J]));
  check(denominator(action)==1 && action~*G*action==G,"input rotation");

  my(C=4,count=4*n);radix=4*B*C+1;
  my(constant=C*(radix^count-1)/(radix-1),scale=(8*B+4)*constant+1);
  my(single=vector(2*n,i,pack(measure(id[,i]))));
  my(W=matrix(2*n,2*n,i,j,if(i==j,single[i],
            (pack(measure(id[,i]+id[,j]))-single[i]-single[j])/2)));
  packed=scale*G+W;
  check(denominator(packed)==1 && action~*packed*action==packed,"packed integral invariance");
  my(ldl=qfgaussred(packed),d=2*n);
  check(vecmin(vector(d,i,ldl[i,i]))>0,"packed positivity");

  \\ The oracle returns one integer only. The original bound and exact domination
  \\ prove every vector beating the incumbent lies in the original ball through B.
  my(candidates=ball(G,B));
  E=vecmin(select(v->v>0,vector(#candidates,i,candidates[i]~*packed*candidates[i])));
  my(mu=round(E/scale),digits=unpack(E-scale*mu,count));
  my(hm=matrix(2,2,i,j,elt(digits[1+((j-1)*2+i-1)*n..((j-1)*2+i)*n]~)/2));
  my(h=hm[1,1]);slope=hm[2,1]/h;
  check(mu==3 && (slope==1||slope==zz),"packed minimum and line");
  check(hm==[h,h*bar(slope);slope*h,slope*h*bar(slope)],"decoded Hermitian matrix");

  my(I=nfideal(base),ic=nfideal(matrix(n,n,i,j,col(bar(elt(base[,j])))[i])));
  my(cofactor=idealdiv(nf_,h,idealmul(nf_,I,ic)),decomp=idealfactor(nf_,cofactor));
  my(live=I,yes=0,no=0);
  for(i=1,matsize(decomp)[1],my(pr=decomp[i,1]);
    for(j=1,decomp[i,2],my(test=idealhnf(nf_,idealmul(nf_,live,pr)));
      if(#line_hits(test),live=test;yes++,no++;break)));
  my(phases=line_hits(live));
  check(#phases==2*n && Set(phases)==Set(vector(2*n,j,phases[1]*zz^(j-1))),"root phases");
  my(z=phases[1]);check(z*bar(z)==h && idealhnf(nf_,z)==idealhnf(nf_,live),"final principal ideal and norm");
  my(packedties=sum(i=1,#candidates,candidates[i]~*packed*candidates[i]==E));
  print("degree=",n," ring_rank=2 packed_value_bits=",logint(E,2)+1,
        " original_minimum=",mu," original_minimizers=",#candidates-1," packed_minimizers=",packedties);
  print("line_slope=",lift(slope)," allocation_norm=",sqrtint(idealnorm(nf_,cofactor)),
        " yes=",yes," no=",no," phases=",#phases);
  my(cur=base,degree=n);
  while(degree>2,cur=halving(cur,degree);degree=degree/2);
  my(last=ball(cur~*cur,B));
  check(#last>1,"terminal binary witness");
  for(i=1,#last,if(last[i]!=0,my(v=cur*last[i]);
    check(v~*v==mu && denominator(base^-1*v)==1,"verified physical tower witness")));
  print("tower_queries_including_parent=",logint(n,2)," binary_minimizers=",#last-1);
};

iferr(run(),err,print(err);quit(1));
quit;
