\\ Run with gp -q -f -s 256000000 experiments/frobenius_norm_completion.gp
\\ Known solver inputs: the fractional ideal I and the positive field value h.
\\ The fixture's named word is reserved for the independent final comparison.

ck(ok,msg)=if(!ok,print("FAILED ",msg);quit(1));
col(x)=Vecrev(lift(x),n)~;
elt(v)=Mod(Polrev(v,'z),pol);
aut(x,e)=subst(lift(x),'z,zz^e);
mult(x)=matrix(n,n,i,j,col(x*zz^(j-1))[i]);
automatrix(e)=matrix(n,n,i,j,col(zz^(e*(j-1)))[i]);
autoideal(A,s)=idealhnf(nf_,zi^-1*s*zi*A);
ingrid(invA,v)=denominator(invA*v)==1;

local_generator(I)={
  my(pr=idealprimedec(nf_,3),val=vector(#pr,j,idealval(nf_,I,pr[j])));
  my(gens=vector(#pr),c,hit);
  ck(#pr==2,"the two dyadic-cyclotomic primes above three");
  for(j=1,n,
    c=nfbasistoalg(nf_,I[,j]);
    hit=vector(#pr,k,nfeltval(nf_,c,pr[k])==val[k]);
    if(vecmin(hit),return(c));
    for(k=1,#pr,if(hit[k],gens[k]=c)));
  ck(gens[1]!=0 && gens[2]!=0,"local generators missing");
  c=gens[1]+gens[2];
  ck(vecmin(vector(#pr,j,nfeltval(nf_,c,pr[j])==val[j])),"simultaneous generator");
  c;
};

residue(I,I3,sI,J,h)={
  my(C=zi*idealdiv(nf_,I3,sI),c=local_generator(I));
  my(rc=C^-1*col(c^3/aut(c,3)),r,invI3=(3*zi*I3)^-1);
  ck(denominator(rc)%3,"local multiplier coordinates");
  r=elt(C*lift(Mod(rc,3)));
  for(j=1,n,
    my(u=nfbasistoalg(nf_,I[,j]));
    ck(ingrid(invI3,col(u^3-r*aut(u,3))),"Frobenius multiplier on full I basis"));
  my(jb=zi*J,raw=jb^-1*col(r*aut(h,3)));
  ck(denominator(raw)==1,"global shift membership");
  jb*lift(Mod(raw,3));
};

nearest_coords(gs,target)={
  my(v=vector(n)~);
  forstep(i=n,1,-1,v[i]=round(target[i]-sum(j=i+1,n,gs[i,j]*(v[j]-target[j]))));
  v;
};

\\ Exact centered ellipsoid enumeration checks the nearest-plane proposal.
visit(i,slack,gs,target,v)={
  if(i==0,return([v,1]));
  my(nodes=1,trial);
  my(off=sum(j=i+1,n,gs[i,j]*(v[j]-target[j]))-target[i]);
  my(a=numerator(off),den=denominator(off),rad=sqrtint(floor(slack*den^2/gs[i,i])));
  for(k=ceil((-rad-a)/den),floor((rad-a)/den),
    v[i]=k;trial=visit(i-1,slack-gs[i,i]*(k+off)^2,gs,target,v);nodes+=trial[2];
    if(type(trial[1])=="t_COL",return([trial[1],nodes])));
  [0,nodes];
};

decode(J,hval,shift,X)={
  my(hm=mult(1/hval),base=3*zi*J,g=base~*hm*base);
  ck(g==g~ && 3^n>2^n*X^4,"strict half-distance certificate");
  my(u=qflllgram(g));ck(abs(matdet(u))==1,"lattice basis change");
  my(red=base*u,gs=qfgaussred(u~*g*u),target=red^-1*(-shift));
  my(v=nearest_coords(gs,target),proposal=shift+red*v,ok=proposal~*hm*proposal<=1);
  my(trial=visit(n,1,gs,target,vector(n)~));ck(type(trial[1])=="t_COL","empty prescribed coset");
  my(w=shift+red*trial[1]);if(ok,ck(w==proposal,"independent nearest-plane proposal"));
  ck(ingrid(base^-1,w-shift) && w~*hm*w==1,"coset and weighted length");
  ck(elt(w)*aut(elt(w),-1)==hval,"completed field absolute square");
  print("frobenius coset_basis_checks=",n," norm_squared=1 nd_above_two=1 nearest_plane=",
        ok," centered_enumeration_nodes=",trial[2]);
  elt(w);
};

recover_ideal(I,I3,sI,D,h,y)={
  my(rhs=idealdiv(nf_,idealmul(nf_,y/aut(h,3),sI),I3),fac=idealfactor(nf_,D));
  my(count=matsize(fac)[1],ps=vector(count,j,idealhnf(nf_,fac[j,1])));
  if(!count,ck(rhs==matid(n),"empty cofactor support");return(I));
  my(sps=vector(count,j,autoideal(ps[j],sigmat)));
  my(m=matrix(count,count,i,j,3*(i==j)-(ps[i]==sps[j])));
  my(ex=m^-1*vector(count,j,idealval(nf_,rhs,fac[j,1]))~);
  ck(denominator(ex)==1 && vecmin(ex)>=0,"cofactor exponent solution");
  my(A=matid(n),used=vector(count),raw=1);
  for(j=1,count,
    ck(ex[j]<=fac[j,2],"cofactor exponent outside support");
    A=idealmul(nf_,A,idealpow(nf_,ps[j],ex[j]));
    if(!used[j],my(conjP=autoideal(ps[j],barmat),k=1);while(k<=count && ps[k]!=conjP,k++);
      ck(k<=count && fac[k,2]==fac[j,2],"conjugate prime support");
      if(k==j,ck(fac[j,2]%2==0,"fixed prime parity"),raw*=fac[j,2]+1);
      used[j]=1;used[k]=1));
  ck(idealmul(nf_,A,autoideal(A,barmat))==D,"conjugate cofactor factorization");
  ck(idealdiv(nf_,idealpow(nf_,A,3),autoideal(A,sigmat))==rhs,"full valuation identity");
  print("cofactor support_primes=",count," raw_allocations=",raw," recovered_norm=",idealnorm(nf_,A),
        " checked_ideal_equations=2");
  idealmul(nf_,I,A);
};

prescribed_generator(V,h)={
  my(base=zi*V,g=base~*mult(1/h)*base);
  ck(g==g~ && denominator(g)==1 && matdet(g)==1,"generator Gram");
  my(u=qflllgram(g));ck(abs(matdet(u))==1,"generator basis change");
  for(j=1,n,if(u[,j]~*g*u[,j]==1,
    my(x=elt(base*u[,j]));
    ck(x*aut(x,-1)==h && idealhnf(nf_,x)==V,"prescribed generator certificate");
    return(x)));
  error("fixture LLL basis contains no generator");
};

complete(I,h)={
  my(I3=idealpow(nf_,I,3),sI=autoideal(I,sigmat),J=idealmul(nf_,I3,autoideal(sI,barmat)));
  my(D=idealdiv(nf_,h,idealmul(nf_,I,autoideal(I,barmat))),N=idealnorm(nf_,D),X=sqrtint(N));
  ck(denominator(D)==1 && X^2==N,"integral relative cofactor");
  my(hval=h^3*aut(h,3));ck(idealnorm(nf_,J)^2/norm(hval)==1/X^8,"weighted covolume");
  my(shift=residue(I,I3,sI,J,h),y=decode(J,hval,shift,X),V=recover_ideal(I,I3,sI,D,h,y));
  my(x=prescribed_generator(V,h),ws=Set(vector(2*n,j,x*zz^(j-1))),invI=(zi*I)^-1);
  ck(#ws==2*n,"root rotations");
  for(j=1,#ws,ck(ingrid(invI,col(ws[j])) && ws[j]*aut(ws[j],-1)==h &&
                   ws[j]^3*aut(ws[j],-3)==y,"original witness"));
  [ws,X,V];
};

asymmetric_check(I,w)={
  my(g=1+zz^(n/4)+zz^(3*n/4));ck(g*aut(g,-1)==3,"quadratic factor over 3");
  my(Ia=idealmul(nf_,I,g),I3=idealpow(nf_,Ia,3),sI=autoideal(Ia,sigmat));
  my(J=idealmul(nf_,I3,autoideal(sI,barmat)),inv=(3*zi*J)^-1);
  my(pr=idealprimedec(nf_,3),vals=vecsort(vector(#pr,j,idealval(nf_,Ia,pr[j]))));
  ck(vals==[-1,0],"asymmetric local valuations");
  for(j=1,2,my(x=g^j*w,sh=residue(Ia,I3,sI,J,x*aut(x,-1)));
    ck(ingrid(inv,col(x^3*aut(x,-3))-sh),"asymmetric Frobenius congruence");
    ck((sh==0)==(j==2),"unit and nonunit residues"));
  print("local_only source_valuations=",vals," unit_shift_nonzero=1 nonunit_shift_zero=1");
};

run()={
  n=64;pol='z^n+1;zz=Mod('z,pol);nf_=nfinit(pol);
  zi=matrix(n,n,i,j,polcoef(nf_.zk[j],i-1));sigmat=automatrix(3);barmat=automatrix(-1);
  my(root=9,splitp=257);ck(isprime(splitp) && Mod(root,splitp)^n==-1,"split prime fixture");
  my(P=idealhnf(nf_,splitp,'z-root),w=(2+zz)/3,h=w*aut(w,-1),I=idealdiv(nf_,w,P));
  ck(idealnorm(nf_,P)==splitp && denominator(zi*I)%3==0,"fractional source ideal");
  my(pr=idealprimedec(nf_,3),vals=vector(#pr,j,idealval(nf_,I,pr[j])));
  ck(vals==[-1,-1],"3-adic input valuations");
  my(out=complete(I,h),expected=Set(vector(2*n,j,w*zz^(j-1))));
  ck(out[1]==expected && out[2]==splitp && out[3]==idealhnf(nf_,w),"independent fixture comparison");
  print("degree=",n," coefficient_prime=3 source_valuations=",vals,
        " X0=",out[2]," full_original_words=",#out[1]," reference_set_equal=1");
  asymmetric_check(I,w);
};
run();
