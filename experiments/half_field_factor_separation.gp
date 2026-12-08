\\ Run at repository root: gp -q -f -s 384000000 experiments/half_field_factor_separation.gp
must(v,msg)=if(!v,error(msg));
bar(v)=subst(lift(v),'y,1/z);
bi(I)=idealhnf(nf,conjmat*idealhnf(nf,I));
times(a,b)=idealmul(nf,a,b);
divid(a,b)=idealdiv(nf,a,b);
power(a,e)=idealpow(nf,a,e);
hnf(a)={my(d=denominator(a));mathnf(d*a)/d;};
acts(t)=matrix(n,n,i,j,nfalgtobasis(nf,t*nfbasistoalg(nf,one[,j]))[i]);
gen(A)={
  my(s=bnfisprincipal(nf,A,1));
  must(s[1]==0*s[1],"PARI principal class test");
  my(b=nfbasistoalg(nf,s[2]));
  must(idealhnf(nf,b)==A,"exact ideal generator verification");
  b;
};

\\ Half-field basis, upper embedding, its rational left inverse, lower
\\ conjugation, exact coefficient Gram, and the upper fixing action.
halfdata(s,action)={
  my(low=bnfinit(minpoly(s,'x),1),d=poldegree(low.pol));
  my(cols=matrix(n,d,i,j,nfalgtobasis(nf,subst(lift(low.zk[j]),'x,s))[i]));
  my(li=(cols~*cols)^-1*cols~,cc=li*conjmat*cols,g=coeffbase*cols);
  must(action*cols==cols && conjmat*cols==cols*cc && denominator(cc)==1,"half-field actions");
  [low,cols,li,cc,g~*g,action]
};
lowbar(H,A)=idealhnf(H[1],H[4]*idealhnf(H[1],A));
lowbarelt(H,a)=nfbasistoalg(H[1],H[4]*nfalgtobasis(H[1],a));
embedelt(H,a)=nfbasistoalg(nf,H[2]*nfalgtobasis(H[1],a));
extendideal(H,A)={
  my(upper=H[2]*A);
  \\ K is quadratic over either lower CM field, with integral basis (1,z).
  hnf(matconcat([upper,Zm*upper]))
};
addproduct(A,B)={
  my(parts=vector(matsize(A)[2]));
  for(i=1,#parts,
    my(M=matconcat(vector(n,j,nfeltmul(nf,A[,i],one[,j]))));
    parts[i]=M*B);
  hnf(matconcat(parts))
};
contractideal(H,A)={
  my(zfix=matkerint(denominator(A)*(H[6]-one)*A),J=hnf(H[3]*A*zfix));
  must(J==idealhnf(H[1],J),"lower ideal in actual integral basis");J
};

\\ Binary powering with LLL reduction after each operation. Carry the
\\ scalars only to construct a separately checked finite norm-one witness.
compact_product(H,A)={
  my(inv=idealinv(H[1],A),rr=qflllgram(inv~*H[5]*inv),a=nfbasistoalg(H[1],inv*rr[,1]));
  my(B=idealmul(H[1],A,a));must(denominator(B)==1,"compact integral lower ideal");[B,a]
};
lowerpower(H,V)={
  my(low=H[1],id=matid(poldegree(low.pol)),pos=idealintersect(low,V,id));
  must(idealdiv(low,pos,lowbar(H,pos))==V,"local positive part");
  my(B=id,lam=1);
  for(j=1,#binary(9),
    my(pair=compact_product(H,idealpow(low,B,2)));B=pair[1];lam=pair[2]*lam^2;
    if(binary(9)[j],pair=compact_product(H,idealmul(low,B,pos));B=pair[1];lam*=pair[2]));
  must(B==idealmul(low,lam,idealpow(low,pos,9)),"exact lower ideal power and scaling");
  my(Bu=idealdiv(low,B,lowbar(H,B)),kap=lam/lowbarelt(H,lam));
  must(idealmul(low,Bu,lowbar(H,Bu))==id && Bu==idealmul(low,kap,idealpow(low,V,9)),"unitary lower power");
  [Bu,embedelt(H,kap)]
};
twoCM(C,B)={
  my(V=vector(2),ans=vector(2),ext=vector(2));
  for(j=1,2,my(H=CM[j],target=times(C,idealhnf(nf,H[6]*C)));
    V[j]=contractideal(H,target);
    must(extendideal(H,V[j])==target,"norm contraction and full extension");
    must(idealnorm(H[1],V[j])^2==idealnorm(nf,target),"relative norm size");
    ans[j]=lowerpower(H,V[j]);ext[j]=extendideal(H,ans[j][1]);
    printf("  %s class_norm=%s class_power=%s lower_power=9 lower_N_positive_part=%s\n",if(j==1,"F","E"),bnfisprincipal(H[1],V[j],0),bnfisprincipal(H[1],ans[j][1],0),idealnorm(H[1],idealintersect(H[1],V[j],matid(n/2)))));
  must(times(extendideal(CM[1],V[1]),extendideal(CM[2],V[2]))==power(C,2),"two norm ideals multiply to C squared");
  my(T=divid(C,times(ext[1],ext[2])),principal=bnfisprincipal(nf,T,0));
  must(principal==0*nf.cyc~,"PARI principal target of final norm-one test");
  my(b=gen(power(B,17)),u=bar(b)/b/(ans[1][2]*ans[2][2]));
  must(u*bar(u)==1 && idealhnf(nf,u)==T && times(u,times(ext[1],ext[2]))==C,"explicit final norm-one generator and two-CM identity");
  my(Pfe=addproduct(CM[1][2]*ans[1][1],CM[2][2]*ans[2][1]));
  [ext[1],ext[2],u,Pfe]
};

runfixture(mult,tag)={
  my(I=times(P,mult),D=divid(I,bi(I)));
  \\ Compute a small integral ideal B in [I]^9, then C=B/bar B.
  my(I9=power(I,9),inv=idealinv(nf,I9),red=qflllgram((coeffbase*inv)~*(coeffbase*inv)));
  my(liftz=nfbasistoalg(nf,inv*red[,1]),B=times(I9,liftz),C=divid(B,bi(B)));
  my(kappa=liftz/bar(liftz));
  must(denominator(B)==1 && times(C,bi(C))==one,"integral B and unitary C");
  must(C==times(power(D,9),kappa),"actual class correction for [C]=[D]^9");
  my(J=divid(I,C),ob=divid(J,bi(J)));
  must(bnfisprincipal(nf,ob,0)==0*nf.cyc~,"PARI principal quotient");
  \\ Norm-one prescribed generator via principal I^17 and the known scaling,
  \\ not Lenstra--Silverberg. Each returned generator is independently checked.
  my(a=gen(power(I,17)),nu0=(bar(a)/a)/(kappa^2));
  must(nu0*bar(nu0)==1 && idealhnf(nf,nu0)==ob,"norm-one generator");
  my(classI=bnfisprincipal(nf,I,0),classD=bnfisprincipal(nf,D,0),classC=bnfisprincipal(nf,C,0),seen=List());
  printf("case=%s shear_N=%s shear_vpi=%d class_I=%s class_D=%s class_C=%s norm_B=%s\n",tag,nfeltnorm(nf,mult),idealval(nf,mult,dyadic),classI,classD,classC,idealnorm(nf,B));
  my(cmout=twoCM(C,B),cmprod=times(cmout[1],cmout[2]),ucm=cmout[3]);
  for(flip=0,1,
    \\ pi/bar(pi)=-z, a norm-one unit, giving both parity branches.
    my(nu=nu0*(-z)^flip,t=if(nu==-1,z^(n/2),1+nu));
    must(t/bar(t)==nu && idealhnf(nf,nu)==ob,"Hilbert 90 lift");
    my(rev=divid(J,t),v=idealval(nf,rev,dyadic),r=v%2,strip=divid(rev,(1-z)^r));
    must(bi(rev)==rev && idealval(nf,strip,dyadic)%2==0,"invariance, even dyadic valuation");
    my(fix=strip*matkerint(denominator(strip)*(conjmat-one)*strip));
    my(low=hnf(leftInv*fix),realpart=emb*low,extended=hnf(matconcat([realpart,Zm*realpart])));
    must(matsize(low)==[n/2,n/2] && extended==strip,"literal lower contraction and extension");
    my(transport=t*(1-z)^r,restored=times(transport,times(C,extended)));
    must(restored==I,"full reconstructed input");
    my(alpha=3+z+1/z,probe=nfbasistoalg(nf,times(C,extended)[,1]),childweight=alpha*transport*bar(transport));
    must(childweight==bar(childweight) && nfelttrace(nf,childweight*probe*bar(probe))==nfelttrace(nf,alpha*(transport*probe)*bar(transport*probe)),"weighted transport");
    my(vfull=transport*ucm,fullprod=times(extended,cmprod),gramalpha=alpha*vfull*bar(vfull));
    must(times(vfull,fullprod)==I && gramalpha==childweight,"three extended factors and transported weight");
    my(Padd=addproduct(realpart,cmout[4]),change=fullprod^-1*Padd);
    must(denominator(change)==1 && abs(matdet(change))==2 && hnf(matconcat([Padd,Zm*Padd]))==fullprod,"additive three-factor product, index and saturation");
    listput(seen,r);
    printf("  generator_root_shift=%d vpi_after_H90=%d dyadic_remainder=%d descended_rank=%d extended=exact rebuilt=exact all_three_factors=exact additive_index=2\n",flip,v,r,matsize(low)[1]);
  );
  must(Set(Vec(seen))==[0,1],"both ramified branches");
};

run()={
  n=32;my(q=2*n,d=n/2);
  my(poly=Polrev(vector(d,j,q-2*lift(Mod(5,q)^(j-1))),'x));
  my(hminus=q*polresultant('x^d-1,poly)/(2*q)^d);must(hminus==17,"relative class resultant");
  nf=bnfinit('y^n+1,1);z=Mod('y,'y^n+1);one=matid(n);
  coeffbase=matrix(n,n,i,j,polcoef(nf.zk[j],i-1));
  conjmat=matrix(n,n,i,j,nfalgtobasis(nf,bar(nf.zk[j]))[i]);
  emb=matrix(n,n/2,i,j,nfalgtobasis(nf,(z+1/z)^(j-1))[i]);
  leftInv=(emb~*emb)^-1*emb~;Zm=acts(z);
  my(sig=matrix(n,n,i,j,nfalgtobasis(nf,subst(lift(nf.zk[j]),'y,-z))[i]));
  CM=[halfdata(z^2,sig),halfdata(z-1/z,sig*conjmat)];
  dyadic=idealprimedec(nf,2)[1];P=idealhnf(nf,193,z-94);
  must(nf.cyc==[17] && bnfisprincipal(nf,P,0)!=0*nf.cyc~,"PARI nonprincipal P");
  printf("K_degree=%d M_degree=%d resultant_h_minus=%d bnf_cyc=%s\n",n,n/2,hminus,nf.cyc);
  printf("actual lower class groups F=%s E=%s\n",CM[1][1].cyc,CM[2][1].cyc);
  runfixture(Mod(1,'y^n+1),"P");
  runfixture((1-z)*(1+2*z),"integral_principal_shear");
  runfixture((1+2*z)/(1-z)^3,"fractional_principal_shear");
};
iferr(run(),e,print(e);quit(1));quit;
