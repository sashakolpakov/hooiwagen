\\ Input-derived profile and scaled dual intersection of a marked rank-two shear.
\\ From the repository root: gp -q -f -s 512000000 experiments/semistable_input_profile.gp
\\ The acquisition function receives only an integral Gram and scalar action.
\\ We try the first standard real subfield compatible with the ideal norm;
\\ its degree is eight in the fixture. The normalized mean cap is three.
\\ Native fractional ideals and the historical word are used only in comparison.

check(ok,msg)=if(!ok,error(msg));
cf(a,n)=Vecrev(lift(a),n)~;
cm(a,X,n)=matconcat(vector(n,j,cf(a*X^(j-1),n)));
bd(A,B)={my(s=matsize(A),t=matsize(B));matconcat([A,matrix(s[1],t[2]);matrix(t[1],s[2]),B])};
hnf(M)={my(d=denominator(M));mathnf(d*M)/d};
same(A,B)={my(T=A^-1*B);denominator(T)==1 && abs(matdet(T))==1};
cb(c,t)={my(p=2,q=t,r=c[1]);for(j=2,#c,r+=c[j]*q;[p,q]=[q,t*q-p]);r};
realcoeff(b,n)={my(c=cf(b,n));concat([c[1]],vector(7,j,c[2*j+1]))};

make_input()={
  my(n=32,d=2*n,p=449,r=24,nf=nfinit('z^n+1),X=Mod('z,'z^n+1));
  my(v=1+X^2+X^22,h=v*(1+X^-2+X^-22),s=1+X+X^2,H=cm(h,X,n));
  my(P=idealhnf(nf,p,X-r),Pb=idealhnf(nf,p,X-lift(1/Mod(r,p))));
  my(U=matconcat(vector(n,j,cf(nf.zk[j],n)))*idealdiv(nf,P,Pb));
  my(L=matconcat([U,cm(s,X,n)*H^-1*U;matrix(n,n),U]),Ju=U^-1*cm(X,X,n)*U);
  \\ Change the basis by simultaneous and individual transvections in both lanes.
  my(A=matid(d));
  for(t=1,3,for(i=1,d,my(k=1+(7*i+11*t)%d);if(i!=k,A[,i]+=(-1)^(i+t)*A[,k])));
  check(abs(matdet(A))==1,"unimodular input scramble");
  [p^2*(L*A)~*(L*A),A^-1*bd(Ju,Ju)*A,[L*A,h,v,U]]
};

pair_ideal(G,J,n)={
  my(d=matsize(G)[1],W=G,readings=vector(n),V=matrix(n,0));
  for(k=1,n,readings[k]=W;W=W*J);
  \\ A column records all coefficients (G J^k)_{ij} of the pairing H(e_i,e_j).
  \\ The Z-span is already an R-ideal because the marking is integral.
  for(j=1,d,V=mathnf(matconcat([V,matrix(n,d,k,i,readings[k][i,j])])));
  V
};

acquire(G,J)={
  my(d=matsize(G)[1],n=d/2,X=Mod('z,'z^n+1),Y=X^2,Id=matid(d));
  check(n==32 && denominator(J)==1 && denominator(G)==1 && content(G)==1 &&
        J^n==-Id && J~*G*J==G,"primitive marked input at degree 32");
  my(detG=matdet(G),g=sqrtnint(detG,d));check(g^d==detG,"exact determinant scale");
  my(V=hnf(pair_ideal(G,J,n)/g),C=matrix(n,n,i,j,cf(X^(-(j-1)),n)[i]));
  check(denominator(V^-1*cm(X,X,n)*V)==1 && same(V,C*V),"real pairing ideal");
  \\ Coefficient dot product is normalized trace of x*bar(y). For this
  \\ conjugation-stable ideal, coefficient dual equals inverse fractional ideal.
  my(E=hnf((V~)^-1),detE=abs(matdet(E)),lower=1);
  \\ For b in degree lower, [R:b^2 R] is a (2*n/lower)-th power.
  while(lower<=n/2 && !ispower(detE,2*n/lower),lower*=2);
  check(lower==8,"first norm-compatible standard real subfield in this fixture");
  my(power=2*n/lower,Ntarget=sqrtnint(detE,power));
  check(denominator(E)==1 && Ntarget^power==detE && isprime(Ntarget),"field norm from ideal index");
  my(p=Ntarget,roots=List());
  for(k=1,p-1,if(lift(Mod(k,p)^n)==p-1,
    my(row=vector(n,j,lift(Mod(k,p)^(j-1))));
    if(lift(Mod(row*E,p))==vector(n),listput(roots,k))));
  check(#roots>0,"find split support from the inverse pairing ideal");

  my(f='y);for(i=1,3,f=f^2-2);
  my(t=Mod('y,f),T=Y+Y^-1,cap=3,found=List(),visited=0,modpass=0,normpass=0,pospass=0);
  my(row=vector(7,j,lift(Mod(roots[1],p)^(2*j)+Mod(roots[1],p)^(-2*j))));
  for(b0=1,cap,if(b0^8>=Ntarget,
    forvec(c=vector(7,j,[1-b0,b0-1]),
      visited++;
      if((b0+row*c~)%p,next);
      modpass++;my(cc=concat([b0],c),b8=cb(cc,t));if(norm(b8)!=Ntarget,next);
      normpass++;my(cp=charpoly(-b8));if(vecmin(Vec(cp))<=0,next);
      \\ All roots of cp are real. Positive coefficients exclude nonnegative roots.
      pospass++;my(b=cb(cc,T),M=cm(b,X,n));
      if(hnf(M^2*V)==matid(n),listput(found,cc)))));
  my(ans=Set(Vec(found)));check(#ans>0,"a profile passes the exact full-field ideal equality");
  my(N=(hnf(matconcat([Id,G/g]))~)^-1);
  check(denominator(N)==1 && denominator(G*N/g)==1 && denominator(N^-1*J*N)==1,
        "marked intersection with the scaled dual");
  my(coeff=cf(cb(ans[1],T),n),mult=matrix(d,d));
  forstep(i=n,1,-1,mult=mult*J+coeff[i]*Id);
  my(B=mult^-1*N,Q=B~*(G/g)*B);
  check(denominator(Q)==1 && matdet(Q)==1,"intrinsic divided intersection is integral unimodular");
  print("input_only dimension=",d," pairing_values=",d^2," primitive_content=",content(G),
        " determinant_scale=",g," inverse_pairing_ideal_index=",detE);
  print("input_only first_norm_compatible_degree=",lower," lower_field_norm=",Ntarget," split_support=",Vec(roots),
        " enumeration=",visited," modular_pass=",modpass," norm_pass=",normpass,
        " positive_pass=",pospass," exact_ideal_pass=",#ans);
  print("input_only profiles_in_cosine_basis=",ans," scaled_dual_intersection_index=",abs(matdet(N)),
        " divided_intersection_integral_unimodular=1");
  [ans,V,E,N,g]
};

compare(out,native)={
  my(L=native[1],h=native[2],v=native[3],U=native[4],n=32,X=Mod('z,'z^n+1),T=X^2+X^-2);
  my(ans=out[1],V=out[2],E=out[3],N=out[4],g=out[5],H=cm(h,X,n));
  check(hnf(H^2*V)==matid(n) && same(E,H^2),"pairing ideal against native chart");
  check(same(L*N,bd(H*U,H*U)),"native scaled dual intersection hU direct sum hU");
  my(f='y);for(i=1,3,f=f^2-2);my(nf8=nfinit(f),t=Mod('y,f),hc=realcoeff(h,n),h8=cb(hc,t));
  check(cb(hc,T)==h,"native comparison profile in lower field");
  my(squares=0,firstsqrt,firstcost);
  for(i=1,#ans,my(b8=cb(ans[i],t),b=cb(ans[i],T),u=b8/h8,rt=nfroots(nf8,'x^2-u));
    check(#rt==2 && rt[1]^2==u && abs(norm(rt[1]))==1 &&
          denominator(nfalgtobasis(nf8,rt[1]))==1,"exact square of an integral real unit");
    my(eps=subst(lift(rt[1]),'y,T),w=eps*v,wc=cf(w,n));
    check(eps^2*h==b && denominator(U^-1*wc)==1 && wc~*wc==3 &&
          w*subst(lift(w),'z,X^-1)==b,"native source word and physical energy");
    if(i==1,firstsqrt=realcoeff(eps,n);firstcost=g*(wc~*wc));
    squares++);
  print("native_compare historical_profile=",hc," first_is_historical=",ans[1]==hc,
        " unit_squares=",squares," first_unit_root_in_cosine_basis=",firstsqrt,
        " first_physical_squared_norm=",firstcost," scaled_dual_is_hU_twice=1")
};

run()={my(published=make_input(),out=acquire(published[1],published[2]));compare(out,published[3])};
iferr(run(),err,print(err);quit(1));
quit;
