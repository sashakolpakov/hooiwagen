\\ PARI/GP. Run gp -q -f check_visible_signed_tower_defects.gp.
default(parisizemax, 500000000);
vpowers(x,n) = Col(vector(n,i,polcoef(lift(x),i-1)));
fieldel(z) = Polrev(Vec(z),'x);

check_defect(n,b,aa,cc) = {
  my(K=nfinit('x^n+1), root=Mod('x,'x^n+1), one=matid(n), d=2-root);
  my(aut(a)=nfgaloisapply(K,1/root,a));
  my(power=matrix(n,n,i,j,nfalgtobasis(K,root^(j-1))[i]));
  my(rot=matrix(n,n,i,j,vpowers(root^j,n)[i]));
  my(eta=root^(n/b), F=prod(k=1,logint(n/b,2),3+root^(n/(b*2^k))));
  my(theta=3+eta+1/eta, eideal=idealhnf(K,3+eta));
  my(multth=matrix(n,n,i,j,vpowers(theta*root^(j-1),n)[i]));
  my(A=idealadd(K,d,aa), C=idealadd(K,d,cc), trueL=idealmul(K,F,eideal));
  my(phys=idealdiv(K,idealmul(K,trueL,A),aut(C)), change=one);
  for(j=1,2*n,my(u=1+(5*j+1)%n, v=1+(3*j+2)%n); if(u!=v,change[,u]+=(-1)^j*change[,v]));
  my(B=power^-1*phys*change, mark=B^-1*rot*B, gram=B~*multth*B);
  my(anchor=Col(vector(n,i,if(i<=3,i,0))), scalar=Mod(fieldel(B*anchor),K.pol));
  my(orbit=matrix(n,n,i,j,(mark^(j-1)*anchor)[i]));
  my(I=idealhnf(K,power*orbit^-1), weight=Mod(fieldel(Col(vector(n,j,anchor~*gram*orbit[,j]))),K.pol));
  my(D=idealdiv(K,I,F), V=idealmul(K,weight,idealmul(K,D,aut(D))));
  my(cleared=idealmul(K,d*(2-1/root),V), H=cleared);
  for(j=1,n/b-1,H=idealadd(K,H,nfgaloisapply(K,root^(1+2*b*j),cleared)));
  if(H!=idealmul(K,theta,idealmul(K,eideal,aut(eideal))),error("incorrect stable ideal"));
  my(W=idealdiv(K,V,H), A0=idealadd(K,d,idealintersect(K,W,one)));
  my(C0=idealadd(K,d,idealintersect(K,idealinv(K,W),one)));
  my(E0=idealdiv(K,d,idealmul(K,A0,C0)), Z=idealadd(K,d,gcd(aa,cc)));
  if(idealmul(K,Z,A0)!=A || idealmul(K,Z,C0)!=C,error("incorrect signed allocation"));
  my(corrected=idealdiv(K,idealmul(K,I,aut(idealmul(K,C0,Z))),idealmul(K,A0,Z)));
  if(corrected!=idealdiv(K,trueL,scalar),error("incorrect corrected ideal in marked chart"));
  my(quot=subst(lift(scalar),'x,-root)/scalar, M=idealdiv(K,D,nfgaloisapply(K,-root,D)));
  my(raw=idealdiv(K,quot,M), rawA=idealadd(K,d,idealintersect(K,idealinv(K,raw),one)));
  my(rawC=aut(idealadd(K,2-1/root,idealintersect(K,raw,one))));
  if(rawA!=A || rawC!=C,error("one-cut quotient lost the common allocation"));
  if(quot*subst(lift(quot),'x,1/root)!=subst(lift(weight),'x,-root)/weight,error("incorrect quotient metric"));
  if(n==8,
    my(pb=power^-1*trueL, gL=pb~*multth*pb, a=denominator(gram), c=denominator(gL));
    my(u=qfminim(a*gram,,1,2)[3][,1], v=qfminim(c*gL,,1,2)[3][,1]);
    my(mu=u~*gram*u, muL=v~*gL*v, rw=(2-1/root)*Mod(fieldel(B*u),K.pol));
    my(vpow=vpowers(rw,n), lifted=vpow~*multth*vpow);
    if(mu>9*muL || lifted>81*muL || denominator(trueL^-1*nfalgtobasis(K,rw))!=1,error("cap test failed"));
    print("degree 8 squared grades  input=",mu," tower=",muL," lifted=",lifted)
  );
  print("degree ",n," A=",aa," C=",cc," visible=",idealnorm(K,A0),",",idealnorm(K,C0)," ambiguity=",idealnorm(K,E0)," recovered=1");
}

check_defect(8,2,257,1);
check_defect(8,2,1,257);
check_defect(32,4,641,6700417);
check_defect(32,4,4294967297,6700417);
check_defect(32,4,641,641);
