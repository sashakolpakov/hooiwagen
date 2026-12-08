\\ Exact finite replay. branch receives the public matrices, seed and guide only.
check(ok,msg) = if(!ok,error(msg));
coeffs(z,n) = vector(n,j,polcoef(lift(z),j-1,'y))~;
elem(c,Z) = sum(j=1,#c,c[j]*Z^(j-1));
primitive(c) = c/content(c);
sqcost(v,G) = v~*G*v;
action(t,j,Z) = subst(lift(t),'y,Z^j);
orbit(v,J,n) = matconcat(vector(n,j,J^(j-1)*v));
mult(t,Z,n) = matconcat(vector(n,j,coeffs(t*Z^(j-1),n)));

real_lines(a,n,nf,Z) = {
  my(m=n/2, basis=vector(m,j,if(j==1,1,Z^(j-1)+Z^(-(j-1)))),
     ratio=a/action(a,5,Z), roots=nfroots(nf,'x^2-ratio), result=List(), ranks=List());
  for(i=1,#roots,
    my(b=Mod(roots[i],Z.mod));
    check(action(b,-1,Z)==b,"root in K lies outside F");
    my(E=matconcat(vector(m,j,coeffs(action(basis[j],5,Z)-b*basis[j],n))),V=matker(E));
    listput(ranks,matsize(V)[2]);
    check(matsize(V)[2]<=1,"excess rational kernel dimension");
    if(matsize(V)[2],
      my(s=sum(j=1,m,V[j,1]*basis[j]));
      check(poldegree(lift(a*s^2))<=0,"profile multiple is not rational");
      listput(result,s);
    );
  );
  [Vec(result),Vec(ranks)];
};

branch(n,G,J,v,k) = {
  my(P='y^n+1,Z=Mod('y,P),nf=nfinit(P),M=orbit(v,J,n),
     h=elem(vector(n,j,v~*G*M[,j]),Z), stats=List(), points=List(), best=0);
  for(phase=0,1,
    my(u=if(phase==0,1,1+Z),a=h*u*action(u,-1,Z)/k,
       found=real_lines(a,n,nf,Z), grades=List());
    for(j=1,#found[1],
      my(t=u*found[1][j],z=primitive(M*coeffs(t,n)),grade=sqcost(z,G));
      listput(grades,grade);
      if(best==0 || grade<best,best=grade;points=List());
      if(grade==best,for(krot=0,2*n-1,listput(points,J^krot*z)));
    );
    listput(stats,[#found[2],found[2],vecsort(Vec(grades))]);
  );
  [best,Set(Vec(points)),Vec(stats)];
};

run() = {
  my(n=8,P='y^n+1,Z=Mod('y,P),I=matid(n),unit=(1+Z^2+Z^(-2))^5,
     J0=mult(Z,Z,n),D=mult(1/unit,Z,n),S=I);
  \\ Fixed determinant-one scrambles, applied only in fixture preparation.
  for(j=1,n-1,S[,j]+=(-1)^j*(j+1)*S[,j+1]);
  forstep(j=n,2,-1,S[,j]+=(j+2)*S[,j-1]);
  check(matdet(S)==1,"bad fabrication chart");
  my(G=S~*D~*D*S,J=S^-1*J0*S,truth=Set(vector(2*n,j,S^-1*coeffs(unit*Z^(j-1),n))));
  check(denominator(G)==1 && denominator(J)==1 && J~*G*J==G,"bad physical data");
  print("n=",n," det(G)=",matdet(G));
  print("Published input J=",J,"; G=",G);
  my(seeds=[1,1,1+Z,3+4*Z^(n/2),2+Z,1],guides=[1,7/9,1,1,1,(3+Z+1/Z)^2],
     expected=[1,1,1,25,0,11],names=["real","rational rescale","odd phase","phase miss","empty","full-degree guide"]);
  for(i=1,#seeds,
    my(v=S^-1*coeffs(seeds[i],n),res=branch(n,G,J,v,guides[i]));
    check(res[1]==expected[i],"wrong restricted minimum");
    if(i<=3,check(res[2]==truth,"scrambled physical first shell mismatch"),
       check(#setintersect(res[2],truth)==0,"unexpected minimum in misaligned branch"));
    if(i==4,check(#res[2]==2*n && vector(2*n,j,sqcost(res[2][j],G))==vector(2*n,j,25),"bad higher shell"));
    print(names[i]," v=",v~," k=",guides[i]," even/odd [#roots,kernel dims,grades]=",
          res[3]," optimum=",res[1]," signed words=",#res[2]);
  );
  my(nf=nfinit(P),tests=[1,5/unit^2,2+Z+1/Z,5+2*(Z+1/Z)],
     rankexpected=[[1,1],[1,1],[0,0],[]]);
  for(i=1,#tests,
    my(r=real_lines(tests[i],n,nf,Z));
    check(r[2]==rankexpected[i],"scalar square-class control failed");
    print("scalar ",i,": square roots=",#r[2],", rational kernel dimensions=",r[2]);
  );
  my(st=branch(2,matid(2),[0,-1;1,0],[1,0]~,1));
  check(st[1]==1 && #st[2]==4 && st[3][1][3]==[1] && st[3][2][3]==[2],"degree-two boundary");
  print("n=2 even/odd grades=",st[3][1][3],",",st[3][2][3],"; shortest count=",#st[2]);
};
run();
quit;
