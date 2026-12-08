\\ PARI/GP 2.17; invoke gp -fq replay.gp
default(parisize,200000000);
default(realprecision,80);
check(ok,msg)=if(!ok,error(msg));
signed_shift(n)=matrix(n,n,i,j,if(i==j+1,1,if(i==1 && j==n,-1,0)));
orbit(Y,v,n)={my(V=vector(n));for(i=1,n,V[i]=v;v=Y*v);matconcat(V)};
free_chart(Y,n)={
  my(d=matsize(Y)[1], E=matid(d), O=vector(d,i,orbit(Y,E[,i],n)));
  for(i=1,d-1,for(j=i+1,d,
    my(P=matconcat([O[i],O[j]]));
    if(abs(matdet(P))==1,return([P,i,j]));
  ));error("no free orbit chart");
};
recover(G,Y,full_det,n)={
  my(d=matsize(G)[1], dim=4*n, chart=free_chart(Y,n), P=chart[1]);
  my(J=signed_shift(n), O=matrix(n,n), Gc=P~*G*P);
  check(Y*P==P*matconcat([J,O;O,J]),"orbit chart failed");
  my(g=sqrtnint(floor(2^(24*d)*full_det),d)/2^24);
  check(g>0 && g^d<=full_det && (g+2^-24)^d>full_det,"scale bracket");
  \\ The qth basis map puts one signed power into one input/output block.
  my(rows=vector(dim,q,vector(n,j,((q-1)\(2*n))*n+1+(j-1+(q-1)%n)%n)));
  my(cols=vector(dim,q,vector(n,j,(((q-1)\n)%2)*n+j)));
  my(signs=vector(dim,q,vector(n,j,if(j-1+(q-1)%n<n,1,-1))));
  my(units=vector(dim,i,matrix(d,d)));
  for(i=1,dim,for(j=1,n,units[i][rows[i][j],cols[i][j]]=signs[i][j]));
  my(weighted=vector(dim,i,Gc*units[i]*Gc));
  my(K=matrix(dim,dim,i,j,sum(l=1,n,signs[j][l]*weighted[i][rows[j][l],cols[j][l]])/n));
  my(goal=g*Gc^-1);
  check(K==K~,"tensor Gram must be symmetric");
  my(target=vectorv(dim,i,goal[rows[i][1],cols[i][1]]));
  check(sum(i=1,dim,target[i]*units[i])==g*Gc^-1,"incorrect equivariant target");
  \\ The integer surrogate only proposes a candidate. Verify using exact K.
  my(L=qflllgram(round(2^24*K)), red=L~*K*L, u=matsolve(L,target));
  check(abs(matdet(L))==1,"Gram reduction not unimodular");
  my(small=round(8192*red), biggest=vecmax(vector(dim,i,vecmax(abs(small[i,])))));
  check(dim*biggest^2<2^53,"qfcvp small-Gram precision guard");
  check(vecmin(qfgaussred(small,1)[2])>0,"bad surrogate");
  my(hit=qfcvp(small,u,8192/5));
  check(hit[1]>=1,"no CVP proposal");
  my(coords=L*hit[3][,1], Dc=sum(i=1,dim,coords[i]*units[i]));
  my(candidate=P*Dc*P~, err=(coords-target)~*K*(coords-target));
  check(vecmin(qfgaussred(small-128*matid(dim),1)[2])>0,"insufficient surrogate eigenvalue bound");
  my(ld=qfgaussred(small,1), upper=ld[1]);
  check(upper~*matdiagonal(ld[2])*upper==small,"incorrect exact GS decomposition");
  for(i=1,dim,check(upper[i,i]==1,"GS diagonal");for(j=1,i-1,check(upper[i,j]==0,"GS triangle")));
  my(gs=3*vecmin(ld[2])/(4*8192));
  check(type(err)!="t_REAL" && type(gs)!="t_REAL","inexact certificate");
  check(4*err<gs,"missing exact closest-point certificate");
  check(candidate==candidate~ && Y*candidate*Y~==candidate,"wrong involution or mark");
  check(denominator(candidate)==1 && matdet(candidate)==1 && vecmin(qfgaussred(candidate,1)[2])>0,"not positive unimodular");
  print("orbit seed columns (one-based) = ",[chart[2],chart[3]]);
  print("equivariant integral tensor dimension = ",dim);
  print("rational scale from full dual determinant = ",g);
  print("qfcvp surrogate scale / points in search ball = ",[8192,hit[1]]);
  print("exact squared error in [",floor(10^9*err),",",ceil(10^9*err),"] / 10^9");
  print("exact GS squared-length lower bound in [",floor(10^9*gs),",",ceil(10^9*gs),"] / 10^9");
  print("strict 4*error < GS lower bound = ",4*err<gs);
  [candidate,g,err];
};
run()={
  my(n=16,d=2*n,Id=matid(d),Id0=matid(n),O=matrix(n,n),J=signed_shift(n));
  my(J0=matconcat([J,O;O,J]),H=((2*Id0+J+J~)/4)^32);
  my(B=Id-99/200*matconcat([H,H;H,H]));
  my(mix=matconcat([Id0,2*Id0+J-J^3;O,Id0]),shear=Id);
  shear[n+4,6]=1; shear[2,8]=2; shear[11,n+7]=-1;
  my(S=mix*shear,G=S~*B*S,Y=S^-1*J0*S);
  my(full=Id); full[,1]=vectorv(d,i,1/2);
  my(full_det=matdet(full~*B*full));
  check(abs(matdet(S))==1 && Y~*G*Y==G && Y^n==-Id,"written fixture");
  check(full_det*4==matdet(G) && abs(matdet(full))==1/2,"dual index");
  print("degree, ring rank, named sublattice index = ",[n,2,2]);
  my(out=recover(G,Y,full_det,n),D0=out[1],g=out[2],err=out[3]);
  \\ No hidden reference quantities are passed to recover.
  check(D0==S^-1*(S^-1)~ && D0!=Id,"hidden inverse comparison");
  my(A=Id0-99/100*H);
  check(vecmin(qfgaussred(H,1)[2])>0 && vecmin(qfgaussred(A,1)[2])>0,"positive factors");
  check(matdet(A)==matdet(B) && matdet(A)>(4/5)^n,"determinant scale lower bound");
  check(4*err<(4/5)^2,"quarter determinant-radius test");
  my(primal=Id[,1]-Id[,n+1]);
  check(B*primal==primal && (primal~*B^-1*primal)==2,"primal test");
  print("verified hidden inverse tensor; max absolute entry = ",vecmax(vector(d,i,vecmax(abs(D0[i,])))));
  print("nd lower bound 4/5; strict 4*error < (4/5)^2 = ",4*err<(4/5)^2);
  print("reference primal squared minimum / signed minimum count = ",[2,2*n]);
  print("PASS");
};
iferr(run(),E,print("FAIL: ",E);quit(1));
