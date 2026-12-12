\\ Projective operator comparison in degree two, rank two. Input to solve: G,J.
ck(z,s) = if(!z,error(s));
flat(A) = concat(Vec(A));
mfrom(v) = matrix(4,4,i,j,v[4*(j-1)+i]);
applylin(B,v) = sum(i=1,#v,v[i]*B[i]);
adj(A,G) = G^-1*A~*G;
hs(A,B,G) = trace(adj(A,G)*B)/2;
diag2(B) = matconcat([B,matrix(2,2);matrix(2,2),B]);
msunit(i,j) = matrix(4,4,u,v,(ceil(u/2)==i && ceil(v/2)==j && (u-v)%2==0));
fieldunits(G,J) = {
  my(U=vector(16,j,mfrom(matid(16)[,j])));
  my(C=Mat(vector(16,j,flat(U[j]*J-J*U[j]))), V=matkerint(C));
  ck(matsize(V)==[16,8],"commutant");
  my(B=vector(8,i,mfrom(V[,i])), H=matrix(8,8,i,j,hs(B[i],B[j],G)));
  my(red=qflllgram(H), Hred=red~*H*red);
  ck(denominator(2*Hred)==1,"integral operator metric times two");
  my(s=qfminim(2*Hred,4,,2), out=List());
  for(j=1,matsize(s[3])[2],my(m=applylin(B,red*s[3][,j]));listput(out,m);listput(out,-m));
  Vec(out)
};
checkmap(a)={
  if(a[1]+a[4]!=matid(4),return(0));
  for(i=1,4,for(j=1,4,
    my(t=if((i-1)%2==floor((j-1)/2),a[1+2*floor((i-1)/2)+(j-1)%2],matrix(4,4)));
    if(a[i]*a[j]!=t,return(0))
  ));
  1
};
price(a,G,J) = {
  my(J0=diag2([0,-1;1,0]), G0=matdiagonal([1,1,2,2]));
  my(src=[msunit(1,1),msunit(1,2),msunit(2,1),msunit(2,2)]);
  my(C=matrix(80,16));
  for(j=1,16,my(B=mfrom(matid(16)[,j]));
    C[,j]=concat(concat(vector(4,i,flat(B*src[i]-a[i]*B))),flat(B*J0-J*B))
  );
  my(V=matker(C));ck(matsize(V)==[16,2],"Skolem space");
  my(B=mfrom(V[,1]),c=(B~*G*B)[1,1]);
  ck(matdet(B)!=0 && B~*G*B==c*G0,"metric scalar");
  \\ a+b*i is admissible iff B(a+bJ0) is integral.
  my(conds=Mat([flat(B),flat(B*J0)]),den=denominator(conds));
  my(H=mathnf(den*conds~)/den, coeffI=(H~)^-1);
  my(covered=B*diag2(coeffI));
  ck(denominator(covered)==1 && abs(matdet(covered))==1,"colon saturation");
  my(iff=c*coeffI~*coeffI, s=qfminim(iff,15,,2));
  ck(s[1]==4 && s[2]==15,"recovered unary shell");
  c
};
findcharts(G,J) = {
  my(pool=fieldunits(G,J),weights=[1,1/2,2,1]);
  my(norms=vector(#pool,i,hs(pool[i],pool[i],G)));
  my(groups=vector(4,i,select(j->norms[j]==weights[i],[1..#pool])));
  my(Q=matrix(#pool,#pool,i,j,hs(pool[i],pool[j],G)==0 && hs(J*pool[i],pool[j],G)==0));
  my(hcount=0, acount=0, cvalues=List());
  for(i=1,#groups[1],for(j=1,#groups[2],for(k=1,#groups[3],for(l=1,#groups[4],
    my(v=[groups[1][i],groups[2][j],groups[3][k],groups[4][l]],ok=1);
    for(s=1,4,for(t=1,s-1,if(!Q[v[s],v[t]],ok=0)));
    if(ok,my(a=vector(4,t,pool[v[t]]));hcount++;if(checkmap(a),acount++;listput(cvalues,price(a,G,J))))
  ))));
  ck(hcount==512 && acount==4,"marked isometries and algebra maps");
  my(s=qfminim(G,15,,2));ck(s[1]==4 && s[2]==15,"physical shell");
  print("HS candidates=",#pool," marked HS isometries=",hcount," unital algebra maps=",acount);
  print("verified colon charts=",#cvalues," unary/physical minimum=15; both signed shells=4")
};
main() = {
  my(J0=diag2([0,-1;1,0]),G0=matdiagonal([1,1,2,2]),S=matid(4));
  my(ops=[[1,3,2],[2,1,-1],[4,2,3],[3,4,1],[1,4,-2]]);
  for(t=1,#ops,my(v=ops[t]); S[,v[1]]+=v[3]*S[,v[2]]);
  findcharts(15*S~*G0*S,S^-1*J0*S)
};
iferr(main(),E,print("FAILED ",E);quit(1));quit;
