\\ PARI/GP. All enumeration bounds and tests are rational or integral.
\\ The fixture passes only G,J,m,t into fallback(); physical coordinates
\\ enter the independent validation after fallback has returned.
check(ok,msg)=if(!ok,error(msg));
cmul(a,b)=[a,-b;b,a];
fixture()={
  my(m=3,n=2,D=6,B=matid(D),J0=matrix(D,D),S=matid(D),F1=cmul(10,6),F2=cmul(-8,15));
  my(order=[[1,2,3,4,5,6],[4,1,6,3,5,2]],donor=[[2,3,4,5,6,1],[2,3,5,6,1,4]]);
  for(i=1,2,for(j=1,2,B[2+i,j]=F1[i,j];B[4+i,j]=F2[i,j]));
  for(i=3,D,B[i,i]=m);
  for(j=0,2,J0[2*j+2,2*j+1]=1; J0[2*j+1,2*j+2]=-1);
  for(pass=1,#order,for(k=1,D,
    my(i=order[pass][k],j=donor[pass][k]);
    check(i!=j,"source equals target");
    S[,i]+=(-1)^(pass+k)*S[,j]
  ));
  my(A=B*S,G=A~*A/m,J=S^-1*J0*S);
  check(abs(matdet(S))==1 && denominator(G)==1 && J^2==-matid(D) && J~*G*J==G,"input");
  [G,J,A]
};

\\ Enumerate a positive definite integral Gram through cap by an exact
\\ coordinate box after a checked unimodular change of basis. This uses
\\ neither a Gaussian approximation nor a numerical stopping criterion.
ball(G,cap)={
  my(d=matsize(G)[1],U=qflllgram(G));
  check(abs(matdet(U))==1,"LLL transform");
  my(Q=U~*G*U,inv=Q^-1,b=vector(d,j,sqrtint(floor(cap*inv[j,j]))),v,ListOut=List());
  forvec(x=vector(d,j,[-b[j],b[j]]),
    v=x~; if(v!=0 && v~*Q*v<=cap,listput(ListOut,U*v))
  );
  Vec(ListOut)
};
sites(mask,D)=select(j->bittest(mask,j-1),vector(D,j,j));
restrictGram(G,u)=matrix(#u,#u,i,j,G[u[i],u[j]]);
embed(w,u,D)={my(v=Col(vector(D)));for(i=1,#u,v[u[i]]=w[i]);v};
orb(z,J)=Mat([z,J*z]);
canonical(z,J)=Set([z,-z,J*z,-J*z])[1];

\\ Quotient the restricted form by precisely its primitive kernel. Never
\\ saturate the image of the support in the larger quotient lattice.
quotientUnits(P,u,D)={
  my(Q=restrictGram(P,u),[H,U]=mathnf(Q,1),d=matsize(H)[2],k=#u,ans=List());
  check(abs(matdet(U))==1 && Q*U==matconcat([matrix(k,k-d),H]),"HNF quotient");
  if(!d,return([]));
  my(C=vecextract(U,Str(k-d+1,"..",k)),A=C~*Q*C);
  for(i=1,d,check(matdet(A[1..i,1..i])>0,"quotient definite"));
  foreach(ball(A,1),v,listput(ans,embed(C*v,u,D)));
  Vec(ans)
};

frameBall(G,W,m)={
  my(D=matsize(G)[1],ans=Set([]),v);
  check(W~*G*W==m*matid(D),"full frame");
  forvec(a=vector(D,i,[-m,m]),
    if(a*a~<=m^2,
      v=W*a~/m;
      if(v!=0 && denominator(v)==1,
        check(W~*G*v==a~ && v~*G*v==a*a~/m,"readings");
        ans=setunion(ans,[v])
      )
    )
  );
  ans
};
fallback(G,J,m,t)={
  my(D=matsize(G)[1],n=2,pool=Set([]),reps,u,depths=List(),setup=0,orthfail=0,dry=0);
  my(stats=[0,0],x,Z,P,v,W);
  check(t==2 && D==6,"fixture parameters");
  for(k=1,D,
    for(mask=1,2^D-1,
      if(hammingweight(mask)==k,
        u=sites(mask,D);
        foreach(ball(restrictGram(G,u),m),z,pool=setunion(pool,[embed(z,u,D)]))
      )
    );
    reps=Set(apply(z->canonical(z,J),select(z->orb(z,J)~*G*orb(z,J)==m*matid(n),pool)));
    listput(depths,[k,#pool,if(#pool,matrank(Mat(pool)),0),#reps]);
    for(i=1,#reps,for(j=i+1,#reps,
      setup++; Z=matconcat([orb(reps[i],J),orb(reps[j],J)]);
      if(Z~*G*Z!=m*matid(n*t),orthfail++;next);
      P=m*G-(G*Z)*(G*Z)~;
      for(mask=1,2^D-1,
        if(hammingweight(mask)>k,next);
        u=sites(mask,D);
        my(Q=restrictGram(P,u));stats[1]++;if(matrank(Q)<#u,stats[2]++);
        foreach(quotientUnits(P,u,D),w,
          v=m*w-Z*(Z~*G*w);
          check(w~*P*w==1 && v~*G*v==m && Z~*G*v==0,"unit lift");
          W=matconcat([Z,orb(v,J)]);
          return([frameBall(G,W,m),Vec(depths),[setup,orthfail,dry],stats,u,w,v,matrank(P)])
        )
      );
      dry++
    ))
  );
  error("exhausted all supports")
};

nativeBall(A,m)={
  my(D=matsize(A)[1],inv=A^-1,ans=Set([]),v);
  forvec(p=vector(D,i,[-m,m]),if(p!=0 && p*p~<=m^2,
    if((p[1]-p[3])%m==0 && (p[2]-p[4])%m==0 && (p[1]-p[5])%m==0 && (p[2]-p[6])%m==0,
      v=inv*p~;check(denominator(v)==1,"native lift");ans=setunion(ans,[v])
    )
  ));
  ans
};
{my(in=fixture(),G=in[1],J=in[2],r=fallback(G,J,3,2),B=r[1],native=nativeBall(in[3],3));
check(B==native,"native/public full signed balls differ");
my(best=vecmin(apply(z->z~*G*z,B)),shortest=select(z->z~*G*z==best,B));
print("D=6, n=2, s=1, t=2, m=3; F=(10+6i,-8+15i), two fixed shear passes");
print("depth, signed pool size, ordinary rank, distinct norm-3 scalar orbits: ",r[2]);
print("tested tuples, nonorthogonal rejected, quotients without units: ",r[3]);
print("restricted quotient setups, rank-deficient setups: ",r[4],"; global quotient rank: ",r[8]);
print("unit support ",r[5],", written representative ",r[6],", original energy ",r[6]~*G*r[6],", lifted vector ",r[7]);
print("full signed nonzero ball through 3: ",#B,"; squared minimum ",best,"; all signed minimizers ",shortest);
}
