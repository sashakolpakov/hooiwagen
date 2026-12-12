\\ From the repository root: gp -q -f -s 256000000 experiments/one_place_subfield.gp
read("experiments/exact_gram_ball.gp");
require(ok,why)=if(!ok,error(why));
q(v)=v~*v;
ff(a,b,p)=Mod(Mod(a,p)+Mod(b,p)*x,x^2+1);
paircol(u)=[polcoef(lift(u),0),polcoef(lift(u),1)]~;
root_of_order(n,p)={
  for(t=0,p-1,my(w=ff(t,1,p)^((p^2-1)/(2*n)));if(w^n==-1,return(w)));
  error("order search");
};
\\ Integral preimage of the one-place equation x(w)+v*y(w)=0.
check_basis(n,w,v,p)={
  my(cols=concat(vector(n,j,paircol(w^(j-1))),vector(n,j,paircol(v*w^(j-1)))));
  my(H=Mat(cols),D=H[,1..2]^-1,B=matid(2*n));
  B[1,1]=p;B[2,2]=p;
  for(j=3,2*n,my(u=centerlift(-D*H[,j]));B[1,j]=u[1];B[2,j]=u[2]);
  require(H*B==0 && matdet(B)==p^2,"one-place lattice basis");B;
};
mulmat(f,d)=matrix(d,d,i,j,polcoef(lift(f*Mod(x,x^d+1)^(j-1)),i-1));
ringword(v,d)=Mod(Polrev(Vec(v)),x^d+1);
barword(f,d)=subst(lift(f),x,Mod(x,x^d+1)^-1);
evalword(f,w)=subst(lift(f),x,w);
\\ Only n,d,p,w and the public slope, with the current trial rotation.
try_subfield(n,d,w,v,p,rotation)={
  my(theta=w^(n/d),v1=v*w^rotation,J=check_basis(d,theta,v1,p));
  my(red=J*qflll(J),G=red~*red,points=ball(G,G[1,1]));
  my(zs=select(z->z!=0,vector(#points,j,red*points[j])));
  my(B=vecmin(vector(#zs,j,q(zs[j]))),z=select(t->q(t)==B,zs)[1]);
  my(a=ringword(z[d+1..2*d],d),b=-ringword(z[1..d],d));
  my(av=evalword(a,theta),bv=evalword(b,theta));
  if(av==0 && bv==0,return([]));
  require(bv==av*v1,"acquired projective parity row");
  my(content=abs(matdet(mathnf(matconcat([mulmat(a,d),mulmat(b,d)])))));
  my(normH=abs(matdet(mulmat(a*barword(a,d)+b*barword(b,d),d))));
  if(normH^(n/d)*B^n>=p^4*content^(2*n/d),return([]));
  [B,content,normH];
};
example(n,H,phase)={
  my(d=4,lo=5*(H+2)^(2*n),p=nextprime(lo+1));
  while(p%(2*n)!=2*n-1,p=nextprime(p+1));
  require(isprime(p),"prime");
  my(w=root_of_order(n,p),theta=w^(n/d),f=H+theta,v=f*w^(-phase));
  my(lines=Set(concat(vector(n,j,(w^(j-1))^(p-1)),vector(n,j,(v*w^(j-1))^(p-1)))));
  require(#lines==2*n && 1+v^(p+1)!=0,"MDS LCD columns");
  my(tests=0,cert=[]);
  for(k=0,n-1,tests++;cert=try_subfield(n,d,w,v,p,k);if(#cert,break));
  require(#cert && cert[1]==H^2+2,"certified minimum");
  \\ Independent full-dimensional exact rational ellipsoid enumeration.
  my(L=check_basis(n,w,v,p),raw=ball(L~*L,cert[1]));
  my(shell=Set(select(z->z!=0,vector(#raw,j,L*raw[j]))));
  my(r=Mod(x,x^n+1),fr=H+r^(n/d),rotation=r^phase);
  my(positive=vector(n,j,concat(Vecrev(lift(-fr*r^(j-1)),n)~,Vecrev(lift(rotation*r^(j-1)),n)~)));
  require(shell==Set(concat(positive,-positive)) && #shell==2*n,"full shortest shell");
  require(positive[1]~*positive[1+n/d]==H,"nonorthogonal shortest directions");
  print("n=",n," d=",d," H=",H," phase=",phase," prime bits=",logint(p,2)+1,
        " rotations tried=",tests," squared minimum=",cert[1]," ties=",#shell,
        " nonorthogonal pairing=",H," row content norm=",cert[2]);
};
kernel_lift(H,p)={
  my(m=matsize(H)[2],A=mathnf(matconcat([p*matid(m),centerlift(matker(H))])));
  require(H*A==0 && matdet(A)==p^matrank(H),"full modular kernel");
  A;
};
shortest(M)={
  my(red=M*qflll(M),G=red~*red,pts=ball(G,G[1,1]));
  my(z=select(t->t!=0,vector(#pts,i,red*pts[i])));
  my(B=vecmin(vector(#z,i,q(z[i]))));select(t->q(t)==B,z);
};
three_tracks()={
  my(n=8,d=4,s=3,p=nextprime(5*6^(2*n)));
  while(p%(2*n)!=2*n-1,p=nextprime(p+1));
  my(w=root_of_order(n,p),theta=w^(n/d),v=[1,4+theta,8+theta^2]);
  my(D=matrix(2*(s-1),s*d,i,j,
    paircol((if((j-1)\d==0,-v[2+(i-1)\2],((j-1)\d==1+(i-1)\2)))*theta^((j-1)%d))[1+(i-1)%2]));
  my(z=shortest(kernel_lift(D,p))[1]);
  my(A=vector(s,j,ringword(z[1+(j-1)*d..j*d],d)));
  my(ev=vector(s,j,evalword(A[j],theta)));
  require(ev[1]!=0 && ev==ev[1]*v,"row acquisition in three tracks");
  my(W=matconcat(vector(s,j,mulmat(A[j],d))),Jnorm=abs(matdet(mathnf(W))));
  my(B=q(shortest(matkerint(W))[1]),N=abs(matdet(mulmat(sum(j=1,s,A[j]*barword(A[j],d)),d))));
  require(N^(n/d)*B^n<p^4*Jnorm^(2*n/d),"strict projective-height certificate");
  \\ Multiply the recovered row by a nonunit and check projective invariance.
  my(t=1-Mod(x,x^d+1),W2=matconcat(vector(s,j,mulmat(t*A[j],d))));
  my(J2=abs(matdet(mathnf(W2))),N2=abs(matdet(mulmat(sum(j=1,s,t*A[j]*barword(t*A[j],d)),d))));
  require(J2==2*Jnorm && N2*Jnorm^2==N*J2^2,"nonunit content cancellation");
  my(C=matrix(2,s*n,i,j,paircol(v[1+(j-1)\n]*w^((j-1)%n))[i]));
  my(words=shortest(kernel_lift(C,p)));
  require(q(words[1])==B,"direct three-track integer SVP");
  print("n=8 d=4 three tracks: minimum=",B," ties=",#words," lifted row energy=",q(z),
        " row content ",Jnorm," -> ",J2," with height invariant");
};
{
  three_tracks();
  example(8,4,0);
  example(16,5,1);
}
quit;
