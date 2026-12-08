\\ Run at repository root: gp -q -f -s 256000000 research-audits/original-target-2026-12-05/continuation/one_place_affine_fibers.gp
read("experiments/exact_gram_ball.gp");
assertion(ok,message)=if(!ok,error(message));
sq(z)=z~*z;
field(a,b,p)=Mod(Mod(a,p)+Mod(b,p)*x,x^2+1);
coordinates(z)=[polcoef(lift(z),0),polcoef(lift(z),1)]~;

\\ The first two parity-check columns are assumed independent.
kernel_basis(cols,p)={
  my(H=Mat(vector(#cols,i,coordinates(cols[i]))),B=matid(#cols));
  my(D=H[,1..2]^-1);
  B[1,1]=p;B[2,2]=p;
  for(i=3,#cols,my(v=centerlift(-D*H[,i]));B[1,i]=v[1];B[2,i]=v[2]);
  assertion(H*B==0 && matdet(B)==p^2,"kernel index or membership");B;
};

words_in(B,S)={
  my(red=B*qflll(B));
  assertion(abs(matdet(red))==abs(matdet(B)),"lost index");
  my(raw=ball(red~*red,S));vector(#raw,i,red*raw[i]);
};

\\ A Gaussian block is (x0,x1,y0,y1), with x+(a+bi)y=F0+iF1.
block_best(f0,f1,a,b,S)={
  my(best=S+1,answers=List(),bound=sqrtint(S));
  for(u=-bound,bound,for(v=-bound,bound,
    my(z=[f0-a*u+b*v,f1-b*u-a*v,u,v]~,q=sq(z));
    if(q<best,best=q;answers=List());
    if(q==best && q<=S,listput(answers,z))));
  [best,Vec(answers)];
};

assemble(lists,i,z)={
  my(e=#lists,out=List());
  if(i>e,return([z]));
  for(j=1,#lists[i],my(block=lists[i][j],nextword=z);
    for(k=0,3,nextword[i+k*e]=block[k+1]);
    my(child=assemble(lists,i+1,nextword));
    for(t=1,#child,listput(out,child[t])));Vec(out);
};

check_instance(p,a,b,wr,wi)={
  my(n=8,e=4,w=field(wr,wi,p),theta=w^e,v=a+b*theta);
  assertion(isprime(p) && p%(2*n)==2*n-1 && w^n==-1,"field data");
  my(first=vector(n,j,w^(j-1)),second=vector(n,j,v*w^(j-1)));
  my(P=kernel_basis(first,p),L=kernel_basis(concat(first,second),p));
  my(small=kernel_basis([1+0*w,theta,v,v*theta],p));
  my(smallred=small*qflll(small),incumbent=vecmin(vector(4,j,sq(smallred[,j]))));
  my(smwords=select(z->z!=0,words_in(small,incumbent)));
  my(smallmu=vecmin(vector(#smwords,j,sq(smwords[j]))));
  my(z=select(t->sq(t)==smallmu,smwords)[1],ii=Mod(x,x^2+1));
  my(den=z[3]+ii*z[4]);assertion(den!=0,"affine fixture line normalization");
  my(rec=lift(-(z[1]+ii*z[2])/den));
  assertion(a==polcoef(rec,0) && b==polcoef(rec,1),"input-only recovered normal");
  a=polcoef(rec,0);b=polcoef(rec,1);
  my(h=1+a^2+b^2,S=0);
  while(100*h^2*(S+1)^2<=289*p,S++);
  assertion(smallmu==h && smallmu>S,"small-field homogeneous comparison");
  my(images=words_in(P,S*h),opt=S+1,win=List(),ambmax=0,win_norms=List());
  for(i=1,#images,
    my(F=images[i],cost=0,num_amb=0,lists=vector(e));
    if(F==0,next); \\ Its cheapest nonzero preimage already costs h>S.
    for(j=1,e,my(loc=block_best(F[j],F[j+e],a,b,S));
      cost+=loc[1];lists[j]=loc[2];if(#lists[j]>1,num_amb++));
    if(cost>S,next);
    if(cost<opt,opt=cost;win=List();ambmax=0;win_norms=List());
    if(cost==opt,listput(win,lists);ambmax=max(ambmax,num_amb);listput(win_norms,sq(F))));
  my(sol=List());for(i=1,#win,my(words=assemble(win[i],1,vector(2*n)~));
    for(j=1,#words,listput(sol,words[j])));
  my(low=select(z->z!=0,words_in(L,S)),mu=vecmin(vector(#low,j,sq(low[j]))));
  my(shell=Set(select(z->sq(z)==mu,low)));
  assertion(Set(Vec(sol))==shell && opt==mu,"affine reconstruction and global shell");
  assertion(ambmax<=1,"optimal fibers branched on several blocks");
  \\ An independent track rotation permutes residue classes modulo t.
  \\ Test both proper dyadic subfields admitted by the theorem, t=2 and 4.
  for(i=1,#shell,forstep(t=2,e,2,
    my(z=shell[i],occupied=vector(2,k,
      #Set(select(j->z[(k-1)*n+j]!=0,vector(n,j,j))%t)));
    assertion(vecmax(occupied)>1,"some shortest word was rotatable into one block")));
  my(projectives=Set(vector(2*n,j,concat(first,second)[j]^(p-1))));
  my(dist3=(#projectives==2*n),lcd=(1+v^(p+1)!=0));
  assertion(lcd,"dual Gram");
  print("p=",p," A=(1,",a,"+",b,"i), h=",h," cap=",S,
    " image points incl 0=",#images," winning images=",#win,
    " winner image squared norms=",Set(Vec(win_norms)),
    " mu=",mu," ties=",#shell," proper-block minimum=",smallmu,
    " most ambiguous blocks=",ambmax," LCD=",lcd," GRS distance 3=",dist3,
    " all rotations of literal one-block test excluded");
};
check_instance(1279,2,2,337,1183);
check_instance(4703,1,3,4538,2545);
quit
