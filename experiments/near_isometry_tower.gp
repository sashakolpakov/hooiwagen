\\ Run from the repository root with gp -q -f experiments/near_isometry_tower.gp
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));

run()={
  my(n=32,m=8,t=4,p=17,r=3,child=matid(m),parent=matrix(n,n));
  check(znorder(Mod(r,p))==2*m,"child root order");
  child[1,1]=p;
  for(j=2,m,child[1,j]=-lift(Mod(r,p)^(j-1)));
  my(embedding=matrix(n,m,i,j,i==1+t*(j-1)));
  my(shift=matrix(n,n,i,j,i==j+1));shift[1,n]=-1;
  for(i=0,t-1,my(block=shift^i*embedding*child);for(j=1,m,parent[,i*m+j]=block[,j]));
  check(abs(matdet(parent))==p^t,"extended ideal index");
  my(id=matid(n),weight=4*id+shift+shift~,parentgram=parent~*weight*parent);
  my(reduced=qfgaussred(2*weight-4*id));
  check(vecmin(vector(n,i,reduced[i,i]))>0,"strict twice-weight inequality");

  my(z=Mod('x,'x^n+1),tau=matrix(n,n,i,j,polcoef(lift(z^((1+2*m)*(j-1))),i-1)));
  check(tau^t==id && tau^(t/2)!=id && tau*embedding==embedding,"Galois action");
  check(sum(i=0,t-1,tau^i*weight*tau^-i)==4*t*id,"relative mean");
  my(tauweight=tau*weight*tau^-1,ratio=trace(weight*tauweight^-1)/n);
  check(ratio<=17/10,"absolute mean of beta/tau(beta)");

  my(gauge=2*id+shift,gaugedideal=gauge*parent,alpha=weight/(gauge*gauge~));
  my(d=gauge/(tau*gauge*tau^-1),fixed=matker(id-d*tau),expected=gauge*embedding);
  check(matsize(fixed)[2]==m && matrank(concat(fixed,expected))==m,"Hilbert 90 fixed line");
  check(gaugedideal~*alpha*gaugedideal==parentgram,"gauged metric");
  check(alpha*d*d~/(tau*alpha*tau^-1)==weight/tauweight,"gauged ratio");

  my(childpts=ball(child~*child,3),rotations=List(),zero=0*parent[,1]);
  for(j=1,#childpts,if(childpts[j]!=0,
    my(v=embedding*child*childpts[j]);
    check(v~*v==3,"unexpected shorter child vector");
    for(i=0,t-1,listput(rotations,shift^i*v))));
  my(parentpts=ball(parentgram,12),shell=Set(vector(#parentpts,j,parent*parentpts[j])));
  check(#childpts==33 && #rotations==128,"child and lifted shell sizes");
  check(shell==Set(concat(Vec(rotations),[zero])),"independent full parent ball");
  for(j=1,#rotations,check(rotations[j]~*weight*rotations[j]==12,"parent energy"));
  print("degree=",n," child_min=3 child_minimizers=",#childpts-1,
        " parent_min=12 parent_minimizers=",#shell-1);
  print("mean_ratio=",ratio," decimal=",ratio*1.0," gauged_fixed_dimension=",matsize(fixed)[2]);
};

iferr(run(), err, print(err); quit(1));
quit;
