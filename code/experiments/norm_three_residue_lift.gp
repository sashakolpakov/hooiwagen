\\ Run gp -fq -s 64000000 experiments/norm_three_residue_lift.gp
ck(ok,msg)=if(!ok,error(msg));
bar_(z)=subst(lift(z),'x,1/X);
poly_(v)=Mod(Polrev(v,'x),F);
integral_(z)=denominator(lift(z),1)==1;
mult_(z)=matrix(n,n,i,j,polcoef(lift(z*X^(j-1)),i-1));
okword(v,f)=integral_((v[2]-f*v[1])/2);
hn(v,w)=bar_(v[1])*w[1]+bar_(v[2])*w[2];
rot(v)=Set(vector(2*n,j,Str([lift(v[1]*X^(j-1)),lift(v[2]*X^(j-1))])));
halfmap_(u,v,f)={my(g=(u+f*v)/2);integral_(g[1]) && integral_(g[2]) && okword(g,f)};
trial(f,expected,label)={
  my(B=matconcat([matid(n),matrix(n,n);mult_(f),2*matid(n)]),G=B~*B);
  my(vecs=qfminim(G,4)[3],words=List());
  for(i=1,matsize(vecs)[2],my(w=B*vecs[,i]);if(w~*w!=4,next);
    my(u=[poly_(w[1..n]),poly_(w[n+1..2*n])]);if(hn(u,u)!=4,next);
    listput(words,u);listput(words,-u));
  words=Vec(words);
  my(seen=Map(),maps=Set([]),group_size=0,orbit_trials=0);
  for(i=1,#words,my(u=words[i],key=rot(u)[1]);if(mapisdefined(seen,key),next);
    mapput(seen,key,1);for(j=1,#words,my(v=words[j]);if(hn(u,v)!=0,next);
      orbit_trials++;if(!halfmap_(u,v,f),next);
      \\ v already lies in the glue; (1,f),(0,2) are its R-generators.
      group_size+=2*n;
      for(k=0,2*n-1,my(uu=X^k*u,vv=X^k*v);
        if(uu[1]!=1 || vv[2]!=-1 || vv[1]!=bar_(uu[2]),next);
        ck(uu[2]*bar_(uu[2])==3 && integral_((uu[2]-f)/2),"unverified recovered map");
        maps=setunion(maps,[Str(lift(uu[2]))]))));
  if(maps!=expected,print("got=",maps," expected=",expected," eligible=",#words," group=",group_size));ck(maps==expected,"global map set disagrees with independent truth");
  print("n=",n," ",label," Hermitian-norm-four words=",#words,
        " orthogonal-pair orbit trials=",orbit_trials," marked group size=",group_size,
        " recovered lifts=",#maps)
};
run(n0)={
  n=n0;F='x^n+1;X=Mod('x,F);
  my(a=1+X^(n/4)+X^(3*n/4));ck(a*bar_(a)==3,"seed");
  \\ Independently enumerate all scalar q0=3 words by signed triples.
  my(scalars=List());for(i=0,n-1,for(j=i+1,n-1,for(k=j+1,n-1,for(mask=0,7,
    my(z=(-1)^bittest(mask,0)*X^i+(-1)^bittest(mask,1)*X^j+(-1)^bittest(mask,2)*X^k);
    if(z*bar_(z)==3,listput(scalars,z))))));
  my(f=poly_(vector(n,i,lift(Mod(polcoef(lift(a),i-1),2)))));
  my(truth=Set([Str(lift(z))|z<-Vec(scalars),integral_((z-f)/2)]));
  ck(#truth>0,"positive residue");trial(f,truth,"positive");
  if(n==8,
    my(t=X+1/X,c=t^2,z=a*(1+c*X)/(1+c/X));
    ck(z*bar_(z)==3 && denominator(lift(z),1)%2,"exact dyadic local solution");
    f=poly_(vector(n,i,lift(Mod(polcoef(lift(z),i-1),2))));
    truth=Set([Str(lift(w))|w<-Vec(scalars),integral_((w-f)/2)]);
    ck(#truth==0,"expected locally feasible empty residue");trial(f,truth,"local-only"))
};
iferr(run(4);run(8),E,print(E);quit(1));quit;
