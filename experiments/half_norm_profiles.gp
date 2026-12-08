\\ Run from the repository root with gp -q -f experiments/half_norm_profiles.gp.
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
herm(v,Z)={
  my(a=sum(j=1,#v,v[j]*Z^(j-1)));
  a*subst(lift(a),x,1/Z);
};
run()={
  my(n=16,p=4294967969,w=375894760,E=matid(n),B=E);
  check(isprime(p) && Mod(w,p)^n==-1,"input prime or root");
  B[1,1]=p;for(i=2,n,B[1,i]=-centerlift(Mod(w,p)^(i-1)));
  my(f=[1,0,1,3,-1,-1,1,-1,-1,-2,0,2,1,0,-1,1]~,mu=f~*f);
  my(words=Set(apply(z->B*z,ball(B~*B,mu))));
  check(setsearch(words,f) && #select(z->z~*z>0 && z~*z<mu,words)==0,"first shell");
  my(m=n/2,Z=Mod(x,x^m+1),pairs=[[1,3],[5,7],[9,13]]);
  my(base=0*f,profiles=List(),diffs=List(),directions=List(),grades=List());
  for(i=1,n,if(i==4 || i==6 || i==8,base[i]=f[i]));
  for(mask=0,2^(#pairs)-1,
    my(u=base);for(j=1,#pairs,my(i=pairs[j][1+bittest(mask,j-1)]);u[i]=f[i]);
    my(v=f-u,ua=vector(m,i,u[2*i-1]),va=vector(m,i,v[2*i-1]));
    my(h=herm(ua,Z),g=herm(va,Z),diff=h-g);
    listput(profiles,[h,g]);listput(diffs,diff);listput(grades,[u~*u,v~*v]);
    if(mask && hammingweight(mask)==1,listput(directions,Vecrev(lift(diff-diffs[1]),m)~))
  );
  my(exactgrades=Set(Vec(grades)),rank=matrank(Mat(Vec(directions))));
  check(exactgrades==[[14,13]] && #Set(Vec(diffs))>=2^rank,"switch accounting");
  print("p=",p," root=",w," min=",mu," signed minima=",#words-1);
  print("fixed arm grades=",exactgrades[1]," switches=",#pairs,
        " rank=",rank," norm differences=",#Set(Vec(diffs))," paired norms=",#Set(Vec(profiles)));
};
run();
