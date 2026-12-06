\\ Run with gp -q -f experiments/small_index_ideal_svp.gp
check(ok,msg)=if(!ok,error(msg));
orbit(action,v)={my(cols=matrix(#v,#v));for(i=1,#v,cols[,i]=v;v=action*v);cols};

read("experiments/exact_gram_ball.gp");

recover_frame(gram,action)={
  my(n=matsize(gram)[1],h=mathnf(gram),count=matdet(gram),ginv=gram^-1);
  for(index=0,count-1,
    my(quot=index,rep=vector(n)~);
    for(i=1,n,rep[i]=quot%h[i,i];quot=quot\h[i,i]);
    my(w=ginv*rep,rot=orbit(action,w));
    if(denominator(rot~*gram*rot)!=1,next);
    my(d=denominator(rot),base=mathnf(d*concat(matid(n),rot))/d);
    my(outer=base~*gram*base);
    if(matdet(outer)!=1,next);
    my(units=ball(outer,1));
    for(j=1,#units,if(units[j]!=0,
      my(frame=orbit(action,base*units[j]));
      check(frame~*gram*frame==matid(n),"orbit frame Gram");
      check(denominator(frame^-1)==1,"frame fails to contain input");
      print("degree=",n," dual_classes=",count," inspected=",index+1);
      return(frame)));
  );
  error("frame missing");
};

hidden_example()={
  my(n=8,p=17,root=3,base=matid(n),shear=matid(n),shift=matrix(n,n));
  base[1,1]=p;
  for(j=2,n,base[1,j]=-lift(Mod(root,p)^(j-1)));
  for(i=1,n-1,shift[i+1,i]=1);shift[1,n]=-1;
  for(i=1,2*n,my(j=1+(3*i)%n,k=1+(3*i+1)%n);shear[,j]+=(-1)^i*2*shear[,k]);
  base=base*shear;
  my(gram=base~*base,action=base^-1*shift*base);
  check(denominator(action)==1 && action~*gram*action==gram,"input action");
  my(frame=recover_frame(gram,action),ambient=ball(matid(n),3),from_chart=List());
  for(i=1,#ambient,my(v=frame*ambient[i]);if(v!=0 && denominator(v)==1,listput(from_chart,v)));
  my(expect=ball(gram,3));
  check(Set(concat(Vec(from_chart),[0*base[,1]]))==Set(expect),"independent exact shell");
  check(#from_chart>0 && vecmin(vector(#from_chart,j,from_chart[j]~*gram*from_chart[j]))==3,"minimum");
  print("hidden coefficient ideal squared_minimum=3 minimizers=",#from_chart);
};

large_example()={
  my(n=64,p=257,k=3,root=Mod(9,p),word=-1-'x-'x^3-'x^12+'x^39+'x^50-'x^59);
  check(isprime(p) && root^n==-1,"primitive root");
  for(j=1,k,check(subst(word,'x,root^(2*j-1))==0,"syndrome"));
  my(energy=sum(i=0,n-1,polcoef(word,i)^2));
  check(energy==2*k+1,"Berlekamp lower bound attained");
  check(energy^n>4^n*p^(2*k),"ratio above four");
  print("degree=",n," prime=",p," odd_checks=",k," squared_minimum=",energy,
        " determinant_ratio=",energy/p^(2.*k/n));
};

hidden_example();
large_example();
quit;
