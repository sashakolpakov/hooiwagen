\\ Exact LDL branch-and-bound independent of the syndrome decoder.
\\ Run: gp -q -f experiments/cyclic_syndrome_gram_baseline.gp
check(ok,msg)=if(!ok,error(msg));

visit(k, spent) = {
  nodes++;
  if(k==0,
    if(require_nonzero && point==0,return());
    if(spent<best,best=spent;ties=0);
    if(spent==best,ties++);
    return());
  my(off=-center[k]+sum(j=k+1,#point,tri[k,j]*(point[j]-center[j])));
  my(a=numerator(off),b=denominator(off),w=tri[k,k]);
  my(radius=sqrtint(floor((best-spent)*b^2/w)));
  for(v=ceil((-radius-a)/b),floor((radius-a)/b),
    my(next_cost=spent+w*(v+off)^2);
    if(next_cost<=best,point[k]=v;visit(k-1,next_cost)));
};

measure(label, B, targets, expected, expected_count, nonzero=0, batch=1) = {
  my(d=matsize(B)[1], start=getwalltime());
  my(U=qflll(denominator(B)*B));
  check(abs(matdet(U))==1,"nonunimodular LLL basis change");
  B=B*U;
  tri=qfgaussred(B~*B);
  my(inverse=B^-1, prep=getwalltime()-start, wall=List());
  require_nonzero=nonzero;
  for(rep=1,3,
    start=getwalltime();
    for(trial=1,batch,
      my(total=0,count=1);nodes=0;
      for(i=1,#targets,
        my(t=targets[i]);
        center=inverse*t;point=vector(d)~;
        forstep(k=d,1,-1,
          point[k]=round(center[k]-sum(j=k+1,d,tri[k,j]*(point[j]-center[j]))));
        my(residual=B*point-t);
        best=if(nonzero,vecmin(vector(d,j,B[,j]~*B[,j])),residual~*residual);
        ties=0;visit(d,0);
        total+=best;count*=ties);
      check(total==expected && count==expected_count,"exact optimum or multiplicity differs"));
    listput(wall,(getwalltime()-start)/batch));
  print(label," prep_ms=",prep," solve_ms_median=",vecsort(Vec(wall))[2],
        " nodes=",nodes," squared_distance=",expected," ties=",expected_count);
};

prime_example() = {
  my(n=1024,p=97,d=16,blocks=n/d,root=19,seed=17);
  my(nums=vector(n,i,seed=(1664525*seed+1013904223)%2^32;(seed\2^16)%97-48));
  my(B=matid(d));
  B[1,1]=p;
  for(j=2,d,B[1,j]=-lift(Mod(root,p)^(j-1)));
  my(targets=vector(blocks,i,vector(d,j,nums[i+(j-1)*blocks]/31)~));
  measure("n=1024 p=97 CVP",B,targets,124484/961,16);
};

mixed_example() = {
  my(f='x^8+1,nf=nfinit(f),z=Mod('x,f));
  my(a=idealhnf(nf,17,z-3),b=idealhnf(nf,17,z-5),c=idealhnf(nf,5,z^4-2));
  my(power=matrix(8,8,i,j,polcoef(nf.zk[j],i-1)));
  my(B=power*idealmul(nf,c,idealdiv(nf,a,b)));
  check(abs(matdet(B))==5^4,"incorrect fractional ideal determinant");
  my(target=[41,-19,34,22,-37,20,-36,44]~/34);
  measure("n=8 mixed CVP",B,[target],4447/1156,1,0,100);
  measure("n=8 mixed SVP",B,[0*target],115/17,16,1,100);
};

prime_example();
mixed_example();
quit;
