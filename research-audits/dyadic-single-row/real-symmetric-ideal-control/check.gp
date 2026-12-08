\\ Input and upper-triangular entry order are specified in PROTOCOL.md.
realcols(x)={
  my(v=Vecrev(lift(x),32));
  if(v[17]!=0,error("imaginary middle coefficient"));
  for(k=1,15,if(v[k+1]!=-v[33-k],error("entry not in F")));
  return(v[1..16]~)
};
flat(t1,t2,t3)=concat(concat(realcols(t1),realcols(t2)),realcols(t3));
contains(h,t)={
  my(sol=matsolve(h,t));
  if(h*sol!=t,error("failed rational reconstruction"));
  return(denominator(sol,1)==1)
};
run()={
  my(n=32,p=193,r=94,pol='z^n+1,root=Mod('z,pol),imag=root^16,theta=root+root^-1);
  my(nf=nfinit(pol),pp=idealhnf(nf,p,root-r),rr=lift(1/Mod(r,p)));
  my(pb=idealhnf(nf,p,root-rr),ide=idealdiv(nf,pp,pb));
  my(cb=matrix(n,n,i,j,polcoef(nf.zk[j],i-1)),basis=cb*ide,bd=matdet(basis));
  if(abs(bd)!=1 || imag^2!=-1,error("ideal index or imaginary unit"));
  my(xs=vector(n),ys=vector(n),coordden=1);
  for(j=1,n,
    my(u=Mod(Polrev(basis[,j],'z),pol),ub=subst(lift(u),'z,root^-1));
    xs[j]=(u+ub)/2;ys[j]=(u-ub)/(2*imag);
    if(xs[j]+imag*ys[j]!=u,error("physical coordinate round trip"));
    coordden=lcm(coordden,denominator(concat(realcols(xs[j]),realcols(ys[j])),1))
  );
  my(fr=vector(16,j,if(j==1,Mod(1,pol),root^(j-1)+root^(1-j))));
  my(mul=matrix(16,16,i,j,realcols(theta*fr[j])[i]),zz=matrix(16,16),act=matconcat([mul,zz,zz;zz,mul,zz;zz,zz,mul]));
  my(cols=List(),sc=4*p^2);
  for(j=1,n,
    listput(cols,flat(xs[j]^2,xs[j]*ys[j],ys[j]^2));
    for(k=1,j-1,
      listput(cols,flat(2*xs[j]*xs[k],xs[j]*ys[k]+xs[k]*ys[j],2*ys[j]*ys[k]))
    )
  );
  my(raw=Mat(Vec(cols)),rawden=denominator(raw,1),target=sc*flat(Mod(1,pol),Mod(0,pol),Mod(1,pol)));
  if(matsize(raw)!=[48,528] || denominator(sc*raw,1)!=1,error("tensor size or denominator"));
  my(h=mathnf(sc*raw),h0=h,rounds=0,newh);
  if(matsize(h)!=[48,48],error("tensor lattice rank"));
  my(pre=contains(h,target));
  for(j=1,15,
    newh=mathnf(concat(h,act*h));rounds++;
    if(newh==h,break);
    h=newh
  );
  if(denominator(matsolve(h,act*h),1)!=1,error("final basis not O_F stable"));
  my(sol=matsolve(h,target),post=contains(h,target));
  if(!post,error("identity outside square-generated O_F module"));
  if(denominator(sol,1)!=1 || h*sol!=target,error("integral HNF coordinates"));
  print("degree=32 real_degree=16 p=",p," r=",r," actual_ideal_basis_det=",bd);
  print("physical_real_coordinate_denominator=",coordden," raw_tensor_denominator=",rawden," fixed_scale=",sc);
  print("raw_columns=528 diagonal=32 polarized=496 ambient_rows=48 rank=",matsize(h)[2]);
  print("membership_before_O_F_closure=",pre," membership_after_O_F_closure=",post," HNF_rounds=",rounds);
  print("initial_to_final_index=",matdet(h0)/matdet(h)," integral_target_coordinates=",Vec(sol));
  print("target_upper_entries=[1,0,1] trace_cost=",2," principal_minors=[1,1,1]");
};
iferr(run(),e,print(e);quit(1));quit;
