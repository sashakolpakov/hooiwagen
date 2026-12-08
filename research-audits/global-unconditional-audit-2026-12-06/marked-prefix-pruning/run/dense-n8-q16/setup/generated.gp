cfg_gram=[649,222,39,184,0,-184,-39,-222,32,240,32,192,112,16,80,224;222,649,222,39,184,0,-184,-39,-224,32,240,32,192,112,16,80;39,222,649,222,39,184,0,-184,-80,-224,32,240,32,192,112,16;184,39,222,649,222,39,184,0,-16,-80,-224,32,240,32,192,112;0,184,39,222,649,222,39,184,-112,-16,-80,-224,32,240,32,192;-184,0,184,39,222,649,222,39,-192,-112,-16,-80,-224,32,240,32;-39,-184,0,184,39,222,649,222,-32,-192,-112,-16,-80,-224,32,240;-222,-39,-184,0,184,39,222,649,-240,-32,-192,-112,-16,-80,-224,32;32,-224,-80,-16,-112,-192,-32,-240,256,0,0,0,0,0,0,0;240,32,-224,-80,-16,-112,-192,-32,0,256,0,0,0,0,0,0;32,240,32,-224,-80,-16,-112,-192,0,0,256,0,0,0,0,0;192,32,240,32,-224,-80,-16,-112,0,0,0,256,0,0,0,0;112,192,32,240,32,-224,-80,-16,0,0,0,0,256,0,0,0;16,112,192,32,240,32,-224,-80,0,0,0,0,0,256,0,0;80,16,112,192,32,240,32,-224,0,0,0,0,0,0,256,0;224,80,16,112,192,32,240,32,0,0,0,0,0,0,0,256];
cfg_action=[0,0,0,0,0,0,0,-1,0,0,0,0,0,0,0,0;1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0;0,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0;0,0,1,0,0,0,0,0,0,0,0,0,0,0,0,0;0,0,0,1,0,0,0,0,0,0,0,0,0,0,0,0;0,0,0,0,1,0,0,0,0,0,0,0,0,0,0,0;0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0;0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0;0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-1;0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0;0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0;0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0;0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0;0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0;0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0;0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0];
cfg_degree=8;
cfg_use_lll=1;
\\ cfg_gram, cfg_action, cfg_degree are supplied by the isolated setup worker.
need(ok,msg)=if(!ok,error(msg));
json_matrix(m)=vector(matsize(m)[1],i,vector(matsize(m)[2],j,m[i,j]));
json_rational_matrix(m)=vector(matsize(m)[1],i,vector(matsize(m)[2],j,Str(m[i,j])));
prepare()={
  my(g=cfg_gram,n=cfg_degree,d=matsize(g)[1],j=cfg_action,start=getwalltime(),times=vector(6));
  need(matsize(g)[2]==d && g==g~ && denominator(g)==1,"integral symmetric Gram");
  if(n,
    need(n>=1 && !bitand(n,n-1) && d%n==0,"dyadic marking degree");
    need(matsize(j)==[d,d] && denominator(j)==1,"integral marking");
    need(j^n==-matid(d) && j~*g*j==g,"marking identities"));
  times[1]=getwalltime()-start;start=getwalltime();
  my(basis=if(cfg_use_lll,qflllgram(g),matid(d)));
  need(abs(matdet(basis))==1 && denominator(basis)==1,"unimodular LLL basis");
  my(h=basis~*g*basis,jj=if(n,basis^-1*j*basis,matrix(0,0)));
  if(n,need(denominator(jj)==1 && jj^n==-matid(d) && jj~*h*jj==h,"transported marking"));
  times[2]=getwalltime()-start;start=getwalltime();
  my(tri=qfgaussred(h),piv=vector(d,i,tri[i,i]),upper=matid(d));
  need(vecmin(piv)>0,"positive definite Gram");
  for(i=1,d,for(k=i+1,d,upper[i,k]=tri[i,k]));
  need(upper~*matdiagonal(piv)*upper==h,"exact rational square completion");
  times[3]=getwalltime()-start;start=getwalltime();
  my(sf=matsnf(h,1),sn=vector(d,i,sf[3][i,i]),delta=1,lowerq=1,roota=0);
  need(denominator(sf[1])==1 && denominator(sf[2])==1 &&
       abs(matdet(sf[1]))==1 && abs(matdet(sf[2]))==1 && sf[1]*h*sf[2]==sf[3],"Smith equivalence");
  need(sf[3]==matdiagonal(sn),"diagonal Smith form");
  sn=vecsort(vector(d,i,abs(sn[i])));
  need(sn[1]>0,"nonsingular Smith invariants");
  for(i=1,d-1,need(sn[i+1]%sn[i]==0,"Smith divisibility order"));
  need(prod(i=1,d,sn[i])==matdet(h),"Smith determinant product");
  if(n,
    delta=prod(i=1,n,sn[i]);
    lowerq=sqrtnint(delta,n);
    need(lowerq^n<=delta && (lowerq+1)^n>delta,"exact determinant root");
    if(lowerq^n<delta,lowerq++));
  times[4]=getwalltime()-start;start=getwalltime();
  my(grid_content=0,prefix=vector(d),running=0);
  for(i=1,d,
    grid_content=gcd(grid_content,h[i,i]);running=gcd(running,2*h[i,i]);
    for(k=1,i-1,grid_content=gcd(grid_content,2*h[i,k]);running=gcd(running,2*h[i,k]));
    prefix[i]=running);
  need(grid_content>0,"positive energy content");
  times[5]=getwalltime()-start;start=getwalltime();
  my(fischer=matrix(0,0),enabled=n>=4);
  if(enabled,
    my(turn=jj^(n\4),sym=(turn+turn^-1)/2,cross=(h*turn+turn~*h)/2,invupper=upper^-1);
    need(turn^4==-matid(d) && sym^2==matid(d)/2,"quartic scalar action");
    fischer=invupper~*cross*invupper;
    need(fischer==fischer~ && upper~*fischer*upper==cross,"Fischer transport");
    roota=sqrtnint(delta,n\2);
    need(roota^(n\2)<=delta && (roota+1)^(n\2)>delta,"exact Fischer root");
    if(roota^(n\2)<delta,roota++));
  times[6]=getwalltime()-start;
  my(best=vecmin(vector(d,i,h[i,i])),col=1);while(h[col,col]!=best,col++);
  print("basis=",json_matrix(basis));print("gram=",json_matrix(h));
  print("action=",json_matrix(jj));print("tri=",json_rational_matrix(tri));
  print("fischer=",json_rational_matrix(fischer));
  print("smith_transform=",vector(3,k,json_matrix(sf[k])));
  print("initial=",[best,Vec(basis[,col])]);
  print("metadata=",[n,delta,lowerq,roota,grid_content,Vec(prefix),Vec(sn),enabled]);
  print("timing_ms=",times)
};
iferr(prepare(),err,print("ERROR=",Str(err));quit(1));
