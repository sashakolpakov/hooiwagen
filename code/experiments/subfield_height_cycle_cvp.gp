\\ gp -q -f -s 256000000 experiments/subfield_height_cycle_cvp.gp
read("experiments/exact_gram_ball.gp");
require(ok,msg)=if(!ok,error(msg));
sq(v)=v~*v;
root_shift(n)=matrix(n,n,i,j,(i==j+1)-(j==n && i==1));
blocks(v)=vector(#v\2,i,v[i]+I*v[i+#v\2]);
physical(v)=concat(vector(#v,j,real(v[j])),vector(#v,j,imag(v[j])))~;
gaussian_bezout(a,b)={
  my(r=a,s=b,f=[1,0],g=[0,1]);
  while(s!=0,
    my(c=round(r/s),tmp=r-c*s);r=s;s=tmp;tmp=f-c*g;f=g;g=tmp);
  require(norm(r)==1,"Gaussian content not one");f/r;
};
local_price(a,b,bez,z,X,Y)={
  my(M=norm(a)+norm(b),e=z*bez[1],f=z*bez[2]);
  my(c=(conj(b)*(X-e)-conj(a)*(Y-f))/M,k=round(c));
  my(v=e+b*k,w=f-a*k);
  require(a*v+b*w==z,"Gaussian equation");
  [norm(v-X)+norm(w-Y),v,w];
};
liftrow(n,t,Q,A)={
  my(l=n\2,J=matid(4),row=[-A,-A*t^l,1,t^l]);
  J[3,3]=Q;for(i=1,4,if(i!=3,J[3,i]=(-row[i])%Q));
  require(matdet(J)==Q && row*J%Q==0,"dual modular row lift");
  my(B=J*qflll(J),Z=ball(B~*B,sq(B[,1])),words=select(v->v!=0,vector(#Z,i,B*Z[i])));
  my(M=vecmin(vector(#words,i,sq(words[i]))),w=select(u->sq(u)==M,words)[1]);
  my(a=w[1]+I*w[2],b=w[3]+I*w[4]);gaussian_bezout(a,b);
  if(norm(a)==1,b/=a;a=1);
  require((real(b)+imag(b)*t^l-A*(real(a)+imag(a)*t^l))%Q==0,"public projective direction");
  [a,b];
};
\\ Independent full-dimensional translated rational Gram enumeration.
sphere(k,paid)={
  if(!k,
    if(paid<opt,opt=paid;hits=List());
    if(paid==opt,listput(hits,aff+base*point));return());
  my(off=-cen[k]+sum(j=k+1,#point,tri[k,j]*(point[j]-cen[j])));
  my(z=round(-off),sgn=if(-off>=z,1,-1),step=0);
  while(1,
    my(v=if(!step,z,z+sgn*((step+1)\2)*if(step%2,1,-1)),cc=paid+tri[k,k]*(v+off)^2);
    if(cc>opt,break);point[k]=v;sphere(k-1,cc);step++);

};
exact_physical(n,t,Q,A,s,target)={
  local(base=matid(2*n),aff=vector(2*n,i,if(i==1,s%Q,0))~);
  base[1,1]=Q;
  for(j=2,2*n,base[1,j]=(-t^((j-1)%n)*if(j<=n,1,A))%Q);
  require(matdet(base)==Q,"index");
  base=base*qflll(base);
  local(cen=base^-1*(target-aff),tri=qfgaussred(base~*base),point=vector(2*n)~);
  forstep(k=2*n,1,-1,point[k]=round(cen[k]-sum(j=k+1,2*n,tri[k,j]*(point[j]-cen[j]))));
  local(opt=sq(aff+base*point-target),hits=List());sphere(2*n,0);
  [opt,Set(Vec(hits))];
};
int_pair(n,t,Q,A)={
  my(best=Q);
  for(j=0,n-1,
    my(u=[1,(A*t^j)%Q]~,v=[0,Q]~);
    while(1,
      if(sq(u)>sq(v),my(tmp=u);u=v;v=tmp);
      if(2*abs(u~*v)<=sq(u),break);v-=round((u~*v)/sq(u))*u);
    if(gcd(u[1],u[2])==1,best=min(best,sq(u))));
  best;
};
disk(c,RR)={
  my(r=1+sqrtint(floor(RR)),V=List());
  for(x=floor(real(c))-r,ceil(real(c))+r,for(y=floor(imag(c))-r,ceil(imag(c))+r,
    if(norm(x+I*y-c)<=RR,listput(V,x+I*y))));
  Vec(V);
};
decode(n,t,Q,A,s,target)={
  my(e=n\2,ab=liftrow(n,t,Q,A),a=ab[1],b=ab[2],M=norm(a)+norm(b),bez=gaussian_bezout(a,b));
  my(X=blocks(target[1..n]),Y=blocks(target[n+1..2*n]));
  my(aval=real(a)+imag(a)*t^e,s0=(aval*s)%Q,aff=vector(e,j,if(j==1,s0,0)));
  my(Ftar=physical(a*X+b*Y-aff),cen=blocks((t*matid(n)-root_shift(n))^-1*Ftar));
  \\ Euclidean Gaussian radii squared are 1/(2M) on J and M/2 on J^-1
  \\ in their respective weighted norms. Convert the bound back to |u-c|^2.
  my(RR=((t^2+1)/(t-1)^2)^2*(1/2+M^2/(t^2+1)));
  my(states=vector(e,j,disk(cen[j],RR)),sizes=vector(e,j,#states[j]));
  my(cells=vector(e,j,my(h=if(j==1,e,j-1));
    matrix(sizes[h],sizes[j],k,l,
      my(z=aff[j]+t*states[j][l]-if(j==1,I*states[h][k],states[h][k]));
      local_price(a,b,bez,z,X[j],Y[j]))));
  my(best=-1,witness=[],winstate=[]);
  for(anchor=1,sizes[e],
    my(prev=vector(sizes[e],j,-1),hist=vector(e));prev[anchor]=0;
    for(j=1,e,
      my(nextval=vector(sizes[j],l,-1),parent=vector(sizes[j]));
      for(k=1,#prev,if(prev[k]<0,next);
        for(l=1,sizes[j],my(c=prev[k]+cells[j][k,l][1]);
          if(nextval[l]<0 || c<nextval[l],nextval[l]=c;parent[l]=k)));
      hist[j]=parent;prev=nextval);
    if(best<0 || prev[anchor]<best,
      best=prev[anchor];
      my(xw=vector(e),yw=vector(e),u=vector(e),l=anchor);
      forstep(j=e,1,-1,my(k=hist[j][l],v=cells[j][k,l]);
        u[j]=states[j][l];xw[j]=v[2];yw[j]=v[3];l=k);
      require(l==anchor,"Gaussian signed closure");
      my(F=a*xw+b*yw);
      require(F==aff+vector(e,j,t*u[j]-if(j==1,I*u[e],u[j-1])),"winning Gaussian image");
      witness=concat(physical(xw),physical(yw));winstate=u));
  require(sq(witness-target)==best && winstate!=0,"nonzero winning image displacement");
  require(sum(j=1,n,t^(j-1)*(witness[j]+A*witness[j+n]))%Q==s%Q,"physical syndrome");
  [best,witness,ab,winstate,vecmax(sizes),vecmax(vector(e,j,norm(winstate[j]-cen[j])-norm(round(cen[j])-cen[j])))>0];
};
example(n,t,s,seed)={
  my(Q=t^n+1,A=3+t^(n\2),target=vector(2*n,j,((3*j+seed)%11-5)*t+(7*j-seed)/(17+j))~);
  require(Q%2==0 && Q>2 && s%Q!=0,"composite nonzero-syndrome fixture");
  my(r=decode(n,t,Q,A,s,target),d=exact_physical(n,t,Q,A,s,target));
  require(r[1]==d[1] && setsearch(d[2],r[2]),"ordinary physical CVP mismatch");
  require(r[3]==[1,3+I],"expected Gaussian projective lift");
  if(t==9,require(r[6],"nonnearest priced affine image expected"));
  my(Mstar=int_pair(n,t,Q,A));
  require(t^2/100<Mstar && Mstar<Q,"all integer rotations have large minimum height");
  print("n=",n," t=",t," Q=",Q," s=",s," lift=",r[3]," Gaussian height=11, max states=",r[5],
        " nonnearest carry=",r[6]," integer M*=",Mstar," squared distance=",r[1]," ties=",#d[2]," winning carries=",r[4]);
};
run()={
  example(4,9,7,2);
  example(4,257,31,7);
  example(8,65537,4711,13);
};
iferr(run(),err,print(err);quit(1));
quit;
