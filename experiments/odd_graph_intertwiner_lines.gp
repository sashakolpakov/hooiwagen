\\ PARI/GP, from the repository root:
\\   gp -q -f -s 256000000 experiments/odd_graph_intertwiner_lines.gp
\\ Check the finite projective equation and planted operators on two small
\\ graphs. This tests the algebra; the native Frobenius is supplied here.
one_word_library=1;
read("experiments/one_word_binary_frame.gp");

field_test()={
  my(r=ffgen(9,'r),k=vector(9,i,(i-1)%3+((i-1)\3)*r),hist=vector(5));
  for(i=1,9^4-1,
    my(a=k[1+i%9],b=k[1+(i\9)%9],c=k[1+(i\81)%9],d=k[1+i\729]);
    my(P=c+d*'x^3-a*'x-b*'x^4,rt=polrootsff(P,r),points=(b==0));
    for(j=1,9,my(t=k[j],v=[1,t]~,Tv=[a+b*t^3,c+d*t^3]~,fixed=(matdet(Mat([v,Tv]))==0));
      check(fixed==sum(s=1,#rt,t==rt[s]),"factored roots versus direct semilinear action");
      points+=fixed);
    check(points<=4,"four projective points at most");hist[points+1]++);
  print("F9_nonzero_matrices=",sum(i=1,5,hist[i])," fixed_lines_[0,1,2,3,4]=",hist)
};

orbit(v,J,k)={my(w=v);Mat(vector(k,i,my(a=w);w=J*w;a))};
local_matrix(J,T,nf,P,p)={
  my(d=matsize(J)[1],n=d/2,k=n/2,Id=matid(d),jp=Mod(J,p),f=factormod('z^n+1,p));
  my(i=if(nfeltval(nf,lift(f[1,1]),P)>0,1,2),C=matker(peval(f[i,1],jp)),
     C2=matker(peval(f[3-i,1],jp)),proj=C*vecextract(matconcat([C,C2])^-1,[1..n],[1..d]));
  my(W=matrix(d,0),chosen=List());
  for(j=1,d,my(added=matconcat([W,orbit(proj[,j],jp,k)]));
    if(matrank(added)>k*#chosen,W=added;listput(chosen,Id[,j]));if(#chosen==2,break));
  check(#chosen==2,"local basis from two ordinary columns");
  my(E=matconcat(vector(2,j,orbit(chosen[j],J,n))),Y=E^-1*T*Mat(Vec(chosen)));
  my(X=Mod('z,'z^n+1),h=matrix(2,2,a,b,Polrev(Vec(vecextract(Y[,b],[(a-1)*n+1..a*n])),'z)+0*X));
  my(e=vecmin(vector(4,j,my(a=1+(j-1)%2,b=1+(j-1)\2);nfeltval(nf,h[a,b],P))));
  [e,matrix(2,2,a,b,nfmodpr(nf,h[a,b]/p^e,P))]
};

model_test(p)={
  my(f=fixture(p),G=f[1],J=f[2],n=16,d=32,X=Mod('z,'z^n+1),P=cm(X,X,n),I=matid(n),O=matrix(n,n));
  my(b=p^4,k=3,u=k*(b-1)/2,native=f[4],rot=blockdiag(I,P^k),L=rot*native[1],A=rot*native[2]);
  my(B=matconcat(vector(n,j,cf(X^((b%(2*n))*(j-1)),n))),bar=matconcat(vector(n,j,cf(X^(-(j-1)),n))));
  my(S=matconcat([O,-bar;bar,O]),D=blockdiag(P^(u%(2*n))*B,P^((-u)%(2*n))*B));
  check(D~*D==matid(d) && same(D*A,A) && D*S==S*D,"rotated binary graph and S");
  my(T=L^-1*(p*D)*L,E=trace(G^-1*T~*G*T)/d,Tp=Mod(T,p));
  check(denominator(T)==1 && T*J==J^(b%(2*n))*T && E==p^2 && valuation(content(T),p)==0,
        "integral primitive Frobenius operator");
  my(w=matimage(Tp),N=mathnf(matconcat([p*matid(d),lift(w)])));
  check(matrank(w)==n && lift(Tp^2)==matrix(d,d) && same(L*N,p*A),"image and kernel give the native line pair");
  \\ Test removal of a large scalar and a p-power from a linear operator.
  my(K=blockdiag(p*I,-p*I),C=L^-1*K*L,T0=10^20*matid(d)+J+p^2*C);
  my(trc=vector(n,j,trace(J^(-(j-1))*T0)/n),raw=2*T0-peval(Polrev(trc,'z),J));
  my(vp=valuation(content(raw),p),linear=Mod(raw/p^vp,p),NL=mathnf(matconcat([p*matid(d),lift(matimage(linear))])));
  check(vp==2 && raw/p^vp==2*C && same(L*NL,p*A),"linear trace and primitive division");
  \\ A nonrational scalar gives distinct (one negative) local depths.
  my(nf=nfinit('z^n+1),primes=idealprimedec(nf,p),f1=lift(factormod('z^n+1,p)[1,1]));
  my(alpha=(f1+0*X)^3/p^2,scaled=peval(lift(alpha),J)*T,depth=vector(2));
  for(i=1,2,my(Pi=primes[i],a=local_matrix(J,T,nf,Pi,p),b=local_matrix(J,scaled,nf,Pi,p));
    depth[i]=nfeltval(nf,alpha,Pi);
    my(c=nfmodpr(nf,alpha/p^depth[i],Pi));
    check(b[1]==a[1]+depth[i] && c!=0 && b[2]==c*a[2],"local projective reduction under scalar change"));
  check(vecmin(depth)<0 && vecmax(depth)>0,"different valuations at the conjugate primes");
  print("model p=",p," n=",n," binary_rotation=",k," Frobenius_power=4"," energy=",E,
        " mod_p_rank=",matrank(w)," kernel=image=pA/pL; linear_p_divisions=",vp,
        " projective_scalar_depths=",depth," observed_odd_distance=",native[3])
};

iferr(field_test();model_test(3);model_test(11),err,print(err);quit(1));
quit;
