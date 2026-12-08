\\ From the repository root: gp -q -f -s 256000000 experiments/bounded_profile_descent.gp
read("experiments/exact_gram_ball.gp");
check(ok,msg)=if(!ok,error(msg));
coeff(z,n)=Vecrev(lift(z),n)~;
root_shift(n)=matrix(n,n,i,j,(i==j+1)-(i==1 && j==n));
power2part(a)=2^valuation(a,2);
prime_depth(p)=if(p%4==1,power2part(p-1)/2,power2part(p+1));

\\ The verifying search has only the Gram and marked action as arguments.
\\ An integral self-adjoint projection and its scalar translates certify a split.
\\ LLL only proposes the first column. Failure to find a split would be reported.
public_search(G,J)={
  my(n=matsize(G)[1],B=qflllgram(G),H=B~*G*B,K=B^-1*J*B);
  check(abs(matdet(B))==1 && K~*H*K==H && K^n==-matid(n),"public action");
  my(labels=vecsort(vector(n,i,[H[i,i],i])),id=matid(n));
  for(z=1,n,
    my(v=id[,labels[z][2]],C=matrix(n,n),w=v);
    for(i=1,n,C[,i]=w;w=K*w);
    check(w==-v && matdet(C)!=0,"irreducible public orbit");
    my(pairings=v~*H*C);
    forstep(k=valuation(n,2),1,-1,
      my(t=2^k,keep=vector(n,i,(i-1)%t==0));
      if(sum(i=1,n,if(keep[i],0,abs(pairings[i]))),next);
      my(P=C*matdiagonal(keep)*C^-1);
      if(denominator(P)!=1,next);
      check(P^2==P && P~*H==H*P,"integral orthogonal projection");
      my(A=mathnf(P),d=matsize(A)[2],all=basis_orbit(A,K,t));
      check(d*t==n && abs(matdet(all))==1,"complete integral split");
      my(Q=A~*H*A);
      check(all~*H*all==blockgram(Q,t),"orthogonal isometric summands");
      my(local=ball(Q,3),costs=vector(3),ex=0);
      for(i=1,#local,if(local[i]!=0,
        my(e=local[i]~*Q*local[i]);costs[e]++;if(!ex,ex=B*A*local[i])));
      check(ex!=0 && ex~*G*ex==3 && costs[1]==0 && costs[2]==0,"public witness");
      print("public n=",n," probe_q=",labels[z][1]," certified_blocks=",t," x ",d,
            " local_counts_1_2_3=",costs," all_norm_3=",t*costs[3]);
      return(t*costs[3])
    )
  );
  error("no integral split found with this finite proposal list")
};
basis_orbit(A,J,t)={
  my(out=A,B=A);for(i=2,t,B=J*B;out=matconcat([out,B]));out
};
blockgram(Q,t)={
  my(d=matsize(Q)[1]);matrix(d*t,d*t,i,j,if((i-1)\d==(j-1)\d,Q[(i-1)%d+1,(j-1)%d+1],0))
};
scramble(n)={
  my(S=matid(n));setrand(202613+n);
  for(k=1,4,my(keys=vector(n,i,random(2^32)),v=vecsort(keys,,1));for(i=1,n,
    S[,v[i]]+=(2*random(2)-1)*S[,v[i%n+1]]));S
};

run()={
  my(d=32,p=449,r=24,T=root_shift(d),z=Mod('z,'z^d+1),nf=nfinit('z^d+1));
  check(isprime(p) && znorder(Mod(r,p))==2*d,"base prime");
  my(P=idealhnf(nf,p,z-r),Pbar=idealhnf(nf,p,z-lift(1/Mod(r,p))),U=idealdiv(nf,P,Pbar));
  check(idealmul(nf,U,idealdiv(nf,Pbar,P))==matid(d),"norm-one ideal");
  my(ZK=matconcat(vector(d,i,coeff(nf.zk[i],d))),A=ZK*U,Q=A~*A,J=A^-1*T*A);
  check(denominator(Q)==1 && matdet(Q)==1 && denominator(J)==1,"integral unimodular input");
  my(x=1+z^2+z^22,h=x*subst(lift(x),'z,1/z),mp=minpoly(h));
  check(denominator(A^-1*coeff(x,d))==1 && coeff(x,d)~*coeff(x,d)==3,"named word");
  check(poldegree(mp)==8 && polcoef(mp,0)==p && prime_depth(p)==32,"profile support");
  my(local=ball(Q,3),base=0);
  for(i=1,#local,if(local[i]!=0,check(local[i]~*Q*local[i]==3,"base minimum");base++));
  my(con=2*d,half=d/2,bernoulli=sum(i=0,half-1,(con-2*lift(Mod(5,con)^i))*'X^i));
  my(hminus=con*polresultant('X^half-1,bernoulli)/(2*con)^half);
  check(base==1024 && hminus==17,"base shell and relative class number");
  print("fixture K32 prime=",p," root=",r," profile_degree=8 source_norm=449 prime_depth=32",
        " anti_class_order=",hminus," base_counts_1_2_3=[0, 0, ",base,"]");
  my(rebase=qflllgram(Q));
  check(abs(matdet(rebase))==1,"fixture coordinate change");
  Q=rebase~*Q*rebase;J=rebase^-1*J*rebase;
  for(k=1,2,
    my(t=2^k,n=d*t,G=blockgram(Q,t),S=scramble(n));
    my(K=matrix(n,n,i,j,if(j<=n-d,i==j+d,if(i<=d,J[i,j-(n-d)],0))));
    check(denominator(S^-1*K*S)==1 && abs(matdet(S))==1,"hidden coordinates");
    check(public_search(S~*G*S,S^-1*K*S)==base*t,"independent base shell comparison")
  );
  my(n=64,p=4481,r=3107,Z=Mod('z,'z^n+1),a=1+Z-1/Z,H=a*subst(lift(a),'z,1/Z));
  check(isprime(p) && znorder(Mod(r,p))==128 && (r^2+r-1)%p==0,"high-floor split prime");
  check(H==3-Z^2-1/Z^2 && coeff(a,n)~*coeff(a,n)==3,"high-floor word and value");
  check(isprime(1087) && poldegree(minpoly(H))==16 && polcoef(minpoly(H),0)==1087*p,"real norm");
  check((7/2)^(n/8)>p,"nonprincipal by the denominator height inequality");
  check(polcoef(minpoly(3+Z+1/Z),0)%128==127,"odd primitive frequency obstruction");
  print("high-floor K64 prime=4481 root=3107 word=1+z-z^-1 min=3 real_norm=",1087*p,
        " odd_primitive_profile_norm_mod_128=",polcoef(minpoly(3+Z+1/Z),0)%128);
};
iferr(run(),err,print(err);quit(1));quit;
