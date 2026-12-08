\\ Run from the repository root; the only shared routine enumerates exact Gram balls.
read("experiments/exact_gram_ball.gp");
ck(v,s)=if(!v,error(s));
Jmat(n)=matconcat([matid(n)[,2..n],-matid(n)[,1]]);
\\ Automorphism X -> X^e in coefficient coordinates (zero-based exponents).
autmat(n,e)=matrix(n,n,i,j,if((j-1)*e%n==i-1,(-1)^(((j-1)*e)\n),0));
\\ Linear recurrence for 2 T_m(t/2), independent of the binary recurrence.
fcheb(m,t)={my(f0=2,f1=t);for(i=2,m,my(new=t*f1-f0);f0=f1;f1=new);f1};
audit(n,a)={
  my(b=2^n,S=Jmat(n),G=a*matid(n)-b*(S+S~),D=matid(n)-S,E=D^-1);
  my(H=E~*G*E/b,parents=ball(G,2*b));
  my(mu=vecmin(select(q->q>0,apply(x->x~*G*x,parents))));
  ck(matdet(G)==(b^(n/2)*fcheb(n/2,a/b))^2,"parent determinant");
  forstep(m=2,4,2,
    my(d=n/m,s=Jmat(d),e=(matid(d)-s)^-1,C=e~*(fcheb(m,a/b)*matid(d)-s-s~)*e);
    my(N=matid(n));
    for(j=0,m-1,my(P=autmat(n,1+2*d*j));ck(P*P~==matid(n),"automorphism");N=N*P*H*P~);
    ck(N==matrix(n,n,i,j,if((i-j)%m==0,C[1+(i-1)\m,1+(j-1)\m],0)),"entrywise Chebyshev vs field norm");
    ck(qfsign(C)==[d,0] && qfsign(H-N)[2]==0 && matdet(C)==matdet(H),"norm positivity, domination, determinant");
    my(cands=Set(ball(C,2/m)),seen=vector(#cands),frac=vector(#cands),strict=vector(#cands));
    for(j=1,#cands,my(v=cands[j]);frac[j]=denominator(e*v)!=1;strict[j]=(v~*C*v<2/m);
      ck(frac[j]==(vecsum(v)%2) && denominator(2*e*v)==1,"fractional coset parity"));
    my(lost=0,lostMin=0,foundMin=0,witness=[],positions=0,missing=[]);
    for(j=1,#parents,
      my(x=parents[j],y=D*x,has=0,hasint=0,isMin=(x~*G*x==mu));
      foundMin+=isMin;
      for(i=1,m,
        my(v=vector(d,k,y[i+(k-1)*m])~,z=setsearch(cands,v));
        if(z,seen[z]=1;has=1;positions++;if(!frac[z],hasint=1)));
      ck(has,"physical parent had no good block");
      if(!hasint,lost++;lostMin+=isMin;if(#witness==0,witness=Vec(x))));
    my(fc=vecsum(frac),sc=vecsum(strict),sf=sum(j=1,#cands,strict[j]*frac[j]),
       lifted=vecsum(seen),fl=sum(j=1,#cands,seen[j]*frac[j]));
    for(j=1,#cands,if(frac[j] && !seen[j],missing=Vec(cands[j]);break));
    print([n,m,#parents,mu,foundMin,#cands,fc,sc,sf,lifted,fl,positions,lost,lostMin,witness,missing]));
};
audit(8,475);
audit(16,128555);
