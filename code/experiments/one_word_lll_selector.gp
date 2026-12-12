\\ Run from the repository root:
\\   gp -q -f -s 768000000 experiments/one_word_lll_selector.gp
\\ Frozen pre-outcome protocol: /tmp/one_word_lll_protocol_20261206.txt
\\ SHA-256 b4a2d25388b34c3f1fdbce92f89562d9333bbbed457aef7c86e6811e987628ef.
\\ Use all default qflllgram columns in their original order. Each gets both
\\ prime trials, 3 then 11. Price at most 16 distinct word-containing root
\\ queries per fixture, two seconds each, caching repeats. Generate the full
\\ candidate table before consulting any native reference. The fresh case uses
\\ the single degree-32 slope below, with no replacements.
one_word_library=1;
read("experiments/one_word_binary_frame.gp");

fresh32()={
  my(n=32,d=2*n,p=3,X=Mod('z,'z^n+1),Z=Mod('z,Mod(1,p)*('z^n+1)),Y=X^2);
  my(a=1+Y+Y^2+Y^3+Y^4+Y^6+Y^9,w=1+Z+Z^3,fo=Z^5*(1+Z^16)*w/(1+Z^-1+Z^-3));
  check(fo*subst(lift(fo),'z,Z^-1)==-1,"fresh odd slope");
  my(f=Polrev(vector(n,i,lift(chinese(Mod(cf(a,n)[i],2),Mod(cf(fo,n)[i],p)))),'z)+0*X);
  my(I=matid(n),O=matrix(n,n),A=matconcat([I,O;cm(a,X,n),2*I]));
  my(L=matconcat([I,O;cm(f,X,n),2*p*I]),S=matid(d));
  for(t=1,3,for(i=1,d,my(k=1+(7*i+11*t)%d);if(k!=i,S[,i]+=(-1)^(i+t)*S[,k])));
  check(abs(matdet(S))==1,"fresh scramble");L=L*S;
  my(G=L~*L/(2*p),J=L^-1*blockdiag(cm(X,X,n),cm(X,X,n))*L);
  check(denominator(G)==1 && matdet(G)==1 && denominator(J)==1 && J~*G*J==G &&
        !vecmax(vector(d,i,G[i,i]%2)),"fresh integral marked even unimodular Gram");
  [G,J,0,[L,A,0]]
};

local_data(G,J,p)={
  my(n=matsize(G)[1]/2,jp=Mod(J,p),f=factormod('z^n+1,p));
  check(matsize(f)[1]==2 && poldegree(f[1,1])==n/2 && poldegree(f[2,1])==n/2,
        "required two-factor splitting");
  my(C=vector(2,i,matker(peval(f[i,1],jp))));
  [jp,Mod(G,p),C,matconcat(C)^-1]
};

raw_candidate(ctx,z,p)={
  my(d=#z,n=d/2,k=n/2,jp=ctx[1],gp=ctx[2],C=ctx[3],ex=valuation(content(z),p));
  my(yp=Mod(z/p^ex,p),coords=ctx[4]*yp,u=C[1]*vecextract(coords,[1..n]),other=2);
  if(u==0*z,u=C[2]*vecextract(coords,[n+1..d]);other=1);
  my(O=Mat(vector(k,j,my(a=u);u=jp*u;a)),W=matconcat([O,C[other]*matker(O~*gp*C[other])]));
  check(matrank(O)==k && matrank(W)==n && lift(W~*gp*W)==matrix(n,n),"raw marked isotropic pair");
  my(N=mathnf(matconcat([p*matid(d),lift(W)])));
  check(matdet(N)==p^n,"preimage index");
  [N,matrank(matconcat([W,yp]))==n,ex]
};

generate(G,J)={
  my(d=matsize(G)[1],basis=qflllgram(G),Q=basis~*G*basis,rows=List());
  check(abs(matdet(basis))==1,"integral LLL basis");
  my(ps=[3,11],ctx=vector(2,j,local_data(G,J,ps[j])));
  for(i=1,d,for(j=1,2,my(p=ps[j],a=raw_candidate(ctx[j],basis[,i],p));
    listput(rows,[i,p,Q[i,i],a[1],a[2],a[3]])));
  [Q,Vec(rows)]
};

roots_call(G,N,p)={
  my(Q=N~*G*N/p,d=matsize(G)[1]);
  check(denominator(Q)==1,"root-call integrality");
  my(red=qflllgram(Q),T=red~*Q*red,ans=qfminim(T,2,,2),W=ans[3]);
  [ans[1],matrank(W),ans[1]==2*d && W~*T*W==2*matid(d)]
};
price_root_calls(G,m)={
  my(cache=Map(),used=0,log=List());
  for(i=1,#m,my(row=m[i],p=row[2],N=row[4],key=[p,N],result);
    if(!row[5],listput(log,["reject",[]]);next);
    if(mapisdefined(cache,key,&result),listput(log,["reuse",result]);next);
    if(used==16,result=["cap",[]],
      used++;my(value=alarm(2,roots_call(G,N,p)));
      if(type(value)=="t_ERROR",
        if(errname(value)!="e_ALARM",error(value));result=["timeout",[]],
        result=["done",value]));
    mapput(cache,key,result);listput(log,["first",result]));
  Vec(log)
};

source_min(Q,upper)={
  \\ Even integral Gram. The LLL column of energy upper is already a witness.
  forstep(b=2,upper-2,2,my(a=qfminim(Q,b,1,2));
    if(a[1],check(a[3][,1]~*Q*a[3][,1]==b,"direct parent witness");return(b)));
  upper
};

report(ptrue,f,tab,rootlog)={
  my(Q=tab[1],m=tab[2],d=matsize(Q)[1],n=d/2,eng=vector(d,i,Q[i,i]),low=vecmin(eng));
  my(native=f[4],relative=(ptrue*native[2])^-1*native[1],mu=alarm(3,source_min(Q,low)));
  if(type(mu)=="t_ERROR",if(errname(mu)!="e_ALARM",error(mu));mu=0);
  print("case n=",n," true_p=",ptrue," LLL_column_energies=",eng,
        " cheapest_LLL=",low," parent_min=",if(mu,Str(mu),"timeout_3s"));
  for(j=1,2,my(p=[3,11][j],raw=List(),hits=List(),admit=List(),calls=List(),reused=0,
               rejected=0,skipped=0,timeout=0,raws=Map(),divs=0);
    for(i=1,#m,my(row=m[i]);if(row[2]!=p,next);
      my(col=row[1],N=row[4],inside=row[5],event=rootlog[i]);
      my(match=p==ptrue && denominator(relative*N)==1);
      divs+=row[6];mapput(raws,N,1);
      if(match,listput(raw,col);if(inside,listput(hits,col)));
      if(inside,listput(admit,col));
      if(event[1]=="reject",rejected++;next);
      if(event[1]=="reuse",reused++;next);
      my(r=event[2]);
      if(r[1]=="cap",skipped++;next);
      if(r[1]=="timeout",timeout++);
      listput(calls,[col,match,r]));
    print(" trial_p=",p," probes=",d," total_p_divisions=",divs," distinct_raw=",#raws,
          " raw_pA_columns=",Vec(raw)," admitted_columns=",Vec(admit)," admitted_pA_columns=",Vec(hits));
    print("  root_calls_[column,true_pA,[status,[signed_count,rank,frame]]]=",Vec(calls),
          " rejected=",rejected," reused=",reused," skipped_distinct=",skipped," timeouts=",timeout);
    print("  hit_energies=",vector(#hits,i,eng[hits[i]]),
          " cheapest_LLL_hits=",sum(i=1,#hits,eng[hits[i]]==low),
          " true_shortest_LLL_hits=",if(mu,Str(sum(i=1,#hits,eng[hits[i]]==mu)),"unknown")));
};

selector()={
  my(cases=[fixture(3),fixture(11),fresh32()],ps=[3,11,3]);
  my(tabs=vector(3,i,generate(cases[i][1],cases[i][2])));
  my(pricing=vector(3,i,price_root_calls(cases[i][1],tabs[i][2])));
  for(i=1,3,report(ps[i],cases[i],tabs[i],pricing[i]))
};
iferr(selector(),err,print(err);quit(1));
quit;
