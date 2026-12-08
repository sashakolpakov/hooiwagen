\\ Exact search in the FULL one-place Gram on Z^8, starting from a rank-one
\\ coefficient ideal in degree four. Run from the repository root with
\\ gp -q -f -s 256M experiments/one_hot_two_track_search.gp
read("experiments/exact_gram_ball.gp");

ensure(ok,msg)=if(!ok,error(msg));
nearest_even(q)={
  my(b=floor(q),f=q-b);
  if(f<1/2 || (f==1/2 && b%2==0),b,b+1);
};
both_signs(U,V)={
  my(words=List());
  for(j=1,matsize(V)[2],my(w=U*V[,j]);listput(words,w);listput(words,-w));
  Set(Vec(words));
};

run()={
  my(n=4,E=matid(n),E2=matid(2*n),S=matconcat([E[,2..n],-E[,1]]));
  my(D=E-S,U=-S^3*D^-1);
  \\ U*D is a unit: x belongs to (1-zeta)R precisely when U*x is integral.
  ensure(U*D==-S^3 && abs(matdet(U*D))==1,"membership matrix is incorrect");
  my(e=sum(j=1,n,(U[j,1]-nearest_even(U[j,1]))*S^(j-1)));
  ensure(2*e==E+S+S^2-S^3 && e==U,"nonintegral centered multiplier");
  my(B=norml2(D[,1]),A=16*n*(B+2),F=A*E+e,k0=1+A^2,delta=2*A*n+n^2);
  ensure(delta*(B+2)<k0/4,"grade gap bound");
  my(T=floor(k0*(B+1/2)),row=matconcat([-2*F,2*E]));
  my(ht=2+vecsum(apply(abs,2*F[,1])),W=n*(sqrtint(T-1)+1)*ht);
  my(k=24,hot=n*(T+1)*W^(n-2),d=1+logint(max(hot,2^k*ht^2)-1,2));
  my(exponent=n^2*d,weight=((2*E+S+S~)/3)^exponent);
  my(G=E2+row~*weight*row,den=denominator(G),Q=den*G);
  ensure(denominator(Q)==1 && Q==Q~ && qfsign(Q)==[2*n,0],"full integral target Gram");
  ensure(qfsign(weight-hot*E)==[2,2] && qfsign(G-E2)==[n,0],"one-place update rank or height");
  ensure(qfsign(G-(1+2^-k)*E2)==[2,6],"unexpected off-place spectrum");

  \\ qfminim returns one orientation per sign pair. Recompute every energy
  \\ over Q from its integer vectors, independent of its real-valued estimate.
  my(source_result=qfminim(D~*D,,,2),source=both_signs(D,source_result[3]));
  my(source_check=Set(select(x->norml2(x)==B,apply(x->D*x,ball(D~*D,B)))));
  ensure(source==source_check && #source==source_result[1] && #source==24,"source signed shell");
  my(expected=Set(concat([vector(2*n)~],apply(x->concat(x,F*x),source))));
  ensure(#expected==25 && denominator(expected)==1,"nonintegral source lift");

  \\ The search input is the unrestricted 8-by-8 Gram, in a checked
  \\ unimodular change of basis. The row equation is not supplied to qfminim.
  my(entry_bits=1+logint(vecmax(vector(2*n,j,vecmax(apply(abs,Q[,j])))),2));
  default(realbitprecision,2*entry_bits+128);
  my(red=qflllgram(Q));ensure(abs(matdet(red))==1,"bad full-Gram LLL transformation");
  my(result=qfminim(red~*Q*red,,,2),winners=both_signs(red,result[3]));
  my(mu=winners[1]~*G*winners[1]);
  ensure(#winners==result[1] && #select(v->v~*G*v==mu,winners)==#winners,"inconsistent target minima");

  \\ Independent rational triangular enumeration in the full physical Gram
  \\ exhausts a cap containing every lift of every source minimum.
  my(full=Set(ball(G,T)),hist=List());
  ensure(full==expected && Set(select(v->v~*G*v==mu,full))==winners,"full ellipsoid and qfminim disagree");
  my(grades=vecsort(Set(apply(v->v~*G*v,full))));
  for(i=1,#grades,my(g=grades[i]);listput(hist,[g,#select(v->v~*G*v==g,full)]));
  ensure(Vec(hist)==[[0,1],[131075,8],[131588,8],[132101,8]] && mu==131075,"unexpected tie pattern");
  for(i=1,#winners,my(v=winners[i],x=v[1..n]);
    ensure(v[n+1..2*n]==F*x && setsearch(source,x) && norml2(x)==B,"winner projection failed"));
  print("degree=4 source_rank=1 target_rank=2 ambient_dimension=8; e=(1+X+X^2-X^3)/2");
  print("A=",A," B=",B," T=",T," off_place_bits=",k," weight_exponent=",exponent," Gram_denominator_bits=",1+logint(den,2));
  print("source_minimum=",B," signed_source_minimizers=",#source," full_Gram_qfminim=",mu," signed_target_minimizers=",#winners);
  print("complete_full_Gram_[energy,signed_count]=",Vec(hist));
  print("one_target_witness_[x,y]=",[Vec(winners[1][1..n]),Vec(winners[1][n+1..2*n])]);
};

run();
