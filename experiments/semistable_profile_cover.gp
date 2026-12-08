\\ Exact four-prime isotropic cover on a semistable rank-two dyadic lattice.
\\ Run: gp -q -f -s 768000000 experiments/semistable_profile_cover.gp
\\ PARI/GP and the repository's exact rational ellipsoid enumeration.
read("experiments/exact_gram_ball.gp");

check(ok,msg)=if(!ok,error(msg));
cf(a,n)=Vecrev(lift(a),n)~;
cm(a,X,n)=matconcat(vector(n,j,cf(a*X^(j-1),n)));
bd(A,B)={my(s=matsize(A),t=matsize(B));matconcat([A,matrix(s[1],t[2]);matrix(t[1],s[2]),B])};
hnf(M)={my(d=denominator(M));mathnf(d*M)/d};
linv(A)=(A~*A)^-1*A~;
orb(v,J,n)={my(w=v);Mat(vector(n,j,my(q=w);w=J*w;q))};
signedcols(M)={my(a=List());for(j=1,matsize(M)[2],listput(a,M[,j]);listput(a,-M[,j]));Vec(a)};
pullback(maps,dim)=(hnf(matconcat([matid(dim),maps~]))~)^-1;
same(A,B)={my(T=linv(A)*B);denominator(T)==1 && abs(matdet(T))==1 && A*T==B};
asfield(v,X)=Polrev(Vec(v),'z)+0*X;

\\ Natively compute an isometry of the line to its orthogonal projected
\\ lattice, then verify it on the actual saturated integral bases and marks.
\\ Shell enumeration uses the n rotations of the returned word in the dual.
lineproof(L,J,G,found,n,scale,Uh)={
  my(d=2*n,Id=matid(n),Z=matrix(n,n),span=orb(found,J,n),eq=matker(span~)~);
  my(C=matkerint(denominator(eq)*eq),Gc=C~*G*C/scale,cinv=linv(C),jc=cinv*J*C);
  my(proj=matid(d)-C*(scale*Gc)^-1*C~*G,P=hnf(proj),Gp=P~*G*P/scale,jp=linv(P)*J*P);
  my(swap=matconcat([Z,Id;Id,Z]),iso=linv(L*P)*swap*(L*C));
  check(L*P*iso==swap*L*C && denominator(iso)==1 && abs(matdet(iso))==1 &&
        iso~*Gp*iso==Gc && jp*iso==iso*jc,"actual marked isometry, line to quotient");
  check(denominator(Gc)==1 && matdet(Gc)==1 && denominator(Gp)==1 && matdet(Gp)==1,
        "two equal unimodular slope factors");
  my(x=cinv*found,D=orb(x,jc,n),rd=D~*Gc,sc=hnf(rd),T=rd^-1*sc,Q=sc~*(D~*Gc*D)^-1*sc);
  check(denominator(rd)==1 && denominator(T)==1 && abs(matdet(T))==1 &&
        Q==T~*Gc*T && vector(n,j,D[,j]~*Gc*D[,j])==vector(n,j,3),
        "dual rotations in the recovered line");
  my(bx=select(w->w!=0,ball(Q,3)),shell=List(),qmin=List());
  for(i=1,#bx,my(w=T*bx[i]);check(w~*Gc*w==3,"no lower norm in either slope factor");
    listput(shell,C*w);listput(qmin,P*iso*w));
  my(perp=matkerint(C~*G),Ppure=vecextract(L*perp,[n+1..d],[1..n]));
  check(same(Ppure,Uh),"all pure perpendicular lifts form exactly hU");
  \\ Every possible extra minimizer would have zero first projection and
  \\ would be one of these explicit quotient minima in the source lattice.
  my(purelifts=select(w->denominator(w)==1,Vec(qmin)));
  check(#purelifts==0,"no pure lift of a minimizing quotient word");
  [Set(Vec(shell)),abs(matdet(matconcat([C,perp]))),abs(matdet(D)),#qmin,#purelifts]
};

run()={
  my(n=32,d=2*n,p=449,r=24,nf=nfinit('z^n+1),X=Mod('z,'z^n+1),Id=matid(n));
  my(Z=matrix(n,n),J=cm(X,X,n),v=1+X^2+X^22,h=v*(1+X^-2+X^-22),s=1+X+X^2);
  my(H=cm(h,X,n),S=cm(s,X,n),CC=H^2+S*S~,scale=p^2);
  check(matdet(S)==1 && denominator(p*H^-1)==1 && matdet(H)==p^4,"unit shear and profile");
  my(P=idealhnf(nf,p,X-r),Pbar=idealhnf(nf,p,X-lift(1/Mod(r,p))));
  my(U=matconcat(vector(n,j,cf(nf.zk[j],n)))*idealdiv(nf,P,Pbar),ui=U^-1);
  my(Ju=ui*J*U,jm=bd(Ju,Ju),L=matconcat([U,S*H^-1*U;Z,U]),Li=L^-1);
  my(G=scale*L~*L,B=L~*bd(H^-1,H^-1)*L);
  check(abs(matdet(U))==1 && denominator(U~*U)==1 && abs(matdet(L))==1 &&
        denominator(G)==1 && denominator(jm)==1 && jm~*B*jm==B && jm~*G*jm==G,
        "source and normalized marking");
  check(content(G)==1,"ordinary Gram is primitive");
  my(ell=matconcat([ui*H*S~*U,ui*CC*U]));
  check(denominator(ell)==1 && CC*H-S*H*S~==H^3,"local row and conjugation");
  my(rad=pullback(B,d),radbyrow=pullback((ui*H^3*U)^-1*ell,d));
  check(same(rad,radbyrow) && abs(matdet(rad))==p^12,"full radical equals the row kernel");
  my(roots=List(),pairs=List());
  for(k=1,p-1,if(lift(Mod(k,p)^n)==p-1 && !lift(subst(lift(h),'z,Mod(k,p))),listput(roots,k)));
  for(k=1,#roots,my(a=roots[k],b=lift(1/Mod(a,p)));if(a<b,listput(pairs,[a,b])));
  check(#roots==4 && #pairs==2,"two conjugate pairs");

  \\ Cache the prime-ideal products of exponent at most three in U coordinates.
  my(powers=vector(4));
  for(k=1,4,my(a=roots[k],pp=List([Id]),C=Id,op=Ju-a*Id);
    for(j=1,3,C=hnf(matconcat([p*C,op*C]));listput(pp,C);
      check(abs(matdet(pullback(C^-1*ell,d)))==p^j,"cyclic local coordinate"));
    powers[k]=Vec(pp));
  print("degree=",n," split_pairs=",Vec(pairs)," radical_index=",abs(matdet(rad)),
        " local_cyclic_lengths=[3,3,3,3] boxes=16");
  my(sets=List(),recovered=List(),boxcounts=matrix(4,4),idx=p^6);
  for(i=0,3,for(j=0,3,
    my(jj=[i,3-i,j,3-j],Dbox=Id,gen);
    for(k=1,4,
      my(a=pairs[1+(k-1)\2][1+(k-1)%2],which=setsearch(Set(Vec(roots)),a));
      gen=powers[which][jj[k]+1];Dbox=(hnf(matconcat([(Dbox^-1)~,(gen^-1)~]))~)^-1);
    my(A=pullback(Dbox^-1*ell,d),Q=A~*B*A);
    check(abs(matdet(A))==idx && denominator(A^-1*rad)==1 &&
          denominator(A^-1*jm*A)==1 && denominator(Q)==1 && matdet(Q)==p^4,
          "actual integral full-rank preimage");
    my(t0=getwalltime(),red=qflllgram(Q),found=qfminim(red~*Q*red,1,,2));
    my(ans=Set(signedcols(A*red*found[3])));
    for(k=1,#ans,my(w=ans[k],phys=L*w,a=asfield(vecextract(phys,[1..n]),X),
                 b=asfield(vecextract(phys,[n+1..d]),X));
      check(w~*G*w==3*scale && a*subst(lift(a),'z,1/X)+b*subst(lift(b),'z,1/X)==h,
            "exact physical norm and profile");
      listput(recovered,w));
    boxcounts[i+1,j+1]=#ans;listput(sets,[A,ans]);
    print(" exponents=",jj," units=",#ans," full_qfminim_ms=",getwalltime()-t0)));
  my(got=Set(Vec(recovered)));check(#got==64,"number of distinct oracle answers");
  my(xx=got[1],read=orb(xx,jm,n)~*B,cyc=1/abs(matdet(hnf(matconcat([Id,read])))));
  check(cyc==idx,"actual selected cyclic index");
  my(cert=lineproof(L,jm,G,xx,n,scale,H*U),shell=cert[1],wanted=List(),mincyc=0);
  check(#shell==1024 && cert[2]==p^4 && cert[3]==p^2,"full shell and line invariants");
  for(i=1,#shell,my(phys=L*shell[i],a=asfield(vecextract(phys,[1..n]),X));
    check(vecextract(phys,[n+1..d])==vectorv(n),"all winners belong to the common line");
    my(w=p^4*abs(norm(a)));if(!mincyc || w<mincyc,mincyc=w);
    if(a*subst(lift(a),'z,1/X)==h,listput(wanted,shell[i])));
  check(Set(Vec(wanted))==got && mincyc==961*p^4,"requested profile versus exact shell");
  \\ The source proof determines the complete unit set in each integral box:
  \\ a unit has positive integral Hermitian value and mean one, hence value one.
  for(i=1,#sets,my(z=sets[i],ai=z[1]^-1,eligible=select(w->denominator(ai*w)==1,wanted));
    check(Set(Vec(eligible))==z[2],"per-box exact reference from all actual shell vectors"));
  check(znorder(Mod(r,p))==2*n,"one profile prime separates all scalar rotations");
  print("box_counts=",boxcounts," distinct_profile_words=",#got,
        " full_source_min=",3*scale," full_shell=",#shell);
  print("line_coupling=",cert[2]," dual_rotation_index=",cert[3]," quotient_minimizers=",cert[4],
        " pure_quotient_lifts=",cert[5]," selected_cyclic_index=",cyc," min_cyclic_index=",mincyc);
  \\ Post-hoc LLL baseline in the native ideal-basis shear chart above. The
  \\ exact line/quotient certificate has already verified the whole parent.
  my(lred=qflllgram(G),Gred=lred~*G*lred,diag=vector(d,i,Gred[i,i]));
  my(full,t0=getwalltime(),done=1);
  print("primitive_gram_content=",content(G)," native_lll_min_column=",vecmin(diag),
        " native_lll_minimizing_columns=",sum(i=1,d,diag[i]==3*scale),"/",d);
  iferr(full=alarm(45,qfminim(Gred,3*scale,,2)),E,
        if(errname(E)=="e_ALARM",done=0,error(E)));
  if(done,
    check(Set(signedcols(lred*full[3]))==shell,"independent full-source vector comparison");
    print("direct_full_source_qfminim=",full[1]," vector_set_equal=1 wall_ms=",getwalltime()-t0),
    print("direct_full_source_qfminim=timeout_45s; line and quotient check above is exact"));
};
iferr(run(),err,print(err);quit(1));
quit;
