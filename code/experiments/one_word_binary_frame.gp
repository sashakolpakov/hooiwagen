\\ Recover p times a binary Construction-A lattice inside an odd graph.
\\ Run from the repository root:
\\   gp -q -f -s 512000000 experiments/one_word_binary_frame.gp
\\ solve_word receives only the scrambled Gram, marking and one word. It tries
\\ both primes and divides out their powers in the supplied lattice coordinates.
\\ Native congruences are used to generate and validate fixtures.
\\ The odd slopes were selected to keep the exact parent shells small. Their
\\ actual distances are computed below; the asymptotic distance promise is
\\ impossible at this length for both moduli. These fixtures meet the other
\\ hypothesis: after all ordinary p-divisions, the supplied word lies in pA.
\\ Membership of an unnormalized multiple by itself would not suffice.
read("experiments/exact_gram_ball.gp");

check(ok,msg)=if(!ok,error(msg));
cf(a,n)=Vecrev(liftall(lift(a)),n)~;
cm(a,X,n)=matconcat(vector(n,j,cf(a*X^(j-1),n)));
blockdiag(A,B)={my(n=matsize(A)[1]);matconcat([A,matrix(n,n);matrix(n,n),B])};
same(A,B)={my(U=A^-1*B);denominator(U)==1 && abs(matdet(U))==1};
wt(v)=sum(j=1,#v,v[j]!=0);
signed(M)=Set(concat(Vec(M),Vec(-M)));
peval(f,J)={
  my(d=matsize(J)[1],I=matid(d),A=0*J);
  forstep(j=poldegree(f),0,-1,A=A*J+polcoef(f,j)*I);
  A
};

\\ Gray order checks all 65,535 nonzero binary codewords, including parity.
binary_distance(A)={
  my(n=matsize(A)[1],rows=vector(n,i,sum(j=1,n,(A[j,i]%2)*2^(j-1))),b=0,best=2*n);
  for(i=1,2^n-1,b=bitxor(b,rows[1+valuation(i,2)]);
    my(w=hammingweight(bitxor(i,i>>1))+hammingweight(b));
    check(w%4==0,"doubly even binary seed");best=min(best,w));
  best
};

\\ Each tested nonzero track has constant coefficient 1 after a negacyclic
\\ rotation and F_p scaling. Enumerate all choices of its remaining sites.
track(M,p,start,left,img,inwt)={
  if(!left,return([1,inwt+wt(img)]));
  my(n=matsize(M)[1],count=0,best=2*n+1);
  for(j=start,n+1-left,for(k=1,p-1,
    my(a=track(M,p,j+1,left-1,img+k*M[,j],inwt));count+=a[1];best=min(best,a[2])));
  [count,best]
};
odd_distance(M,p,upper)={
  my(n=matsize(M)[1],mats=[Mod(M,p),Mod(M,p)^-1],best=upper,count=0);
  \\ A word improving the given witness has at least one track this sparse.
  for(i=1,2,for(k=1,(upper-1)\2,
    my(a=track(mats[i],p,2,k-1,mats[i][,1],k));count+=a[1];best=min(best,a[2])));
  [best,count]
};

fixture(p)={
  my(n=16,d=2*n,X=Mod('z,'z^n+1),Z=Mod('z,Mod(1,p)*('z^n+1)));
  my(a=1+X+X^2+X^3+X^4+X^6+X^9,c=if(p==3,1+'z+'z^5,1+2*'z),j=if(p==3,8,6));
  my(w=subst(c,'z,Z),wb=subst(c,'z,Z^-1),base=1+if(p==3,1,3)*Z^8);
  my(fo=Z^j*base*w/wb,C=cm(a,X,n),F=cm(fo,Z,n),I=matid(n),O=matrix(n,n));
  check(fo*subst(lift(fo),'z,Z^-1)==-1,"odd unitary graph condition");
  my(fs=Polrev(vector(n,i,lift(chinese(Mod(cf(a,n)[i],2),Mod(cf(fo,n)[i],p)))),'z)+0*X);
  my(A=matconcat([I,O;C,2*I]),L=matconcat([I,O;cm(fs,X,n),2*p*I]));
  my(S=matid(d));for(t=1,3,for(i=1,d,my(k=1+(7*i+11*t)%d);if(k!=i,S[,i]+=(-1)^(i+t)*S[,k])));
  check(abs(matdet(S))==1,"unimodular scramble");L=L*S;
  my(G=L~*L/(2*p),J=L^-1*blockdiag(cm(X,X,n),cm(X,X,n))*L);
  my(y=L^-1*(p*A[,1]),upper=wt(cf(wb,n))+wt(cf(Z^j*base*w,n)),dist=odd_distance(F,p,upper));
  my(f1=factormod('z^n+1,p)[1,1],r=Mod('z,f1),tval=subst(lift(fo),'z,r));
  my(both=sum(i=1,n\2,cf(fo,n)[2*i]!=0)>0 && sum(i=1,n\2,cf(fo,n)[2*i-1]!=0)>0);
  check(both && !sum(i=0,2*n-1,tval^2==r^i),"mixed odd support and nonscalar-swap criterion");
  check(denominator(G)==1 && matdet(G)==1 && !(vecmax(vector(d,i,G[i,i]%2))) &&
        denominator(J)==1 && J~*G*J==G && denominator(y)==1,"marked even unimodular input");
  my(bdist=binary_distance(C));check(bdist==8,"actual binary distance");
  print("native_fixture p=",p," degree=",n," binary_distance=",bdist," odd_distance=",dist[1],
        " normalized_odd_tracks_tested=",dist[2]," mixed_support=1 square_outside_scalars=1");
  [G,J,y,[L,A,dist[1]]]
};

\\ Construct the maximal isotropic subgroup using the nonzero component.
recover_primitive(G,J,y,p)={
  my(d=matsize(G)[1],n=d/2,k=n/2,I=matid(d),yp=Mod(y,p),gp=Mod(G,p),jp=Mod(J,p));
  if(yp==0*y,return([0,"zero residue"]));
  if(lift(yp~*gp*yp)!=0,return([0,"anisotropic supplied word"]));
  my(fac=factormod('z^n+1,p),C=vector(2));
  if(matsize(fac)[1]!=2,return([0,"wrong splitting pattern"]));
  for(i=1,2,check(poldegree(fac[i,1])==k,"conjugate factor degrees");
    C[i]=matker(peval(fac[i,1],jp));check(matsize(C[i])[2]==n,"two-dimensional primary space"));
  my(coords=matconcat(C)^-1*yp,v=vector(2,i,C[i]*vecextract(coords,[(i-1)*n+1..i*n])));
  my(present=vector(2,i,v[i]!=0*y),first=if(present[1],1,2),other=3-first,z=v[first],orbit);
  orbit=Mat(vector(k,j,my(old=z);z=jp*z;old));
  check(matrank(orbit)==k,"one field line from a nonzero primary component");
  my(complement=C[other]*matker(orbit~*gp*C[other]),W=matconcat([orbit,complement]));
  check(matrank(W)==n && lift(W~*gp*W)==matrix(n,n) && matrank(matconcat([W,jp*W]))==n,
        "maximal isotropic marked subspace");
  if(matrank(matconcat([W,yp]))!=n,return([0,"opposite component outside annihilator"]));
  my(N=mathnf(matconcat([p*I,lift(W)])),Q=N~*G*N/p);
  check(abs(matdet(N))==p^n && denominator(N^-1*y)==1 && denominator(N^-1*J*N)==1 &&
        denominator(Q)==1 && matdet(Q)==1,"exact integral unimodular preimage");
  my(red=qflllgram(Q),rr=qfminim(red~*Q*red,2,,2),axes=N*red*rr[3]);
  if(rr[1]!=2*d || axes~*G*axes!=2*p*I,return([0,"no complete orthogonal two-frame"]));
  [1,N,axes,present]
};

\\ In the input basis, coordinate divisibility is exactly membership in pL.
\\ Removing a power at once is equivalent to repeated division in that basis.
recover(G,J,z,p)={
  check(denominator(z)==1,"integral input word");
  if(z==0*z,return([[0,"zero supplied word"],0]));
  my(divisions=valuation(content(z),p));
  [recover_primitive(G,J,z/p^divisions,p),divisions]
};

\\ The paired coordinates of every input vector are integral. The spanning
\\ frame makes its Euclidean squared length exactly 2p times the input form.
\\ Search this recovered lattice by the repository's rational ellipsoid code.
frame_shell(G,axes,p)={
  my(d=matsize(G)[1],D=axes~*G,F=mathnf(D),U=D^-1*F,Q=F~*F/(2*p));
  check(D~*D==2*p*G && denominator(U)==1 && abs(matdet(U))==1 && Q==U~*G*U,
        "recovered coefficient chart on full parent");
  forstep(b=2,2*p,2,my(words=select(w->w!=0*w,ball(Q,b)));
    if(#words,return([b,Set(apply(w->U*w,words))])));
  error("verified frame already supplies an incumbent")
};

solve_word(G,J,z)={
  for(i=1,2,my(p=[3,11][i],trial=recover(G,J,z,p),ans=trial[1]);
    if(ans[1],return([p,trial[2],ans,frame_shell(G,ans[3],p)])));
  []
};

run(p)={
  my(f=fixture(p),G=f[1],J=f[2],y=f[3],base=solve_word(G,J,y),d=matsize(G)[1],n=d/2);
  check(#base && base[1]==p && base[2]==0,"accepted prime and primitive input");
  my(ans=base[3],found=base[4],multiple=p^2*y,high=solve_word(G,J,multiple));
  check(ans[4]==[1,1],"generic supplied word");
  check(#high && high[1]==p && high[2]==2 && same(high[3][2],ans[2]) &&
        signed(high[3][3])==signed(ans[3]) && high[4]==found,
        "two input divisions recover the same preimage, signed frame and full shell");
  my(bad=recover(G,J,y,if(p==3,11,3))[1],zero=recover_primitive(G,J,p*y,p));
  check(!bad[1] && !zero[1] && !#solve_word(G,J,0*y),"negative controls");
  my(fac=factormod('z^n+1,p),costs=vector(2));
  for(i=1,2,my(single=peval(centerlift(fac[i,1]),J)*y,r=recover(G,J,single,p)[1]);
    costs[i]=single~*G*single;
    check(r[1] && r[4][i]==0 && r[4][3-i]==1 && same(r[2],ans[2]),
          "each one-sided seed independently reconstructs the same preimage"));
  my(mu=found[1],words=found[2]);
  \\ All native comparisons take place after acquisition and full-frame search.
  my(native=f[4],L=native[1],A=native[2],red=qflllgram(G),ref=qfminim(red~*G*red,mu,,2));
  my(normalized=multiple/p^high[2]);
  check(normalized==y && denominator((p*A)^-1*L*normalized)==1 &&
        2*p*(y~*G*y)>=native[3],"normalized membership promise above the strict distance cutoff");
  check(same(L*ans[2],p*A) && signed(L*ans[3])==signed(2*p*matid(d)),
        "native pA equality and every recovered axis");
  check(signed(red*ref[3])==words && ref[1]==#words && mu==2 &&
        sum(i=1,#words,denominator(ans[2]^-1*words[i])==1)==0,
        "independent direct parent enumeration and all winners outside pA");
  print("p=",p," seed_squared_norm=",y~*G*y," seed_p_primitive=",!!lift(Mod(content(y),p)),
        " generic_components=",ans[4]," single_component_seed_norms=",costs,
        " each_single_component_verified=1 index=",abs(matdet(ans[2])),
        " recovered_norm2_roots=",2*d," frame_rank=",matrank(ans[3])," pA_equal=1");
  print("p=",p," p_squared_multiple_norm=",multiple~*G*multiple," divisions=",high[2],
        " normalized_in_pA=1 same_preimage_frame_shell=1 distance_promise=0");
  print("p=",p," original_min=",mu," signed_minimizers=",#words," outside_pA=",#words,
        " direct_vector_set_equal=1 wrong_prime=",bad[2]," normalized_subroutine_rejection=",zero[2])
};
if(type(one_word_library)!="t_INT",iferr(run(3);run(11),err,print(err);quit(1));quit);
