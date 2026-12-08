\\ Run from the repository root with gp -q -f -s 128000000 experiments/hidden_hull_isometry.gp
\\ Tiny exact stand-ins: enumerate ambient unit vectors, then backtrack through
\\ signed permutations. The selector receives only the two rational Grams.
read("experiments/exact_gram_ball.gp");
ensure(ok,message)=if(!ok,error(message));
rational_hnf(B)={my(d=denominator(B));mathnf(d*B)/d};
positive(v)={for(i=1,#v,if(v[i],return(v[i]>0)));0};

frame_search(chosen,available)={
  if(#chosen==frame_n,
    my(A=matconcat(vector(frame_n,i,frame_unit[chosen[i]])));
    if(denominator(A^-1)==1 && denominator(frame_p*A)==1,listput(frame_found,A));
    return());
  for(j=1,#available,
    if(#available-j+1<frame_n-#chosen,break);
    my(i=available[j],tail=List());
    for(t=j+1,#available,if(frame_pair[i,available[t]]==0,listput(tail,available[t])));
    frame_search(concat(chosen,i),Vec(tail)));
};

\\ In written coordinates M=L+pL^vee and every candidate cube lies in M^vee.
\\ Its axes form an orthogonal basis of units. Test pA subset L subset A.
frames(G,p,c)={
  my(H=G/c,n=matsize(H)[1],I=matid(n));
  if(denominator(H)!=1,return([]));
  my(M=rational_hnf(concat(I,p*H^-1)),W=M~*H*M);
  if(denominator(W)!=1 || denominator(p*W^-1)!=1,return([]));
  my(D=H^-1*(M~)^-1,B=D~*H*D);
  my(small=select(v->positive(v) && v~*B*v==1,ball(B,1)));
  frame_n=n;frame_p=p;frame_unit=vector(#small,i,D*small[i]);
  frame_pair=matrix(#small,#small,i,j,frame_unit[i]~*H*frame_unit[j]);
  frame_found=List();
  frame_search([],vector(#small,i,i));
  Vec(frame_found);
};

\\ All codewords, one per row, in a recovered cube basis A.
codewords(A,p)={
  my(C=matimage(Mod(1,p)*A^-1),size=matsize(C),n=size[1],k=size[2]);
  matrix(p^k,n,i,j,lift(sum(t=1,k,C[j,t]*(((i-1)\p^(t-1))%p))));
};

\\ Invariant of an individual coordinate: its incidence counts by word weight.
coordinate_profiles(U)={
  my(size=matsize(U),n=size[2],counts=matrix(n,n+1));
  for(row=1,size[1],
    my(w=sum(i=1,n,U[row,i]!=0));
    for(i=1,n,if(U[row,i],counts[i,w+1]++)));
  vector(n,i,Vec(counts[i,]));
};

\\ At depth i the multisets of projected words on the first i paired
\\ coordinates must agree. At full depth this condition is sufficient.
match_search(i,available,prefix)={
  if(i>match_n,return(1));
  for(a=1,#available,
    my(j=available[a],rest=select(t->t!=j,available));
    if(match_src_profile[i]!=match_dst_profile[j],next);
    for(b=1,if(match_p==2,1,2),
      my(s=if(b==1,1,-1),newprefix=prefix+match_p^(i-1)*lift(Mod(s*match_words[,j],match_p)));
      if(vecsort(Vec(newprefix))!=match_projections[i],next);
      match_image[i]=j;match_sign[i]=s;
      if(match_search(i+1,rest,newprefix),return(1))));
  0;
};

signed_match(A,B,p)={
  my(U=codewords(A,p),V=codewords(B,p),m=matsize(U)[1]);
  if(m!=matsize(V)[1],return([]));
  match_src_profile=coordinate_profiles(U);match_dst_profile=coordinate_profiles(V);
  if(vecsort(match_src_profile)!=vecsort(match_dst_profile),return([]));
  match_n=matsize(U)[2];match_p=p;match_words=V;
  match_image=vector(match_n);match_sign=vector(match_n);
  match_projections=vector(match_n,i,vecsort(Vec(sum(t=1,i,p^(t-1)*U[,t]))));
  if(!match_search(1,vector(match_n,i,i),vector(m)~),return([]));
  matrix(match_n,match_n,i,j,if(i==match_image[j],match_sign[j],0));
};

with_scale(G1,G2,p,c)={
  my(P=frames(G1,p,c),Q=frames(G2,p,c));
  if(!#P || !#Q,return([]));
  my(A=P[1]);
  for(i=1,#Q,
    my(B=Q[i],S=signed_match(A,B,p));
    if(!#S,next);
    my(T=B*S*A^-1);
    ensure(denominator(T)==1 && abs(matdet(T))==1 && T~*G2*T==G1,"invalid returned isometry");
    return([T,p,c,#P,#Q,i]));
  [];
};

gram_isometry(G1,G2)={
  if(matsize(G1)!=matsize(G2) || matdet(G1)!=matdet(G2) || content(G1)!=content(G2),return([]));
  forprime(p=2,3,for(i=0,2,
    my(R=with_scale(G1,G2,p,content(G1)/p^i));
    if(#R,return(R))));
  [];
};

scramble(n,seed)={
  my(S=matid(n));
  for(i=1,n-1,S[,i]+=(-1)^(i+seed)*(1+(seed*i)%3)*S[,i+1]);
  S[,n]+=(seed+1)*S[,1];S[,2]-=seed*S[,n];
  if(seed%2,S[,1]=-S[,1]);
  ensure(abs(matdet(S))==1,"scrambler determinant");S;
};

test_fixture(name,p,C,c)={
  my(n=matsize(C)[1],B=mathnf(concat(p*matid(n),C)),S=scramble(n,1),T=scramble(n,4));
  my(B1=B*S,B2=B*T,G1=c*B1~*B1,G2=c*B2~*B2);
  my(result=gram_isometry(G1,G2),P=frames(G1,p,c),Q=frames(G2,p,c));
  ensure(#result && #with_scale(G1,G2,p,c),"promised isometry missed");
  my(native1=rational_hnf(B1^-1),native2=rational_hnf(B2^-1));
  my(src=select(A->rational_hnf(A)==native1,P),other=select(A->rational_hnf(A)!=native2,Q));
  ensure(#src==1 && #other,"need genuine alternative target cube");
  my(matched=0,failed=0);
  for(i=1,#other,
    my(X=signed_match(src[1],other[i],p));
    if(!#X,failed++;next);
    my(U=other[i]*X*src[1]^-1);
    ensure(denominator(U)==1 && abs(matdet(U))==1 && U~*G2*U==G1,"cross-frame comparison");
    matched++);
  if(name=="inequivalent ternary frames",
    ensure(#P==2 && #Q==2 && matched==0 && failed==1 && result[6]==2,"target fallback was not exercised");
    my(F=coordinate_profiles(codewords(src[1],p)),D=coordinate_profiles(codewords(other[1],p)));
    my(s1=sum(i=1,n,F[i][6]==0 && F[i][7]==0),s2=sum(i=1,n,D[i][6]==0 && D[i][7]==0));
    ensure(s1==1 && s2==0,"weight-five/six coordinate invariant");
    print("  coordinates avoided by all weight-five and weight-six words: ",s1," vs ",s2));
  my(E=matimage(Mod(1,p)*C));
  print(name," n=",n," p=",p," c=",c," h=",matsize(E)[2]-matrank(E~*E),
        " cubes=",#P,"/",#Q," blind p,c=",result[2],",",result[3],
        " first successful target=",result[6]," det=",matdet(result[1]),
        " distinct target frames matching/nonmatching=",matched,"/",failed," Gram equality=1");
};

{
  test_fixture("binary",2,[1;1;1;1],11/13);
  test_fixture("ternary",3,[1,0,1;1,0,-1;1,0,0;0,1,1;0,1,-1;0,1,0;0,0,1;0,0,0],4/5);
  \\ The weight-nine matrix W gives a second compatible ternary cube W/3.
  \\ Here the codes in the two cubes are genuinely signed-inequivalent.
  K=[0,1,1,1;-1,0,1,-1;-1,-1,0,1;-1,1,-1,0];
  W=matrix(16,16,i,j,K[1+(i-1)\4,1+(j-1)\4]*K[1+(i-1)%4,1+(j-1)%4]);
  ensure(W~*W==9*matid(16),"weight-nine matrix");
  a=[0,2,0,1,1,0,1,0,1,0,0,1,1,1,0,0]~;
  b=[1,0,0,2,0,1,1,0,2,2,2,2,0,0,1,0]~;
  test_fixture("inequivalent ternary frames",3,concat(concat(W,a),b),1);
  \\ Equal size, scale, hull dimension and determinant; different minima.
  negA=[1;1;1;1];negB=[1;1;0;0];
  P1=mathnf(concat(2*matid(4),negA))*scramble(4,2);
  P2=mathnf(concat(2*matid(4),negB))*scramble(4,3);
  G1=P1~*P1;G2=P2~*P2;
  ensure(matdet(G1)==matdet(G2) && !#gram_isometry(G1,G2),"isometry negative control");
  print("binary negative control det(G1)=det(G2)=",matdet(G1)," isometry=0");
}
quit;
