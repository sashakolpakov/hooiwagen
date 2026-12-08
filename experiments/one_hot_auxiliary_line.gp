\\ Rank-two one-place SVP via a recovered rational line. Both reference
\\ searches use the complete physical Gram. Run at the repository root:
\\ gp -q -f -s 512M experiments/one_hot_auxiliary_line.gp
read("experiments/exact_gram_ball.gp");

require(ok,msg)=if(!ok,error(msg));
entry_bits(M)=1+logint(vecmax(vector(matsize(M)[2],j,vecmax(apply(abs,M[,j])))),2);
signed_columns(B,V)={
  my(res=List());for(j=1,matsize(V)[2],my(v=B*V[,j]);listput(res,v);listput(res,-v));Set(Vec(res));
};
signed_shift(d)=matrix(d,d,i,j,if(i==1 && j==d,-1,if(i==j+1,1,0)));
mult_matrix(x,S)=sum(j=1,#x,x[j]*S^(j-1));

\\ Only the physical Gram and the displayed two-track coefficient chart enter
\\ this solver. The planted line, residual row, weight and height are absent.
subfield_line_solver(H,d)={
  my(n=matsize(H)[1]/2,t=n/d,P=matrix(n,d,i,j,i==1+t*(j-1)));
  my(S=signed_shift(n),J=matconcat([S,0*S;0*S,S]),P2=matconcat([P,0*P;0*P,P]));
  my(h=P2~*H*P2,ans=qfminim(denominator(h)*h,,,2),seed=ans[3][,1],U=seed~*h*seed);
  my(Sd=signed_shift(d),X=mult_matrix(seed[1..d],Sd),Y=mult_matrix(seed[d+1..2*d],Sd));
  my(M0=matkerint(matconcat([Y,-X])),h0=M0~*M0,SV=qfminim(h0,,,2)[3][,1],B=SV~*h0*SV);
  my(C=matconcat(vector(t,j,J^(j-1)*P2*M0)));
  require(qfsign(H-matid(2*n))[2]==0,"coefficient domination fails");
  require(U^n*matdet(C~*H*C)<matdet(H),"off-line quotient bound fails");
  require(U<2*B,"two coefficient blocks are affordable");
  my(block=signed_columns(P2,ans[3]),shell=Set(concat(vector(t,j,apply(z->J^(j-1)*z,block)))));
  require(#select(z->z~*H*z==U,shell)==#shell,"rotations have unequal prices");
  [if(matdet(X),(Y/X)[,1],[]),U,shell,B];
};

run(n,m,k)={
  my(E=matid(n),S=matconcat([E[,2..n],-E[,1]]),s0=1+m^2);
  my(A=k+5+n*(1+logint(s0,2)),eps=(2*E-S-S~)^A,v=(4*E+S+S~)/4);
  my(c=(16/n^2)^(2*A)/(2^(k+4)*s0),w=c*v*eps^-2,row=matconcat([m*E+eps,-E]));
  my(H=matid(2*n)+row~*w*row,den=denominator(H),Q=den*H,J=matconcat([S,0*E;0*E,S]));
  require(H==H~ && J~*H*J==H && qfsign(w)==[n,0],"invalid rational marked Gram");
  require(qfsign(H-(1+2^-k)*matid(2*n))==[2,2*n-2],"wrong number of exceptional modes");
  default(realbitprecision,2*entry_bits(Q)+256);
  my(out=subfield_line_solver(H,1),U=out[2],win=out[3]);
  require(out[1]==[m]~ && U==s0+c,"auxiliary row or exact minimum differs");

  \\ Unrestricted exact-cost check in all 2n physical coordinates.
  my(red=qflllgram(Q));require(abs(matdet(red))==1,"bad reference reduction");
  my(ref=qfminim(red~*Q*red,,,2),ref_shell=signed_columns(red,ref[3]));
  require(ref[1]==#win && ref_shell==win,"full Gram qfminim disagrees");
  my(full=Set(ball(H,U)));
  require(full==Set(concat([vector(2*n)~],win)),"full rational ellipsoid differs");

  \\ The reported multiples are distinct values in the ORIGINAL integral row
  \\ image R. Their quotient costs fit even the winning residual's own cap.
  my(hq=(E+(m*E+eps)^2)^-1+w,z=row*win[1],rq=z~*hq*z,hqi=denominator(hq)*hq);
  require(setsearch(signed_columns(eps,E),z) && abs(matdet(eps))==4^A,"unexpected winning residual norm");
  default(realbitprecision,2*entry_bits(hqi)+256);
  my(qred=qflllgram(hqi),zshort=qred[,1],unitcost=zshort~*hq*zshort);
  my(count=sqrtint(floor(rq/unitcost)));
  require(abs(matdet(qred))==1 && count^2*unitcost<=rq && (count+1)^2*unitcost>rq,"bad residual lower bound");
  my(cpower=(k+4)+(4*logint(n,2)-8)*A);
  require(c==1/(s0*2^cpower),"unexpected exact energy increment");
  print("n=",n," k=",k," A=",A," blind_slope=",out[1][1]," minimum=",s0," + 1/(",s0,"*2^",cpower,")");
  print("  full_dimension=",2*n," full_ball=",#full," signed_minimizers=",#win,
        " winning_residual_norm=4^",A);
  print("  positive_multiples_of_one_original_residual=",count," (at least 2^",logint(count,2),")");
};

proper_subfield()={
  my(n=8,d=4,m=96,k=8,s0=1+m^2,E=matid(n),S=signed_shift(n),T=S^(n/d));
  my(e=(E+T+T^2-T^3)/2,F=m*E+e,V=2,A=k+10+n*(1+logint(32*s0*V-1,2)));
  require(e*(E-T)==-T^3,"incorrect lower-field ideal multiplier");
  my(eps=(2*E-S-S~)^A,weight=(4*E+S+S~)/4,c=(16/n^2)^(2*A)/(2^(k+6)*s0));
  my(row=matconcat([F+eps,-E]),H=matid(2*n)+row~*(c*weight*eps^-2)*row,Q=denominator(H)*H);
  require(denominator(2*row)==1 && qfsign(H-(1+2^-k)*matid(2*n))==[2,2*n-2],"invalid proper-subfield target");
  default(realbitprecision,2*entry_bits(Q)+256);
  my(out=subfield_line_solver(H,d),U=out[2],win=out[3]);
  require(out[1]==[m+1/2,1/2,1/2,-1/2]~ && U<2*out[4],"wrong recovered lower-field direction");
  my(full=Set(ball(H,U)),red=qflllgram(Q),res=qfminim(red~*Q*red,,,2));
  require(full==Set(concat([vector(2*n)~],win)) && signed_columns(red,res[3])==win,"proper-subfield full searches disagree");
  my(cp=valuation(denominator(c)/s0,2),base=floor(U),incr=(U-base)/c);
  require(#win==16 && out[4]==18435 && base==18435 && incr==2 && row*win[1]!=0*eps[,1],"proper-subfield shell data");
  print("n=8 lower_degree=4 blind_slope=",Vec(out[1])," base_minimum=",out[4],
    " physical_minimum=",base," + ",incr,"/(",s0,"*2^",cp,")");
  print("  full_dimension=",2*n," full_ball=",#full," signed_minimizers=",#win,
    " pure_source_ideal=(1-eta)O, true_residual_nonzero=",row*win[1]!=0*eps[,1]);
};

run(4,8,8);
run(16,4,8);
proper_subfield();
