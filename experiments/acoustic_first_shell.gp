\\ Exact ordinary Gram checks; gp -q -f -s 256M experiments/acoustic_first_shell.gp
read("experiments/exact_gram_ball.gp");
ck(a,msg)=if(!a,error(msg));
test(n,A,truth,peak)={
  my(B=2^n,J=matid(n));J=matconcat([J[,2..n],-J[,1]]);
  my(G=A*matid(n)-B*(J+J~),U=qflllgram(G),Q=U~*G*U,k);
  my(inc=vecmin(vector(n,j,Q[j,j]),&k),v=U[,k]);
  my(binary=2*B-(2*B-A)*(n-1));
  ck(v~*G*v==inc && inc<binary,"explicit nonbinary incumbent");
  if(!truth,
    print("n=",n," incumbent=",inc," peak=",vecmax(abs(v)), " (no exhaustive claim)");
    return());
  my(points=ball(Q,inc),minimizers=0,small=inc,normx=0);
  for(i=1,#points,
    my(z=points[i]);if(z==0*z,next);
    my(price=z~*Q*z);
    if(price<small,small=price));
  for(i=1,#points,
    my(z=points[i]);if(z~*Q*z!=small,next);
    minimizers++;
    ck(vecmax(abs(U*z))==peak,"peak coordinate");
    my(nw=abs(polresultant(Polrev(Vec(U*z)),x^n+1)));
    if(normx,ck(nw==normx,"field norm on shell"),normx=nw));
  ck(small==truth && minimizers==2*n,"complete first shell");
  my(ratio=sqrtnint((10^6*small)^n\matdet(G),n));
  print("n=",n," minimum=",small," peak=",peak," shell=",minimizers,
        " abs_N(x)=",normx," floor(1e6*mu/g)=",ratio);
};
\\ A values independently certified by the radical intervals in the Python replay.
test(8,475,167,3);
test(16,128555,56502,6);
test(32,8548571711,3493181114,736);
test(64,36849048325201583677,0,0);
