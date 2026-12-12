\\ Run from the repository root with gp -q experiments/last_bit_equality.gp.
\\ All ball searches below start from the full ordinary eight-dimensional Gram.
read("experiments/exact_gram_ball.gp");
assertok(b,msg)=if(!b,error(msg));
gaussblock(z)=[real(z),-imag(z);imag(z),real(z)];
ordinary(A)=matconcat([gaussblock(A[1,1]), gaussblock(A[1,2]);gaussblock(A[2,1]),gaussblock(A[2,2])]);
paround(x,b)=b+2*floor((x-b)/2+1/2);
rounded(z,b)=paround(real(z),b)+I*paround(imag(z),0);
graph(H,M)=matconcat([matid(4),matrix(4,4);H,M*matid(4)]);
normsq(z)=z~*z;
sourceMin=5;
\\ The odd ideal (1+2i)Z[i] has squared minimum five and index five.
checkthreshold(u,lower,iscontrol)={
  my(s=32*(u+1)+1,t=sqrtint(s^2*u)\2+1,B=4*t^2,C=4,a=1);
  assertok(s^2*u < 4*t^2 && 4*t^2 < s^2*(u+1),"threshold interval");
  if(!iscontrol,assertok(((lower==0 && u==1) || (lower<sourceMin && u<=2*lower)) && t^2<s^2*sourceMin,"previous NO required"));
  while(a<16*C*(B+2),a*=2);
  my(K=1+a^2,delta=2*a*C+C^2,T0=K*(B+1/2),D=5*s^2*(2*t)^2,Q=2);
  while(Q^2<=4*D*(1+a+C)^2*T0,Q*=2);
  assertok(delta*(B+2)<K/4,"grade gap");
  \\ A unimodular row mixture preserves the exact two membership checks and
  \\ gives true off-diagonal entries to the common rounding-error graph.
  my(mix=[1,I;1,1+I],U=mix*[1/(s*(1+2*I)),0;0,1/(2*t)]);
  assertok(matdet(mix)==1 && matdet(ordinary([s*(1+2*I),0;0,2*t]))==D,"unimodular mix");
  my(Hk=a*matid(2)+matrix(2,2,i,j,rounded(Q*U[i,j],i==j)));
  my(H=ordinary(Hk),E=ordinary(Hk-a*matid(2)-Q*U),Q0=Q/2);
  assertok((H-matid(4))%2==matrix(4,4),"wrong public parity");
  my(coarse=graph(H,Q0),fine=graph(H,Q),G0=coarse~*coarse,G1=fine~*fine);
  my(ords=vector(4,k,if(k==1,1,if(k==2,I,if(k==3,-1,-I)))));
  my(pred=vector(4,k,my(x=[0,0,real(t*ords[k]),imag(t*ords[k])]~);concat(x,(a*matid(4)+E)*x)));
  my(old=normsq(pred[1]),xs=ball(G0,old),hit=Set(vector(#xs,j,coarse*xs[j])));
  my(oldmin=vecmin(select(x->x>0,vector(#xs,j,normsq(coarse*xs[j])))));
  if(iscontrol,
    assertok(oldmin<old,"control unexpectedly passed");
    print("invalid-prior control U=",u," supplied-old=",old," actual-old=",oldmin," oracle calls=0");return());
  assertok(#hit==5 && hit==Set(concat([vector(8)~],pred)),"coarse shell mismatch");
  my(ys=ball(G1,4*old),grades=select(x->x>0,vector(#ys,j,normsq(fine*ys[j]))));
  my(nu=vecmin(grades),shorter=nu<4*old);
  assertok(sum(j=1,#pred,denominator(fine^(-1)*(2*pred[j]))!=1)==0,"doubled lift missing");
  assertok(shorter==(sourceMin<=u),"equality bit mismatch");
  print("U=",u," s=",s," t=",t," Qbits=",logint(Q,2)+1," coarse=",old," fine=",nu," through-4old=",#ys," strict-bit=",shorter);
};
for(i=1,4,checkthreshold(2^(i-1),if(i==1,0,2^(i-2)),0));
checkthreshold(6,4,0);
checkthreshold(5,4,0);
checkthreshold(32,4,1);
quit;
