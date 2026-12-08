\\ From the repository root: gp -q experiments/last_bit_gap_guard.gp .
\\ Each graph ball is independently enumerated in all 12 integer coordinates.
read("experiments/exact_gram_ball.gp");
ck(test,message)=if(!test,error(message));
block3(A)=matrix(6,6,i,j,my(z=A[(i+1)\2,(j+1)\2]);if(i%2==j%2,real(z),if(i%2,-imag(z),imag(z))));
pround(x,b)=b+2*floor((x-b)/2+1/2);
cround(z,b)=pround(real(z),b)+I*pround(imag(z),0);
graph3(H,M)=matconcat([matid(6),matrix(6,6);H,M*matid(6)]);
sq(x)=x~*x;
axis(val,track,turn,E,a)={
  my(x=vector(6,i,if(i==2*track-1,real(val*turn),if(i==2*track,imag(val*turn),0)))~);
  concat(x,(a*matid(6)+E)*x)
};
replay(w)={
  my(eta=1/8,c=1+2*eta,mu=5,u=w,margin=min(1/4,eta*w/16));
  my(s=ceil(1024*(u+2)/eta));if(s%2==0,s++);
  my(t=sqrtint(floor(s^2*(u+margin)/c)),h=sqrtint(floor(t^2*(1+5*eta/2))));
  if(h^2<t^2*(1+5*eta/2),h++);if(h%2==0,h++);
  ck(w<=mu && u==w+floor(eta*w/16),"invalid lower bound or trial");
  ck(t^2<=s^2*(u+margin)/c && (t+1)^2>s^2*(u+margin)/c,"floor failed");
  ck(h^2>=t^2*(1+5*eta/2) && (h-2)^2<t^2*(1+5*eta/2),"first eligible odd h");
  my(B=4*t^2,C=6,a=1);
  while(a<16*C*(B+2),a*=2);
  my(K=1+a^2,Delta=2*a*C+C^2,T0=K*(B+1/2),idx=5*s^2*(2*t)^2*h^2,Q=2);
  while(Q^2<=4*idx*(1+a+C)^2*T0,Q*=2);
  ck(Delta*(B+2)<K/4,"grade separation");
  my(native=matdiagonal([s*(1+2*I),2*t,h]));
  my(mix=[1,I,0;1,1+I,0;0,0,1]*[1,0,0;0,1,I;0,0,1]*[1,0,0;0,1,0;1,0,1]);
  ck(matdet(mix)==1 && matdet(block3(native))==idx,"membership row mixture");
  my(ucheck=mix*native^(-1),hk=a*matid(3)+matrix(3,3,i,j,cround(Q*ucheck[i,j],i==j)));
  my(H=block3(hk),E=block3(hk-a*matid(3)-Q*ucheck));
  ck(sum(i=1,6,sum(j=1,6,if((i+1)\2!=(j+1)\2,E[i,j]^2,0)))>0,"expected coupled rounding error");
  ck((H-matid(6))%2==matrix(6,6),"identity parity");
  my(coarse=graph3(H,Q/2),fine=graph3(H,Q),G0=coarse~*coarse,G1=fine~*fine);
  my(units=[1,I,-1,-I],pred=vector(4,k,axis(t,2,units[k],E,a)));
  my(upper=vector(4,k,axis(h,3,units[k],E,a)),b=sq(pred[1]),inc=sq(upper[1]));
  my(zero=vector(12)~,xs=ball(G0,floor((1+eta)*b)));
  ck(Set(vector(#xs,j,coarse*xs[j]))==Set(concat([zero],pred)),"full closed predecessor ball");
  ck(c*b<inc && inc<(1+3*eta)*b,"fine incumbent gap");
  my(ys=ball(G1,inc),fpoints=Set(vector(#ys,j,fine*ys[j])));
  ck(#setminus(Set(upper),fpoints)==0,"supplied fine orbit missing from actual full ball");
  my(finegrades=select(x->x>0,vector(#ys,j,sq(fine*ys[j]))),opt=vecmin(finegrades));
  my(bit=(opt<=c*b),npositive=sum(j=1,#finegrades,finegrades[j]<=c*b));
  ck(bit==(mu<=u),"bit does not decide native threshold");
  print("W=",w," U=",u," s=",s," t=",t," h=",h," Qbits=",logint(Q,2)+1," old-b=",b," fine-inc=",inc," fine-min=",opt," closed-old=",#xs," fine-through-inc=",#ys," positive-through-cb=",npositive," bit=",bit);
};
replay(4);
replay(5);
quit;
