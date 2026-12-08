\\ gp -q -f experiments/bounded_profile_ascent.gp
n=4;
J=matrix(n,n,i,j,if(i==j+1,1,if(i==1&&j==n,-1,0)));
A=matid(n)-J;
G=A~*A;
s=n*(n+1)/2;
U=8;
D0=2*s*U^2+1;
rows=List();
for(i=1,n,listput(rows,matid(n)[i,]));
for(i=1,n,for(j=i+1,n,listput(rows,matid(n)[i,]+matid(n)[j,])));
forms=vector(s,i,sum(j=0,n-1,(rows[i]*A*J^j)~*(rows[i]*A*J^j)));
mu=qfminim(G,,0)[2];
if(mu!=2,error("original minimum"));
\\ Each row has orbit energy <=4*q(x)=8 on the first shell, by the
\\ operator norm of 1 +/- J^k in the coefficient norm.
qn=0;
largest=0;
support(w)={my(Q=D0*G-sum(i=1,s,w[i]*forms[i]),e); if(qfsign(Q)[1]!=n,error("lost positivity")); e=qfminim(Q,,0)[2]; qn++; largest=max(largest,e); return(D0*mu-e)};
pot(w)=2*support(w)-w*w~;
walk()={
 my(w=vector(s,i,0),p=pot(w),cand,pc,steps=0,changed);
 while(1,
   changed=0;
   for(i=1,s,
     forstep(d=-1,1,2,
       if(w[i]+d<0||w[i]+d>U,next);
       cand=w; cand[i]+=d; pc=pot(cand);
       if(pc>p,w=cand;p=pc;steps++;changed=1;break)
     );
     if(changed,break)
   );
   if(!changed,break);
   if(steps>s*U^2,error("ascent bound"))
 );
 return([w,steps,p])
};
out=walk();
w=out[1];
\\ The independent check uses the complete original shell only afterwards.
shell=qfminim(G)[3];
prof(x)=vector(s,i,x~*forms[i]*x);
profiles=Set(vector(matsize(shell)[2],j,prof(shell[,j])));
H=vecmax(vector(#profiles,j,w*profiles[j]~));
active=select(x->w*x~==H,profiles);
if(#profiles<2||#active!=1||active[1]!=w,error("wrong recovered profile"));
Qfinal=D0*G-sum(i=1,s,w[i]*forms[i]);
shortest=qfminim(Qfinal);
if(shortest[2]!=D0*mu-H,error("wrong exposed value"));
for(j=1,matsize(shortest[3])[2],if(prof(shortest[3][,j])!=w||shortest[3][,j]~*G*shortest[3][,j]!=mu,error("incorrect witness")));
print("source signed minima=",2*matsize(shell)[2],", initial profiles=",#profiles,", ascent steps=",out[2],", exact support queries=",qn,", largest query minimum=",largest,", selected signed minima=",shortest[1],", recovered profile=",w);
