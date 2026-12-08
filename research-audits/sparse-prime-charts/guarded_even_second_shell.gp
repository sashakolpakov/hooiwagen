\\ Exact lower ideals and finite certificate for the guarded even neighbor.
\\ Run gp -fq research-audits/sparse-prime-charts/guarded_even_second_shell.gp
fiberbasis(d,p,v)={
  my(vinv=1/v, B=matid(d));
  B[1,1]=p; B[2,2]=p;
  for(j=3,d,
    my(s=(-v^(j-1)+vinv^(j-1))/(v-vinv));
    B[2,j]=lift(s); B[1,j]=lift(-v^(j-1)-v*s)
  );
  for(j=1,d,
    if(sum(i=1,d,B[i,j]*v^(i-1))!=0 || sum(i=1,d,B[i,j]*vinv^(i-1))!=0,
      error("lower check failed"))
  );
  if(matdet(B)!=p^2,error("wrong lower index")); B
};
shell(H)={
  my(T=H*qflll(H), G=T~*T, r=qfminim(G,,10000));
  if(2*matsize(r[3])[2]!=r[1],error("incomplete shell"));
  for(j=1,matsize(r[3])[2],if(norml2(T*r[3][,j])!=r[2],error("bad witness")));
  [r[2],r[1]]
};
{
 my(n=131072,d=32,p=786433,e=n/d);
 if(!isprime(p) || (p-1)%(2*n)!=0,error("bad split prime"));
 my(v=Mod(znprimroot(p),p)^((p-1)/(2*d)),H=fiberbasis(d,p,v),Z=matid(d));
 if(v^d!=-1,error("bad root"));
 for(i=1,d-1,Z[i+1,i]=-1); Z[1,d]=1;
 my(S=shell(H),Spar=shell(Z*H),E=S[1],k=n\(16*logint(2*p-1,2)));
 if(S!=[13,128] || Spar!=[14,64],error("unexpected shortest shells"));
 if((8*E)^8*p >= (e/2)^8 || 8*E>=n || 32*E+k+2>e,error("guard size"));
 if(p^(2*k)>=2^n,error("reference budget"));
 print("n=",n,", p=",p,", d=",d,", e=",e,", lower root=",lift(v));
 print("lower [energy,signed count]=",S,", even lower=",Spar,", independent switches=",k);
 print("rank-one child minimum=",E,", signed count=",e*S[2]);
 print("even rank-two parent minimum=",Spar[1],", signed count=",2*e*Spar[2]);
 print("all lower minimizers and exact upper-level guard inequalities passed")
}
