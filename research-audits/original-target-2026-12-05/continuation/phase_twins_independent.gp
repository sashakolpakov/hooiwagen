default(realprecision,160);
n=16; pol=x^n+1; z=Mod(x,pol); f=1-z+z^6; fb=1-z^-1+z^-6; beta=1+97^2/(f*fb);
ct(v)=polcoef(lift(v),0);
coord(v)=vector(n,k,polcoef(lift(v),k-1));
G=matrix(n,n,i,j,ct(beta*z^(i-j)));
if(G!=G~,error("asymmetric"));
if(denominator(G)!=1,error("nonintegral Gram"));
if(norm(f)!=97,error("wrong norm"));
ref=Set(concat(vector(2*n,j,coord(f*z^(j-1))),vector(2*n,j,coord(fb*z^(j-1)))));
U=qflllgram(G); if(abs(matdet(U))!=1,error("not unimodular"));
A=U~*G*U; res=qfminim(A,9412,10000,0); sol=U*res[3];
got=Set(concat(vector(matsize(sol)[2],j,Vec(sol[,j])),vector(matsize(sol)[2],j,Vec(-sol[,j]))));
if(got!=ref,error("shell differs from 2 orbits"));
if(res[1]!=64 || res[2]!=9412 || #ref!=64,error("bad numbers"));
if(qfminim(A,9411,1,0)[1]!=0,error("extra vector below"));
print("Gram integral and symmetric; diagonal=",G[1,1],"; norm(f)=",norm(f),"; mu=",res[2],"; signed_count=",res[1],"; supplied_orbit_union=",#ref,"; det(G)%97=",matdet(G)%97,"; mu%97=",res[2]%97,"; complete equality=",got==ref,"; free R coordinates identity index=1");
quit
