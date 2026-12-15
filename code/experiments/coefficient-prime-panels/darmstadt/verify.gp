\\ Caller supplies pp, aa, the official prime and residue root, and bound.
\\ All ideal operations below refer to the full ring of integers of F.
if(type(after_norm)!="t_INT",after_norm=0);
setrand(1);
f=minpoly(Mod('y-1/'y,polcyclo(128,'y)),'x);
b=bnfinit(f,1);
h=21121; ell=5406977;
if(!isprime(h)||!isprime(ell)||(ell-1)%(128*h)!=0,error("auxiliary primes"));
if(b.cyc!=[h]||b.index!=1||b.sign!=[0,16],error("BNF or integral model"));
g=b.gen[1]; gid=matid(32);
rr=znprimroot(ell)^((ell-1)/128);tmod=rr-1/rr;
if(subst(f,'x,tmod)!=0,error("auxiliary degree-one place"));
vmod(el,j)=subst(lift(nfbasistoalg(b,el)),'x,j);
quotmod(el)=vmod(el,tmod)/vmod(el,-tmod);
redcert(I)={my(r=idealred(b,[I,1]));if(idealmul(b,r[1],r[2])!=I,error("reduction identity"));r;};
prodred(A,B)={my(r=redcert(idealmul(b,A,B)));r[1];};
principalcert(I)={my(z=bnfisprincipal(b,I,3));if(z[1]!=[0]~||idealhnf(b,z[2])!=I,error("principal identity"));z[2];};

\\ Inductively g^j=(t)J; keep t/conj(t) modulo the auxiliary place.
J=gid; T=Mod(1,ell);
{for(i=1,#binary(h),
  z=redcert(idealmul(b,J,J));J=z[1];T=T^2*quotmod(z[2]);
  if(binary(h)[i],z=redcert(idealmul(b,J,g));J=z[1];T*=quotmod(z[2]));
);}
z=principalcert(J);test=lift((T*quotmod(z))^((ell-1)/h));
if(test==0||test==1,error("failed non-power test"));
print("ORDER ",h," ",ell," ",test);

\\ Small representatives of g^j for class-label *proposals*. Their
\\ compositional identities and every final principal generator are checked.
step=146; baby=vector(step);giant=vector(h\step+1);baby[1]=gid; giant[1]=gid;
for(i=2,step,baby[i]=prodred(baby[i-1],g));
bigstep=prodred(baby[step],g);
for(i=2,#giant,giant[i]=prodred(giant[i-1],bigstep));
verifiedclass(I)={my(c=lift(Mod(bnfisprincipal(b,I,0)[1],h)),e=(-c)%h,A=I,K);
  K=idealmul(b,idealmul(b,A,baby[e%step+1]),giant[e\step+1]);
  principalcert(K);c;
};

sig=Mod(x^5+5*x^3+5*x,b.pol);gg=nfgaloisapply(b,sig,g);mult=verifiedclass(idealhnf(b,gg));
if(znorder(Mod(mult,h))!=32,error("Galois action"));
jj=idealhnf(b,pp,Mod(x-lift(Mod(aa,pp)^4-Mod(aa,pp)^(-4)),b.pol));if(idealnorm(b,jj)!=pp,error("target contraction"));
target=verifiedclass(jj);orbit=Set(vector(32,i,lift(-Mod(target,h)*Mod(mult,h)^i)));
print("TARGET ",target," ",mult);
\\ The certified order-17 table in the second CM subfield is independent.
b16=bnfinit(minpoly(Mod('y-1/'y,polcyclo(64,'y)),'x),1);
if(b16.index!=1||b16.cyc!=[17]||bnfcertify(b16)!=1,error("degree-16 certificate"));
sig16=Mod(x^5+5*x^3+5*x,b16.pol);
mult16=bnfisprincipal(b16,nfgaloisapply(b16,sig16,b16.gen[1]),0)[1]%17;
if(znorder(Mod(mult16,17))!=16,error("degree-16 Galois action"));
target16=bnfisprincipal(b16,idealhnf(b16,pp,Mod(x-lift(Mod(aa,pp)^8-Mod(aa,pp)^(-8)),b16.pol)),0)[1]%17;
print("SECOND ",target16," ",mult16);

\\ Prior degree-16 certificate already excludes norms of dyadic cofactors.
\\ Here this follows directly as well since the top dyadic ideal is principal.
if(bound>=7681^2,error("allow composite odd cofactors before increasing bound"));
ls=List();
forstep(i=1,bound,512,if(isprime(i),listput(ls,[i,1,i])));
forprime(p=3,sqrtint(bound),fk=znorder(Mod(p,512));if(fk>1&&p^fk<=bound,listput(ls,[p^fk,fk,p])));
cases=vecsort(Vec(ls),1);cnt=0;firstpass=0;
{for(i=1,#cases,
  Q=cases[i][1]; fk=cases[i][2]; p=cases[i][3];
  if(Q<=after_norm,next);
  if(fk==1,
    rt=znprimroot(p)^((p-1)/128); M=idealhnf(b,p,Mod(x-lift(rt-1/rt),b.pol));fd=1,
    M=idealprimedec(b,p)[1];fd=M.f;M=idealhnf(b,M));
  if(idealnorm(b,M)!=p^fd||fk%fd,error("residue degree"));
  c=verifiedclass(M);cnt++;yes=setsearch(orbit,(c*(fk/fd))%h)>0;
  if(yes&&fk==1,
    rt16=rt^2; M16=idealhnf(b16,p,Mod(x-lift(rt16-1/rt16),b16.pol));c16=bnfisprincipal(b16,M16,0)[1]%17;
    n32=0;n16=0;nboth=0;winner=List();
    for(e=0,127,for(j=0,1,
      hit32=Mod(target+(-1)^j*c*lift(Mod(mult,h)^(-e)),h)==0;
      hit16=Mod(target16+(-1)^j*c16*lift(Mod(mult16,17)^(-e)),17)==0;
      n32+=hit32;n16+=hit16;nboth+=hit32&&hit16;
      if(hit32&&hit16,listput(winner,lift(Mod((-1)^j,512)*Mod(5,512)^e)))));
    print("JOIN ",Q," ",c16," ",n32," ",n16," ",nboth," ",Vec(winner));
    if(nboth,toproot=znprimroot(p)^((p-1)/512);
      if(toproot^4!=rt,error("inconsistent top root"));print("ROOT ",Q," ",lift(toproot)));
    yes=nboth>0);
  print("ROW ",Q," ",p," ",fk," ",fd," ",c," ",yes);
  if(yes,firstpass=Q;break);
);}
print("DONE ",cnt," ",firstpass);
