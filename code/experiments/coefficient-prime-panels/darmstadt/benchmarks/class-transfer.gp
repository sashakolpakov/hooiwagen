b16=bnfinit(minpoly(Mod('y-1/'y,polcyclo(64,'y)),'x),1);
if(b16.index!=1||b16.cyc!=[17]||bnfcertify(b16)!=1,error("F16 structure"));
c16cert(I)={my(c=lift(Mod(bnfisprincipal(b16,I,0)[1],17)),K=idealmul(b16,I,idealpow(b16,b16.gen[1],-c)),z=bnfisprincipal(b16,K,3));if(z[1]!=[0]~||idealhnf(b16,z[2])!=idealhnf(b16,K),error("F16 principal identity"));c;};
sig16=Mod(x^5+5*x^3+5*x,b16.pol);
mult16=c16cert(idealhnf(b16,nfgaloisapply(b16,sig16,b16.gen[1])));
if(znorder(Mod(mult16,17))!=16,error("F16 action order"));
if(verifiedclass(idealhnf(b,nfgaloisapply(b,Mod(-x,b.pol),g)))!=h-1,error("conjugate F32 action"));
if(c16cert(idealhnf(b16,nfgaloisapply(b16,Mod(-x,b16.pol),b16.gen[1])))!=16,error("conjugate F16 action"));
print("ACTIONS ",mult," ",mult16);
place(B,pp,w)={my(v=lift(w-w^(-1)));if(subst(B.pol,x,Mod(v,pp))!=0,error("field polynomial"));my(J=idealhnf(B,pp,Mod(x-v,B.pol)));if(idealnorm(B,J)!=pp,error("ideal norm"));J;};
P=INPUT_MODULUS;r=Mod(INPUT_ROOT,P);

t32=verifiedclass(place(b,P,r^8));t16=c16cert(place(b16,P,r^16));print("TARGET ",t32," ",t16);
pp=4816897;dd=1024;

if(!isprime(pp)||(pp-1)%dd,error("split prime"));
z=znprimroot(pp)^((pp-1)/dd);if(znorder(z)!=dd,error("order of top root"));
w32=z^(dd/128);w16=z^(dd/64);if(w32^2!=w16,error("coherent roots"));
c32=verifiedclass(place(b,pp,w32));c16=c16cert(place(b16,pp,w16));
c32five=verifiedclass(place(b,pp,w32^5));c16five=c16cert(place(b16,pp,w16^5));
if((c32five*mult-c32)%h||(c16five*mult16-c16)%17,error("inverse Galois convention"));
print("BASE ",pp," ",dd," ",lift(z)," ",c32," ",c16," ",c32five," ",c16five);
pp=7745537;dd=1024;

if(!isprime(pp)||(pp-1)%dd,error("split prime"));
z=znprimroot(pp)^((pp-1)/dd);if(znorder(z)!=dd,error("order of top root"));
w32=z^(dd/128);w16=z^(dd/64);if(w32^2!=w16,error("coherent roots"));
c32=verifiedclass(place(b,pp,w32));c16=c16cert(place(b16,pp,w16));
c32five=verifiedclass(place(b,pp,w32^5));c16five=c16cert(place(b16,pp,w16^5));
if((c32five*mult-c32)%h||(c16five*mult16-c16)%17,error("inverse Galois convention"));
print("BASE ",pp," ",dd," ",lift(z)," ",c32," ",c16," ",c32five," ",c16five);
print("DONE");
