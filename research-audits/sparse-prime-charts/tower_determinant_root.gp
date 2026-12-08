\\ Check the class root used by the small-rank transfer, in a nonprincipal class.
\\ The proposed GP generators are certified by exact ideal equalities.
default(parisizemax, 512M);
require(ok,msg)=if(!ok,error(msg));
n=32; q=2*n; d=n/2;
gpoly=sum(i=0,d-1,(q-2*lift(Mod(5,q)^i))*x^i);
hm=q*polresultant(x^d-1,gpoly)/(2*q)^d;
require(hm==17,"relative class number");
field=bnfinit(y^n+1,1);
z=Mod(y,y^n+1);
bar(a)=subst(lift(a),y,1/z);
p0=idealadd(field,193,y-94);
p1=idealadd(field,193,y-154);
unitclass=idealdiv(field,p0,p1);
pr=bnfisprincipal(field,idealpow(field,p0,hm),1);
require(pr[1]==0*pr[1],"proposed order multiple");
gen=nfbasistoalg(field,pr[2]);
require(idealhnf(field,gen)==idealpow(field,p0,hm),"generator certificate");
phase=gen/bar(gen);
require(phase*bar(phase)==1,"Hermitian generator");
require(idealhnf(field,phase)==idealpow(field,unitclass,hm),"unitary relation");
scramble=2+z;
for(i=1,4, \
  r=2^i; k=lift(Mod(1/r,hm)); \
  line=idealmul(field,idealhnf(field,scramble),idealpow(field,unitclass,r)); \
  transport=scramble^k*phase^((r*k-1)/hm); \
  require(idealdiv(field,idealpow(field,line,k),idealhnf(field,transport))==unitclass,"recovered ideal"); \
  require(transport*bar(transport)==(scramble*bar(scramble))^k,"recovered metric"); \
  print("ring rank ",r,", exponent ",k,", ideal and metric identities passed") \
);
quit;
