\\ Run with gp -fq experiments/combined_galois_windows.gp
\\ The three supplied vectors are a constructed fixture. Selection uses
\\ only their coefficients and the original prime/root/degree below.
n = 32; p = 5953; nativeRoot = 2840;
field = y^n+1; z = Mod(y,field); nf = nfinit(field);
source2 = [-5953,0,4,0,-1,0,0,4,0,-1,0,0,0,0,0,0,0,0,4,0,-1,4,0,-1,0,0,0,0,0,0,0,0];
source3 = [-5897,-28,65551,-65544,32772,-16385,8192,61440,-63488,31744,-15872,7936,-3968,1984,-992,496,-248,124,65473,-65504,32752,49160,-57348,28673,-14336,7168,-3584,1792,-896,448,-224,112];
sources = [Mod(p,field),Mod(Polrev(source2,y),field),Mod(Polrev(source3,y),field)];
guides = List(sources);
for(i=1,#sources,for(j=i+1,#sources,listput(guides,sources[i]+sources[j])));
rotateField(v,j) = subst(lift(v),y,z^lift(Mod(5,2*n)^j));
top(v) = v/rotateField(v,8);
lower(v) = (v*rotateField(v,8))/(rotateField(v,1)*rotateField(v,9));
coords(v) = vector(n,j,polcoef(lift(v),j-1))~;
binaryMinimum(basis) = {
  my(u=basis[,1],v=basis[,2]);
  while(1,
    if(u~*u>v~*v,my(tmp=u);u=v;v=tmp);
    if(2*abs(u~*v)<=u~*u,return(u));
    v-=round((u~*v)/(u~*u))*u;
  );
};
nativeBasis = matid(n); nativeBasis[1,1] = p;
for(j=2,n,nativeBasis[1,j] = -lift(Mod(nativeRoot,p)^(j-1)));
if(abs(matdet(nativeBasis))!=p,error("incorrect native index"));
best = oo; winner = []; pair = []; priced = 0; pairCosts=matrix(#guides,#guides,i,j,oo);
{
for(a=1,#guides,for(b=1,#guides,
  \\ Test the trivial pair of unit signatures. The general theorem prices
  \\ more signatures; this fixture only exercises combination and lifting.
  my(first=top(guides[a]), square=first/rotateField(first,1)*lower(guides[b]));
  my(roots=nfroots(nf,x^2-square));
  for(j=1,#roots,
    my(w=roots[j], linear=matrix(n,n), v);
    for(k=1,n,
      v=Mod(Polrev(Vec(nativeBasis[,k]),y),field);
      linear[,k]=coords(v-w*rotateField(v,1));
    );
    my(kernel=matkerint(denominator(linear)*linear));
    if(matsize(kernel)[2]==0,next);
    my(basis=nativeBasis*kernel);
    if(matsize(basis)[2]!=2,error("incorrect Gaussian dimension"));
    my(word=binaryMinimum(basis));
    if(subst(Polrev(Vec(word),y),y,Mod(nativeRoot,p))!=0,error("bad lift"));
    priced++;
    my(cost=word~*word);
    pairCosts[a,b]=min(pairCosts[a,b],cost);
    if(cost<best,best=cost;winner=word;pair=[a,b]);
  );
));
}
if(best!=4 || pair!=[4,5],error("joint search missed"));
f = Mod(Polrev(Vec(winner),y),field);
print("best energy ",best,", guide pair ",pair,", Gaussian lines priced ",priced);
print("word ",lift(f),", norm ",abs(norm(f)));
print("energies using the two selected sums ",vecextract(pairCosts,[4,5],[4,5]));

\\ Reconstruct the odd cofactor from the two separate divisor projections.
\\ Obtain every prime and place from the supplied guides. The output word
\\ is used only for the independent equality check after reconstruction.
splitExponents(v,ell,roots) = {
  my(raw=vector(#roots,j,valuation(subst(lift(v),y,roots[j]),ell)));
  if(vecsum(raw)!=valuation(abs(norm(v)),ell),error("insufficient local precision"));
  if(ell==p,for(j=1,#roots,if(lift(roots[j])%p==nativeRoot,raw[j]--)));
  return(raw);
};
firstGuide=guides[pair[1]]; secondGuide=guides[pair[2]];
oddSupport = setminus(setunion(Vec(factor(abs(norm(firstGuide)))[,1]),Vec(factor(abs(norm(secondGuide)))[,1])),[2]);
oddPanel=List();
{
for(k=1,#oddSupport,
  my(ell=oddSupport[k], prec=2+max(valuation(abs(norm(firstGuide)),ell),valuation(abs(norm(secondGuide)),ell)));
  my(roots=polrootspadic(field,ell,prec), places=vector(#roots,j,lift(roots[j])%ell));
  if(#roots!=n,error("fixture expects complete splitting"));
  my(a=splitExponents(firstGuide,ell,roots), b=splitExponents(secondGuide,ell,roots));
  my(seen=vector(n), tagged=vector(n));
  for(j=1,n,if(!seen[j],
    my(orb=vector(n/2), cur=j);
    for(i=1,#orb,
      orb[i]=cur; seen[cur]=1;
      my(nextRoot=lift(Mod(places[cur],ell)^5));
      cur=select(idx->places[idx]==nextRoot,vector(n,idx,idx))[1];
    );
    if(cur!=j || #Set(orb)!=#orb,error("incorrect orbit"));
    my(vals=vector(#orb,i,
        (a[orb[i]]-a[orb[(i-1+n/4)%#orb+1]] + b[orb[i]]+b[orb[(i-1+n/4)%#orb+1]])/2));
    my(lo=vecmin(vals));
    for(i=1,#orb,tagged[orb[i]]=vals[i]-lo);
  ));
  for(j=1,n,if(tagged[j],listput(oddPanel,[ell,places[j],tagged[j]])));
  if(tagged!=splitExponents(f,ell,roots),error("reconstruction mismatch"));
);
}
print("combined odd cofactor (prime, root, valuation) ",Vec(oddPanel));

\\ Check the optimum independently. Every word with energy 1..3 has
\\ distinct signed unit positions. Accumulating ordered signed supports
\\ with each site used once covers all such words.
power = vector(n,j,lift(Mod(nativeRoot,p)^(j-1)));
examined=0;
checksupport(start,left,res) = {
  if(left==0,examined++; if(res%p==0,error("shorter word")); return());
  for(j=start,n-left+1,forstep(digitSign=-1,1,2,
    checksupport(j+1,left-1,res+digitSign*power[j])));
};
for(e=1,3,checksupport(1,e,0));
if(examined!=41728,error("incomplete shell check"));
print("lower-shell words excluded ",examined);

\\ Verify the constructed source and the two failures on the true value.
expected=z^2+z^7+z^18+z^21; t=2-z;
if(firstGuide!=expected*t*rotateField(t,8),error("first guide"));
factor2=t^2; for(j=1,7,factor2*=rotateField(t,j)*rotateField(t,j+8));
if(secondGuide!=expected*factor2,error("second guide"));
if(abs(norm(expected))!=4*193*p,error("wrong cofactor norm"));
if(top(expected/firstGuide)!=1 || lower(expected/secondGuide)!=1,error("signatures"));
\\ Each mismatched signature has a nonintegral valuation: checking both
\\ unit and inverse integrality suffices here since O_K=Z[z].
isunit(v) = denominator(coords(v))==1 && denominator(coords(1/v))==1;
if(isunit(lower(expected/firstGuide)) || isunit(top(expected/secondGuide)),error("single guide unexpectedly sufficed"));
if(vecmin(vector(#sources,j,lift(Mod(abs(norm(sources[j])),193))))==0,error("prime already in an input norm"));
print("both single-guide unit tests fail; complementary tests pass");
