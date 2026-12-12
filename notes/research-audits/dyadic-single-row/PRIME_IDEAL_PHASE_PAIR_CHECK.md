# An 801-bit split prime with two shortest scalar orbits

Alexander Kolpakov

In $R=\mathbb Z[X]/(X^{64}+1)$ with the coefficient metric, put $f=1-X+X^3$. The prime ideal $I=(p,X-\omega)=cR$ below has squared minimum **66,089,977**. Its 256 shortest vectors form the two signed rotation orbits of $cf$ and $c\bar f$. The reflection interchanging them in $I$ sends $z$ to $(c/\bar c)\bar z$. The ratio of representatives from different orbits generates the full degree-64 field, including after independent rotations. [Seed metric certificate](../../FULL_DEGREE_PHASE_PAIR.md)

The [bounded search](../../../code/research-audits/dyadic-single-row/check_prime_phase_pair.py) used a rounded Fourier square root at scale 1024, seed 20261208, eight signed unit perturbations per trial and a parity correction. The fixed limits were 3072 candidates and 40 seconds. Candidate 69 passed. The single run took 0.59 seconds. Floating point chose the search center. All tests on this candidate used integer or finite-field arithmetic.

The following independent PARI/GP verification uses the candidate directly.

```gp
v=[6941,1776,610,-1527,-1581,-1552,-252,79,401,128,42,4,116,114,22,18,27,39,25,8,5,7,10,4,0,-1,1,2,0,-2,-1,0,0,0,1,0,0,-2,-1,1,0,-5,-10,-7,-5,-9,-25,-39,-27,-19,-22,-114,-116,-4,-42,-128,-401,-80,253,1553,1581,1527,-610,-1776];
p=7848984478161790760419895953162433209077855384035922484228181153619366614671612416928831603353705290196392235700747478152895830938752475421419291624033001922528843270728034487439587966144584666803307064217910196372894011220890933588302828289;
w=2078550808476640261752766923432660720286123054685698611082191212786842015707635182335151413922496186209611396920053894433677205194294376146396339132542822870071081364755460210824935423288212481525375489811581640524718719796577601188945002312;
n=64; T=x^n+1; z=Mod(x,T); c=Polrev(v); h=lift(subst(c,x,z)*subst(c,x,1/z));
lags=[67,34,9,-26,-33,-30,-8,4,12,8,4]; g=lift(lags[1]+sum(j=1,10,lags[j+1]*(z^j+z^-j)));
if(!isprime(p) || logint(p,2)!=800 || abs(polresultant(T,c))!=p,error("prime norm"));
if(Mod(w,p)^64!=-1 || subst(c,x,Mod(w,p))!=0,error("evaluation"));
gg=gcd(Mod(1,p)*c,Mod(1,p)*T); if(gg/pollead(gg)!=Mod(1,p)*x-Mod(w,p),error("prime ideal"));
if(sum(j=0,63,abs(polcoef(h-1024^2*g,j)))!=250977,error("Gram bound"));
f=1-z+z^3; u=lift(Mod(c,T)*f); if(sum(j=0,63,polcoef(u,j)^2)!=66089977,error("grade"));
```

The root has order 128 since $\omega^{64}=-1\bmod p$. Evaluation is onto $\mathbb F_p$. Its kernel contains $cR$, and both have index $p$. Write $G$ for the seed Gram, $M_c$ for multiplication by $c$, and $S=1024$. The seed certificate gives $G\succeq(51/4)I$. The computed coefficient one-norm of $c\bar c-S^2g$ bounds the operator norm of $M_c^\mathsf{T}M_c-S^2G$, since every signed shift has operator norm one. From $4\cdot50\cdot250977<51S^2$, the new Gram lies strictly between $(49/50)S^2G$ and $(51/50)S^2G$. Every nonzero word outside the two seed orbits has seed grade at least 66, hence new integer grade at least 67,821,896. The two orbits have equal grade by commutativity of $f\bar f$.

A fixed-modulus scalar graph realizes the two shortest scalar orbits for every dyadic degree at least 64. Its full ordinary isometry group is dihedral. [Fixed-modulus graph proof](DYADIC_GRAPH_PHASE_PAIR.md)
