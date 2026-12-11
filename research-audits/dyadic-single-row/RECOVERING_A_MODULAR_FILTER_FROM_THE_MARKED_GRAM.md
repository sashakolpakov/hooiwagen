# Recovering a modular filter from the marked Gram

Let \(L\) be a canonical unitary ideal of \(K=\mathbb Q(X)\), where \(X\) has dyadic order \(2n\), supplied by its ordinary Gram matrix and the action \(J=X\). Grades are \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\). Given one written word \(u\in L\), the algorithm derives a bank of polynomials from the marked Gram and tests one residue per polynomial. It returns a shortest original word if a filter satisfying the conditions below passes the chosen divisor budget \(S\). First fix a power of two \(m\ge8\), given in binary, with \(m^2\ge n\). The algorithm can also find a sufficient modulus from the pointed input alone.

Suppose that for some shortest \(z\), integer \(a\), and unknown primitive integral polynomial \(c=\sum_{k=0}^d c_k X^k\), with \(c_0c_d\ne0\) and \(c(1)\) odd,
\[
                  u\equiv J^a c(J)z\pmod{mL}.                    \tag{1}
\]
Suppose there is a standard subfield \(F=\mathbb Q(Y)\), \(Y=X^e\), of degree \(b=n/e\ge2\) and relative degree \(e\ge2\), such that
\[
 d<e,\qquad z\bar z\bmod mO_K\in O_F/mO_F,\qquad
 m>4 A_0^2,\qquad A_0=\sum_{k=0}^d c_k^2 .                      \tag{2}
\]
The subfield, shift, support width, polynomial coefficients, and minimum are unknown. An unknown Laurent monomial or sign can be absorbed into \(z\) without changing its grade or Hermitian value. The lower-subring condition is with respect to the natural injection into \(O_K/mO_K\). It only concerns the residue. The assumptions allow arbitrary additions of \(mL\) to \(u\) and marked isometric transport of the pointed input.

## Reading the autocorrelations

Compute \(h=u\bar u\) in the power basis. Its coefficient at \(X^i\) is the given pairing \(\langle u,J^i u\rangle\) for \(0\le i<n\). Try every proper standard cut with \(b\ge2\). Write \(h\bmod m=\sum_{\ell=0}^{e-1}X^\ell g_\ell\), grouping coefficients by their exponent modulo \(e\).

Put \(A_i=\sum_k c_{k+i}c_k\), treating missing coefficients as zero. In particular \(A_i=0\) for \(i>d\). On a true cut write \(y\in O_F/mO_F\) for the reduction of \(z\bar z\). The equality \(L\bar L=O_K\) and (1) give \(h\equiv c(X)c(X^{-1})y\bmod mO_K\). Sorting the positive and negative lags yields
\[
 g_0=A_0 y,\qquad
 g_\ell=(A_\ell+Y^{-1}A_{e-\ell})y\quad(1\le\ell<e).             \tag{3}
\]
In particular \(A_0\equiv c(1)\equiv1\bmod2\). At the unique dyadic place, \(\pi=1-X\) has \(v_\pi(2)=n\), and \(L\bar L=O_K\) implies \(v_\pi(L)=0\). A shortest \(z\) cannot be divisible in \(L\) by \(1+i\), since division halves the grade. This Gaussian element has dyadic valuation \(n/2\) and is a unit elsewhere. Thus \(v_\pi(z\bar z)<n\), and \(g_0\) has at least one odd ordinary coefficient. Check that condition and discard a failing cut.

For each \(\ell>0\), solve \(g_0R_\ell=g_\ell\bmod mO_F\) by integer Smith or Hermite arithmetic. Discard inconsistencies. All solutions have the same reduction modulo \(m/2\). Indeed any lift of \(g_0\) has valuation strictly below \(v_{1-Y}(2)=b\). Hence \(g_0w\in mO_F\) implies \(w\in(m/2)O_F\) by dyadic valuation, with no requirement at other primes. On a true cut this determines
\[
 R_\ell\equiv A_\ell/A_0+Y^{-1}A_{e-\ell}/A_0
                    \pmod{(m/2)O_F}.                              \tag{4}
\]
Since \(Y^{-1}=-Y^{b-1}\) and \(b\ge2\), the two rational residues are distinguished by separate ordinary coordinates. Keep the constants, check the negatives of the last coefficients against the complementary indices, and check that all intervening coefficients vanish modulo \(m/2\). This includes the overlapping lag \(\ell=e/2\).

Set \(N=m/2\) and \(T=\lfloor\sqrt{(N-1)/2}\rfloor\). Use Euclidean rational reconstruction on each constant residue, verifying a reduced fraction \(p/t\) with \(|p|\le T\), \(1\le t\le T\), \(t\) odd and the given congruence. Two such answers have cross product of absolute value at most \(2T^2<N\), which proves uniqueness. Discard failures. Conditions (2) give \(A_0\le T\), and Cauchy gives \(|A_\ell|\le A_0\), so the actual reduced ratios are recovered.

## Factoring and testing one physical residue

Write \(r_0=1\) and \(r_i\) for the recovered ratios. Let \(d'\) be the largest nonzero index, including zero. Clear denominators in
\[
          X^{d'}\left(1+\sum_{i=1}^{d'}r_i(X^i+X^{-i})\right)     \tag{5}
\]
and remove the integer content with positive central coefficient. On a true cut \(A_d=c_dc_0\ne0\), so \(d'=d\). The result is exactly \(c(X)X^dc(X^{-1})\) by Gauss's lemma, since both factors are primitive. The constant case gives the polynomial one.

Factor (5) over the rationals by polynomial-bit-time univariate factorization, retaining primitive integral irreducible factors. The product of one plus their multiplicities bounds the number of divisors up to sign and is at most \(2^{2d'}\). Fix a budget \(S\) per cut and skip one whose computed product exceeds \(S\). Enumerate the remaining divisors of degree \(d'\) up to sign. Check the reciprocal product against (5), the endpoints, and the parity at one. For a passing \(f\), solve
\[
                        f(J)v\equiv u\pmod{mL}.
\]
The solution residue is unique: modulo two \(X^n+1=(X+1)^n\) and \(f(1)\) is odd, so \(f\) is a unit in the marked coefficient ring, lifting to every power of two. The linear systems use the given lattice basis.

Use the integral radius-one decoder on \(L\) at the single center \(-v/m\). For each returned \(w\) form \(x=mw+v\) in original coordinates, retaining nonzero words of grade at most \(n\). The unimodular minimum is at most \(n\). On a covered cut one tried residue is \(J^az\bmod mL\), up to sign, hence that shortest word is in the closed ball since \(m^2\ge n\). Return the cheapest verified word across trials or report an empty list. Successful congruence and factor checks alone give no optimality claim outside the coverage condition. [Cyclic residues on the original Gram](FILTERED_CYCLIC_RESIDUES_AT_A_LINEAR_FIRST_MINIMUM.md) · [Integral preprocessing and closed unit ball](SHORTEST_WORDS_FROM_A_MOD_FOUR_TANGENT_SHELL_COUNT.md)

There are at most \(\log_2 n\) cuts and \(S\log_2 n\) named decoding calls. Compute short-dual advice once by the published Las Vegas preprocessing. Request omission probability at most \(\epsilon/(1+S\log_2 n)\) per decoder. Including discarded cuts, polynomial factorizations, modular inversions, false residues and output checks, the bounded-error expected quantum cost is
\[
 (1+S)\exp(O(\log^2(2n)))\operatorname{poly}
        (\beta,\log m,\log(2+S),\log(1/\epsilon)),
\]
with \(\beta\) bounding the written input length. There is no scan of the numerical modulus. For a declared width bound \(d\le C\log^2(2n)\) one may use \(S=2^{2\lceil C\log^2(2n)\rceil}\). A larger width with a smaller measured divisor product is also allowed. The pointed input and (1) remain substantive: coverage from normals selected on an arbitrary unpointed ideal is open.

The modulus itself need not be supplied. Try the dyadic moduli in the indicated range through \(M_*=8\max(n,1,q(u)^2)\). This takes \(O(\log(2+M_*))\) trials, with the total failure allowance divided among them. Suppose (1) and (2) hold at a larger \(m\). Every power coefficient of \(z\bar z\) is a pairing of two shortest words and has absolute value at most \(E=q(z)\le n\). Since \(m>2n\), the lower residue condition forces \(z\bar z\in F\) exactly. The relative trace and \(d<e\) now give \(q(c(J)z)=A_0 E\). If \(u-J^ac(J)z\ne0\), its membership in \(mL\) gives \(m\sqrt E\le\sqrt{q(u)}+\sqrt{A_0 E}\). But \(m>4A_0^2\) implies \(\sqrt{A_0}<m/2\), contradicting \(m>M_*\). In the remaining exact case \(A_0=q(u)/E\le q(u)\). The least dyadic \(m'\ge\max(8,\sqrt n)\) with \(m'>4A_0^2\) is at most \(M_*\); the same word and polynomial pass at \(m'\). All trials therefore retain the polynomial input-height exponent. The search may also be applied to a finite set of normals derived from the written basis, with a multiplicative cost equal to its size and coverage if any one normal satisfies the condition.

## A noisy nonprincipal example

Take the degree-64 canonical ideal \(A=P/\bar P\), \(P=(10369,Y-4379)\), of first grade four. The integer \(z=1+Y+Y^3+Y^{29}\) vanishes at \(4379\bmod10369\), belongs to \(A\) and has grade four. Its extension to \(L=AO_K\) of degree 256, \(Y=X^4\), is still shortest by the orthogonal packet decomposition. Take \(m=1024\), \(c(X)=1+2X+3X^2+X^3\), and the normal \(u=c(X)z+m\cdot10369 X^{37}\). The noise belongs to \(mL\). Here \(g_0\) is a nonunit at two: the polynomial defining \(z\) has a simple root at one modulo two, so \(z\bar z\) has dyadic valuation two in \(F\). The recovered ratios are \(11/15,1/3,1/15\). The irreducible cubic \(c\) and its reciprocal give the two degree-three divisor trials. Exact field division of \(u\) by \(c(X)\) does not give a member of \(L\): its norm exceeds one and is coprime to \(2\cdot10369\), so the noise is a unit at every prime dividing \(c(X)\). [Verified degree-64 first shell](A_PRESCRIBED_DYADIC_SHELL_ON_EVERY_CANONICAL_UNITARY_IDEAL.md)

This PARI/GP replay solves the modular systems in the full example. The three lag rows give \((1,69,239,11/15)\), \((2,171,171,1/3)\), and \((3,239,69,1/15)\). The final checks give \((1,1,1,1)\).

~~~gp
m=1024; e=4; b=64; n=e*b; p=10369;
x0=Mod('x,'x^n+1); y0=Mod('y,'y^b+1);
c(t)=1+2*t+3*t^2+t^3;
z(t)=1+t^e+t^(3*e)+t^(29*e);
u(t)=c(t)*z(t)+m*p*t^37;
h=lift(u(x0)*u(1/x0));
v=vector(e,j,Mod(Polrev(vector(b,i,polcoef(h,e*(i-1)+j-1)),'y),'y^b+1));
G=matrix(b,b,i,j,polcoef(lift(v[1]*y0^(j-1)),i-1));
for(l=1,3,r=matsolvemod(G,m,Col(vector(b,i,polcoef(lift(v[1+l]),i-1))));print([l,r[1]%512,(-r[b])%512,bestappr(Mod(r[1],512),15)]))
err=lift(u(x0)/c(x0)-z(x0));
print([polisirreducible(c('x)),gcd(norm(c(x0)),2*p),norm(c(x0))>1,vector(n,i,Mod(polcoef(err,i-1),m))==vector(n)])
~~~
