# Binary midpoint cuts and short native donor sums

For the native coefficient lattice, a tested donor can either recover an original shortest word by one division or exclude an entire affine class of physical parities at a trial first-shell energy. The excluded classes for all signed rotations fit one binary trie. On the degree-32 fixture, two strictly longer input donors give a word of energy 190 by division by \(1-X^3\). All plain signed donor pairs stop at 199. [Exact replay](../code/experiments/native_cube_midpoint_pivot.py) · [Independent certificate through 189](AFFINE_CHART_RENEWAL.md#a-strict-comparison-at-degree-32)

## Recovering the word or cutting a parity class

Let \(P=\{f\in R:f(\omega)=0\bmod p\}\), \(R=\mathbb Z[X]/(X^n+1)\), \(p\) odd. Let \(q\) be coefficient energy and \(f\) any shortest native word of energy \(B\). If \(g\in P\) and \(f\equiv g\bmod2R\), then \((f\pm g)/2\in P\). If \(g\ne\pm f\), both are nonzero, so their mean squared energy gives
\[
 (B+q(g))/4\ge B.
\]
Thus a same-parity native \(g\) of energy strictly below \(3B\) equals \(f\) or \(-f\).

Take a signed monomial \(H=X^r\ne\pm1\) and any native donor \(y\). On the physical parity class
\[
           (1-H) f\equiv y\pmod{2R}
\]
both \(Hf+y\) and \(Hf-y\) have the parity of \(f\). If neither \(y/(1-H)\) nor \(y/(1+H)\), up to sign, recovers \(f\), both repaired words have squared energy at least \(3B\). Hence
\[
               2|\langle Hf,y\rangle|\le q(y)-2B .
\]
When \(q(y)<2B\), testing and rejecting the two quotients excludes the entire class at first-shell grade \(B\). At equality it gives an exact linear equation on \(f\) within that class. If the magnitude profile is supplied its parity is already known, before choosing any signs. One failed divisor can therefore exclude the entire signed cube. More generally the conclusion applies at a proposed first-shell grade, and lower-grade emptiness must be certified separately.

If a parity \(c=f\bmod2\) is supplied, the target \(P\cap((1-H)c+2R)\) is guaranteed to contain an element through energy \(2B\). The two possible donors \((1-H)f,(1+H)f\) have total squared energy \(4B\). Among actual elements through \(2B\), distinct antipodal pairs must lie on orthogonal lines: both half-sums and half-differences of their representatives are nonzero native words. This forces both squared lengths to equal \(2B\) and their inner product to vanish. Thus the target has at most \(2n\) entries, and its complete list recovers \(f\). The small cardinality alone does not price this original-dimensional affine enumeration.

## Counting failed divisions on an entire switch cube

In \(R/2R=\mathbb F_2[\pi]/(\pi^n)\), \(\pi=1+X\). For \(0<r<2n,\ r\ne n\), \(1-X^r=\pi^g u_r\), \(g=\gcd(n,r)\), with \(u_r\) a unit. A failed nonempty class is one prescribed low-\((n-g)\)-bit prefix in the \(\pi\)-basis. It accounts for \(2^g\) physical parity patterns exactly. Across every tested numerator and exponent, two such prefixes are either nested or disjoint. Keeping only the minimal prefixes in a trie counts their union without enumerating all \(2^n\) parity patterns.

For an input affine cube \(f=b+V\epsilon,\ \epsilon\in\{0,1\}^s\), each low parity digit is affine over \(\mathbb F_2\) in the switch bits. Therefore the number of choices in each minimal prefix, also after pinning some actual switches, follows by one binary linear solve. Subtracting these counts from the raw cube count gives the exact surviving multiplicity; conditional counts allow successive sampling of its actual switch words. The cost is polynomial in the trie size, number of switches and \(n\). If every cube corner has the prescribed grade, it is preserved by this restriction. The native syndrome still needs to be verified on survivors. The fraction of false corners removed is an input quantity.

There is a counting limit on support coverage by failures alone. The kernel of \(1-X^r\bmod2\) consists of length-\(n\) words constant on the \(g\) cycles of the shift by \(r\), each of length \(L=n/g\). In an affine coset, the two choices on cycle \(j\) have Hamming weights \(a_j\) and \(L-a_j\). For \(0<x<1\), convexity gives \(x^{a_j}+x^{L-a_j}\le1+x^L\). At \(0<c<1/2\), take \(x^L=c/(1-c)\). The number of physical masks of weight at most \(cn\) in any one such failed class is at most
\[
             x^{-cn}(1+x^L)^g=2^{gH_2(c)}\le2^{(n/2)H_2(c)}
\]
where \(H_2\) is binary entropy. For fixed \(c\), the physical shell of masks of weight \(\lfloor cn\rfloor\) has \(2^{nH_2(c)-O(\log n)}\) members. A quasipolynomial pool of failed binomial tests can therefore rule out only an exponentially small fraction of that shell. A successful division that produces a minimum still ends the search, and an already restricted switch cube can have much smaller parity rank.

## What uniformly inexpensive linear midpoint lifts can express

Now suppose the input supplies nonzero magnitudes \(d_j\) on original sites \(l_j\) of a shortest word. Write \(D_j=d_j X^{l_j}\), \(D=\max_j d_j\), \(B=\sum_j d_j^2\). The following gives a complete structural restriction on a particular binary recovery method. Choose nonzero \(h\bmod p\) and actual integral columns \(u_j\) with
\[
 u_j(\omega)=hD_j(\omega),\qquad \sum_j u_j\equiv\sum_j D_j\bmod2R .
\]
At every true signing \(z\), the lifted word \(U(z)=\sum_j z_j u_j\) is native and has the physical parity of \(f(z)=\sum_j z_j D_j\). If \(\max_{z\in\{\pm1\}^s}q(U(z))<3B\), each winning sign vector satisfies \(U(z)=\pm f(z)\), by the midpoint inequality. The following acquisition statement uses this *whole-cube* cost condition.

Averaging over independent uniform signs gives \(\sum_j q(u_j)<3B\). For some anchor \(i\), \(q(u_i)<3d_i^2\). Set \(a=d_i,\ H=X^{-l_i}u_i,\ k=q(H)<3a^2\) and
\[
                   g_j=a u_j-d_j X^{l_j}H\in P .
\]
Assume the switch residues are nonzero, so \(k\ge1\). For an exceptional \(g_j\ne0\), \(\|a u_j\|\ge\sqrt B-d_j\sqrt k\). If \(B\ge 4D^2 k\), the right hand side is nonnegative, and adding the ordinary and exceptional column energies gives
\[
             3a^2 B>kB+e(B-2D\sqrt{kB}),
       \qquad e=\#\{j:g_j\ne0\}.
\]
In particular if \(B\ge48D^4\), then \(e<6D^2\). For all-unit magnitudes \(a=1,\ k\le2\). At \(B\ge36\), a monomial \(H\) permits at most two exceptions, and a two-term \(H\) permits at most one. In every case a winning sign vector satisfies
\[
                    (H\mp a)f=-\sum_{g_j\ne0} z_j g_j .
\]
All denominator polynomials of that bounded energy can be enumerated without knowing the winning corner. With a supplied or computed pool covering the exceptional native vectors, enumerate their bounded signed sums and exact quotients by each nonzero \(H\mp a\), then verify integrality, energy and the original syndrome. For \(D=\operatorname{polylog}n\) and a quasipolynomial pool this costs quasipolynomial time. At \(B<48D^4\), direct coefficient enumeration through \(B\) already has that cost. When \(H=\pm a\) the branch with zero denominator only gives a sign equation on the exceptions. The argument does not supply the required donor pool, and a bound only on selected cube corners need not imply the same averaging estimate.

## Degree 32 at a 96-bit prime

The experiment reads \(n=32,\ p=79228162514264337593544297601,\ \omega=10036722331269305444635444603\) and uses the 32 rows of ordinary \(\delta=.99\) native LLL. It takes the least row energy 199 as its cap. The fixed numerator menu comprises every row and \(a_i+X^h a_j\) for \(i\le j,\ 0\le h<64\). This gives 33,824 records, including repeated values and zero. Their only nonzero signed-rotation orbit through the cap has energy 199.

For each numerator the replay tests exact division by \(1-X^r\), \(1\le r\le n\). These cover all signs and reciprocal exponents up to a signed output rotation. For \(r\ne n\), twice the inverse is \(\sum_{k<n/\gcd(n,r)}X^{rk}\); for \(r=n\) the divisor is 2. There are 1,082,368 divisions, of which 364,108 are integral including 1,024 zero trials. Every retained quotient is multiplied back and checked at the original prime. Exactly one new signed-rotation orbit appears through the input cap, of energy 190. Its first recorded witness obeys
\[
                   (1-X^3)f=a_2+X^{55}a_{24}
\]
with zero-based donor indices, energies 263 and 241, and numerator energy 358. The pre-existing independent search excludes all energies through 189. The divisor and both rows were found without the original signs, magnitudes, or minimum. The fixture was selected because ordinary signed pairs had a documented miss; the search does not assert that a uniformly cheap whole-cube template exists for this mixed profile.

At the recovered grade, 3,238 nonzero numerator records have energy strictly below 380. After successful divisions are set aside, 34,648 nonempty failed constraints remain before saturation by signed rotations. The disjoint trie has 576 prefixes of length 24, 13,568 of length 28, 101,888 of length 30 and 377,536 of length 31. These exclude exactly **1,527,168 of \(2^{32}\)** original physical parity patterns, and none of the found minimum's rotations lie in the union. This is a measured partial cut; it does not certify the lower bound for this instance or all-input coverage.
