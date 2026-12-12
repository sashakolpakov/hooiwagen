# Bounded, finite-temperature moments suffice for exact primitive recovery

This is a uniform recovery theorem for arbitrary integral bases and nonfree
modules. It turns inverse-polynomial-accuracy normalized expectations into
exact primitive vectors. The integer frame is already constructible in the
stated quantum bound. The occupied-coset, normalized-expectation factory is
still missing; this note does not assume that its cost follows from recovery.

## The lattice whose global shell is needed

Use the [promised primitive problem](PRIMITIVE_COSET.md):
\[
K=(1-J)L,\quad C_0=\delta+K\ne K,\quad
\lambda_1(K)^2>B\ge1,\quad D=rn.
\]
Put \(M=K+\mathbb Z\delta=K\sqcup C_0\). It is an integral
\(R_n\)-module of the same field rank: \(J\delta-\delta\in K\) and
\(2\delta\in K\). An integer basis matrix \(T\) for \(M\subseteq L\)
is computed by HNF. Its Gram and action are \(T^TGT\) and \(T^{-1}JT\).
No free module presentation is required.

On a YES input, the global squared minimum \(\mu\) of \(M\) satisfies
\[
B/2<\mu=\min_{v\in C_0}q_G(v)\le B.                 \tag{1}
\]
The lower bound follows from the existing quarter-turn kernel argument and
holds as \(\lambda_1(M)^2>B/2\) on NO inputs too. Global minima of the
original \(L\), without restricting to \(M\), cannot be substituted.

Set \(I=J^{n/2}\) and \(\Delta_M=(1+I)M\). We have \(\Delta_M\subseteq K\).
By the [Gaussian-coset theorem](GAUSSIAN_COSET_MOMENTS.md), any occupied
global-minimum coset \(c+\Delta_M\) has shell
\[
\mathcal S=\{\pm v_1,\ldots,\pm v_d\},\qquad
\langle v_i,v_j\rangle_G=0\ (i\ne j),\qquad
N=|\mathcal S|=2d\le2D.                              \tag{2}
\]
This entire coset lies in \(C_0\). Locating an occupied coset is an access
requirement, rather than a consequence of (2).

## A certified integer frame controls precision

The [orbit-frame construction](GAUSSIAN_ORBIT_FRAME.md) supplies an integer
matrix \(U\), of full column rank and \(mn\) rows, with exact certificates
\[
\frac{H}{100B}G\preceq U^TU\preceq\frac HB G,
\quad H=mn a^2,\quad a=2^{30}(D+1)^8,
\quad m=O(r+\log(D+2)).                              \tag{3}
\]
Its bounded-error construction has quasipolynomial quantum cost at fixed
ring rank, with polynomial coefficient bit lengths. The primitive promise
needed by that construction is the original one, on both YES and NO inputs.
It is not necessary to assume a new kernel promise on \((1-J)M\).

In the basis of \(M\), use \(U_M=UT\); (3) transports with the same
\(H,B\). Below, write \(U,G,J\) for the transported frame, metric and
scalar action. Let
\[
F=(U^TU)^{-1}U^T,\qquad FU=I.
\]
On the shell, \(Uv\) is integral and \(\|Uv\|^2\le H\). Although
\(F\) may have very large entries, its exact rational bit length is
polynomial in the input length.

There is also a direct vector-rounding consequence. If a rational target
\(\widehat v\) obeys
\[
q_G(\widehat v-v)<B/(16H),
\]
then every coordinate of \(U\widehat v\) is within \(1/4\) of the integer
\(Uv\). Round these coordinates and apply \(F\) to obtain \(v\) exactly.
No image-generation theorem or generic BDD oracle is needed for this
alternative to the already available published decoding reduction.

## Rational reconstruction before changing coordinates

For \(k=2,4\), define the uniform normalized image moments
\[
T_k[i_1,\ldots,i_k]
=\frac1N\sum_{v\in\mathcal S}\prod_{j=1}^k(Uv)_{i_j}. \tag{4}
\]
Every entry has reduced denominator at most \(N\le2D\), and absolute
value at most \(H^{k/2}\). Distinct rationals with denominators at most
\(2D\) are separated by at least \(1/(4D^2)\). Therefore
\[
|t-T_k[i_1,\ldots,i_k]|<\frac1{16D^2}                 \tag{5}
\]
determines the entry uniquely. Enumerate denominators \(1\le q\le2D\),
round \(qt\) to its nearest integer numerator, and retain the fraction if
it lies in the certified error interval. Reduced duplicates give the single
true value. There is no search through large numerators.

Apply \(F\) on every tensor index only AFTER exact reconstruction.
This yields exact uniform moments of the original vectors. Large coordinate
condition numbers then affect bit lengths, rather than required oracle
accuracy. The exact frame decomposition in the preceding note recovers all
of \(\mathcal S\) in polynomial bit time. Equivalently, decompose in the
image with metric \(F^TGF\), then apply \(F\) to each recovered vector.
The latter metric is singular off the image; no ambient positive-definite
claim is required.

In particular, normalized degree-\(k\) products divided by \(H^{k/2}\)
need only additive accuracy
\[
\varepsilon=\frac1{16D^2H^2}.                         \tag{6}
\]
There are \(O((mn)^4)\) entries. Both the query count and inverse accuracy
are polynomial in dimension at fixed ring rank.

This statement requires normalized UNIFORM shell moments. The earlier exact
moment theorem also cancels an unknown common rational scale, but an
exponentially small unnormalized estimate still needs relative accuracy.
Bounded-denominator reconstruction does not supply that normalization.

## Physical tensor accuracy has only polynomial loss

Let \(z=G^{1/2}v/\sqrt B\), so \(\|z\|\le1\). Each row of
\(\sqrt B\,UG^{-1/2}\) has norm at most \(\sqrt H\). An error \(e\)
in the injective multilinear norm of the physical degree-\(k\) moment gives
entrywise image error at most \(H^{k/2}e\). Thus physical accuracy (6)
also suffices; Frobenius-norm accuracy is a stronger sufficient condition.

Because (1) holds on YES inputs, the physical second-moment operator norm
is at least \(1/(2D)\), and the fourth-moment flattening norm is at least
\(1/(4D)\). Absolute and relative physical accuracy therefore differ only
by polynomial factors. These are specified physical norms, not unqualified
entrywise accuracy in a skew input basis.

## A finite temperature and bounded observables suffice

No exact projection onto the lowest shell is necessary. All energies in
\(c+\Delta_M\) are congruent modulo two. Its nonminimum energies have
the form \(\mu+2j\), \(j\ge1\). Since
\(\lambda_1(\Delta_M)^2=2\mu\), packing disjoint balls gives
\[
\#\{x\in c+\Delta_M:q_G(x)\le\mu+2j\}
\le(1+\sqrt{2+4j/\mu})^D\le4^{Dj}.                   \tag{7}
\]
Here \(\mu\ge1\), and \(1+\sqrt{2+4j}\le2j+2\le4^j\).

For the NORMALIZED Gibbs law \(P_\beta(x)\propto e^{-\beta q_G(x)}\)
on this occupied coset, (7) implies
\[
\operatorname{TV}(P_\beta,\operatorname{Unif}(\mathcal S))
\le\rho,\qquad \rho=4^D e^{-2\beta}<1.                \tag{8}
\]
Indeed, divide nonminimum mass by \(N e^{-\beta\mu}\), bound the ratio
by \(\rho/(1-\rho)\), and normalize. Conditional on the minimum shell
the law is exactly uniform.

Put \(A=(4H)^2\), and choose
\[
\eta=\frac1{256D^2A},\qquad
\beta=2D+\left\lceil\log_2(2/\eta)\right\rceil.       \tag{9}
\]
Then (8) is at most \(\eta\), uniformly in coefficient height and the
unknown numerical value of \(\mu\). Query the bounded observables
\[
f_k(x)=\mathbf1_{q_G(x)\le4B}
       \frac{\prod_{j=1}^k(Ux)_{i_j}}{(4H)^{k/2}},
\qquad k=2,4.                                        \tag{10}
\]
They lie in \([-1,1]\). Their values on the minimum shell are the desired
products. Suppose a mechanism has law \(\widetilde P\) with
\(\operatorname{TV}(\widetilde P,P_\beta)\le\eta\), and estimates each
NORMALIZED expectation \(\mathbb E_{\widetilde P}f_k\) to error at most
\(\eta\). Two distribution errors and the expectation error sum to at most
\(5\eta\). Rescaling to (4) gives error at most
\[
5A\eta=\frac5{256D^2}<\frac1{16D^2},                 \tag{11}
\]
so rational reconstruction and exact recovery apply. No fourth-moment tail
bound is imposed on an approximate law: clipping is what makes total
variation sufficient.

The observables have a finite polynomial-bit implementation. If
\(q_G(x)\le4B\), integrality gives \(\det G\ge1\), hence
\(\|x\|^2\le4B\operatorname{tr}(G)^{D-1}\). Coordinates outside this
polynomial-bit range can be assigned observable value zero immediately.
The parameter \(\beta\) is \(O(D+\log D)\) at fixed ring rank; its
choice uses neither \(\mu\) nor a partition function.

## Implementation, Lean, and the remaining operation

The [implementation](../code/experiments/integer_moment_recovery.py) reconstructs
the rational image moments, performs exact characteristic-polynomial
Sturm isolation and nullspace calculations, and verifies recovered integer
vectors, energies, supplied Gaussian coset, and every image moment. It uses
SymPy 1.14.0 for [exact polynomial arithmetic](https://docs.sympy.org/latest/modules/polys/reference.html)
and [matrix algebra](https://docs.sympy.org/latest/modules/matrices/matrices.html).
Fresh random contractions are the default; seeded randomness is explicit
replay mode. Trials are capped, so invalid or empty data yield failure.
The nonzero eigenvalues are isolated by rational Sturm bisection, tested
as positive integer squares and divided out. Each negative remainder is
normalized by positive content removal; signs are preserved and primitive
subresultant determinant bounds control coefficient bit lengths. There is no numerical scan
up to a large eigenvalue or generic factorization subroutine with an
unaccounted worst-case cost.

The [replay](../code/experiments/integer_moment_recovery.json) includes rectangular
frames, a 1302-bit Gram matrix, a 300-digit noncanonical basis shear,
above-threshold/empty/wrong-coset data, and a finite-window thermal check.
The last check supplies its small example's weights explicitly; it is not a
partition-function or sampling algorithm for unknown inputs.

[IntegerMomentRecovery.lean](../formalization/IntegerMomentRecovery.lean) proves the
bounded-denominator separation and unique reconstruction of actual finite
integer-feature averages, including degree-two/four coordinate moments at
the radius (5). Its [focused audit](../formalization/check_integer_moment_recovery.json)
uses only standard axioms. The frame construction, packing bound, thermal
estimate, tensor decomposition and expectation factory are not additional
Lean claims in that file.

For primitive decision, a future factory must have fixed quasipolynomial
cost on every promised input and, on YES inputs, supply a correctly
occupied coset and sufficiently accurate normalized expectations with
nonnegligible success. On arbitrary failed output, capped reconstruction
and exact original-basis membership/energy checks can only accept an actual
point in \(C_0\) of energy at most \(B\). Empty or invalid moments alone
are not a NO certificate without that factory's completeness guarantee.
In particular, map a recovered coordinate vector back by \(T\) and test
\(x-\delta\in K\) explicitly. This check also protects calls made outside
the primitive promise; Gaussian-coset membership alone is not substituted
for membership in the requested original primitive class.

This note removes precision and exact-shell requirements from recovery.
It does not locate an occupied coset, generate the centered normalized Gibbs
law, or evaluate its normalized expectations. Conditioning a globally
accurate sampler on a rare class still requires an explicit conditional
error and total cost analysis. That normalized, occupied-coset operation
remains the unresolved uniform step.
