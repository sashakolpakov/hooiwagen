This is an arithmetic proof attempt for the primitive decoder in
[PRIMITIVE_COSET.md](PRIMITIVE_COSET.md). It supplies a general correlation
sparsity theorem and an explicit rank-one reconstruction procedure. Its
current cost bound is not quasipolynomial for the full input class.
The target remains arbitrary fixed ring rank and growing field degree and
energy bound. No new Lean formalization is asserted here.

The newer [polarization decoder](POLARIZATION_DECODING.md) replaces the
energy-dependent candidate enumeration below in a computable bounded-slack
regime, and reconstructs candidates at every fixed rank by integral
norm-one search. Its explicit parameter restriction remains essential.

A direct Fourier list for the field square now reconstructs all bounded-energy vectors on every free rank-one input. Its running time is singly exponential in the squared energy budget times a squared logarithm of the degree. On most ideal classes the energy itself grows at least linearly in the degree under every integral invariant metric. [Square reconstruction](FOURIER_SQUARE_RECOVERY.md) · [Ideal-class bound](IDEAL_CLASS_MINIMUM.md)

Put \(n=2^k\ge2\), \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb Q(\zeta_{2n})\),
and \(\pi=1-\zeta_{2n}\). Let \(L\) have an integral positive invariant metric
and let \(J\) denote its scalar action. For any nonzero \(v\in L\), define

\[
m=q(v),\qquad f_v(a)=\langle v,J^av\rangle,\quad a\in C_{2n}.
\tag{1}
\]

**A sparsity theorem for every energy.** There is an absolute constant \(C\)
such that, in every module rank,

\[
\sum_{a=0}^{2n-1}|f_v(a)|
\le F(m),\qquad F(m)=\exp\!\exp(Cm^4).
\tag{2}
\]

This is independent of the conductor. Its dependence on the numerical
energy is essential to the current proof; it is not a bound in
\(\operatorname{bits}(m)\).

To prove (2), \(f_v\) is integer-valued and positive definite on the cyclic
group: its translation matrix is the Gram matrix of the vectors \(J^av\).
With the normalized Fourier transform, all Fourier coefficients are
nonnegative, and consequently

\[
\|f_v\|_{A(C_{2n})}=\sum_\chi\widehat f_v(\chi)=f_v(0)=m.
\tag{3}
\]

Theorem 1.3 of
[Green--Sanders, A quantitative version of the idempotent theorem](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n3-p09.pdf)
therefore gives \(f_v=\sum_{\ell=1}^{M}\epsilon_\ell1_{a_\ell+H_\ell}\),
with \(M\le F(m)\) and \(\epsilon_\ell\in\{-1,1\}\).
Now \(f_v(a+n)=-f_v(a)\). Apply the antisymmetrizer
\(\mathcal A=(1-\tau_n)/2\) to this decomposition.
Every nontrivial subgroup of \(C_{2n}\) contains its unique order-two
element \(n\); its coset indicator is therefore killed by \(\mathcal A\).
For a singleton,

\[
\mathcal A1_{\{a\}}=\frac12(1_{\{a\}}-1_{\{a+n\}}),
\qquad
\sum_x|\mathcal A1_{\{a\}}(x)|=1.
\]

The triangle inequality proves (2).
This is a scalar-quotient simplification with an exact mathematical effect:
all nontrivial subgroup terms disappear. It does not by itself prepare an
unknown shortest vector.

**The candidate relative norm.** Set

\[
\sigma_v=\sum_{a=0}^{n-1}f_v(a)\zeta_{2n}^{\,a}\in R.
\tag{4}
\]

Symmetry of the pairing gives
\(f_v(n-a)=-f_v(a)\), so \(\sigma_v=\bar\sigma_v\).
Its multiplication matrix is exactly the positive Gram matrix of the
independent scalar orbit \(v,Jv,\ldots,J^{n-1}v\).
Thus \(\sigma_v\) is totally positive and

\[
\frac1n\operatorname{Tr}(\sigma_v)=m,\qquad
\|\sigma_v\|_{\mathrm{coeff},1}
=\frac12\sum_{a=0}^{2n-1}|f_v(a)|\le F(m)/2.
\tag{5}
\]

In particular one can enumerate a finite list \(\Sigma_B\) containing
every such candidate with \(m\le B\), including candidates arising from
nonunit vectors. One may use all coefficient vectors bounded by \(B\), or
enumerate sums of at most \(\lceil F(B)/2\rceil\) signed coefficient units.
Test symmetry, positivity, and constant coefficient in
\(\{1,\ldots,B\}\). A sufficient list-size bound is

\[
|\Sigma_B|\le
\min\!\left\{(2B+1)^n,\ (2n+1)^{\lceil F(B)/2\rceil}\right\}.
\tag{6}
\]

Every surviving polynomial has polynomial description length in \(n,\log B\),
because positivity and constant coefficient at most \(B\) imply that all
its other coefficients have absolute value below \(B\).
For a fixed numerical \(B\), (6) is polynomial in \(n\), with an enormous
constant exponent. It is not uniformly quasipolynomial as \(B\) grows.
The coefficient bounds in (6) are counting bounds; this repository does
not implement the Green--Sanders decomposition algorithm.

**Rank-one reconstruction from a candidate.** Now assume module rank one.
Use exact rational linear algebra to write \(L\) as a fractional ideal
\(I\subset K\), with

\[
q(x)=\frac1n\operatorname{Tr}(\alpha x\bar x),\qquad
\alpha=\bar\alpha\text{ totally positive}.
\]

The polarization ideal

\[
\mathfrak p=\alpha I\bar I
\tag{7}
\]

is an integral conjugation-stable ideal. To check integrality, the integral
pairings with all scalar rotations give all the integral coefficients of
\(\alpha x\bar y\), for \(x,y\in I\).
Its absolute ideal norm is the original Gram determinant:

\[
\operatorname N(\mathfrak p)
=\operatorname N_{K/\mathbb Q}(\alpha)(\operatorname N(I))^2
=\det G.
\tag{8}
\]

For \(v\in I\), (4) equals \(\sigma_v=\alpha v\bar v\).
The integral ideal \(\mathfrak a=(v)I^{-1}\) therefore satisfies

\[
\mathfrak a\bar{\mathfrak a}
=\mathfrak d_\sigma:=(\sigma)\mathfrak p^{-1}.
\tag{9}
\]

Primitivity \(v\notin\pi I\) is equivalent to
\(v_\pi(\mathfrak a)=0\), and therefore to
\(v_\pi(\mathfrak d_\sigma)=0\).
These conditions hold without assuming a free input basis.

Given \(\sigma\), first reject unless \(\mathfrak d_\sigma\) is integral
and has zero \(\pi\)-valuation. Factor it into prime ideals. This step can
use quantum integer factorization followed by finite-field polynomial
factorization and ideal arithmetic. For each self-conjugate prime, its
valuation must be even and determines the valuation of \(\mathfrak a\).
For each distinct conjugate pair
\((\mathfrak q_i,\bar{\mathfrak q}_i)\), write their common valuation as
\(e_i\); choose

\[
v_{\mathfrak q_i}(\mathfrak a)=a_i,\qquad
v_{\bar{\mathfrak q}_i}(\mathfrak a)=e_i-a_i,\qquad 0\le a_i\le e_i.
\tag{10}
\]

For any chosen allocation, put \(\mathfrak j=\mathfrak a I\) and
\(w=\sigma/\alpha\). Then
\(\mathfrak j\bar{\mathfrak j}=wR\) holds exactly.
Apply Theorem 1.3 of
[Lenstra--Silverberg](https://arxiv.org/pdf/1706.07373) to
\((\mathfrak j,w)\). It decides whether there is a generator \(v\) with
\(v\bar v=w\), and constructs one if so.
Its hypothesis is provided by (9)--(10), rather than assumed.
The result lies in \(I\), is primitive, and has energy
\(\operatorname{Tr}(\sigma)/n\). It is checked in the original input basis.
At rank one this is the unique nonzero class modulo \(\pi I\).

Thus this is a complete finite reconstruction procedure from the enumerated
candidates, not an invocation of an exact short-generator oracle.
It succeeds on every rank-one promised positive instance; the promise is
not needed for its correctness on a surviving candidate.
For module rank greater than one the corresponding problem is Hermitian
vector representation, not this scalar ideal equation.

**The allocation cost.** The number of choices in (10) is

\[
N_\sigma=\prod_i(e_i+1)\le2^{\sum_i e_i}.
\tag{11}
\]

For an odd prime ideal of this power-of-two cyclotomic field, the residue
field contains a primitive \(2n\)-th root, so
\(\operatorname N(\mathfrak q_i)\ge2n+1\).
Consequently

\[
\sum_i e_i\le
\frac{\log\operatorname N(\mathfrak d_\sigma)}
     {2\log(2n+1)},\qquad
N_\sigma\le
\exp\!\left(
\frac{(\log2)\log\operatorname N(\mathfrak d_\sigma)}
     {2\log(2n+1)}\right).
\tag{12}
\]

Since \(\sigma\) is positive of normalized trace at most \(B\),

\[
\operatorname N(\mathfrak d_\sigma)
=\frac{\operatorname N_{K/\mathbb Q}(\sigma)}{\det G}
\le\frac{B^n}{\det G}.
\tag{13}
\]

Once the factorization is known, an allocation has a polynomial-size mixed
radix description and a polynomial-time deterministic verification routine
using the cited generator algorithm. Standard quantum search can reduce
the allocation count to its square root, up to polynomial factors and
controlled error. The bound supplied by (12) is still
\(\exp(O(n\log B/\log n))\) in the worst case. Combining it with (6)
therefore does not prove the target quasipolynomial running time.
Even fixed numerical energy gives no quasipolynomial bound on this
allocation stage from the inequalities above alone.
Solving a field norm equation without the integral-ideal constraints in
(9)--(10) would not establish this reconstruction step.

There is nevertheless an asymptotic algorithmic consequence, rather than
only a list of necessary conditions. For every fixed numerical \(B\),
the rank-one primitive decoder has a quantum algorithm of running time

\[
\operatorname{poly}_B(\ell)\,
\exp\!\bigl(O_B(n/\log(n+1))\bigr).
\tag{14}
\]

Enumerate (6), factor each surviving residual ideal, and perform the exact
norm-prescribed reconstruction over (10). For fixed \(B\), (6) contributes
only a polynomial in \(n\); (12)--(13) give the displayed exponential
factor. Even enumerating the allocations, before any square-root search
improvement, suffices for (14). Quantum factoring errors can be reduced
over all calls with polynomial amplification overhead, since the logarithm
of their number is polynomial in the input. There is no GRH assumption
in this use of integer factoring and the cited norm-prescribed generator
theorem.

By the polynomial decoder reduction in
[PRIMITIVE_COSET.md](PRIMITIVE_COSET.md), the same form of running-time bound
solves exact rank-one SVP when the minimum is promised to be at most this
fixed \(B\). In that reduction one can use the promised upper bound
\(U=B\); the descended metrics remain integral and have polynomial bit
length, and all decoder thresholds stay at most \(B\).
This consequence includes nonfree presentations and arbitrary invariant
integral metrics. It is subexponential in conductor degree, but remains
superquasipolynomial. No claim of a new literature result is made.

**The norm-97 benchmark.** For the metric in
[DYADIC_COUNTEREXAMPLE.md](DYADIC_COUNTEREXAMPLE.md), let
\(a=1-X+X^3\), \(b=1-X^2+X^3=X^3\bar a\).
They have the same relative norm. Their common correlation polynomial has
coefficient vector

\[
(10,-1,0,-1,-1,-1,2,-1,0,1,-2,1,1,1,0,1).
\tag{15}
\]

Its coefficient one-norm is 24. In (9),
\(\operatorname N(\mathfrak d_\sigma)=97^2\) and

\[
\mathfrak d_\sigma=\mathfrak q_{19}\mathfrak q_{46},
\qquad
\mathfrak q_c=(97,X-c),\quad 19\cdot46\equiv1\pmod{97}.
\]

Thus there are exactly two ideal allocations. They give the two known
shortest-vector scalar orbits, represented by \(a,b\).
This calculation explains their reconstruction from one common candidate
and includes the nonunit minimizers. It does not explain how to select
(15) in quasipolynomial time on arbitrary input; global coverage of this
benchmark is supplied by the existing exact certificate.

**An input-only search for the benchmark.**
[correlation_search.py](../code/experiments/correlation_search.py) discovers such
a candidate without being given \(a,b\), (15), its mass 24, or its relative
norm. Its inputs are the free coefficient Gram matrix and \(B=10\).
For a prospective energy \(c\), the primitive promise gives the exact bounds

\[
L_B=\lfloor B/2\rfloor+1\le c\le B,\qquad
|f_v(a)|\le c-L_B\quad(0<a<n).
\tag{16}
\]

Indeed the nonzero kernel vectors \(v\pm J^av\) have energies
\(2c\pm2f_v(a)>B\). In the free rank-one coefficient basis,
primitivity also gives \(c\equiv G_{00}\pmod2\).

Write the real candidate parameters as
\((c,f_v(1),\ldots,f_v(n/2-1))\).
The condition \(\sigma/\alpha\in R\) is a set of exact linear congruences:
apply the inverse multiplication matrix of \(\alpha\) to the candidate
coefficients and require integral output. For the benchmark their common
denominator is 61058.
The program enumerates the bounded parameters by increasing coefficient
one-norm, applying these congruences before an exact positivity test.
Its finite exhaustive endpoint is \(nB\), not a supplied optimum.

The first positive integral quotient found has energy ten and candidate
mass 24, after 65,162 parameter tuples. Its quotient \(t=\sigma/\alpha\)
has constant coefficient three. An integral solution of \(v\bar v=t\)
must therefore have coefficient squared norm three. Enumerating that
finite sphere modulo scalar roots finds a solution after 16 candidates.
The output is

\[
v=1-X+X^{14},\qquad q(v)=10,\quad v\notin\pi R.
\]

Every assertion is checked with exact arithmetic and the
[retained data](../code/experiments/correlation_search.json) records the result.
This relative-norm sphere search is an implemented finite alternative to
the cited generator routine on this example; no polynomial bound for it on
general relative norms is asserted.
The resulting correlation search has an explicit implementation, but its
general parameter enumeration still grows exponentially with \(n\).
Counting only the successful candidate would not be a valid runtime analysis.

Positivity in this route is not replaced by a sum-of-Hermitian-squares
assumption. There is already a promised energy-three rank-one example
at \(n=16\) with correlation coefficients
\((3,-1,-1,1,0,-1,1,0,0,0,-1,1,0,-1,1,1)\)
and coefficient one-norm 13.
The exact checker below verifies minimum three and kernel minimum four.
If it were \(\sum_i u_i\bar u_i\) for integral \(u_i\), its constant
coefficient would give \(\sum_i\|u_i\|_2^2=3\), whence

\[
\left\|\sum_i u_i\bar u_i\right\|_1
\le\sum_i\|u_i\|_1^2
\le\left(\sum_i\|u_i\|_2^2\right)^2=9,
\]

a contradiction. The middle inequality uses integral coefficients.
Thus an orthogonal integral embedding is an additional condition, even
at energy three.

The constructive tasks left by this route are now explicit: select useful
correlation candidates with cost quasipolynomial in the bit input, implement
the bounded ideal allocations more efficiently when needed, and extend the
scalar reconstruction to every fixed module rank. The scalar quotient
identity and the norm-prescribed generator algorithm prove pieces of that
construction, not these remaining complexity claims.

[correlation_route.py](../code/experiments/correlation_route.py) checks 119 vanishing
subgroup-coset terms, 124 singleton antisymmetrizer norms, and 12 orbit-Gram
identities in ring ranks one and two. It also checks the norm-97 factor
allocations and the energy-three example, with
[exact retained data](../code/experiments/correlation_route.json).
