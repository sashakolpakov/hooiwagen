The ramified layers admit an exact binary normalization whose distortion
in the original lattice metric is quasipolynomial in the conductor degree.
It applies to every original input, including nonfree modules. It changes
the presentation of the primitive problems, not their minimum or their
kernel-gap promise. A primitive-coset search algorithm is still required.

Let \(n=2^k\), \(R=\mathbb Z[\zeta_{2n}]\), \(\pi=1-\zeta\), and
\(0\le j<n\). Define
\[
D(j)=\{b<k:\text{the }b\text{-th binary digit of }j\text{ is }1\},
\qquad
a_j=\prod_{b\in D(j)}(1-\zeta^{2^b}).
\tag{1}
\]
For each \(b<k\), total ramification gives
\((1-\zeta^{2^b})R=\pi^{2^b}R\): its absolute norm is
\(2^{2^b}\), and its only prime divisor is the prime above two.
Consequently
\[
a_j=\pi^j u_j,\qquad u_j\in R^\times.
\tag{2}
\]
Every unit reduces to one in \(R/\pi R=\mathbb F_2\). For every
\(R\)-module \(L\) and \(\delta\in L\), multiplication by \(u_j\)
therefore permutes \(\delta+\pi L\). This proves the point-set identity
\[
\boxed{\quad
a_j(\delta+\pi L)=\pi^j(\delta+\pi L).
\quad}
\tag{3}
\]
Thus the critical affine minimum is exactly
\[
\min_{z\in L}q\bigl(\pi^j(\delta+\pi z)\bigr)
=\min_{z\in L}q\bigl(a_j(\delta+\pi z)\bigr).
\tag{4}
\]
No restriction to dyadic-unit vectors has been made: the variable still
ranges over the whole module. In particular the norm-97 and nonfree
examples remain in scope.

**Uniform metric control.** Every embedding sends \(\zeta\) to
\(e^{\pi i t/n}\) for odd \(t\). For \(b<k\), its distance from
one satisfies
\[
\frac{2^{b+1}}n\le
 |1-e^{\pi i t2^b/n}|\le2.
\tag{5}
\]
The lower bound follows by taking the nearest odd residue modulo
\(2n/2^b\) and using \(\sin x\ge2x/\pi\) for
\(0\le x\le\pi/2\). In particular every factor in (1) has modulus
at least \(1/n\), and there are at most \(k\) factors. Therefore
\[
n^{-2k}\le |\sigma(a_j)|^2\le4^k=n^2.
\tag{6}
\]
In any positive \(J\)-invariant metric, scalar multiplication decomposes
orthogonally into its complex embedding spaces, with a positive Hermitian
form of rank \(r\) on each. Multiplication by \(a_j\) is scalar on
each such space. Hence, uniformly in the metric, basis and module class,
\[
\boxed{\quad n^{-2k}q(x)\le q(a_jx)\le n^2q(x).\quad}
\tag{7}
\]
The squared condition number introduced by this substitution is at most
\(n^{2k+2}=2^{2k^2+2k}\). A slightly sharper use of (5) gives
\(2^{-k(k-1)}q(x)\le q(a_jx)\), but (7) already supplies the
quasipolynomial bound. These are bounds relative to the given metric;
no favorable coordinate basis is assumed.

In contrast, the smallest squared singular value of naive
\((1-J)^{n-1}\) in the standard coefficient metric is
\((2\sin(\pi/(2n)))^{2(n-1)}\), which is exponentially small in
\(n\log n\). The binary normalization avoids introducing that extra
anisotropy when formulating the subproblems. It does not repair the
conditioning of an arbitrary input basis.

**Explicit matrices and bit cost.** Expansion of the binary product gives
\[
a_j(X)=\sum_{s\subseteq j}(-1)^{\operatorname{popcount}(s)}X^s,
\tag{8}
\]
where \(s\subseteq j\) means that every set bit of \(s\) is a set bit
of \(j\). There are \(2^{\operatorname{popcount}(j)}\le n\) terms,
all coefficients are \(0,1,-1\), and the degree is \(j<n\).
Its coefficient squared norm is exactly
\(2^{\operatorname{popcount}(j)}\). The corresponding naive polynomial
\((1-X)^j\) has coefficient squared norm \(\binom{2j}{j}\).

For the original matrix input use
\[
A_j=a_j(J),\qquad G'_j=A_j^{\mathsf T}GA_j.
\tag{9}
\]
The matrices are integral, commute with \(J\), and are computed with
polynomial bit cost using the first \(n\) powers of \(J\).
Equation (2) gives \(A_jL=\pi^jL\) even when \(L\) is nonfree.
Its determinant has absolute value \(2^{rj}\).
At the bounded-decoder call, the kernel is
\(A_j\pi L=\pi^{j+1}L\); its energy gap is unchanged.

For a later layer \(j=hn+t\), \(0\le t<n\), the same unit-residue
argument gives
\[
\pi^j(\delta+\pi L)=2^h a_t(\delta+\pi L).
\tag{10}
\]
Thus the later layers in the promised-threshold reduction require only
the \(n\) normalized metrics (9), together with the scalar energy
factor \(4^h\). The unit implicit in \(\pi^nR=2R\) acts trivially
on the primitive residue. This is an exact replacement of those calls.

This normalization is a constructive scalar-tower preprocessing step.
It neither implements primitive optimization nor supplies the
short-residue source in [SMALL_MODULUS_RECOVERY.md](SMALL_MODULUS_RECOVERY.md).

Four general unit-transport/product lemmas are checked in
[lean/BinaryRamified.lean](../formalization/BinaryRamified.lean). The number-field
valuation and trigonometric instantiation above remain mathematical
proofs in this note. The exact experiment
`python3 experiments/binary_ramified.py` checks 61 metric layers,
including a nonfree rank-one module, a rank-two form with cross terms,
and a 160-bit integral basis shear. It verifies the unit, coset and
matrix inequalities over the integers and rationals.
