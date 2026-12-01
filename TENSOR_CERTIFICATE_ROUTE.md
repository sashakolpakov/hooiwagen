Tensor powers give an exact higher-degree certificate construction for
primitive-coset values. Together with the
[ring-preserving decision-to-search reduction](PRIMITIVE_VALUE_RECOVERY.md),
a quantitative completeness theorem for these certificates would give
the requested exact-SVP algorithm. The construction and the recovery
reduction are mathematical arguments; the required quasipolynomial
completeness bound is **not proved**. No Lean or full-algorithm claim is
made here.

Current boundary: the [all-odd-covector obstruction](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)
now gives polynomial-height rank-one inputs requiring
\(\Omega(D)\) quadratic-module degree and
\(\Omega(\sqrt D)\) full-preordering degree, even if every valid
odd covector is available. This strengthens the earlier
[raw Gaussian-pool result](GAUSSIAN_POOL_SOS_BOUNDARY.md). Selecting
shorter odd covectors or adding products cannot establish the proposed
uniform polylogarithmic-degree theorem for this inequality hierarchy.
The geometric cover and sampler reduction remain correct.

The current positive continuation instead retains exact odd-integer
levels in a [conditioned invariant-code normal form](CONDITIONED_ODD_CODE.md).
It has a bounded-condition rational energy and polynomial numerical
radius while preserving field rank on the code subspace. The missing
step is an efficient quantum solver for that exact arithmetic problem;
no such solver is proved here.

Let \(L=\mathbb Z^D\), \(D=rn\), with positive integral invariant
metric \(q(x)=x^{\mathsf T}Gx\). Put
\(K=(1-J)L\), \(C=\delta+K\ne K\), and assume
\(\lambda_1(K)^2>B\ge1\). Since \(2L\subseteq K\), define

\[
\mathcal D_C=\{\ell\in\operatorname{Hom}_{\mathbb Z}(L,\mathbb Z):
       \ell(K)\subseteq2\mathbb Z,\quad\ell(\delta)\text{ odd}\}.
\tag{1}
\]

Every \(\ell\in\mathcal D_C\) is odd on \(C\). This set is
nonempty and computable modulo \(2L^*\), but is an infinite set of
integer covectors.

For \(k\ge1\), use the invariant symmetric tensor lattice

\[
\mathcal S_k=(L^{\otimes_{\mathbb Z}k})^{\mathfrak S_k},\qquad
N_k=\operatorname{rank}_{\mathbb Z}\mathcal S_k
   =\binom{D+k-1}{k}.
\tag{2}
\]

An explicit integral basis is indexed by \(\alpha\in\mathbb N^D\),
\(|\alpha|=k\): let \(E_\alpha\) be the sum of the distinct
basis tensors having those multiplicities. Thus
\(v^{\otimes k}=\sum_\alpha v^\alpha E_\alpha\), with no
division by \(k!\). The inherited Gram matrix \(H_k\) is integral
and positive definite. If \(m_k(v)=(v^\alpha)_\alpha\), then

\[
\boxed{m_k(v)^{\mathsf T}H_km_k(v)=q(v)^k.}
\tag{3}
\]

For \(\ell_1,\ldots,\ell_k\in\mathcal D_C\), their product
\(P(x)=\prod_{j=1}^k\ell_j(x)\) has an integer coefficient
vector \(c_P\) in the degree-\(k\) monomials. On \(C\),
\(P(v)\) is odd, so \(P(v)^2\ge1\). Consequently

\[
H_k-\sum_i a_i c_{P_i}c_{P_i}^{\mathsf T}\succeq0,
\quad a_i\ge0
\quad\Longrightarrow\quad
q(v)^k\ge\sum_i a_i\quad(v\in C).
\tag{4}
\]

An exact rational certificate with \(\sum_i a_i>B^k\) proves
that the threshold has no solution. This uses all cross-embedding
terms of the original trace metric. Replacing (2) by the smaller
\(\operatorname{Sym}_{R_n}^k L\) would instead keep same-field
moments and need not preserve the objective. The exact Galois split
and its quantum circuit are recorded in
[TENSOR_ETALE_TRACE.md](TENSOR_ETALE_TRACE.md) and
[TENSOR_QUANTUM_SPLIT.md](TENSOR_QUANTUM_SPLIT.md).

The matrix in (4) is a sufficient certificate cone. It is not yet a
complete hierarchy. Gram representations on the Veronese image are
nonunique: one may add a symmetric matrix \(Z\) with
\(m_k(x)^{\mathsf T}Zm_k(x)\equiv0\). A broader SOS formulation
may need this freedom and polynomial multipliers. General SOS
completeness does not imply completeness of the fixed matrix cone (4).
Also, adding higher-degree odd-product squares with nonnegative
constant weights to a *quadratic* polynomial identity cannot help:
their highest-degree nonnegative homogeneous parts cannot cancel.
Equation (4) legitimately uses the degree-\(2k\) objective \(q^k\).

There is an exact geometric foundation for the broader hierarchy:

\[
\boxed{\{x\in L\otimes\mathbb R:|\ell(x)|\ge1
                  \ \forall\ell\in\mathcal D_C\}
 =\{tv:v\in C\text{ primitive in }L,\ |t|\ge1\}.}
\tag{5}
\]

Here primitive means that the integer coordinates of \(v\) have
gcd one. To prove (5), fix \(\ell_0\in\mathcal D_C\); then
\(\ell_0+2L^*\subseteq\mathcal D_C\). If the coordinates of
\(x\) span a rational vector space of dimension at least two,
\(\ell_0(x)+2L^*(x)\) is dense in \(\mathbb R\), violating
one inequality. Otherwise \(x=tv\) for a primitive integer
\(v\). If \(v\bmod K\ne\delta\), a linear functional on
\(L/K\cong\mathbb F_2^r\) can be one at \(\delta\) and zero
at \(v\). Lift it to \(\ell_0\); adding \(2a\), with
\(a(v)=-\ell_0(v)/2\), produces \(\ell(v)=0\).
The functional \(a\) exists because \(v\) is primitive. If
\(v\bmod K=\delta\), every \(\ell(v)\) is odd, and adding
\(2a\) can make it exactly one. The inequalities are then exactly
\(|t|\ge1\). Zero is excluded. This proves (5).

A minimum in \(C\) is primitive in \(L\): a nontrivial integer
factor must be odd, and dividing by it stays in \(C\) and decreases
the energy. Thus minimizing \(q\) over the real set in (5) gives
the exact coset minimum, not a continuous relaxation of that value.

If \(C\) has no point with \(q\le B\), every point of the compact
ellipsoid \(\{q\le B\}\) violates an odd-covector inequality
strictly. A finite subcover yields a finite set
\(\mathcal E\subset\mathcal D_C\) for which

\[
q(x)\le B,\qquad\ell(x)^2-1\ge0\quad(\ell\in\mathcal E)
\tag{6}
\]

is already infeasible over the reals. This is qualitative finite
existence, with no bound on \(|\mathcal E|\) or its coefficient
height and no efficient separation oracle asserted.

The quadratic module generated by \(B-q\) and these odd constraints
is Archimedean. Choose a positive rational \(c\) with
\(cG-I\succeq0\); then

\[
c(B-q(x))+x^{\mathsf T}(cG-I)x=cB-\|x\|_2^2.
\tag{7}
\]

One may explicitly add \(N-\|x\|_2^2\), for an integer
\(N\ge cB\), without changing (6). Putinar's theorem gives an
SOS infeasibility certificate; with this explicit ball generator,
Powers' rational version gives one over \(\mathbb Q\). See
[Powers, Theorems 6--7](https://msp.org/pjm/2011/251-2/pjm-v251-n2-p08-s.pdf).
In particular, for some finite degrees there are rational SOS
polynomials satisfying

\[
-1=s_0+s_B(B-q)+s_N(N-\|x\|_2^2)
       +\sum_{\ell\in\mathcal E}s_\ell(\ell(x)^2-1).
\tag{8}
\]

Equations (5)--(8) establish eventual certificate existence. They do
not give the quantitative theorem needed for the algorithm.

The original certificate proposal had the following obligations. Its
uniform degree claim for (8) is now disproved; the other items apply
only after specifying a different hierarchy with additional arithmetic
information:

1. **Closed by the Gaussian-pool construction:**
   [DUAL_GAUSSIAN_POOL.md](DUAL_GAUSSIAN_POOL.md) gives uniform strip
   mass and VC sampling; [GAUSSIAN_POOL_SAMPLER.md](GAUSSIAN_POOL_SAMPLER.md)
   matches the released shifted sampler and constructs a polynomial-size,
   polynomial-bit pool in quasipolynomial quantum time at fixed rank.
   YES instances retain every actual coset point; NO instances have
   no real feasible point with high probability. These are mathematical
   proofs, independently reviewed, not new Lean code.
2. The proposed bound \(k\le(\log(s+2))^{O_r(1)}\) for (8), where
   \(s\) is full input bit length, is false uniformly. The
   [polynomial-height rank-one family](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)
   excludes it even with every valid odd covector and the full
   preordering. A new hierarchy must explicitly retain extra arithmetic,
   for example exact odd-level equations, before a new degree bound is
   a viable target.
3. Pool size and covector bit lengths are now polynomially bounded.
   Bound the **SOS certificate** coefficient bit lengths by
   \(\exp((\log(s+2))^{O_r(1)})\). Rational certificate existence
   alone gives no such bounds.
4. Give a certificate-finding algorithm with that runtime, including
   numerical separation, conditioning and exact rational verification.
   Merely counting SDP variables does not settle weak feasibility or
   precision. For the restricted cone (4), also prove the needed
   completeness of that particular cone.
5. Preserve these guarantees for all integral invariant metrics,
   nonfree modules, arbitrary bases and every oracle query in the
   recovery reduction. For the stronger runtime form
   \(\operatorname{poly}_r(s)n^{O_r(\log n)}\), the bounds must
   additionally retain polynomial dependence on coefficient bit length;
   quasipolynomial dependence on \(s\) alone does not imply it.

At a stated degree \(k\), the matrix dimension in (2), or the
inhomogeneous SOS monomial dimension \(\binom{D+k}{k}\), is
\(D^{O(k)}\). It is quasipolynomial for the degree in item 2.
This avoids invoking the released lattice algorithms at a huge lifted
module rank. Unlike fixed-factor tensor-norm amplification, exact
comparison against \(B^k\) does not by itself force \(k\) to grow
like the numerical energy \(B\); it requires the coefficient and
precision bounds above.

If these obligations are met, the hierarchy implements promised exact
primitive decision. [PRIMITIVE_VALUE_RECOVERY.md](PRIMITIVE_VALUE_RECOVERY.md)
then supplies search using invariant lexicographic quadratic forms,
orbit covariance, odd-index ideal queries, quantum factorization and
norm-prescribed generator recovery. This avoids extracting an unknown
pure tensor from a lattice optimizer or assuming an unknown shortest
vector state. The current constructive target is the exact short-odd-vector problem
in [CONDITIONED_ODD_CODE.md](CONDITIONED_ODD_CODE.md), which keeps
integer compatibility and has a bounded-condition energy. Its solver
is still missing.
