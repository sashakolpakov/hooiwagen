# Exact SVP by a certified weak scalar hierarchy

This is a positive restricted algorithm. It preserves the complete integral
quadratic energy and can bypass an exponentially large periodic Schur
response. It does not prove that arbitrary input lattices admit the required
hierarchy or a polynomial-time normalization into it.

## One exact edge

Let M be a nonzero integral lattice with positive-definite quadratic form
q_A. Suppose an ACTUAL integral decomposition identifies the parent lattice
with M ⊕ M, and its Gram matrix is

\[
G=\begin{pmatrix}A&C\\ C^{\mathsf T}&A\end{pmatrix}.
\]

Require the following rational positive-semidefinite certificate:

\[
H=\begin{pmatrix}A&2C\\2C^{\mathsf T}&A\end{pmatrix}\succeq0.
\tag{1}
\]

Equivalently, G ⪰ (1/2) diag(A,A). If μ is the squared minimum of M, then

\[
\boxed{\lambda_1(G)^2=\mu.}\tag{2}
\]

Indeed, if a and b are both nonzero, (1) gives

\[
q_G(a,b)\ge\frac{q_A(a)+q_A(b)}2\ge\mu.
\]

If exactly one is nonzero, q_G(a,b) is its child energy and is at least μ.
Conversely, a child minimum v embeds as (v,0), with parent energy μ.
This proof needs neither a primitive-kernel promise nor an affine-CVP
oracle. The endpoint 1/2 is allowed; mixed-half minima can tie there.
The theorem asserts existence of an optimum in one child, not that every
optimum has one zero half.

For positive A, (1) is also equivalent to

    ||A^(-1/2) C A^(-1/2)||op ≤ 1/2.

The rational PSD statement is the algorithmic certificate; computing matrix
square roots is unnecessary. Exact rational LDL, including correct zero-pivot
handling, verifies it in polynomial bit complexity. A rejected certificate
means that this reduction does not apply, never that a short vector is absent.

There is a useful sufficient condition in the ACTUAL integral product basis.
If ell I ⪯ G ⪯ 3ell I for some ell>0, let D=diag(I,-I). The equal child
blocks give diag(A,A)=(G+DGD)/2, and hence

    2G-diag(A,A)=(3G-DGD)/2 ⪰ 0.

Thus actual matrix condition number at most three implies (1). Principal
child restrictions retain the same spectral interval, so a free coefficient
metric of condition at most three admits the entire canonical hierarchy.
This is an exact bounded-condition SVP regime at fixed ring rank.

The conditioned odd-code normal form does NOT automatically supply this
condition on an integral product split. Its ambient Q is compared with the
ambient coefficient norm, whereas W generally fails to split under the
even/odd coordinate projections. Replacing the code by the full ambient
integer lattice discards its arithmetic gluing. Scalar restoration or a
choice of an integral module basis also changes the relevant comparison.
Even an improved ambient frame condition below three would therefore not
establish (1) for arbitrary original input.

## Actual scalar modules and preservation of field rank

Put R_d = Z[X]/(X^d+1), for powers of two d. Let M_j be an R_(2d)-module
and M_(j-1) an R_d-module, both of FIELD rank r. A valid edge certificate
contains an integral unimodular map

    Φ_j : M_(j-1) ⊕ M_(j-1) → M_j

which transports the scalar action to

    J_j(a,b) = (T_(j-1)b, a),                              (3)

and the Gram matrix to the equal-diagonal form above. The integer bases,
inverse unimodular map, action identity, equal child Gram matrices, and (1)
are all checked exactly. Thus this is an actual lattice decomposition, not
a rational projection that discards integral gluing.

The dimension changes from 2dr to dr, while field rank stays r. Algebraically
the certified parent is the induced module

    R_(2d) ⊗_(R_d) M_(j-1).

The split is immediate in a supplied FREE coefficient basis, by separating
even and odd exponents in each of the r coefficient blocks. For an arbitrary
nonfree input, existence or computation of such an induced-module structure
is an additional requirement. It must not be inferred from fixed field rank.
In particular, a full induced hierarchy down to R_1 = Z forces the original
module to be free. Nonfree leaves at a larger base field can be retained;
the theorem still applies to their certified induced extensions.

## Hierarchical theorem and recovery

Suppose a supplied chain of certified edges has degrees

    n, n/2, ..., n_0,

and satisfies (1) at every edge. Repeated application of (2) proves

    λ₁(M_n)² = λ₁(M_(n_0))².                              (4)

Solve the leaf lattice by an explicit exact integer SVP algorithm, and
recover successively by

    v_j = Φ_j(v_(j-1),0).

Every recovery has exactly the preceding energy. Check the final vector and
energy in the original integral basis. No classical or quantum rejection
sampling occurs, and no Schur residue is enumerated.

Let d_0 = r n_0 be the ordinary leaf dimension, and S include the input and
all supplied certificates. Deterministic Gram-LLL with delta=3/4 followed by
exact sphere enumeration gives a self-contained leaf bound

    2^O(d_0²) poly(S).

For completeness, after size reduction the Gram-Schmidt lengths satisfy
d_i ≥ 2^(-i)d_0′, where d_0′ is the squared first-basis-vector norm.
Enumerating below that known witness upper bound has at most

    2·2^ceil(i/2)+1

integer choices at level i. Thus

    (d_0+1) ∏_(i=0)^(d_0-1) (2·2^ceil(i/2)+1)

bounds all enumeration nodes, independently of coefficient height. All
pruning uses rational arithmetic and integer square roots. LLL arithmetic,
PSD verification, the O(log(n/n_0)) action and Gram identities, and vector
recovery have polynomial bit complexity in S. In particular, the algorithm
is polynomial-time for fixed r,n_0, and quasipolynomial when d_0 is
polylogarithmic in S. This bound includes the actual leaf computation,
rather than calling an exact-SVP oracle.

## A dense growing-degree family with the whole hierarchy

Let n=2^k, ζ=ζ_(2n), and take the free rank-one module R_n. Define

\[
\alpha_n=\prod_{j=0}^{k-1}(4+\zeta^{2^j}+\zeta^{-2^j}),\qquad
q_n(x)=\frac1n\operatorname{Tr}_{\mathbb Q(\zeta)/\mathbb Q}
           (\alpha_n x\bar x).
\tag{5}
\]

The normalized power-of-two trace pairing identifies the Gram matrix with
the integral negacyclic multiplication matrix of α_n. Each factor is
positive at every embedding; the last factor is 4. Every other factor lies
between 2 and 6, so the metric is positive and has condition number at most
3^(k-1), in particular polynomial in n.

At a scalar split, write η=ζ² and

    F = ∏_(j=1)^(k-1) (4+ζ^(2^j)+ζ^(-2^j)).

Using F also for its lower coefficient Gram matrix, the exact blocks are

\[
A=4F,\qquad C=F(I+T),\qquad P=A^{-1}C=\frac{I+T}{4}.
\tag{6}
\]

The weak certificate has the explicit sum-of-squares identity

\[
q_H(a,b)=2q_F(a+b)+2q_F(a+Tb)\ge0.\tag{7}
\]

since T preserves F. The child form is 4q_(n/2), so the entire hierarchy
certifies, and

    λ₁(q_n)² = 4^k = n²,

attained by coefficient units. This statement follows from the exact edge
theorem, not a heuristic about coefficient units. At n=2 the last cross
block is zero; earlier cross blocks are nonzero.

The same construction works at every fixed field rank r with an ARBITRARY
positive-definite integral r×r Gram H. In block coefficient order take

    G_(H,n) = H ⊗ G_n.

Every scalar edge has the same exact weak certificate tensored with H,
and its leaf Gram is n²H. Consequently

    λ₁(G_(H,n))² = n² λ₁(H)².

The leaf is genuinely solved, rather than assumed orthogonal: H can have
large integer shears and arbitrary coefficient height. The exact leaf
LLL/enumeration bound above remains independent of that height except for
polynomial arithmetic cost. These rank-r metrics can be dense and very
ill-conditioned through H while all scalar weak certificates still hold.

The family is dense: in the symmetric Laurent representative

    α_n = a_0 + Σ_(1≤j<n/2) a_j(ζ^j+ζ^(-j)),

all a_j are positive integers. Inductively, multiplying α_(n/2)(ζ²) by
4+ζ+ζ^(-1) gives positive even-lag coefficients 4a_j and positive odd-lag
coefficients a_j+a_(j+1), with the endpoint coefficient interpreted as zero.
Thus the n×n Gram has every off-diagonal entry nonzero except the n
antipodal entries. At every scalar edge above degree two, the entire
(n/2)×(n/2) cross block is nonzero. These are coupled integral lattices,
not a restatement of orthogonal descent.

Indeed, the rank-one family is ordinarily indecomposable for n≥4. Every
coefficient unit is a shortest vector, these units span the space, and
their nonzero-inner-product graph is the connected complete graph with
antipodal pairs removed. In an orthogonal lattice decomposition a shortest
vector lies in a single factor; connectedness would therefore place all
coefficient units in one factor, leaving no nonzero complementary factor.
Thus ordinary orthogonal-decomposition preprocessing does not explain
this collapse.

## Exact exponential periods, including the parity label

For a child of even degree m≥2, (6) gives the fractional-target period

    Γ = {z∈Z^m : (I+T)z∈4Z^m}
      = 4Z^m + 2vZ,   v=(1,-1,...,1,-1).

Indeed, the coefficient congruences give z_i=-z_(i-1) mod4 for i≥1,
and z_0-z_(m-1)=0 mod4; since m is even, 2z_0=0 mod4. A basis is
2v,4e_1,...,4e_(m-1), with determinant

    [Z^m:Γ] = 2·4^(m-1) = 2^(2m-1).                      (8)

This is also the norm of the denominator ideal
(4)/(1+η)=(1-η)^(2m-1), up to its unit generator.

For the actual fixed-total-parity response

    r_j(b)= min_(Σa_i=j-Σb_i mod2) q_A(a+Pb),

the label matters. We have P(2v)=e_0, so 2v flips the response label instead
of preserving it. The EXACT period lattice of either r_0 or r_1 is

    4Z^m,   of index 4^m=2^(2m).                           (9)

To see exactness, r_0(b)=0 precisely when b∈4Z^m, whereas the zero set of
r_1 is 2v+4Z^m. Every period preserves its zero set, hence belongs to 4Z^m;
conversely the integral target shift under 4z has even coefficient-sum and
preserves the labelled coset. Thus the algorithm bypasses an exponential
period of the FULL labelled residual, not only a fractional-image count.

## Lean proof

[WeakScalarCollapse.lean](../formalization/WeakScalarCollapse.lean) defines the actual
finite-matrix quadratic form on integer vectors. From the real PSD
hypothesis (1), it proves nonzero-child extraction with no greater energy,
exact bounded-SVP equivalence at every real threshold, lifting of a global
child minimizer, and transport of all nonzero-vector lower bounds. The
decision equivalence assumes no minimum-existence or closest-point oracle.

The [focused audit](../formalization/weak_scalar_collapse_audit.json) checks all eight
named statements with warnings as errors and only the standard Lean axioms.
The matrix-certificate implementation, recursive interface, LLL runtime,
dense-family formula and universal normalization are not formalized in
this file. This audit is separate from the earlier global audit.

## Scope and replay

This is a positivity certificate for deleting mixed-half candidates from
the global SVP minimum. It does not list bounded-energy states or assert
that their boundary messages have small support. Unlike literal block
pruning, its proof compares ALL mixed-half integer vectors simultaneously
to an existing embedded child optimum, while retaining cross terms in the
verified inequality. It does not provide a bounded-width transfer theorem
for arbitrary affine targets or arbitrary strong edges.

The unresolved uniform step is to find a suitable arithmetic normalization
or a different exact mechanism controlling those strong edges for arbitrary
fixed-rank input, including nonfree modules. Fixed rank and the primitive
kernel promise alone have not been proved to supply such a hierarchy.

The [standalone implementation](../code/experiments/weak_scalar_collapse.py) uses canonical
FREE coefficient splits. Its focused JSON replay covers the dense family
through degree64, a genuine rank-two endpoint with two zero PSD pivots,
a large integer module shear handled at the leaf, a strong edge rejected
despite having a shortest vector, and resource/unsupported statuses that
are explicitly distinct from a negative SVP answer. It does not implement
the general induced-nonfree certificate interface stated above.

The free wrapper accepts an optional power-of-two `leaf_degree` dividing n.
It then exactly solves the ordinary r·leaf_degree-dimensional leaf. The
replay extends the strong quartic G(3,2), whose minimum is one, by one and
two actual weak edges A=4F,C=F(I+T). The resulting degree8 and degree16
forms have minima four and sixteen. Default descent rejects at the strong
quartic edge; `leaf_degree=4` solves it by the explicit exact leaf algorithm.
