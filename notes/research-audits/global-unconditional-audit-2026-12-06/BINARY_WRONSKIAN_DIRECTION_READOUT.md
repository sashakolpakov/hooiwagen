# Directions from the Wronskian of an acquired binary space

Every explicitly acquired proper nonzero space of degree-k binary
forms has a nonzero Wronskian of degree at most quadratic in k.
Its linear factors give finitely many original field directions.
The readout retains every direction with a sufficiently deep jet
intersection, including every actual power contained in the space.
This gives a classical covariant readout even when the apolar sites
of its individual rows move. It does not prove that a canonical
lattice submodule or another source image has such an intersection
at an original minimum.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS. No mathematical program,
source call, experiment or historical replay was executed.

## The acquired polynomial and its covariance

Let K=Q(zeta_(2n)), with n>=4 dyadic, and let V be the original
two-dimensional K-space of a marked lattice. The input to this
readout is an explicitly written subspace

    0!=S subset Sym^k(V),       j=dim_K(S),       1<=j<=k.    (1)

Identify Sym^k(V) with polynomials on V*. If the source uses the
invariant orbit-sum coordinates T=sum a_i E_i, its polynomial is
sum binomial(k,i)a_i X^(k-i)Y^i. A symmetric-quotient source already
has ordinary polynomial coefficients. These conventions are those
of the [Hessian/apolar readout](HESSIAN_AND_APOLAR_TENSOR_READOUT.md).
Acquire a basis F_1,...,F_j of S by exact field linear algebra.

Put f_i(t)=F_i(t,1) and define

    w=j(k-j+1),
    W_aff(t)=det(f_i^(a)(t))_(0<=a<=j-1, 1<=i<=j),
    W_S(X,Y)=Y^w W_aff(X/Y).                                (2)

This homogenization is a polynomial. To see the degree bound and
nonvanishing, change the basis to polynomials with distinct leading
degrees b_1<...<b_j<=k. The leading coefficient of the Wronskian is
the product of their leading coefficients and the nonzero Vandermonde
in the integers b_i. Its degree is sum b_i-j(j-1)/2, at most
j(k-j+1)=w. Characteristic zero is essential to this argument.

A basis change in S multiplies W_S by its nonzero determinant.
For a variable change B in GL_2(K), with F composed with B, one has

    W_(S composed B)(X,Y)
       =det(B)^(j(j-1)/2) W_S(B(X,Y)).                      (3)

Indeed a Mobius substitution t -> (a t+b)/(c t+d) replaces each
f_i by (ct+d)^k f_i((at+b)/(ct+d)). In the derivative determinant,
the common scalar contributes (ct+d)^(kj), and the derivative of
the substitution contributes
(det B/(ct+d)^2)^(j(j-1)/2). Lower derivative terms are triangular
row operations. This proves (3) first on the affine chart and hence
homogeneously. Thus the zero divisor is independent of the chosen
basis and chart.

Factor W_S over K. A factor ell_v=A X+B Y gives the ORIGINAL primal
direction K(A e_1+B e_2), not the dual point K(-B,A) where that
factor vanishes. The latter is the point used to measure vanishing
orders in the proof. Retain at most w distinct candidate directions.
The factor at infinity is included by the homogeneous polynomial in
(2). If S=Sym^k(V), its Wronskian is a nonzero constant; no finite
direction assertion is made for that full-space case.

## Deep jet intersections force factors

For a nonzero v in V and 1<=m<=k+1 define the jet space

    J_m(v)=ell_v^(k-m+1) Sym^(m-1)(V),
    t=dim_K(S intersect J_m(v)).                            (4)

At the zero of ell_v choose a local coordinate z and an adapted
basis of S with strictly increasing vanishing orders

    0<=b_0<b_1<...<b_(j-1)<=k.

The leading derivative determinant is again a nonzero Vandermonde
in these orders. Therefore the exact Wronskian order is

    ord_(ell_v)(W_S)=sum_(i=0)^(j-1) b_i-j(j-1)/2.           (5)

At least t of the orders are at least H=k-m+1. Their minimum
possible sum is H+(H+1)+...+(H+t-1), and the other j-t orders
have sum at least 0+...+(j-t-1). It follows that

    ord_(ell_v)(W_S)
       >= max(0, t(k-m-j+t+1)).                             (6)

When the right-hand side is positive, the factorization in (2)
necessarily retains Kv. This is an excess-jet-intersection condition;
an intersection of merely the expected dimension need not give
ramification.

In particular, if v^k belongs to S, take m=t=1 to obtain

    ell_v^(k-j+1) divides W_S.                              (7)

For this actual-power-only promise, the older direct Veronese
intersection is stronger: apply the linear annihilators of S to
(u e_1+v e_2)^k, take their binary polynomial gcd, and factor it.
Because S is proper, at least one degree-k equation is nonzero,
so that method lists at most k directions. The Wronskian's additional
coverage statement is (6), which can hold even when no power belongs
to S. Neither operation establishes the relevant intersection on an
arbitrary lattice source.

## A singular pencil with moving apolar sites

Consider the two-dimensional quartic space

    S_0=span_K{X^3Y,XY^3}.                                 (8)

Its binomial-normalized coefficient vectors have the form
(0,a,0,b,0). Every middle catalecticant is singular:

    H_2= [ 0 a 0 ; a 0 b ; 0 b 0 ].

For every nonzero row its least-degree apolar generator is the
quadratic b xi^2-a eta^2, up to scalar. It varies with the row.
The common degree-two annihilator of the whole pencil is zero,
since X^3Y has degree-two annihilator eta^2 and XY^3 has xi^2.
There is no fixed finite set containing all these varying sites:
every K-direction (u:v) occurs by taking (a,b)=(u^2,v^2).

Both rows of an acquired basis can even have irreducible quadratic
annihilators. Take the polynomials X^3Y+3XY^3 and X^3Y+5XY^3.
Their annihilators are proportional to 3xi^2-eta^2 and 5xi^2-eta^2.
Neither sqrt(3) nor sqrt(5) belongs to a dyadic cyclotomic field,
since those quadratic subfields would introduce odd ramification.
Yet their span is exactly (8).

The Wronskian supplies a different finite locus:

    W_(S_0) is a nonzero scalar times X^3Y^3.                (9)

It recovers the two axis directions, which also occur in the gcd XY
of this particular pencil. This example disproves the inference
that a small linear space of singular Hankel matrices must have a
common annihilator of the same degree or a fixed finite apolar site
set. It does NOT show that (8) occurs as the first canonical piece
of Gamma^4 L for an admissible original lattice.

The later [quartic canonical arithmetic theorem](QUARTIC_CANONICAL_COMMON_ANNIHILATOR.md)
excludes this moving-pencil family from the first canonical piece
of Gamma^4 L for an integral unimodular binary source. If its
middle catalecticant vanishes identically, that piece has a common
reduced apolar scheme of length at most two. The arbitrary-space
counterexample (8) remains valid; the exclusion uses the additional
integral saturation and canonical slope bounds.

The Wronskian can detect a jet even without a common polynomial
factor or a contained power. For example put

    S_1=span_K{X^3Y, X^4+Y^4}.

Its gcd is one. It contains no nonzero fourth power: a power with
both coordinates nonzero has a nonzero X^2Y^2 coefficient, whereas
an axis power is excluded by the equal endpoint coefficients.
Nevertheless

    W_(S_1)=X^2(X^4-3Y^4)                                  (10)

with the convention (2), so the X direction is retained. It is
the depth-two jet supplied by X^3Y. A generic member
aX^3Y+b(X^4+Y^4), with ab!=0, has middle determinant
-a^2 b/16!=0, so a generic acquired basis need not pass the
degree-at-most-two apolar rule. This compares those particular
tests; it does not claim that every other covariant, including
the Hessian, misses the example.

The converse complementarity is equally explicit. For j=1 and
F=X^k+Y^k, the Wronskian is F itself, so it misses both axis sites.
For k>=3 the apolar generator xi eta recovers both. Merely having
nonzero projections into hidden jet summands is not the individual
intersection condition (4). The Wronskian and apolar rules can be
run together, with their distinct coverage hypotheses retained.

## Why an irreducible extension site is not an original cut

Suppose an apolar factor has an affine root t of degree e>1 over K,
and put E=K(t). Its site line is E(1,t) in E^2. Then

    E(1,t) intersect K^2 = {0}.                             (11)

A nonzero K-vector on that line would express t as a ratio of
K-coordinates. Equivalently, the irreducible homogeneous factor
has no nonzero zero in K^2. Norming the extension line equation
therefore gives a polynomial with no original nonzero direction,
rather than a minimum-preserving union of original lines.

Taking the whole K-defined linear span has the opposite problem:
the conjugate site lines include at least two distinct lines, so
their K-defined span is all K^2. The trace version is exact as well:

    E --> K^2,
    alpha |--> (Tr_(E/K)(alpha), Tr_(E/K)(alpha t))          (12)

is surjective. Otherwise a nontrivial K-linear relation between the
two coordinates would, by the nondegenerate trace pairing, give
a+b t=0 with a,b in K, a contradiction. Thus tracing all multiples
of one extension site does not produce a proper original K-subspace.
Tracing a selected vector can give a candidate, but no minimum or
energy guarantee follows from apolarity alone.

There can still be full-rank arithmetic restrictions in the trace
image of an explicitly chosen integral site lattice. Equation (12)
does not erase such congruences or give their energy readout for
free. Nor does it exclude metric-dependent, nonlinear, or mixed-Galois
constructions. A general field E=K(t) need not satisfy the dyadic
cyclotomic or CM-order contract of the original unary solver;
one cannot silently invoke that solver on the extension site.

This does not prohibit exact minimum transfer. When [E:K]=2, pulling
the original lattice and metric back through the trace isomorphism (12)
preserves every vector and energy at unchanged ordinary dimension.
For a free unimodular canonical quartic pair, the antiunitary gives the
stronger [CM-order reinterpretation](QUADRATIC_SITE_MINIMUM_TRANSFER.md):
the sites are orthogonal and the transported metric is a positive
Hermitian trace metric. Its exact minimum decodes to an original minimum.
Optimization over that actual order-lattice remains unpriced. Full-rank
trace obstructs a proper linear cut, not these exact transfers.

The earlier [finite Hankel rigidity theorem](../../FINITE_HANKEL_RIGIDITY.md)
does use extension sites and traces constructively, but it has the
extra Galois-decimation identity relating its sequence entries.
An arbitrary acquired binary tensor coefficient sequence has no
such identity merely because its coefficients belong to K.

## Exact cost and original-line verification

The Wronskian is acquired from the written basis of S by derivatives
and a univariate polynomial determinant. Its degree is
w=j(k-j+1)<= (k+1)^2/4, and derivative coefficients have
O(k log(k+1)) bits beyond those of the input. Polynomial determinant
arithmetic, homogenization and number-field factorization have
polynomial cost in n,k,j and the written bit length, with an absolute
bit exponent. No search over possible site fields or decompositions
of S is needed. Every K-linear factor is processed, and non-splitting
factors are not treated as original directions.

For a flattened tensor image, first acquire an independent basis of
its image by field linear algebra. The size and expansion cost of
that tensor remain charged. A quasipolynomially acquired explicit
bank of polylogarithmic degree therefore has quasipolynomial total
Wronskian readout cost, with fixed polynomial dependence on original
bits. This statement concerns a supplied or independently acquired
bank; it is not a new bank-acquisition guarantee.

On each of at most w candidate K-lines, intersect and saturate in
the ORIGINAL marked lattice, using its original metric. This works
for nonfree modules and arbitrary invariant positive metrics. For
the constant-profile-six objective, the existing
[binary-line realization](BALANCED_TENSOR_WEAK_WORD_READOUT.md#a-supplied-binary-relation-has-a-polynomial-profile-six-readout)
uses at most two ideal allocations at the known primes two and
three, followed by the deterministic polynomial prescribed-generator
algorithm. Original membership and the Hermitian profile are then
checked exactly. A more general line objective needs its own priced
realization theorem; factoring W_S does not solve arbitrary unary
SVP without such an interface.

Each failed or false factor is included in the displayed cost. A
verified original word is a sound positive output. If no factor
realizes the desired profile, the rule is inconclusive unless a
separate theorem has proved that some realizing direction satisfies
(6) in the acquired space. No such uniform canonical-source or
minimum-capture theorem is asserted here.

## Prior work and review

This is a classical Wronskian/linear-series construction, composed
with the repository's exact field and original-line readout. The
primary paper by Abdesselam and Chipalkatti defines binary Wronskians
and records their nonvanishing criterion and covariance context in
Section 1.4; that section was inspected directly.
[On the Wronskian combinants of binary forms](https://arxiv.org/pdf/math/0507488)
The proofs of (2)--(7) above are included to fix the homogeneous
normalization, direction convention and precise jet condition used
in this operation.

The repository already uses Wronskians to certify polynomial rank
in [general unknown-window steps](../../GENERAL_UNKNOWN_WINDOW_STEPS.md),
and [Frobenius binary frames](../../FROBENIUS_BINARY_FRAME.md) already
price direct Veronese intersection when actual powers lie in an
acquired image. The newer
[Hessian/apolar readout](HESSIAN_AND_APOLAR_TENSOR_READOUT.md)
prices mixed-site jet recovery. This note adds the explicitly priced
ramification-direction rule and its excess-jet-intersection coverage,
while preserving those earlier operations and their separate source
conditions.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS. Only this new analytic
note was edited. No mathematical
execution, source call, experiment or historical replay was performed.
