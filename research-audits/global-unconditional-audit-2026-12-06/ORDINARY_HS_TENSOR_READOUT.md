# Original readout and positive marked operators from ordinary HS tensors

**Review status: FINAL / FROZEN.** Author, root, Socratic peer and proof
auditor completed full saved working-proof and final repository-copy
reviews through (11), including Section 4a: all PASS.
No mathematical program, experiment, verifier, build or replay is used.
Existing published sources remain unchanged.

A supplied nonzero integral symmetric tensor of Hilbert--Schmidt norm
at most C gives the COMPLETE original unary ball through energy B in
2^{O((1+BC^2)log^2(2n))} times a fixed polynomial in the written input,
tensor and cap bits. This composes the prior ordinary support anchor
with a linear Fourier reading; no tensor purity or exact minimality is
required. The tensor itself is still supplied.

A bounded dual-support frame also lists the COMPLETE original cap-B ball
inside W=K im(F), in arbitrary ring rank. If W is the whole ambient space,
this is the whole original ball. This checkable coverage condition is
not automatic.

The same data acquire a positive semidefinite R-linear endomorphism,
controlled spectral data, and exact original range/kernel intersections. A separate
E-type composition gives cap-preserving ordinary readout when HS^2<=43.
Single-tensor projector gluing is numerically bounded, but its remaining
kernel optimization and a general useful orbit decomposition are not
thereby priced. No global minimum algorithm is asserted.

## 1. Original coordinates and the Gram-square orbit

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta_(2n)], and let L be a
positive integral projective R-lattice of ring rank r. In its original ordinary integer
basis, write N=rn, G for its positive integral Gram and J for the
integral scalar action, so J^n=-I and J^T GJ=G. Supply a nonzero
symmetric integral matrix F. Write H for the recovered field Hermitian
form, with q_L(x)=av_K H(x,x). The numerical caps B,C below are written
positive integers. Put

    F_j=J^j F(J^j)^T, Q_j=F_j G, 0<=j<n,
    E=HS_G(F)^2=tr_Q((FG)^2).                                (1)

Each Q_j is an integral G-selfadjoint endomorphism of the ORIGINAL L.
It need not be R-linear. They satisfy Q_j=J^j Q_0 J^(-j), and their
squared Hilbert--Schmidt norms all equal the positive integer E.
Acquire

    S=sum_j F_j G F_j,     A=S G=sum_j Q_j^2.                 (2)

The tensor S is symmetric, integral and positive semidefinite. The
endomorphism A is integral and G-selfadjoint, and

    b_G(x,Ax)=sum_j q_G(Q_j x)>=0,
    AJ=JA,                 tr_Q(A)=nE.                       (3)

The first equality proves positive semidefiniteness without assuming
any sign for F.
The commutation follows by cyclically shifting the Q_j, since Q_n=Q_0.
Equivalently JSJ^T=S. Thus A is an actual positive semidefinite R-linear
lattice endomorphism, not an operator on an enlarged or saturated lattice.
No inverse of F or of sum_j F_j is used.

## 2. Range, kernel and the primitive residue

Let

    U=sum_j im_Q(Q_j)=sum_j im_Q(F_j)
      =K span_Q im_Q(F).

Selfadjointness and (3) give the exact identities

    ker(A)=intersection_j ker(Q_j)=U^(perp_G),
    im_Q(A)=U.                                               (4)

Both are K-subspaces. Rational kernels, column spaces and integer HNF
acquire the saturated original intersections L intersect U and
L intersect U^(perp_G), with their original metrics and markings.
They do not replace L by their direct sum.

If rho=rank_Q(F), then rank_K(U)<=rho. The existing ordinary integral
tensor determinant argument gives rho<=E: saturating the support gives
an integral rank-rho lattice T and an integral nonsingular coefficient
matrix C, with

    E>=rho(det(G_T)^2 det(C)^2)^(1/rho)>=rho.

This bound is credited to
[BALANCED_TENSOR_WEAK_WORD_READOUT](BALANCED_TENSOR_WEAK_WORD_READOUT.md),
whose ordinary support algorithm already prices numerical low-rank
readout. A bound rho<=B^2 does not price arbitrary-binary-B optimization.

For completeness, diag(F) mod2 belongs to im(F mod2). For v in the
kernel, diag(F)^T v=v^T Fv=0 in F_2, and symmetry identifies the
orthogonal complement of that kernel with the image. Lifting a solution
therefore gives an actual integer vector Fv with the full diagonal
residue. Consequently, if the primitive reduction map sends diag(F)
to a nonzero class a in L/(1-J)L, then L intersect U meets that class.
This statement supplies no cap bound for the intersection.

## 3. A single tensor has bounded projector denominators and gluing

Put T=FG and s=rank_Q(F). Remove the zero roots from its ordinary
characteristic polynomial, writing it as X^(N-s)p(X), with p monic
integral and c=p(0)!=0. Selfadjointness makes T diagonalizable, so

    P=I-p(T)/c

is the G-orthogonal projector onto im_Q(F). It satisfies cP integral.
AM--GM on the squared nonzero eigenvalues gives

    |c|<= (E/s)^(s/2),       s<=E.                           (5)

For the second inequality, their nonzero product is an integer of
absolute value at least one. This is another proof of the prior rank
bound, not a new rank theorem.

Let L_1=L intersect im_Q(F) and L_0=L intersect ker(T). The projection
embeds the original gluing quotient into c^(-1)L_1/L_1, because
cPx belongs to L_1 for every x in L. Therefore

    [L:L_1 direct-sum L_0]<=|c|^s.                           (6)

These sublattices, P and the quotient are acquired by exact linear
algebra and HNF. In a marked primitive-coset query delta+(1-J)L, the
projected affine lattice can also be enumerated modulo 2L_1 in at most
(2|c|)^s cosets, since 2L_1 subset (1-J)L and
P L subset c^(-1)L_1. Lift a representative to x_0 in the original
affine coset. Its corresponding branch is exactly the orthogonal sum

    (P x_0+2L_1) + ((I-P)x_0+((1-J)L intersect ker(T))).

Thus the small support optimization and the residual kernel affine
problem are retained with their ORIGINAL coupling. For HS<=C, these
gluing-enumeration bounds are exp(O(C^4 log(2C))) and hence QP when C
is polylogarithmic. They do not bound the kernel dimension, solve its
CVP, or give it an inherited cyclotomic marking. This is a single-F
projector bound; do not silently apply its small-rank exponent to the
larger orbit range or every later spectral projector.

## 4. Any supplied short HS tensor completes a unary bounded ball

Let T_1=L intersect im_Q(F). Its rank s<=E is ordinary rank. Saturation
is an integer direct summand, and applying an integral retraction in
both slots proves F belongs to T_1 tensor_Z T_1. The determinant/Hermite
argument in the ordinary support prior gives

    mu(T_1)<=sqrt(s) HS_G(F)<=C^2    if HS_G(F)<=C.

Exact SVP in this acquired support returns an ORIGINAL nonzero anchor a
at that cap, in 2^{O(C^2)} poly(written input and tensor bits) time.
Use the exact rational-Gram SVP interface already cited in
[SUBFIELD_HEIGHT_CYCLE_CVP](../../SUBFIELD_HEIGHT_CYCLE_CVP.md),
with the single-exponential dimension bound of
[Micciancio--Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf).
This improves the displayed elementary enumeration cost in the support
prior; it does not improve that prior's anchor-energy estimate.

Now specialize to an ORIGINAL integral unary (I,alpha). For every x
with q(x)<=B, the linear reading U=alpha x bar(a) belongs to R because
alpha I bar(I) subset R. Cauchy--Schwarz gives

    A_K(U)<=sqrt(q(x)q(a))<=C sqrt(B).                       (7)

The existing Fourier-prefix supplier at any integer budget at least
C sqrt(B), followed by x=U/(alpha bar(a)), recovers the COMPLETE
original nonzero ball through B. Every candidate is tested in the
original ideal and Gram; surplus Fourier leaves cause no problem.
The total cost is

    2^{O((1+BC^2)log^2(2n))} poly(input, tensor, cap bits).

All failed prefixes and original tests are included, and the original
bit exponent is fixed. This uses the linear known-anchor reading from
[SYMMETRY_SHELL_MEASUREMENTS](../../SYMMETRY_SHELL_MEASUREMENTS.md)
and [FOURIER_SQUARE_RECOVERY](../../FOURIER_SQUARE_RECOVERY.md).
It assumes no phase correction, selfduality, principal ideal, profile,
primitive residue, tensor positivity, purity or exact HS minimality.
For C=B the exponent depends on 1+B^3. The theorem prices every valid
supplied ordinary HS tensor at those caps, not a mechanism acquiring it.
Arbitrary binary B,C are not made polylogarithmic numerical values.

## 4a. A full support frame prices complete readout in its K-span

The same supplied tensor gives more than one anchor. Write Y for an
integer basis matrix of the saturated support T_1, H_s=Y^T GY and
F=Y C_0 Y^T, where C_0 is integral, symmetric and nonsingular. In the
ordinary dual T_1^#, every vector has form y=Y H_s^(-1)m, m in Z^s.
Consequently

    (FG)y=Y C_0 m in T_1.                                  (7a)

The operator FG is invertible on the support and has operator norm at
most HS_G(F)<=C. Since T_1 is integral, its first Euclidean minimum
lambda_1(T_1) is at least one. Banaszczyk's transference theorem gives
lambda_1(T_1)lambda_s(T_1^#)<=s. The original theorem is
[Banaszczyk, Theorem (2.1), printed page 631](https://paperzz.com/doc/7332762/new-bounds-in-some-transference-theorems-in-the-geometry-of),
with [official publication record](https://doi.org/10.1007/BF01445125).
Here lambda_i denotes Euclidean length, not squared length.

Apply exact SIVP in the acquired rational-Gram dual lattice. The
[Micciancio--Voulgaris algorithm, Corollary 3.3](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf#page=8)
returns s independent vectors y_i of squared lengths at most s^2 in
2^{O(s)} times a fixed polynomial in the written bits. Thus the acquired
ORIGINAL vectors a_i=(FG)y_i span T_1 over Q and satisfy

    q_L(a_i)<=C^2 s^2<=C^6.                                (7b)

This is an SIVP acquisition, not an enumeration whose cost depends on
the possibly much larger number of dual vectors below that radius.
All dual/frame coordinate heights are polynomial in the original and
tensor bits and the cap bits, by exact inverse-Gram bounds.

Select t K-independent a_i spanning W=K im(F), so t<=s<=C^2. For every
x in the ORIGINAL L intersect W with q_L(x)<=B, integrality and
Cauchy--Schwarz give t readings

    U_i=H(x,a_i) in R,       A_K(U_i)<=C^3 sqrt(B).

The Hermitian Gram of this K-basis is nonsingular. Hence the readings
determine a unique x in W by exact K-linear algebra (or the equivalent
conjugate-linear convention). Enumerate the Cartesian product of the
t Fourier-prefix banks, solve for x, and test ORIGINAL membership,
energy and any prescribed primitive residue. This lists the COMPLETE
original cap-B ball restricted to W, with total cost

    2^{O((C^2+t B C^6)log^2(2n))}
        poly(original, tensor and cap bits).               (7c)

All failed reading tuples, membership tests and duplicate outputs are
included. The exponent of the original bit length is fixed. In particular
if W is the whole ambient K-space, a condition checked by linear algebra,
this lists the whole original ball in arbitrary ring rank. For a proper
W it prices range processing, not coverage: the original kernel and
coupled affine branches can still contain every requested word. Section 4
is the sharper unary formula, since one weak anchor already spans that
K-line.

## 5. A low-cap ordinary range theorem from Kitaoka's E-type result

This paragraph needs no marking. For any integral ordinary L, if
F!=0 is symmetric integral and HS_G(F)^2<=43, then the saturated
support T_1 has rank at most 43. It is a lattice of E-type by Kitaoka's
theorem, already used in
[UNIMODULAR_GUARDED_SQRT_SVP](../../UNIMODULAR_GUARDED_SQRT_SVP.md).
The explicit statement is
[Kala--Yatsyna, Definition 4.1 and Theorem 4.2, page 7](https://arxiv.org/pdf/1808.02262#page=7).
In the squared-length convention it implies

    HS_G(F)^2>=mu(T_1 tensor_Z T_1)=mu(T_1)^2.               (8)

An exact fixed-dimensional support SVP consequently returns an original
nonzero vector with q<=HS_G(F), in polynomial written time. In particular
any supplied tensor with HS<=B<=6 gives an original through-B word.
The word need not have the specified primitive residue. At B=mu(L)
it is an original minimum.

There is also an exact global, UNCONSTRAINED tensor-minimum consequence.
If mu(L)<=6, a square of a shortest vector gives tensor norm mu(L).
For an exact nonzero symmetric-HS minimum, (8) forces equality. Kitaoka's
minimum-purity then writes F=u tensor v for minimum vectors in T_1.
Symmetry and their equal lengths force v=+/-u. Thus every such global
minimizer is a signed shortest-vector square. This statement has NO
affine parity constraint and does not supply the tensor optimizer.

## 6. An acquired integral trace profile bounds every eigenvalue

Because A preserves the projective R-lattice, its K-characteristic
polynomial has coefficients in R. This can be checked in an integral
basis at each finite prime; the coefficient integrality is global.
Put

    tau=tr_K(A) in R intersect K^+.

At every complex embedding A is a positive semidefinite Hermitian
operator. Since A is nonzero over K, its rank remains nonzero at every
embedding. Hence tau is totally positive, and (3) gives

    av_K(tau)=E.                                             (9)

The actual coefficients of tau are acquired by rational K-linear
algebra. Their sum of absolute values, L_tau, is a computed integer
and bounds the house of tau. Every embedding eigenvalue of A therefore
lies in [0,L_tau]. The prior
[Cohen positive-profile bound](COHEN_SPARSE_POSITIVE_PROFILES.md)
gives

    L_tau<=exp(O(E^4 log^8(2E))).                            (10)

Thus a supplied HS_G(F)<=B yields a uniform dimension-independent
embedding-eigenvalue bound for each FIXED numerical B. The operation
uses the computed L_tau, not an unspecified constant or a new profile
listing oracle. It does not make the bound small at arbitrary binary B.
For example, the kth characteristic coefficient has house at most
binomial(r,k)L_tau^k. These are controlled acquired spectral data,
not a promised small discriminant or passing contraction gate.

## 7. Spectral subspaces and their original gluing

The squarefree minimal polynomial of A over K and the algebra K[A]
are acquired by exact linear algebra and number-field factorization.
Its degree is at most r; it may equal one. Factoring that polynomial
gives the rational spectral projectors by Bezout identities. Their
images are orthogonal K-subspaces, including the zero eigenspace when
present. Their intersections with ORIGINAL L, and the finite gluing
quotient of their sum in L, are acquired by integer normal forms.
Acquiring that finite quotient does not bound its numerical size or
price its complete enumeration.

The order R[A] is an acquired integral involution-stable order in K[A].
The actual multiplier order of L inside this algebra can also be
acquired by linear integrality constraints. For an arbitrary integral
input, no adjoint-stability assertion for this larger multiplier order
is made; selfduality supplies that additional assertion when applicable.
Neither order construction gives a short word by itself.

The supplied below-cap glued control in
[the orbit-range control](PRIMITIVE_HS_ORBIT_RANGE_AND_KERNEL.md)
has no target word through its cap in U, while its complementary kernel
is exactly the useful original K-line. The published
[HS control](PRIMITIVE_HILBERT_SCHMIDT_COUNTEREXAMPLE.md)
instead supplies useful integral coefficient projectors. These examples
justify retaining both sides of (4) and the original gluing. They do
not prove a useful spectral block exists for every exact HS minimizer.

## 8. Pure squares, scalar output and written costs

For a genuine F=xx^T, let q=q_L(x) and h=H(x,x). The orbit identity
in the original K-line gives

    A|_(Kx)=q M_h,       A|_((Kx)^(perp))=0.                 (11)

Indeed Q_j^2=q Q_j, and sum_j Q_j sends ax to ahx by normalized
trace orthogonality in the dyadic power basis. Here M_h denotes
multiplication by h. In particular the field trace is qh and its
average is q^2, as required by (9).

For ring rank one EVERY R-linear A is scalar multiplication by its
acquired field trace. Its positive profile is already among the prior
bounded-profile possibilities. The new operation does not then produce
a proper subspace. Scalar output is also possible in higher rank.
Retain the raw tensor and full orbit; their extra algebra may contain
information discarded by (2), as the published block example shows.

Forming (1)--(6) and (9), the trace profile, all stated rational subspaces
and integer intersections has polynomial cost in N and the original and
supplied tensor bit lengths. The field characteristic/minimal polynomial
and its exact factorization have polynomial written cost as well.
Products involve at most n explicit orbit matrices; powers of J and
their coefficients have polynomial height. All numerical quotient sizes
and hypothetical later enumeration costs remain separate.

If F is an EXACT HS minimizer in a promised positive primitive class,
a valid word x supplies the competitor xx^T, so HS_G(F)<=q(x)<=B.
The preceding acquisition therefore applies with E<=B^2. Exact
minimality is not used by the unary ball completion or the orbit operator.
Beyond the explicit low-cap consequence, no minimum-bearing proper
spectral subspace or capped-class solution is inferred. The single-F
glue bound leaves the residual kernel problem intact. No tensor supplier
or global minimum algorithm is inferred.
