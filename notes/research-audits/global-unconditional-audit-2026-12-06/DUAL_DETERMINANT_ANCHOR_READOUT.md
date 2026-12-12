# A determinant functional adapted to an original binary anchor

Author, root, proof auditor and results auditor completed full saved
working-proof and final repository-copy reviews through (8), including
the actual contracted core and supplied-frame corollary: all PASS.
The mathematical body is frozen for the reviewed publication batch.
Promotion changed only relative links and factual review status.
No mathematical program, experiment, verifier, build, import or replay.
No prior frozen mathematical source or publication checkout is changed.

An acquired ordinary short tensor supplies an original anchor. On a
possibly NONFREE positive integral binary input, isometric descent of the
dual determinant line supplies a second integral reading. The lower-field
metric is chosen using the first anchor, giving a linear, rather than
quadratic, dependence on the measured descent degree in the readout cap.
This composes existing descent, exact low-dimensional SVP and known-anchor
Fourier readout. It supplies neither the original tensor nor a uniform
bound on that descent degree.

## 1. Input and the actual dual determinant line

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta_(2n),
and let (L,H) be a positive
integral projective R-lattice of ring rank two. The supplied
data are its ordinary integral basis, Gram and scalar marking. H is
linear in its first argument and q(x)=av_K H(x,x).

The determinant line D=exterior_R^2 L has its determinant Hermitian
metric. Define D^vee=Hom_R(D,R), with the dual metric. This is the
LINEAR dual line of integral determinant functionals, not the embedded
Hermitian dual lattice inside D. In a rational volume chart write

    D=(I,d_omega),
    D^vee=(A,beta)=(I^(-1),d_omega^(-1)),
    P_D=d_omega I bar(I) subset R,
    beta A bar(A)=P_D^(-1),
    vol(D^vee)=Norm(P_D)^(-1/2)<=1.                       (1)

The first inclusion follows from determinant pairings of original words;
the second identity follows by inversion. Here vol is the square root
of the ordinary Gram determinant. Thus D^vee is an acquired positive
RATIONAL unary input of covolume at most one, and need not be integral.
The chart, ideal and metric are computed by rational field linear
algebra and integer normal forms. No free determinant generator is
required. For u in D^vee its norm profile will be denoted
eta=H_(D^vee)(u,u), a totally positive scalar when u is nonzero.
If L is selfdual then P_D=R and D^vee is integral selfdual as well.

## 2. Direct isometric descent and control of the dyadic residual

Test the standard dyadic subfields E=Q(zeta_(2e)), e=2,4,...,n. For
s=n/e>1, let rho generate Gal(K/E). The existing hidden-subfield test is

    (v)=A/rho(A),  v bar(v)=rho(beta)/beta.                (2)

First test the necessary ideal identity
(A/rho(A)) bar(A/rho(A))=(rho(beta)/beta)R, rejecting an incompatible
degree before the prescribed-generator call. Compatibility is automatic
in the selfdual case but need not hold in general. Test success and
failure in the established polynomial written bit cost. The existing
recognizer accepts rational Gram matrices. Equivalently one may clear a
common positive rational denominator and unscale afterward: the ratio
rho(beta)/beta and all isometry tests are unchanged, and only the
denominator's written bits are charged. At e=n the test is trivial.
Retain the first successful degree e, or use any supplied passing one.
This is a measured input parameter.

Here is the standard descent construction. N_(K/E)(v) is an algebraic
integer unit of absolute square one, hence a root of unity. Norms of
roots of unity from K onto E are
surjective: N(zeta)=(-1)^(s+1)zeta_E is a primitive 2e-th root. An at most
2n phase search adjusts v to norm one. Hilbert 90, implemented by rational
linear algebra, gives nonzero c with c=v rho(c). Therefore

    gamma=beta c bar(c) in E^+,
    c^(-1)A is rho-stable.                                (3)

At odd primes the tower is unramified, so the stable ideal descends.
At the unique dyadic prime pi, write its remaining exponent modulo s
as r, 0<=r<s. The usual acquired chart is A=c pi^r J R, for a fractional
E-ideal J, with metric gamma. Relative trace makes its scalar extension
an orthogonal sum of s copies of the lower metric. Multiplication by pi^r
has ordinary determinant Norm(pi)^r=2^r. Hence

    A=c pi^r J R,
    vol(A,beta)=2^r vol(J,gamma)^s,
    vol(J,gamma)<=1.                                      (4)

The chart is acquired and verified by contraction and extension in the
existing recognizer, without ideal factorization. For e=n take c=1,
J=A, gamma=beta and r=0.

An actual lower-field core avoids losing a scalar factor at r>0.
Put V_0=gamma J bar(J). Since P_D is integral, (1) gives

    V_0 R (pi)^(2r)=P_D^(-1) superset R.

Thus all odd-prime valuations of V_0 are nonpositive. Its valuation at
the unique dyadic prime p_E is even: gamma belongs to E^+, while J bar(J)
has twice the valuation of J. At that prime
s v_(p_E)(V_0)+2r<=0. If r>0, evenness forces v_(p_E)(V_0)<=-2.
Consequently the acquired ideal

    J_0=J if r=0, and J_0=p_E J if r>0,
    gamma J_0 bar(J_0) superset O_E

always has covolume at most one in metric gamma. Moreover
J_0=(pi^r J R) intersection E: at two this is the ceiling of r/s,
and at odd primes the ideal is already extended. In particular
c J_0 subset A, so its elements give ACTUAL determinant functionals.
This core is acquired directly by contraction; p_E is the known
principal prime (1-zeta_(2e)), and no prime factorization is needed.

In the SELFDUAL case, localizing beta A bar(A)=R gives

    s v_E(gamma)+2r+2s v_E(J)=0.

Because gamma belongs to E^+, and E/E^+ is totally ramified of degree
two at two, v_E(gamma) is even. Thus 2r is divisible by 2s, forcing
r=0. In that case A=c J R and gamma J bar(J)=O_E, so the lower line
is integral selfdual. We retain r in the general case below.

This is the direct weighted-line test in
[BOUNDED_PROFILE_DESCENT](../../BOUNDED_PROFILE_DESCENT.md)
and [block descent](../../../manuscripts/dyadic-decoding/block-descent.tex).
The same root-phase/Hilbert-90 and dyadic-valuation argument is already
used in [phase-quotient descent](PHASE_QUOTIENT_SMALL_SUBFIELD_SUPPLIER.md).
This is a specialization of those acquisition procedures, not a new
normalization theorem.

## 3. Choose the functional using the acquired anchor

Supply a nonzero original anchor a in L, with T=q(a), and put
h_a=H(a,a). Define

    h_E=Tr_(K/E)(h_a)/s.

Normalized trace in this standard tower is coefficient projection:
it kills zeta^j unless s divides j, and sends zeta^(s j) to zeta_E^j.
Thus h_E belongs to O_E, is totally positive, and av_E h_E=T.

Run exact ordinary SVP in the e-dimensional rational lower lattice
(J_0,gamma h_E). Its ordinary Gram determinant is
vol(J_0,gamma)^2 Norm_(E/Q)(h_E)<=Norm_(E/Q)(h_E). Minkowski's cube
bound followed by arithmetic--geometric mean gives a nonzero output z
with

    av_E(gamma z bar(z) h_E)
      <=e Norm_(E/Q)(h_E)^(1/e)<=e T.                    (5)

Exact SVP costs 2^{O(e)} times a fixed polynomial in the written lower
Gram, using the established rational-Gram interface to
[Micciancio--Voulgaris](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf).
Transport z to the ACTUAL integral determinant functional u=c z in A.
Its norm profile eta=gamma z bar(z) lies in E. Conditional trace gives

    av_K(eta h_a)=av_E(eta h_E)<=e T.                      (6)

No house bound on eta is required. The weighting is applied only to
the acquired e-dimensional selection problem, not to the original L.

For comparison, unweighted SVP in (J_0,gamma) gives q<=e and
house(eta)<=e^2. Equation (6) instead
adapts the functional to the actual anchor and improves the final cap.

## 4. Two integral readings recover the complete original ball

For every original x with q(x)<=B, take

    r_1(x)=H(x,a),  r_2(x)=u(x wedge a).

Both belong to R. Cauchy--Schwarz for r_1 and Hadamard for the wedge,
followed by Cauchy--Schwarz across embeddings and (6), give

    A_K(r_1)<=sqrt(B T),
    A_K(r_2)<=sqrt(B av_K(eta h_a))<=sqrt(e B T),       (7)

where A_K(y)=av_K |y|. Their K-linear kernels are a^perp and Ka,
which intersect only in zero. Enumerate the two complete integral
Fourier supersets at ceilings of these budgets, invert their two-by-two
linear system for every pair, and check ORIGINAL membership and ORIGINAL
energy. This lists the complete original cap-B ball, including all phases
and profiles; zero may also be appended directly. All failed candidates
are charged. No image ideal or gluing quotient is enlarged or enumerated.

The underlying geometry and the unit-functional case are already in
[SYMMETRY_SHELL_MEASUREMENTS, One known vector in ring rank two](../../SYMMETRY_SHELL_MEASUREMENTS.md).
The complete integral reading banks are the prior
[Fourier supplier](../../FOURIER_SQUARE_RECOVERY.md).
The present composition acquires a functional on a possibly nonfree
determinant line, without requiring unit norm, and selects it using the
anchor metric to obtain the bound (6).
No strict separation from every prior algorithm is asserted.

In the SELFDUAL case there is also an actual original-frame interpretation.
Selfduality gives
the unique conjugate-linear map kappa_u with
H(v,kappa_u x)=u(x wedge v). Integrality of the right side makes
kappa_u(L) subset L. In a rational diagonal Hermitian chart,

    H(x,kappa_u x)=0,
    H(kappa_u x,kappa_u x)=eta H(x,x),
    kappa_u^2=-eta Id.

Thus a,kappa_u a are independent ORIGINAL anchors, with energies T and
at most eT. Outside selfduality this map need not preserve L; no second
original anchor is asserted there. The direct algorithm only uses the
integral functional readings and does not construct kappa_u.

### A supplied codimension-one frame in arbitrary ring rank

The same argument works for any positive integral projective L of ring
rank k>=2 when k-1 independent ORIGINAL anchors a_1,...,a_(k-1) are
supplied. Use D=exterior_R^k L and its linear dual. Put

    w_A=a_1 wedge ... wedge a_(k-1),
    h_A=H_(exterior^(k-1))(w_A,w_A)=det(H(a_i,a_j)),
    Q_A=av_K h_A.

This is a positive integral profile. Weight the acquired core J_0 by
the normalized relative trace of h_A instead of h_a. The same proof
supplies an actual integral functional u with av_K(eta h_A)<=e Q_A.
The k readings H(x,a_i) and u(x wedge w_A) have squared mean-absolute
budgets B q(a_i) and e B Q_A. Their common kernel is the intersection
of the frame's orthogonal complement with its span, hence zero. Thus
complete original cap-B readout costs

    2^{O(e+(1+B sum_i q(a_i)+e B Q_A)log^2(2n))}
      poly(all written input and frame bits).

Every candidate tuple is inverted and checked as before. Q_A is an
exact acquired parameter and can involve large profile moments; small
individual anchor energies alone are not asserted to make it small.
No codimension-one frame acquisition is supplied here. The binary case
is sharper because Q_A=q(a) exactly.

## 5. Supplied-HS interface, full costs and remaining scope

Suppose a nonzero ordinary symmetric integral tensor F is supplied with
HS norm at most C, where B,C>=1 are written numerical bounds. The prior
[ordinary HS readout](ORDINARY_HS_TENSOR_READOUT.md)
acquires a nonzero original anchor with T<=C^2 by exact SVP in its
saturated ordinary support, of dimension at most C^2. This costs
2^{O(C^2)} times a fixed polynomial in the original and tensor bits.
It does not assume purity, minimum attainment, primitive parity or that
the field range of F contains a target word.

Combining this with (2)--(7), complete original cap-B readout costs

    2^{O(C^2+e+(1+e B C^2)log^2(2n))}
      poly(original bits + tensor bits + cap bits).          (8)

Since B,C>=1, the lower-order exponent terms can be absorbed into
O((1+e B C^2)log^2(2n)). The exponent of the written input length is
absolute. All unsuccessful descent tests, root-phase trials, lower SVP,
Fourier prefixes, candidate pairs and original checks are included.
The at most log_2 n recognition calls have polynomial output height.
The exact anchor and functional outputs have polynomial coordinate
height by their radius bounds and the acquired inverse Gram matrices.
The fractional chart operations and final linear inversions use only
polynomial written heights. No exponent on original input bits depends
on B,C or e.

In particular B,C,e polylogarithmic in n give a quasipolynomial complete
readout from the supplied F. A supplied arbitrary anchor of known T can
instead be used directly, with the corresponding eBT reading bound.
For a free selfdual binary input the determinant line admits a unit
functional, and the prior known-anchor theorem already bypasses Schur
correction with no descent gate. Here neither original freeness nor
selfduality is required for the direct two-reading theorem.

The measured degree always satisfies e<=n; it is not proved uniformly
small on positive original queries. In the selfdual case, canonical unitary
transport changes the dual line to a coefficient-metric unitary ideal U if desired.
Passing to its phase quotient U^(-2) does not improve the recognized
degree, by [power invariance](PHASE_CORRECTOR_REDUCTION_AND_POWER_INVARIANCE.md), Section 4.
Neither the present construction nor that comparison acquires F on
every input. The original metric can be arbitrary integral and B may be
written in binary, but (8) depends on the NUMERICAL B and C, not just
their bit lengths. The unrestricted global SVP goal remains open.
