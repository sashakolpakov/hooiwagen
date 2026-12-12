# Full mixed-Galois tags: small-field recovery, averaging, and phase-test collapse

**Review status:** author, root, Socratic peer and results auditor completed
full saved reviews of the revised working proof and final repository
copy through (10), including the Section 5 companion qualification,
all PASS. The mathematical body is frozen.
No mathematical program, experiment, verifier, build or replay was run.
Frozen repository files are unchanged.

A supplied full mixed-product matrix of an original word determines an
original rational subspace of dimension at most four. Exact affine CVP
there recovers a specified primitive residue in polynomial written time,
even for an arbitrary binary energy bound. Averaging over real Galois
generators guarantees one such matrix has squared tensor energy at most
the square of the original word's energy.

These are supplied-reading and existence statements. The tempting unary
unitary-phase acquisition criterion below is EXACTLY the already-priced
square criterion. It does not acquire a new input family, and the older
square supplier has the better B^2 rather than B^4 exponent.

## 1. Original input and automorphisms

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta, and let L be
an integral positive projective R-lattice of ring rank r. A written
rational chart identifies V=K tensor_R L with K^r. Its Hermitian form
is H, with original squared energy q(x)=av_K H(x,x). The original
integer basis, action, metric and coordinate maps are retained.

Put N=n/2, j for complex conjugation, and tau(zeta)=zeta^5. Choose

    sigma=j^epsilon tau^c,  epsilon in {0,1}, c odd modulo N.     (1)

Its restriction generates Gal(K^+/Q), its order is N, and

    K^{<sigma^2>}=E=Q(zeta_8),  [E:Q]=4.                       (2)

The same facts hold for rho=sigma^k whenever k is odd. At n=4,
sigma^2=1 and E=K. Requiring only order N would incorrectly permit
sigma=j at n=4, so the real-generator condition (1) is essential.

## 2. One full mixed-product matrix gives an original affine readout

For a nonzero original word x, the full field-valued matrix is

    Z=x rho(x)^T,  Z_ij=x_i rho(x_j),  rho=sigma^k, k odd.

Choose a nonzero diagonal pivot p=Z_bb and form w_i=Z_ib/p. On a
genuine matrix, x_b is nonzero, w_b=1 and w_i=x_i/x_b. Given any
nonzero p, acquire by rational linear algebra

    U_p=ker_Q[rho^2-(rho(p)/p)Id] subset K.                     (3)

For p=x_b rho(x_b), the identity rho(p)/p=rho^2(x_b)/x_b puts
x_b in U_p. If z_0 is any nonzero solution, quotients of solutions
are fixed by rho^2, and conversely multiplication by such fixed elements
preserves the equation. Thus U_p is either zero or z_0 E. Hence

    U=w U_p subset V,  dim_Q U<=4,  and x in U for genuine Z.   (4)

Try at most r diagonal pivots. A supplied matrix without a nonzero
diagonal is rejected. For arbitrary invalid matrices every computed
space still has dimension at most four; the later original checks do
not assume that the supplied matrix actually factors.

Let a be a specified NONZERO class in L/pi L and B>=1 a binary integer.
Rational kernels and integer linear algebra decide and acquire

    U intersect (a+pi L)=v_0+Lambda,
    Lambda=U intersect pi L.                                  (5)

If nonempty, Lambda has rank dim_Q U<=4. Exact ordinary CVP in Lambda
with target -v_0 and the restricted ORIGINAL rational Gram finds a
minimum-energy point of this affine intersection. It has polynomial
written cost in the original data, supplied matrix and binary B. If
the genuine x lies in this residue and has q(x)<=B, the returned point
also has energy at most B. The nonzero residue excludes zero. Always
check original membership, residue and energy. A returned point need
not reproduce Z: it is still a valid answer to the original query.

The algorithm has the same polynomial bound on all invalid supplied
matrices and does not need a primitive-minimum promise. If only a
nonzero original minimum is sought from a tag of such a minimum,
fixed-dimensional SVP in U intersect L also suffices. This retains
the ORIGINAL lattice and metric; L is not asserted to descend to E.

The exact rational-Gram CVP interface is already used in
[SUBFIELD_HEIGHT_CYCLE_CVP](../../SUBFIELD_HEIGHT_CYCLE_CVP.md).
[Micciancio--Voulgaris, abstract and Section 1](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)
provides deterministic exact CVP with single-exponential dimension cost;
the dimension here is at most four. All kernels, affine intersections
and induced Gram matrices have polynomial written bit size. There is
no unpriced unary number-field optimizer in (5).

A FULL matrix has r^2 field entries, each with n rational coordinates.
It is not one scalar reading. The supplied-component semilinear method
is closely related to
[ORBIT_FREQUENCY_LINE_READOUT](../../ORBIT_FREQUENCY_LINE_READOUT.md)
and [SLOPE_IDEAL_DESCENT](../../SLOPE_IDEAL_DESCENT.md).
The particular sufficient mixed matrix and original affine recovery
are recorded here; no orbit span or mixed matrix is acquired by (3).

## 3. Exact averaging with no profile-house bound

Let h=H(x,x), whose real conjugates are positive. Index the N real
embeddings by the cyclic group generated by sigma and denote the values
by h_a, a in Z/N. Let S_0 and S_1 sum these values over even and odd
indices. The product tensor metric H tensor sigma^k(H) assigns Z_k
the squared energy av_K(h sigma^k(h)). Counting all ordered pairs of
opposite parity gives

    (2/N) sum_{k odd} av_K(h sigma^k(h))
       =4 S_0 S_1/N^2
       <=((S_0+S_1)/N)^2=q(x)^2.                              (6)

All complex embeddings give the same normalized average as the real
ones. At N=2 the sum has one term and the identity still holds.
Thus every original q(x)<=B word has a full mixed-product matrix of
squared tensor energy at most B^2 for at least one odd k. The acquired
bank of all these automorphisms has polynomial size, but the good k
and the corresponding matrix are not supplied by this averaging proof.
No estimate on the house or higher moments of h is used.

For a selfdual unary source (I,alpha), the product ideal
M_k=I sigma^k(I), with weight beta_k=alpha sigma^k(alpha), is also
selfdual, and p_k=x sigma^k(x) has precisely this weighted squared
energy. For a general integral unary source put

    P=alpha I bar(I) subset R.

Then beta_k M_k bar(M_k)=P sigma^k(P) subset R. The product ideal
and its integral metric are acquired, but a short element of that ideal
has not been acquired merely by proving that a particular p_k is short.

## 4. The tempting scalar phase route and its exact collapse

For a unary input, set M=I sigma(I). Suppose the established
prescribed-generator test returns t with

    (t)=bar(M)/M,  t bar(t)=1.                                 (7)

For odd k, alternating products telescope:

    M_k=product_{a=0}^{k-1} sigma^a(M)^{(-1)^a},
    t_k=product_{a=0}^{k-1} sigma^a(t)^{(-1)^a},
    (t_k)=bar(M_k)/M_k,  t_k bar(t_k)=1.

Consequently the existing squared phase measurement

    u_k=t_k beta_k (x sigma^k(x))^2

is integral, because t_k beta_k M_k^2=P sigma^k(P) subset R, and
has mean absolute value av_K(h sigma^k(h)). Equations (6)--(7)
would therefore allow a Fourier-prefix list at B^2, field square roots,
and (3)--(5), at cost 2^{O((1+B^4)log^2(2n))} poly(input bits).
Full unary-ball output is also priced: each original dimension-four
intersection has integral metric, so LLL through B enumerates only
B^{O(1)} candidates. Every attempted prefix, root and original test is
charged. These statements are correct but the recognized family is old.

To see this, put c=[bar(I)/I] in Cl(K). Equation (7) implies
(1+sigma)c=0 and hence sigma^2 c=c. The fixed field is E=Q(zeta_8).
Its class number is one: the degree-four Minkowski bound is
24/pi_math^2<3 (pi_math here is the real circle constant), and the
only possible norm-two prime is the principal dyadic prime.

The extension K/E is cyclic and has exactly one ramified prime, the
dyadic prime, with ramification index [K:E]. There is no infinite
ramification. Chevalley's ambiguous class formula therefore gives

    |Cl(K)^{Gal(K/E)}|
      =h(E) [K:E] / ([K:E] [O_E^*:O_E^* intersect N_(K/E)K^*])
      =1 / [O_E^*:O_E^* intersect N_(K/E)K^*]=1.                (8)

The last equality follows because the left side is a positive integer.
For K=E the conclusion is simply h(E)=1. The displayed standard formula
and its proof are in
[MIT 18.785, Lecture 24 (2021), Theorem 24.11, page 6](https://math.mit.edu/classes/18.785/2021fa/LectureNotes24.pdf).
Thus c=0 directly; full dyadic class-number oddness is unnecessary here.

If (a)=bar(I)/I, then a bar(a) is a totally positive real unit.
Every such unit in this real dyadic tower is a real-unit square. For
completeness, 1+theta for theta=zeta+zeta^{-1} has norm -1 for n>=4:
the minimal-polynomial recursion for theta, T_(2d)=T_d^2-2, gives
T_d(-1)=-1. The unit's signature
has odd weight, whose cyclic translates span all signatures over F_2
because the real degree is a power of two. Dirichlet's unit theorem
then makes the positive signature kernel precisely the unit squares.
This is the existing argument in
[PRESCRIBED_NORM_HARDNESS, the unit-signature paragraph](../../PRESCRIBED_NORM_HARDNESS.md).
Dividing a by a suitable real unit therefore gives gamma with

    (gamma)=bar(I)/I,  gamma bar(gamma)=1.                      (9)

Conversely (9) gives (7) by t=gamma sigma(gamma). Hence the tests
(7) and (9) are EXACTLY EQUIVALENT. This remains true without unary
selfduality or principality of I. The recognized family is the original
unitary square-normalization family, not necessarily only the free one.

The established
[FOURIER_SQUARE_RECOVERY](../../FOURIER_SQUARE_RECOVERY.md)
already uses gamma alpha x^2 in R, whose mean absolute value is q(x).
It lists the complete ball through B at the BETTER cost

    2^{O((1+B^2)log^2(2n))} poly(written input bits).            (10)

Thus the alternative B^4 composition adds neither an acquired family
nor an improved search cost. It is retained only to identify precisely
where the proposed acquisition upgrade collapses to the prior.

## 5. Remaining positive-only acquisition question

Equations (3)--(6) are valid for every original projective ring rank and
arbitrary binary B: a genuine supplied full matrix gives polynomial
original affine readout, and some real-generator product has energy at
most B^2. A proposal rule that hits one such useful full matrix with
inverse-quasipolynomial probability, at quasipolynomial written cost on
ALL calls, would suffice after amplification and exact original checks.
No empty-instance certificate is required.

Neither a uniform matrix supplier nor a uniformly affordable scalar
correction for every input has been proved. The prior
[SHORT_GALOIS_CLASS_RELATIONS](../../SHORT_GALOIS_CLASS_RELATIONS.md)
already gives useful other sparse operators on some classes, and also
a bounded-minimum family requiring weight Omega(n/log n) for that
particular global monomial phase strategy. For weight s, the profile
moment av(h^s) cannot in general be replaced by (av h)^s without an
averaging argument compatible with the relation. These scoped facts do
not rule out other corrections, mixtures, or input-derived matrix banks.

The companion
[phase-quotient supplier](PHASE_QUOTIENT_SMALL_SUBFIELD_SUPPLIER.md)
does acquire a complete unary ball when D=bar(I)/I has a recognized
isometric descent of degree e, at cost
2^{O((1+e^2B^2)log^2(2n))} times a fixed polynomial in the original
written input size. Its correction is acquired independently of the
original metric. Proper-subgroup mixed tests can leave a larger fixed
field and supply this measured hypothesis. This does not change the
full-real-generator phase-test equivalence proved above or give a
uniform arbitrary-binary-B matrix supplier.

The result here is exact full-tag readout, distribution-free averaging,
and the correction that the most immediate scalar phase test is already
subsumed by the existing square supplier. It does not complete the
unrestricted primitive supplier or the global minimum algorithm.
