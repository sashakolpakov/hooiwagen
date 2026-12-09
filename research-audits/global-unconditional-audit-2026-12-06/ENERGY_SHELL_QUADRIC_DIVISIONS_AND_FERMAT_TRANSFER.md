# Exact energy-shell divisions and a Fermat transfer to whole-source arithmetic

Analytical note, 9 December 2026. Root proposed the degree-explicit quadric test and Fermat multiplier; the Socratic peer supplies the proofs, denominator iteration, and the bounded-reading comparison. No mathematical execution is claimed. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.

## 1. Sources and the exact-energy branch

Use an actual affine lattice x(z)=a+sum_i z_i u_i, z in Z^d, and a scalar rational quadratic q with q(x(z)) in Z for every z. Let p be an odd prime, and put A_t={x(z):q(x(z))=t modulo p}, for an integer representative 0<=t<p. Require an acquired original witness that A_t is nonempty, as supplied by the conditioned ONE-quadratic theorem. The coefficients of q(x(z)) are p-integral by integer-valued finite differences. For a real cap 0<=q<=B<p, the known strict scalar certificate (q-t)/p forces every capped word in A_t onto q=t. It does not decide whether that exact grade is occupied.

The local quadric statements below additionally require the homogeneous quadratic part to be nonsingular over F_p and d>=3; a linear translation to a pure quadratic is allowed at odd p. The canonical unitary source I with I bar(I)=R and q_0=Tr(x bar(x))/n satisfies this at every odd p: in an ordinary source basis its local trace pairing is unimodular, since p does not divide the dyadic discriminant or n and I is its own dual. Its q_0 values are integers. Thus the polynomial menu p>B>=mu(I) applies with the established canonical cap B<=2n, while all source and residue costs remain charged. None of the arguments assumes that global words are dense on an exact real shell.

## 2. A low-degree finite-field quadric lemma

Let q be a nonsingular homogeneous quadratic in d>=3 variables over F_p, let t be any scalar, and allow polynomial coefficients in an arbitrary extension field kappa of F_p. If a polynomial P of total degree D satisfies

    2D<p-1,  and P(z)=0 for every z in F_p^d with q(z)=t,
    then P=(q-t)H with deg H<=D-2.                       (1)

It suffices to assume vanishing on the smooth chart described next. A nonsingular quadratic of dimension at least three over F_p is isotropic: after diagonalizing, the sets {a x^2} and {-c-b y^2} each have (p+1)/2 elements and intersect, giving a nonzero zero in three variables. A hyperbolic pair therefore puts q into X_1 X_2+q'(Z) by an invertible F_p-linear change. On X_1!=0 substitute X_2=(t-q'(Z))/X_1 into P, and multiply by X_1^D. The resulting polynomial has degree at most 2D in each variable. It vanishes on F_p^times times F_p^(d-2); repeated univariate root counting, using 2D<p-1, makes it the zero polynomial over kappa. Hence P lies in (q-t) after inverting X_1. The polynomial q-t is irreducible even over an algebraic closure: a product of affine linear polynomials would have homogeneous quadratic rank at most two. It is not divisible by X_1, so ordinary divisibility follows. Total degrees give the bound on H. For t=0 the chart still consists of smooth points and the same proof applies; the possibly singular origin is unused.

Here is the all-denominator-depth consequence in the FULL ordinary polynomial quotient. Let q in Z_p[z] have the preceding nonsingular reduction, t in Z_p, and let O be the integer ring of an unramified finite extension of Q_p. If F in Frac(O)[z] has degree D with 2D<p-1 and is O-valued on every exact Z_p-point q=t, then

    F=F_0+(q-t)G,  F_0 in O[z],  deg F_0<=D.             (2)

Choose p^a F in O[z]. Each F_p-point in the hyperbolic chart lifts to q=t by the unit-derivative Hensel argument. Reduction of p^a F therefore vanishes on that chart, and (1) writes it modulo p as (q-t) times a degree-at-most-D-2 polynomial. Lift this polynomial to H in O[z]. Then p^a F=(q-t)H+pP_1, with deg P_1<=D. On the exact shell F=P_1/p^(a-1), so the same argument repeats until a=0. This proves (2), including t=0. In a dyadic global field every odd place is unramified, so p is a uniformizer at each such coefficient place.

Consequently a first conditional p-division below this physical degree is an energy multiple modulo p, and even arbitrary p-denominator depth adds no coefficient denominators to the full degree-D image on the exact local quadric. This is a statement about ALL ordinary-coordinate polynomials modulo q-t. It does not identify two restricted Q/W or other small feature dictionaries: the representative F_0 may leave the declared dictionary. Explicit division in the full dictionary charges its binomial(d+D,D) coordinates; no quasipolynomial acquisition is inferred merely from (2).

## 3. A constructive Fermat multiplier at every degree

Return to the global source in Section 1 and a polynomial F with coefficients in K that is O_K-valued on the entire UNBOUNDED A_t. Choose an integer k>=0 such that p^k F has coefficients integral at every place over p in the ordinary source coordinates. A sufficient k can be obtained from known-prime denominator valuations in the written expression; for a ONE-quadratic/reading expression, clearing denominators of each written input and every summand suffices without expanding all physical monomials. Minimality of k is unnecessary. Define

    W_t(Z)=1-(Z-t)^(p-1),
    E(x)=F(x) W_t(q(x))^k.                              (3)

Then E is O_K-valued on the WHOLE original source, and E=F on the exact shell q=t. To check a place over p, if q=t modulo p, F is integral there and W_t(q)^k is integral. Otherwise the scalar rational integer q-t is a nonzero F_p element, so Fermat's theorem gives W_t(q) in p Z_p; its kth power cancels all k denominator powers of F. At a rational prime l!=p, A_t is dense in the entire l-adic source: retain the acquired source point modulo p and impose any requested ordinary-coordinate residue modulo l^a by CRT. Polynomial continuity and closedness of the local integer ring show that F is already integral on that full local source. The integer scalar W_t(q)^k preserves it. Integrality at all places proves the assertion. Nonemptiness of A_t is essential to this density step.

If the original physical degree of F is D, the physical degree of E is at most D+2k(p-1). Its degree in the single scalar quadratic feature q increases by only k(p-1), NOT by p^k. All identities on q=t, pointwise norms there, and nonidentity status in the actual shell quotient are unchanged. In particular F=(q-t)/p lifts only to a multiple of q-t, whose exact-shell image is still zero; the multiplier does not convert this tautology into a rank-restricting relation.

For a supplied finite conditional coefficient basis F_1,...,F_v, choose one common k and lift every basis element by (3). Their exact-shell images are IDENTICAL, so their actual image rank and every relation tested only on that shell are preserved. This gives an explicit whole-source integral bank containing the same shell images at the enlarged degree. It does not claim that this bank is the complete whole-source coefficient module, or that a useful nonzero shell image has already been found.

## 4. Written cost, ONE-quadratic composition, and geometric limits

Let K_0=k(p-1). The univariate factor in (3) has degree K_0 and coefficient height O(kp log(2+|t|)+k+1). Its factored description and modular evaluations have polynomial cost in the written inputs and numerical k,p. Expanding only this scalar variable also costs polynomial in K_0 and those heights. If the original downward feature closure has M monomials in q and supplied additive readings, closing its shifts by q^j for 0<=j<=K_0 uses at most (K_0+1)M monomials and degree at most D_feature+K_0. No second quadratic or expansion into all ordinary-coordinate monomials is needed. Numerical degree, all shifted monomials, coefficient heights, and every empty/declined branch are charged.

Thus the existing ONE-quadratic acquisition interface can process the enlarged written dictionary at its established cost; the transformation of an ALREADY ACQUIRED conditional basis is itself deterministic polynomial work in these parameters. The original tracked ONE-quadratic theorem explicitly uses verified quantum factoring for its complete whole-source module, so this observation alone is not a new classical replacement for that separate acquisition step. The [factor-free companion](FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md) supplies that deterministic complete-bank interface when its same positive ONE-quadratic/source hypotheses hold, with the same charged numerical parameters. Quasipolynomial k,p,M and controlled numerical degree give a quasipolynomial-sized lifted dictionary with a fixed original-height exponent, but do not by themselves give a small-rank search or a passing relation.

On a whole real ball 0<=q<=B one has only

    |W_t(q)^k| <= [1+max(|t|,|B-t|)^(p-1)]^k.           (4)

This can be large. A strict whole-ball bound for F is not inherited. On the exact grade q=t, (3) is literally equality, so an independently priced shell metric or shell certificate is preserved. The operation therefore transfers conditional arithmetic into a whole-source bank while retaining its exact-shell geometry; it neither proves grade occupancy nor creates a new binomial/ratio equation. Acquiring or selecting a nonzero useful image remains a separate measured test, including the cost of every failed grade.

## 5. What the first Frobenius-degree escape actually supplies

At higher degree the complete finite-field vanishing ideal is

    I({z in F_p^d:q(z)=t})
       =(q-t, z_1^p-z_1,...,z_d^p-z_d).                 (5)

Indeed quotienting by the coordinate field polynomials gives the product of F_p over all grid points. In that product, the principal ideal generated by q-t is exactly the functions vanishing where q=t: it is zero at shell points and invertible at every other component. This proves (5), also after coefficient-field extension. It is an algebraic identity, not a sparse ideal-membership algorithm: a general representation may require exponentially many physical monomials. The explicit new degree-p generators already vanish modulo p on the WHOLE original integer-coordinate source. Further syzygies, higher-depth cancellations, mixed dictionaries and actual cap geometry are not excluded by (5).

There is a concrete strict certificate from a bounded integral reading. Supply an affine integer reading ell on the original source and a proved cap bound |ell|<=(p-1)/2, and put R=(p-1)/2. Then

    P_ell(x)=binom(ell(x)+R,p) is integer-valued globally,
    sup_cap |P_ell|<=1/p<1.                             (6)

To see the real bound, at an integer u in [0,p-1] the product is zero. Otherwise put j=floor(u), so 0<=j<=p-2, and bound the factors of product_(a=0)^(p-1)|u-a| separately on each side of u by (j+1)! and (p-1-j)!. After division by p! the bound is 1/binom(p,j+1)<=1/p. Its reduction before division by p! is (ell+R)^p-(ell+R) modulo p. Thus this is a paid degree-p Frobenius/Newton certificate with p explicit possible reading values, and it requires no named minimum. If ell is rational rather than integer-valued, a supplied integer scaling must be retained, with its actual enlarged cap bound and cost.

For v such readings, all p^v value tuples cover every capped word. If p is polynomial in the ambient dimension and v=O(log d), this is strict quasipolynomial, including all empty tuples. Each tuple's actual affine source intersection is acquired by integer normal forms. This is genuine value coverage but does not automatically provide a small-kernel completion: for the v reading rows in ordinary source coordinates, the kernel modulo 2^M has cardinality at least 2^(M(d-v)), since the image has at most 2^(Mv) elements. A separate original-energy condition may help, but the reading congruences alone cannot certify a smaller kernel. An exact energy shell or cap can be much thinner than this unbounded affine congruence fiber; no impossibility for cap-sensitive completion is inferred.

## 6. Prior credit and scope

The full [QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES.md](QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES.md), SHA256 ad64b74b7f4f05afd527d3bef73535b65de4660488ccdcd86dd5b8a86f67c31c, was freshly read. It supplies all acquired residue witnesses, conditional value-module interfaces, other-prime density, and the positive scalar grade certificate. The full [QUADRATIC_AND_READING_VALUE_MODULES.md](QUADRATIC_AND_READING_VALUE_MODULES.md), SHA256 329ac65a27d54a8b72a6156ea775819737effe0db52f2d1f00550a6ab1e60573, was freshly read for the precise ONE-quadratic degree/downward-closure and factoring costs. This note composes those interfaces; it does not replace their acquired-source or cost hypotheses.

The local/global distinction and unit-shell antecedent are also explicit in [LOCAL_ENERGY_SHELL_AND_GALOIS_PRODUCT_PRECISION.md](LOCAL_ENERGY_SHELL_AND_GALOIS_PRODUCT_PRECISION.md), SHA256 a6f8010883865b1fb4c05eeae54cc495ca83b07fdd803806287f7bdcae704b57, and the freshly reread [ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md](ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md). The quadric chart proof, denominator iteration, scalar Fermat transfer and explicit comparison (6) are reproduced here. No novelty claim is made for finite-field vanishing ideals, Fermat interpolation or integer-valued binomial polynomials.

The constructive gain is an acquired degree-priced transfer of conditional integral shell images, together with a small tuple cover when bounded readings are supplied. Neither the energy polynomial nor its tensor multiples alone acquire an occupied grade, a nonidentity binomial, a small measured kernel or an unrestricted first-word solver. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.
