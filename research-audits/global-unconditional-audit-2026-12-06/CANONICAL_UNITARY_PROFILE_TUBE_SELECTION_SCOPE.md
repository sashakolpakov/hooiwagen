# Canonical unitary profiles: whole-source arithmetic and tube-selection scope

Research audit, 2026-12-09. Root requested preservation of the canonical tensor isometry, full-profile local-module equality, common-tube count and finite-simplex test. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution is used.

## 1. Canonical source and the balanced tensor

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], F=K^+, and let I be an actual fractional ideal with I bar(I)=R. Use the CANONICAL metric q(x)=Tr_K/Q(x bar(x))/n. Put h(x)=x bar(x). Each nonzero h(x) is a totally positive element of O_F, and its embedding mean is q(x). These sources are integral unimodular lattices, with determinant one and mu(I)<=n by Minkowski's cube bound. None of the statements below acquires a shortest word.

Multiplication is an isomorphism of projective R-modules

    I tensor_R bar(I) -> I bar(I)=R,  x tensor bar(y) -> x bar(y). (1)

It is an ISOMETRY for the physical Hilbert tensor metric. At each embedding a decomposable tensor has squared norm |sigma(x)|^2 |sigma(y)|^2=|sigma(x bar(y))|^2; both sides are Hermitian lines, so this determines the full metric. The tensor lattice is therefore the SAME standard coefficient lattice R for every I. The realized tensor of x is h(x), with q_R(h)=av_sigma(sigma(h)^2).

The tensor in(1) is balanced over R. It is not the ordinary Z-tensor, of ordinary rank n^2, nor the real rank-one outer product in original coordinates. Those retain other information and have different acquisition/decoding costs. In(1) the original ideal still matters to the realization question h=x bar(x), x in I; it is not recovered from the tensor lattice alone.

## 2. The entire profile has the same whole-source polynomial modules

Fix ANY finite written polynomial feature map Phi of h and finitely many rational-linear or Galois readings of h, with coefficients in K and a common written field-coordinate representation. It may include q=Tr(h)/n. Compare the SAME feature map on I and R. Let V_I be the ordinary Z-span of Phi(h(x)) over all x in I, inside the fixed rational space underlying K^P; define V_R similarly. Then

    V_I=V_R.                                                   (2)

Here is the full local argument. For every rational prime p, choose b_p in (K tensor Q_p)^* generating I_p and satisfying b_p bar(b_p)=1. Conjugation-fixed local factors have I-valuation zero, so choose generator1 there. On each exchanged pair choose any generator on one factor and its inverse conjugate on the other. Their valuations match because I bar(I)=R. Thus multiplication by b_p bijects R_p onto I_p and h(b_p z)=h(z) as an element of the ENTIRE product algebra K tensor Q_p. Every specified reading of h is therefore preserved too. The local value SETS of Phi on the two completed sources coincide.

Both global value spans are finitely generated fractional Z-lattices. Indeed, after expressing a written ordinary basis of I and the fixed polynomial map in rational coordinates, one common denominator contains all values in a fixed lattice. A subgroup of that lattice is finitely generated. Alternatively, the finite integer Newton simplex generates its polynomial values. Actual source words are dense in the corresponding completed source. Polynomial evaluation is continuous; the Z_p-span of finitely many global value generators is closed. Consequently V_I tensor Z_p is exactly the Z_p-span of the completed-source values, and likewise for R. These local modules agree at every p. Fractional Z-lattices, including their rational spans, are determined by all such localizations, proving(2).

Thus every complete ordinary coefficient-integrality interface obtained by dualizing the SAME feature bank is identical for I and R. This includes proper-span identity spaces: no claim that a dual containing field identities is itself a full finite lattice is needed. Equivalently, any written polynomial in these profile readings is R-valued on every I-word if and only if it is R-valued on every R-word.

Equality(2) is UNBOUNDED whole-source arithmetic. It identifies neither capped value sets nor actual generator witnesses or their energies. An I-dependent choice of feature polynomials remains I-dependent even though(2) holds for that fixed choice. Mixed features involving an original-word reading not intertwined by b_p are outside the theorem. In particular arbitrary additive encoders and quartic tags x^3 tau(x) are not asserted to be preserved.

## 3. What a common low-dimensional tube bank can cover

Fix constants C and 0<rho<1. For each n, take at most exp(C log^2(2n)) rational affine subspaces of the common real coefficient space K tensor_Q mathbb R, each of ordinary dimension at most C log(2n). The entire bank, including its offsets and directions, is chosen INDEPENDENTLY of the unitary ideal class in this common canonical chart. Consider integral totally positive profiles h of mean at most n at distance <=rho from one of these spaces. Their total number is

    exp(O_C,rho(log^2(2n))).                                  (3)

Positivity and mean<=n give ||h||<=R0=n^(3/2): each embedding value is nonnegative and av(h^2)<=n av(h)^2. On an affine k-plane take its offset closest to zero. The direction component of the orthogonal projection of h has norm <=R0. A Euclidean mesh with step O_rho(1/sqrt(k)) in each orthonormal direction covers this projection range with (1+O_rho(R0 sqrt(k)))^k centers, and can have rounding error epsilon with rho+epsilon<1. A zero-dimensional plane contributes one center. Rational directions allow rational orthogonal vectors and comparable dyadic step choices, if written centers are desired; only a covering count is used here.

Each resulting ball has radius STRICTLY less than one in the standard coefficient lattice R=Z^n. If it contains a lattice point h0, every other lattice point differs from h0 by an integral vector of squared length <4. Such a vector has at most three nonzero coordinates, all equal to +/-1. The number of points is at most sum_(j=0)^3 2^j binom(n,j)=O(n^3). Multiply this by the mesh count and the bank size to obtain(3). This elementary count does not require any asserted tube-list decoder or allocation solver.

For one such h, every realization x in a unitary ideal I gives an integral cofactor A=(x) I^(-1) with A bar(A)=(h), and [I]=-[A] in additive ideal-class notation. At a conjugation-fixed prime the exponent in A is forced or impossible. At an exchanged odd pair with common exponent e in(h), there are e+1 allocations. Every odd prime ideal of K has norm >=2n+1; N_K(h)<=n^n therefore gives 2 sum e log(2n+1)<=n log n. The unique dyadic prime is fixed and adds no choice. Hence the number of possible A, and thus the number of unitary classes realizing this h, is at most 2^(sum e)=exp(O(n)). This upper bound includes allocations that fail global realization.

The established canonical ensemble H=(1-conj)Cl(K) has size n^(n/4) exp(-O(n)). Combining its class-number estimate with(3) and the allocation count shows that the fraction of classes whose first profile is covered by the COMMON bank is at most

    n^(-n/4) exp(O_C,rho(n)).                                (4)

Every class has a shortest word through mean n, so no uncovered class can obtain first-profile coverage from this bank. The estimate applies to arbitrary common rational directions, not just coordinate supports. It does NOT bound the time needed to select an I-dependent bank, and does not exclude original-I product dictionaries or other class-sensitive parameters. Random banks independent of the class obey the same average bound by averaging(4); no assumption about class-correlated samplers is made.

## 4. Full-ball finite-degree obstruction for profile-only relations

Let G(x) be a K-valued physical polynomial obtained from profile-only polynomial readings as in Section2. Let its total physical degree in the n original coefficient variables be at most T, with T a nonnegative integer. Suppose G is R-valued on all I and is not a physical identity. If B>=T^2, it cannot satisfy the strict JOINT field-norm bound on the FULL original real ball q<=B:

    sup_(q(x)<=B) product_(sigma:K->C) |G_sigma(x)| < 1.       (5)

The product uses all conjugate-coefficient physical polynomials evaluated on the same real coefficient vector. By(2), G(z) is an algebraic integer for every z in R. For each integer simplex point z_j>=0, sum_j z_j<=T, we have q(z)=sum z_j^2<=T^2<=B. Bound(5) makes its algebraic-integer norm have absolute value <1, so G(z)=0. The total-degree Newton simplex is unisolvent for every degree<=T polynomial: in the basis product_j binom(X_j,alpha_j), |alpha|<=T, its evaluation matrix is unitriangular in any order refining the coordinatewise partial order. Therefore G is the zero physical polynomial, a contradiction. For T=0 the same proof uses only z=0.

No simplex is enumerated by an algorithm in this argument. It is a finite-degree necessity test. Uniform per-embedding contraction, and a product of per-embedding suprema below one, imply(5) and are therefore also excluded under these hypotheses. On the established typical canonical classes with mu(I)>=c n, all polylogarithmic physical degrees eventually satisfy T^2<=mu(I). Such whole-profile full-ball banks cannot pass at that cap. This is not an exact-sphere theorem: substituting q=B in an energy-retained lift need not preserve its whole-source integrality. Proper cuts, capped-source modules, source-conditioned coefficients and original-word mixed readings remain outside.

## 5. Prior credit and the next constructive boundary

The norm-one semilocal charts are already explicit in [COVARIANCE_MINIMUM_AND_IDEAL_TWISTS](../dyadic-single-row/COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md), section Exact description using ideal twists, and in [CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE](CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE.md), Section3. The module local-global argument is inherited from [ENERGY_TAG_RESULTANTS_AND_JOINT_DIVISION](ENERGY_TAG_RESULTANTS_AND_JOINT_DIVISION.md), Section3, which explicitly permits jointly intertwined readings. Those passages were reread. Section2 applies that existing argument to the ENTIRE profile; no new closure algorithm is claimed. The finite-simplex proof reuses [INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md), Higher degree, including its ordinary total-degree convention.

The external `research-audits/dyadic-single-row/TENSOR_PROFILE_TUBES_IN_THE_ORIGINAL_METRIC.md` at SHA256 25077bbb7d1ac72fb9f50b2e227c0fc1f7a463e63beb4a636de8e1f0aba58938 already records the common-bank class count and supplies the sharper O(n^3) small-ball observation used in Section3; that whole current note was reread. It is an unpublished, unbundled antecedent, and its tube-listing/occupancy algorithm is NOT an operative input here. The elementary counting proof is reproduced above. The class-number and canonical-source facts come from [IDEAL_CLASS_MINIMUM](../../IDEAL_CLASS_MINIMUM.md) and the ensemble/finite-allocation statements in [FLAT_PROFILE_GRADE_AND_SPREAD](../dyadic-single-row/FLAT_PROFILE_GRADE_AND_SPREAD.md); their exact scopes are retained. [QUADRATIC_FRAME_ACQUISITION](../../QUADRATIC_FRAME_ACQUISITION.md) supplies the balanced Hermitian tensor convention. No ordinary tensor is silently replaced by its balanced quotient.

The proved limits concern profile-only whole-source arithmetic, common class-independent tubes and the specified full-ball reference. A class-sensitive tube selector may use original-word readings, actual energy-controlled witnesses, or allocation/class data absent from the balanced tensor alone. Complete module acquisition supplies no such energy control automatically. The [supplied-cut sharp-search theorem](SEMIALGEBRAIC_CUT_INTEGER_BANK_ACQUISITION.md) can search an explicit integral bank on a priced low-reading cut, but does not itself acquire a useful tube or an occupied profile. No impossibility for class-sensitive selection, implicit tensor optimization or general mixed banks follows.

All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
