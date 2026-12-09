# Exact local separation of an isolated quadratic and one quartic tag at five

Research audit, 2026-12-09. Root proposed the fixed-reading and Vandermonde argument; proof auditor checked the local charts, degenerate reading cases and finite-field power-image bound. All four full private and final repository-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. Exact local setting and degree threshold

Let K=Q(zeta_(2n)) have dyadic degree n>=8, R=O_K, and let I be a nonzero fractional R-ideal with I bar(I)=R. Use the canonical original energy q(x)=Tr_(K/Q)(x bar(x))/n. Put p=5, f=n/2, sigma=sigma_5 and tau=sigma_(-3). There are two conjugate primes P,bar(P) over5, each with unramified residue degree f. Both sigma and tau generate Gal(K/Q(i)), so tau=sigma^h for an odd integer 1<=h<f. Successive squaring of5 and -3 modulo2n verifies these order statements.

Supply a rational Delta that is a5-adic unit and has q(I) contained in Delta Z. Delta=1 suffices for these canonical inputs. The normalized quadratic q/Delta must be5-adically unimodular; it is so here because5 is unramified, n and Delta are units, and I bar(I)=R. An arbitrary normalization divisible by5 is NOT silently allowed. Supply an additive rational reading ell integral on I at5, rational c in Z_5, and rational epsilon>0 with eta=epsilon/Delta in Z_5^*. The dyadic coarse/fine encoder has these properties. Write

    Q_iso=q+epsilon(c+ell)^2,  S=Q_iso/Delta,
    W(x)=x^3 tau(x),  J=I^3 tau(I).

Fix r in F_5 and the UNBOUNDED original congruence source A_r={x in I:q(x)/Delta=r modulo5}. Let O be the integer ring of K_P. Choose a simultaneous local generator b of I at P and bar(P) with b bar(b)=1. This choice exists because the two ideal valuations are opposite: choose the generator at P and its inverse conjugate at bar(P). Identify the two local fields by conjugation. Then x=b(a,u) has a,u in O, and

    q(x)/Delta=k Tr_(K_P/Q_5)(a u),  k=2/(n Delta) in Z_5^*,
    ell(x)=L1(a)+L2(u),
    Y(x)=W(x)_P/W(b)_P=a^3 tau(a).                       (1)

Here L1,L2 are integral Z_5-linear functionals. W(b)_P generates J_P and is a fixed NONZERO local scale, not an assertion that W attains every element of J_P. In(1), tau preserves P. The exact source is the full product O times O; no global principal generator of I is used. For normalization one may take b_P=5^v_P(I) and b_bar(P)=5^(-v_P(I)); then W(b)_P=5^(4v_P(I)).

Define the scalar clopen set T_r as follows. If at least one of L1,L2 has nonzero reduction modulo5, let

    T_r={s in Z_5: bar(s) in r+bar(eta) F_5^2}.

This is a union of three residue classes. If both reductions are zero, let T_r=r+eta c^2+5Z_5, a single class. The theorem below includes every actual S-value of A_r and proves that each stated class is attained locally. Put

    B_f=(5^(f-1)-1)/(4*5^(f/2)),  0<=D<B_f.             (2)

The integer D bounds ONLY degree in Y. The degree in S is arbitrary and finite.

## 2. Many distinct tag residues without tag surjectivity

On the residue field F_(5^f), the unit map a->a^3 tau(a) is a multiplicative character a->a^(3+5^h). Its kernel size kappa obeys

    kappa<=min(5^h+3, 3*5^(f-h)+1)<=4*5^(f/2).          (3)

Indeed a kernel element satisfies the first power equation. Applying inverse Frobenius to a^3 tau(a)=1 gives a^(1+3*5^(f-h))=1, proving the second bound by ordinary polynomial root counts. Every nonempty unit fiber has exactly kappa elements. Hence a set of N nonzero inputs has at least N/kappa distinct tag residues. No surjectivity of this character is used.

Suppose first that bar(L2)!=0. By the nondegenerate trace pairing, the functionals u->k Tr(a u) and L2(u) are dependent modulo5 exactly when bar(a) lies on one F_5-line. Excluding that line removes at most5 elements and leaves at least5^f-5 nonzero inputs. For each such a, a2-by-2 minor of the two functionals is a unit, so

    u -> (k Tr(a u), L1(a)+L2(u))

is onto Z_5^2. Consequently, keeping this EXACT a fixed, every s in T_r is attained by some u with q/Delta=r modulo5: choose an ell value with the necessary square residue and set q/Delta=s-eta(c+ell)^2. Distinct tag residues can therefore be chosen once for all s in T_r. Their count is at least(5^f-5)/(4*5^(f/2)), which is larger than B_f.

## 3. The degenerate-reading cases and exact lifting

If bar(L2)=0 but bar(L1)!=0, fix a scalar residue s0 in bar(T_r) and choose v in F_5 with s0=r+bar(eta)(bar(c)+v)^2. There are5^(f-1) residues a satisfying bar(L1)(a)=v, at most one of them zero. Each nonzero a gives a nonzero trace functional in u, so first choose u modulo5 with q/Delta=r. This makes S=s0 modulo5. The derivative of S in u reduces to that nonzero trace functional, since L2=0 modulo5. One-coordinate unit-derivative Hensel lifting, changing u only by multiples of5, reaches EVERY exact s in s0+5Z_5 and preserves the q residue. Thus at least B_f distinct tag residues work for that whole scalar class. Different scalar classes may use different tag nodes; a common node set is unnecessary.

If both reduced functionals vanish, T_r is the single class stated above. Every nonzero a permits a residue u with q/Delta=r, and the same unit derivative lifts S to every s in T_r. This supplies at least(5^f-1)/(4*5^(f/2)) tag residues. These arguments allow L2 to be nonzero but5-divisible as a Z_5-functional; it is not assumed identically zero.

In every case, each scalar residue class in T_r has D+1 fixed unit lifts a_0,...,a_D whose EXACT tags Y_i=a_i^3 tau(a_i) have pairwise distinct residues. For EVERY s in that class, each pair(s,Y_i) is attained by a local source point with q/Delta=r modulo5. This proves the required lifting at all5-adic depths, rather than extrapolating a residue count alone.

## 4. Exact coefficient factorization at every precision

For any finite d>=0, let C_(d,D) consist of polynomials F(S,Y)=sum_(j=0)^D A_j(S)Y^j in K_P[S,Y], with deg A_j<=d, that are O-valued on the local source in(1) satisfying q/Delta=r modulo5. Let Int_d(T_r,O) denote the degree-at-most-d polynomials in K_P[S] that take O-values on every s in T_r. Then

    C_(d,D)=direct sum_(j=0)^D Int_d(T_r,O) Y^j.          (4)

For the forward inclusion, fix ANY exact s in one scalar residue class and use its D+1 fixed nodes from Section3. The values F(s,Y_i) are integral. The Vandermonde determinant product_(i<j)(Y_j-Y_i) is a unit of O, so its inverse matrix is integral. It follows that every A_j(s) is integral. Repeat for all s in every scalar class. The reverse inclusion follows simply because actual S lies in T_r and actual normalized Y is integral. It requires no surjectivity of Y onto O, nor any classification of its nonunit values.

Actual global points of A_r are dense in this local conditioned source. In an ordinary basis of I, integer coordinates are dense in I tensor Z_5, and the congruence condition is open. Therefore integrality of a fixed polynomial on all global A_r points extends by continuity to all the local points used above; O is closed. Conversely local integrality implies the required integrality at P on the global points. In a fixed finite rectangular bank, coefficient/value duality commutes with localization. Thus(4), after the stated local tag scaling, describes the P-component of its COMPLETE global conditional coefficient module, not merely an acquired submodule or a finite-precision approximation.

In particular an O-coefficient polynomial of Y-degree at most D that vanishes modulo P on the conditioned source reduces to a multiple of the scalar polynomial product_(s0 in bar(T_r))(S-s0). More strongly, every possible5-adic denominator in(4) is already present in the scalar integer-valued ring of T_r: there is no additional mixed S/Y division in this full rectangle at ANY depth. The assertion places no upper bound on the radial degree d.

## 5. Finite representation and the scope of the conclusion

The proof does not enumerate the exponentially large residue field. Its point count proves that a unit Vandermonde matrix exists. The bounded-degree scalar module in(4) itself has an ordinary finite Newton description: for each of the at most three classes s0+5Z_5, evaluate S at s0+5j for j=0,...,d. Integer Newton interpolation in j proves that these finite rows generate the entire scalar value module. Exact local normal forms and duality then acquire Int_d(T_r,O). Numerical d,D and the written full-rectangle rank(d+1)(D+1) remain charged. Restoring the actual J_P scale multiplies the j-th value column by W(b)_P^j and the dual coefficients by its inverse; its valuation/height cost is linear in numerical j and the original written local-ideal height. No numerical5^f loop or inverse fine-code gap is used.

For fixed p=5, B_f is exponential in n, so quasipolynomial numerical tag degree is below(2) for sufficiently large n. The exact inequality(2), rather than that asymptotic phrase, is the hypothesis on each instance. No statement is made above the cutoff, at a different prime, with additional independent tag readings, or when the normalized quadratic loses odd unimodularity. The output is an exact LOCAL separation theorem for the given congruence source; it is not a new real-cap value-module algorithm.

Noncoordinate selected spans still require their actual value projection and complete dual. Equality(4) is not a claim that such a projection preserves a convenient diagonal basis or its first slopes. Other global primes, including the fine code's dyadic arithmetic, can retain additional structure. Nor does(4) exclude sums, tensor metric improvements, the sphere-restriction quotient, or a useful continuous certificate assembled using those other data. It proves no continuous-margin ceiling and no generic impossibility of mixed methods.

Prior credit: the local generator/density framework is inherited from [ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES](ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md) and the exact conditional-module interpretation from [QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES](QUADRATIC_RESIDUE_CONDITIONED_VALUE_MODULES.md). Root proposed high-residue-degree coefficient separation; the case split and all-depth Vandermonde proof needed for the precise claim are reproduced here. This separate result does not modify either source note or its publication scope.

Review record: all four full private and final repository-copy reviews through (4), Sections1--5 PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or uniform capture claim is asserted.
