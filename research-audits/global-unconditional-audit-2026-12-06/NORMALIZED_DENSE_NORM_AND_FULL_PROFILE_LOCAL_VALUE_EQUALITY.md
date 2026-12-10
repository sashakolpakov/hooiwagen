# Normalized dense norm and full profile have class-independent local values

Analytical repository companion, 9 December 2026. Root proposed the simultaneous profile/norm normalization; the proof auditor independently checked the local construction and primary reciprocity statements. This note concerns complete local value sets and unbounded arithmetic modules. It does not acquire a global norm-one generator, an exact global profile fiber, a cap, or a shortest word. All-four FULL private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical execution is used.

## 1. An actual Gaussian normalization

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), and O=Z[i]. Let I be an actual fractional R-ideal with VERIFIED I bar(I)=R. Put m=[K:E]=n/2, and write N=N_(K/E). Set

    J=I intersect R,   A=N(J)=(a) in O,
    beta=a/bar(a),   h_I(x)=x bar(x),   U_I(x)=N(x)/beta.
                                                               (1)

Here a is any nonzero Gaussian generator of the actual integral ideal A. At a prime ideal P, the valuations of J and bar(J) are max(v_P(I),0) and max(-v_P(I),0). Thus J/bar(J)=I and J+bar(J)=R. In particular J is a unit ideal at the unique dyadic prime. Taking relative ideal norms gives N(I)=(beta), and beta bar(beta)=1. Therefore, for every x in I,

    h_I(x) in R intersect K^+,   U_I(x) in O,
    |U_I(x)|^2=|Norm_(K/Q)(x)|.                         (2)

The normalization is genuine input data. J is obtained by ordinary lattice intersection. Regard J as an O-module in the standard E-basis 1,zeta,...,zeta^(m-1); Gaussian normal forms give an O-basis, and its determinant generates A. These operations, conjugation and beta have polynomial bit cost in n and the original ideal height, with no prime factorization. An alternative chosen generator of N(I) differs from beta by a Gaussian unit. One may simply use (1); the statement below compares this fixed normalization with U_R(z)=N(z), not an unspecified phase convention.

Every odd prime ideal P of R has norm p^f congruent to1 modulo2n, because its residue field contains the primitive2n-th root zeta. As J has no dyadic factor, its positive integer absolute norm satisfies

    a bar(a)=Norm_(K/Q)(J) congruent to1 modulo2n.       (3)

Factoring J proves (3) existentially; no factorization is required to compute either side.

## 2. Local generators with the prescribed relative norm

For a rational prime p write K_p=K tensor_Q Q_p, R_p=R tensor_Z Z_p, and similarly E_p,O_p,I_p,J_p. There exists c_p in K_p^* such that

    c_p R_p=J_p,   N(c_p)=a in E_p.                   (4)

At odd p, the finite etale extension R_p/O_p is a product of unramified local extensions. Choose any semilocal generator c_0 of J_p. The ideal identity N(J)=(a) implies that a/N(c_0) is a unit of O_p. The norm on units of each unramified local extension is surjective: the residue-field norm is onto, and successive principal-unit quotients are governed by the surjective residue-field trace. Completeness supplies the lift. On a product, one factor over each E-place supplies the correction and the others can be1. Thus some u in R_p^* has N(u)=a/N(c_0); take c_p=c_0u. Both conjugate E-places, when distinct, are included in this simultaneous statement. They impose no conflicting condition.

At p=2, K_2=Q_2(zeta_(2n)) and E_2=Q_2(i) are fields, and J_2=R_2. The element a is a unit. Local reciprocity is compatible with the norm E_2/Q_2: the image of rec_(K_2/E_2)(a) under the subgroup inclusion into Gal(K_2/Q_2) equals rec_(K_2/Q_2)(a bar(a)). For this dyadic cyclotomic extension the latter acts on zeta by exponent (a bar(a))^(-1) modulo2n. It is trivial by (3). The norm-kernel theorem therefore gives a=N(c_2) for some c_2 in K_2^*. Since K_2/E_2 is totally ramified of residue degree1, the norm valuation of c_2 equals its normalized valuation; a unit norm forces c_2 to be a unit. This proves (4) also at2.

The precise imported statements are [Milne, Class Field Theory, v4.03](https://www.jmilne.org/math/CourseNotes/CFT.pdf): I.1.1 and III.3.4 for the norm kernel; III.3.2, first diagram, for compatibility with norms; and I.3.13(b) for the explicit cyclotomic local Artin action. They were directly reopened at printed pp20,44,107--108. Milne leaves the proof of III.3.2 unstated there; standard reciprocity compatibility is an inherited theorem, not reproved in this note. Unramified unit-norm surjectivity is also recorded in III.1.2, and the residue-norm/trace lifting argument above explains the case used here. These are existence statements; no algorithm for the c_p is claimed.

## 3. Complete simultaneous local profile/norm sets

Define b_p=c_p/bar(c_p), where conjugation acts on the whole rational-p algebra and exchanges conjugate factors when appropriate. Equations (1) and (4) imply

    b_p R_p=I_p,   b_p bar(b_p)=1,   N(b_p)=beta.
    h_I(b_p z)=z bar(z),   U_I(b_p z)=N(z), z in R_p.  (5)

Multiplication by b_p is a bijection of the entire local sources. Thus (5) proves equality of their COMPLETE local value sets in (K^+ tensor Q_p) times E_p, including zero and all nonunit strata. It preserves the full profile element, not merely its trace or a selected list of energies. Every finite polynomial function of that profile, and every specified Galois reading of it, is preserved simultaneously with the normalized Gaussian norm.

The generator c_p may depend on p and is not asserted to be a single global generator of J. Confusing (4) with such a generator would incorrectly principalize every I. Likewise b_p is a local source bijection, not a global integral isometry of I with R. The entire argument needs the canonical condition I bar(I)=R; an unrelated invariant weight is not silently removed.

## 4. Equality of ordinary finite-feature value modules and duals

Supply ANY finite vector Phi(h,U) of polynomials in rational coordinates of h and U, with written rational coefficients. This permits arbitrary finite numerical degrees, mixed degrees, conjugations, and fixed K-valued outputs after realification in the integral basis. Supply the SAME Phi for I and R. Clear its coefficient denominators once, so all values at the integral pairs in (2) lie in one ordinary Z-lattice. Restore that scaling at the end. Define

    V_I(Phi)=span_Z{Phi(h_I(x),U_I(x)):x in I},
    V_R(Phi)=span_Z{Phi(z bar(z),N(z)):z in R}.
    Then V_I(Phi)=V_R(Phi) EXACTLY.                    (6)

Both modules are finitely generated submodules of the same finite-dimensional rational coordinate space with a fixed common denominator. For each p, the original ordinary source I is dense in I_p. Polynomial continuity and closedness of finite Z_p-modules show that V_I(Phi) tensor Z_p is exactly the Z_p-span of the local feature values. The identical statement holds for R. Equation (5) identifies these local sets, so the two completions agree for EVERY p. Membership in a rational lattice is determined at all primes; hence the ordinary modules themselves agree. Proper rational spans and polynomial identities cause no problem and are retained rather than silently saturated away.

Known rational LINEAR output maps preserve (6). Ordinary scalar coefficient-integrality duals therefore agree on their common identity quotient. For R-valued K-coefficient duals, first take the R-span of the ordinary value module; those duals agree as well. This is not the invalid assertion that an R-dual twice recovers an arbitrary ordinary Z-module. Rational functions with variable denominators or poles require their own domain and bounded-denominator contract and are not included in this finite polynomial statement. No numerical degree is made free: (6) is an equality theorem, not a new low-cost acquisition algorithm for every finite dictionary.

## 5. Profile-residue conditioning is also preserved

Fix any finite system of profile congruences, the SAME on both sources. For example take integer-valued profile readings Psi_j(h), a positive integer M, and one prescribed tuple t in (Z/MZ)^k. The usual canonical energies and lag readings qualify. More generally fixed rational polynomial readings are allowed when integral on the two sources; their fixed coefficient denominators give a sufficiently high finite p-adic precision for each residue test. Define S_I and S_R by these conditions on h_I(x) and z bar(z), respectively. Different moduli can be combined using their least common multiple. Finite unions of prescribed tuples are treated after proving the single-tuple statement, not by independently projecting a correlated allowed set to different primes.

At each p dividing M, condition (5) identifies the full local allowed sources and their feature-value sets. At other p there is no condition. The original source coordinates are ordinary Z^n coordinates. Ideal/ordinary CRT therefore shows that S_I is nonempty if and only if every constrained local allowed source is nonempty, and the same holds for R. Consequently S_I is empty if and only if S_R is empty. This is an existence statement, not an unpriced algorithm for locating a residue witness.

If these sources are nonempty, their closures at a prime p are precisely the allowed local source there when p divides M, and the entire local source when p does not divide M. To see this, approximate an arbitrary allowed p-point to any desired precision, retain fixed admissible neighborhoods at the other finitely many constrained primes, and apply ordinary CRT in the actual source basis. The profile tests are locally constant at sufficiently high precision because their polynomial denominators are fixed. Therefore the argument of Section4 gives

    span_Z{Phi(h_I(x),U_I(x)):x in S_I}
       =span_Z{Phi(z bar(z),N(z)):z in S_R}.            (7)

The empty case gives zero modules on both sides. A finite union of prescribed tuples has the sum of their value modules, so the same equality also holds for any supplied allowed subset of residue tuples. This covers simultaneous conditions and arbitrary finite moduli, including dyadic factors; all-degree finite features and the dual distinctions from Section4 remain in force. It does NOT identify exact GLOBAL profile fibers, exact global energy grades, or finite caps: those are not clopen residue neighborhoods to which this CRT density argument applies.

## 6. Consequence and exact remaining scope

The whole-profile local equality already appears in [CANONICAL_UNITARY_PROFILE_TUBE_SELECTION_SCOPE](CANONICAL_UNITARY_PROFILE_TUBE_SELECTION_SCOPE.md), SHA25684e6fc43ae265c73de52996fdd5e3f7d97bb674b06518f2000043b2e24ace6a0. Its full text was read. The additional point here is the Gaussian normalization (1) and the simultaneous relative-norm prescription (4), including its dyadic justification. No novelty is claimed for ideal norm arithmetic, semilocal generators, reciprocity, or localization of finite modules.

Thus adding this normalized dense Gaussian norm to ANY complete profile-polynomial arithmetic does not distinguish canonical unitary ideal classes through whole-source or profile-residue-conditioned value modules. This statement compares the same chosen feature dictionary and residue conditions. Input-dependent choices of profile cuts or features can still matter, and it supplies no general impossibility theorem for arithmetic certificates. On an actual capped or exact-grade source the missing global realization constraints remain. Original additive readings and holomorphic word tags generally transform nontrivially under x=b_p z and are NOT preserved by (5); the mixed finite-window theorem deliberately retains those class-dependent transformed coefficients.

Author FULL saved-copy verdict is recorded after an entire readback. All-four FULL private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. The peer's norm-Fermat strict-bound audit is a separate companion. No mathematical execution.
