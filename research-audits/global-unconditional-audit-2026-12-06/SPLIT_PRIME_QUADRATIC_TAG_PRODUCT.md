# The quadratic/tag value map at a completely split defect prime

Analytical proof, 2026-12-09. Root proposed the residual-rank argument in response to the binary-large split-prime twist challenge. Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (3), Sections 1–6: all PASS. No mathematical execution is used.

## 1. Local statement

Let K=Q(zeta_(2n)) have dyadic degree n>=8, R=O_K, and I bar(I)=R. Let p be an odd rational prime completely split in K. Use q(x)=Tr(x bar(x))/n and a rational Delta which is a p-adic unit. Supply an additive rational reading ell integral on I tensor Z_p and rational c,epsilon with c in Z_p and eta=epsilon/Delta in Z_p. Acquired dyadic coarse/fine encoders meet these integrality hypotheses. Put S=(q+epsilon(c+ell)^2)/Delta, W=x^3 tau(x), tau=sigma_(-3), and J=I^3 tau(I).

Fix P over p and a semilocal generator b of I with b bar(b)=1. Set Y=W(x)_P/W(b)_P. The denominator generates J_P; its valuation is charged. Then

    {(S(x),Y(x)): x in I tensor Z_p}=Z_p squared.         (1)

For finite d,D, the complete rectangular coefficient module is

    {F in Q_p[S,Y]: deg_S F<=d, deg_Y F<=D,
                      F(S(x),Y(x)) integral for all x}
       =sum_(i=0)^d sum_(j=0)^D Z_p binom(S,i)binom(Y,j). (2)

Thus every mixed division is already supplied by the two univariate integer-valued modules. If d,D<p, this is the ordinary monomial coefficient module. The source is unbounded, without an exact energy equality or real cap.

## 2. The residual quadratic

Split coordinates allow b_P'=p^(v_P'(I)) at every P', with b bar(b)=1. Write x=b a, a_P' in Z_p. Then q/Delta=(2/(n Delta)) sum a_P' a_bar(P'), with one term per conjugate pair and unit prefactor. At P, Y=a_P^3 a_(tau^(-1)P). These two positions are distinct and nonconjugate since -3 is neither 1 nor -1 modulo 2n and the split Galois action is free.

Fix a_P=1 and a_(tau^(-1)P)=y for ANY exact y in Z_p. The remaining n-2 variables have a quadratic part of rank n-4 modulo p: two affected partners contribute only linear terms, and the other hyperbolic pairs remain. Adding eta(c+ell)^2 changes rank by at most one. The remaining affine quadratic S therefore has rank at least n-5>=3, for every y and arbitrary ell.

## 3. Smooth points and exact lifting

An affine quadratic over odd F_p with quadratic rank at least three has a nonsingular point on every level. Diagonalize its quadratic matrix. A nonzero linear term on the radical immediately supplies any target with nonzero derivative. Otherwise complete the square on the nondegenerate part. A diagonal ternary subform represents every target: two appropriately translated sets of square multiples each have size (p+1)/2 and hence intersect. For a nonzero target fix the third coordinate at zero; the solution cannot be zero. For target zero fix the third coordinate at one. Thus each target has a nonzero ternary vector and nonzero derivative. Shifting back preserves nonsingularity.

For any exact s in Z_p solve S=s modulo p with a unit partial derivative, then fix lifts of all but that remaining coordinate and apply one-variable Hensel lifting. This reaches s exactly, keeping Y=y fixed. All values were already integral, proving (1). This existence proof does not enumerate p residues or assert that an exact p-adic witness is a finite global word.

## 4. Newton interpolation and localization

Repeated finite differences at the integer grid give the unique expansion in binom(S,i)binom(Y,j). Integral values on Z_p squared force these coefficients integral. Conversely each binom(t,i) is integral on Z_p, by its integer values, density of nonnegative integers, and continuity. This proves (2) at every depth and every degree. Factorial denominators have numerical-degree bit cost; no table of size p is required.

The conclusion also holds on any nonempty global source defined by finitely many congruences at primes DIFFERENT from p. In an ordinary basis of I, CRT approximates an arbitrary p-adic word while retaining those congruences of one admissible word. Global source points are therefore locally dense. Continuity and closedness of Z_p identify local integrality with integrality at P on all such global points. Finite-bank value/coefficient duality identifies (2) with the localization of the complete global coefficient module. Same-prime conditions, exact energy, and real caps are excluded from this density claim.

Restoring W multiplies the j-th value column by W(b)_P^j and dual coefficients by its inverse. The ideal's class and local valuation remain. Selected noncoordinate spans require their actual value projection and duality; neither their first slope nor geometric merit follows from this product description.

## 5. Scope for a binary-large twist

For I=P0/bar(P0) at a completely split p, the canonical metric satisfies these hypotheses. Energy-residue selection at another small prime leaves this defect-prime localization unchanged. Hence the defect prime contributes no new mixed S/W division beyond the complete univariate modules. If p>d,D there are no extra coefficient denominators beyond explicit ideal scaling.

The Newton description costs a polynomial in numerical degrees and written local data, not numerical p. This does not solve the twist, bound cap margins, or exclude tensor metrics, projections, other-prime arithmetic, more tags, or cap-restricted value modules. No hardness or uniform certificate failure follows.

Prior interfaces are the exact-local coefficient interpretation in [HIGH_RESIDUE_DEGREE_QUADRATIC_TAG_LOCAL_FACTORIZATION](HIGH_RESIDUE_DEGREE_QUADRATIC_TAG_LOCAL_FACTORIZATION.md) and the concurrent challenge `research-audits/dyadic-single-row/GROWING_MINIMA_ON_SINGLE_UNITARY_PRIME_TWISTS.md` (SHA256 c1a97c3be0c0a65acd476a42e336084f9c0a071067d7debf43d25fc7e639b2ae). That unpublished, unbundled challenge is attribution only; the complete split-coordinate image proof needed here is reproduced above and works in all degrees.

## 6. Sparse tag tensors below the split-prime degree

At P take k distinct Galois conjugate readings of W, normalized by their values on b. Their edges are Y_g=a_g^3 a_(tau^(-1)g). Assume n>=4k+4. Each tau-cycle has length n/2, so k<n/2 edges form paths, never a full cycle. For arbitrary UNIT tag targets, seed one end of each path by a unit and solve successively; all coordinates stay units. At most2k coordinates are fixed. Removing r coordinates destroys at most r hyperbolic pairs, lowering rank by at most2r. The remaining q therefore has rank at least n-4k; after the rank-one isolation update the rank is at least n-4k-1>=3. The same smooth-point/Hensel argument proves

    image(S,Y_1,...,Y_k) contains Z_p times (Z_p^*)^k.   (3)

For a rectangle with S-degree d<p and individual tag degrees D_i<p-1, use scalar nodes0,...,d and unit nodes1,...,D_i+1. Every tuple is attained by(3); all coordinate Vandermonde determinants are units. Hence the complete coefficient module is exactly the ordinary monomial module in this rectangle. Reverse integrality follows from integral actual readings. The full written rectangle and its filtration remain charged; they need not be small. This excludes extra defect-prime divisions for these sparse tensor tag banks, uniformly over tag positions and the integral reading. It does not describe higher-degree modules, a complete tau-cycle, same-prime locks or cap geometry. The more-tags exclusion in Section5 is narrowed by this specific corollary.

Review record: Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (3), Sections 1–6: all PASS. No mathematical execution is used.
