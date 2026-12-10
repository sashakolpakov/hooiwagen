# A normalized Gaussian norm division on nonsplit energy branches

Analytical repository note, 2026-12-09. Root requested the normalized relative-norm construction; Socratic peer writes the proof. Root and proof auditor independently challenged the normalization and the occupied-profile bound. All-four FULL private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical program, experiment or external-source edit is used.

## 1. Actual fractional source and an acquired Gaussian normalization

Let n>=8 be a power of two, K=Q(zeta_(2n)), R=Z[zeta], E=Q(i), A=Z[i], and m=[K:E]=n/2. Supply an actual nonzero fractional ideal I with I bar(I)=R. The energy is the ORIGINAL canonical q0(x)=Tr_(K/Q)(x bar(x))/n. It is integer-valued on I: x bar(x) belongs to R, and normalized trace is the constant power-basis coefficient. All ideal and source coordinate maps are retained.

The Gaussian relative ideal norm is principal. Acquire a generator beta by viewing I as a full Gaussian lattice in K and taking the determinant of a Gaussian basis relative to the A-basis 1,zeta,...,zeta^(m-1) of R. Gaussian Euclidean normal forms and rational denominator clearing have polynomial cost in n and the original written ideal height. This needs neither an integer factorization nor a principal generator of I. Ideal norm compatibility with conjugation gives (beta bar(beta))=A. Since beta bar(beta) is a positive rational number, it equals1. Thus

    N_(K/E)(I)=(beta), beta bar(beta)=1,
    U(x)=N_(K/E)(x)/beta belongs to A for every x in I.       (1)

The containment follows by applying ideal norm to (x) subset I. A fractional beta of absolute value1 is permitted; beta need not be a Gaussian unit. Raw N_(K/E)(x) must not be assumed integral on a fractional I. Changing beta by a Gaussian unit only changes U by its inverse.

The polynomial U has physical degree m and is evaluable by the relative multiplication determinant, with polynomial written coefficient and evaluation costs. This is a compact representation; expansion into all original-coordinate monomials is not supplied at that cost. Since I has absolute ideal norm1, for x!=0,

    |U(x)|^2=N((x)I^(-1)),   |U(x)|<=q0(x)^(m/2).           (2)

The first right-hand side is a positive integer. The second inequality is AM--GM over the m conjugate pairs. These statements also specify the physical scaling of U on the realified source.

## 2. A new conditional division at a supplied nonsplit prime

Supply a verified prime p congruent5 modulo2n and a nonzero t in F_p. The order of5 modulo2n is m, and its subgroup fixes E. Consequently p has two conjugate Gaussian places, each unramified and inert of degree m in K: pR=P bar(P). No factorization of an arbitrary input integer is required; p is a stated parameter. Numerical p is charged below.

For x!=0 in I put u=v_P((x)I^(-1)) and v=v_bar(P)((x)I^(-1)). Both are nonnegative. The equality I bar(I)=R makes both valuations of x bar(x) equal u+v. If u+v>=1 then x bar(x) lies in pR locally, so q0(x) lies in pZ_p because n is a p-unit. Therefore q0(x)=t modulo p forces u=v=0. By (1), U(x) is then a unit at BOTH Gaussian places above p. Each Gaussian residue field is F_p, so Fermat's theorem proves

    F_p(x)=(U(x)^(p-1)-1)/p belongs to A
    whenever x in I and q0(x)=t modulo p, t!=0.             (3)

At other primes division by p preserves integrality. The conclusion concerns the entire unbounded residue source. It neither requires nor supplies an occupied cap. It is a genuine conditional division: F_p(0)=-1/p is not Gaussian integral. Its physical degree is m(p-1); its compact circuit, coefficient-height bounds and each original-word evaluation cost are polynomial in n, numerical p and the original written height, with an absolute height exponent. These costs do not acquire a complete joint q/U/tag coefficient bank.

One may take p=5 for the division itself, but this omits energies divisible by5. A supplied p>B separates every positive integer energy through an original cap B into a nonzero residue branch. Acquiring such a prime or witnesses for the branches is a separate operation; no uncharged scan in p or an assumed capped witness is part of (3).

## 3. The exact phase bound, including occupied nonprincipal profiles

Fix any nonzero x0 in the realified source with all conjugate components nonzero, and fix its entire profile h=x0 bar(x0). Its phase orbit multiplies the m independent complex components by arbitrary unit complex numbers. Every invariant energy reading Tr(alpha h)/n stays fixed. The Gaussian norm U ranges over the entire circle of radius R0=|U(x0)|, because its phase is the sum of these independent phases. Therefore

    sup_(x bar(x)=h) |F_p(x)|=(R0^(p-1)+1)/p.              (4)

The same orbit is contained in any continuous exact-lag/energy domain through x0. Thus a strict bound below1 for this particular polynomial requires R0<(p-1)^(1/(p-1)). Positive powers F_p^a, a>=1, have the corresponding supremum raised to a; they cannot change a failed strict test into a passing one. This is a statement about F_p and its powers, not all mixed polynomials in q, lags and U.

For a nonprincipal I, every actual x!=0 has R0^2>=2n+1. Indeed the integral ideal C=(x)I^(-1) is nonprincipal. The unique dyadic prime is principal, so C must have an odd prime-ideal factor. Its residue field contains a primitive2n-th root of unity, so its norm is congruent1 modulo2n and is at least2n+1. Now use (2). Since p>=5 and (p-1)^(1/(p-1))<=sqrt(2), (4) is strictly greater than1 on EVERY occupied actual profile of a nonprincipal source. This remains true after fixing all invariant lags, not merely a short prefix.

For comparison, on the entire continuous ball q0<=B, flat conjugate magnitudes attain the AM--GM bound in (2), with arbitrary U phase. Hence

    sup_(q0<=B) |F_p|=(B^(m(p-1)/2)+1)/p.                 (5)

For integer B>=2 this exceeds1; for B=1 it is2/p<1. The latter is a legitimate easy norm-unit regime, not coverage of nonprincipal inputs. The flat extremizer in (5) is a continuous point and is not claimed to be an actual lattice word. Formula (4), by contrast, applies to the continuous phase orbit through each actual word.

## 4. Exact scope, prior credit and the next mixed interface

Gaussian normalization of a complete value ideal is inherited: the tracked [EXACT_UNARY_SHARP_PRODUCT_INDEPENDENT_AUDIT](EXACT_UNARY_SHARP_PRODUCT_INDEPENDENT_AUDIT.md) (SHA ad931490fca84012d5aeb542b00acd16a46e4e9085df9dc8617118d8d42b2e84) supplies general Gaussian value-ideal normalization, while [FOUR_BLOCK_ESCAPE_OF_HOMOGENEOUS_RAY_LIMIT](FOUR_BLOCK_ESCAPE_OF_HOMOGENEOUS_RAY_LIMIT.md) (SHA 43f03aadaf3f90f6e044e490d5b17f15ae63b9466ff9a0ab9b98edd4be02ef97) explicitly allows a possibly fractional Gaussian generator of absolute value1. Both were freshly read in full for this note. The determinant description above gives the operation needed here without a new ideal-principalization claim.

[ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES](ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md) (SHA f4c49573df8990590ce83b0d9369c66ca19212e345c19d457dbef821081f742b), also freshly read in full, proves that energy congruences preserve each individual full monomial value ideal. Equation (3) concerns a joint difference of the norm power and the constant. It does not contradict that earlier monomial statement or assert an improvement in the complete whole-source bank.

The exact single-polynomial bound (4) leaves mixed cancellations, other arithmetic divisions, actual capped value modules, selected disjunctions and word-dependent tags outside its scope. For example W=x^3 tau(x), tau(zeta)=zeta^(-3), satisfies N_(K/E)(W)=beta^4 U^4 because tau fixes E. This is a real coupling, but (1)--(5) do not acquire the complete joint bank in q, U and W. Neither a supplied-relation reader nor a theorem for norm jets on a full affine source may be silently applied to a nonlinear correlated substitution. The unrestricted original-minimum goal remains open here.

The [normalized profile/norm companion](NORMALIZED_DENSE_NORM_AND_FULL_PROFILE_LOCAL_VALUE_EQUALITY.md) proves equality with the free source for complete finite polynomial value modules in (h,U), including profile-residue conditions, using its specified Gaussian normalization. That equality does not identify exact global grades or caps and does not preserve arbitrary original-word tags.

Author review: every saved line through (5), Sections1--4, analytically read back; the full-source normalization, conditional local unit argument, exact phase supremum, nonprincipal cofactor bound, original-height costs and stated exclusions PASS. All-four FULL private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical execution.
