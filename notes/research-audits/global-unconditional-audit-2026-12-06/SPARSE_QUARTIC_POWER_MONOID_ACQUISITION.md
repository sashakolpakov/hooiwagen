# Complete sparse quartic-power normalization at large numerical degree

Research audit, 2026-12-09. All four full working-copy analytical reviews through (10), Sections 1–6: PASS (author/results auditor, root, proof auditor, socratic peer); all four full final-copy saved reviews PASS. This composes the existing unit-order Hadamard closure with the full product-of-DVR monoid of a unary ideal chart. It acquires complete integer-valued coefficients in a written sparse power span, with polynomial cost in numerical degree and a fixed exponent on original height. No mathematical execution or benchmark accompanies this proof.

## 1. Actual source and sparse output

Let K=Q(zeta_(2n)), n>=4 dyadic, O=Z[zeta_(2n)], tau(zeta)=zeta^(-3), and Phi(x)=x^3 tau(x). Supply an actual nonzero fractional O-ideal I by an ordinary rational basis and distinct nonnegative integers

    0<=j_1<...<j_P<=K0,   v(x)=(Phi(x)^j_1,...,Phi(x)^j_P).       (1)

Use x^0=1 also at x=0. Remove duplicate exponents while retaining their known coefficient map. Numerical K0, not only log K0, is charged. Put J=I^3 tau(I) and acquire

    C=directsum_i J^j_i,     V=span_O{v(x):x in I} subset C.      (2)

The desired coefficient module is the bilinear O-dual V^vee: exactly the c in K^P for which sum_i c_i Phi(x)^j_i is integral on every original x in I. Fractional ideal conditions, known column mixtures and dependency quotienting are retained. No principal generator of I is assumed. Ideal powers have polynomial written height in numerical K0 and original input height beta.

## 2. An acquired global stopping index

Choose any written nonzero a in I. For t=1,...,P form the actual value row v(t a), and let E be their O-row module. Their determinant is

    Phi(a)^(sum_i j_i) det(t^(4j_i))_(1<=t,i<=P) != 0.           (3)

The generalized Vandermonde is nonsingular: dividing a purported real dependence by its least power and applying Rolle's theorem inductively shows that a polynomial with at most P distinct monomials has at most P-1 distinct positive roots. Thus its rational determinant is nonzero also over K. Consequently E subset V subset C are full ordinary lattices of rank nP. Acquire the positive integer index m=[C:E] by normal forms. Its bit length is polynomial in n,P,K0,beta: scalar powers have O(K0 log(P+1)) bits and powers of Phi(a) have polynomial numerical-degree height. There is no expansion of n-variable degree-K0 monomials. If m=1, return V=C.

Factor m using the existing verified quantum integer-factorization interface. Primality/product checks and repeated correct-or-failure calls give zero-error expected polynomial cost. For p dividing m set T=v_p(m)+1. Since C/E has order m,

    p^(T-1) C_p subset E_p subset V_p subset C_p.                (4)

Hence V_p modulo p^T C_p determines V_p exactly. At other primes V_p=C_p. All these precisions are polynomial in numerical K0 and original height.

## 3. Generate the entire local monoid

Acquire a coherent semilocal generator b of I_p=I tensor Z_p, by ordinary local ideal normal forms and CRT. It is only a LOCAL generator. Then J_p=Phi(b) O_p, O_p=O tensor Z_p, and

    v(bz)=diag(Phi(b)^j_i) v(z), z in O_p.                       (5)

This identifies C_p with O_p^P. Compute in the normalized chart first and transport all fractional scalings afterward. Precision is measured relative to C_p, not an arbitrarily cleared ambient lattice.

A=O_p/p^T O_p is a product of truncated DVRs. Odd factors are unramified with residue fields F_(p^f). At two there is one factor, uniformizer pi=1-zeta and truncation pi^(nT). Odd defining-polynomial factorization, coprime Hensel lifting and CRT acquire the factors/idempotents in expected polynomial bit cost in n,T,log p; retain the explicit automorphism tau on their product.

In each factor acquire its unit generators: one lifted residue-field multiplicative generator, and lifts 1+pi^r b_s of an additive residue-field basis in every principal-unit layer. Embed each with ones in the other factors. Also adjoin one PARTIAL UNIFORMIZER, with pi in that factor and ones elsewhere. Every element of A is a product of these generators: each component is pi^r times a unit, and zero is a sufficiently high power. Thus all nonunit strata and zero components are included without a stratum enumeration. The number of generators is polynomial, bounded by O(nT+n) with the standard residue-basis presentation.

For residue size q, factor q-1 and test random nonzero elements against its prime divisors. The test certifies a primitive generator. Its expected trials are polynomial in log q: with r distinct prime divisors, the primitive fraction product_(ell|q-1)(1-1/ell) is at least 1/(r+1), because the i-th distinct prime is at least i+1. Use the same verified quantum factoring interface; F_2 needs no nontrivial generator. No residue set of size q is listed.

## 4. Inherited module closure and exact global patch

For each monoid generator g compute v(g) by modular powering. Phi is multiplicative even when tau permutes factors, so

    v(zz')=v(z) Hadamard v(z'),                                (6)

including zero components and any degree-zero coordinate. Start with the A-row module generated by v(1), repeatedly close under w -> w Hadamard v(g), and compress by exact finite-ring normal forms. Ordinary Z/p^T-module normal forms in nP coordinates suffice if multiplication by an O basis is included; no PID assertion about a product ring is needed.

Every strict enlargement raises the F_p-composition length, at most nPT. At stabilization all monoid words occur, while all adjoined rows are A-linear combinations of actual values. The output is therefore exactly span_A{v(z):z in A}. This is the old unit-order Hadamard algorithm applied to the explicit full-monoid generators, not a new closure algorithm. Its cost is polynomial in n,P,T,log p,log(K0+1) and modular input size, including all scans and normal forms. No explicit huge group powers or p^(nT)-element enumeration occurs.

Transport by (5), lift inside C_p, and impose all p|m conditions by ordinary lattice intersections. These recover V, since all its localizations between E and C are now determined. Density of the actual global I in I_p identifies the local value module with the localization of the ORIGINAL-word value module. Take its bilinear O-dual. Known fractional column maps are applied to V before dualization, with their written heights charged.

The resulting complete coefficient acquisition has zero-error expected quantum bit cost

    poly(n,P,K0+1,beta),                                      (7)

with an absolute original-beta exponent. This includes the stopping index, all factorizations, finite-field/chart work, unsuccessful verified trials and global patching. A bounded correct-or-failure version follows by charging repetitions. Numerical K0 remains explicit; exponentially large binary exponents are not free. Original denominator valuations only enlarge polynomial-precision work, never an exponential precision parameter.

## 5. Sparse Gaussian readout and a first radius check

For q(x)=av(alpha x bar(x)), put gamma=alpha^3 tau(alpha), g=GM(alpha) Norm(I)^(2/n). On the written coordinates use

    ||Y^j_i||_sigma^2=(4j_i)! rho^(4j_i)/sigma(gamma)^j_i.       (8)

Its height is polynomial in numerical K0 and written data. The [quartic univariate Gaussian proof](QUARTIC_TAG_UNIVARIATE_GAUSSIAN_PROCESSOR.md) applies to any subset of powers: GM of the evaluation kernel is at most exp(q(x)/rho). Thus a first-term slope lambda with lambda exp(B/rho)<1 supplies a nonzero polynomial vanishing on the entire original B-ball. Native rank is P, not K0+1. The established filtration cost is exp(O((P+1)^4 log^2(2n)+(P+1)^8)) times polynomial written-bit work. Number-field factorization finds every degree-K0 polynomial root; the old exact quartic inverse and original tests process at most 2nK0 nonzero candidates. Zero is separate. All failed calls and strict-log comparisons are charged. For P=polylog n and K0 at most quasipolynomial in n, all declared operations are quasipolynomial with a fixed original-height exponent. Passing the strict inequality is not guaranteed.

For an explicit first test, let I=O and p be a completely split odd prime. The two-column module generated by Y and (Y^p-Y)/p is integer-valued. Its degree-one intersection has leading ideal O; its degree-p leading ideal is p^(-1)O. The orthogonal degree-flag bound therefore gives

    lambda>=min(24(rho/g)^4,(4p)!(rho/g)^(4p)/p^2).              (9)

A passing mean-Gaussian gate forces B/g below

    max((4/exp(1))*24^(-1/4),
        (4p/exp(1))*(p^2/(4p)!)^(1/(4p))).                    (10)

The second quantity is at most p^(1/(2p)) and tends to one. Thus this one Frobenius divisor does not itself yield a growing radius in (8). This is ONLY a bound for the declared two-column module/reference: it does not bound the complete sparse dual in (7), joint corrections at many primes, other metrics, or other features.

## 6. Prior credit and remaining scope

[The unit-order value-module theorem](DYADIC_UNIT_ORDER_VALUE_MODULES.md) supplies unit filtration, Hadamard module closure and finite-length stopping, independently audited in the [unit-order review](UNIT_ORDER_AND_TWO_LAYER_INDEPENDENT_AUDIT.md). It explicitly leaves general nonunit strata of coupled orders separate. Here the normalized source is a full semilocal ring, so partial uniformizers acquire all those strata. [The Teichmuller digit value-module theorem](TEICHMULLER_DIGIT_VALUE_MODULES.md) supplies an earlier complete unramified norm-bank algorithm with different degree dependence; this proof uses sparse multiplicative outputs directly. The generalized-Vandermonde stopping index and actual fractional-ideal/global patch are given above. The [quartic-tag theorem](../../ROTATION_INVARIANT_QUARTIC_TAG.md) supplies exact fractional inversion. The [quartic univariate processor](QUARTIC_TAG_UNIVARIATE_GAUSSIAN_PROCESSOR.md) supplies the Gaussian evaluation/readout composition.

The positive improvement is removing n^O(K0) Newton acquisition for large numerical degree with small native output rank. The theorem still does not acquire an attained tag, force a useful exponent support or Gaussian slope, or solve arbitrary-cap exact SVP. No geometric adequacy follows from the complete value module alone.

Review record: all four full working-copy analytical reviews through (10), Sections 1–6: PASS; all four full final-copy saved reviews PASS. Promotion changed only portable links, provenance and review metadata. No mathematical execution accompanies this proof.
