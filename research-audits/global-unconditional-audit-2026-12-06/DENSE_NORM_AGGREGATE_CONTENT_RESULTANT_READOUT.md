# Aggregate contents and resultant readout for a dense norm tag

Analytical proof audit, 9 December 2026. The original main proof received all four full working-copy reviews: PASS. All four fresh full reviews of the complete saved source, including Appendix A: PASS. This is a readout of supplied equations, not an equation supplier or a general norm-preimage algorithm. No mathematical execution is used.

## 1. Input and the inherited physical decoder

Let K=Q(zeta_(2n)) have dyadic degree n>=4, let I be an actual nonzero fractional O_K-ideal, and let q(x)=av_K(alpha x bar(x)) with alpha totally positive. Write g=(NI)^(2/n) GM(alpha), tau(zeta)=zeta^(-3), and W(x)=x^3 tau(x). For the quantitative readout choose sigma generating Gal(K/Q(i)), and put E=Fix(sigma)=Q(i). The algebraic assertions below hold for any automorphism sigma with E=Fix(sigma); the cited decoder cost is asserted only in its stated generator setting.

Let Z(x) be a supplied exact E-valued norm tag, with its formula, written height and evaluation cost charged. Ordinary relative field norms and written shifts/products are admissible with their actual expansion and bit costs. Supply a rational B>0 and finitely many nonzero written polynomials F_j(Y,Z) in K[Y,Z]. We seek all nonzero x in I with q(x)<=B satisfying

    F_j(W(x),Z(x))=0 for every j.                                      (1)

Additional exact original membership or class conditions may be filtered on the returned words. No freeness or principal generator of I is assumed. Zero, if requested, is tested separately. Zero polynomials are discarded; if none remain, this procedure supplies no restriction or coverage conclusion.

Appendix A reproduces the needed two-slot quartic-value readout, with tracked filtration, prime-search and exact-inverse inputs. Its exact interface for a written nonzero P(Y,V) of total degree Delta is: list every physical x in the original B-ball with P(W(x),sigma W(x))=0, with bounded-error expected quantum cost

    2^O(log^2(2n)) (2+n+Delta+n^3(B/g)^4)^O(1) poly(beta).              (2)

Here beta includes the original data and the written relation, with an absolute height exponent. This is the two-consecutive-slot case; it does not require P to vanish on the whole B-ball, be homogeneous, or pass a factorial slope test. Its proof uses J=I^3 tau(I), gamma=alpha^3 tau(alpha), g_gamma(J)=g^4 and tag cap U=n^3 B^4. A prime ell>max(Delta,8U/g^4) with Frobenius sigma gives a nonzero residue polynomial of degree at most Delta ell. Each residue is completed in its actual coset r+PJ, whose squared scale ell g^4 exceeds 8U, by the degree-one shifted construction proved in Appendix A. Exact quartic inversion and original tests finish all branches. The numerical threshold, all false roots and amplification over every completion call are charged. The older homogeneous binary theorem alone is not the dependency for (2).

## 2. Primitive parts and the aggregate residual

For each nonzero F_j compute its monic content in Y over K[Z] and divide:

    c_j(Z)=gcd of the Y-coefficients of F_j,
    F_j(Y,Z)=c_j(Z) G_j(Y,Z),       content_Y(G_j)=1,
    h(Z)=gcd_j c_j(Z), taken monic.                                    (3)

Constants are units for these gcds. These are ordinary univariate polynomial gcd and exact division operations over K. For any Z_0 in E with h(Z_0) nonzero, some c_j(Z_0) is nonzero. Therefore every word satisfying (1) outside h(Z(x))=0 obeys, for at least one such index,

    G_j(W(x),Z(x))=0,
    sigma(G_j)(sigma W(x),Z(x))=0.                                    (4)

The second equation applies sigma only to coefficients and to W(x); it uses the essential assumption sigma Z(x)=Z(x). No assumption that c_j or G_j themselves have coefficients in E is needed. The condition h=1 is weaker than requiring content_Y(F_j)=1 for every polynomial, or even for one polynomial.

## 3. The nonzero resultant and its degrees

Suppose m_j=deg_Y G_j>=1 and d_j=deg_Z G_j>=1. Set

    R_j(Y,V)=Res_Z(G_j(Y,Z),sigma(G_j)(V,Z)).                           (5)

This is a NONZERO polynomial over K. To prove this, specialize Y to a field element Y_0 preserving the Z-degree d_j, which is possible over the infinite field K. There are finitely many roots alpha of G_j(Y_0,Z) in an algebraic closure. For each alpha, sigma(G_j)(V,alpha) is not identically zero as a polynomial in V: otherwise all its V-coefficients would vanish at alpha, contradicting their gcd one in K[Z]. Choose V_0 outside the finite union of their root sets and also preserving the second Z-degree. The specialized polynomials have no common root, so their resultant is nonzero. Hence (5) was not the zero polynomial.

The Sylvester determinant is homogeneous of degree d_j in each set of coefficients. Consequently

    deg_Y R_j<=m_j d_j,  deg_V R_j<=m_j d_j,
    total degree R_j<=2m_j d_j.                                      (6)

Equation (4) implies R_j(W(x),sigma W(x))=0. This implication survives a drop of leading degree at a special word: a common finite root still makes the original Sylvester determinant singular. A nonzero constant resultant simply means that this branch has no physical zero. The resultant can have extra zeros; all returned words are filtered using (1), the original Z(x), ideal/class membership and q(x)<=B.

## 4. Constant and Z-independent cases

If G_j is a nonzero constant, the stratum c_j(Z(x))!=0 contains no solution of (1); no decoder call is needed. A primitive G_j independent of Y must be such a constant, since its only Y-coefficient is G_j(Z) itself.

If d_j=0 and G_j(Y) is nonconstant, factor it over K, retain its at most m_j field roots y, and invert W(x)=y using the inherited exact fractional quartic inverse. There are at most 2n nonzero preimages per y. Apply all original filters. Do not substitute the convention for the resultant of two Z-constant polynomials: that convention does not encode this branch's zeros.

For d_j>=1 use (5) and the supplied-zero decoder (2) separately for each j. It may return words outside c_j(Z(x))!=0, which are harmless after the original filters. There is no need to multiply the resultants or to assume that one of them vanishes throughout the cap. Deduplication of the union preserves every solution of (1) with h(Z(x))!=0, and every retained word really satisfies (1). The union can also contain some residual solutions; it is not asserted to exhaust the residual.

## 5. Finite E-root residual and exact coverage contracts

Factor h over K, list its distinct K-roots, and retain only roots fixed by sigma. This acquires precisely

    A={a in E:h(a)=0},        |A|<=deg h.                              (7)

Thus every solution omitted by the decoded union lies in one of the explicit residual fibres Z(x)=a, a in A. These fibres are not solved by factoring h. In particular a named relative norm value can have an infinite rational preimage; original ideal membership and the cap still matter. If A is empty, the decoded union is complete for (1), even when h is nonconstant. The sufficient condition h=1 makes A empty immediately.

If the supplied equations are certified on every original through-B word and A is empty, this gives the entire nonzero original B-ball, all ties included; an empty list certifies that ball empty. Its least word is a global minimum when the B-ball is nonempty. If only one global minimizer is known to satisfy (1), a least decoded word is globally shortest only when such a minimizer is also known to be outside the unresolved residual (or the residual has been fully handled). Without a coverage premise the output is complete for the supplied equations off the residual; any additionally recovered residual words are verified, but do not make that residual exhaustive. This is not an original global-minimum assertion. Requested-class minima are minima within that class unless global coverage is separately known.

## 6. Cost and remaining acquisition obligation

Put t=number of nonzero input equations and D=max_j max(1,deg_Y F_j,deg_Z F_j). Dense content, gcd, exact division and Sylvester calculations have cost polynomial in n,t,D and written input height; the resultant coefficient dictionaries have O(D^4) entries and total degree at most 2D^2. Determinant/subresultant height bounds keep every generated coefficient polynomial in these numerical parameters and the ORIGINAL height, with an absolute exponent on the latter. K-root factoring, fixed-field tests and direct W-inverse branches are charged at their written degrees and heights.

Composing all branches with (2), and amplifying across their finite work bound, gives bounded-error expected quantum cost

    2^O(log^2(2n)) poly(t,n,D, 2+n^3(B/g)^4, beta),                   (8)

where beta also charges the exact norm-tag evaluation/filter interface. At the outward universal unary minimum cap ng<=B<=2ng, the normalized tag cap is at most 16n^7. Thus quasipolynomial numerical degrees and equation count retain quasipolynomial n-cost with a fixed ORIGINAL-bit exponent. This cap contains a minimum but does not certify any supplied equation at that minimum. Neither useful equation acquisition nor elimination of nonempty residual norm fibres is proved here. No mathematical execution is used in this derivation.

## Appendix A. Complete two-slot quartic-value readout

This appendix proves interface (2). It credits the concurrent external readout below, while keeping the proof needed here in this source. Assume the input of Section 1 and a nonzero P(T_0,T_1) of total degree Delta. A nonzero constant has no zeros; otherwise Delta>=1. The setting remains sigma generating Gal(K/Q(i)), of order n/2. No arbitrary-order extension is asserted.

### A.1. Exact tag ideal, metric and cap

Acquire

    Y=W(x), J=I^3 tau(I), gamma=alpha^3 tau(alpha),
    g_J=(NJ)^(2/n) GM(gamma)=g^4,
    U=n^3 B^4.                                               (A1)

These are actual fractional ideals and metrics, not formal ideal classes. Every physical tag belongs to J. With h=alpha x bar(x), q(x)<=B implies that each positive conjugate of h is at most nB. Consequently

    q_gamma(Y)=av_K(h^3 tau(h))
       <=(nB)^3 av_K(tau(h))<=n^3 B^4=U.                    (A2)

This bound makes no profile-balance assumption. Norms of ideals and geometric means give g_J=g^4 directly. All written data have polynomial original height because the physical degree is fixed at four.

### A.2. A nonzero residue polynomial and its complete root list

Choose a rational prime ell representing sigma modulo2n, with

    ell>max(Delta,8U/g_J).                                   (A3)

This is an acquired finite search. Round the threshold upward using exact comparisons of n-th powers; choose an odd a above it in the prescribed class modulo2n, and a power of two M>a divisible by2n with M=O(n+Delta+U/g_J+1). Scan a modulo M with primality tests. Linnik's theorem bounds the first prime and the scan by (2+n+Delta+U/g_J)^O(1). This is the same lifted-progression argument recorded in the tracked [folded physical decoder](../dyadic-single-row/FOLDED_PHYSICAL_WORD_DECODING.md); any odd generator class works in that argument. Numerical U/g_J is charged, not treated as a bit-length parameter.

Factor X^n+1 modulo ell and choose a prime ideal pfrak above ell. Its residue degree is n/2 and its Frobenius is sigma, so sigma(pfrak)=pfrak. Choose c in an ordinary J-basis outside pfrak J by exact HNF membership. Then c generates J at pfrak and its residue is a basis of J/pfrak J over O_K/pfrak. Substitute (cT_0,sigma(c)T_1) into P, divide coefficients by one of least pfrak-valuation, and reduce. The result Pbar is nonzero over O_K/pfrak. All divisions are local coefficient normalization; fractional denominators and nonprincipal J are retained.

For Y in J, set t=(Y/c) mod pfrak. Frobenius gives (sigma(Y)/sigma(c)) mod pfrak=t^ell. Thus every desired tag yields a root of

    R(T)=Pbar(T,T^ell),       deg R<=Delta ell.               (A4)

The formal polynomial R is nonzero: the exponents a,b of every monomial have 0<=a,b<=Delta<ell, so distinct monomials have distinct integers a+ell b. Compute its distinct residue-field roots by gcd with T^(N pfrak)-T using modular powering, followed by verified finite-field factorization. The expected classical cost is polynomial in Delta ell,n,log ell and written heights, and at most Delta ell roots occur. If R represents the zero function on the whole residue field, the field size is at most its formal degree; every root is still charged by this same bound. No false residue is omitted from the work count.

### A.3. Complete shifted degree-one recovery in each residue

For a root t choose an integral lift t_hat and set r=c t_hat in J. Let L=pfrak J with its gamma metric. Candidate tags lie in r+L, and

    g_L=(N pfrak)^(2/n) g_J=ell g_J>8U.                     (A5)

Every nonzero z in L has q_gamma(z)>=g_L: the ideal (z)L^(-1) is integral, so AM–GM gives this bound. Hence two tags through U cannot occupy the same residue, since their difference would have squared grade at most4U. Uniqueness alone is not the algorithm; the following acquired linear equation supplies the point.

Use the actual coefficient module M_L=O_K plus L^(-1) S, of native ring rank two. Its polynomial c_0+c_1 S evaluates integrally at z in L. At each embedding make 1 and S+r orthogonal, with squared lengths 1 and rho/gamma, for rho=2U. Equivalently the squared coefficient norm is |c_0-c_1 r|^2+(rho/gamma)|c_1|^2. Its exact rational Gram is acquired by field arithmetic and normalized trace. The shift is unitriangular, so its squared determinant scale is sqrt(rho/g_L). At a point z with q_gamma(z+r)<=U the local squared evaluation norm is 1+gamma|z+r|^2/rho, whose geometric mean is at most exp(U/rho). Therefore

    g(M_L) GM(||ev_z||^2)
       <=sqrt(rho/g_L) exp(U/rho)
       =sqrt(2 exp(1) U/g_L)<1.                             (A6)

The strict inequality has fixed slack by (A5), for example using exp(1)<3. The tracked [canonical-filtration evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) applies in this fixed ring rank. For completeness, its reason is that the first term S_1 is semistable and has squared slope at most g(M_L). If an integral evaluation on S_1 were nonzero, its rank-one quotient would have squared slope at most that of S_1, whereas its image is a nonzero integral ideal of squared scale at least1. The operator-norm product in (A6) contradicts this. Thus every polynomial of S_1 vanishes at every sought z, simultaneously.

Acquire S_1 by the tracked fixed-rank canonical-filtration algorithm cited with that lemma; clear rational Gram denominators by a common positive scale without changing S_1. Choose any nonzero actual polynomial in S_1. A nonzero constant proves the residue has no point through U. Otherwise its sole root z=-c_0/c_1 is the only possible point: test z in L and q_gamma(z+r)<=U exactly. This is a bounded-error expected quantum quasipolynomial call with polynomial-bit input, including an empty residue. It is not an invocation of arbitrary-dimensional affine CVP.

### A.4. Exact physical inversion, all failures and provenance

For every recovered Y=r+z, test P(Y,sigma Y)=0 exactly. For Y!=0 the tracked [rotation-invariant quartic inverse](../../ROTATION_INVARIANT_QUARTIC_TAG.md) returns every solution of x^3 tau(x)=Y, at most2n, in polynomial written-bit time; it handles fractional tags and false proposals. For Y=0 only x=0 is possible. Apply all original ideal, cap, requested-class and equation filters, and deduplicate. This proves the complete supplied-zero contract in (2), not a promise that the supplied polynomial vanishes at a minimum.

There are at most Delta ell residue calls. Prime search, local ideal arithmetic, all HNF lifts and finite-field factoring have polynomial cost in n,Delta,2+U/g_J and beta. The data of L, its metric, target and shifted coefficient Gram have polynomial bit height in the ORIGINAL data and log ell. Charge a fixed-rank filtration call for every residue, whether occupied or empty. Amplify over this entire finite work bound with a logarithmic repetition factor, taking the union and retaining only exact original solutions. Candidate verification alone is not a completeness certificate; the bounded total error guarantee comes from amplification of the inherited filtration algorithm. Verified random finite-field factoring contributes its expected classical cost. Consequently the total bounded-error expected quantum cost is

    2^O(log^2(2n)) poly(n,Delta,2+U/g_J,beta),               (A7)

with an absolute ORIGINAL-height exponent, proving (2). At an outward rational ng<=B<=2ng, obtained by n-th-power comparisons and the Minkowski bound, U/g_J<=16n^7. This is a cap containing a minimum; the relation's coverage remains a separate premise. No homogeneous-only decoder or unpriced exact affine search has been substituted for the mixed supplied-zero readout.

Provenance: the two-slot construction is reproduced from Alexander Kolpakov's concurrent UNPUBLISHED, UNBUNDLED workspace manuscript `research-audits/dyadic-single-row/FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md`, audited at SHA256 `cc826da38c6515e698f66896eb9c973f651cebb13de23e96919ebedda4683e53`. Its earlier affine-ball antecedent is the separate UNPUBLISHED, UNBUNDLED workspace manuscript `research-audits/dyadic-single-row/MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md`, audited at SHA256 `5131195792071ef008b6d86997e0c1d09ba1644f33b24cab2c3300106bd9c346`. Neither manuscript is imported or represented as part of this publication. Appendix A reproduces the necessary tag transport, residue specialization and shifted degree-one completion, and explicitly cites the tracked filtration, prime-search and exact-inverse inputs used here.

Review record: root, proof auditor, Socratic peer and results auditor each fully read the original main proof through (8), Sections1–6, and the complete saved source through (A7), including Appendix A and its portable dependency treatment: PASS. The final freeze changes only factual review metadata; the mathematical body, tracked links and explicit unbundled provenance are unchanged. No mathematical execution or Git operation is used.
