# Exact capped word recovery from an isolated quadratic value

Research audit, 9 December 2026. All four full revised working- and final-copy reviews through (4), Sections1--4: PASS (Socratic peer/author, root, proof auditor and results auditor). Mathematical body and citations are frozen after all four final reviews. No mathematical execution is involved.

## 1. A polynomial-height quadratic encoding

Let L be an original ordinary lattice with an acquired integer basis, so its words have coordinates z in Z^N. Its positive rational quadratic energy is q(z)=z^T Gz. Let C0>0 be a written rational original cap. This lemma is valid in any ordinary rank; its later quartic-tag application is unary. The original coordinate map, metric, cap, and membership constraints remain part of the input.

Acquire the exact positive rational grade step Delta for q(Z^N): after clearing a common denominator, take the gcd of the integers representing G_ii and 2G_ij. Then q(z) lies in Delta Z for every original word. The equality of the generated grade group follows by testing e_i and e_i+e_j. No assertion that every nonnegative multiple of Delta is attained is needed.

The real ellipsoid q<=C0 gives coordinate bounds

    |z_i| <= sqrt(C0 (G^-1)_ii).

Choose an integer R>=1 at least all their ceilings, put A=4R+1, and define the integer linear reading

    ell(z)=sum_(i=0)^(N-1) A^i z_i,
    T=ell^T G^-1 ell,
    epsilon=Delta/[8(1+C0 T)],
    Q(z)=q(z)+epsilon ell(z)^2.                         (1)

Here ell in the expression for T denotes its coefficient column. Cauchy gives ell(z)^2<=T q(z). Thus, throughout the original cap,

    0<=epsilon ell(z)^2<Delta/8.                       (2)

The numerical R and A may be exponential in the original bit height. Their bit lengths are polynomial. Each coefficient of ell has O(N log A) bits; exact matrix inversion, Delta, T, epsilon, and the Gram G+epsilon ell ell^T all have polynomial bit height in N and the original data. In particular, the construction does not enumerate the coordinate box or all possible ell-values.

Balanced-base uniqueness gives

    ell(z)=ell(w) => z=w,
    ell(z)^2=ell(w)^2 => z=+w or z=-w                 (3)

for z,w in [-R,R]^N. Indeed, their difference, or their sum, has coefficients in [-2R,2R], the full balanced digit range for the odd base A. A nonzero highest digit cannot be canceled by all lower digits. Consequently each Q-value has at most one original plus/minus pair in q<=C0: the grade part is separated by (2), and then (3) applies. If the cap contains a nonzero original minimum, Q also uniquely isolates a plus/minus pair among the nonzero original q-minima. Higher q-grades cannot overtake that pair, since their q-values differ by at least Delta and Q>=q.

## 2. Decode any supplied value, including false proposals

Given a rational number a, first reject it if a<0. Form exactly

    q_a=Delta floor(a/Delta),
    t_a=(a-q_a)/epsilon.                              (4)

For an actual original cap word with Q(z)=a, equation (2) forces q(z)=q_a and ell(z)^2=t_a. Test whether t_a is a nonnegative integer square. A rational perfect-square test is not enough: ell(z) is an integer. If the test fails, return no words.

For the nonnegative integer square root s, decode s and -s in balanced base A. Repeatedly take the unique remainder in [-2R,2R], divide the difference by A, and perform exactly N steps. Reject unless the final quotient is zero and every digit lies in [-R,R]. This produces at most two coordinate vectors. Map them back to the ORIGINAL source and test all required original membership conditions, q(z)<=C0, q(z)=q_a, and Q(z)=a by exact arithmetic. Deduplicate zero when it occurs; discard it separately if the requested problem concerns nonzero words. These exact tests cover every false rational proposal as well as every actual value.

The decoder is complete for the original cap and costs polynomial time in N, original bit height, and the supplied value's bit height. Integer square roots and balanced-base divisions have polynomial bit complexity. There is no dependence polynomial in the numerical R, 1/epsilon, or number of possible grades. Neither injectivity nor complete recovery is claimed outside the declared cap/coordinate box.

## 3. Rational roots and the fixed-field content branch

Let h(Z) be a supplied nonzero univariate polynomial over a written number field, with numerical degree and coefficient heights charged. In a rational field basis write h=sum_j omega_j h_j with h_j in Q[Z], and take the monic rational gcd g of its nonzero h_j. A rational a is a root of h if and only if it is a root of g. Exact factorization over Q lists at most deg h rational roots with polynomial bit cost in the field degree, numerical polynomial degree, and written coefficient heights. Apply Section 2 to each. Nonrational roots cannot equal an original Q-value. This yields all original cap words whose Q-values are roots of h, with at most two proposals per rational root before original checks. Rational root heights and every rejected root are charged; no number-field root-listing oracle is needed.

In the unary dyadic setting, retain the original invariant metric q as the outer cap/readout metric, and use W(x)=x^3 sigma_(-3)(x). The ONE-quadratic arithmetic theorem applies to the feature Q and the additive readings needed to form W. The fixed-field content/resultant procedure for a supplied nonzero bank F_j(W,Z) uses only that the actual scalar Z-value is fixed by the relevant field automorphism. The rational value Z=Q(x) satisfies that requirement even though the quadratic FORM Q is not Galois invariant: applying sigma to an evaluated equation keeps the same rational Q(x).

Therefore the supplied-bank reader separates into its existing primitive-resultant branches and the common content polynomial h(Q). The primitive branches retain the original q-cap and the previously priced quartic-value reader. Every rational common-content root is now handled by Section 2. Unlike an unencoded energy value q(x), a supplied Q-value does not leave an unresolved shortest-word fibre. This statement is conditional on a supplied nonzero bank and on all the existing reader's numerical cap, degree, and coefficient costs; it does not acquire that bank.

For a certificate covering a Q-cap rather than the entire q-cap, filter all returned words by that Q-cap. One safe workflow is to take an actual original incumbent of energy C, set C0=2C, and construct (1). Its Q-value is below C0 because C>=Delta. Hence a target Q-cap no larger than that incumbent is contained in q<=C0. A complete reader plus a bank covering that Q-cap proves emptiness when its filtered list is empty; an arbitrary supplied root alone proves no such coverage. The least nonzero Q-value among a complete minimum-containing list has the least original q-grade by (2).

The operative published inputs are [QUADRATIC_AND_READING_VALUE_MODULES.md](QUADRATIC_AND_READING_VALUE_MODULES.md), [DENSE_NORM_AGGREGATE_CONTENT_RESULTANT_READOUT.md](DENSE_NORM_AGGREGATE_CONTENT_RESULTANT_READOUT.md) (including its supplied-zero Appendix A), and [exact quartic-tag inversion](../../ROTATION_INVARIANT_QUARTIC_TAG.md). This lemma adds the capped rational-value decoder. It does not alter their outer cap contracts, infer that an arbitrary scalar norm mixture has the same readout, or extend a unary reader to higher module rank.

## 4. What the encoding does not provide

The very small epsilon has compact bit size but can produce a very small isolated Q-grade gap. Any search needing numerical 1/epsilon, the inverse grade gap, or a comparably small strict certificate margin must pay that cost separately. Exact root recovery in Section 2 uses only bit arithmetic and does not incur that numerical gap cost.

No theorem here supplies an integer-valued relation with a passing continuous bound, a successful coefficient support, or a global shortest-word algorithm. The conclusion is narrower and constructive: supplied isolated-Q values, including pure content roots in an otherwise valid reader, have complete polynomial-bit original-word recovery inside the declared cap.

All four full revised working- and final-copy analytical reviews through (4), Sections1--4: PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata.
