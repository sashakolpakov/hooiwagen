# Independent audit of a global numerical-threshold SA bound

The exact signed-magnitude encoding admits the following unconditional bound: every infeasible homogeneous scalar-graph threshold B≥1 has a Sherali–Adams refutation at degree at most 2 floor(B)+4. Quotient coefficient bit length does not enter the degree. The bound is global, but its dependence on the numerical threshold does not establish the requested quasipolynomial algorithm.

Use the encoding in [the arithmetic proposal](EXACT_ARITHMETIC_CERTIFICATE_QUESTION.md): physical magnitudes M_j=sum_h 2^h b_jh, physical signs s_j, values z_j=(1−2s_j)M_j, squared energy E=sum_j M_j², exact integer graph rows, and 1≤E≤B. Quotient coefficients use the same signed-magnitude format. Every graph equation and energy inequality has degree at most two before Boolean multilinearization. At degree D, literal cylinders through degree D are nonnegative, and each degree-two constraint is localized by cylinders through degree D−2.

## Zero extension

If a degree-D moment functional has L[b_S]=0 for a set of bits S, then every literal cylinder through degree D containing all bits in S positively has expectation zero. Indeed positivity and the partition by one additional literal give 0≤L[b_S b_j]≤L[b_S], and iteration proves the claim. Any multilinear polynomial whose monomials contain S and have degree at most D consequently has expectation zero. This is what permits later localizers without an implicit increase of degree.

## Binary integrality at degree two

Let M=sum_{h=0}^{m−1}2^h b_h be an unsigned binary number. A normalized degree-two moment functional satisfying the linear equation M=c and its one-literal localizations exists only when c is an integer in [0,2^m−1], and then its bit first moments are the unique binary digits of c.

For the highest weight w, if c<w then

    0=L[b(M−c)] ≥ (w−c)L[b],

so L[b]=0. If c>w−1, all lower weights sum to w−1 and

    0=L[(1−b)(M−c)] ≤ (w−1−c)L[1−b],

so L[b]=1. A fractional c strictly between w−1 and w forces both and is impossible. Out-of-range c is already excluded by 0≤L[M]≤2^m−1. A forced bit has all pair moments equal to the corresponding forced value times the other first moment, by degree-two cylinder positivity. It can therefore be eliminated from every one-bit localization, and the same argument descends through the remaining weights without increasing degree. An optional upper magnitude bound can further restrict the allowed integer c but is unnecessary for excluding fractional c.

For a signed equation a−Q(1−2s)M=0 with a/Q nonintegral, condition each value of the sign s. In every positive-mass sign branch, its localized equations give the impossible unsigned equation M=±a/Q. One sign literal and one magnitude-bit literal suffice. Because the original graph row has degree two, this costs at most four degrees beyond any existing conditioning cylinder.

## Support descent

Put b=floor(B) and D=2b+4. The expansion of E in physical magnitude bits has nonnegative coefficients and includes every magnitude bit with coefficient at least one.

For any physical magnitude support S of size b+1, localize B−E≥0 by b_S. Positivity of all additional monomials implies

    0≤L[b_S(B−E)]≤(B−|S|)L[b_S].

Thus L[b_S]=0. All degrees used are at most b+3≤D. If there are fewer than b+1 physical magnitude bits, this starting assertion is vacuous and descent begins at the largest support.

Suppose every support of size k+1 has zero moment, and fix a support I of size k≥1. Partition b_I by the signs of the physical coordinates touched by I. There are at most k such signs, so each conditioning cylinder c has degree at most 2k. If L[c]>0, every physical magnitude bit outside I vanishes under c and all needed extensions, by the zero-extension lemma and the induction hypothesis. The bits in I are fixed to one; the relevant signs are fixed by c. Physical values therefore act as one definite nonzero integer word in all subsequent calculations.

Its energy is fixed. If that energy exceeds B, the cap localized by c forces L[c]=0. Otherwise the assumed NO threshold means that this fixed word violates a graph congruence in at least one row. For that row, the fixed numerator a is not divisible by Q. Condition the row's quotient sign and apply binary integrality with a single quotient magnitude-bit localizer. Every discarded outside physical term has total degree at most

    degree(c) + one quotient sign + one quotient bit + degree(row)
    ≤ 2k+4 ≤ D.

The scalar signed equation cannot have positive conditional mass. Both quotient-sign branches vanish, so L[c]=0 after all. Summing over physical signs proves L[b_I]=0 and completes the descending step.

Eventually every physical magnitude-bit first moment is zero. Cylinder positivity kills their pair moments, so L[E]=0, contradicting E≥1. Hence the degree-D relaxation is infeasible. The case B<1 is immediate from the two energy inequalities. A rational Farkas refutation exists because the displayed LP has rational data.

## Written height and actual cost

For Q≥2, choose the coefficients of H in [0,Q−1]. Every entry of its negacyclic multiplication matrix has absolute value at most Q−1. Any physical word with energy at most B satisfies sum_j |z_j|≤sum_j z_j²≤B. Thus each graph quotient obeys

    |k_i| ≤ floor((Q−1)B/Q) < B.

This sharper valid bound gives O(log(B+1)) bits per quotient, independent of the numerical size of Q. Q=1 is the whole coefficient grid and is immediate. Even without using this sharper bound, the proof degree above does not depend on quotient bit count.

There are O(n log(B+1)) Boolean variables for a scalar graph with these bounds. Materializing and exactly solving the degree-D LP therefore takes (n log(B+1))^{O(B)} times a polynomial in the written coefficient lengths. This is polynomial for fixed numerical B and quasipolynomial when B is polylogarithmic in n. It matches the scale of enumerating physical vectors by at most B signed-unit contributions. Height compression bounds the written size of B, but B itself may remain exponential, so this theorem does not complete the unrestricted target.

## Constructive scalar certificates and independent replay

The [scalar constructor](../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/certificate.py) makes the binary integrality step explicit without an LP. It returns a flat identity −1=sum_j c_j C_j+f h, with nonnegative rational c_j, literal cylinders C_j, and the original scalar equation f. Unsigned identities have formal SA degree two; signed identities have formal degree four. Forcing a bit to zero constructs a certificate for −b; forcing it to one constructs one for −(1−b). To extend a forced wrong-bit literal z against another literal l, the negative product −zl is represented by the existing proof of −z plus the positive cylinder z(1−l). Consequently an existing proof is never multiplied by the new literal, which is the essential degree-preserving step.

For width m and target bit height h, there are O(m²) distinct flat rows. Every recursive dependency path strictly descends the bit positions. Each path uses each forcing denominator at most once; the product of the O(m) forcing denominators, each of O(m+h) bits, is a common denominator for the complete certificate. The corresponding numerators have polynomial bit length as well: binary weight factors and the number of descending paths add O(m²+mh) bits. Thus the scalar construction has polynomial output bit size and polynomial arithmetic cost, not merely constant degree.

The frozen constructor panel contains 98 controls through width 64. [Our independent checker](../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/independent_check.py) imports no constructor code and expands the 40 stored full certificates through width eight using a separate polynomial representation. All identities, nonnegative weights, legal variables, formal degree bounds, and hashes passed. It also independently enumerates the 42 controls through width four and checks integer representability for all 98 recorded statuses. [Independent results](../../../code/research-audits/global-unconditional-audit-2026-12-06/binary-scalar-sa/independent_results.json) explicitly exclude regeneration of the 30 larger refutation artifacts; those retain the original constructor's exact checks and hashes.
