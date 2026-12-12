# Acquiring exact prefixes from an unknown bounded integer dictionary

Take a written physical sign chart with raw integer score \(A(x)=b_0+\sum_{i=1}^s b_i x_i\), where \(x_i\in\{-1,1\}\). The chart can also have a paid acyclic digit transfer and affine offsets. A native match uses \(A(x)=0\bmod p\). A named raw carry \(T\) asks for the exact integer equation \(A(x)=T\). The method uses a measured structural condition on the actual additive coefficients. It neither searches over literal prefixes nor requires the squared-prefix response to be positive. [Failure of the signed response on occupied charts](SIGNED_PREFIX_CUBE_LIMITS.md)

## A hidden approximate dictionary with no scale supplied

Suppose there are an unknown nonzero scale \(t\in\mathbb F_p\), an unknown vector \(\alpha\in\mathbb F_p^r\), and integers
\[
               c_{ij}\in[-K,K],\quad e_i\in[-H,H],
               \qquad t b_i=c_i\cdot\alpha+e_i\bmod p.                  \tag{1}
\]
The algorithm is given \(r,K,H\) as work caps. A failed capped search gives no emptiness claim about the original chart. Numerical bounds on \(\alpha\), \(p\), or the \(b_i\) are unnecessary.

Let \(k\le r\) be the true rational rank of the integer rows \(c_i\). If \(k=0\), use the same formulas with an empty pivot list and \(D=1\). Otherwise choose \(k\) independent coefficient columns, then a maximum absolute \(k\)-by-\(k\) minor within those columns. Write \(J=(j_1,\ldots,j_k)\) for its row indices and \(D\) for its positive absolute determinant. Cramer's rule gives, on the selected columns and therefore on every column,
\[
              D c_i=\sum_{j=1}^k a_{ij} c_{j_j},
                   \qquad |a_{ij}|\le D,\quad
                   1\le D\le (kK)^k.
\]
The bound on replacement minors is exactly the maximum-volume choice. Consequently
\[
        t\bigl(D b_i-\sum_j a_{ij} b_{j_j}\bigr)
                     =D e_i-\sum_j a_{ij}e_{j_j}\bmod p,                \tag{2}
\]
with integer residual magnitude at most \(R_k=(k+1)D H\).

Blindly try \(k,J,D\) over the stated ranges, omitting \(D=0\bmod p\). If \(p\le(rK)^r\), the ordinary \(p\)-state exact counter is already within the parameter budget and can be used directly. For a tested pivot choice and physical row \(i\), enumerate the bounded coefficient vectors \(a\) from (2). If an exact zero discrepancy is attainable for that row, it places no constraint on \(t\). Otherwise every admissible \(t\) lies in the explicit set
\[
 \{\,u(D b_i-\sum_j a_jb_{j_j})^{-1}\bmod p:
                  |u|\le R_k,\ u\ne0\bmod p\,\}.
\]
The denominator is nonzero in this case for every tested \(a\). Intersect the sets over the constraining rows, including every failed set in the work. If no row constrains \(t\), take \(t=1\). For each remaining scale choose any bounded \(a_i\) for which the centered left side of (2) is at most \(R_k\); a missing row rejects that scale. No loop over \(p\) is needed in the large-prime regime. The promise makes one enumerated pivot choice succeed even if the original \(c_i,\alpha,t\) were entirely unknown.

The resulting certified presentation is
\[
                D t b_i=\sum_j a_{ij}(t b_{j_j})+\widetilde e_i\bmod p .
\]
Use \(k\) counters for the signed sums of the \(a_{ij}\) and one for the signed sum of the \(\widetilde e_i\). Each transition adds a known bounded integer vector. At the root, the accepted counters are precisely those satisfying the original native equation after this displayed conversion, because \(Dt\ne0\bmod p\). No approximate residual check replaces the original equation. Prefix pins subtract their actual counter increments, so one exact suffix tape gives all prefix counts and can unrank physical words.

With \(s\) signs the counter-state count is at most
\[
                    (2sD+1)^k(2sR_k+1).
\]
The costs for candidates, integer coefficient vectors, residuals and DP are polynomial in \(1+H\) and \((s+1)^{O(r)}(1+(rK)^r)^{O(r)}\), with polynomial input-bit cost. This is quasipolynomial for polylogarithmic \(r\) and logarithms of \(1+K,1+H\). For a paid acyclic graph, treat each actual edge's weight as one dictionary row. The bound uses its edge count for acquisition and maximum path length for counter size. Any further chart restrictions must already be present in the graph or paid separately.

A first-shell disjoint sign cube contains at most two native words when the total squared switch energy is at most the true minimum. Distinct nonantipodal solutions would have a shorter native half-difference. Thus after the modular counter, exact unranking of its at most two hits and verification of their original integer scores also decides the **named raw carry**. For a general chart without a bound on the number of native words this last conversion needs a separate readout; the modular count alone only answers the original residue question.

The same half-difference argument also limits this unconditioned DP. For a sign cube with total switch energy at most \(\mu\), all sign patterns have distinct residues except for at most one antipodal central pair. In fact nonantipodal equal residues give a shorter half-difference, and any antipodal collision is at the same residue as the cube center. Two such pairs would give a nonantipodal collision. Since equal counter states imply equal residues, the complete unconditioned counter table still requires at least \(2^s-1\) entries on this kind of cube. The target-conditioned transfer below uses a different width.

An integer dictionary \(b_i=c_i\cdot\alpha+e_i\) over \(\mathbb Z\) gives a direct alternative when the desired raw carry must be priced with arbitrary multiplicity. Use the same maximum-volume pivot construction with \(t=1\) and choose the coefficient options with integer residual at most \(R_k\). The same bounded counters now test exact equality against \(DT\), with no modular output filtering. The unknown large integer anchors are subsumed by the written \(b_{j_j}\).

## Tighten the dictionary before exact decoding

The pivot construction widens the bounds. For any acquired scale, a tighter fit with the original \(K,H\) is also checkable when \(r\) is small. Represent each \(\alpha_j\) by an integer in \([0,p-1]\). For each coefficient option \(c\in[-K,K]^r\) and each row, form the slabs
\[
              t b_i-H+\ell p\ \le c\cdot\alpha\ \le t b_i+H+\ell p
\]
with \(t b_i\) centered modulo \(p\) and the possible \(|\ell|\le rK+2+\lceil H/p\rceil\). The resulting fixed-dimensional arrangement, including its faces, makes the admissible coefficient lists constant on each cell. Intersect the cells with the integer box using fixed-dimensional integer feasibility, checking at least one valid choice for every row. The number of slabs and fixed-dimensional work enter the price. A checked fit may now use \(k=r\), coefficient bound \(K\), and residual bound \(H\) directly in its DP. The case \(r=1,K=1\) only needs intersections of unions of two cyclic integer intervals for the rows that cannot use zero.

## A separate target-conditioned digit transfer

For a named exact raw carry \(T\), reverse the sign directions with \(b_i<0\), put \(a_i=|b_i|\) and then use binary variables. This converts the condition to
\[
                    \sum_i a_i x_i = U,\qquad
                    U=(T-b_0+\sum_i a_i)/2 .
\]
Reject a noninteger or out-of-range \(U\), and account separately for \(a_i=0\). Choose an integer base \(B\ge2\) and write the input integers \(a_i,U\) in base \(B\). Include enough digit rows to flush any carry. At row \(\ell\) use
\[
        c_\ell+\sum_i a_{\ell i}x_i
                   = U_\ell+B c_{\ell+1},\qquad c_0=c_{\mathrm{end}}=0 .
\]
All carry values lie in \([0,s]\), regardless of the numerical radix, because individual digits lie in \([0,B-1]\). A variable meeting several digit rows is used from its first nonzero digit through its last. Local intervals can have holes. Let \(w_\ell\) be the number of these variables active at row \(\ell\). A variable used on only one row can be integrated out on that row. Group such variables by their identical nonzero digit value. With multiplicities \(n_{\ell j}\), the exact local sum table for this group list is obtained by trying \(\prod_j(1+n_{\ell j})\) count tuples and weighting each by its product of binomial coefficients. No literal pattern list is needed.

The transfer checks the **known target digit before releasing each row**. Its boundary is the carry and already chosen active bits, of size at most \((s+1)2^{\max_\ell w_\ell}\). Given an active assignment and one local sum, the next carry and its feasibility are forced. A work bound proportional to
\[
      (s+1)\sum_\ell 2^{w_\ell}\prod_j(1+n_{\ell j})
\]
times polynomial bit work is available before any chosen prefix or word. All quantities are computed from the original weights. One may try \(B=2^j\) over the input bit length or any comparably priced base menu, screening by this bound before building the tables. Under a physical prefix, pin its known active variables and subtract its fixed single-row digits from the corresponding target rows. The same bound pays exact counts and binary unranking even if the physical site order and digit order disagree. A general underlying physical graph needs its additional constraints enforced in this transfer. A pure sign chart has no such extra cost.

This decoder can have small width even when all unconstrained raw labels are different. For powers-of-two weights, for example, there are no multirow signs and every target bit directly fixes its local contribution. Its structural hypothesis is on the *written digit occurrences*, rather than any inference from the measured failure of a signed moment.

There is a stronger count when many crossing variables have the same **remaining quotient**. At row \(\ell\), group previously introduced bits by \(q_i=\lfloor a_i/B^\ell\rfloor>0\). Keep only the number selected in each type, including the multiplicity of old choices in the state weight. A new bit is introduced at the row of its first nonzero digit. Group the new bits by their current quotients too. The binomial rule gives the exact counts for those choices, and they may be added to the old counts of the same type. Given an old state and the new counts, the digit contribution is precisely
\[
                            \sum_q (q\bmod B)\,(\text{selected count of type }q).
\]
After validating the target digit, replace every \(q\) by \(\lfloor q/B\rfloor\), combine counts whenever types merge, and release type zero. An old pair of equal types can never separate again. Neither the future digits nor their target carry depend on the individual signs once their counts have been added. The entire transition therefore preserves prefix multiplicities. A previously pinned literal bit is forced at the time it is introduced.

If \(m^{\mathrm{old}}_{\ell,q}\) and \(m^{\mathrm{new}}_{\ell,q}\) are the two type cardinalities, this gives a word-independent work bound proportional to
\[
 (s+1)\sum_\ell
           \prod_q(1+m^{\mathrm{old}}_{\ell,q})(1+m^{\mathrm{new}}_{\ell,q})
\]
times polynomial bit work. Thus two input width bounds can be tried before committing to a transfer. The quotient type bound is strictly different from low literal crossing width. For \(a_i=2^m+2^i\), \(0\le i<m\), all \(m\) literal bits cross to the common high digit, and their full raw subset scores are all distinct by the low binary digits. Yet in base two at each low row all older active bits have the single quotient \(2^{m-\ell}\). Only a fresh bit can have a different type on that row. The bound is polynomial. The replay tests a 72-bit member of this score family, with all 72 variables active on the same row. That growing control is a numeric score instance and is separate from the native chart below.

## Actual occupied cube with a genuinely needed scale

The finite replay uses the actual degree-eight, prime-113 sign chart on sites \((1,3,5,6,7)\). Its row is \((35,48,40,44,-42)\), and at its first shell the named raw carry 113 contains one word. At \(r=1,K=1,H=6\), scale one fails the tight fit, even with a free field generator. In contrast the acquired scale 43 has generator 30 and the centered readings \((36,30,25,-29,2)\), with dictionary coefficients \((1,1,1,-1,0)\) and residuals \((6,0,-5,1,2)\).

The algorithm generates scales by intersecting the bounded-residual sets for physical pivots, and finds the tight one-generator interval fit after three scale tests. The largest attained counter table contains 31 states. The counter returns the two native signs and keeps the required original carry 113. The resulting word has an actual positive prefix of switch depth three for the previously optimized signed fit, even though its squared-prefix response and higher signed spectral responses failed at every depth. This only verifies extraction on the already specified physical chart. It does not supply a uniformly useful dictionary on arbitrary dense native rows. [Exact replay](../code/experiments/bounded_dictionary_prefix_acquisition.py)

A separate occupied native chart exercises the target-conditioned digit transfer at \(n=16,p=65537,\omega=2,e=19\). At rounded scale one, allow magnitude one at the first fifteen sites and magnitude two at the final site. The actual raw residuals are \(1,2,\ldots,2^{14},-1\). The fixed raw carry zero is attained and the physical cube has 65,536 paths. In base two each nonzero binary coefficient is used in one row, and the transfer handles the duplicated unit digit as one local type. It returns precisely two physical native words without listing the \(2^{16}\) paths or their global scores. This chart is above the first shell, whose original minimum is five. [Exact target transfer replay](../code/experiments/target_conditioned_digit_prefix.py)
