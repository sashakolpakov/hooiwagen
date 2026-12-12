# Preparing an exact quadratic ball at large coefficient height

A separable rational quadratic cap on a product of integer progressions admits a uniform physical state with polynomial bit cost. An integer dynamic program prepares a rounded superset. Testing the original energy succeeds with probability at least \(1/(3D+1)\) in dimension \(D\), even inside a signed coordinate chart. The same rounded transfer supports a separate collision construction for an original lattice with arbitrary Smith congruences.

## Counting the rounded ball

Write \(q(y)=\sum_{i=1}^D g_i y_i^2\) with \(g_i>0\). On axis \(i\), allow \(y_i=a_i+s_i k_i\), where \(s_i>0\) and \(k_i\) belongs to an integer interval. Multiply the weights and cap \(B\) by a common positive denominator. This costs polynomially many bits. For each coordinate choose an index \(k_i^0\) minimizing the square on its interval. Put

\[
 b_0=\sum_i g_i(a_i+s_i k_i^0)^2,\qquad R=B-b_0,\qquad
 F_i(k)=g_i\big((a_i+s_i k)^2-(a_i+s_i k_i^0)^2\big).
\]

The cell is empty for \(R<0\). For \(R=0\) its exact support is the product of the local minimizers, including both indices whenever the minimum ties. For \(R>0\) set \(K=4D^2\). Give coordinate \(k_i\) the cost \(c_i=\lfloor K F_i(k_i)/R\rfloor\), and retain \(\sum_i c_i\le K\). Every exact word passes, and every retained word satisfies

\[
 q(y)<B+DR/K=B+R/(4D).
\]

Each cost from \(0\) to \(K\) occupies at most two intervals on its progression. To find them, compute the nested sublevel intervals \(KF_i(k)<(c+1)R\) by integer square roots and division, then take differences of consecutive intervals. The upper cost bound supplies finite endpoints even on an unbounded axis. With \(N_{D+1}(v)=1\) for \(0\le v\le K\), sum

\[
 N_i(v)=\sum_{(c,J):\,c\le v} |J|\,N_{i+1}(v-c).
\]

This takes \(O(DK^2)\) integer count updates and \(O(DK)\) space. Counts have at most the bit length of the product of the local range sizes plus one. A block \((c,J)\) contains \(|J|N_{i+1}(v-c)\) words. Division with remainder gives the index inside \(J\) and the new suffix rank. Reversing these steps ranks a word. Uniform index preparation followed by reversible unranking and erasure of the index prepares uniform physical amplitudes on the rounded cell. An ordinary two-level range flag from a power-of-two interval succeeds with probability greater than \(1/2\) whenever the count is positive.

## Exact energy selection

For a rejected word in the rounded cell, some coordinate satisfies \(F_i(k_i)>R/D\). Choose one such coordinate deterministically. On that axis replace \(k_i\) by

\[
 k_i^0+\operatorname{trunc}\big((k_i-k_i^0)/2\big).
\]

The index stays in its interval. Convexity, or the nondecreasing integer first differences along the chosen ray, bounds its new residual cost by \(F_i(k_i)/2\). The decrease exceeds \(R/(2D)\), whereas the original excess was less than \(R/(4D)\). The resulting word is exact-cap feasible. Given the image and the chosen coordinate, at most three original indices map to it. Thus

\[
 N_{\rm rounded}-N_{\rm exact}\le 3D N_{\rm exact}.
\]

An exact comparator followed by measurement prepares the uniform exact-cap state on success. Repetition uses at most \(3D+1\) trials in expectation. Amplitude amplification with a checked success flag uses \(O(\sqrt D)\) expected preparations and their inverses. Gate synthesis to a chosen accuracy adds the ordinary precision cost. A priced disjoint union of such cells can first select cells in proportion to their known rounded counts and apply one aggregate exact-cap test with the same success bound.

## Preserving midpoint collisions at full metric height

For a positive rational form on lattice coordinates \(x\), rational \(LDL^\mathsf{T}\) and denominator clearing give an injective linear change \(y=T x\) with \(y\) integral and \(q=\sum g_i y_i^2\). Smith arithmetic describes the original image \(L\) by congruences \(H_s y=0\bmod d_s\) and, when necessary, exact homogeneous rows. This transformation preserves the physical energy. The preparation above samples the diagonal ambient cell. Enforcing coupled Smith conditions is a further operation.

At positive cap \(B\) put \(\Delta=B/(4D)\). For every coordinate \(i\) use the two charts \(y_i\ge m_i\) and \(y_i\le-m_i\), where \(m_i\) is the least positive integer with \(g_i m_i^2\ge\Delta\). Each sign is a product-interval restriction, with its own baseline \(b_0\). Every nonzero word of energy between \(B/2\) and \(B\) has a qualifying coordinate. If only a higher cap is known, testing descending dyadic caps reaches this annulus for a nonzero minimum in polynomially many bit scales after rational denominator clearing.

Use the rounded rather than the exact cap for the path transfer. Attach the following additive score fields to each record.

* Include all physical parities, each exact row, and \(H_sy-2d_s k_s\) for every congruence. On the negative chart set every \(k_s=0\). On the positive chart encode each slack uniquely in a signed interval containing zero and all possible \(H_sy/d_s\) for native words in the chart.
* Compile the original exact predicate \(q(y)\le B\) into an acyclic deterministic Boolean circuit on a canonical bit encoding of \(y\). Choose a truth-table record independently for each gate, keeping only an accepting final gate. For each consumer wire record its chosen input bit minus its producer's output bit or the physical input bit. The full signed discrepancy vector \(e\) is additive in the chosen records. Use the two fields \((e,0)\) on the positive chart and \((0,e)\) on the negative chart. For fixed physical bits and fixed \(e\), topological propagation fixes each chosen gate input and output uniquely. The zero vector has a record exactly when the original comparator accepts.

All fields can be combined by mixed radix with computable bounds of polynomial bit length. To implement a polynomial-width path transfer for a long interval, visit the bits of its uniquely encoded index through the interval-bound automaton. Linear scores accumulate from bit weights. If needed, the deterministic verifier first converts the chosen progression index to physical coordinates. Integer parity is constant or a function of its least significant bit. A gate layer visits its constant-size truth table, while each slack bit has its own layer. These steps avoid a transition for every integer in a long band. The additional gate-choice paths serve the collision transfer. The uniform physical state in the previous section needs only a deterministic evaluation of the comparator.

Suppose two distinct records have the same label. If their physical word is the same, the chart sign is fixed, the congruence fields fix the slacks, the wire fields fix the gate transcript, and the digit path is canonical. Thus their words \(x,y\) in diagonal coordinates are distinct. Equal parities and row fields give the nonzero original lattice vector \(v=(x-y)/2\in L\). For records of the same sign,

\[
 q(v)=\tfrac12(q(x)+q(y))-q((x+y)/2)<B.
\]

Indeed each word has energy strictly below \(B+\Delta\), including at zero residual cap, while the common signed coordinate gives midpoint energy at least \(\Delta\). Opposite signs force both wire discrepancy vectors to vanish. Both words then have true energy at most \(B\), so \(q(v)\le B\).

At \(B=\mu(L)\) there are consequently no same-sign collisions. Any cross collision has \(q(v)=B\), which forces \(x=-y\) at energy \(B\) by the midpoint identity. Conversely a positive-chart minimum \(x\) collides with \(-x\) using its exact verifier and unique \(k_s=H_s x/d_s\). Every label occurs once or twice, with one double label for each antipodal minimum pair represented in the chart. For other caps any acquired double label still certifies a physical word within the original budget. The cost-ordered marked transfer can use this implication. A guarantee that it exposes a double label would require an additional argument about the marks or the native glue. [Parity-packed collision transfer](PARITY_PACKED_NATIVE_COLLISIONS.md) · [Full-input comparator](FULL_INPUT_ROOT_READOUT.md)

## Independent checks

Run `python3 experiments/high_height_physical_preparation.py` from the repository root. The portable script uses Python integer arithmetic and exact rational scaling. It tests state preparation through its classical counts, rank maps and inverses. [Executable replay](../code/experiments/high_height_physical_preparation.py)

* Sixty small rational cells passed exhaustive exact-support checks and 276 rounded rank/unrank inversions. A separate zero-residual progression attained its minimum at both \(-1\) and \(1\).
* A three-coordinate cell with cap \(2^{120}+389\) and a progression of stride seven had 1,971,450,501,333,850,140 rounded words. The DP used 82 bands and 1,594 count updates. An independent exact count over 910 pairs of short-coordinate indices, using a square root for the wide coordinate, found 1,895,119,083,610,336,868 feasible words. Both endpoints and 200 seeded random indices passed inversion.
* For \(g=(2^{96}+1,2^{96}+3,2^{96}+11)\) and \(y_0+4y_1+7y_2=0\bmod 13\), independent enumeration gives \(\mu=5\cdot2^{96}+45\) at \(\pm(1,0,-2)\). The three signed positive charts had rounded/exact counts \(18/18,18/16,18/16\) and double-label counts \(1,0,1\). This test uses two synthetic nonzero fault keys per physical input and a zero key only for an accepted input.
* A separate fixture exhausts the records of an actual Boolean verifier. Weights \((100,101,103)\) and \(3y_0+2y_1+y_2=0\bmod5\) have minimum \(201\) at \(\pm(1,1,0)\). Every digit in the three rounded charts has magnitude at most one. The cap predicate there is exactly \(\operatorname{NAND}(\operatorname{OR}(|y_0|,|y_1|),|y_2|)\). All twelve accepting local gate-choice pairs per physical word were included, with all four signed wire discrepancies. The three charts contained 360, 216 and 216 records. They gave respectively 359, 215 and 216 distinct labels and exactly the expected \(1,1,0\) double labels. The positive matching records use the nonzero slack \(k=1\).
