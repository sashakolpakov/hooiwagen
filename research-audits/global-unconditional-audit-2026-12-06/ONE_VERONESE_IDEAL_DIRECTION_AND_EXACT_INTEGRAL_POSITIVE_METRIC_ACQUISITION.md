# One Veronese-ideal direction: exact acquisition of an integral positive metric

Published constructive processor, 10 December 2026. This makes an input-derived family of nonannihilating corrections fully decidable, including arithmetic, positivity, all false branches and original-word readout. The rank-two A2 control is a passing member. The fixed pure diagonal also imposes an exact content condition, stated below; the processor is not a universal minimum-coverage theorem. No mathematical program, test or build is used in the proof.

## 1. Actual source, feature lattice and correction dictionary

Let \(G\) be a written positive rational original Gram on \(\mathbb Z^N\), \(N\ge2\), and let \(C\) be an acquired positive integral Gram on the **same** integer source. The acquisition of \(C\) and its original-coordinate height are charged. Put \(P=N(N+1)/2\), and use all raw degree-two monomials \(\Phi_2(x)\). Their actual value lattice is \(\Lambda_2=\mathbb Z^P\), from the values at \(e_i\) and \(e_i+e_j\); no saturation or shell oracle is used.

Let \(H_C\) be the integral positive tensor Gram satisfying
\[
 H_C(\Phi_2(x),\Phi_2(y))=(x^tCy)^2.
 \tag{1}
\]
It is acquired by embedding each mixed coordinate as \(e_i\otimes e_j+e_j\otimes e_i\) in the ordered tensor square. For a positive integer grade \(c\), set \(H_0=H_C/c^2\).

There is a polynomially sized, explicitly acquired dictionary of nonzero integral symmetric matrices \(K\) satisfying
\[
 \Phi_2(x)^tK\Phi_2(x)=0\quad\text{for all }x.
 \tag{2}
\]
Here is one complete dictionary of directions for the quadratic Veronese ideal. Group unordered pairs of degree-two monomials \((\alpha,\beta)\) by their degree-four exponent \(\alpha+\beta\). In each group fix one pair and subtract its product from each other pair. The relation \(2(Z_\alpha Z_\beta-Z_\gamma Z_\delta)\) is represented by an integral symmetric matrix: use entries one in both off-diagonal positions for \(2Z_\alpha Z_\beta\), or diagonal entry two when \(\alpha=\beta\). Remove zero relations and divide each matrix by the gcd of its entries. Every resulting \(K\) is primitive integral, has rank at most four, and satisfies (2). There are \(O(N^4)\) such matrices with bounded entries. Grouping coefficient monomials proves that their rational span is the entire quadratic relation space, but **the processor searches one direction at a time**, not every linear combination.

## 2. Exact affine integrality with no parameter scan

Fix one primitive dictionary matrix \(K\) and consider
\[
 H(\theta)=H_0+\theta K,\qquad\theta\in\mathbb Q.
 \tag{3}
\]
List its upper-triangular entries, including diagonals. Since their \(K\)-entries have gcd one, extended gcd acquires integers \(u_e\) with \(\sum_eu_eK_e=1\). Define the rational number \(\eta=\sum_eu_e(H_0)_e\). If (3) is integral, then \(\eta+\theta\) is an integer. Consequently
\[
 \{\theta:H(\theta)\text{ is integral}\}=
 \begin{cases}
 -\eta+\mathbb Z,&H_0-\eta K\text{ has integral entries},\\
 \varnothing,&\text{otherwise}.
 \end{cases}
 \tag{4}
\]
The converse follows because \(K\) is integral. Thus a single exact rational matrix test acquires the entire affine parameter lattice. The Bezout coefficients, \(\eta\), and every transported entry have polynomial written height. A nonprimitive supplied rational direction can first be cleared and made primitive, absorbing the scalar into \(\theta\).

## 3. Exact positive interval and a rational witness

Because \(H_0>0\), positivity in (3) is the open interval \((a,b)\) containing zero and bounded by the nearest negative and positive zeros of
\[
 p(\theta)=\det(I+\theta H_0^{-1}K).
 \tag{5}
\]
For a nonzero matrix satisfying (2), both endpoints are finite: such a matrix cannot be positive or negative semidefinite, because a zero of a semidefinite form lies in its kernel and the pure tags span the entire feature space. Equivalently the symmetric operator \(H_0^{-1/2}KH_0^{-1/2}\) has both signs. Between zero and the first zero eigenvalue all eigenvalues remain positive; outside that interval at least one has the wrong sign. This proves the interval characterization without a numerical positivity test.

Factor \(K=UV^t\) by exact rational elimination, with at most four columns. The determinant identity reduces (5) to \(\det(I+\theta V^tH_0^{-1}U)\), of degree at most four. Its coefficients have polynomial bit length. Exact real-root isolation and rational comparisons acquire \(a,b\), including repeated roots. No algebraic matrix square root is formed by the algorithm.

If (4) is nonempty, there is an admissible metric precisely when the open interval \((a+\eta,b+\eta)\) contains an integer. Take \(z=\lfloor a+\eta\rfloor+1\) and test \(z<b+\eta\), using exact algebraic comparison also when an endpoint is an integer. On success output
\[
 \theta=z-\eta,\qquad H=H_0+(z-\eta)K.
 \tag{6}
\]
This is a rational, in fact integral, positive Gram. Algebraic root bounds give polynomial bit height for \(z\); no numerical scan through the interval occurs. These steps decide **all** integral positive members of the one-direction family, although only one witness is needed.

## 4. The grade is acquired by a gcd

Set
\[
 g=\gcd\bigl(\{C_{ii}\}_i\cup\{2C_{ij}\}_{i<j}\bigr)>0.
 \tag{7}
\]
This is the exact value ideal of \(q_C\) on \(\mathbb Z^N\): basis values give the diagonal entries, while the value at \(e_i+e_j\) minus the two basis values gives \(2C_{ij}\). If an integral Gram of form (3) exists, then for every integer \(x\), its pure value \(q_C(x)^2/c^2\) is an integer. A rational number with integral square is integral, so \(c\mid q_C(x)\) for all \(x\), hence \(c\mid g\).

If that metric has an actual unit tag, its positive source value satisfies \(q_C(x)=c\), which implies \(g\mid c\). Therefore
\[
 \text{an actual unit tag in any family (3) can occur only at }c=g.
 \tag{8}
\]
The processor may reject **every other grade** without factoring \(g\), enumerating grades or calling a quantum routine. At \(c=g\), all failed arithmetic and interval tests are charged. The entire dictionary therefore supplies at most \(O(N^4)\) metrics, each acquired in polynomial written-bit cost, independently of the numerical magnitude of \(g\). If one starts with a separate written grade portfolio, (8) rejects its nonmatching branches by exact comparison; constructing or reading that portfolio is still charged.

This is also the exact scope limitation: if the auxiliary form's minimum exceeds its value content \(g\), no correction with this unchanged pure diagonal can produce a unit tag. In particular this mechanism alone does not reach high minima of a primitive-content auxiliary form. It is not a restriction on genuinely anisotropic or nonhomogeneous pure functions, nor on other supplied feature families.

## 5. Complete reader and field-product scope

For each passing metric, run ordinary integral unit listing in dimension \(P\), with acquired short-dual advice and the prescribed completeness budget divided over the whole dictionary. Every output unit is valid; on the joint completeness event every unit is present. Apply the full quadratic projective reader, checking every coordinate and the exact original integer line, then compare \(G\)-energies. Each call has at most \(2P\) units. False directions, nonpure outputs, both signs and all original-coordinate transports are paid.

If one original minimum has \(q_C(x)=g\) and some dictionary direction has a passing metric, then its tag is a unit for that metric by (1)--(2), and the reader recovers an original minimum. No successful word is supplied. More precisely, every projectively pure unit returned here has primitive original representative of \(C\)-grade \(g\): a primitive original vector has primitive full-Veronese tag, and a unit is primitive in the actual feature lattice, so their rational proportionality factor is \(\pm1\). This also justifies the direct grade check on every recovered line.

The same search covers field-product successes in each homogeneous rational span \(\operatorname{span}\{H_C,K\}\). The reviewed rational-tag descent divides by the positive unit tag value and takes normalized trace, yielding a rational integral positive Gram in that span. The correction remains zero on every pure diagonal. Unit value at a tag of grade \(c\) forces its \(H_C\) coefficient to be \(1/c^2\), so it belongs to (3), and (8) applies. Signed correction coefficients are allowed. This uses only the exact homogeneous-family descent, not a claim that an arbitrary affine slice is preserved before normalization.

All ordinary quantum calls have dimension \(P=O(N^2)\), hence quasipolynomial dimension dependence and a fixed polynomial exponent on original written height. The explicit A2 case has \(g=2\), and one dictionary direction yields the uniquely integral positive metric exhibited in [the A2 control](NONANNIHILATING_VERONESE_CORRECTION_AND_AN_EXACT_A2_UNIT_METRIC.md), historical private review SHA256 `ef738f4cf8f6d5bac7394fd69b34e95f67d910250e9b75e385d8783250da7374`. Thus the processor has a proved passing branch beyond tag-annihilating corrections. No assertion of universal coverage or preservation of all original minima on unrestricted inputs is made.

The [exact full-Veronese reader and primitivity](FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md) retain historical private review source `77171af525ec54b7242cbdef83cb2e8fd5991c5643768180d738170333c8eab7`; [homogeneous rational-tag descent](FINITE_READING_LABELS_AND_ONE_SIGN_INTEGRAL_SHEAR_METRICS.md) retains Section 0, historical private review `ed27d7feb7c157c3e985b4f7d89f03481be284bd8decf3b183be01d67b284e47`. The ordinary quantum extraction proof is the fully reviewed manuscript chain through [Fourier/bootstrap](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), historical private review `0e56cf3349c6516e09f0b788bc43e1340a921b6526d345907d86e22ef7480502`. Exact rational algebra, extended gcd and real isolation of degree-at-most-four rational polynomials are the stated classical operations. The referenced predecessor proofs are unchanged.
