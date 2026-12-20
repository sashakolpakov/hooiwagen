# Acquired integral metrics on explicit source families

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT ADDENDUM.** These results supply actual metric acquisition and minimum retention on the stated classes. They complement the conditional recovery theorem in the [introduction](INTRODUCTION.md); they do not establish its coverage premise for unrestricted inputs.

## 1. A correction can preserve a pure value without annihilating its tag

For the original form \(C=a\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)\), where \(a\) is a positive written integer, use the actual quadratic value lattice \(\mathbb Z^3\) with tag \((x^2,xy,y^2)\). The complete Gram family with pure value \((x^2-xy+y^2)^2\) is

\[
H(t)=\begin{pmatrix}
1 & -1 & t\\
-1 & 3-2t & -1\\
t & -1 & 1
\end{pmatrix}.
\]

Its integral positive members satisfy \(t\in\mathbb Z\) and \(-1/2<t<1\), so \(H(0)\) is acquired uniquely. The normalized tensor metric \(H_C/(2a)^2\) is \(H(1/4)\). Their difference has zero pure diagonal but does not annihilate the tag of \((1,0)\). The factorization

\[
(x^2-xy+y^2)^2=(x^2-xy)^2+(y^2-xy)^2+(xy)^2
\]

is unimodular on feature coordinates. Thus all six units and the three original minimum lines are explicit, with original grade \(2a\). The [complete \(A_2\) proof](../research-audits/global-unconditional-audit-2026-12-06/NONANNIHILATING_VERONESE_CORRECTION_AND_AN_EXACT_A2_UNIT_METRIC.md) checks arithmetic, positivity and readout at polynomial cost in the binary length of \(a\). This class already has a classical minimum reader.

## 2. A finite, exact correction processor

For an acquired integral positive form \(C\) on the same original \(\mathbb Z^N\) source, the [one-direction processor](../research-audits/global-unconditional-audit-2026-12-06/ONE_VERONESE_IDEAL_DIRECTION_AND_EXACT_INTEGRAL_POSITIVE_METRIC_ACQUISITION.md) acquires \(O(N^4)\) primitive quadratic-Veronese relation matrices \(K\), each of rank at most four. It searches each family \(H_C/c^2+\theta K\) separately. Extended gcd gives the exact affine integrality coset; a degree-at-most-four determinant gives the open positivity interval. An exact first-integer comparison decides the family without a numerical parameter scan.

The only grade that can support an actual unit tag is the acquired value content \(g=\gcd(C_{ii},2C_{ij})\). Therefore even binary-large \(g\) requires no grade enumeration. If an original minimum has \(C\)-grade \(g\) and one dictionary direction passes, ordinary unit listing in feature dimension \(P=N(N+1)/2\) and the complete projective reader retain that minimum. The processor decides its stated families; it does not assert that one passes on every input. The \(A_2\) family supplies a verified passing branch.

## 3. Anisotropic metrics for paths and graph cuts

For a written positive weighted path, all minimum words are signed interval indicators. The tags of all interval indicators form a unimodular basis \(V\), so \(H=V^{-t}V^{-1}\) is an acquired positive integral metric making every interval tag a unit. The [weighted-path proof](../research-audits/global-unconditional-audit-2026-12-06/WEIGHTED_PATH_LATTICES_AND_UNIMODULAR_QUADRATIC_TAG_METRICS.md) gives the dual interpolation functions explicitly. Already on unweighted paths of ranks at least three, its pure quartic differs from the fixed radial quartic, which is why the positive result is not a same-diagonal extension of the rank-two example. A supplied or independently acquired coordinate change is verified and fully charged.

For every written connected graph Dirichlet form, the [graph construction](../research-audits/global-unconditional-audit-2026-12-06/GRAPH_CUT_TENSOR_METRICS_AND_VERIFIED_ANISOTROPIC_PERTURBATIONS.md) acquires a polynomial tree portfolio by exact rational multiplicative updates. Its feasible packing has total weight greater than one third of the unknown minimum-cut weight. Consequently every minimum cut crosses at most two edges of some acquired tree. For each tree those cut tags form an actual unimodular quadratic basis, giving an integral metric on the same value lattice. Coarea proves that the original first words are exactly the signed minimum-cut indicators. Thus this input-derived metric bank protects every original minimum without a supplied cut, first grade or finite-shell oracle.

The same bank handles a verified perturbation \(G\) of an acquired integer graph form \(C_0\) when \((1-\varepsilon)C_0\le G\le(1+\varepsilon)C_0\), where \(\varepsilon=1/(4U+4)\) and \(U\) is the smallest weighted vertex degree. The integer gap above the \(C_0\) first grade forces every \(G\)-minimum into that first shell. A deterministic entry-rounding attempt acquires \(C_0\) on the stated class, and the final reader compares ORIGINAL \(G\)-energies. Some such perturbations have positive off-diagonal entries.

## 4. What the quantum step contributes here

The [ordinary integral algorithm](DUAL_GAUSSIAN_BOOTSTRAP.md) applies to every acquired integral positive feature metric, including its short-dual bootstrap and completeness amplification. Full quadratic projective consistency and original-energy checks remain classical. In the path and graph families the unit lists are already given by the interpolation bases, so the entire minimum reader is also deterministic classical polynomial time. These are proved source-derived metric families, not new complexity claims for path or graph minimum cuts.

The graph normalized squared minimum is at most \(2\); the verified perturbations have bound \(2(1+\varepsilon)/(1-\varepsilon)\). The rank-two family likewise has bounded normalized minimum. Growing-normalized-minimum and unrestricted one-minimum coverage remain open. The falling-factorial filters and later local arithmetic investigations are not part of this addendum.
