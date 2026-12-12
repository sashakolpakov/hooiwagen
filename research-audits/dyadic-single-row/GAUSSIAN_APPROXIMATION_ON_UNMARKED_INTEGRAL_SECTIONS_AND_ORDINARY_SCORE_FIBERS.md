# Affine lists and approximation on unmarked integral sections

Let \(L\) be a positive integral lattice with its written rational metric and a dyadic cyclotomic isometry of fixed native rank \(r\), degree \(n\), and ordinary dimension \(d=rn\). Supply a lattice \(H\) of positive rank \(m\) by a rational basis in that same physical space. Suppose its bilinear Gram matrix is integral. Write
\[
       b=[H:H\cap L],\qquad D=\det\operatorname{Gram}(H),\qquad
       H^\#=\{v\in\mathbb RH:\langle v,H\rangle\subseteq\mathbb Z\}.
\]
The rank, indices, and metric are computed from the input. \(H\) may have any codimension and need not be saturated or carry a mark. All centers are rational. Ambient centers may first be projected orthogonally to the lattice span, retaining the squared perpendicular cost.

Fix \(C\ge1\). There are bounded-error quantum algorithms with the following guarantees.

* On either \(H\) or \(H^\#\), list every word in every closed affine ball of squared radius \(C\), including ties.
* On \(H\), approximate CVP at any center and every ordinary successive minimum simultaneously in length within
\[
 F_H=O\!\left(1+\sqrt{m/C}\bigl(\log(2m)+\sqrt{\log(2D)}\bigr)+m/C\right).
\]
On \(H^\#\) the same bound holds with the \(\sqrt{\log(2D)}\) term omitted. For positive rank the output for the successive minima is an independent frame, in order. Each distance or successive minimum of square at most \(C\) is attained exactly on the joint completeness event.
* The time at fixed confidence is
\[
       (2bD)^{O(1)}\,2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta)
\]
with fixed exponent on the original input bit length \(\beta\). The constants in the approximation factors are absolute. A supplied complete ambient cap-\(C\) algorithm with a larger parameter range can be substituted at its actual clock, including its coherent preparation costs. The intrinsic determinant of \(H\) and its incoming index \(b\) enter numerically.

The parent is needed only for its complete bounded-radius list at every rational center. In the stated case its least squared canonical slope is at least one, since every positive-rank Gram determinant of a sublattice is a positive integer. Hence the all-fixed-rank affine list applies. The Gaussian preparation uses the finite Fourier decoder with an unmarked ordinary lattice inside it. [Complete marked affine lists](COMPLETE_AFFINE_BALLS_IN_EVERY_FIXED_CYCLOTOMIC_MODULE_RANK.md) · [All-center finite Gaussian decoder and independent-frame construction](QUOTIENT_GAUSSIANS_AND_ALL_SUCCESSIVE_MINIMA_AT_FIXED_CYCLOTOMIC_RANK.md)

## An affine-list oracle through every cut

For any integral section \(S\subseteq H\) reached below put \(j=\det\operatorname{Gram}(S)\). One has \([S:S\cap L]\le b\) and \([S^\#:S]=j\). To list \(S\) in a ball about \(z\), take one representative \(t\) of each coset modulo \(S\cap L\). List the parent \(L\) about \(z-t\) and retain exactly \(t+y\) with \(y\in S\cap L\) and the prescribed original cost. For \(S^\#\) use its at most \(bj\) cosets modulo \(S\cap L\) in the same way. All inclusions, representatives, projections and membership tests follow by integer normal forms. The cosets and the premise use the actual section even when it is nonprimitive. For the zero lattice use a direct membership and radius comparison.

Start with \(S=H\). List the origin ball in \(S^\#\) at squared radius \(1/2\). If it contains a nonzero vector of squared norm strictly less than \(1/2\), divide its integral dual coordinates by their content to obtain a primitive \(v\). Replace \(S\) by \(S'=S\cap v^\perp\). Since \(\langle v,S\rangle=\mathbb Z\), the spacing of consecutive affine layers is \(1/\|v\|\). Volume multiplication gives
\[
                   \det\operatorname{Gram}(S')=j\|v\|^2<j/2 .
\]
Thus at most \(\log_2 D\) ordinary independent directions are removed. Every accepted direction, its primitivity and the new determinant are checked exactly. A rank-zero endpoint is allowed. At a positive-rank terminal \(K\), the full-list event gives \(\lambda_1(K^\#)^2\ge1/2\). Each kernel is saturated in its own parent, so \(K\) is saturated in \(H\), irrespective of the original embedding. The quotient \(Q\) is the actual orthogonal projection of \(H\) along \(\mathbb RK\), of ordinary rank \(t\le\log_2 D\), with its physical metric and a rational integral-coordinate section for lifting labels.

## Gaussian sampling on the terminal section

Write \(\Theta_u(A)=\sum_{y\in A}\exp(-\pi u^2\|y\|^2)\). All sublattices of the integral \(K\) have covolume at least one. With \(\tau=10(\lceil\log_2(2m)\rceil+2)\), reverse Minkowski gives \(\Theta_\tau(K)\le3/2\). Poisson summation bounds the Gaussian mass of any translated lattice by that of its centered copy. Decomposing \(K^\#\) into its cosets of \(K\) therefore gives \(\Theta_\tau(K^\#)\le 3D/2\). For \(s\ge\tau\),
\[
 \sum_{0\ne y\in K^\#} e^{-\pi s^2\|y\|^2}
       \le (3D/2)e^{-\pi(s^2-\tau^2)/2}.
\]
This is the only place where the terminal dual gap is required. [Regev and Stephens-Davidowitz, reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01)

For target \(z\in\mathbb QK\) prepare the discrete Gaussian of width \(s\) about \(z\) on \(K\). In the finite Fourier construction the decoder acts on the dual \(K^\#\) at each fine-grid center. Use its complete affine list at squared radius \(C\), choose a closest listed representative with fixed ties, and use a designated failure if the list is empty. The centered fine-grid bound on squared-radius loss is \(2^{m/2}e^{-2\pi s^2 C}\). Competing-representative loss is bounded by the preceding nonzero dual mass. For example take \(s^2\) to be the least power of two strictly above the maximum of
\[
 4,\qquad \tau^2+16\bigl(\lceil\log_2(2D)\rceil+\ell+10\bigr),
                 \qquad 16(m+\ell+10)/C,\qquad \ell=\lceil\log_2(1/\epsilon)\rceil .
\]
Increasing an absolute constant if necessary pays both terms at order \(\epsilon^2/512\), as well as truncation and coherent list errors in the cited Gaussian compiler. The compiler then gives vector error at most \(\epsilon\), uniformly over rational centers of the written height. For \(\epsilon=1/64\), shifting the Gaussian normalizer by Poisson and splitting its tail exponent in half show constant probability of a sample at distance at most \(2s\sqrt m\) from its target. This uses the mass bound on the literal dual at every center. Independent repetition and exact distance verification raise confidence without enlarging \(s\). For known bounds and rational comparisons use a rational upper bound \(A\) between \(2s\sqrt m\) and \(4s\sqrt m\); return a sample within \(A\). Thus
\[
                  A=O\!\left(\sqrt m(\log(2m)+\sqrt{\log(2D)})+m/\sqrt C\right).
\]
[Gaussian decoder and tail estimates](GAUSSIAN_SAMPLING_AND_LINEAR_RADIUS_GAIN_FROM_AFFINE_IDEAL_LISTS.md)

For \(H^\#\) apply the same argument immediately with dual \(H\). Integral \(H\) has nonzero squared minimum at least one and \(\Theta_\tau(H)\le3/2\). Its affine decoder uses at most \(b\) parent lists. There are no cuts, and the factor \(D\) drops out of the width bound. Its original exact ball uses at most \(bD\) lists.

## Exact low-dimensional quotient and lifts

For CVP on \(H\), project the center to \(Q\), solve exact ordinary CVP there, and lift a minimizing label to \(w\in H\). Use the Gaussian additive approximation in \(K\) on the projection of \(z-w\). Its result, translated by \(w\), has squared distance at most
\[
                    \operatorname{dist}(z,H)^2+A^2 .
\]
Indeed the squared quotient cost is a lower bound on the original optimum, and the two residuals are orthogonal. Compare with the cheapest result of the exact original closed cap \(C\), if any. This attains all distances of square at most \(C\) and gives the claimed factor at larger distances. A center in an arbitrary written affine translate \(x_0+H\) is treated by subtracting \(x_0\) and returning it in the answer. If \(K=0\), the low-dimensional quotient solve already gives the exact answer.

For successive minima take one shortest representative of every coset of \(3Q\) in \(Q\) by exact CVP. For each length cutoff \(R\) the returned representatives of length at most \(R\) span all words of \(Q\) through \(R\). If this failed, take a shortest counterexample \(y\) outside their span. Its coset representative \(y'\) has length at most \(\|y\|\) and lies in their span. Then \((y-y')/3\) is a shorter word outside the same span, a contradiction. This argument allows arbitrary choices among tied closest representatives.

Lift each representative to \(H\), correcting its \(K\) component with the additive procedure, so its squared length is at most the representative's squared length plus \(A^2\). Obtain a full independent frame in \(K\) of lengths at most \(5A\) by choosing a rational target orthogonal to the current span at distance between \(2A\) and \(4A\) inside \(K\), and using the additive routine. Choose the normal again from the verified physical columns at each step. Include also the entire original cap-\(C\) list. Sort by squared norm and greedily retain independent vectors. If \(\lambda_i(H)^2>C\), the projection of \(i\) independent words through \(\lambda_i\) spans at least \(i-\dim K\) dimensions at that quotient cutoff. Together with the kernel frame, the pool therefore contains \(i\) independent vectors of length at most \(\max(5A,\sqrt{\lambda_i^2+A^2})\). For smaller minima the full cap list itself suffices. The same argument for \(H^\#\) uses just its full cap list and the additive frame in that lattice. [Micciancio–Voulgaris exact ordinary CVP](https://eccc.weizmann.ac.il/report/2010/014/)

## Cost, confidence and ordinary trace fibers

All quotient calls together cost \(3^t2^{O(t)}\operatorname{poly}(\beta)=D^{O(1)}\operatorname{poly}(\beta)\). Exact rational Grams in dimension \(t\) admit a rational Euclidean realization by rational diagonalization and binary sums of squares without increasing the lattice rank. Every terminal label or direction actually used is checked for membership, cost, and rank. For a missing dual vector on a failed list the algorithm may stop early, an event included in the completeness error. The accepted cuts still have decreasing verified determinants on every execution. During Gaussian preparation realize all \(bj\) individual parent calls at a uniform pointwise error budget, retain their records, combine the exact membership-filtered lists reversibly, and undo them in the inverse circuit. Charge all oracle calls and bounded auxiliary registers. Classical preparation and all later independent uses of the terminal sampler have polynomial or \(D^{O(1)}\) multiplicity; a union bound and verified fixed-fidelity trials give the announced total confidence. The approximation clock treats target bit lengths uniformly.

All section heights can be bounded anew in original coordinates. Since \(bH\subset L\), every basis wedge of \(bS\) has physical norm at most \(b^{m}\sqrt D\) in the appropriate exterior power. Its ordinary integer minors are bounded by this quantity times \(\max(1,\lambda_{\min}(G_L)^{-m/2})\), where the ambient Gram is in its supplied basis. Its logarithm is polynomial in \(d,\beta,\log(2bD)\). A column HNF on independent pivot rows and Cramer's rule on the remaining rows therefore give a true bounded-height basis at each step. Normal forms, rational projections, quotient sections, the finite Fourier grid and verified near-target outputs have polynomial bit height in these inputs. Recompute from the bounded bases to avoid compounding height exponents over the cuts. The same checks and time caps bound the work on a failed branch.

For example take integral unimodular \(L\) and impose \(k\) ordinary integral linear readings with dual norms at most \(d^a\) for a fixed \(a\). Reduce to independent readings, test joint attainability and lift an attained symbol by Smith form. The kernel \(H\) is saturated in \(L\). Its Gram determinant equals that of the saturated lattice generated by the physical dual rows: the two orthogonal primitive sections have equal covolume by unimodularity. Saturation and Hadamard give \(D\le d^{2ak}\) and \(b=1\). Thus every such fiber, at an arbitrary target and with no induced cyclotomic action, has the stated clock when \(k=O(\log n)\). All symbols from any supplied quasipolynomial menu can be tried and every failed trial charged. Subtract the minimum real squared residual perpendicular to the affine space before applying its closed-cap guarantee. This gives an exact decision when the remaining squared allowance is at most \(C\). At a larger allowance the approximation gives a promise-gap decision or a verified word within the requested cap if one is obtained. A generally exact yes/no at the original high first grade is still needed for the unrestricted one-reading reduction.

When \(b,D\le 2^{O_r(\log^2(2n))}\), the earlier height-reduction wrapper also yields a single \(o_r(n)\) length approximation for these unmarked sections and their duals at clock \(2^{O_r(\log^2(2n)w(n))}\operatorname{poly}_r(\beta)\), for any efficiently computable integer \(1\le w(n)\le\lceil\log_2(2n)\rceil\) tending to infinity. To see this, run the unmodified \(C=1\) algorithm and budget each increasing integer \(C\) trial as in that wrapper, including all padded coherent parent calls. Return the best verified word or pooled greedy frame. The preliminary determinant cuts can use the fixed \(1/2\) oracle throughout. At each fixed \(C\) the parent cost has a common exponent on original height by compression, and the bounds above add a fixed power of \(bD\) and a fixed polynomial in the written data independent of \(C\). Apply exact size checks before \(C\)-dependent subroutines and a bound on total work per trial. A timed-out trial adds only verified candidates; it cannot certify completeness. At a fixed affordable \(C\), the factor divided by \(n\) has limit superior at most \(O_r(1/C)\) uniformly since \(m\le rn\) and \(\log D=O_r(\log^2 n)\). Every fixed integer is eventually affordable, which proves the limit without a rate for the widening cutoff. [Uniform height reduction and guarded portfolio](HEIGHT_REDUCTION_FOR_CYCLOTOMIC_BALLS_AND_UNIFORM_SUBLINEAR_APPROXIMATION.md)
