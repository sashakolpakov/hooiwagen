# A weak vector suffices at energy three

Let \(n\ge2\) be dyadic, \(R=\mathbf Z[\zeta_{2n}]\), and let \(L\) be an integral, unimodular marked \(R\)-lattice of field rank one. Write \(q\) for squared length and \(S\) for input bit length. On the prescribed-profile inputs, use the metric scaled by the verified factor \(\alpha/\beta\), so its integral unimodularity can be checked exactly. The target word then has \(q=3\) and prescribed normalized Hermitian value \(f\bar f\). Finding that value classically after acquiring a weak vector works equally for a target above the first shell.

## Recovering the complete ball from any one vector

Given any nonzero \(v\in L\) with \(q(v)=B\), set \(v_i=J^i v,\ 0\le i<n\). These vectors are independent over \(\mathbf Q\) because \(X^n+1\) is irreducible and the action has field rank one. By integrality they are all dual vectors. Unimodularity is stronger than required for this step.

Use the rounded-pairing tree at squared radius 3. At predictor \(h\), round each \(\langle v_i,h\rangle\) to its nearest integer with a deterministic tie rule. The \(n\) integers determine one rational lattice-space point. Check membership, energy, and, when requested, the Hermitian value by pairing against the marked rotations. For depth less than \(\lfloor12B\rfloor\), explore \(h\pm v_i/(2B)\) for every \(i\), starting at zero. For a true point \(x\) a wrong rounded reading has \(|\langle v_i,x-h\rangle|\ge1/2\). The appropriately signed step therefore decreases \(q(x-h)\) by at least \(1/(4B)\), including at ties. Thus every point through 3 occurs by the stated depth. There are at most \(2(2n)^{\lfloor12B\rfloor}\) nodes. All steps have a common denominator \(2B\), and the marking powers, pairing rows and rational solve have polynomial bit length in the input and the written probe. Outputs may be deduplicated. This is the earlier [rounded-pairing search](../../PAIRING_SEARCH.md#recovering-every-point-in-a-ball), specialized at a known constant cap. Ordinary Fincke–Pohst using the reverse dual basis gives the same exponent order.

Consequently a verified input-generated probe of energy \((\log n)^{O(1)}\) suffices for exact quasipolynomial recovery, even if it has a different Hermitian value, a different cofactor, or greater energy than the target. Searching for such a probe is a weaker requirement on the intermediate output than directly realizing the prescribed profile. On a promised positive input a realization itself is a valid probe. The two search tasks thus reduce to each other at quasipolynomial cost when the probe budget is polylogarithmic and both use the rescaled metric. On an input without the requested profile, a verified probe still certifies emptiness for that profile upon complete enumeration, but its existence is a separate matter. [Fixed-profile allocation formulation](LOCAL_TAG_REFINEMENT_OBSTRUCTION.md)

## The four-block reduction preserves every approximation factor

In the existing four-block construction the target is a free even unimodular lattice \(\Lambda\) of field rank two and field degree \(4n\), presented by Gram and marking. Its ordinary dimension is \(8n\). The construction retains two tracks with four orthogonal source blocks apiece, one track having the conjugate marking. Its squared metric is half the sum of their eight physical squared energies. Every original word \(u\) maps to the target word with \(2u\) in one block, of cost \(2q(u)\). [Graph, sparse multiplier and coordinate maps](../../FOUR_BLOCK_EVEN_UNIMODULAR_ORACLE.md)

**For every nonzero target word \(Y\), its known block coordinates give a nonzero source word \(x\) with \(q(x)\le q_\Lambda(Y)/2\).** Use the three cases of the graph proof.

* At zero residue both streams are doubled. Divide any nonzero block by two. Its energy is at most one quarter of the sum of all eight energies.
* At nonzero residue, if all nonzero block residues have dyadic valuation at least \(n/2\), there are at least two nonzero physical blocks since the two residue streams determine one another invertibly. Each block belongs to \((1+i)L\) in its marking, including blocks of zero residue. Divide the cheapest nonzero block by \(1+i\). Selection and division together give at most one quarter of the total energy.
* Otherwise there are at least four nonzero physical blocks. In fact, if one residue stream has a single nonzero block, the minimum valuation agrees between the streams and the three multiplier offsets of valuations \(0,1,1\) survive in its image or inverse image. If both streams have at least two blocks the count already holds. Choose the cheapest nonzero block.

Return a conjugate-track block by the retained ordinary isometry. All tests, divisions, and energy comparisons have polynomial bit cost. The reasoning uses the [graph proof's separate degree-two multiplier check](../../FOUR_BLOCK_EVEN_UNIMODULAR_ORACLE.md#why-four-blocks-suffice). The same argument applies at any ring rank covered by that construction. In particular \(\mu(\Lambda)=2\mu(L)\), and an arbitrary \(\gamma\)-approximate answer in Euclidean length yields a \(\gamma\)-approximate source word, for every \(\gamma\ge1\). A polylogarithmic squared-energy supplier for these specific free even targets would suffice for the first section because the promised source word gives \(\mu(\Lambda)\le6\). The construction never needs to recognize an unrelated target as its own image. The [discriminant-graph reduction](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md) uses the ratio of primal and dual minima and a cap-dependent exclusion of other residue patterns. For a unimodular source its baseline ratio is one.

A quasipolynomial-time length approximation with \(\gamma=(\log n)^{O(1)}\) on these free even rank-two targets would give exact SVP for every integral unimodular marked **rank-one** source with \(\mu(L)=(\log n)^{O(1)}\), because the transferred probe has squared cost \(B\le\gamma^2\mu(L)\) and its independent dual rotations list the entire source ball through \(B\) in \(n^{O(1+B^2)}\operatorname{poly}(S)\) time.

## What would supply the vector?

The general quantum approximation guarantee in Theorem B(b) of *Galactic quasi-polynomial quantum algorithms for integral and module lattices* supplies a length upper bound of order \(n\) times the minimum normalized covolume at fixed field rank. Here that covolume is one by integrality and unimodularity. The bound on squared energy is therefore of order \(n^2\). The integral rank-one solver through energy two covers the cube branch, while the nonprincipal unimodular instances with a promised word of energy three have minimum exactly three. Examples at degrees 512 and 1024 put every minimum above the direct norm-completion threshold. Their additional prime factor structure does give recovery. [Approximation theorem and normalization](../../HIDDEN_FRAME_APPROXIMATION_LITERATURE.md#what-the-general-quantum-algorithm-supplies) · [Norms one and two](../../SMALL_ENERGY.md) · [Certified examples](EXCEPTIONAL_MINIMA.md)

There is also a uniform limitation for direct samples, requiring no conjecture on prime allocations. For the centered original-metric law proportional to \(\exp(-\pi q(y)/s^2)\), take any promised energy-three word \(x\), solely for the probability analysis. Its \(n\) rotations are independent. For every support of size \(k\), the \(2^k\) signed sums of the corresponding rotations have average energy \(3k\) because the cross terms cancel. Jensen's inequality, followed by summation over the supports, gives partition function at least \((1+2\exp(-3\pi/s^2))^n\). The pairing-tree bound with these same rotations at an arbitrary cap \(B\) gives at most \(2(2n)^{\lfloor12B\rfloor}\) lattice points there, whether or not the rotations have been found. Thus for any fixed \(s_0>0\), any \(s\ge s_0\), and any fixed polylogarithmic \(B\), a single such direct sample hits the ball with probability at most \(\exp(-\Omega_{s_0}(n))\) for large \(n\). This statement concerns unmodified centered isotropic samples. Combining samples, changing the metric, or locating a substantially colder sampler requires its own analysis. The repo previously treated the broad Gaussian oracle on a quaternary-frame family. [Earlier sampling analysis](../../HIDDEN_QUATERNARY_GAUSSIAN_SCALE.md)

A general input-only quasipolynomial supplier of a polylogarithmic-energy probe in this norm-three class remains open. The all-word transfer specifies exactly how weak an even-target algorithm could be while still settling the prescribed-profile task.

The frozen four-case weak-probe panel supplies finite evidence rather than a uniform guarantee. Ordinary Gram LLL already returned energy three on all four fresh degree-64/128 presentations. The larger predeclared portfolio priced 18,176 columns and 1,784,064 signed pairs, with two 60-second timeouts after successful baseline acquisition and no improved incumbent. The cases reuse known golden ideal allocations, including an isometric pair; none is a case where baseline LLL failed. [Protocol, exact verification, and full unsuccessful-work accounting](weak-probe-portfolio/RESULTS.md)

## Direct Gaussian sampling with an arbitrary center and covariance

Consider the normalized unimodular rank-one source under its original physical metric. Let \(x\) be a word of Hermitian value \(h_0=f\bar f\) for a signed ternary \(f\). In physical orthonormal coordinates let \(U\) have columns \(x,Jx,\ldots,J^{n-1}x\). The eigenvalues of \(U^{\mathsf T}U\) are the conjugates of \(h_0\), since this Gram is negacyclic convolution by \(h_0\). Thus \(U\) is invertible and \(UU^{\mathsf T}\preceq 9I\), as every conjugate of \(f\) has magnitude at most three. The proof can use these hidden vectors to bound a probability for the public sampler.

Write \(A=\Sigma^{-1}\) for the precision operator in Corollary 38.4. Its sufficient width condition implies \(\operatorname{tr} A\le4\pi\). On this self-dual lattice the ideal output at any center \(c\) gives a point \(y\in L\) weight \(\exp(-\pi\|y-c\|_A^2)\), where \(\|z\|_A^2=z^{\mathsf T}Az\). Denote the sum of the weights by \(\rho_A(L-c)\). Poisson summation at zero, unimodularity, and AM–GM give
\[
 \rho_A(L)\ \ge\ (\det A)^{-1/2}
             \ \ge\ (n/(4\pi))^{n/2}.
\]
For a uniform bound over centers, round each coordinate of \(U^{-1}c\) independently to its floor or ceiling with the original coordinate as expectation. The rounded vector \(a\) satisfies \(\mathbb E\|Ua-c\|_A^2\le\operatorname{tr}(AUU^{\mathsf T})/4\le9\pi\). Choose one such rounding with squared error at most \(9\pi\) and put \(d=c-Ua\). Pairing the terms at \(z\) and \(-z\) in the Gaussian sum gives
\[
 \rho_A(L-c)=\rho_A(L-d)\ \ge\ e^{-\pi\|d\|_A^2}\rho_A(L)
            \ \ge\ e^{-9\pi^2}(n/(4\pi))^{n/2},
\]
since the paired exponential contains a factor \(\cosh(2\pi z^{\mathsf T}A d)\ge1\). [Galactic, Corollary 38.4 and its width condition](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=231)

The pairing tree with the energy-three orbit bounds the number of physical points through squared energy \(B\) by \(2(2n)^{\lfloor12B\rfloor}\). Each point has Gaussian weight at most one. Hence the direct ideal sample hits that ball with probability at most
\[
 2(2n)^{\lfloor12B\rfloor}e^{9\pi^2}(4\pi/n)^{n/2}
   =\exp\!\left(-\tfrac n2\log n+O(n+B\log(2n))\right).
\]
For \(m\) calls with centers and admissible covariances chosen from prior outputs, the bound holds conditionally before each call. The probability that any call returns a point in the ball is at most \(m\) times the displayed bound plus \(\sum_{j\le m}\epsilon_j\) for implementations with conditional total-variation errors at most \(\epsilon_j\). For polylogarithmic \(B\) and quasipolynomial \(m\), the ideal term still decays as \(\exp(-(\tfrac12-o(1))n\log n)\). This bound concerns testing the individual samples directly in the original metric. [Earlier quaternary-frame sampling analysis](../../HIDDEN_QUATERNARY_GAUSSIAN_SCALE.md)

## Scalar metric twists for the designated word

Let \(t\) be any totally positive scalar in the real subfield, and twist the squared metric by \(t\). The original source has squared normalized determinant one, so the twisted squared normalized determinant \(g_t\) is \(\operatorname{GM}(t)\), the geometric mean over all embeddings. For the designated word \(x\),
\[
 \frac{q_t(x)}{g_t}
 =\frac{\operatorname{av}(t h_0)}{\operatorname{GM}(t)}
 \ \ge\ \operatorname{GM}(h_0)=|N_{K/\mathbf Q} f|^{2/n}.
\]
Taking \(t=1/h_0\) attains equality. For the four supercritical signatures the right side exceeds two. Even with the exact profile, this places \(x\) above the universal trace-listing radius \(1.733615\,g_t\) for every scalar twist. A twist could still acquire a different probe, which would suffice by the first section. [Certified signature norms](RESONANT_MAHLER_SIGNATURES.md) · [Universal trace and line theorem](../../HYBRID_TRACE_LINE_SVP.md)
