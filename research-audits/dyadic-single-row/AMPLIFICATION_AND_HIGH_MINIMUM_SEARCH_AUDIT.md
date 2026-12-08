# Full-Gram optimization after minimum amplification

Alexander Kolpakov

Independent proof and algorithm audit, 6 December 2026. No numerical experiments were rerun. Published manuscripts were not changed.

**Conclusion.** The three amplification constructions pass independent checks. A supplied common mask enables an actual full-Gram operation: undo the mask, recover ordinary orthogonal summands, and optimize those smaller lattices. No block chart is required. Its cost is quasipolynomial preprocessing plus \(2^{O(rd)}\) optimization in the source dimension. That remaining dimension can exceed every polylogarithm of the enlarged degree \(N\).

## Checks on the amplifiers

In [COFACTOR_PRESERVING_AMPLIFICATION.md](COFACTOR_PRESERVING_AMPLIFICATION.md), strict rearrangement gives a unique highest term in each filter minor, whose degree is below the source cyclotomic degree. The minors therefore remain nonzero. For \(2\le k\le M\) occupied blocks, the guard and filters cost at least \([C+k-1]\mu\); for \(k>M\) the guard alone exceeds \(C\mu\). The entire shell consists exactly of the single-block copies of all old minima.

The determinant estimate does not assume independent embedding values of the filters. Its truncation bound gives \(\operatorname{GM}(h)=O(s)\), compared with single-block energy \(C=\Theta(s^{3/2})\). The initial filtration prefix preserves cofactors: projectivity of its quotient extends every module functional, and duals commute with scalar extension.

The [canonical multiplier](CANONICAL_AMPLIFICATION_MULTIPLIER.md) uses rational stereographic parametrization to make the relative mean square exactly one. This preserves all single-block energies and ties, while pointwise error leaves the mixed-block gap strict. Certified approximation and field inversion have polynomial bit cost; no norm-equation or SVP oracle is concealed there. Canonical outputs need not remain unimodular.

Starting from the cube makes every shortest cofactor the unit ideal, so no proper prime subideal contains a minimum, even at growing normalized minimum. The family itself has a known shortest vector. This excludes that prime-subideal coverage rule, not arbitrary algorithms.

The [graded prime amplifier](GRADED_PRIME_AMPLIFICATION.md) also passes. Its last active pole forces enough nonzero blocks by Vandermonde. In several ranks, maximize \(V=p^{2i_j/d}/\sigma_j\) over components with poles. More than \(BV\) blocks have the selected component nonzero. The highest occupied component in each block has projected energy at least \(1/V\), whether it is fractional or integral. Thus every fractional word costs more than \(B\), despite cross terms between the algebraic sections.

Projective sections, modular eigenspaces, HNF enlargement and exact guard comparisons have the stated bit costs. Linnik's theorem prices prime search polynomially in \(N\), not necessarily in \(d\). General-rank absolute promises also use the quantum canonical-filtration routine. [Prime bound](https://arxiv.org/abs/0906.2749) · [Filtration and integral sections](HN_DECODING_INDEX.md)

## Recovering small blocks from the common mask

Suppose the supplied integral ideal mask is \(A\) in
\[
 L^+=A^{-1}L_N,\qquad L_N=\bigoplus_{\ell<s}X^\ell L,
 \qquad N=ds.
\]
The construction parameters include the source-degree bound \(d\), or equivalently the ordinary block-rank bound \(rd\). This bound will be used to check the decomposition; no block chart is supplied. From the marked presentation \(G,J\), compute the scalar actions of generators of \(A\), apply them to the written lattice and take column HNF. Invertibility of \(A\) gives
\[
                         A L^+=L_N.
\]
This recovers the core in its unchanged metric without hidden block coordinates.

Galactic Theorem 31.1 takes any positive rational Gram in ordinary dimension \(D=rN\), without a marking or integrality assumption. In \(D^{4\log_2D}\beta^C\) steps it returns a unimodular integral change of basis giving an orthogonal block decomposition. With probability at least \(1-\varepsilon\), its blocks are indecomposable. Here \(\beta\) includes the written mask and \(C\) is absolute. [Primary theorem, page 192](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=192)

Uniqueness of ordinary indecomposable decomposition puts every true summand inside one of the original blocks \(X^\ell L\), even when the blocks are isometric. Every summand consequently has rank at most \(rd\).

Only a verifiable weaker output is needed. Check that the returned \(U\) is unimodular, the cross-block entries of \(U^\top G_cU\) vanish, and every block has rank at most \(rd\). Any decomposition passing these checks can be optimized exactly, regardless of whether its blocks split further. At \(\varepsilon=1/3\), retrying rejected outputs takes at most \(3/2\) attempts in expectation.

The child bit lengths can be controlled independently of the size of \(U\). For each block the integral projector
\[
 P=U\operatorname{diag}(0,1)U^{-1}
\]
is orthogonal for the core Gram \(G_c\), and its columns generate the summand. Since \(q(Pe_i)\le(G_c)_{ii}\),
\[
 |P_{ji}|\le
 \sqrt{\max_i(G_c)_{ii}/\lambda_{\min}(G_c)}
 =2^{\operatorname{poly}(D,\beta)}.
\]
Column HNF therefore refreshes a polynomial-bit child basis. Forming the projectors from a potentially larger output costs quasipolynomial preprocessing.

Solve ordinary exact SVP on every accepted block and take the least energy. The amplifier theorem makes this core minimum a global target minimum. The resulting zero-error expected cost is
\[
 D^{O(\log D)}\operatorname{poly}(\beta)
       +2^{O(rd)}\operatorname{poly}(D,\beta).                  \tag{1}
\]
[Deterministic child optimization: Micciancio–Voulgaris](https://epubs.siam.org/doi/10.1137/100811970)

For the metric-only amplifier, first restore the core metric by \(G_\perp=G'h(J)^{-1}\). Repeated levels give the known product multiplier after substitution. Every recovered source-block minimum has the same known energy factor in the target. For the canonical multiplier version, applying \(f(J)^{-1}\) restores the core lattice, and multiplying by \(f\) transports the answer back.

This common-mask operation does not automatically undo distinct masks on nonorthogonal filtration sections. Supplied section maps permit undoing them individually; a list of masks alone does not supply those maps.

## The cost that remains

The graded theorem guarantees
\[
 \frac{\mu_{\rm out}}{g_{\rm out}}\ge\frac{cN}{3rd^2}
\]
in its one-query complete-shell version, and \(cN/(6d)\) adaptively along the correct-oracle execution. The source accounts for erroneous previous answers; the one-query version avoids that promise issue.

For fixed rank, \(N=d^a\) with \(a>2/\epsilon\) gives \(N^{1-\epsilon}\). Choosing \(N=\exp(\Theta((\log d)^2))\) gives \(N^{1-o(1)}\) with quasipolynomial construction cost. But then
\[
 d=\exp(\Theta(\sqrt{\log N}))\gg(\log N)^k
\]
for every fixed \(k\). Equation (1) is not quasipolynomial in that range. Conversely, any uniform quasipolynomial solver on these supplied-mask images would solve the unrestricted source problem through the explicit reduction. This does not establish a constant-times-\(N\) promise.

The repository's high-minimum algorithms do not already price this remaining step:

| Operation | Remaining requirement |
|---|---|
| [Guarded split towers](../../CERTIFIED_SPLIT_TOWER_SVP.md), including [near-linear ratios](../../CERTIFIED_SPLIT_TOWER_NEAR_LINEAR.md) | They recover a norm profile and controlled cofactor exposing a coefficient shell. The new mask does not supply an arbitrary source shortest profile. |
| [Trace/line search](../../HYBRID_TRACE_LINE_SVP.md) | Its universal radius is a constant multiple of the determinant scale; growing \(\mu/g\) is outside the guarantee. |
| [Determinant-radius coset decoding](HN_DECODING_INDEX.md) | The unary time bound contains \((\mu/g)^{N/4}\); increasing the ratio worsens this bound. |
| [Safe lower-field contraction](RELATIVE_DENOMINATOR_DESCENT.md) | It still invokes optimization in the surviving lower-field module, whose degree may be superpolylogarithmic. |

Minimum one in a rational amplified Gram is not an integral fixed-cap guarantee. Clearing denominators rescales minimum and determinant together and preserves their ratio.

## Direct Gaussian readout check

Normalize covolume to one. Let \(\gamma=\mu/g\), \(K\) count signed minima, and \(w\) be a scalar Gaussian width. Poisson summation and the zero term imply \(\rho_w(L)\ge\max(1,w^D)\). Therefore
\[
 \Pr[X\text{ is shortest}]
 \le
 \begin{cases}
 K e^{-\pi\gamma/2},&w^2\le2,\\
 K\,2^{-D/2},&w^2>2.
 \end{cases}
\]
The common-mask amplifier applied to \(R_d\) has \(K=2N\) and \(\gamma\ge cN/d^2\). For a sufficiently large fixed power \(N=d^a\), these probabilities are smaller than the reciprocal of every quasipolynomial in \(N\), even granting free samples. The family has an explicit solution. This calculation prices direct first-shell sampling; combining samples, conditioning on nonzero, or exploiting the recovered summands are different operations.

## Audit record

- Cofactor amplifier SHA-256: 0ae19d18f388d37f78c4d451bb2c14b7c999b577ce7dfb365006c84d2b4bf887.
- Canonical multiplier SHA-256: 30c6542807b43334dbea41cbdea2eaaa156e476cb53da03dbbd368189bae2fc8.
- Graded amplifier SHA-256: 1519d3d4734c896493e63f53b2a17ab0f4845b92ff3acba463a5290c678c897f.

Galactic's decomposition statement and uniqueness theorem were checked in the pinned primary text. The concrete operation above acquires bounded-dimensional blocks from a supplied common mask. The unrestricted optimization within those blocks remains unresolved.

## Fourier refinement

The subsequent [Fourier amplification proof](FOURIER_AMPLIFICATION.md) also passes independent audit at SHA-256 a8fca4ce5a375522611f37e0e45d67bf3f5b80ba60a7ef86cb9c213c5624a173. Its one-step gain is \(\Omega(s/\log^3s)\), preserving every shortest vector and its cofactor.

At each old complex place, apply the positive square root of the source Hermitian metric to the block vectors before the Fourier transform. This preserves support and makes the restricted-isometry inequality applicable to arbitrary coupled metrics. Conjugating the entire extension enumeration makes the spectral table compatible with complex conjugation. The table need not be a field element: the rational multiplier construction approximates its square roots while imposing exact relative mean square one.

Haviv–Regev Theorem 4.5 supplies the quoted row count, independent sampling with replacement, normalization and failure probability. It holds simultaneously for all sparse complex vectors, so there is no further probability loss over old embeddings or metric coordinates. Bounded orders are covered by a fixed sufficiently large order. This part belongs to the cited prior result. [Primary theorem](https://arxiv.org/pdf/1507.01768#page=14)

The new combination with baseline energy excludes dense competitors. In the multiscale sparse case the post-rounding gap, in source-minimum units before dividing by the pure cost, is
\[
 \frac78\left(2+\frac{7B}{6}\right)-(1+B)
                 =\frac34+\frac{B}{48}>0.
\]
The dense case gives \((7/8)(2B+1)>1+B\). Thus no mixed tie survives. The geometric threshold sum bounds the logarithmic geometric mean by an absolute constant, yielding the asserted gain.

To invoke the earlier multiplier theorem exactly as printed, request internal relative error \(1/16\), then report the weaker interval \([7/8,9/8]\). The multiscale idealized gap has \(\eta\ge1/6\), so \(1/16\le\eta/[2(1+\eta)]\). The direct \(7/8\) separation already works; this clarification only makes the formal invocation explicit.

Deterministic mask acquisition charges all unsuccessful work: at most \(\binom{2s}{s}\) row multisets and \(2^s\) supports per threshold, with polynomial-bit exact minor-sign tests. Clearing denominators makes a nonzero minor a cyclotomic integer with all other conjugates of size \(2^{\operatorname{poly}(s)}\); its chosen value is therefore at least \(2^{-\operatorname{poly}(s)}\). The total is \(\exp(O(s))\operatorname{poly}(s)\), polynomial in \(d\) for \(s=\Theta(\log d)\).

The high-slope contraction fixes every source minimum and introduces none: its changed directions are a suffix of the filtration, and a word using them has highest occupied scaled slope at least twice the original minimum bound. It is a marked module isomorphism and preserves content. Each multiplier is constructed independently of previous metrics. Composing them in the final power basis adds coefficient and denominator heights, so the final transport has polynomial bit length.

Deterministic small steps give the stated unrestricted search-preserving reduction with \(N^{1-o(1)}\) normalized minimum after quasipolynomial dimension expansion. A fixed \(N^{1-\epsilon}\) promise permits polynomial expansion and retains the stricter \(\exp(O(\log^2 d))\) time convention. The \(\Omega(N/\log^3N)\) cube examples use a growing random mask, whose success is high probability rather than deterministically certified in polynomial time.

This strengthens amplification, not reconstruction of an unknown winner. Sparse recovery needs the word's measured values; the Gram supplies the measurement operator alone. The known multiplier still permits the core-decomposition operation above, with the same unresolved source optimization. No Fourier replay was rerun.
