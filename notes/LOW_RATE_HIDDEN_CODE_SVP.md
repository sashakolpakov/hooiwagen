# Exact shortest vectors in low-rate hidden Construction A lattices

Let \(C\) be a \(k\)-subspace of \(\mathbb F_p^N\) and \(\Lambda(C)=\{x\in\mathbb Z^N:x\bmod p\in C\}\). The squared metric is \(c\) times the coefficient dot product, with \(c>0\) rational. The data are a Gram matrix in an arbitrary integral basis and a supplied prime \(p\). A classical version starts instead with the code in coefficient coordinates. The case \(k=0\) is a scaled cube.

**Theorem.** Fix \(a>0\). Suppose \(1\le k\le N\) and
\[
                     p^2 k/N\le(\log(2N))^a .
\]
For \(C\) uniform among the \(k\)-subspaces, a Las Vegas quantum algorithm returns every shortest vector in the written basis and independent vectors realizing all successive minima in expected time \(\exp((\log(2N))^{O_a(1)})\operatorname{poly}(S_{\max}+\log p)\). The expectation uses one code and the algorithm's randomness, for any bound \(S_{\max}\) on the written bit length. Every output is exact, including on the exceptional codes. If \(k\) or \(c\) is supplied, the algorithm also returns the full physical ball through squared length \(cp^2\). With a public generator matrix the algorithm is deterministic, with the same average bound. For \(p^2k/N=O(1)\) its average postprocessing after recovery of a true-scale cube is polynomial.

For example, let \(k=\lfloor N^{1/3}\rfloor\) and \(p=\Theta(N^{1/3})\) prime. With probability \(1-\exp(-\Omega(N\log p))\) the entire shortest shell is the \(2N\) signed vectors \(pe_i\), and the algorithm certifies the answer in polynomial time after cube recovery. Both the code dimension and the prime grow polynomially. Listing all \(p^k\) codewords, or using the elementary bound \((2N+1)^{p^2}\) for coefficient enumeration, gives no quasipolynomial guarantee here. The unscaled squared minimum \(p^2\) in this example grows polynomially; its ratio to the squared determinant scale \(p^{2(1-k/N)}\) is \(p^{2k/N}=1+o(1)\).

## Interpolation from disjoint information sets

An information set consists of \(k\) coordinate positions on which restriction is an isomorphism from \(C\) to \(\mathbb F_p^k\). Disjoint information sets can be found greedily by taking \(k\) linearly independent remaining columns of a generator matrix, deleting these columns, and repeating until the remaining rank is less than \(k\). This costs polynomially many bit operations. The following certificate holds for every input code and any \(t\ge1\) disjoint information sets obtained in this way or otherwise.

Using disjoint information sets to certify the Hamming distance is Brouwer’s method, later extended by Zimmermann. Here restrictions are priced by integer squared length. Interpolating and lifting them gives the full Euclidean ball, including signed lifts of the same message. [Lisoněk and Trummer, *Algorithms for the minimum weight of linear codes*](https://doi.org/10.3934/amc.2016.10.195)

Let \(b=\lfloor p^2/t\rfloor\). Any integer word \(x\in\Lambda(C)\) with \(\|x\|_2^2\le p^2\) restricts to squared length at most \(b\) on at least one set. On each set enumerate the integer \(k\)-tuples through \(b\), reduce modulo \(p\), then interpolate the unique codeword. An integer tuple through \(b\) has \(\ell_1\) norm at most \(b\), so at most \((2k+1)^b\) padded signed-unit lists per set suffice. In particular, \(t>p^2\) certifies immediately that the only words through \(p^2\) are zero and the signed coordinate axes scaled by \(p\).

For each interpolated residue choose its coordinatewise centered representative, resolving exact halves consistently. All other lifts through \(p^2\) differ by \(\pm p\) on at most four coordinates: each changed coordinate in the resulting word has absolute value at least \(p/2\), and no shift by \(2p\) fits the radius. Test these \(O((N+1)^4)\) choices, and retain the actual ball as a set. This also handles ties in characteristic two and noncentered lifts of odd-prime residues. The cost is at most \(t(2k+1)^b\operatorname{poly}(S+\log p)\) when \(p\) is polynomially bounded in \(N\), as it is under the theorem's hypothesis. If \(b=0\) the direct axis test already gives the ball. Order the nonzero ball by squared length and retain vectors that raise the rational span; this attains every successive minimum since the vectors \(pe_i\) already span. The least occupied grade gives the complete shortest shell.

Two auxiliary exhaustive methods have simple bounds. All integer coefficient vectors through \(p^2\) can be enumerated in \((2N+1)^{p^2}\operatorname{poly}(S+\log p)\) time by signed unit lists. When \(p^2\le N/4\) the same ball can instead be enumerated in \(2^{3N/2}\operatorname{poly}(S+\log p)\) time. Indeed the number of absolute coordinate vectors of sum at most \(p^2\) is \(\binom{N+p^2}{p^2}\), each has at most \(2^{p^2}\) sign choices, and their product is at most \(2^{N+2p^2}\). Generate compositions and signs without traversing the larger list of ordered signed summands. Alternatively enumerate all \(p^k\) messages and use the four-coordinate lifting test above.

A small codimension gives a different public-chart bound for one shortest vector. With \(r=N-k\) parity checks, process the columns in sequence, retaining the least cost for each partial syndrome in \(\mathbb F_p^r\) and a flag recording whether any chosen integer entry is nonzero. At each coordinate allow every integer in \([-p,p]\) and add its square. The terminal zero syndrome with the nonzero flag gives exact SVP by the axis incumbent. Backtracking recovers a witness. This costs \(O(Np^{r+1})\) transitions, which is quasipolynomial if \((r+1)\log p\) is polylogarithmic.

## The typical certificate and the cost of failure

First take \(k\le N/4\) and \(p^2\le N/4\). For a uniform \(k\)-subspace any fixed nonzero vector belongs to it with probability \((p^k-1)/(p^N-1)\le 2p^{k-N}\). Counting supports and their possible nonzero values gives
\[
       \Pr\{d_H(C)\le N/2\}
       \le 2p^{k-N}\sum_{i=1}^{\lfloor N/2\rfloor}\binom Ni(p-1)^i
       \le 2^{N+1}p^{-N/4}.
\]
Here \(d_H(C)\) is Hamming distance. On the complementary event, deleting at most \(N/2\) columns leaves full row rank. Otherwise some nonzero codeword would vanish outside those deleted columns. Hence in **every** ordering greedy deletion produces at least \(\lfloor N/(2k)\rfloor\) disjoint information sets. This integer is at least \(N/(4k)\); consequently \(b\le4p^2k/N\). Moreover every nonzero residual word has more than \(p^2\) active coordinates. The physical shell is therefore exactly \(\{\pm pe_i\}\) in the native chart at that scale.

The algorithm never needs the Hamming distance. Use the disjoint-set interpolation if \(t\ge\lfloor N/(2k)\rfloor\), and fall back to the composition enumeration otherwise. For \(p\ge 2^{12}\), the exceptional probability times the worst \(2^{3N/2}\) fallback price is bounded by a constant up to polynomial bit factors. For \(p<2^{12}\) the ordinary signed coefficient enumeration is polynomial in \(N\) with an absolute degree, including codes of arbitrary hull dimension. One may run the cheaper methods first or dovetail them. This constant cutoff only simplifies the proof; the verifiable interpolation and both exhaustive comparators work at every prime.

The remaining parameter ranges do not need a probability estimate. If \(k>N/4\), then \(p^2\le4(\log(2N))^a\) and signed coefficient enumeration is quasipolynomial. If \(p^2>N/4\), then \(k\le4(\log(2N))^a\) and \(\log p=O_a(\log(2N))\), so full message enumeration is quasipolynomial. When \(p^2 k/N=O(1)\), the respective exhaustive methods are polynomial in these two ranges.

## Returning the physical vectors

At the correct squared scale \(c\), let \(L^\vee\) be the dual in the metric divided by \(c\). The existing cube-recovery theorem on \(M=L+pL^\vee\) finds one verified cube \(A\) with \(pA\subseteq L\subseteq A\). Its individual expected cost is \(\sqrt{\prod_{i=1}^h(1+p^i)}\,N^{O(\log(2N))}\operatorname{poly}(S+\log p)\), where \(h=\dim(C\cap C^\perp)\). The expectation of that square-root factor over the random code is uniformly bounded, including large hulls. Charge cube search once, then add the price of the classical computation. No independence of the cost and the hidden code is required. [Cube search, hull tail and proof](../manuscripts/hidden-code-lattices/shortest-vectors-without-the-coordinates.tex)

On the good Hamming event in the low-rate range, the native cube is the **only** compatible cube at scale \(c\). Every unit axis of \(A\), multiplied by \(p\), must be a lattice word of coefficient squared length \(p^2\). Those words are exactly the native signed \(p\)-axes. Thus every cube basis obtained on this event differs only by signed permutation and the greedy certificate works for all such bases. On the exceptional event, any verified cube gives a sound interpolation or exhaustive search for the original metric. Its code dimension at the correct scale is still \(k\) by the index. The same index argument applies in the two parameter ranges handled by exhaustive methods.

If \(k\) is supplied, recover \(c\) from \(\det G=c^N p^{2(N-k)}\). Otherwise interleave all steps, including postprocessing, at the three guesses \(s,s/p,s/p^2\), where \(s\) is the positive Gram content. One guess is correct since the native pairing content divides \(p^2\). Finish as soon as a verified cube and its exact complete search return the physical shortest shell and successive minima. These outputs are intrinsic at every successful scale. The complete ball through the particular native cutoff \(cp^2\) is asserted when that scale is determined. For \(0<k<N/2\) one can also recover an omitted prime from the primitive Gram determinant: the native content divides \(p\), since a native vector has some coordinate nonzero modulo \(p\) and can be paired with the corresponding \(pe_i\). Thus \(\det(G/s)=p^{2(N-k)-jN}>1\) with \(j=0\) or \(1\), and exact integer-root tests recover the prime.

## A limit of small coordinate projections

At fixed rate \(k/N\to R\in(0,1)\), let \(p\) grow and take a fixed \(0<\delta<\min(R,1-R)\). With probability \(1-\exp(-\Omega(N\log p))\) a uniform code projects surjectively onto **every** set of at most \(\delta N\) coordinates. Failure supplies a nonzero word of \(C^\perp\) on such a set, so the same counting argument gives at most \(2^{N+1}p^{\delta N-k}\). Planting the unit vector \(e_1\) in the code changes this upper bound by at most a factor \(p\), since the random dual is then an \((N-k)\)-subspace of \(e_1^\perp\). All those coordinate projections of the two integer lifts are consequently identical to the corresponding integer cubes with high probability. The planted lift has minimum one. If \(p^2\le\delta N\), the unplanted lift has squared minimum \(p^2\) with high probability by the analogous count for the primal code. Small coordinate projections alone therefore cannot distinguish these two cases. This addresses access to the projection images; the full generator matrix contains more information.

## Finite replay

Run `python3 -B experiments/low_rate_hidden_code.py`. The standard-library replay compares the entire interpolated ball with an independent search over all \(p^k\) messages followed by coordinatewise recursion over the congruent integers. It exercises shuffled, signed coefficient coordinates. The quantum recovery step and distributional claim are established analytically.

| Dimension, code dimension, prime | Disjoint sets | Restriction cap | Complete ball, including zero | Squared minimum | Minimizers |
|---|---:|---:|---:|---:|---:|
| \(200,3,7\) | 66 | 0 | 401 | 49 | 400 |
| \(64,4,7\), planted sparse word | 13 | 3 | 131 | 16 | 2 |
| \(20,2,7\), noncentered lifts | 4 | 12 | 71 | 4 | 2 |
| \(6,2,2\), tied binary lifts | 2 | 2 | 45 | 3 | 16 |

The second fixture interpolated 691 distinct messages out of \(7^4=2401\). The fourth verifies that distinct signed lifts at the same residue survive enumeration. [Replay](../code/experiments/low_rate_hidden_code.py)

