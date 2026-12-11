# Decoding a consecutive sign window from one compact split residue

Let \(n\) be a large dyadic degree, \(R=\mathbb Z[X]/(X^n+1)\), \(K=2^{16}\), and \(p\equiv1\bmod 2n\) a prime in \([K^n,2K^n]\). One split-place reading suffices for arbitrary signs in the window
\[
 f=X^j\sum_{i=0}^{s-1}\epsilon_i X^{vi},\qquad
 \epsilon_i\in\{-1,1\},\quad v\ {\rm odd},\quad s\le n.
\]
In particular \(v=1\) gives a consecutive window. For all but an exponentially small fraction of these primes the same decoder works for **every** sign string in every eligible window and at every primitive \(2n\)-th root \(a\bmod p\). With \(j,v\) known, the input is the single residue \(f(a)\). Unknown starts and odd steps can also be tried, with direct verification on the promised graph below. The integer support size can grow as follows.

* Through \(s\le\sqrt n\), decoding a named window is deterministic polynomial time by LLL and nearest plane.
* Set \(k=\lceil\log_2^2(2n)\rceil\). Through \(s\le \frac14\sqrt{nk/\log(4k)}\), decoding a named window is deterministic \(2^{O(k)}\operatorname{poly}(\beta,n)\) time by slide reduction and exact block SVP. Here and in the prime estimates \(\log\) without a subscript is natural and \(\beta\) is the written input length.

The good-prime event does not depend on a particular evaluation or sign choice. For odd \(s\) both ranges give a rank-two family of linear normalized squared minimum on which all original firsts are acquired from the bare marked Gram. Only the hidden cube recovery in that presentation uses a quantum subroutine. The window restriction is essential to the bound on excluded coefficient vectors proved here.

## An evaluation kernel with a lower bound on its shortest vector

For any primitive root \(a'\bmod p\), form by HNF
\[
 \Lambda_s(a')=\{z\in\mathbb Z^s:\textstyle\sum_{i<s}z_i(a')^i=0\bmod p\}.
\]
Given a number \(H\ge1\), discard every \(p\) dividing \(N(g)\) for some nonzero \(g=\sum_{i<s}z_i X^i\) with \(\|z\|_2\le H\sqrt s\). Such \(g\) is nonzero in the dyadic field, and by Parseval and arithmetic-geometric mean, \(|N(g)|\le(H\sqrt s)^n\). This excludes at most \(O(1+\log H+\log s)\) interval primes per vector. There are at most
\[
   2^s\binom{s+\lfloor Hs\rfloor}{s}\le[2e(1+H)]^s
\]
vectors, by signs and weak compositions. For all retained primes \(\lambda_1(\Lambda_s(a'))>H\sqrt s\) simultaneously at every primitive root. Replacing \(a'\) by \(a^v\) and dividing the reading by the nonzero \(a^j\) treats every allowed window. The same sieve can be taken for every admissible \(s\) with a factor of at most \(n\) in the count. Siegel–Walfisz gives \(\gg K^n/n^2\) split primes in the interval. [Split-prime count and norm exclusion](../../LIVE_SPLIT_PRIME_TRELLIS.md)

For LLL take \(H=4\cdot2^{s/2}\). The logarithm of the vector count is at most \((\log2)s^2/2+O(s)\), which has strict exponential slack against \(K^n\) at \(s\le\sqrt n\). In a \(3/4\)-LLL basis every Gram–Schmidt length is at least \(2^{-(s-1)/2}\lambda_1\): the first vector has length at least \(\lambda_1\), and successive squared Gram–Schmidt lengths fall by a factor of at most two. Thus the minimum Gram–Schmidt length exceeds \(2\sqrt s\). Write \(u=a^{-j}f(a)\) and take the integer target \(c=(\widetilde u,0,\ldots,0)\), for any integer lift of \(u\). The true sign vector \(e\) has \(c-e\in\Lambda_s(a^v)\) and Euclidean length of the target error \(e\) equal to \(\sqrt s\). Every nearest-plane rounding step therefore recovers the coefficient of \(c-e\). Subtraction gives \(e\); test all signs and the original reading. The Gram–Schmidt inequality itself can be tested on an unpromised input.

## A longer window by block reduction

Use \(m=s+1\) and \(\Gamma=1\) when \(m<2k\); exact SVP in that rank has cost \(2^{O(k)}\operatorname{poly}(\beta,n)\). For \(m\ge2k\) one may conservatively take
\[
                      \Gamma=(4k)^{\,2+\lceil2m/k\rceil}.
\]
To see the guaranteed factor, run the slide algorithm with exact block SVP, slack one, and compute an exact shortest vector of the first \(k+(m\bmod k)<2k\) basis vectors. Return the shorter of that vector and the first reduced basis vector. If that block misses the global minimum, the slide guarantee bounds the latter vector by \(2(4\gamma_k)^{(m-k)/(k-1)}\lambda_1\), where the Hermite constant satisfies \(\gamma_k\le k\). This is within \(\Gamma\). The reduction makes polynomially many oracle calls of rank at most \(k\), and the extra prefix call has rank below \(2k\). This specializes the earlier physical-window embedding to the small support dimension of this actual source. [Slide reduction, Theorems 4.2–4.3](https://arxiv.org/pdf/1908.03724#page=14) · [Micciancio–Voulgaris exact lattice algorithms](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf) · [Earlier physical coefficient windows and embedding](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md#fewer-specified-bits-with-block-reduction)

Use the prime exclusion with \(H=4\Gamma\). In the stated range \(s\le\frac14\sqrt{nk/\log(4k)}\), the logarithm of the vector count for \(m\ge2k\) is bounded by
\[
        (2s^2/k)\log(4k)+O(s\log(4k))\le n/8+o(n).
\]
For \(m<2k\) it is \(O(k)\). The norm-divisor factor and the extra choices of \(s\) are subexponential. These exclusions and the LLL exclusions together discard only an exponentially small proportion of split primes.

Form the rank-\(s+1\) integer lattice of vectors \((z,h,\ldots,h)\in\mathbb Z^{2s}\) with \(s\) final copies of \(h\) and \(\sum z_i (a^v)^i=h u\bmod p\). The hidden \((e,1,\ldots,1)\) has squared norm \(2s\). The nonzero output of the provable \(\Gamma\)-approximation satisfies \(\|z\|_2\le\sqrt{2s}\Gamma\), \(|h|\le\sqrt2\Gamma\). Hence \(z-he\in\Lambda_s(a^v)\) has norm at most \(2\sqrt{2s}\Gamma<H\sqrt s\). The good-prime inequality forces \(z=he\); nonzero output implies \(h\ne0\). Divide, and verify the reading and the signs. The repetition implements the vertical weight in an ordinary integral Euclidean basis. Modular powers, HNF and all heights are polynomial in the written input. This argument uses the usual approximate-SVP embedding without a heuristic basis-quality assumption.

## All firsts in the original graph

For this application let \(s\) be odd, \(M\) the least power of two at least \(\sqrt n\), and \(E=R^2\) with the ordinary coefficient norm. Use the graph
\[
       L_f=\{(x,y)\in E:M y(a)= f(a)x(a)\}.
\]
In addition to the window exclusions impose the earlier common exclusion for the nonzero \(M y-fx\) with \(q_0(x)+q_0(y)\le5n\). Their norms are at most \((5n)^n\) by embeddingwise Cauchy–Schwarz and Parseval. Across all windows there are at most \(O(n^3 2^n)\) masks with their starts, steps and lengths. Signs and the ordinary \(\ell_1\) bound \(\sqrt{10}\,n\) give at most \([2e(1+\sqrt{5/2})]^{2n}\) pairs. Since \(2[2e(1+\sqrt{5/2})]^2<K\), these additional exclusions still have exponentially small prime fraction. On any good input, \(M y=fx\) holds integrally throughout the cap. Since \(s\) is odd, \(f\) is a unit at the unique dyadic place and \((M,f)=R\). Every integral point on this field line is \((M z,f z)\), \(z\in R\). Its \(2n\) signed root multiples at \(z=X^i\), \(0\le i<2n\), have squared grade \(B=M^2+s\); any other nonzero \(z\) costs at least \(2M^2>B\) for \(s<n\). The squared determinant scale is \(p^{1/n}\in[K,2K]\), so the normalized squared minimum is \(\Theta(n)\). These are distinct named slopes for distinct coefficient words, since any \((M,g)\) with the same reading belongs to the same cap and obeys the exact field-line equation. [Common cap and the sign-word field line](A_SPLIT_PRIME_AND_ONE_TERNARY_PLACE_RECOVER_HIDDEN_SIGN_WORDS.md)

In the named cube and slope presentation use \(Mt=f(a)\) and try the allowed starts and steps. In the bare presentation with the inherited physical normalization, compute \(p=\sqrt{\det G}\). There are just two invariant integral unimodular extensions in the original rational space: the discriminant module consists of the simple \(P\)-module and its distinct reciprocal, each once. Each constituent is isotropic; an invariant unimodular extension selects exactly one. Compute both by their finite-field eigenspaces and integral preimages. On each, acquire its ordinary norm-one vectors and try all ordered pairs of vectors from distinct \(J\)-orbits, verifying that their marked columns are an integral orthonormal basis. On \(E'/L_f\simeq\mathbb F_p\) the mark gives the candidate root \(a\). Verify its order. If \(\psi\) is the quotient map and \(u_1,u_2\) the two trial axes, the ratio \(-M\psi(u_1)/\psi(u_2)\) gives the candidate reading (skip a zero denominator). Thus some trial presents the original reading literally. These are the single-prime cases of the four-extension and ordered-axis calculations. [Bare discriminant and axis reconstruction](A_SPLIT_PRIME_AND_ONE_TERNARY_PLACE_RECOVER_HIDDEN_SIGN_WORDS.md#recovering-the-actual-ternary-reading-from-a-bare-marked-gram)

In either presentation check each candidate \(w=Mu_1+f(J)u_2\) for membership in the original lattice and its prescribed grade \(B\). The recovered orbit of the true window supplies every first. On a promised input any passing false frame or window at grade \(B\) also gives a genuine first. The known \(s\) suffices; for unknown \(s\) in a configured range, try all allowed odd lengths and keep the least original grade of the verified candidates. There are polynomially many choices in addition to the displayed decoder costs; every unsuccessful trial is bounded by the same budget. The bare algorithm has bounded-error \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) cost due to ordinary unit acquisition. Uniform random sampling of a split prime in the band gives the stated simultaneous promises with exponentially high probability; a bare input outside that family need not have its minimum certified by the grade checks. The consecutive window bounds are sublinear and do not establish single-place inversion for independent signs on \(n/2\) consecutive coefficients.
