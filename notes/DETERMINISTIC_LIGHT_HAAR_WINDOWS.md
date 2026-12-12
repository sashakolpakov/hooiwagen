# Hadamard readout on the native light distribution

Let \(\sigma:\mathbb Z^n\to\mathbb F_p\) be the native prime reading, \(p\) odd, and let \(\mu\) be the minimum nonzero squared coefficient norm in its kernel. There are two registers in this construction. The frequency \(h\) comes from auxiliary light words. The output \(s\) is a residue of the physical words. A window on either register has a different physical meaning.

## A deterministic tensor of independent light differences

Let \(1\le B\le\mu\), \(U=\{u:\|u\|^2\le\lceil B/2\rceil\}\), and \(N=|U|\). Put \(K=2n+1\). Each fiber of \(\sigma\) in \(U\) has size at most \(K\), and the entire physical ball through \(B\) has size at most \(N^2\). For the first bound two different points of a fiber have nonpositive integer inner product. After normalizing the nonzero vectors, the sum of squared Gram entries is at most twice the trace, giving at most \(2n\) such vectors. For the second bound every integral word through \(B\) splits as the sum of two words of individual energy at most \(\lceil B/2\rceil\). Thus \(N\le2K\) permits direct polynomial enumeration. Grade or radius transfers give \(N\) and uniform light draws. Their energy-counter cost is included throughout. [Balanced split and fiber bound](QUADRATIC_PHASE_ALLOCATION_TEST.md)

More generally let \(u,v\) be independent from any common light law, and suppose
\[
 \Pr[\sigma(u)\ne\sigma(v)]\ge\gamma_0>0 .
\]
In the remaining coefficient case one can use \(\gamma_0=1/2\), since the same-label probability is at most \(K/N\). Write \(e_p(x)=\exp(2\pi i x/p)\), \(L=\lceil\log_2 p\rceil\) and \(\phi(t)=\mathbb E_u e_p(t\sigma(u))\). Use the \(L\) multipliers \(2^j\bmod p\), \(0\le j<L\). For each nonzero \(a\), the centered absolute fraction \(\|2^ja/p\|_{\mathbb R/\mathbb Z}\) reaches \([1/4,1/2]\) in this range. Until it first reaches \(1/4\), it doubles. Consequently for every \(s\ne0\),
\[
 \sum_{j<L}\bigl(1-|\phi(2^js)|^2\bigr)
 =\mathbb E_{u,v}\sum_{j<L}
 \bigl(1-\cos(2\pi 2^js(\sigma(u)-\sigma(v))/p)\bigr)
 \ge\gamma_0 .
\]
Take \(0<\varepsilon<1\) and \(d=\lceil\log((p-1)/\varepsilon)/\gamma_0\rceil\). Use independent light pairs at every position of \(d\) copies of this bank. Their weighted sum
\[
 h=\sum_{\ell=1}^d\sum_{j<L}2^j
               \bigl(\sigma(u_{\ell j})-\sigma(v_{\ell j})\bigr)
\]
has law \(\nu\). Its characteristic value at \(s\) is \(\prod_{j<L}|\phi(2^js)|^{2d}\). It equals one at zero and is at most \(\exp(-d\gamma_0)\) elsewhere by \(x\le\exp(x-1)\) for \(x\in[0,1]\). Fourier inversion gives the simultaneous pointwise estimate
\[
                       |p\nu(h)-1|\le\varepsilon
                       \qquad(h\in\mathbb F_p).                 \tag{1}
\]
A named characteristic value uses \(L\) light transfers followed by scalar powers. Sampling uses \(Ld\) independent pairs. The proof gives no comparable cost for a contraction exponential in the number of individual pairs.

There is also a criterion for shortening this bank when the light law has small atoms. For a nonzero \(a\), each consecutive change in the first \(L+1\) binary digits of \(a/p\) contributes at least one to the sum of cosine deficits. The digit prefixes are injective on the field, including zero. For any integer \(v\in[1,L]\), fewer than \(v\) such changes allow at most \(2\sum_{i=0}^{v-1}{L\choose i}\) prefixes. The largest atom of \(s(\sigma(u)-\sigma(v))\) is at most the largest atom \(\alpha\) of \(\sigma(u)\). Thus the same sum of deficits is at least
\[
 v\left(1-2\alpha\sum_{i=0}^{v-1}{L\choose i}\right).
\]
One may use the larger verified bound in place of \(\gamma_0\). For \(\alpha\le p^{-c}\) with fixed \(c>0\), a sufficiently small constant fraction \(v/L>0\) makes the parenthesis tend to one. Then a constant number of complete sweeps achieves \(\varepsilon=p^{-C}\) for any fixed \(C\).

## Every finite quotient in the calibrated tower

Let \(G=\mathbb Z^D/L'\) for a full-rank integral reading lattice, including the calibrated choice \(L'=AL\). Take the complete uniform integer ball \(U\) of any squared radius \(R\ge1\) in reading coordinates. The native prime and the first-shell fiber bound are unnecessary for the following estimate. Use the perfect character pairing in the Smith coordinates of \(G\). A nontrivial character \(\chi\) changes on at least one coordinate vector \(e_i\), since the coordinate vectors generate the quotient.

Draw a graph on \(U\) with one edge from every \(u_i\ne0\) to \(u-\operatorname{sgn}(u_i)e_i\). Both endpoints lie in \(U\), the edges are distinct, and the degree is at most two. By permutation symmetry, at this particular coordinate \(i\) the graph has at least \((N-1)/D\) edges, since every nonzero word uses at least one coordinate. Every edge changes \(\chi\). For any single character value, the other vertices therefore cover all edges. It follows that the largest atom of \(\chi(u)\) is at most \(1-(1-1/N)/(2D)\). For independent \(u,v\),
\[
          \Pr[\chi(u-v)\ne1]\ge (1-1/N)/(2D)\ge1/(3D).
\]
Let \(E\) be the exponent of \(G\) and \(L_G=\lceil\log_2 E\rceil\), treating the trivial quotient directly. Each nonidentity character value is a root of unity of order dividing \(E\). The same doubling proof gives at least one cosine deficit of size one within \(L_G\) levels. With \(d_G=\lceil3D\log((|G|-1)/\varepsilon)\rceil\) independent sweeps, Fourier inversion on \(G\) gives
\[
 \left||G|\Pr\!\left[\sum_{\ell,j}2^j([u_{\ell j}]-[v_{\ell j}])=h\right]-1\right|
                       \le\varepsilon\quad\text{for every }h\in G.
\]
The number of light pairs is polynomial in \(D,\log|G|,\log(1/\varepsilon)\). A named Fourier coefficient uses \(L_G\) ordinary ball transfers, evaluating one Smith character on each signed digit. This proves the frequency statement also for the general metric with a calibrated reading ball. Constraints imposed on individual latent light words after drawing them can destroy the edge argument. Testing the original physical energy is a further operation.

## Conditioning and reading a key

Write \(H\) for uniform measure on the field. For any scalar likelihood \(w(h)\ge0\) of positive total mass, normalize \(w\nu\) and \(wH\) to \(\nu_w,H_w\). On their common support their density ratio is
\[
  \frac{d\nu_w}{dH_w}(h)=\frac{p\nu(h)}{\mathbb E_{H_w}[p\nu]},
  \qquad
  \frac{1-\varepsilon}{1+\varepsilon}\le
  \frac{d\nu_w}{dH_w}(h)\le\frac{1+\varepsilon}{1-\varepsilon}.
                                                               \tag{2}
\]
This holds simultaneously for windows selected after earlier measurements. There is no reciprocal of the window mass in (2). The likelihood depends on the resulting scalar \(h\). A predicate on the hidden light words requires its own joint price.

For a nonempty hard window \(C\) of size \(m\), prepare uniform \(h\in C\), load \(D(h)/\Lambda\) into a success flag with \(|D|\le\Lambda\), erase the arithmetic workspace, and apply the field Fourier transform with negative sign. The joint flag and output amplitudes are
\[
 b_H(s)/\Lambda,\qquad
 b_H(s)=\sqrt{m/p}\,\mathbb E_{H_C}[D(h)e_p(-sh)] .
\]
Define \(b_\nu\) by the same expression with \(\nu_C\). Parseval and (2) give
\[
  \|b_\nu-b_H\|_2\le
       \frac{2\varepsilon}{1-\varepsilon}\|D\|_{L^2(H_C)}.     \tag{3}
\]
Thus if a set of keys \(A\) is verifiably useful, its joint success probability is at least
\[
 \Lambda^{-2}\left(\|\mathbf1_A b_\nu\|_2-
     \frac{2\varepsilon}{1-\varepsilon}\|D\|_{L^2(H_C)}\right)_+^2 .
\]
Both \(\sqrt{m/p}\) and the flag probability \(\mathbb E_{H_C}|D|^2/\Lambda^2\) enter the cost. For the two *normalized* nonzero vectors the trace distance is at most \(\varepsilon\): under the measure on \(C\) proportional to \(|D|^2\), their overlap is \(\mathbb E a/\sqrt{\mathbb E a^2}\), \(a=p\nu\). From \(a^2\le2a-(1-\varepsilon^2)\) this overlap is at least \(\sqrt{1-\varepsilon^2}\). This also follows for every measurement after the Fourier transform by unitarity. The construction uses a clean uniform frequency register. Tracing out random light-word histories would generally leave a mixed state. [Fourier transforms of arbitrary order](https://arxiv.org/abs/quant-ph/0301093)

## Preparing intersections of modular intervals

Suppose \(C\) consists of all \(h\in[0,p-1]\) satisfying \(k\) written cyclic-interval constraints \((a_i h+b_i)\bmod p\in I_i\). Translate each arc to start at zero. With one integer wrap per constraint the resulting system is linear, and any binary prefix of \(h\) adds only interval bounds. Exact feasibility costs \(2^{\mathrm{poly}(k+1)}\mathrm{poly}(S)\) at input bit size \(S\). The following construction prepares the uniform state on \(C\) with constant flag probability, independently of \(m/p\). [Lenstra's integer programming theorem](https://pubsonline.informs.org/doi/abs/10.1287/moor.8.4.538)

For each prefix, write \(M\) for its number of admitted values. Fix relative tolerance \(0<\eta\le1/8\), and \(T=\lceil1000/\eta^2\rceil\). List up to \(4T+1\) distinct values by binary interval search with the feasibility oracle. A completed list gives the exact count, including zero. Otherwise \(M>4T\). Apply a uniform random affine permutation of \(\mathbb F_p\), counting hits \(Y\) in an initial interval of length \(w=\lceil p/2^\ell\rceil\) up to a cap of \(4T\). This costs one extra wrap. The true hit count has mean \(\lambda=Mw/p\) and variance at most \(\lambda\), since distinct images are sampled without replacement.

At each of the \(O(\log p)\) scales take a median of independent capped counts. There is a scale with \(T\le\lambda\le2T+1\), because the means start at \(M\), end at most one, and adjacent widths differ by at most a factor of two when read in increasing order. If \(\lambda<T/4\), Chebyshev gives probability at most \(4/T\) of reaching \(T/2\). If \(\lambda\ge4T\), the probability of a count at most \(3T\) is at most \(4/T\). In between, the probability of relative error above \(\eta\) is at most \(4/(\eta^2T)\), and clipping at \(4T\) cannot enlarge the error. Thus with \(O(\log((1+\log p)/\delta'))\) repetitions per scale, any median in \([T/2,3T]\) estimates its mean within relative error \(\eta\), and one such median exists, with failure probability at most \(\delta'\). Multiply by \(p/w\) for the prefix count.

Set \(\eta=1/[32(L+1)]\), \(\delta'=\delta/(4p)\), and fix the random tape before the quantum routine. A union bound over all prefixes gives correct relative estimates at all of them with probability at least \(1-\delta\). Query only the prefix in the work register. Rotations proportional to the estimated child counts give proposal \(Q(h)\) between \(d_0^{-L}/m\) and \(d_0^L/m\), where \(d_0=(1+\eta)/(1-\eta)\). With root estimate \(\hat m\), flag each proposal with amplitude \(\sqrt{c/Q(h)}\), \(c=(1-\eta)d_0^{-L}/\hat m\), capped at one on faulty tapes. On a good tape the flag probability is \(mc\ge d_0^{-(L+1)}\), and every successful amplitude is \(\sqrt c\). The prefix computations can be uncomputed. Usual gate synthesis adds the requested numerical precision cost. This gives quasipolynomial work for polylogarithmically many written constraints and logarithmic dependence on \(1/\delta\). [Coherent correction with prefix estimates](PROJECTED_WINDOW_STATE_COUNTS.md)

The same cost applies to \(k\) written scalar character arcs in a finite abelian \(G\) of unrestricted Smith rank. Map \(G\) to \(\prod_{i=1}^k\mathbb Z/M_i\) by the stated readings. Compute the image and kernel with Smith form. The inverse image of the image subgroup in \(\mathbb Z^k\) is a full-rank lattice, generated by the lifted columns and the period columns \(M_i e_i\). In the fundamental box the \(k\) arc tests select a union of at most \(2^k\) boxes. Pack the canonical residue tuple injectively as one mixed-radix integer \(z<\prod_i M_i\). Membership, a binary prefix of \(z\), and a single affine hash interval on \(z\) are fixed-dimensional integer feasibility tests over lattice coordinates and one additional wrap, scanning the written boxes. For the hashing field use any prime larger than \(\prod_i M_i\) with polynomial bit length, found in expected polynomial time by random sampling and primality testing. The preceding capped listing applies to the distinct packed values. Every attained tuple has the same number of preimages in \(G\). Compute one lift by Smith form, add a uniform kernel element using its invariant factors, and uncompute the tuple and the kernel index from the resulting group element. This prepares the whole preimage window, including its relative phases, at the stated cost. A constant size product group is handled directly.

## A correlated tensor with a reversible scalar address

There is an exact variant when choosing the dependence between auxiliary copies is allowed. Fix any two admitted light words \(u,v\) with distinct readings, or sample a pair until they differ at expected cost at most \(1/\gamma_0\). On the full light ball, \(0,e_1\) suffice when the first site denotes the constant coefficient. In slot \(j\) choose \(u\) or \(v\) by digit \(j\) of a single address \(z\in[0,p-1]\). With coefficient \(2^j\) on slot \(j\), the combined reading is
\[
          h=(2^L-1)\sigma(v)+z\,(\sigma(u)-\sigma(v))\pmod p .
\]
For fixed \(u,v\) this is a permutation of the field. Thus uniform \(h\) in any preparable scalar window produces a coherent state of actual light-word tuples in its fiber union: invert the affine map, write the tuple, and erase the address using the tuple's weighted reading. A known additive displacement depending on additional retained registers can be included and reversed in the same way. Given the fixed pair and displacement, any efficiently evaluable mark of the actual tuple can be used as \(D\). Each participating light word meets the original individual light cap. The joint law of the copies is different from the independent law in (1). Its applicability to a physical join depends on which joint grades and marks that join requires.

For general \(G\), put \(E=\exp G\). At each coordinate \(i\) take a uniform \(z_i\in[0,E)\) and use its binary digits to select \(0\) or \(e_i\) in dyadically weighted light slots. Then \(h=\sum_i z_i[e_i]\) is exactly uniform by surjectivity of \((\mathbb Z/E)^D\to G\). Smith form gives a computable lift for each \(h\) and invariant factors for the fixed kernel. Subtracting the lift leaves an independent uniform kernel register that can be reversibly unprepared. This gives an exact Hadamard source in the tensor with these individually restricted light supports.

## When foreign physical words yield a native difference

Take a preparable distribution \(\pi\) on distinct physical words. It may consist entirely of foreign words. Write \(m_s=\Pr_\pi[\sigma(x)=s]\), \(Q=\sum_s m_s^2\), and \(d_\pi=\sum_x\pi(x)^2\). With \(C=\mathbb F_p\), \(D(h)=\mathbb E_\pi e_p(h\sigma(x))\), and \(\Lambda=1\), the joint flag probability at \(s\) is exactly \(m_s^2\) by Fourier inversion. A reversible preparation of \(\pi\), followed by phase multiplication and its inverse, supplies \(D(h)\) in the zero-work flag. Named grade transfers also suffice when priced. Equation (3) quantifies the same readout for the independently integrated light law.

There is a quantitative geometric test. Suppose the words lie in an ordinary real ball of squared radius \(B/2\) about any center, with integer \(B\ge1\). Put \(k=\min(n+1,B+1)\). For independent \(X,Y\sim\pi\),
\[
 \Pr[\,\sigma(X)=\sigma(Y),\quad 0<\|X-Y\|^2\le B\,]
                      \ \ge\ Q/k-d_\pi .                         \tag{4}
\]
In each fiber join distinct points by an edge if their squared distance exceeds \(B\). Relative to the ball center a clique has strictly negative mutual inner products, so its size is at most \(n+1\). Indeed a dependence with coefficients of both signs would equate two positive combinations having negative inner product. A dependence space of dimension at least two contains a vector with coefficients of both signs, as seen by intersecting it with the hyperplane of coefficient sum zero. For a clique of size \(t\), its total pairwise squared distance equals \(t\) times the sum of squared distances from its centroid. The latter sum is at most \(tB/2\). Each distinct pair has integer squared distance at least \(B+1\), giving \((B+1)t(t-1)/2\le t^2B/2\), hence \(t\le B+1\). For nonadjacent positive-weight vertices move their combined weight to the one with larger neighbor mass. This cannot decrease ordered edge mass. Iteration leaves a clique, where Cauchy bounds that mass by \((1-1/k)m_s^2\). Summing and subtracting the diagonal gives (4). The \(n+1\) bound and the proof by negative inner products hold in any positive-definite quadratic metric. For a nonintegral original energy, use this dimension bound on its own.

A bound using the actual within-fiber variances works even without the radius hypothesis. Set \(V=\sum_s m_s^2\,\mathbb E[\|X-\mathbb E[X\mid s]\|^2\mid s]\), omitting empty fibers. The same success probability is at least \(Q-d_\pi-2V/(B+1)\), since every overbudget difference has squared norm at least \(B+1\). Each term can be measured without naming a residue. With \(D_i(h)=\mathbb E[X_i e_p(h\sigma(X))]\) and \(D_q(h)=\mathbb E[\|X\|^2 e_p(h\sigma(X))]\), orthogonality gives
\[
 Q=\mathbb E_H|D|^2,\qquad
 V=\mathbb E_H\!\left[\Re(D_q\overline D)-\sum_i |D_i|^2\right].
\]
Computing these expectations to decide a margin must pay its precision and the size of the marks. Two ordinary independent draws with exact native and energy verification find a word at inverse cost in any positive lower bound in (4) or its variance version. For an incumbent of integer energy \(E\), taking \(B=E-1\) makes this a strict improvement. A measured residue by itself still requires physical representatives.

The deterministic near-Hadamard estimate controls the error of the readout uniformly. The physical collision mass \(Q\), the identical-word contribution \(d_\pi\), and the within-fiber variance depend on the chosen physical window. This distinction holds even around an actual minimum \(f\). For \(1\le R<\mu/4\), the entire punctured ball \(f+\{u:0<\|u\|^2\le R\}\) consists of foreign words at distinct residues. Indeed \(\sigma(f+u)=\sigma(u)\), and a difference of two such displacements has squared norm at most \(4R<\mu\). Thus \(Q=d_\pi\) there, even with an exact Hadamard frequency register. Its geometry may reveal \(f\) if the physical words themselves can be obtained; orthogonality alone supplies no physical-window selection bound. A general cycle-search bound still needs such a selection or cut argument at small useful mass.
