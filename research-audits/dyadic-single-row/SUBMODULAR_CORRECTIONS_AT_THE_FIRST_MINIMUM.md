# A common-kernel test for submodular graph cuts at the shortest grade

Alexander Kolpakov

Consider an arbitrary integral coordinate basis of a typical canonical unitary ideal \(I\) in dyadic degree \(n\), with physical Gram \(G\) and squared minimum \(\mu\). Suppose \(p\) coordinates are pinned and, after signs are changed on the free coordinates, the free block of \(H=G+V^T\Lambda V\) has nonpositive off-diagonal entries. The \(k\) rows of \(V\) are integral and \(\Lambda\succeq0\) may have arbitrary real entries. At small \(k+p\), graph cuts can solve the physical problem exactly if the necessary integer ranges can be covered cheaply. The following bounds apply simultaneously to all bases, pins, rows, sign switches and such corrections. [Graph-cut algorithm and its sign test](ACQUIRING_SUBMODULAR_UPPER_FORMS.md)

Let \(u\) sum the free coordinates in their switched signs. Stack \(V\), the pinned coordinate rows, and \(u\) into \(T\). Set \(K=I\cap\ker T\), \(s=\operatorname{rank}K\), and \(\ell=n-s\le k+p+1\). Then \(\mu(K)\ge2\mu\) whenever \(s>0\). Indeed any nonzero \(x\in K\) has both positive and negative entries in the switched free coordinates. Write \(x=x^+-x^-\) with disjoint nonnegative parts in those coordinates, setting the pins to zero and undoing the switches to obtain actual words of \(I\). The sign condition makes their cross term in \(H[x^+-x^-]\) nonnegative after the subtraction sign is included. Since \(Vx=0\) and \(H\ge G\),
\[
       G[x]=H[x]\ge H[x^+]+H[x^-]\ge G[x^+]+G[x^-]\ge2\mu.
\]
The parts do not have to share the readings of \(x\).

For all but \(e^{-\Omega(n)}\) of the canonical unitary classes, \(\mu\ge0.999 n/(2\pi e)\). Balls of radius \(\sqrt{2\mu}/2\) around the points of \(K\) in its physical span form a packing. If \(s\ge n/2\), the Kabatiansky–Levenshtein bound \(\Delta_s\le2^{-0.598s}\) and Stirling's formula give
\[
 \log\operatorname{covol}(K)
 \ge \frac{s}{2}\log\!\left(0.999\,2^{0.196}\frac{n}{s}\right)-O(\log n)
 \ge c n
\]
for some absolute \(c>0\) and sufficiently large \(n\). This proof uses the physical metric \(G\) throughout the volume comparison. It requires neither integral entries of \(H\) nor diagonal dominance on the free vertices. [Typical minimum bound](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#a-typical-minimum-bound-and-common-split-sites) · [Packing exponent, equation (1.1)](https://arxiv.org/pdf/1212.5966#page=2)

## What coordinate and reading widths must pay

For an incumbent cap \(B\ge\mu\), let \(R_i=\lfloor\sqrt{B(G^{-1})_{ii}}\rfloor\), \(R_*=\max_i R_i\), and \(S_j=\lfloor\sqrt{B v_jG^{-1}v_j^T}\rfloor\) for each row \(v_j\) of \(V\). Since \(\operatorname{covol}(I)=1\), the covolume of \(K\) equals that of the saturated lattice of dual covectors in the real span of the rows of \(T\). Choose independent rows of \(T\) spanning that space. Their lattice lies in the saturation. Hadamard bounds its covolume by the product of their physical dual norms. In particular \(\|u\|_\#\le n(R_*+1)/\sqrt B\). As \(B\ge1\), this proves, whenever \(s\ge n/2\),
\[
          n(R_*+1)\prod_{i\ {\rm pinned}}(R_i+1)
                         \prod_{j=1}^k(S_j+1)\ge e^{cn}.
\]
If all widths are polynomial, even adaptive choice of chart and unlimited real correction weights require \(k+p=\Omega(n/\log n)\). If \(s<n/2\), the row count alone exceeds \(n/2-1\). This extends the uncorrected sign-switch obstruction to low-rank corrections without needing a denominator bound on their weights. The signed parts belong to \(I\) because the chart is a basis of \(I\); a chart in a proper overgroup would require an additional membership argument. [Earlier uncorrected chart and pinned-coordinate analysis](NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS.md#coordinate-widths-separators-and-obtuse-bases-with-pinned-coordinates)

## Joint integer readings through the true projected cap

When \(\ell=o(n)\), project \(I\) orthogonally in the physical metric onto \((\ker T)^\perp\). The resulting rank-\(\ell\) lattice \(P\) has covolume \(1/\operatorname{covol}(K)\), by completing a basis of the primitive kernel in \(I\) and taking the orthogonal volume product. The projection is in bijection with the actual tuples \(Tx\). Each has an integral source lift, and its squared projected norm is the least energy of a real lift with those readings. By averaging translates of an \(\ell\)-ball of radius \(\sqrt\mu/2\) and subtracting one point,
\[
        \# P_{\le\mu}\ge
        \operatorname{covol}(K)\,\operatorname{vol}(B_\ell(\sqrt\mu/2))
        \ge e^{cn}.
\]
The volume is at least one eventually for \(0<\ell=o(n)\) since the inscribed cube has side \(\sqrt{\mu/\ell}\). The extra integer \(u(x)\) takes at most \(1+2n(R_*+1)\) values there, by evaluating it on the cheapest real lift. Consequently if \(\log(R_*+1)=o(n)\), exponentially many **different joint tuples of the original readings and pins** remain, even after enforcing integral feasibility by HNF and exact real least-energy filtering at \(B=\mu\). This conclusion does not require individual bounds on the norms of the \(V\)-rows. The integral lift witnessing feasibility may cost more than the real lift. An implicit way to select a winning tuple, or one that enforces low-energy integral completion before materializing tuples, remains open.

One can also count tuples with a genuinely affordable **integral** lift by slightly enlarging the cap. Put \(b=7\mu/4\) and \(S=T(\{x\in I:G[x]\le b\})\). On the reading lattice \(T(I)\) choose a sufficiently large integer modulus so every nonzero member of the finite set \(S\) stays nonzero in the quotient. Join quotient labels whose difference is a nonzero member of \(S\) modulo that modulus. The graph has degree at most \(|S|-1\) and admits a coloring with \(|S|\) colors. Lift its densest color periodically to \(I\). Two centers cannot differ by a nonzero source word through \(b\): a nonzero reading would create an edge, and a zero reading would contradict \(\mu(K)\ge2\mu\). Comparing the resulting packing to \(\Delta_n\) shows
\[
       |S|\ \ge\ \operatorname{vol}(B_n(\sqrt b/2))/\Delta_n
               \ \ge\ \exp(\Omega(n)).
\]
The last estimate uses the same \(0.999\) minimum and packing constants as the earlier near-minimum count. This argument has no covector-norm assumption. Discarding the added sum reading divides the count by at most the number of distinct sum values on the actual words through \(b\), at most \(1+2n\max_{x,i}|x_i|\). Thus subexponential actual coordinate widths still leave exponentially many distinct original reading and pin tuples at \(7\mu/4\). At the exact cap \(\mu\) the preceding projected count permits a more expensive integral lift.
