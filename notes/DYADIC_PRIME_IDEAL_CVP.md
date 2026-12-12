# Exact closest and shortest vectors in dyadic prime ideal lattices

Let \(R=\mathbb Z[\zeta_{2^a}]\), \(n=2^{a-1}\), \(a\ge2\). Use the normalized canonical squared norm \(\|x\|^2=n^{-1}\operatorname{Tr}(x\bar x)\), which is the sum of squared coefficients in the power basis. An ideal is given by a basis in this field. A closest-vector input also includes an arbitrary rational target in power-basis coordinates. Write \(\beta\) for the input bit length.

**Theorem.** For every rational prime \(p\) and every prime ideal \(P\mid p\), deterministic classical algorithms solve exact CVP and exact SVP on \(P\) and \(P^{-1}\) in \(p^{O(1)}\operatorname{poly}(\beta)\) bit operations. In particular, \(p\le 2^{C\log^2(2n)}\) gives quasipolynomial time, and \(p\le n^C\) gives polynomial time. The bounds are uniform in the residue degree, and the answer is returned in the input ideal. For \(P^e\) with any nonzero integer exponent replace \(p\) by \(p^{|e|}\).

More generally, let \(I=\prod_jP_j^{e_j}\) be a fractional ideal with distinct \(P_j\) and arbitrary nonzero integer exponents. Write \(p_j\) for the rational prime under \(P_j\), and put \(M=\prod_j p_j^{|e_j|}\), counting distinct prime ideals above the same rational prime separately. Exact CVP and SVP on \(I\) take \(M^{O(1)}\operatorname{poly}(\beta)\) time. Thus the bound covers products and quotients of \(O(\log n)\) prime ideals above polynomial-size primes, counted with multiplicity. The factorization can be recovered within the running time. Optimal predecessors let both algorithms enumerate ties with polynomial delay after preprocessing.

For a rank-one input specified by its Gram and cyclotomic action, the scaled canonical ideal class with \(M\le X\) can also be recognized and its coordinates recovered in \(X^{O(1)}\operatorname{poly}(\beta+\log(2X))\) time. [Recognition from hidden coordinates](CYCLOTOMIC_IDEAL_DECODING.md)

## A residue field of size at most \(p^2\) downstairs

First consider odd \(p\). Put \(t=\min(a,v_2(p-1))\) if \(p\equiv1\bmod4\), and \(t=\min(a,1+v_2(p+1))\) if \(p\equiv3\bmod4\). Let \(h=2^{a-t}\), \(\xi=\zeta_{2^a}^{h}\), \(S=\mathbb Z[\xi]\), \(d=2^{t-1}\), and \(Q=P\cap S\).

The residue degree at level \(t\) is \(f_0=\operatorname{ord}_{2^t}(p)\le2\). At each subsequent conductor doubling the residue degree doubles. For \(p\equiv1\bmod4\), successive squaring increases \(v_2(p^{2^j}-1)\) by one starting with \(j=0\). For \(p\equiv3\bmod4\), start with \(p^2\), for which \(v_2(p^2-1)=1+v_2(p+1)\). Consequently the residue extension above \(Q\) has degree \(h\), the entire field extension degree. Thus \(QR=P\) and \(N_S(Q)=p^{f_0}\le p^2\).

Grouping power-basis coefficients by their exponents modulo \(h\) gives, for every integer \(e\),
\[
 P^e=\bigoplus_{j=0}^{h-1}\zeta_{2^a}^j Q^e,\qquad
 \left\|\sum_{j=0}^{h-1}\zeta_{2^a}^j x_j\right\|^2=\sum_{j=0}^{h-1}\|x_j\|_S^2 .
\]
The \(hd=n\) indicated powers are the full power basis. This explains both the integral direct sum and orthogonality. Rational targets split in the same coordinates. For CVP minimize independently in every block. For SVP a minimum uses exactly one nonzero block. Contract \(P\) by integer linear algebra on its given basis. For \(p=2\) use a single block \(S=R,\ Q=P\). There is a unique prime above 2 and \(N_R(P)=2\), which suffices for all the bounds below.

## Exact decoding in one block

Let \(s=|e|\), \(B=p^s\), \(J=Q^s\). The additive group \(G=S/J\) has at most \(B^2\) elements and \(BS\subseteq J\). In HNF coordinates, reducing a vector to \(G\) takes polynomial bit time. For a target \(y\in\mathbb Q^d\) and each coordinate \(i\), try every residue \(c\bmod B\). The closest lift to \(y_i\) in \(c+B\mathbb Z\) is obtained by rounding. Each choice adds \(c[\xi^i]\) to the partial syndrome in \(G\).

Starting with cost zero at the zero syndrome, maintain the least sum of squared errors for each syndrome after each coordinate. Append a lift and its cost, and retain the smallest total for each new syndrome. At the last coordinate require zero syndrome. Future choices depend only on the current syndrome, which proves the recurrence gives the exact closest vector. The computation uses at most \(d B^3\) transitions. For SVP take target zero, also record whether a nonzero coefficient has occurred, and require that flag at the end. In the zero residue try zero and the cheapest nonzero lifts \(+B,-B\) separately. All rational cost comparisons are exact.

For \(Q^{-s}\) instead enumerate its at most \(B^2\) additive cosets modulo \(S\) by Smith form. In each translate of \(S=\mathbb Z^d\), round the coordinates independently. For SVP the zero coset contributes the signed unit coordinate vectors. Every other coset is disjoint from zero. Compare the resulting distances and retain the best. Storing all minimizing lifts or predecessor edges in either procedure gives enumeration with delay polynomial in the input length. In the direct sum take the Cartesian product for CVP or the union of minimizing single blocks for SVP.

## Products with different descent fields

For positive exponents, apply the preceding positive-power description to each factor. Its block size in the index of powers is specified by \(h_j=2^{a-t_j}\), with \(h_j=1\) for the ramified prime. Write \(G_j=S_j/Q_j^{e_j}\). A coefficient with exponent \(i\) belongs to block \(i\bmod h_j\) and contributes \(x_i[\xi_j^{\lfloor i/h_j\rfloor}]\) in \(G_j\). Membership in \(I\) is membership in all these prime powers, since powers of distinct prime ideals are comaximal.

Order the exponents \(0,\ldots,n-1\) by reversing their \(a-1\) binary digits and sorting the resulting integers. Every residue class modulo every \(h_j\) is then a contiguous interval. At any coefficient there is only one active block for each factor. Maintain its syndrome in \(G_j\). When its interval ends, discard a transition unless that component is zero, then start its next block at zero. Other components continue unchanged. This enforces exactly the prescribed ideals without accumulating syndromes for all blocks at once.

The number of states is at most \(\prod_j|G_j|\le M^2\). At a coefficient, try its residues modulo \(B=\mathrm{lcm}_j(p_j^{e_j})\le M\), using the best integer lift as above, with the same nonzero flag for SVP. There are at most \(O(nM^3)\) transitions, each costing polynomially many bit operations. Discarding larger costs at the same state preserves all global minima. To list ties, trace back only edges on optimal paths. Each root-to-leaf path specifies a distinct full vector. The unit ideal uses ordinary coordinate rounding directly.

### Mixed positive and negative powers

Group the factors by rational prime \(p\). They have the same lower ring \(S_p\) and the same blocks. Downstairs write \(J_p=A_p B_p^{-1}\), where \(A_p\) and \(B_p\) are the products of the positive and the absolute negative powers, respectively. Let \(c_p\) and \(b_p\) be the largest positive and absolute negative exponent at \(p\), taking an empty maximum as zero. Set
\[
 D=\prod_p p^{b_p},\qquad L=\prod_p p^{b_p+c_p}\le M .
\]
Search in the integral coefficients of \(y=Dx\), with target multiplied by \(D\). For each \(p\), the membership condition on a \(p\)-block \(y'\) is \(y'/p^{b_p}\in J_p\). Indeed \(D/p^{b_p}\) is a unit at every prime over \(p\), and \(y'/p^{b_p}\) is integral at all other primes. The free block decomposition above holds after localization at \(p\). Across the rational primes these conditions impose exactly the valuations of \(I\).

At the start of a \(p\)-block choose a representative \(\delta\in J_p/A_p\), using Smith form. There are \(N(B_p)\) representatives, and each \(p^{b_p}\delta\) is integral. At a coefficient \(y_i\), require \(z_i=(y_i-p^{b_p}\delta_{\lfloor i/h_p\rfloor})/p^{b_p}\) to be integral and add \(z_i[\xi_p^{\lfloor i/h_p\rfloor}]\) to a syndrome in \(S_p/A_p\). Require zero syndrome at the block end and release the representative. These tests characterize \(y'/p^{b_p}\in\delta+A_p\). If the test succeeds the representative is unique.

Every integrality test and syndrome update depends only on \(y_i\bmod L\), since \(p^{c_p}S_p\subseteq A_p\). Use the same nearest-lift transition and nonzero flag in the integer variables \(y_i\), and divide the result by \(D\). The combined number of active choices and syndromes is at most \(\prod_p N(A_p)N(B_p)\le M^2\). Even a direct implementation that tests all new representatives at simultaneous block starts, all current states, and all \(L\) residues takes at most \(O(nM^5)\) transitions. Their optimal paths enumerate distinct vectors since a vector fixes its coset in every block.

From a fractional ideal basis, compute the least positive integer \(w\) clearing its power-basis denominators. The rational primes supporting \(I\) occur among those dividing \(w[R:wI]\). Conversely every prime divisor of this integer supports \(I\), since \(w\) is minimal and a prime outside \(w\) can divide \([R:wI]\) only through a positive ideal valuation. Trial divide until the residual is one, at a cost polynomial in the largest \(p_j\le M\) and in \(\beta\). For these primes factor \(X^n+1\) modulo \(p\) by deterministic Berlekamp factorization. The distinct irreducible factors \(g\) give exactly the primes \((p,g(\zeta_{2^a}))\). Compute the exponent in \(wI\) by testing containment in powers through \(\log_2[R:wI]\), then subtract the known exponent in \(wR\). This preprocessing costs \(M^{O(1)}\operatorname{poly}(\beta)\).

For an exact check take \(n=8\), \(\zeta=\zeta_{16}\) and
\[
 I=(5,\zeta^4-2)(17,\zeta-3)(17,\zeta-5)^{-1}.
\]
The prime over 5 imposes four blocks of size two. The two primes over 17 use a single block of size eight, with both a coset and a syndrome. The trellis gives squared minimum \(115/17\). For the target with power coefficients \((41,-19,34,22,-37,20,-36,44)/34\), it returns a closest vector in a nonzero inverse-ideal coset at squared distance \(4447/1156\). Independent rational ellipsoid enumeration on a basis of \(17I\) computed by PARI certifies all 16 shortest vectors and the unique closest vector for this target. [Mixed-prime replay](../code/experiments/mixed_prime_ideal_cvp.py)

## A family beyond small absolute ideal norm

For each \(b\ge2\) take a prime \(p\equiv1+2^b\bmod 2^{b+1}\) of size \(2^{O(b)}\). Linnik's theorem supplies one. Use conductor \(2^{2b}\), so \(n=2^{2b-1}\). Then \(v_2(p-1)=b\), the downstairs degree is \(2^{b-1}\), and the upstairs residue degree is \(2^b\). The ideal norm is \(p^{2^b}\ge2^{\Omega(\sqrt n\log n)}\). The algorithm solves exact CVP in polynomial time on each of these prime ideals even though the downstairs dimension grows like \(\sqrt n\). [Linnik's bound, Theorem 7.9](https://pub.math.leidenuniv.nl/~evertsejh/ant16-7.pdf#page=7)

## Relation to the prime-ideal SVP literature

Pan, Xu, Wadleigh and Cheng's EUROCRYPT 2021 Theorem 5 gives the prime-ideal subfield reduction. Their Remark 4 explicitly gives the CVP reduction, and Theorem 1 gives running time polynomial in \(n,\log p\) for SVP when \(p\equiv3,5\bmod8\). Cui, Li and Zhuang also characterize shortest lengths for \(p\equiv7,9\bmod16\). Here a small-quotient decoder supplies an explicit bound polynomial in the **value** of \(p\) for every congruence class and every target. [Pan et al., Theorems 1 and 5 and Remark 4](https://arxiv.org/pdf/2004.10278#page=14) · [Cui, Li and Zhuang](https://arxiv.org/abs/2601.07511)

Porter, Mendelsohn and Ling analyze products of prime ideals by finding a field common to the descents of their factors and solving SVP in that field. In the product algorithm above each rational prime keeps its own field. Bit-reversed coefficient order permits these quotient constraints to be enforced simultaneously, with one active block per rational prime. [Porter, Mendelsohn and Ling, Algorithm 3](https://eprint.iacr.org/2021/600.pdf#page=22)

Prime ideals and their inverses also appear in worst-case-to-average-case reductions. The distribution in that work bounds **absolute ideal norms**, with bounds as large as \(n^{O(n)}\). A fully split prime can then have \(p\) far above the quasipolynomial cutoff here. [Felderhoff, Pellet-Mary, Stehlé and Wesolowski](https://eprint.iacr.org/2023/1370)
