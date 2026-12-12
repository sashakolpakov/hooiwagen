# The last modulus bit with the entire predecessor minimum supplied

Fix \(R=\mathbb Z[X]/(X^n+1)\) with dyadic \(n\ge2\). Write \(\mu\) for squared minimum and \(\|x\|\) for Euclidean coefficient length. Consider the following numerical problem. The input is a systematic graph actually produced by the dyadic graph compiler, of modulus \(Q\) and multiplier \(H\), together with the exact minimum and **all** shortest vectors of the graph at \(Q/2\) with the very same \(H\). Find \(\mu(\Gamma_H(Q))\).

**Theorem.** Exact numerical marked SVP in any fixed ring rank \(r\), including arbitrary integral invariant metrics and nonfree modules, reduces in deterministic polynomial bit time with polynomially many adaptive calls to this last-bit problem. Its graph rank is \(2(r+1)\) over the original field. Every oracle call supplies exactly \(2n\) predecessor minimizers, in explicit coordinates. A witness-returning oracle also gives a shortest source vector. Thus a uniform quasipolynomial procedure for this numerical update would give quasipolynomial exact value in the original problem. The existing search-to-value reductions can separately be composed when only a value oracle is implemented. [Dyadic graph compiler](DYADIC_GRAPH_LIFT.md) · [Search and value](INVARIANT_SEARCH_TO_VALUE.md)

### The separated stages of an actual output

Start at a coefficient source \(L\subset R^s\), with integer energy cutoff \(B\), index \(D\), and the compiler's actual membership matrix \(U\), so \(Ux\) is integral exactly on \(L\). Take the compiler's
\[
 C=sn,\quad a=2^{\lceil\log_2(16C(B+2))\rceil},\quad
 K=1+a^2,\quad \Delta=2aC+C^2,\quad T=K(B+1/2).
\]
Choose the legal output power of two \(Q>2D^{1/n}(1+a+C)\sqrt T\). Round \(QU\) with the specified parities once, obtaining \(H=aI+QU+E\) with \(\|E\|_{\rm op}\le C\). Neither \(H\) nor \(E\) changes in the predecessor. Put
\[
   b(x)=\|x\|^2+\|(aI+E)x\|^2,\qquad
   (K-\Delta)\|x\|^2\le b(x)\le(K+\Delta)\|x\|^2.
\]
At either \(M=Q\) or \(M=Q/2\), write \(h=Q/M\). Through the cap \(T\) the graph contains exactly the pairs
\[
       (x,(aI+E)x),\qquad x\in (L:h)\cap R^s,\qquad b(x)<T.
\]
Indeed a graph word obeys \(e=Hx-Mz\). Each component of \(hUx-z=(e-(aI+E)x)/M\) belongs to the original fractional row ideal \(R+\sum_j U_{ij}R\). Every nonzero such component has ordinary length at least \(D^{-1/n}\) by the compiler's norm estimate; here even the smaller \(M\) gives a strict contradiction. Conversely \(hUx\) is integral iff \(hx\in L\), which supplies the intended lift. This argument applies to any chosen \(h=2^j\) satisfying the same separation inequality for \(M\), and never assumes \(U\) block diagonal. Since \(\Delta(B+2)<K/4\), ordinary source grades up to \(B\) give disjoint ordered intervals within \(K/4\) of \(K\|x\|^2\), and every word with \(\|x\|^2>B\) is above \(T\). For an attained minimum, rounding its graph value divided by \(K\) recovers the source grade.

### Giving the coefficient source odd index

The coefficient reduction produces an integral submodule \(J\subset R^r\) with the coefficient metric, of the same rank as the marked input. Its numerical minimum also recovers the original numerical minimum by rounding the reduction's known scale, using the stated approximation accuracy and the original integral energy gap. [Coefficient reduction](COEFFICIENT_REDUCTION.md)

Here is a further deterministic polynomial-bit reduction to an odd-index coefficient lattice. Let \(\pi=1-X\), the unique prime over 2. Compute the fractional row module \(\operatorname{Hom}_R(J,R)\) by imposing, in rational field coordinates, that all products of a row with the ordinary basis vectors of \(J\) have integral coefficients. These are ordinary rational linear readings; dual-lattice arithmetic gives an integer basis of the rows. The map to \(\operatorname{Hom}_{\mathbb F_2}(J/\pi J,\mathbb F_2)\) is onto. Indeed \(J\) is projective over the Dedekind ring \(R\), so \(\operatorname{Hom}_R(J,-)\) takes \(R\to R/\pi\) to a surjection. The target vector space has dimension \(r\) by local freeness. Compute a basis of \(J/\pi J\) by ordinary elimination modulo two, as \(2J\subseteq\pi J\). Evaluating the computed row basis on this basis and reducing modulo \(\pi\) gives a spanning binary matrix. Select \(r\) independent rows to form a field matrix \(E_0\) with \(E_0J\subseteq R^r\).

Let \(B_0\) be a feasible integer energy for \(J\), let \(C_0\ge\max(1,\|E_0\|_{\rm op})\) be a rational bound from the ordinary coefficient matrix, and choose an even integer \(N\ge32C_0(B_0+2)\). The image \(I=(NI_r+E_0)J\) is full rank, integral, and maps onto \(R^r/\pi R^r\) because its reduction agrees with that of \(E_0\). Its finite cokernel thus has odd order, by localization and Nakayama at the unique dyadic prime. Squared lengths divided by \(N^2\) change by a relative factor between \((1-C_0/N)^2\) and \((1+C_0/N)^2\). On grades at most \(B_0\) the absolute error is below \(1/4\); the lower bound on grade \(B_0+1\) exceeds \(B_0+1/2\). Hence minima decode by nearest integer and witnesses by the inverse field matrix. Kernel, quotient, and row-basis calculations use polynomial-size minors, and \(N\) has polynomial bit length. For a unary ideal one may equivalently write \(J=\pi^v I_0\) with \(I_0\) of odd index and use the scalar \(N+\pi^{-v}\) for \(v>0\).

### A last-bit oracle prices the entire odd-index problem

Let \(I\subset R^r\) be an arbitrary odd-index coefficient module. Exhaust the ordinary integer ball through squared length 9 and test membership. This costs \((rn)^{O(1)}\) and finishes if a nonzero vector occurs. Otherwise \(\mu(I)>9\). Begin with the odd integer \(t=3\). Maintain the strict invariant \(t^2<\mu(I)\). Compile the rank-\((r+1)\) coefficient source
\[
                     L=I\oplus 2tR,\qquad B=4t^2.
\]
The last coordinate supplies the incumbent. As \(R^r/I\) has odd order, \((I:2)\cap R^r=I\). The coarse source is \(I\oplus tR\) and has exactly the \(2n\) minimizers \((0,\pm tX^i)\) at grade \(t^2\). In the physical predecessor the ordered grade intervals exclude every point of a higher grade. The \(2n\) intended lifts of the displayed points all have the same norm because multiplication by \(X\) is isometric and commutes with \(aI+E\). We can therefore supply the oracle with their coordinates and their exact common physical minimum.

Round its returned fine minimum as above. The answer is \(\min(\mu(I),4t^2)\). If the output is strictly below \(4t^2\), it equals \(\mu(I)\), and any minimizing witness is wholly in the first \(r\) tracks of the coefficient source. Otherwise \(\mu(I)\ge4t^2\), so replace \(t\) by \(2t-1\). This preserves strictness of the invariant, including at equality. The values \(t\) grow geometrically, and \(\log\mu(I)\) is bounded by the bit length of an input basis energy. Every trial, including every inconclusive one, takes polynomial preprocessing and one oracle call. The prime-ideal and metric reductions above only serve to produce an odd-index source. They impose no promise on the original marked instance.

### Distinct last-bit carry classes strictly below the new optimum

Here is a separate obstruction to computing the update by listing every affordable carry. Fix \(0<\delta<1\), \(k=\lfloor n^\delta\rfloor\). The split-prime trellis theorem constructs, for all large dyadic \(n\), a prime \(p\) and rank-one ideal \(I=\ker(x\mapsto x(\omega)\bmod p)\) with
\[
 (1-o(1))k\le\mu(I)\le(2+o(1))k,\qquad
                  \log p=O(k\log n).
\]
Moreover at least \(\exp(\Omega_\delta(k(\log n)^{2/3}))\) distinct vectors \(x\in I\) lie at energy at most \((2+o(1))k\) and are pairwise distinct modulo \(2R\). For the last fact use the proof, not merely the numerical shell count: each vector is one of the retained binary words minus a single fixed reference binary word. Subtracting that reference is injective on binary words modulo two. [Native construction and proof](LIVE_SPLIT_PRIME_TRELLIS.md)

Take \(t\) odd nearest to \(\sqrt{3k}\) and compile instead
\[
                         L=2I\oplus tR,\qquad B=t^2 .
\]
Now \((L:2)\cap R^2=I\oplus tR\), since multiplication by 2 is invertible on \(R/tR\). The old minimum is attained solely in the first track because \(\mu(I)<t^2\). At \(Q\) it is attained solely in the other track because \(4\mu(I)>t^2\). The compiler's disjoint grade intervals give these strict inequalities in the actual two graph metrics. In particular the new optimum is neither an old minimizer nor its doubled vector. Also \(D=2^np\,t^n\), so \(D^{1/n}=2t\,p^{1/n}=O(\sqrt k)\). With \(a=O(nk)\) the least admissible \(Q\) is polynomial numerically in \(n\). The bit length of all coefficient source data is polynomial in \(n\).

For an intended coarse word let its next-bit carry be \((Hx-e)/(Q/2)\bmod 2R^2\). It equals \(2Ux\bmod 2R^2\) on the coarse source, with kernel precisely the fine source \(L\). Thus the first-track words \((x,0)\) above yield different carries: coincident carries would force their difference into \(2I\subset2R\). Their ordinary grades are at most \((2+o(1))k\), strictly below \(t^2=(3+o(1))k\). Every one therefore has actual coarse graph energy below the actual fine optimum. This disproves a uniform quasipolynomial bound on the number of such carry classes in this literal last-bit update, even for a polynomial numerical modulus and fixed source rank two. It leaves open an algorithm that prices many carries together. The separate oracle reduction specifies what a universal numerical version of that operation would solve.
