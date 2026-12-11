# A common pencil of coprime cyclic frames covers every unary first

In the unary notation \((I,\alpha,g)\) of the [flat random pencil](A_COMPACT_CYCLIC_COFACTOR_FROM_A_FLAT_RANDOM_PENCIL.md), one can acquire a portfolio of \(n/2+1\) flat cyclic presentations in expected polynomial bit time after the same short-vector preprocessing. Every original shortest word has a unit label in at least one of these presentations. The property follows deterministically from their verified cofactor ideals. The flats have the form \(F_i=u+(s+i)v\) from a single accepted trial, with \(0\le i<2n\), and their quotient orders have \(O(n\log(2n))\) bits. Their rational moduli can have common rational prime divisors at different sites.

Use the actual short integer basis and the independent draws of \(u,v\) in boxes of side \(L=n^{16}\) from the unary construction. Independently draw a *single* \(s\) uniformly from \(1,\ldots,T=n^8\). Take the flatness center \(D\) with the same strict error bound as in the unary construction for the full interval \(1\le s+i\le T+2n\). Increasing its polynomial factor to replace \(T\) by \(T+2n\) suffices. Compute all \(2n\) ideals \(A_i=(F_i)I^{-1}\). Retain those of odd index with additively cyclic quotient \(R/A_i\), determined by Smith form. If there are at least \(n/2+1\) retained ideals and **all** retained ideals satisfy \(A_i+A_j=R\) for distinct \(i,j\), keep any \(n/2+1\) of them. Otherwise restart with new independent boxes and offset. These tests use polynomially many integer normal forms. All coordinate maps, the supplied physical objective and the centered-word conclusions of the unary construction hold in the individual presentations.

## One block succeeds with constant probability

First work in sufficiently large dyadic degree. For each fixed \(i\), the offset \(s+i\) is uniform on a translate of an interval of length \(T\). The small-prime estimate in the unary construction works conditional on any offset and \(v\). Its large-prime estimate only uses that each rational residue modulo \(p\) has mass at most \(1/p+1/T\) for the offset. All its preceding pencil discriminants and common-site estimates depend on \(u,v\), independently of \(s\). Consequently, uniformly over \(i\),
\[
    \Pr(A_i\ {\rm retained})\ge c_0-o(1),\qquad
    c_0=\tfrac12-\tfrac{\pi^2}{48}>\tfrac14 .
\]
Let \(Z\) count the retained ideals. Linearity gives \(\mathbb E Z\ge 2n(c_0-o(1))\), without independence of the \(2n\) outcomes. Since \(0\le Z\le2n\),
\[
       \Pr(Z>n/2)\ \ge\ \frac{\mathbb E Z-n/2}{3n/2}
                    \ \ge\ \frac{4c_0-1}{3}-o(1)>0 .
\]

With probability \(1-o(1)\), the chosen \(u,v\) have no common zero at **any odd split prime site**. For a split rational \(p\le K_0=n^5\) and one site \(P\mid p\), at least one actual basis vector acts nontrivially in \(I/PI\). Conditioning on all other coefficients, a box draw has probability at most \(p^{-1}+L^{-1}\) to vanish there. The two draws are independent, also with the fixed center of \(u\). The total contribution is at most
\[
     n\sum_{\substack{p\le K_0\\p=1\bmod 2n}}
         (p^{-1}+L^{-1})^2
       \le 2n\sum_{j\ge1}(2nj)^{-2}+2nK_0/L^2=o(1).
\]
For larger primes first fix \(u\), necessarily nonzero by its physical bound. Its integral cofactor \(U=(u)I^{-1}\) has norm \(n^{O(n)}\), hence only \(O(n)\) prime ideal divisors over rational primes \(p>K_0\). At any such divisor \(v\) has conditional vanishing probability at most \(1/p+1/L\), regardless of residue degree. The union estimate \(O(n)(1/K_0+1/L)=o(1)\) completes the claim. No conditioning on acceptance of any frame enters this calculation.

Every prime ideal supporting a retained \(A_i\) has residue degree one at a rational split prime \(p\ge2n+1\). If the same \(P\) supports \(A_i,A_j\) with \(i\ne j\), then \(F_i-F_j=(i-j)v\in PI\). Since \(0<|i-j|<2n<p\), this implies \(v\in PI\) and then \(u\in PI\). On the event of no common split zero, all retained ideals are pairwise coprime. Subtracting its \(o(1)\) failure probability from the preceding lower bound on \(\Pr(Z>n/2)\) gives constant expected trials.

## What the verified bank certifies

For any original first \(x\), \(C_x=(x)I^{-1}\) is integral and \(NC_x\le(\mu/g)^{n/2}\le n^{n/2}\) by AM–GM and Minkowski. It has fewer than \(n/2\) distinct split prime divisors, since each has norm at least \(2n+1\). As the retained ideals are coprime in pairs, fewer than \(n/2\) of them can meet \(C_x\) at a prime site. In every other frame \(x\) generates \(I/F_iR\) additively: locally at each supporting \(P^e\), its nonzero class modulo \(PI\) generates the cyclic group of order \(p^e\). Equivalently its coefficient label is a unit modulo \(N A_i\). This applies simultaneously to every original first in every verified bank, including a first chosen after seeing the bank. It gives more than half-unit frequency only when the bank size and the number of split divisors give that stronger inequality. [Fixed-word unit criterion](A_UNIT_CYCLIC_LABEL_FOR_A_FIXED_UNKNOWN_SHORTEST_WORD.md)

The finitely many smaller degrees can use the fixed-degree CRT modification of the unary construction. Impose generation for the base center at primes through a sufficiently large fixed cutoff and multiply both random increments by their product. Beyond this cutoff the sum of the unary local failures, and the sum for common split sites, can each be made arbitrarily small in fixed degree by the \(O_n(\sum_{m>B}m^{-2})\) bounds. Use increasing fixed boxes, \(K_0=\lfloor L^{1/4}\rfloor\) and \(T=L\) as there; the previously conditioned large-prime tails tend to zero, uniformly for the \(2n\) offsets. Thus the same block succeeds with positive probability, and its bounds can be incorporated in the uniform polynomial. The verification remains unchanged.

One may retain \(m=\lceil9n/16\rceil\) pairwise coprime frames instead. Here \(9/16<2c_0\), so replacing \(n/2\) by \(9n/16\) in the expectation bound still gives a uniform positive probability of enough frames. The same fixed-degree modification works. On **every** such verified bank, every first has a unit label on at least a \(1/9\) fraction of its frames, since fewer than \(n/2\le8m/9\) can meet \(C_x\). Thus a uniform choice from the stored bank gives this prescribed coverage without further sampling hypotheses.

The construction charges formation and verification. A solver on the unit labels of each stored frame would recover an unrestricted original minimum by comparing actual mapped candidates. The bank itself does not identify the occupied unit labels.
