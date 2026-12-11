# Short recurrence search in the compact cyclic frame

The [fixed-rank pencil](NEARLY_ISOMETRIC_CYCLIC_CUBE_FRAMES_AT_FIXED_NATIVE_RANK.md) returns an actual centered-label model \(V=\mathbb Z^{rn}+\mathbb Zv/Q\) for a prefix containing the whole original first shell; here \(r\) is the returned track count. It gives \(\log Q\le C_r n\log(2n)\) at fixed requested polynomial precision. Each labeled track, multiplied by \(Q\), consists of centered integers congruent to \(a b^i\bmod Q\) along any odd signed stride. The subsequent objective below is the exact transported original Gram.

Suppose that in this returned presentation a shortest word has in each track some rational constant-coefficient homogeneous recurrence of degree at most \(d<n\), with at most \(k\) failed starts in total. Each track can use its own odd stride. The coefficients, factorization, location of failures, label, and shortest word are unknown. At fixed \(r\), exact recovery on this promise costs
\[
 \exp\!\big(O_r(d^2+d(k+1)\log(2n)+(k+1)\log(2n))\big)
 \operatorname{poly}(\beta).
\]
Thus \(d(k+1)=O(\log n)\) suffices for the same \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) budget as frame acquisition. The promise can instead hold with known inverse-quasipolynomial probability over the frame generation at an explicitly charged repetition cost. Every returned candidate is compared on the original lattice.

Use the [compact cyclic track proof](LOGARITHMIC_ORDER_REDUCIBLE_FILTERS_ON_COMPACT_CYCLIC_TRACKS.md) with its explicit modulus bound retained as a variable. When \(n\le8(d+1)(k+1)\), direct enumeration of all \(Q\) labels has logarithmic cost \(O_r((d+1)(k+1)\log(2n))\). Otherwise a clean window has length \(\ell\) with \(\ell-2d+1\ge n/(2(k+1))\). Its primitive minimal polynomial \(G\) has
\[
 \|G\|_\infty\le 2^d (d!Q)^{1/(\ell-2d+1)},\qquad
 \log(2+\|G\|_\infty)=O_r(d+(k+1)\log(2n)).
\]
Enumerating all \(d+1\) coefficients within the proved bound has the stated cost. On the correct trial \(w=G(E)z/Q\) is an integral sequence on the whole track, including at the exceptional sites. This uses \(aG(b)=0\bmod Q\) and requires no invertibility of \(a\). Its logarithmic height is \(O_r(d+(k+1)\log(2n))\).

On each clean run of length at least \(4d\), the minimal polynomial of the residual sequence divides the original recurrence divided by \(G\). Each irreducible factor active on a long run has height at most \(2^d\sqrt{2d\max(1,\|w\|_\infty)}\) by the integer Hankel determinant estimate. Enumerate its possible factors with multiplicity and total degree at most \(d-\deg G\), using at most \(2d\) coefficient slots. Their true least common multiple kills all long residual runs. Guess the \(k\) failed starts. Only the \(4d+1\) adjacent sites following each failed start need be left free; the remaining exact row constraints on \(V\) have an ordinary kernel of rank at most \((4d+1)k\), since a nonzero degree-\(\le d\) filter is invertible on the signed \(n\)-cycle. Intersect with \(V\) by HNF and solve each intersection in the original Gram. The factor search, stride and support choices, and all the low-rank SVP calls fit the displayed cost. A zero track can be imposed exactly as a separate trial.

The frame theorem supplies the size bound on \(Q\), the centered lifts, and the metric unconditionally. A guarantee that a minimum has the stated recurrence in some affordable frame is a further coverage requirement. The [fixed-first unit-label probability](A_UNIT_CYCLIC_LABEL_FOR_A_FIXED_UNKNOWN_SHORTEST_WORD.md) concerns a different property of a label.
