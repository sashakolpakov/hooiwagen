# Does doubling a known shortest word still give a shortest word?

Let \(\Gamma_H(M)=\{(x,y)\in R^a\oplus R^a:y-Hx\in MR^a\}\) with ordinary coefficient norm over the dyadic cyclotomic ring \(R\) of degree \(n\). For \(Q\) a power of two, the same \(H\) gives
\[
                 2\Gamma_H(Q/2)\subseteq\Gamma_H(Q)\subseteq\Gamma_H(Q/2).
\]
Suppose the exact squared minimum \(b\) at modulus \(Q/2\) and its entire shortest shell are supplied. Ask for just the bit
\[
                   \mu(\Gamma_H(Q))<4b.
\]
Equivalently, is there a fine word strictly shorter than the double of one of the displayed coarse minimizers?

**Theorem.** Exact shortest-vector decision on every integral marked input of fixed module rank \(r\), including nonfree inputs and arbitrary invariant metrics, reduces to this bit on actual compiler outputs of rank \(2(r+1)\) over the same field. Every coarse shell in the reduction is a single known scalar orbit of \(2n\) vectors. The number of calls, all the extra work, and all written lengths are polynomial in the original input length at fixed rank. The search-to-value reduction therefore makes a dimension-quasipolynomial, bit-polynomial algorithm for this bit sufficient for the original search problem. Conversely a general exact solver computes the bit by comparing squared lengths. The reduction does not supply an evaluator for the bit. [Last-bit numerical reduction and odd-index normalization](LAST_BIT_COMPILER_SVP.md) · [Dyadic compiler](DYADIC_GRAPH_LIFT.md) · [Search from threshold queries](INVARIANT_SEARCH_TO_VALUE.md)

## An exact threshold test

It suffices to decide \(\mu(A)\le T\) for an odd-index submodule \(A\subseteq R^r\) with the coefficient norm and an integer \(T\ge1\). Indeed the cited normalization reduces the general input to one such numerical problem with polynomial bit lengths and nearest-integer decoding. Binary search of its value suffices. Alternatively an integer threshold between the disjoint transported grade intervals gives the decision form directly.

Visit \(U=1,2,4,\ldots\) up to \(T\), including \(T\) as the last value without duplication. For each \(U\) choose an odd integer \(s\ge32(U+1)\), for example \(32(U+1)+1\), and set
\[
 t=\left\lfloor s\sqrt U/2\right\rfloor+1,\qquad s^2U<4t^2<s^2(U+1).
\]
The strict upper bound follows from \(4s\sqrt U+4<s^2\). An integer square root computes \(t\) exactly. Compile
\[
                       sA\oplus 2tR,\qquad B=4t^2.
\]
Use the stronger separation guard for \(Q\) in the last-bit construction. At \(Q/2\) the low source is exactly \(sA\oplus tR\), since \(sA\) has odd index. Its intended graph words are \((x,(aI+E)x)\) in the notation of the compiler. The same formula holds for the fine low words. The separation argument keeps every source grade through \(B\) in its own ordered energy interval and puts all higher source grades and unintended graph words above the cutoff.

Stop as soon as the strict-improvement bit is true. On the first query \(\mu(A)\ge1\). On each subsequent query all previous answers were negative and \(\mu(A)>U_{\rm prev}\), with \(U\le2U_{\rm prev}\). In either case the displayed inequality gives \(t^2<s^2\mu(A)\). Thus every actual call has exactly the claimed complete coarse shell. Its source vectors are \((0,\pm tX^j)\) for \(0\le j<n\). Rotations preserve their common physical energy even when \(E\) couples the tracks. Compute the lifts and \(b\) directly from the compiler data.

If \(\mu(A)\le U\), a nonzero word wholly in the first \(r\) fine source tracks has grade at most \(s^2U<4t^2\). Its physical energy is strictly less than that of twice an anchor. If \(\mu(A)>U\), every fine source word involving those tracks has grade at least \(s^2(U+1)>4t^2\). The remaining lowest grade \(4t^2\) consists exactly of \((0,\pm2tX^j)\). The intended lifts are the doubles of the displayed coarse words, and therefore have physical energy exactly \(4b\). This also proves the induction that justifies all coarse-shell data. An inconclusive equality is impossible at the threshold because of the strict integer separator. The \(O(1+\log T)\) trials have polynomial bit size, including \(Q\). For a bounded-error oracle amplify individual calls to control the total error along the truthful transcript.

## What a solver still has to compute

A single bit has removed the need to recover the unknown fine minimum numerically at each call. Its computation still depends on global fine-lattice membership and energy. Distinct next-bit carry classes of coarse words cheaper than the fine optimum can exceed every quasipolynomial, even on actual compiler outputs of polynomial numerical modulus. The carry example is a separate construction and does not assert that every query in the threshold reduction has that population. Counting the classes individually and finding one improving fine word are different tasks. [Carry population and its exact scope](LAST_BIT_COMPILER_SVP.md) · [Public compiler thinning tests](research-audits/original-target-2026-12-05/continuation/compiler-modulus-thinning/RESULTS.md)

## A fine decision in a narrow interval above the known coarse minimum

There is an alternative uniform reduction with a narrower oracle. Fix any rational \(0<\eta\le1/8\). Every query supplies the **entire** closed coarse ball through \((1+\eta)b\), which consists of zero and the \(2n\) shortest words. A supplied fine word certifies an upper bound, and every query satisfies
\[
        (1+\eta)b<\mu(\Gamma_H(Q))<(1+3\eta)b .
\]
The requested bit is simply whether the fine minimum is at most \((1+2\eta)b\). The graph rank is \(2(r+2)\). The number of queries is \(O(1+\eta^{-1}\log(T+1))\), with bit-polynomial preprocessing per query. Thus \(\eta\) can be an inverse polynomial in dimension, or an inverse quasipolynomial if quasipolynomial overhead is allowed. All promises are consequences of the construction on arbitrary original inputs.

Maintain an integer \(W\le\mu(A)\), initially 1. For \(W\le T\) set
\[
 c=1+2\eta,\quad U=\min(T,W+\lfloor\eta W/16\rfloor),\quad
 \delta=\min(1/4,\eta W/16).
\]
Choose the least odd integer \(s\ge1024(U+2)/\eta\), put \(t=\lfloor s\sqrt{(U+\delta)/c}\rfloor\), and let \(h\) be the least odd integer at least \(t\sqrt{1+5\eta/2}\). All floors and comparisons are exact by squaring. Compile the coefficient source
\[
                    sA\oplus 2tR\oplus hR,\qquad B=4t^2 .
\]
The coarse source is \(sA\oplus tR\oplus hR\) since both \(sA\) and \(hR\) have odd index. Use the same sufficiently large \(Q\), intended lifts, scale \(K\), and disjoint grade intervals as above. Write \(b\) for the physical cost of the lift of a \(t\)-axis, so \(|b/K-t^2|<1/4\).

Here are explicit margins. The floor in \(t\) loses at most \(2s\sqrt{c(U+\delta)}\) in \(ct^2\). Since \(\delta\ge\eta/16\) and \(s\delta\ge64(U+2)\), this gives
\[
 s^2U+2<ct^2<s^2(U+1)-2,\qquad
 s^2W/t^2\ge c/(1+\eta/8)>1+7\eta/4 .
\]
Also \(t\ge s/\sqrt{5/4}-1>512/\eta\). Rounding \(h\) upwards adds less than \(4t\sqrt{1+5\eta/2}+4\) to its square, whence
\[
 (1+5\eta/2)t^2\le h^2<(1+11\eta/4)t^2 .
\]
All these margins absorb the physical error of strictly less than \(1/4\) of a source grade after division by \(K\).

In the coarse source every vector other than zero and the \(t\)-axes has grade at least \(\min(2t^2,h^2,s^2W)\). This proves the claim about the full coarse ball. The \(t\)-axes disappear in the fine source. The intended lift of any \(h\)-axis gives the supplied fine incumbent with cost strictly between \(cb\) and \((1+3\eta)b\). The coarse ball proves the fine lower bound. A fine word involving the first tracks has grade at least \(s^2\mu(A)\). The strict separator for \(ct^2\) therefore shows that the oracle returns YES exactly when \(\mu(A)\le U\). On NO replace \(W\) by \(U+1\). Before the last trial this multiplies \(W\) by more than \(1+\eta/16\), proving the stated cost.

The reduction preserves the difficulty of comparing exact energies. The fine minimum may lie arbitrarily close to the decision boundary on the relative scale. The given coarse ball and fine incumbent already approximate it. A general method for aggregating the zero-carry contribution at the specified cutoff is still missing. On the hard queries constructed here, through the queried cap every carry from an affordable coarse word is either zero or comes from a single anchor rotation: a second independent \(t\)-coordinate would already cost at least \(2t^2\) in source grades. Even a short list of carry labels leaves the zero label to price on the unrestricted first tracks.

For clarity, let \(N_M(C)\) count all graph words through squared energy \(C\), including zero. On every narrow-window query constructed here,
\[
                   N_Q(cb)=N_{Q/2}(cb)-2n .
\]
A coarse word using both the first tracks and the anchor exceeds the cutoff by the grade bound \(s^2W+t^2\). The last auxiliary track also exceeds it. A word wholly in the first tracks is already fine, by odd index and the common intended lift. Exactly the old anchor orbit disappears. Thus on these queries the remaining computation is whether the coarse ball through \(cb\) contains **one additional vector** beyond zero and that known orbit. The full cost of detecting it from the Gram is open.

The exact eight-dimensional replay obtained the doubling bits 0, 0, 0, 1, 1, 1 for the thresholds 1, 2, 4, 8, 6, 5 on a source of squared minimum five. The twelve-dimensional narrow-window replay used the same source and \(\eta=1/8\). At lower bounds four and five, the complete coarse balls through \(9b/8\) each had five points. The fine balls through \(5b/4\) had respectively zero and four nonzero points. Both replays use exact enumeration for the oracle bit. [Doubling replay](../code/experiments/last_bit_equality.gp) · [Narrow-window replay](../code/experiments/last_bit_gap_guard.gp)
