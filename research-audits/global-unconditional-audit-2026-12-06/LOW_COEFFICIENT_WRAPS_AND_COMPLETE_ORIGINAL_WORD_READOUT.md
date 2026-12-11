# Low coefficient wraps and complete original-word readout

Alexander Kolpakov — Advent 2026

Corollary, 11 December 2026.

This is a conditional original-word reader for the source-computable spectral event in the cofactor-wrap addendum. It does not supply a lower bound on that event's probability. The frozen addendum remains unchanged.

## 1. A finite reader from an actual captured graph

Use the actual compiler map \(F:V\longrightarrow I\), the original metric on \(I\), and
\[
 \Gamma_a=\{(x,y):x\in V,\ y-ax\in R\}.
\]
Write \(q=N\mathfrak A\), \(V=\mathfrak A^{-1}\), and \(Q=q^{1/n}\).
Use the actual metric \(q_0(x)+\rho q_0(y)\), with
\(\rho=U/B\), and its complete prefix through squared cutoff \(2U\).
The required exact gate is
\[
                       q^2(4UB)^n<1.
\]
It makes this prefix proper, since its squared normalized determinant is
\(\sqrt\rho/Q>2U\).
Suppose the fixed rational caps and strict tests of the addendum hold:
\[
 u_0\le q_0(x)\le U,\quad q_0(y)\le B,\quad
 l_a^2u_0>B,\quad (h_a r_x+r_y)^2<L\le\mu(I/\bar I,q_0).
 \tag{1}
\]
Choose \(r_x,r_y>0\). The certified interval bounds satisfy
\(0\le l_a\le\min|a_\sigma|\), \(h_a\ge\max|a_\sigma|\),
\(r_x^2\ge U\), \(r_y^2\ge B\).
The interval bounds and strict numerical tests are fixed or deterministically checked before declaring that a sampled multiplier passes. The lower-bound hypothesis \(L\le\mu(W_0)\) is assumed true for the mathematical implication; if obtained from a probabilistic complete list, its separate confidence event is charged as in Section 2.

If the proper canonical prefix captures \((x,\operatorname{center}(ax))\), it is a graph \(K(1,T)\). The addendum proves
\[
 w=(a-T)x\in R,\qquad 0<q_0(w)<L.
 \tag{2}
\]
In particular \(a-T\ne0\). The following reader therefore contains every such protected original word:

1. Reject a zero or vertical prefix, and reject \(a=T\).
2. Enumerate all nonzero coefficient words \(w\in R\) with \(q_0(w)<L\).
3. Compute \(x_w=w/(a-T)\) by exact field arithmetic and transport \(z_w=Fx_w\).
4. Check actual membership \(x_w\in V\), nonzeroness and original norms. If desired also check the original incumbent cutoff, \(q_0(x_w)\le U\), \(Tx_w=\operatorname{center}(a x_w)\), and \(q_0(Tx_w)\le B\).
5. Retain verified words, and choose the least original norm over the complete resulting list.

Every true captured first passes all these checks. Every retained word is a genuine original word; no minimum claim is made for an arbitrary false branch. If a true first occurs in the list, its least original norm is exactly the original minimum, because no verified original word can have smaller norm.

Put \(K_L=\lceil L\rceil-1\). Since the coefficient squared norm is integral, the enumerated set is exactly \(0<q_0(w)\le K_L\). An integer coefficient vector of squared norm at most \(K_L\) has coefficient \(\ell^1\)-norm at most \(K_L\), so at most \((2n+1)^{O(K_L)}\) signed-unit-step encodings suffice. Deduplication and exact checks are paid. Thus numerical \(L=O(\log n)\) gives strict quasipolynomial enumeration.

Every division and original membership check has polynomial written-bit cost. A nonzero but small field element \(a-T\) causes no numerical search: exact inversion has determinant-bounded binary height. False branches obey the same degree, output-count and bit bounds.

## 2. The closed-unit case needs one division

The developed closed unit-ball listing on the known integral selfdual ideal
\(W_0=I/\bar I\) is always sound and complete with declared probability at least \(1-\delta_L\), including its advice-acquisition budget. If it finds no nonzero word, then \(\mu(W_0)\ge2\) follows on that completeness event. Emptiness by itself is not a deterministic certificate. Acquire the list once for a fixed \(W_0\) and charge \(\delta_L\) once in the final failure probability, while reusing its result over all subsequent phases and tests. If the source changes, sum the allocated budgets over the bounded sequence of acquisitions. A supplied deterministic lower-bound certificate is an alternative. This is the already developed unit-list operation, not a free arbitrary-grade oracle.

Take \(L=2\) in (1). Equation (2) then has \(q_0(w)=1\). In the dyadic coefficient basis, these are exactly the signed power-basis roots. Consequently
\[
                    z_*=\frac{F}{a-T}
 \tag{3}
\]
is a root rotation of the captured original first. On a genuine hit it is therefore an original first itself. Its full \(2n\)-root orbit gives all rotations of that captured first.

On a false branch, compute (3) only if the denominator is nonzero, and verify original membership and norm as above. Such checks certify a valid original word, not its optimality. The least verified output is proved shortest only on the event that the complete reader includes a genuine first.

This conclusion requires both the true lower bound \(L=2\), with the confidence allowance just specified when necessary, and the actual sampled spectral event with its small centered tag. It is not inferred from an empty list alone.

## 3. Filtering the spectral test before the prefix

For a fixed acquired lower bound and fixed precision, the event that (1)'s strict spectral inequalities pass depends only on the sampled multiplier \(a\) and deterministic interval tests. It does not require computing \(T\) or knowing a shortest word. Its mathematical consequences below are conditional on the acquired lower bound being correct; the passing flag does not verify that confidence event.

Suppose the actual one-output law has tag-tail failure at most \(\beta\) for each fixed original first, and let \(p_{\rm test}\) be its exact passing-test probability. Then
\[
 \Pr[\text{reader contains that first}]
          \ge p_{\rm test}-\beta
 \tag{4}
\]
in the ideal law conditional on a correct lower bound. Canonical readout failure and total-variation circuit errors are subtracted at their declared global budgets. A probabilistically acquired lower bound contributes its separate \(\delta_L\) allowance once to the final overall failure probability, not once per reuse. If a lower confidence bound supplies \(p_{\rm test}\ge\beta+p_0\), with rational \(p_0>0\), implementation budgets summing to at most \(p_0/4\) leave a hit probability at least \(3p_0/4\), apart from that confidence statement's failure allowance.

Calibration or coherent amplification of this particular flag uses only the actual Fourier sampler and the bounded deterministic spectral test. The canonical prefix and division reader can run afterward. Conditional on the ideal passing flag, the fixed-first hit probability is at least \(1-\beta/p_{\rm test}\). The calibrated-filter proof prices this operation, including the numerical rate and bounded amplification clocks.

Independent repetition \(O(p_0^{-1}\log(1/\delta))\), with all errors charged, gives a verified-word portfolio containing an original first with the stated confidence. No trial recognizes that it captured an unknown first.

## 4. The required multiplier scale remains a hypothesis

The spectral test itself entails the necessary band
\[
 \sqrt{B/u_0}<l_a\le h_a
                     <\frac{\sqrt L-\sqrt B}{\sqrt U}.
 \tag{5}
\]
In particular it requires
\[
                    B(1+\sqrt{U/u_0})^2<L.
 \tag{6}
\]
When \(U\) is of order \(n/Q^2\), \(u_0\) is of order \(Q^{-2}\), \(B\) is of order \(1/n\), and \(L\) is a constant, this band places both the lower and upper embedding magnitudes of \(a\) at order \(Q/\sqrt n\). On a hit, (2) indeed exhibits \(a-T\) as a coefficient-root multiple of the inverse first when \(L=2\).

This is an actual inverse-word approximation requirement on the sampled multiplier, not a proof that such multipliers occur with favorable probability. Equations (4)-(6) separate the paid finite reader from that unresolved rate.

The operative cofactor addendum is frozen at CANONICAL_UNITARY_LOWER_BOUNDS_FOR_COFACTOR_WRAPS.md, SHA256 390842218db3d60967c78e6bb98de037fd8adbb648f95d8fe96931bea40fd9a7. Its full text was independently read. The calibrated-filter v2 is d0d4bea3162327d90c74faed99bc89d2d8662cbedcc44fed7832afeb79f62e79. No mathematical programs, numerical experiments, tests, builds or repository edits were used.
