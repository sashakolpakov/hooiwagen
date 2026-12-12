# Decoding two real Hermitian profiles on a dyadic graph

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), \(K=\mathbb Q R\), \(F=K^+\), and \(\pi=1-\zeta_{2n}\). Write \(q_0\) for squared coefficient length in the power basis. For \(Q=2^a\ge2\) and an integral representative of \(H\in R/QR\), consider the physical graph

\[
 L=\{(x,y)\in R^2:y\equiv Hx\bmod QR\},\qquad
 q(x,y)=q_0(x)+q_0(y).
\]

For a named probe \(e=(u,v)\in L\) and an unknown \(w=(x,y)\in L\), put

\[
 h=h_w=x\bar x+y\bar y,\qquad h_e=u\bar u+v\bar v,\qquad
 d=\bar u x+\bar v y,\qquad s=d+\bar d .
\]

The inputs to the decoder are the two **real-field elements** \(h,s\in R\cap F\), or equivalently \(h_w,h_{w+e}\), since \(s=h_{w+e}-h_w-h_e\). Each can contain \(n/2\) rational coefficients. Their ordinary traces alone supply fewer data.

**Complete native readout.** If \(H\equiv1\bmod 2R\), take the public probe \(e=(1,H)\). For every \(B\le Q^2\), all words with the named profiles and \(q(w)\le B\) can be listed deterministically in \((4n+1)^{16}\operatorname{poly}(n,\beta)\) bit operations, including unsuccessful profile pairs. Here \(\beta\) includes the presentations, cap and supplied profiles. If \(B<Q^2/16\), there are at most two candidates and only coefficient centering is needed after modular reconstruction. The public bound \(Q^2\) contains a shortest word because \((0,Q)\in L\). In particular the decoder applies at the natural \(O(nQ)\) scale on the high-minimum \(Q=n^2\) examples, without being given a winning line or factoring an ideal. [Native high-minimum graphs](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## From a determinant to two possible residues

For every probe in \(L\) the determinant \(u y-v x\) is in \(QR\). The two-dimensional Hermitian determinant identity gives

\[
                h_eh=d\bar d+(u y-v x)\overline{(u y-v x)}.
\]

Consequently \(t=d-\bar d\) satisfies

\[
          t^2\equiv s^2-4h_eh\pmod{(2Q)^2R}.                 \tag{1}
\]

Only its residues modulo \(2QR\) are needed. For each residue returned by the square-root algorithm below, retain \(d_0=(s+t)/2\bmod QR\) if \(s+t\in2R\). This test and the quotient class are independent of the representative of \(t\). Every true word gives one of these classes. Final checks impose the complete original profiles.

Here is the full square-root calculation, including the singular cases. The valuation \(v_\pi\) has \(v_\pi(2)=n\) and residue field \(\mathbb F_2\). Put \(W=n(a+1)\), so \(2QR=\pi^W R\) as ideals. Write \(b=s^2-4h_eh\bmod\pi^{2W}\).

* If \(b=0\bmod\pi^{2W}\), every root is divisible by \(\pi^W\). There is one lower residue and \(2^W\) raw roots modulo \(\pi^{2W}\).
* If \(v_\pi(b)<2W\) is odd, there are no roots. Otherwise write \(v_\pi(b)=2v<2W\), \(D=W-v\), and reduce to a unit equation \(U^2=b/\pi^{2v}\bmod\pi^{2D}\) with \(t=\pi^v U\).
* If \(D\le n\), a solvable equation gives one residue of \(U\bmod\pi^D\) and \(2^W\) raw roots of (1). If \(D>n\), a solvable equation gives exactly two lower \(t\)-residues, related by sign, and \(2^{v+n+1}\) raw roots of (1).

Indeed, two unit roots \(U,V\) satisfy \(v_\pi(U-V)+v_\pi(U+V)\ge2D\). If they differ before digit \(D\le n\), both terms have the same valuation below \(D\), which is impossible. Every lift of an established unit root modulo \(\pi^D\) still squares correctly at precision \(2D\) in this case. If \(D>n\), the difference of \(U+V\) and \(U-V\) is \(2V\) of valuation exactly \(n\). One of the two valuations must exceed \(n\), and the other then equals \(n\). Thus precisely the two classes \(\pm U\bmod\pi^{2D-n}\) square correctly. They stay distinct modulo \(\pi^D\). Counting each \(U\) modulo \(\pi^{2W-v}\), the precision inherited from \(t\), gives the stated raw multiplicities.

To find the classes, initialize the unit residue \(1\bmod\pi\). From a residue modulo \(\pi^j\), try \(U\) and \(U+\pi^j\) as representatives modulo \(\pi^{j+1}\). For \(j<n\), the two squares first differ at digit \(2j\). For \(j>n\) they first differ at digit \(n+j\). Enforce the target square modulo \(\pi^{2j+1}\) or \(\pi^{n+j+1}\), respectively. Higher digits cannot change this test, and at most one child per current residue survives. At \(j=n\) keep both children. For \(D\le n\) stop at depth \(D\). For \(D>n\) continue through depth \(2D-n\). At the last depth test the full square modulo \(\pi^{2D}\), including all intervening digits that no choice could change. This gives the exact residues, including the empty list at insoluble targets, with at most two stored classes at every step. Arithmetic and divisibility in these principal ideal quotients cost polynomially many bits. There are \(O(n\log(2Q))\) digit levels, and ordinary HNF or power-basis multiplication works throughout.

An independent finite check enumerated every ring element modulo \((2Q)^2\), grouped its square by coefficient reduction, and counted the lower residues in each group. For \((n,Q)=(2,2),(2,4),(2,8),(4,2)\), respectively, the complete enumerations found \(24,344,5464,1376\) distinct squares. Every attained square in all four rings had exactly the lower and raw multiplicities above. Each fixture included zero, the singular case \(D\le n\), and the separated case \(D>n\).

## Recovering physical coordinates with nonunit probes

For a retained \(d_0\bmod QR\), solve

\[
       (\bar u+H\bar v)x\equiv d_0\pmod{QR}.                   \tag{2}
\]

Write \(N=na\), set \(j=\min(N,v_\pi(\bar u+H\bar v))\), with \(v_\pi(0)=\infty\), and set \(M=2^{\lfloor(N-j)/n\rfloor}\). If (2) is soluble, it specifies \(x\) modulo \(\pi^{N-j}R\), hence modulo \(MR\). Ordinary linear congruence solving or HNF finds a representative even when the coefficient is a zero divisor or (2) is the zero equation. Use a coefficient-centered \(x_0\bmod M\), with a fixed convention at ties. For a proposed correction \(\delta\in R\), set \(x=x_0+M\delta\), and take the coefficient-centered \(y_0=Hx\bmod Q\). Write \(y=y_0+Q\epsilon\), \(\epsilon\in R\).

For any true pair, centering gives \(M|\delta_i|\le2|x_i|\) and \(Q|\epsilon_i|\le2|y_i|\) for each coefficient. Integrality implies

\[
       M^2\|\delta\|_1+Q^2\|\epsilon\|_1
       \le M^2\|\delta\|_2^2+Q^2\|\epsilon\|_2^2\le4B .
\]

Enumerate all signed unit corrections in the \(2n\) ordinary coordinates of total length at most \(\lfloor4B/M^2\rfloor\). Apply the weighted bound, then verify graph membership, both exact profiles, the original cost, and the desired zero convention. Deduplicate equal words. This gives the bound \(2(4n+1)^{\lfloor4B/M^2\rfloor}\operatorname{poly}(n,\beta)\) on every scalar graph, including nonsymmetric \(H\), arbitrary probes and arbitrary dyadic precision. When \(2\sqrt B<M\) each class gives at most one \(x,y\). The case \(Q=1\) at its homogeneous cap is immediate by testing zero and the signed coefficient axes.

To compute the public value of \(M\), write \(v=Hu+Qz_e\). The coefficient in (2) is congruent to \((1+H\bar H)\bar u\bmod Q\). For \(H=1+2P\),

\[
     (1+H\bar H)/2=1+P+\bar P+2P\bar P
                         \equiv1\bmod\pi .
\]

Hence for \(e=(1,H)\) one has \(M=Q/2\), also at \(Q=2\). This proves the complete native readout. A nonunit probe with \(v_\pi(u)=O(n)\) likewise has \(Q/M=O(1)\), uniformly in \(Q\). On the native \(Q=n^2\) high-minimum event, every nonzero graph word through \(2nQ\) has \(v_\pi(u)<10n\), allowing *any* such actual short probe simultaneously. For all sufficiently large \(n\), \(2\sqrt{2nQ}<Q/2^{11}\), giving at most two candidates for each named pair on that family. [Simultaneous coordinate-content bound](LOCAL_HERMITIAN_PROFILE_PROJECTIVE_RESIDUES.md#one-input-event-controls-every-minimum)

## Pricing a joint family of readings

One immediate application needs a numerical bound on \(Q\) or on the proposed family. For \(Q\le n^A\) with fixed \(A\), take the centered representative of \(H\) and the public probe. Every pair \((h_w,s_w)\) through \(B\le Q^2\) lies in a coefficient ball of polynomial radius. Indeed convolution and Cauchy–Schwarz give

\[
        \|h_w\|_2\le\sqrt n\,B,\qquad
        \|s_w\|_2\le2\sqrt{n\,q(e)\,B},\qquad q(e)\le1+nQ^2/4.
\]

Intersect any written rational affine \(k\)-plane of **joint** readings with \((R\cap F)^2\) by HNF, then enumerate its integral points in this ball. Its nonzero integral differences have coefficient length at least one. In an LLL basis the Gram–Schmidt lengths are at least \(2^{-(k-1)/2}\), by the first-vector bound and successive LLL inequalities. Thus ordinary affine enumeration costs \(2^{O(k^2)}n^{O_A(k)}\operatorname{poly}(\beta)\), including infeasible slices and planes of large written height. Decode each pair with the preceding polynomial algorithm. A plane may be computed from the readings of several supplied guesses on different field lines. If a plane contains the reading of a global minimum, taking the least verified word returns a global minimum. For several planes charge their number explicitly. For \(k=O(\log n)\) and a quasipolynomial number of planes this is a quasipolynomial search even at growing minimum-to-determinant ratio.

The two-register decoder prices realization on the full scalar graph. A source of planes or other priced readings that cover a minimum on *arbitrary* inputs remains open. Earlier work prices Hermitian profiles on a supplied field line and exhibits many projective branches compatible with a single scalar profile at all places. [Affine profile search on a saturated line](AFFINE_HERMITIAN_PROFILE_SEARCH.md) · [Local realizability of a scalar profile](LOCAL_HERMITIAN_PROFILE_PROJECTIVE_RESIDUES.md)
