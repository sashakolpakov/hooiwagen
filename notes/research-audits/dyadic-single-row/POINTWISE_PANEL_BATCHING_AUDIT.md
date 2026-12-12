# Pointwise certificates and global panel pricing

Alexander Kolpakov

An inexpensive certificate for a supplied label need not yield an inexpensive rule for selecting a label. This audit verifies the pointwise carry certificate and proves a gap for fixed convex averages of output panels, even when their combined span is full. The last section states the finite minimax consequence. None of these results excludes arbitrary joint optimization.

Write
\[
 \Gamma=\{(x,y)\in\mathbb Z^{2n}:y-Hx\in Q\mathbb Z^n\},\qquad
 \mu=\min_{\Gamma\setminus\{0\}}(\|x\|^2+\|y\|^2).
\]
The application has dyadic \(n\), \(Q=n^2\), and the negacyclic multiplier \(H\equiv1+2X\pmod4\). With probability \(1-O(n^{-3/2})\),
\[
                         \mu>nQ/(\pi e). \tag{1}
\]
Every conclusion conditional on (1) holds simultaneously for all the indicated panels and banks on that input. Their choice may depend on the entire multiplier. This distributional statement is not an individual minimum certificate. [Native minimum theorem](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## Pointwise certification and fixed-panel cost

Let \(r\) be a named input's centered output residue. Change signs so \(r\ge0\), and split every binary digit mask into groups \(G\) with \(u_G^Tr\le Q/2\), where \(u_G=1_G\). For a group in digit \(j\), put \(\lambda_G=2^j/(u_G^Tr)\), omitting empty groups. Weighted Cauchy gives
\[
 (u_G^Tz)^2\le(u_G^Tr)\sum_{i:r_i>0}(u_G)_i z_i^2/r_i.
\]
Consequently \(A_r=\sum_G\lambda_Gu_Gu_G^T\) satisfies \(0\preceq A_r\preceq I\) and \(A_rr=r\), including overlapping digit masks. Every integral modular row reading has absolute value at least \(u_G^Tr\); their span therefore certifies exactly \(\|r\|^2\). The same argument works for real outputs with those integral row readings. At cap \(O(nQ)\), retaining only enough coordinates to cross the threshold requires rank \(O(\log n)\) when \(Q=n^2\). The construction already knows the input label. [Full construction and syndrome algorithm](POINTWISE_CARRY_PROJECTION_CERTIFICATES.md)

For a fixed rank-\(k\) panel, HNF normalization gives an integral matrix \(V\) with \(V\mathbb Z^n=\mathbb Z^k\). The native \(H\) is invertible modulo \(Q\), so \(|\operatorname{im}(VH\bmod Q)|=Q^k\). Thus the algorithm's actual cost here is \(Q^k(n+2^{O(k)})\operatorname{poly}(\text{bits})\), including its nonzero-input flag.

For comparison, any rational rank-\(k\) row matrix \(A\), with \(I=A\mathbb Z^n\), defines an integral relaxation
\[
 M_A=\{(x,y):A(y-Hx)\in QI\},\qquad
 [\mathbb Z^{2n}:M_A]=Q^k.
\]
Surjectivity of the defect map follows from the \(y\) variable. Minkowski gives \(\mu(M_A)\le2nQ^{k/n}\), but that witness might have \(x=0\). To respect the actual flag, use
\[
 K_A=\{x:AHx\in QI\},\quad [\mathbb Z^n:K_A]\le Q^k.
\]
It contains a nonzero \(x\) with \(\|x\|^2\le nQ^{2k/n}\), whose projected output can be zero. This is \(o(\mu)\) under (1) for \(k\le(1/2-\delta)n\). Requiring two nonzero integral relaxed arms still allows \((x,x)\), using \(\ker(A(I-H)\bmod QI)\), at cost at most \(2nQ^{2k/n}\). These bounds alone do not show that exact repricing of a selected input misses all true minima.

## Convex mixtures of arbitrarily many panels

For a rational subspace \(U\) with orthogonal projector \(P_U\), define
\[
 b_U(x)=\min_{z\in\mathbb Z^n}\|P_U(Hx+Qz)\|^2.
\]
Take any finite bank and fixed weights \(p_j\ge0\), \(\sum_jp_j=1\). Put
\[
 F_p(x)=\|x\|^2+\sum_jp_jb_{U_j}(x),\quad
 A=\sum_jp_jP_{U_j},\quad k=\operatorname{tr}A=\sum_jp_j\dim U_j.
\]
For every common actual integral graph lift \((x,y)\),
\[
 F_p(x)\le\|x\|^2+y^TAy\le\|x\|^2+y^TMy,
 \qquad M=A+I/n. \tag{2}
\]
Here \(M\succeq I/n\), \(\det M\le((k+1)/n)^n\), and the weighted graph covolume is \(Q^n\sqrt{\det M}\). Mean rank, rather than the dimension of the bank's combined span, controls this determinant.

Set \(B_0=0.77nQ/(\pi e)<\min(\mu,nQ)\). Averaging counts over translates of the open weighted ball of radius \(\sqrt{B_0}/2\) gives one translate containing at least
\[
 T_0=\frac{v_{2n}(B_0/4)^n}{Q^n\sqrt{\det M}},
 \qquad v_{2n}=\pi^n/n!. \tag{3}
\]
Subtract one of its points. All differences, including pairwise differences of the resulting vectors, have weighted squared norm below \(B_0\). Their original labels \(x\bmod Q\) are distinct: equality would make both coordinates of a nonzero difference divisible by \(Q\), costing at least \(Q^2/n=nQ>B_0\).

There are therefore at least \(T_0-1\) distinct **nonzero** labels with \(F_p(x)<B_0\), each witnessed by one common integral graph lift in (2). Their true physical completion costs at least \(\mu\). The subtraction of one is necessary because the construction includes zero. Stirling gives
\[
 T_0\ge\frac{1+o(1)}{\sqrt{2\pi n}}
       \left[\frac{0.77}{4}\sqrt{\frac n{k+1}}\right]^n. \tag{4}
\]
For \(k=O(\log n)\), this leaves \(\exp(\Omega(n\log n))\) false labels. The count is exponential whenever the bracket exceeds one by a fixed margin, including \(k=o(n)\); no positive-count conclusion is asserted otherwise.

Minkowski also directly supplies a nonzero common lift of weighted squared length at most
\[
 4v_{2n}^{-1/n}Q\sqrt{\frac{k+1}{n}}
 =\left(\frac4{\pi e}+o(1)\right)nQ\sqrt{\frac{k+1}{n}}. \tag{5}
\]
For large \(n\) and \(k\le n\), this is below \(nQ\). Thus the lift has a nonzero input residue: a nonzero lift with \(x\in Q\mathbb Z^n\) costs at least \(nQ\) in this metric. On (1),
\[
 \frac{\min_{x\ne0}F_p(x)}{\mu}
       \le(4+o(1))\sqrt{\frac{k+1}{n}}. \tag{6}
\]
The input can be centered modulo \(Q\), reducing its cost and preserving every \(b_U\).

The bank size and combined span are unrestricted. Fixed weights chosen from the entire input are allowed. Label-dependent weights, maxima of tests, and unnormalized joint enforcement with total trace of order \(n\) are outside this conclusion. In particular, summing all coordinate prices without normalization is the exact output objective.

## The finite minimax gap

Let \(\mathcal X=(\mathbb Z/Q\mathbb Z)^n\setminus\{0\}\), with input cost \(a(x)=\|\operatorname{cent}(x)\|^2\), and put \(f_U(x)=a(x)+b_U(x)\). A collision among \((n+1)^{2n}>Q^n\) integer pairs in \(\{0,\ldots,n\}^{2n}\) gives \(\mu\le B=2nQ<Q^2\) for \(n>2\). Zero input residue therefore contains no shortest nonzero word.

Let \(\mathcal U\) be the finite set of spans of at most \(K=C\log n\) ternary masks, for a sufficiently large absolute \(C\). The threshold certificate implies \(\max_U f_U(x)=a(x)+\|\operatorname{cent}(Hx)\|^2\) whenever that physical cost is at most \(B\), and \(\max_Uf_U(x)>B\) otherwise. Hence
\[
                  \min_{x\in\mathcal X}\max_{U\in\mathcal U}f_U(x)=\mu. \tag{7}
\]
The LP that replaces a common input by a distribution and imposes each panel constraint in expectation has value
\[
 \min_{\pi\in\Delta(\mathcal X)}\max_U\mathbb E_\pi f_U(x)
 =\max_{p\in\Delta(\mathcal U)}\min_x\mathbb E_p f_U(x)
 \le(4+o(1))\sqrt{\frac{K+1}{n}}\,\mu. \tag{8}
\]
The equality is finite LP duality; the inequality is (6). Thus even free exact separation cannot make this expectation LP tight. It admits one distribution satisfying all the low expected panel costs simultaneously, although every label has true cost at least \(\mu\).

This does not exclude every convex formulation. Keeping conditional epigraph constraints separately for every named label is exact, but has \(Q^n-1\) label indices. For a supplied list of \(s\) labels, stacking their pointwise certificates gives a concrete rank-at-most-\(sK\) panel, charged by its actual syndrome image. No uniform bound on the necessary list or jointly active rank follows.

## Exact repricing and measured unsuccessful work

The complementary balanced-arm argument sets \(B=1.8nQ/(\pi e)\). For all sufficiently large \(n\), \(\mu\le B\) for every multiplier. Except with exponentially small probability, every nonzero graph word through \(B\) spends more than \(B/20\) in each arm. Its valuation proof has exponential bases at most \(0.9+o(1)\) at the smaller moduli and \(3.6/\sqrt{20}+o(1)<1\) at the larger moduli. [Balanced arms and physical decoys](PHYSICAL_OUTPUT_PROJECTION_DECOYS.md)

On that event, whenever a panel or convex-bank optimum has value below \(B/20\), **every** minimizing input has squared input cost below \(B/20\). Its exact centered output completion therefore costs more than \(B\), so it cannot be a true minimum. This is independent of tie choices. Equations (5)--(6) establish this for every convex bank of mean rank \(o(n)\), simultaneously, even if a new bank is chosen adaptively from the full input after each failure. Such repeated calls alone cannot produce a winner by returning and repricing only their global minimizing inputs.

The cited proof also gives \(Q^{(n-k)/2}\exp(-O(n))-1\) distinct input labels of relaxed cost at most \(B/40\) for every fixed rank-\(k\) panel. Hence for \(k\le(1-\delta)n\), enumerating inputs in relaxed-score order reaches exponentially many losing labels before any true winning input. This counts **input labels**, not syndrome states. Many labels may collapse to one DP state. Returning the least-input predecessor of every syndrome is a different menu; this count alone does not prove that the entire menu misses every minimum. Likewise it does not cover extracting new vectors by further arithmetic on returned inputs.

## Supplied families are a different operation

Restricting the input to a supplied affine residue family with \(k\) ordinary generators preserves the original joint graph objective. The prefix-hull and sparse-correction algorithm prices this operation, including all fine congruences, without enumerating every fine label. It returns one least nonzero word; it need not list every tie. [Exact optimization of a supplied family](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)

In particular, for \(Q=n^2\), \(B=2n^3\), and a family supplied modulo \(q\mid Q\), put \(d_0=Q/q\). Direct coarse-tuple and correction enumeration costs
\[
 q^k(4n+1)^{\lfloor8d_0^2/n\rfloor}\operatorname{poly}(\text{bits}).
\]
Thus \(k=O(\log n)\) and \(d_0^2=O(n\log n)\) permit quasipolynomial joint optimization. Every correction is charged, and it disappears when \(q>2\sqrt B\). The family theorem does not select a family containing a minimum from the full multiplier. Nor do the projection obstructions above rule out such a selection rule.

## Verification and scope

The weighted-Cauchy, index, determinant, subtraction, label-injectivity, and finite-game arguments were checked independently. No numerical trials are used. These results quantify unsuccessful work for specified global projection and averaging rules. They do not prove a lower bound for arbitrary exact SVP algorithms, and the unrestricted target remains open.
