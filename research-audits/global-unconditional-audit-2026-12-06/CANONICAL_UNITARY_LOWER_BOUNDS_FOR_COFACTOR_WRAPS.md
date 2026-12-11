# A canonical unitary lower bound for cofactor wraps

Analytical addendum · 11 December 2026

This supplies an input-derived lower bound for the unknown cofactor ideal in the exact wrap criterion. It also gives a sufficient test on a sampled multiplier, with no named first. The probability of that test under a Fourier law remains a separately measured or proved quantity.

## 1. A lower bound independent of the unknown word

Let \(R=\mathbb Z[\zeta_{2n}]\), with dyadic \(n\ge2\), and let \(I\) be any invertible fractional ideal of \(R\), with any original positive weight \(\alpha\). Define the known canonical unitary ideal
\[
                         W_0=I\bar I^{-1}.
 \tag{1}
\]
For any nonzero \(z\in I\), its integral cofactor ideal is
\(\mathfrak C_z=(z)I^{-1}\). Then
\[
                         \mu(\mathfrak C_z,q_0)
                              \ge \mu(W_0,q_0).
 \tag{2}
\]
Indeed, if \(0\ne w\in\mathfrak C_z\), then \(w/z\in I^{-1}\), so
\[
                    \gamma=w\bar z/z\in\bar I I^{-1}
                                             =\bar W_0.
 \tag{3}
\]
At every embedding \(|\gamma_\sigma|=|w_\sigma|\). Hence
\(q_0(\gamma)=q_0(w)\), and conjugation identifies the two coefficient minima of \(W_0\) and \(\bar W_0\). This proves (2). Neither shortestness of \(z\), a cofactor norm estimate, a class-group assertion nor any bound on the original weight was used.

In an acquired compiler presentation
\[
 \mathfrak A=(F)I^{-1},\quad V=\mathfrak A^{-1},\quad
 W=\bar{\mathfrak A}\mathfrak A^{-1},
\]
one has
\[
                    W=(\bar F/F)W_0.
 \tag{4}
\]
The multiplier \(\bar F/F\) has absolute value one at every embedding, so the known quantity \(\mu(W_0,q_0)\) is exactly \(\mu(W,q_0)\), independently of the compiler. A certified lower bound may therefore be acquired once and reused.

The ideal \(W_0\) is integral selfdual in the normalized trace metric. Its squared norms are integers. The developed [closed radius-one decoder](../../manuscript/advent-2026-working/CLOSED_RADIUS_ONE_LIST_DECODING.md) returns an always-sound list that is complete with any prescribed confidence \(1-\delta_L\), including its advice-acquisition budget. If that list contains no nonzero word, then on its declared completeness event it certifies
\[
                              \mu(W_0,q_0)\ge2.
 \tag{5}
\]
Emptiness alone is not a deterministic completeness certificate. Allocate \(\delta_L\) to the possibility of an omitted unit word. For a fixed source \(W_0\), acquire this list once and reuse the same confidence event across all compiler outputs and multiplier tests; do not incur a new failure charge merely for reuse. If the source itself changes, allocate a total lower-bound failure budget across its bounded sequence of new acquisitions. A supplied deterministic lower bound can be used instead.

A complete empty ball through an integer grade \(j\) similarly certifies \(j+1\) on its completeness event, but both the cost and confidence of that listing must be independently paid. All subsequent conditional implications in this note assume the stated lower bound is true; an implementation using a probabilistic list adds its \(\delta_L\) allowance to the final failure budget. This note assumes no arbitrary-grade theta or shortest-vector oracle. If no stronger certificate is available, the elementary bound \(\mu(W_0,q_0)\ge1\) remains valid.

## 2. The wrap criterion for arbitrary multiplier shifts

Let \(\mathfrak A\) be integral and put \(V=\mathfrak A^{-1}\), \(D=N\mathfrak A\), \(Q=D^{1/n}\). For any written \(a\in K\), form the actual rank-two module
\[
 \Gamma_a=\{(x,y):x\in V,\ y-ax\in R\}.
 \tag{6}
\]
It is the triangular image of \(V\oplus R\); its ordinary covolume is \(D^{-1}\). Its second projection is \(R+aV\), not necessarily \(V\). In particular there is no unsupported integrality assumption on \(a\).

For a protected nonzero \(x\in V\), set
\[
 y=\operatorname{center}(ax),\quad
 w=ax-y\in R,\quad \mathfrak C_x=(x)\mathfrak A .
 \tag{7}
\]
If a proper canonical prefix contains this pair, its graph multiplier is \(T=y/x\). Exact projection gives
\[
 C=V\cap(T-a)^{-1}R,\qquad
                     C=V\ \Longleftrightarrow\
                                   w\in\mathfrak C_x.
 \tag{8}
\]
The inverse notation in (8) means the preimage under multiplication; when \(T=a\), that condition is vacuous and \(C=V\). The equivalence follows directly from
\((T-a)V\subset R\Longleftrightarrow T-a\in\mathfrak A\)
and \(T-a=-w/x\). It does not require \(a\in R\).

For an integral residue multiplier \(a=c\), (6) equals the earlier module
\(\{(x,y)\in V^2:y-cx\in R\}\). Its second-coordinate membership follows automatically from the congruence. For the single-output interface \(a=\overline{d-\gamma}\in\bar V\), the same proof applies to (6) and (8); the second projection must be kept as \(R+aV\).

## 3. A test using only the source, multiplier and cap

Use the compiler relation \(\mathfrak A=(F)I^{-1}\) from Section 1. Thus, for \(z=Fx\in I\), one has \(\mathfrak C_x=(z)I^{-1}\), and (2) applies with the same known \(W_0\).

Suppose a rational number \(L>0\) has been certified to satisfy
\[
                            L\le\mu(W_0,q_0).
 \tag{9}
\]
Let the actual protected word and tag obey the stated cap
\[
                u_0\le q_0(x)\le U,\qquad q_0(y)\le B .
 \tag{10}
\]
Here any explicit rational \(0<u_0\le Q^{-2}\) is valid, because
\((x)\mathfrak A\) is integral and AM–GM gives \(q_0(x)\ge Q^{-2}\).
Choose rational \(r_x,r_y>0\) with \(r_x^2\ge U\), \(r_y^2\ge B\).
Certify rational embedding bounds
\[
           0\le l_a\le\min_\sigma|a_\sigma|,
            \qquad \max_\sigma|a_\sigma|\le h_a .
 \tag{11}
\]
If the strict rational inequalities
\[
                 l_a^2u_0>B,\qquad
                       (h_a r_x+r_y)^2<L
 \tag{12}
\]
hold, then every actual captured pair satisfying (10) gives a proper \(C\) in (8).

The first inequality excludes \(w=0\): otherwise \(y=ax\) would have squared norm at least \(l_a^2u_0>B\). The triangle inequality and the second inequality give
\[
                     0<q_0(w)
                       \le(h_a\sqrt U+\sqrt B)^2<L.
 \tag{13}
\]
By (2), \(w\) cannot belong to the unknown \(\mathfrak C_x\). Equation (8) proves properness. All original ties satisfying the same cap obey the same implication.

The algebraic embedding bounds in (11) can be certified by real-root isolation and rational intervals, in polynomial written bit cost. An implementation chooses and pays a finite precision in advance, accepting only intervals that prove (12); undecided cases are rejected. A trial is not allowed to refine forever toward equality. The sufficient test itself involves no shortest-word coordinates.

With \(a=c\in R\), a simpler upper estimate uses any rational upper bound for the operator norm of the explicit multiplication matrix of \(c\). The sharper local embedding bounds are not obligatory.

## 4. What its Fourier use would require

Suppose a phase distribution has a pointwise protected-word tag-tail failure at most \(\beta\), and a written balanced paired gate makes every cap pair lie in a proper native-rank-one prefix. Let \(p_{\rm test}\) be the probability that the sampled multiplier passes (12), with all cap quantities and interval budgets fixed beforehand. Then, for each fixed original first, the joint probability of a passing test and an actual proper retained pair is at least
\[
                           p_{\rm test}-\beta
 \tag{14}
\]
before circuit and recognized-readout errors. This is a union bound; it makes no independence assumption. The test is evaluated before any unknown first is supplied, and its probability can be estimated from actual samples.

A useful lower confidence bound on \(p_{\rm test}\) must be paid at its numerical scale, including multiple tested phases and false trials. The present note proves no all-input lower bound on this probability. In particular, conditioning on the test does not erase the \(\beta\) loss for free.

The stronger form of (2) could also support a future distributional argument that directly bounds \(q_0(w)\) without using the spectral triangle estimate (12). That would still need a paid nonzero-wrap event and a joint original-cap guarantee.

## 5. Provenance

The original intrinsic criterion for integral multipliers was frozen in [Finite source phase banks and the cofactor wrap test](FINITE_SOURCE_PHASE_BANKS_AND_THE_COFACTOR_WRAP_TEST.md), SHA-256 069904daf9fb996114b8a9e4afa0bbba09254c0311c62d6781ac760bf146485f. The parent suggested its single-output extension. This addendum leaves that frozen source unchanged and proves the extension directly.

The known unitary lower bound (2) and the source-computable sufficient inequalities (12) are the additions here. The measured \(p-\beta\) calibration principle is being developed separately by the reviewer agent; it is not claimed as a new independent optimizer in this note.

All work was analytical and read-only apart from this private file. No mathematical programs, experiments, tests, builds, repository edits or Git changes were used.
