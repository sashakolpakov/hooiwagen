# Exact carry fibers and the number of projected candidates

Alexander Kolpakov

This audit separates the physical cost of a named carry from its continuous Schur lower bound. It checks the packing argument for every rational half-dimensional projection, and records the subsequent independent audit of a native random-graph construction meeting the required minimum bound. The probabilistic construction does not certify an individually supplied multiplier.

## Image, kernel, and physical normalization

Let \(R=\mathbb Z[\zeta_{2n}]\), with dyadic degree \(n\), and use
\(\operatorname{av}(a)=\operatorname{Tr}_{K/\mathbb Q}(a)/n\) and
\(q_0(a)=\operatorname{av}(a\bar a)\).
For integral \(H\in R\) and positive integer \(Q\), set
\[
 L=\Gamma_H(Q)=\{(x,y)\in R^2:y=Hx+Qz,\ z\in R\}.
\]
Its metric is \(q_0(x)+q_0(y)\) and its covolume is \(Q^n\).
Take \(D,P\in K\), not both zero, and put
\[
 E=DH-QP,\qquad
 c=(Ex-Dy)/Q=-Px-Dz,\qquad
 \mathfrak a=PR+DR,\quad S=E\bar E+D\bar D.
\]
The carry image is exactly the fractional ideal \(\mathfrak a\). The kernel is
\[
       L\cap\ker c=\{(Dt,Et):t\in\mathfrak a^{-1}\}.
\]
Indeed its graph coordinates are \((x,z)=(Dt,-Pt)\), so integrality is precisely
\(Dt,Pt\in R\). No coprimality assumption is required.

The orthogonal real lift of a carry is
\[
    v_0(c)=\frac{Q}{S}(\bar E c,-\bar D c).
\]
Its squared energy and the kernel metric are
\[
 q_{\rm proj}(c)=\operatorname{av}(Q^2c\bar c/S),\qquad
 q_{\rm ker}(t)=\operatorname{av}(St\bar t).
\]
These formulas are exact at every embedding. For any integral lift
\((x_c,y_c)\in L\), set
\[
 t_c=(\bar D x_c+\bar E y_c)/S.
\]
Then the exact minimum in that fiber is
\[
 q_{\rm proj}(c)+
       \min_{t\in t_c+\mathfrak a^{-1}}q_{\rm ker}(t).
\]
Changing the integral lift changes \(t_c\) only modulo \(\mathfrak a^{-1}\).
For \(c=0\), a shortest-nonzero search must replace the zero closest vector
by the kernel minimum.

Since \(R\) is self-dual in the coefficient metric, the two covolumes are
\[
 \operatorname{covol}(\ker c)=\frac{\sqrt{N_K(S)}}{N_K(\mathfrak a)},\qquad
 \operatorname{covol}(\operatorname{proj} L)
       =\frac{Q^nN_K(\mathfrak a)}{\sqrt{N_K(S)}}.
\]
Their product is \(Q^n\). The kernel is isometric to \(Q\) times the dual
of the projected lattice: the coordinate dual of
\((\mathfrak a,Q^2/S)\) is \((S/Q^2)\bar{\mathfrak a}^{-1}\);
conjugation identifies the resulting metric with \(q_{\rm ker}/Q^2\).
Replacing \((D,P)\) by \(a(D,P)\), \(a\in K^\times\), replaces
\(\mathfrak a\) by \(a\mathfrak a\) and \(S\) by \(a\bar aS\).
It changes neither physical lattice nor any fiber price after identifying
\(c\) with \(ac\).

For an arbitrary written Gram \(G\) and full-row-rank rational reading
matrix \(C\), the corresponding continuous metric is
\((CG^{-1}C^{\mathsf T})^{-1}\). Raw coefficient norms of the readings
cannot replace this metric. If “rational scalar” is restricted to
\(D,P\in\mathbb Q\), the image ideal is principal; the formulas still apply.

## A centered point count from periodic packing

Let \(\Lambda\) be a full lattice of ordinary dimension \(d\), let \(v_d\)
be the volume of the unit Euclidean ball, and let \(\Delta_d\) be the
supremum density of equal-ball packings in \(\mathbb R^d\). For \(r>0\),
write \(N_\Lambda(r)=|\Lambda\cap\overline B_r|\), including zero. Then
\[
       N_\Lambda(r)\ \ge\
       \frac{v_d(r/2)^d}{\Delta_d\operatorname{covol}(\Lambda)}.       \tag{1}
\]
Choose an integer \(N\) with \(\lambda_1(N\Lambda)>2r\). On
\(\Lambda/N\Lambda\), join distinct classes if their difference has a
representative of length at most \(r\). Its maximum degree is at most
\(N_\Lambda(r)-1\), so a greedy independent set has at least
\(N^d/N_\Lambda(r)\) members. Its periodic lift is \(r\)-separated:
differences within one class lie in \(N\Lambda\), and differences between
classes avoid all short vectors. Balls of radius \(r/2\) around this lift
have density at least the numerator of (1) divided by
\(N_\Lambda(r)\operatorname{covol}(\Lambda)\). The definition of
\(\Delta_d\) proves (1). This is a counting proof, not an algorithm that
constructs or enumerates that independent set.

Now let \(L\) be any lattice and \(U\) a rational \(d\)-dimensional
subspace for which \(\Lambda=\operatorname{proj}_U L\) is a full lattice.
Its dual is \(L^\#\cap U\). If \(\lambda_1(L^\#)\ge a\), packing its dual
balls gives
\[
 \operatorname{covol}(\Lambda^\#)\ge v_d(a/2)^d/\Delta_d.
\]
Together with (1), this proves the simultaneous, all-subspace bound
\[
       N_{\operatorname{proj}_U L}(r)
           \ge \frac{v_d^2(ra/4)^d}{\Delta_d^2}.                    \tag{2}
\]
The two factors of \(\Delta_d\) have different sources: dual packing and
the periodic packing used to lower-bound the centered point count.

## Consequence for a graph with a sufficiently large minimum

For the graph above, \(Q L^\#\) is isometric to \(L\) via the
conjugate swap \((x,y)\mapsto(-\bar y,\bar x)\). Write
\(\mu=\lambda_1(L)^2\). Taking \(d=n\), \(a=\sqrt\mu/Q\), and
\(r=\sqrt{\mu-1}\) in (2) gives, for every rational half-dimensional
projection and \(\mu>1\),
\[
 N_{\operatorname{proj}_U L}(\sqrt{\mu-1})
 \ge
 \left[
  \frac{v_n^{2/n}\sqrt{\mu(\mu-1)}}
       {4Q\,\Delta_n^{2/n}}
 \right]^n.                                                       \tag{3}
\]
The Kabatiansky--Levenshtein bound
\(\Delta_n\le2^{-(0.5990\ldots+o(1))n}\), together with
\(v_n^{2/n}=(2\pi e/n)(1+o(1))\), makes the base in (3) larger than
one whenever \(\mu/(nQ)\ge0.11\), for all sufficiently large \(n\).
For a conservative numerical reading, the exponent \(0.5990\ldots\)
can be replaced by \(0.59\) at large \(n\); the limiting base is then
\((\pi e/2)\,0.11\,2^{1.18}>1.06\).
Thus this hypothesis implies exponentially many distinct projected
points already through the last empty integer grade, uniformly over
all such projections.
[Packing exponent, Cohn--Zhao, equation (1.1)](https://arxiv.org/pdf/1212.5966#page=2)

All these projected points have actual integral lifts, because they
belong to \(\operatorname{proj}_U L\). At grade \(\mu-1\), no nonzero
carry has an affordable integral completion. The residual kernel CVP
accounts for the discrepancy. A row annihilating a minimizing line is
compatible with (3): its winning carry is zero, while the projection
may still contain exponentially many other points passing the real
floor. Neither (2) nor (3) forces an algorithm to list those points.

## Native source check and finite glue labels

The subsequent [native graph proof](NATIVE_GRAPH_HALF_PROJECTIONS.md)
was checked independently by two agents. For dyadic \(n\), set \(Q=n^2\)
and sample \(H\) uniformly with \(H\equiv1+2X\pmod{4R}\). It proves
\[
 \Pr\!\left[\mu\le\frac{nQ}{\pi e}\right]=O(n^{-3/2}).              \tag{4}
\]
The estimates checked in the audit are as follows. Divide the maximal
rational power of two \(d\) from a putative short word, and set \(b=Q/d\).
The reduced first coordinate has \((1-X)\)-valuation \(j<n\).
On every nonempty level, eventually \(b>8\); the exact check probability
is \((4/b)^n2^j\) on the specified congruence lattice and zero otherwise.
For \(b\le Q/32\), the Gaussian bound has base
\(16e/b+16b/Q\le1/2+o(1)\). For \(b>Q/32\), the counting lattice has
covolume \(4^n2^{2j}\) and contains \(8\mathbb Z^{2n}\). Its covering
radius is \(O(\sqrt n)\), whereas the relevant ball radius is
\(\Theta(n^{3/2})\), so the volume enlargement is a constant independent
of \(n\). Summing the resulting \(2^{-j}\) factors yields
\(O(n^{-1/2})(b/Q)^n\) expected reduced words. Only \(b=Q\) is not
exponentially suppressed; every exception there has \(2n\) distinct
signed rotations in the same event, giving (4).
The absolute enlargement constant can be large. This is an asymptotic
probability statement, not an explicit finite-degree failure estimate.

The same packing proof can count distinct glue labels directly. Put
\(S_U=L\cap U\) and \(\Lambda=\operatorname{proj}_U L\). For
\(0<B\le\mu\), form the graph on \(\Lambda/S_U\) whose edges are
differences having a representative of squared norm \(<B\).
If \(N\) labels have such a representative, the graph has degree \(N-1\).
An independent set lifted periodically with period \(S_U\) is
\(\sqrt B\)-separated, including within each class since
\(\lambda_1(S_U)\ge\sqrt\mu\). Thus (2) remains valid for the number
of distinct labels with squared arm cost \(<B\), in place of the
number of projected points.

On event (4)'s complement, take a rational projection of dimension
\(d=n+k\) and cap \(B=\tau\mu\), \(0<\tau\le1\). Using the conservative
packing exponent \(0.598\), the base of that label bound is at least
\[
       (1-o(1))\,\frac{2^{0.196}\sqrt\tau}{1+k/n}.
\]
At \(B=\mu-1\), every fixed \(k/n<2^{0.196}-1\), approximately \(0.1455\),
therefore still gives \(2^{\Omega(n)}\) labels. At the fixed cap
\(B=0.77\mu\), the corresponding fraction is approximately \(0.0051\).
These conclusions require a fixed margin below the displayed thresholds.
The same event works for every rational plane, even one selected from
the full input.

This calculation alone counts joint labels on the enlarged plane,
modulo its own pure lattice. The following extension supplies the
additional bound on how many can collapse to one original label.

## Shared integral coordinates and the original labels

The [extended-projection proof](EXTENDED_NATIVE_GRAPH_PROJECTIONS.md)
establishes a stronger conclusion for some absolute \(\varepsilon>0\).
On the same native minimum event, for every fixed nested rational pair
\(W\subset V\) with \(\dim W=n\), \(\dim V=n+k\), and
\(k\le\varepsilon n\), exponentially many original \(W\)-glue labels
have a jointly integral \(V\)-projection through \(B=0.77\mu\).
The pair can be chosen from the entire input, but the same \(V\) is
used for all labels. This is stronger than the enlarged-plane count
alone and does not assert the numerical fraction \(0.1455\) for the
original-label conclusion.

Write \(T=\operatorname{proj}_V L\) and
\(K=T\cap W^\perp\). In the canonical filtration of \(K\), the
successive orthogonal factors are \(s_iD_i\), with increasing scales
and stable determinant-one lattices \(D_i\). The covering theorem
\(\operatorname{covrad}(D_i)\le C\sqrt{\dim D_i}\) is unconditional:
the former slicing assumption has been resolved.
[Rothvoss, Theorem 3.4](https://epubs.siam.org/doi/10.1137/25M1795546)

At scale \(s=\sqrt{B/k}/(32C)\), discard the factors \(s_i\le s\).
Rounding in their successive quotient lattices costs at most
\(B/1024\) in squared norm and preserves the \(W\)-coordinate.
For a stable rank-\(j\) factor, integrating over its unit-volume
Voronoi cells gives
\[
       \rho_1(D_i)\le 2^{j/2}\exp(\pi C^2j).
\]
Poisson summation bounds every translated Gaussian mass by the centered
one. Summing over successive quotient fibers therefore bounds the
Gaussian mass of the remaining vertical lattice \(K'\) by
\(\exp(O(k))\) at width \(s\). Since \(B/s^2=1024C^2k\), the number
\(N\) of its nonzero vectors of squared norm at most \(B\) is also
\(\exp(O(k))\). The case \(k=0\) needs no vertical construction.

Choose a prime \(p>N+1\) with \(p<2(N+2)\). No affordable nonzero
vector lies in \(pK'\): if it were \(pz\), the \(p\) distinct nonzero
vectors \(z,\ldots,pz\) would contradict the count \(N<p\).
A linear functional modulo \(p\) can consequently avoid all \(N\)
vectors. Its kernel \(K_0\) has index at most \(p=\exp(O(k))\) and no
nonzero vector through \(B\). These choices are used only for the
proof; no efficient construction of the filtration, vector list,
or functional is claimed.

Use \(P=(L\cap W)\oplus K_0\) as the packing period in the residual
projection. The map from residual joint classes modulo \(P\) onto
the original \(W\)-glue has kernel exactly \(K'/K_0\): subtract the
pure \(W\)-vector from a class with zero old label. Thus at most
\(\exp(O(k))\) counted joint classes collapse to any original label.
The residual cap \(1023B/1024\) still has a packing base greater than
one when \(k/n\) is sufficiently small. A sufficiently small fixed
\(\varepsilon>0\) leaves exponentially many original labels after
division, and the discarded factors round all their representatives
back into \(T\) below \(B\).

The filtration, rounding budget, Gaussian product, and quotient kernel
were checked separately from the external covering theorem. The result
does not give affordable full parent words: at \(\mu-1\), only zero
has such a completion. It does not cover label-dependent choices of
extra coordinates or prohibit an implicit optimization of the entire
joint constraint.

Earlier [half-field label counts](ORTHOGONAL_LINE_LABEL_RANK.md) use
different arithmetic hypotheses. The unrestricted joint minimum selector
remains unpriced; no experiments or published-manuscript edits accompany
this audit.
