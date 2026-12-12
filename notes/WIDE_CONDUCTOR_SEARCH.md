# Wide conductor search with bounded direction lists

This gives a deterministic exact search with an explicit INCONCLUSIVE
outcome. A hereditary interpolation condition gives total running time
\(n^{O_r(\log^* n)}\operatorname{poly}(S_{\rm in})\), where
\(S_{\rm in}\) denotes input bit length. The condition is not proved
for every input.

## Input and recursive problem

Write
\[
 R_n=\mathbb Z[\zeta],\qquad \zeta^n=-1,\qquad K_n=\mathbb Q(\zeta),
 \qquad n=2^a.
\]
The input is an actual module \(L\subseteq R_n^A\), given by an integer
basis, of field rank \(k\). Use the standard power-coefficient energy
\[
 q(x)=\sum_{\ell=1}^A\|x_\ell\|_{\rm coeff}^2.
\]
Modules need not be free over \(R_n\). The
[coefficient reduction](COEFFICIENT_REDUCTION.md) converts arbitrary
integral invariant metrics to this model while preserving exact
minimizers and fixed field rank.

A recursive problem additionally permits a finite list of excluded
rational \(K_n\)-lines \(E_1,\ldots,E_s\), and an optional homomorphism
\[
 f:L\longrightarrow\mathbb F_2,\qquad f(\zeta x)=f(x).
\]
At threshold \(B\in\mathbb Z_{\ge0}\), seek
\[
 0\ne x\in L,\qquad q(x)\le B,\qquad
 x\notin\bigcup_\nu E_\nu,\qquad f(x)=1
 \quad\text{if a parity is supplied}.                         \tag{1}
\]
A zero parity, or an exclusion containing the entire input span, makes
the problem empty. Zero vectors are excluded even when the list is empty.
All returned witnesses are checked in the actual
input lattice. More generally, the same argument permits excluded
field-linear subspaces.

## The exclusion oracle

Let \(P\subseteq R_m^2\) be an actual rank-two module. To list its
nonvertical directions containing a vector of energy at most \(T\), call
the same homogeneous search with the vertical line \(K_m(0,1)\)
excluded. After a witness \(y\), exclude its entire line \(K_my\) in
the next call.

With cap \(c\), at most \(c+1\) conclusive calls produce a complete list of
at most \(c\) directions, certified by a final NO, or \(c+1\) distinct
directions, certifying OVERFLOW. An INCONCLUSIVE call does not certify
that a list is complete.

This enlarged problem is closed under the main restrictions below.
Indeed a candidate lower-field line \(V\) meets any excluded
upper-field-linear subspace \(E_\nu\) in either \(0\) or \(V\).
Discard \(V\subseteq E_\nu\); otherwise every nonzero point of \(V\)
automatically avoids that exclusion. Thus no higher-rank exclusion
search is hidden in a main child. Marginal projections simply forget
the parent's exclusions and parity.

At field degree at most two the integer dimension is at most four
after the first edge; for an initial fixed-rank leaf it is still fixed.
Restrict rational defining linear forms for the excluded subspaces to
the integer lattice coordinates, and include the coordinate hyperplanes
to discard the origin. Enumerate **all faces**, including
zero signs, of their hyperplane arrangement. There are polynomially
many faces in fixed dimension. On a face, clear denominators: a strict
positive integer linear form is at least one, and similarly for a
negative form. Discard faces lying in an exclusion. Substitute the
eligible integer parity coset, if present, and solve bounded convex
quadratic integer feasibility on each remaining face. A box of
polynomial encoding length follows from the inverse positive Gram
matrix. This is polynomial time in fixed dimension by
[Hildebrand–Köppe's bounded integer optimization theorem](https://arxiv.org/abs/1006.4661).

## A wide field drop and rational Fourier frame estimates

For \(n>2\), let \(m\) be the largest power of two at most
\(\log_2 n\), with minimum two. Put
\[
 d=n/m,\qquad F=K_m,\qquad S=R_m,\qquad t=kd.
\]
Choose \(k\) raw ambient \(K_n\)-coordinate pivots that identify
\(K_nL\) with \(K_n^k\). Regroup their coefficients in the basis
\(1,\zeta,\ldots,\zeta^{d-1}\) over \(F\). This gives independent
\(F\)-coordinates \(c_1,\ldots,c_t\), integral on \(L\), satisfying
\[
 \sum_{i=1}^t\|c_i(x)\|_{\rm coeff}^2\le q(x).                 \tag{2}
\]
They identify \(K_nL\), viewed over \(F\), with \(F^t\).
For \(t\le2\), simply restrict the entire input to \(S\); this is
already a rank-at-most-two lower-degree problem.

Suppose \(t>2\), and set \(w=t-2\). Choose an even
\(N\ge t-1\). For the distinct \(N\)-th roots \(\omega_j\), compute
distinct dyadic Gaussian rationals
\(\alpha_j\in\mathbb Q(i)\subseteq F\) with
\[
 |\alpha_j-\omega_j|
 \le \frac{1}{100N(t+1)^2}.
\]
Their encoding lengths are polynomial in \(\log N+\log t\).
The normalized Fourier matrix with columns
\(1,\omega_j,\ldots,\omega_j^w\) is an isometry. For
\(0\le a\le w\),
\[
 |\alpha_j^a-\omega_j^a|\le 2t|\alpha_j-\omega_j|.
\]
Consequently its perturbed normalized matrix has operator norm at most
\(1+1/50\). Every embedding of \(F\) sends \(i\) to \(i\) or \(-i\);
the conjugated matrices obey the same estimate.

Fix a pivot \(p\), and order the other coordinates as
\(b_0,\ldots,b_w\). For every \(x\), define
\[
 H_x(Z)=\sum_{a=0}^w b_a(x)Z^a.
\]
Normalized trace equals coefficient energy in \(S\), so (2) gives
\[
 \frac1N\sum_{j=1}^N
 \left(\|c_p(x)\|_{\rm coeff}^2+
       \|H_x(\alpha_j)\|_{\rm coeff}^2\right)
 \le \frac32q(x).                                         \tag{3}
\]
Choose one positive integer \(D\) clearing every \(\alpha_j^a\).
It has polynomial bit length. Form the actual rank-two image
\[
 P_{p,j}=
 \{(Dc_p(x),\,D H_x(\alpha_j)):x\in L\}\subseteq S^2.
                                                                    \tag{4}
\]
The two coordinate functionals are independent, so the image has
field rank two. Apply the exclusion oracle at threshold
\[
 T=3BD^2.                                                   \tag{5}
\]
If \(q(x)\le B\) and \(c_p(x)\ne0\), at least \(N/2\) columns
contain its nonvertical direction below (5). This uses (3), not
integral compatibility of different marginal witnesses.

## Bounded interpolation and exact main children

Choose a list cap \(c\) and a \(Y\)-degree bound \(b\).
In each complete column record its at most \(c\) ratios \(v/u\).
In an overflow column record only that overflow was certified.
Find a nonzero \(Q\in F[Z,Y]\) satisfying
\[
 \deg_Y Q\le b,\qquad
 \operatorname{wt}_{(1,w)}Q<N/2,                            \tag{6}
\]
\[
 Q(\alpha_j,v/u)=0
 \quad\text{for every entry of a complete column},           \tag{7}
\]
\[
 Q(\alpha_j,Y)\equiv0
 \quad\text{for every overflow column}.                     \tag{8}
\]
These are exact linear equations over \(F\).

For a feasible parent point with \(c_p(x)\ne0\), put
\[
 h_x(Z)=H_x(Z)/c_p(x)\in F[Z],\qquad \deg h_x\le w.
\]
Equations (3), (7), and (8) imply that
\(Q(Z,h_x(Z))\), of degree less than \(N/2\), has at least
\(N/2\) distinct roots. Therefore
\[
 Q(Z,h_x(Z))=0,\qquad Y-h_x(Z)\mid Q(Z,Y).                   \tag{9}
\]
There are at most \(b\) distinct such polynomial roots.

Extract all roots \(h(Z)=\sum h_aZ^a\in F[Z]\) of degree at most
\(w\). Dense bivariate factorization and factor-height bounds are
polynomial in the degrees, coefficient bits, and field description;
see [A. K. Lenstra, *Factoring multivariate polynomials over algebraic
number fields*, Sections 2–3](https://ir.cwi.nl/pub/2521/2521D.pdf).
For each root compute the actual intersection
\[
 L_h=L\cap\{b_a=h_a c_p\text{ for every }a\}.                \tag{10}
\]
The coordinate isomorphism makes its rational span an \(F\)-line.
Compute (10) by clearing the displayed denominators and integer
kernels; it may be nonfree over \(S\). Use the **original** energy
and inherited parity. Apply the exclusion containment test above,
then solve this rank-one lower-degree problem.

Try every pivot \(p\). Each nonzero feasible parent has a nonzero
pivot and hence belongs to a tested child by (9). Conversely, every
child witness is an actual eligible parent point. Independent pair
witnesses are never combined into an asserted lattice vector.

## An automatic interpolation criterion

The interpolation condition has a directly checkable sufficient
case. Set
\[
 c\ge1,\qquad b=4c+3,\qquad
 N\equiv0\pmod4,\qquad N\ge\max(t-1,16wb).
\]
If at most \(o\le N/4\) columns overflow, a nonzero \(Q\)
necessarily exists. The number of allowed monomials in (6) is
\[
 M_Q=\sum_{\ell=0}^b(N/2-w\ell)
 \ge (b+1)\frac{7N}{16}
 =\left(\frac{7c}{4}+\frac74\right)N.
\]
Equations (7)–(8) impose at most
\[
 c(N-o)+(b+1)o
 \le\left(\frac{7c}{4}+1\right)N
\]
linear constraints. Thus the nullspace is nonzero. This criterion
still requires the bounded-list calls themselves to finish.

## Total cost and the remaining condition

Fix the initial rank \(r\), the initial coefficient ambient integer
dimension \(D_0\), and caps \(N,b,c\le D_0^{C_r}\).
Every recursive call has smaller field degree; after the first edge
its field rank is one or two, including unsuccessful exclusion probes.
A node makes polynomially many lower-degree calls: at most
\[
 tN(c+1)+tb+1
\]
up to harmless repetitions and the \(t\le2\) case. The field-degree
schedule \(n\mapsto m\le\log_2 n\) has depth \(O(\log^* n)\).

There is no coefficient-height factor in this branching count.
Integer images, HNF/kernel computations, field inversion, the
interpolation nullspace, and dense factorization have height bounds
linear in the previous entry height, with a polynomial dimension
factor. Writing \(H\) for a maximal entry bit length, one may take
\[
 H_{\rm next}\le D_0^{C_r}(H+\log(B+2)+1),\qquad
 \log(B_{\rm next}+2)\le\log(B+2)+D_0^{C_r}.                 \tag{11}
\]
The ambient integer dimension never exceeds \(D_0\): main children
are intersections in the existing ambient space, and pair images have
dimension \(2m\). Root exclusions add polynomial input work; inside
list generation the exclusion count is at most \(c+1\), and they
are removed from main children by containment tests.

Assume every required interpolation system has a nonzero solution
throughout the actual recursive execution, including calls certifying
empty lists, negative answers, and capped overflow lists. Then (11)
and the polynomial call count give
\[
 \boxed{\quad
 D_0^{O_r(\log^* n)}
 \operatorname{poly}(S_{\rm in}+\log(B+2)).
 \quad}                                                     \tag{12}
\]
For fixed initial rank the coefficient reduction has \(D_0=rn\),
so this is
\(n^{O_r(\log^* n)}\operatorname{poly}(S_{\rm in}+\log(B+2))\).
Integer-energy binary search up to a known basis-vector energy gives
exact SVP with the same bound, **provided the condition holds at
every threshold and every auxiliary call actually used**. No
minimum-only nesting of the adaptively selected lists is assumed.

A verified witness always gives YES. A completed certified
exhaustion gives NO. Missing interpolation or an unresolved
descendant gives INCONCLUSIVE unless another branch has already
returned a witness. An exhaustive fallback may make the algorithm
total, but is not charged by (12).

Approximate Parseval alone does not ensure the condition. For example,
on \(S^t\), if \(\alpha=z/d\), \((z,d)=S\), and \(D=d^w\), the
cleared pair image is \(DS\oplus S\). The vectors \((D,v)\),
\(v=0,\ldots,D\), already give \(D+1\) directions below \(3BD^2\)
for \(B\ge1\). Denominator saturation can therefore defeat polynomial
caps. This easy input can be handled separately; the example is a
limitation of an unconditional inference from (3). A uniform
interpolation or useful-overflow theorem on the remaining inputs is
still needed for the full worst-case algorithm.
