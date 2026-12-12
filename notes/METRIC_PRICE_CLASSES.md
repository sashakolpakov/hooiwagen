# Exact search by metric price classes

Choose an integer basis of a lattice \(L\), identifying \(L=\mathbb Z^d\). Let \(G\) be its positive integral Gram matrix. Suppose a supplied positive rational form \(Q\) has a known obtuse superbase on the **same** lattice and
\[
 H=Q-G\succeq0,\qquad k=\operatorname{rank}H,\qquad
 D=Q^{-1}H.
 \tag{1}
\]
Write \(G(x)=x^tGx\), and similarly for the other forms. Multiplying both metrics by the same common denominator makes \(G\) integral. This integer-basis formulation also applies to nonfree cyclotomic modules.

The result below prices one representative of each relevant finite residue of \(Dx\). It gives an exact algorithm whose cost depends on the number of these residues meeting a real projected ellipsoid at the unknown original minimum.

## The finite price group and its exact order

Put
\[
 \Lambda=DL,\qquad W=\Lambda\cap L,\qquad
 \mathcal P=\Lambda/W,\qquad m=|\mathcal P|.
 \tag{2}
\]
Both \(\Lambda\) and \(W\) have rank \(k\). Their rational and integral bases, intersections, quotient labels and membership tests are computable by integer kernels, HNF and SNF with polynomial bit cost.

There is also a direct exact count. Choose an integer \(N>0\) clearing the denominators of \(D\), and let \(a_1,\ldots,a_k\) be the nonzero Smith invariants of the integral matrix \(ND\). Then
\[
                   m=\prod_{i=1}^k\frac{N}{\gcd(N,a_i)}.
 \tag{3}
\]
Indeed the price group is the image of \(ND\) modulo \(N\). This computes its order without enumerating any of its labels.

Exact collapse to one residue is obstructed by the determinant. Let
\[
 P=\{x\in L:Dx\in L\}.
\]
Then \([L:P]=m\), and \((I-D)P\subseteq L\). Consequently
\[
 [L:(I-D)P]
       =m\,\frac{\det G}{\det Q}\in\mathbb Z_{>0},
 \qquad
                   m\ge\frac{\det Q}{\det G}.
 \tag{4}
\]
For rational \(Q\), the equality \(m=1\) forces \(Q=G\) because positive semidefinite domination gives \(\det Q\ge\det G\), and equality forces \(H=0\). Equation (4) concerns the entire period group.

## At most two candidates from a specified price class

Take any representative \(c=Da\in\Lambda\), \(a\in L\), of a specified class in \(\mathcal P\). Compute one ordinary \(Q\)-closest lattice word
\[
                  z\in\arg\min_{x\in L}Q(x-c).
 \tag{5}
\]
Ordinary CVP for a supplied obtuse superbase has polynomial cost. Its min-cut algorithm uses at most \(d\) integral steps after coordinate rounding, so rational targets and intermediate coordinates also have polynomial bit length. [McKilliam, Grant and Clarkson](https://arxiv.org/abs/1405.7014)

The following procedure produces at most two original nonzero candidates.

1. Compute the rational correction
   \[
                  w_*=G^{-1}H(z-a).
   \]
   If \(w_*\in W\) and \(z+w_*\ne0\), retain \(x_1=z+w_*\).
2. If \(-z\in W\), compute a nonzero \(Q\)-closest word to \(c-z\), and retain it as \(x_2\).

All retained words lie in \(L\), and their original energies are checked exactly. One affine lattice-membership test suffices in the first step.

**Coverage.** If the class contains \(Df\) for an original global minimum \(f\ne0\), at least one candidate is an original global minimum. To see this, put \(w=Df-c\in W\). Translation invariance of CVP makes \(y=z+w\) closest to \(Df\) for \(Q\). For every \(v\),
\[
 Q(v-Df)-Q(f-Df)=G(v)-G(f)+H(v-f).
 \tag{6}
\]
If \(y\ne0\), its left side is nonpositive, whereas both terms on the right are nonnegative. Thus \(G(y)=G(f)\) and \(H(y-f)=0\), whence \(Dy=Df\). Since \(y=z+w\),
\[
 (I-D)w=D(z-a),\qquad
                  w=G^{-1}H(z-a)=w_*.
\]
So the first candidate is valid and minimizing.

If \(y=0\), then \(w=-z\in W\) and \(Df=c-z\) is known. The second candidate has \(Q\)-distance to this point no greater than that of \(f\). Applying (6) to this nonzero candidate again proves that its original energy is the minimum. The argument permits arbitrary ties in (5).

### The nonzero graph-CVP exception is polynomial

In the second step, zero is already an ordinary closest word to \(t=c-z\). Therefore
\[
                 Q(r)-2\langle t,r\rangle_Q\ge0
                 \quad(r\in L).
 \tag{7}
\]
Express a nonzero word \(x\) as its nested superbase levels. If it has more than one level, remove one level \(r\), leaving a nonzero word. Nonnegative inner products between levels and (7) give
\[
 Q(x-t)-Q(x-r-t)
  =Q(r)-2\langle t,r\rangle_Q
       +2\langle x-r,r\rangle_Q\ge0.
\]
Hence some nonzero closest word is a single proper, nonempty superbase sum \(b(S)\). Its objective is
\[
 Q(b(S)-t)
       =c(S)-2\sum_{i\in S}\langle t,b_i\rangle_Q+Q(t).
\]
This is a graph cut with vertex costs. Pin a vertex inside and another outside, and minimize over the \(O(d^2)\) pin pairs. Thus the exception is solved by polynomially many exact minimum cuts, without listing the facets. [Superbase and translated-cut notation](MIDPOINT_FACET_SEARCH.md)

The exceptional case can also be handled once for the entire search. If zero is closest to \(Df\) for a global minimum \(f\), taking \(v=0\) in (6) gives \(H(f)\le G(f)\). Thus \(Q(f)\le2\mu\le2\mu(Q)\). Enumerate the graph ball through \(2\mu(Q)\) and evaluate its nonzero points in the original metric. This costs polynomial time by the graph ball bound. After this initialization only the first candidate in each class is needed.

There is an explicit simultaneous test on all remaining minimizing classes. If the graph-ball search leaves an incumbent above the global minimum, every original minimum \(y\) is closest to \(Dy\). Equation (6) compares it with every nonzero competitor, and the graph-ball test has already covered every minimum whose price admits zero as a closest word. In particular its residual \(Q^{-1}Gy\) belongs to the graph Voronoi cell. For each signed superbase subset sum \(r\), this says
\[
                  2|y^tG r|\le Q(r).
\]
Conversely these inequalities imply the closest-word condition by the nested-level decomposition. With an incumbent of original energy \(A\le\mu(Q)\), only the subset sums with \(Q(r)<4A\) can matter on \(G(y)\le A\), by Cauchy–Schwarz and \(G\le Q\). They can all be listed in polynomial time inside the graph ball through \(4\mu(Q)\). The inequalities from several such searches can be intersected. If their combined incumbent exceeds the true minimum, every global minimum satisfies every resulting strip. Finding an original short integer point in that system remains a joint search problem.

## Enumerating only the active residues

Choose a rational basis matrix \(B\) of \(\Lambda\). In these coordinates
\[
            D=BC,\qquad C\in\mathbb Z^{k\times d},
            \qquad C\mathbb Z^d=\mathbb Z^k.
\]
Change this basis by SNF so that
\[
             W=B\Sigma\mathbb Z^k,\qquad
             \Sigma=\operatorname{diag}(s_1,\ldots,s_k).
 \tag{8}
\]
Set
\[
 R=(CG^{-1}C^t)^{-1}.
\]
It is a positive rational matrix, and the exact real minimum under a prescribed price is
\[
             \min_{Dx=Bu}G(x)=u^tRu.
 \tag{9}
\]
Thus the image of the original real energy ball is an ellipsoid. For an integer cap \(t\ge0\), define its active price-class count by
\[
 K(t)=\#\left\{\gamma\in\prod_i\{0,\ldots,s_i-1\}:
       \exists v\in\mathbb Z^k,\quad
       (\gamma+\Sigma v)^tR(\gamma+\Sigma v)\le t
       \right\}.
 \tag{10}
\]
Each period class contributes at most once. It is monotone in \(t\), at most \(m\), and includes the price class of every original word of energy at most \(t\). Its real relaxation need not have an integral original fiber.

For any integer box of labels \(\gamma\), feasibility in (10) is bounded convex quadratic integer feasibility in \(2k\) variables \((\gamma,v)\). To obtain polynomial-bit bounds, observe that if \(u^tRu\le t\), then
\[
 |u_i|\le\sqrt{t(R^{-1})_{ii}},\qquad
 |v_i|\le1+\frac{\sqrt{t(R^{-1})_{ii}}}{s_i}.
\]
Clear rational denominators. Since all polynomial values on integer inputs are then integral, weak inequalities can be written as strict integer polynomial inequalities, with no approximation. The resulting degree is at most two, the number of monomials is polynomial in \(k\), and all constraints are convex. The bounded integer-feasibility algorithm of [Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/pdf/1006.4661) costs \(2^{O(k\log(2+k))}\operatorname{poly}(S,\log(1+t))\) per box.

Bisect label boxes and prune infeasible ones. With \(K(t)\) active labels, this takes
\[
 O\!\left((K(t)+1)\left(1+\sum_i\log s_i\right)\right)
\]
feasibility calls. No table of the \(m\) residues is constructed. For each resulting label, an integer preimage \(a\) in (5) is obtained from an integer right inverse of \(C\). Its surjectivity gives one by SNF. Price the label and test the at most two candidates above. All targets and candidates retain polynomial bit length.

For \(k=0\), there is one price class and \(G=Q\). Use ordinary graph SVP. This also covers the empty-dimensional convention in (8)–(10).

## Charging the count at the unknown minimum

Let \(\mu=\min_{0\ne x\in L}G(x)\). For an integer cap \(t\), process all classes in (10), retaining the least verified nonzero candidate of original energy at most \(t\). If \(t\ge\mu\), a global minimum's price class is active, so the complete call returns a global minimum. If \(t<\mu\), it returns **NO**.

Cap the enumeration only after finding \(T+1\) distinct active price classes. An incomplete search reports **CAP**. Do not call an unfinished enumeration a complete global minimum merely because it has produced a feasible word. For fixed \(T\), the non-NO predicate is exactly
\[
                      (t\ge\mu)\ \lor\ (K(t)>T).
 \tag{11}
\]
This makes binary search possible. Take a known integer upper bound \(U\ge\mu\), for example the least original basis energy, and binary-search the first non-NO integer in \([0,U]\), treating CAP as the upper outcome. A complete YES may be returned immediately because it has priced all active classes and therefore already contains a global minimum. If the first non-NO outcome is CAP, double \(T=1,2,4,\ldots\) and repeat.

Once \(T\ge K(\mu)\), every threshold call with \(t\le\mu\) is complete, and the first non-NO integer is \(\mu\). Summing the geometric work budgets gives deterministic total complexity
\[
 \boxed{\qquad
       (K(\mu)+1)\,2^{O(k\log(2+k))}
                    \operatorname{poly}(S).
       \qquad}
 \tag{12}
\]
The logarithms of \(m\) and \(U\) are polynomial input-bit factors. The proof pays for neither all \(m\) price classes nor the active count at \(2\mu\).

## The native cost of listing all active classes

The active count itself has a quantitative obstruction on the dense native prime family. This holds for every rational graph majorant \(Q\) as in (1), in any integer basis.

First, for any lattice in the preceding setup and any \(b>0\), one price class accounts for at most
\[
                N_Q(4b)\bigl(1+2\sqrt{b/\mu}\bigr)^k
 \tag{13}
\]
original words of energy at most \(b\), where \(N_Q(t)=\#\{x\in L:Q(x)\le t\}\). Indeed, fix a representative \(c\) of the price class. For each such original word \(x\), write \(Dx=c+w\), \(w\in W\), and put \(z=x-w\in L\). Then
\[
 z-c=(I-D)x,\qquad
 Q((I-D)x)=x^tGQ^{-1}Gx\le G(x)\le b.
\]
Thus all possible \(z\)'s lie in one translated \(Q\)-ball. Differences from one of them inject that set into the centered \(Q\)-ball through \(4b\), giving the first factor in (13). For a fixed \(z\), the original words lie in \(z+W\), an affine space of dimension \(k\). Their pairwise \(G\)-distances are at least \(\sqrt\mu\), and each lies in the original ball of radius \(\sqrt b\). Disjoint balls of radius \(\sqrt\mu/2\) in that affine space give the remaining factor.

Second, for the active-count definition (10), extended to real caps by the same inequality,
\[
                       K(b)\le3^kK(\mu)
                       \quad(0\le b\le9\mu/4).
 \tag{14}
\]
Choose one representative \(y\in\Lambda\) of each active class through \(b\), with its pushforward norm at most \(\sqrt b\). Group these representatives modulo \(3\Lambda\), into at most \(3^k\) groups. In a nonempty group fix \(y_0\). The vectors \((y-y_0)/3\) lie in \(\Lambda\), have pushforward squared norm at most \(4b/9\le\mu\), and represent distinct classes modulo \(W\), since equality of two such classes would imply that the original representatives differ by \(3W\subseteq W\). Each group therefore has at most \(K(\mu)\) members.

Now take the original coefficient metric on the native rank-one ideal \(I_\omega\) of degree \(n\). On the dense family there are \(2^{\Omega(n)}\) original words through \(b=1.99\mu\). [Native near-minimum count](RELEVANT_AGREEMENT_CLOSURE.md#exponentially-many-relevant-vectors-below-twice-the-native-minimum)
Since \(Q\ge G\), its nonzero lattice minimum is at least \(\mu\). The graph growth bound with base energy \(\mu/2\) consequently gives
\[
                         N_Q(4b)\le(n+2)^{O(1)}.
\]
Combining (13), (14), and the near-minimum count proves
\[
 \boxed{\qquad
             K(\mu)\ge
             \frac{2^{\Omega(n)-O(k)}}{(n+2)^{O(1)}}.
             \qquad}
 \tag{15}
\]
In particular, listing all active classes is exponential when \(k=o(n)\), including polylogarithmic correction rank. The lower bound charges actual outputs of the complete listing. Selective pricing of a class containing a minimum remains open.

## Scope of the pricing operation

Equation (5) puts \(c-z\) in that cell, and this makes the nonzero exception a translated cut optimization. The active-class search instead uses the exact real projected ellipsoid (9). The search still has to select a class containing an original minimum.

In particular, (12) is quasipolynomial when the supplied correction rank and \(\log(K(\mu)+1)\) are polylogarithmic with the indicated dimension factor charged. Here \(k\) is the rational matrix rank of the metric correction, which can grow at fixed cyclotomic module rank. The native bound (15) prevents a uniform low-rank, small-active-count construction for the complete operation. Finding a useful class without listing all of them remains distinct from this enumeration theorem. The unrestricted fixed-ring-rank exact-SVP goal remains open.

## Finite replay

The [four-dimensional replay](../code/experiments/metric_price_classes.py) compares the active and complete price groups in a unimodular basis of the coefficient lattice. The graph ball through twice its minimum gives original energy two. Both price searches recover original energy one. The quotient has 5,681 classes, of which 75 meet the original minimum's real projected energy bound. The replay also checks the zero-response case.
