# Losing inputs ahead of every shortest word in output-projection searches

Alexander Kolpakov

Use the Euclidean graph \(L=\{(x,y)\in\mathbb Z^{2n}:y=Hx\bmod Q\}\) of a uniform native multiplier \(H\equiv1+2X\bmod4R\), with dyadic \(n\) and \(Q=n^2\). Write \(\mu\) for its nonzero squared minimum, \(B=1.8nQ/(\pi e)\), and \(b_0=0.77nQ/(\pi e)\). With probability \(1-O(n^{-3/2})\), \(\mu>b_0\) and every shortest word spends more than \(B/20\) **in each arm**. On this common event we count distinct physical input labels listed by three relaxation rules. Labels are residues modulo \(Q\), headed by their shortest integer representatives.

## Both arms of all winners are expensive

The stronger lower bound \(\mu>nQ/(\pi e)\) is in [the native half-projection proof](NATIVE_GRAPH_HALF_PROJECTIONS.md). The Kabatiansky–Levenshtein bound in ordinary dimension \(2n\) and covolume \(Q^n\) gives \(\mu\le(1.75+o(1))nQ/(\pi e)<B\) for every multiplier and all large \(n\).

Use the same proof's strata \(d=2^\ell\), \(b=Q/d\), \(j=v_{1-X}(x/d)<n\). For \(b\le Q/32\), its crude bound for any nonzero pair of total cost at most \(B\) is \([16e/b+16(1.8)b/Q]^n\le[0.9+o(1)]^n\) since \(b\to\infty\) at every nonempty level. For \(b>Q/32\), impose separate arm caps \(B/(20d^2)\) and \(B/d^2\) on the divided pair. The valuation lattice has covolume \(4^n2^{2j}\) and covering radius at most \(4\sqrt{2n}\). Enlarging both balls by that radius costs a constant volume factor, since \(d<32\) and both radii are of order \(n^{3/2}\). Multiplying by the incidence probability \((4/b)^n2^j\), then summing in \(j\), bounds the expectation by
\[
 O(1)\frac{v_n^2(B/d^2)^n}{20^{n/2}b^n}
 \ \le\ \operatorname{poly}(n)\left[\frac{3.6}{\sqrt{20}}\frac bQ\right]^n .
\]
Here \(v_n\) is unit-ball volume. Pure nonzero \(Q\)-multiples already exceed \(B\). Exchanging the two caps gives the other arm. The probability of any exception is exponentially small.

## One fixed panel, chosen using the entire multiplier

For an output \(k\)-plane \(E\) write \(P_E\) for orthogonal projection. A named \(x\) has relaxed cost \(\|x\|^2+\inf_{y\equiv Hx}\|P_Ey\|^2\). Take \(R_0=\sqrt{B/320}\). The input ball of radius \(R_0\) contains at least \(v_n(R_0/2)^n\ge(c\sqrt Q)^n\) integer points, by translating a half-size ball and subtracting one of its lattice points. Center each \(Hx\bmod Q\) as \(y\). All \(P_Ey\) lie in a \(k\)-ball of radius \(Q\sqrt n/2\), covered by \((1+Q\sqrt n/R_0)^k\le(C\sqrt Q)^k\) balls of radius \(R_0\). In a largest cell subtract one pair from every pair. The differences are graph words with input norm at most \(2R_0\) and projected output norm at most \(2R_0\). Distinct inputs remain distinct modulo \(Q\), as the original ball diameter is less than \(Q\). Thus at least
\[
              Q^{(n-k)/2}\exp(-O(n))-1
\]
nonzero input labels have relaxed cost at most \(B/40\). Every true winner has strictly higher relaxed cost by its input arm alone. This lower bound on position in score order applies simultaneously to all fixed panels, even chosen from the full Gram. For every fixed \(\varepsilon>0\) and \(k\le(1-\varepsilon)n\), it is \(\exp(\Omega_\varepsilon(n\log n))\).

For a rational panel spanned by rows of \(A\), a simpler exact test produces labels with a projected lift equal to the projection of \(x\) itself. Impose \(A(I-H)x\in QA\mathbb Z^n\), an input sublattice of index at most \(Q^k\). Translating a half-size input ball at squared radius \(B/80\) gives at least \(Q^{n/2-k}\exp(-O(n))-1\) nonzero labels; a compatible \(y\) with \(Ay=Ax\) puts their relaxed cost at most \(B/40\).

## Coordinate choices depending on the input

Let \(1\le k\le n\). Use the product of the input ball of radius \(\sqrt{b_0/2}\) and the output box \(|y_i|\le\sqrt{b_0/(2k)}\). Translate half this product and subtract one point from a cluster of graph points of at least average size. This gives at least
\[
 \left[\frac{v_n^{1/n} b_0}{4Q\sqrt k}\right]^n-1
\]
nonzero labels in the product. Indeed the original half-size product has volume \(v_n[b_0/(4\sqrt k)]^n\), and the graph covolume is \(Q^n\). Two cluster points with the same input modulo \(Q\) must coincide: the input diameter is less than \(Q\), and at a fixed input the coordinate ranges of the outputs are also less than \(Q\).

Each label has a **single** lift certifying projected cost \(\le b_0<\mu\) for every choice of at most \(k\) coordinate sites, including its own worst sites. For \(k\le0.001n\), the asymptotic lower bound on the bracket exceeds \(2.9\). Using \(B/40\) in place of \(b_0\) gives a bound on actual shortlist position for all \(k\le c_1 n\) with a sufficiently small absolute \(c_1>0\). Allowing label-dependent dense directions changes the conclusion. [Exact pointwise certificates](POINTWISE_CARRY_PROJECTION_CERTIFICATES.md)

## Convex combinations with small mean rank

Take any fixed probability-weighted collection of output projections, possibly chosen from \(H\). Its average matrix \(A\) is positive semidefinite, \(A\preceq I\), and mean rank equals \(\operatorname{tr}A\le k\). Use the ellipsoid of squared cost \(\|x\|^2+y^{\mathsf T}(A+I/n)y\le b_0\). The half-size volume divided by graph covolume gives, by the same subtraction argument, at least
\[
 \frac{v_{2n}(b_0/4)^n}{Q^n\sqrt{\det(A+I/n)}}-1
 \ \ge\ \left[(0.77/4-o(1))\sqrt{n/(k+1)}\right]^n-1
\]
nonzero labels. The determinant estimate is arithmetic–geometric mean. If two original cluster inputs coincide modulo \(Q\), their full difference belongs to \(Q\mathbb Z^{2n}\); a nonzero such period has squared ellipsoid cost at least \(Q^2/n>b_0\). Hence these are distinct input labels. Their single physical lifts certify the stated upper bound on the mean score, also when each constituent relaxation independently chooses its best lift. Substitution of \(B/40\) gives an actual score-order lower bound for \(k\le c_2 n\) with sufficiently small \(c_2>0\).

These estimates price a shortlist that materializes its entries. They allow an implicit optimizer to skip losing inputs, and give no lower bound on its running time.

## A dictionary of dense panels chosen per label

Let \(A_1,\ldots,A_p\) be any family chosen from the full input, with \(0\preceq A_j\preceq I,\ \operatorname{tr}A_j\le k\). This includes individual projections and convex mean banks. A label may choose any member after seeing its full centered output. Put \(a=(\log 2)k/2+\log(2p)\), using natural logarithms, and take \(b=\tau nQ/(\pi e)\) with either \(\tau=0.77\) or \(\tau=1.8/40\). In the output ball of radius \(R_y=\sqrt{nb/(8a)}\), at least half the volume satisfies \(y^{\mathsf T}A_jy\le b/2\) for every \(j\).

Indeed, for \(y\) uniform in that ball and \(g\) a standard Gaussian, Gaussian polar coordinates and the radial moments of a uniform ball give
\[
 \mathbb E(y^{\mathsf T}A_j y)^h
 =\frac{R_y^{2h}\,\mathbb E(g^{\mathsf T}A_jg)^h}
 {(n+2)(n+4)\cdots(n+2h)}.
\]
Consequently \(\mathbb E\exp(ny^{\mathsf T}A_jy/(4R_y^2))\le\det(I-A_j/2)^{-1/2}\le2^{k/2}\); the last inequality uses \(1-u/2\ge2^{-u}\) on \([0,1]\). Markov's inequality and the union bound give the volume claim.

Intersect the output ball with all those quadratic inequalities, and take its product with the input ball of radius \(\sqrt{b/2}\). The body is centrally symmetric and convex. The half-volume subtraction argument above gives at least
\[
 \frac12\left[\frac{v_n^{2/n} b\sqrt n}{16 Q\sqrt a}\right]^n-1
\]
nonzero labels with a single lift satisfying every score bound. Both arm radii are less than \(Q\), since \(Q=n^2\) and \(a\ge\log 2\), so labels from distinct cluster points remain distinct. The bracket is \((\tau/8-o(1))\sqrt{n/a}\). At \(b=B/40\) all of these labels precede every first word even if each label uses the maximum score in the bank. In particular a dictionary of rank-\(O(\log n)\) panels able to reject all losing inputs through this cap needs \(p=\exp(\Omega(n))\) on the same physical graph. Each named input still has a short certificate. The size bound concerns distinct panel choices; it allows a succinct rule to generate a panel from its input.
