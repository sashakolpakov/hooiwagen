# Pricing perturbations of two native words together

Let \(K=\mathbb Q(X)\), \(X^n=-1\), have dyadic degree \(n\). Let \(P\) be the kernel of evaluation at the specified primitive root modulo the input prime. Write \(F=\mathbb Q(X^b)\), \([F:\mathbb Q]=d=n/b\). In the power basis each word has \(b\) integral \(F\)-coordinates, called lanes. Its squared coefficient norm \(q\) is the sum of the squared norms of the lanes. Denote the native squared minimum by \(\mu\).

Take two written native words \(a,c\in P\). Consider every integral pair of trial words
\[
                 x=a+u,\qquad y=c+v,\qquad q(u)+q(v)\le E.
\]
The integer budget \(E\) may grow with the dimension. For a pair of words let \(K(x,y)\) count the nonzero two-by-two minors of its \(b\)-row lane matrix over \(F\).

## A certificate computed before the trials

Let \(K_*\) be any lower bound on the count of surviving nonzero minors, valid for all the trials. Set \(Q=q(a)+q(c)\). If
\[
                 K_* > d^2 E\,(\sqrt Q+\sqrt E)^2,                 \tag{1}
\]
every **original global minimum** in any of the trial planes \(Fx+Fy\) already lies in \(Fa+Fc\). The unedited pair is an allowed trial. Hence the union and the anchor plane contain exactly the same original global minima. If the native optimum on the anchor plane exceeds an available native incumbent, the whole family can be discarded. This statement concerns minima of the full native lattice. A restricted family can have its own, higher optimum elsewhere. The certificate does not need the value of \(\mu\).

For a lower bound take \(t=\min(b,E)\). At most \(t\) rows can change, since every affected row costs at least one unit of squared energy. Thus one can use
\[
 K_* = \max\{0, K(a,c)-\tbinom b2+\tbinom{b-t}2\}.
\]
For a sharper bound, group the nonzero rows of the anchor matrix by their value in \(\mathbb P^1(F)\). A pair in distinct classes contributes one nonzero minor. To minimize the number of surviving such pairs after up to \(t\) row deletions, retain as many rows as possible from the largest classes first, until \(\max(0,N-t)\) rows remain, with \(N\) the number of originally nonzero rows. For fixed total retained, the cross-class count is minimized by maximizing the sum of squared class sizes. Moving a retained row from a smaller class to available capacity in a larger one increases that sum. This computes a lower bound on the edited matrix since it counts only unchanged minors. All tests use exact field arithmetic. For (1) test whether \(K_*-d^2 E(Q+E)\) is positive and its square exceeds \(4d^4 E^3Q\).

## Why the cut preserves a minimum

Suppose \(q(f)=\mu\) and \(f\in Fx+Fy\). The certificate implies that the two trial words are independent. At any nonsingular two-row minor \(\Delta\), Cramer's rule gives \(\Delta f=A x+C y\) with \(A,C,\Delta\in O_F\). There is a choice with
\[
                q_F(A)+q_F(C)\le d\,\mu\,[q(x)+q(y)]/K(x,y).
\]
Indeed Cauchy–Binet at each complex embedding bounds the sum of squared two-row minors of \((f,y)\) by the product of the two squared column lengths. The maximum of the first factor is at most \(d\mu\) and the mean of the second is \(q(y)\). Repeat for \((x,f)\) and average over the usable minors. [Cramer bound in lane coordinates](FOREIGN_RECORD_RATIOS.md)

The word \(z=Au+Cv=\Delta f-Aa-Cc\) is an integral element of the original ideal \(P\). At each embedding of \(F\), Cauchy–Schwarz on each pair of lane entries gives
\[
          q(z)\le d\,[q_F(A)+q_F(C)]\,[q(u)+q(v)].
\]
Here the maximum of \(|\sigma A|^2+|\sigma C|^2\) is at most \(d[q_F(A)+q_F(C)]\), and averaging the remaining squared lengths gives the second factor. The triangle inequality for concatenated words gives \(q(x)+q(y)\le(\sqrt Q+\sqrt E)^2\). Substitution in (1) yields \(q(z)<\mu\), so \(z=0\). Consequently \(\Delta f=Aa+Cc\) and \(f\in Fa+Fc\).

Build the rational span of the \(O_F\)-basis multiples of the anchors and intersect it with the original integral and prime checks by HNF. One exact SVP in integer dimension at most \(2d\) gives the optimum on that intersection, including possible denominators in the anchor coefficients. At fixed or polylogarithmic \(d\) the work is \(2^{\operatorname{poly}(d)}\operatorname{poly}(S)\) including the \(O(b^2)\) minor tests; \(S\) is the written input size. If \(d\) is fixed, \(K(a,c)\ge \kappa n^2\) and \(Q\le Cn\) with fixed positive \(\kappa,C\), (1) holds for \(E=\lfloor cn\rfloor\) with sufficiently small fixed \(c>0\). Just the signed unit edits on \(E\) of the combined \(2n\) coordinates give \(2^E\binom{2n}{E}\) distinct trial presentations. They can all be priced for the global-minimum test in one call. A general source of anchor neighborhoods covering a global minimum on every input remains open.

## Inducing the symmetry from a single native word

For even \(b\), choose \(c=X^{b/2}a\). The anchor plane is exactly the line \(F'a\) over the quadratic extension \(F'=F(X^{b/2})\). Put \(Y=X^b\). In rows \(i,i+b/2\) the two anchor coordinates are
\[
              (a_i,Y a_{i+b/2}),\qquad(a_{i+b/2},a_i).
\]
The map \([u:v]\mapsto[v/Y:u]\) exchanges their projective classes. It has no fixed class over \(F\), because \(Y\) is a nonsquare in \(F\): adjoining \(X^{b/2}\) doubles the degree. The two rows are either both zero or both nonzero. Thus the \(N\) occupied rows come in pairs of distinct projective classes with equal multiplicities. The largest class has size at most \(N/2\), giving
\[
              K(a,c)=\tfrac12(N^2-\textstyle\sum_i c_i^2)\ge N^2/4.
\]
This forces the transverse-minor bound using only one known word, independently of its phases and of \(p\). In particular, at fixed \(d\) a native anchor of energy \(O(n)\) and \(\Omega(n)\) occupied lanes supplies a rank-one extension line that prices every plane with a sufficiently small linear total edit budget, even when individual edits break the symmetry. The number of occupied lanes and every constant needed for (1) can be checked on the input.

These edit counts also give distinct planes. Keep both rows of one nonsingular anchor minor unchanged in both records. Two resulting pairs spanning the same \(F\)-plane would differ by a two-by-two change of basis over \(F\). Restricting to those two rows forces the change of basis to be the identity. Write \(V_k(E)=\#\{w\in\mathbb Z^k:q(w)\le E\}\). The certificate then covers at least \(V_{2(n-2d)}(E)\) distinct planes. When \(E<p^2\), at least one quarter of \(V_{2(n-2d)}(E)-2V_{n-2d}(E)+1\) have both trial records outside \(P\). Indeed these are edits nonzero on each side; flip the first nonzero physical digit independently on each side. The four trials are distinct and at least one has both syndromes nonzero because the syndrome change on each side is a unit modulo \(p\).

## Using unchanged rows and known residue ratios

Choose a written row subset \(S\). Set \(Q_S=\sum_{j\in S}(q(a_j)+q(c_j))\). Compute \(K_S\) by the projective-class deletion bound inside \(S\), counting only minors with both rows unchanged. On such pivots the entries from \(x,y\) equal the anchor entries. The two Cauchy–Binet sums together are bounded by \(d\mu Q_S\). Thus \(K_S>d^2E Q_S\) suffices. Anchor height outside \(S\) is unrestricted.

The anchors may themselves be nonnative. It suffices that \((a(\omega),c(\omega))\) be a scalar multiple of \((x(\omega),y(\omega))\) over \(\mathbb F_p\) for each admitted trial. Since \(Ax+Cy=\Delta f\) is native, \(Aa+Cc\) is native too. The same short residual vanishes. One representative plane prices a neighborhood with a common projective residue pair. For an implicit family one must also acquire its representatives and cover the trials.

## Native input checks

The [replay](../code/experiments/transverse_native_planes.py) applies LLL at parameter 0.75 to the systematic native basis, then nearest-plane rounds 32 fixed pairs of small coefficient targets. It checks every anchor at the input prime. A unit lane minor gives integral saturation in each reported plane over the integers or Gaussian integers. The exact Gram matrix bounds the multiplier coefficients in the final price. Both LLL incumbents below have squared length five.

| Input and anchors | Nonzero minors | Budget by (1) | Distinct planes with pinned pivot | Of these, at least this many have two nonnative endpoints |
|---|---:|---:|---:|---:|
| \(n=64,p=67073,\omega=1266\), rational anchors of energies 52 and 47 | 1,535 | 7 | 9,928,975,974,361 | 2,448,675,388,832 |
| Same input, one energy-52 anchor and its Gaussian rotation | 1,381 | 6 | 293,155,347,225 | 71,213,036,816 |
| \(n=128,p=6394600193,\omega=2277866849\), rational anchors of energies 105 and 106 | 6,015 | 13 | 16,314,587,662,062,656,904,989,145 | 4,077,904,490,660,338,779,507,108 |
| Same input, one energy-105 anchor and its Gaussian rotation | 5,834 | 13 | 16,314,587,662,062,656,904,989,145 | 4,077,904,490,660,338,779,507,108 |
| Same input, Gaussian anchors of energies 69 and 61 | 1,680 | 2 | 123,009 | 15,376 |

For the degree-128 single anchor the Gaussian line has exact price 105. The symmetry bound \(N^2/4=3844\) alone certifies cost eight by (1). The exact minor count gives thirteen, and using unchanged pivots raises the budget to eighteen. For the two independently rounded rational anchors the latter budget is nineteen. At degree 64 the corresponding unchanged-pivot budgets are eight and ten. A separate direct check at degree 32 tested all 8,193 edit presentations through cost two and found no nonzero native word through the input cap five.

The degree-128 replay also splits the energy-105 anchor into even and odd parts \(x,y\) of energies 54 and 51. Both are nonnative, their residue ratio is minus one, and 2,448 rational lane minors are nonzero. The unrestricted integral plane has squared minimum 51. Its native minimum is 105: the unit minor gives integer coefficients, disjoint supports give energy 54 and 51 on the two axes, and the coefficients must agree modulo the prime. Taking them both equal to one attains 105. The unchanged-pivot test certifies cost fifteen. Take an input LLL row \(h\) of energy five outside that plane. The trials \((x+h+z,y-z)\) have native sum \(a+h\). Allow \(q(z)\le5\) off the support of \(h\) and a fixed nonsingular pivot of \((x+h,y)\). Their total edit cost is at most fifteen. This gives 6,776,201,349 distinct planes; at least 3,388,100,675 have both endpoints nonnative and meet the same-ratio test. Each differs from the representative plane because its sum changed by a word outside it. The counts refer to planes in the search parameterization. The number of near-minimum physical words removed from a general search remains unknown.

On a disjoint two-block split the certified vanishing residual forces the representative sum to equal the minimizing word. Overlapping rational or Gaussian anchors admit a different price using the exact distance to their span, without a prescribed residue ratio. [Disjoint join limitation](DISJOINT_NATIVE_JOIN_COVERAGE.md) · [Search over integral perturbations](UNMATCHED_ANCHOR_TUBES.md)
