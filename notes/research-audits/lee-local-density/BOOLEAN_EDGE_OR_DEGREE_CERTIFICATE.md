# Finding a short homogeneous edge or certifying a filler's Boolean degree

Suppose a written circuit returns an actual lattice representative for every subset of a supplied feasible set. A bound on its squared cost allows a randomized algorithm to produce either a short nonzero homogeneous word or a finite certificate that the circuit's vector output has high real multilinear degree. The algorithm evaluates that circuit and the written positive Gram matrix. It uses neither the homogeneous minimum nor a lattice search oracle.

## Statement

Let \(W:\{0,1\}^m\to a+L\) take values in a common affine coset of a lattice in a real inner-product space. Require \(W(z)\ne W(z\oplus e_i)\) on every edge. Given rationals \(C,\eta,\Delta\) with \(\eta,\Delta\ge0\), assume
\[
  |q(W(z))-(C-\eta |z|)|\le\Delta,\qquad q(w)=\|w\|^2 .
\]
All subsets of the supplied \(m\)-set must be feasible and the evaluation routine must give a consistent choice of representatives. Let \(1\le d<m\), \(\tau>0\), and supply a squared edge threshold \(b\) satisfying
\[
  mb\ \ge\ 4(d+\tau) M_0,\qquad
  M_0=C+\Delta-\eta m/2 .
  \tag{1}
\]
The output is either a nonzero difference in \(L\) with squared norm at most \(b\), or a signed sum on a specified disjoint-block Boolean face which is nonzero and certifies \(\deg_{\mathbb R} W>d\). Here the degree of the vector map is the largest degree of any coordinate in its unique real multilinear representation. Each certificate can be verified by reevaluating its indicated input words.

With \(k=d+1\), alternating one uniform edge trial and one random face trial has expected number of rounds at most
\[
 \max\!\left\{\frac{2(d+\tau)}{\tau},
              \frac{4(m-d)}{\tau}\frac{(2k)^k}{k!}\right\}.
 \tag{2}
\]
Each round uses at most \(2+2^k\) circuit evaluations, \(O(m\log(k+1))\) expected random bits for the assignment and face, and polynomial work per vector operation. The overall expected evaluation count is \(2^{O(d)}m(1+\tau^{-1})\). All outputs are verified, so repetition has zero error. Independent rounds give failure probability at most \(\exp(-N/R)\) after \(N\) rounds for \(R\) the bound in (2). Rational words in a written coordinate system with polynomial-bit output permit exact arithmetic. For general rational denominators a signed sum of \(2^k\) words has bit length at most \(2^k\) times the maximum word bit length plus \(O(k)\); this still costs \(2^{O(d)}\operatorname{poly}(\text{input and evaluation size})\) per round.

## Computing the certificate

On a uniform edge, compute the actual difference, test nonzeroness, and evaluate its squared norm. On a face trial, assign each of the \(m\) coordinates an independent uniform color from \(1,\dots,k\). Independently retain each coordinate with probability \(1/2\) and let \(r_j\) be the mask of retained coordinates of color \(j\). Draw a uniform \(z\) independently. Compute the following sum, omitting the normalization when testing for zero,
\[
 Y=2^{-k}\sum_{\epsilon\in\{0,1\}^k}(-1)^{|\epsilon|}
 W\!\left(z\oplus\bigoplus_{j:\epsilon_j=1}r_j\right).
\]
Each original coordinate of a face vertex is constant, \(\epsilon_j\), or \(1-\epsilon_j\) for a single \(j\). Substitution into a real polynomial of degree at most \(d=k-1\) leaves degree at most \(d\) after Boolean multilinearization. Its alternating sum on \(k\) bits vanishes. Thus \(Y\ne0\) proves the asserted degree lower bound. Testing the unnormalized sum avoids any divisibility assumption on \(L\).

Write the Walsh expansion as \(W(z)=\sum_{A\subset[m]}\widehat W_A(-1)^{\sum_{i\in A}z_i}\). Put
\[
 M=\sum_A\|\widehat W_A\|^2=\mathbb E q(W),\qquad
 K=\sum_A|A|\|\widehat W_A\|^2,\qquad B=C+\Delta .
\]
Here \(M\le M_0\), \(q(W(z))\le B\), and \(M_0\ge B/2\) since \(q(W(\mathbf1))\ge0\) implies \(\eta m\le B\). Edge injectivity gives \(B>0\). Parseval shows \(4K/m\) is the mean squared cost of a uniform edge. Set \(\gamma=\tau/[2(d+\tau)]\). If a fraction at least \(\gamma\) of edges has cost at most \(b\), the first trial succeeds with at least this probability. Otherwise (1) yields
\[
 K\ge (1-\gamma)mb/4\ge(d+\tau/2)M_0,\qquad
 K-dM\ge\tau B/4 .
\]
Because every set has size at most \(m\), the Fourier mass on levels above \(d\) is at least \(\tau B/[4(m-d)]\).

For fixed masks, averaging \(\|Y\|^2\) over the random base \(z\) retains exactly the squared Fourier coefficients for which \(|A\cap r_j|\) is odd for every \(j\). For \(|A|\ge k\), fix any \(k\) indices in \(A\). Their colors cover all \(k\) blocks with probability \(k!/k^k\). Given a coloring that covers them, the retained intersection parities are independent fair bits. It follows that
\[
 \mathbb E\|Y\|^2\ \ge\
 \frac{k!}{(2k)^k}\frac{\tau B}{4(m-d)} .
\]
Cauchy's inequality gives \(\|Y\|^2\le B\) for each trial. Thus the probability of a nonzero sum is at least the reciprocal of the second entry of (2). This argument has no dependence on the numerical size of the metric or on the size of the evaluation error. If the threshold in (1) is very large, the cheap-edge branch may already be certain.

## Two checks on what the input supplies

For \(R=\mathbb Z[X]/(X^8+1)\), use the ordinary coefficient metric on \(R^2\). On eight input bits let the first lane be \(\sum_{i=0}^7(1-z_i)X^i\). For the second lane compare the constant \(2\) and the parity-dependent \(2(-1)^{|z|}\). Both maps lie in the same coset of \(R\oplus4R\) and have identical squared scores \(12-|z|\). With \(d=\tau=1\) and \(b=8\), (1) is an equality. Every edge of the first map has squared norm one. Every edge of the second has squared norm 17, and the face with two singleton masks has unnormalized second-lane alternating sum of magnitude eight. In this second case \(L\) itself still contains words of squared norm one. The degree certificate concerns the proposed map.

An exact degree test without separation as in (1) is already coNP-hard for a written Boolean circuit of representatives. Given a formula \(\phi\) on \(h\) bits and an integer \(d\ge1\), let \(m=h+d+1\), choose dyadic \(n\ge \max(2,m)\), and use \(R=\mathbb Z[X]/(X^n+1)\). Keep the first lane \(\sum_{i=1}^m(1-z_i)X^{i-1}\); take the second lane
\[
  1+(X-1)F(z),\qquad
  F(z)=\phi(z_1,\ldots,z_h)\prod_{i=h+1}^{m} z_i .
\]
The second lane is either 1 or \(X\). All representatives are in the same coset of \(R\oplus(1-X)R\), have squared norm \(m+1-|z|\), and are edge-injective. At the full set they attain squared norm one in the ambient homogeneous lattice \(R^2\). If \(\phi\) is unsatisfiable, this map has degree one. If it is satisfiable, the nonzero multilinear representation of \(\phi\) times the fresh-variable monomial has degree at least \(d+1\); it occurs in the second lane. Thus even testing \(\deg W\le1\) for an arbitrary such circuit is coNP-hard. For an oracle lower bound, replace \(F\) by the indicator of a uniformly chosen word in the full \(m\)-bit cube. This indicator has real degree \(m\); all the norm and coset assertions are identical. Against the constant second lane, \(T\) classical point queries detect the exceptional word with probability at most \(T/2^m\), even for adaptive queries along the constant-filler transcript.

The two circuits have identical Gram data and Boolean energies. An alternative low-degree filling can exist in both cases. The constructive test above requires access to the chosen representatives; their costs alone do not determine their alternating sum. A bound on the degree of a hypothetical selector does not furnish its evaluation circuit or a large feasible subcube. [Related affine-slice result](AFFINE_BOOLEAN_FIRST_SHELL.md)
