# A conditional reduction to the first Euclidean minimum in dyadic ring rank two

The source is Independent Set on \(s\) vertices. The target is exact shortest-vector decision for a positive integral invariant Gram on a full module of rank two over \(R_n=\mathbb Z[X]/(X^n+1)\), with its signed rotation supplied. The arithmetic parameter required by the reduction is a suitable degree and prime.

**Prime supply.** Fix \(0<\epsilon\le1/4\), set \(\eta=\epsilon/16\), and let \(d\) be the least power of two at least \(\max(8,s/\eta)\). Suppose that for all sufficiently large \(s\) there exist a dyadic \(n\) and prime \(p\) such that
\[
 d^{100/\epsilon}\le n\le s^{C_\epsilon},\qquad
 p\equiv1\ \text{or}\ -1\pmod {2n},\qquad p\le n^{4/3-\epsilon}.
\]
Here \(C_\epsilon\) is fixed. The search over dyadic degrees, candidates and primality tests has polynomial cost under this hypothesis.

**Theorem.** Under this hypothesis Independent Set has a polynomial-time one-sided randomized reduction to the target. Every NO input maps to a NO instance. The YES success probability is \(1-n^{-\Omega_\epsilon(d)}\). A bounded-error quantum quasipolynomial algorithm on all target inputs would therefore put NP in bounded-error quantum quasipolynomial time. At a supplied admissible degree and prime, the reduction and its bounds hold without a conjecture. The hypothesis supplies them uniformly as the source size grows. The Euclidean hardness theorem of Liu, Feng and Pan uses odd prime conductors. [Liu, Feng and Pan](https://arxiv.org/abs/2609.01469)

## An exact affine floor

Reduction \(D_d\) modulo \((2,X^d-1)\) reads the coefficient-sum parity in each residue class of positions modulo \(d\). Its kernel is also \((1-X^d)R_n\), since the negacyclic difference map has determinant two and even-sum image on each block. Put \(v=1+\cdots+X^{d-1}\). A word with \(D_d(x)=v\) has squared coefficient norm at least \(d\), with equality precisely for one signed unit per block. There are \((2n/d)^d\) such words.

Set \(e=1\) in the split progression and \(e=2\) in the reciprocal progression. Choose \(\omega\in\mathbb F_{p^e}\) of order \(2n\). The \(k\) evaluations at \(\omega,\omega^3,\ldots,\omega^{2k-1}\) make up \(S(x)\). The split Lee decoder uniquely recovers through coefficient \(\ell_1\) length \(k\), and the reciprocal decoder, also given total parity, recovers through \(2k\). Put \(l=ek\). The homogeneous kernel with zero block parities has squared minimum greater than \(2l\). Direct root search and both decoders have polynomial bit cost here. [Split decoder](../../NEGACYCLIC_LEE_GRAPH.md) · [Reciprocal decoder](../../../manuscripts/dyadic-decoding/reciprocal-lee.tex)

For affine density alone take \(l=d/2\). Sample a uniform signed position independently in each block and publish its syndrome. With probability at least \(1/2\), the coset has at least \((2n/d)^d/(2p^l)\) words at its **exact translated minimum** \(d\). All smaller fibers together contain at most half of the sample space. The homogeneous minimum is strictly greater than \(d\). The following steps give the encoding of Independent Set. [Related block readout](BLOCK_PARITY_SYNDROME_MIXING.md)

## All tags at the base cutoff

Take \(a=\lceil(1/3+\eta)d\rceil\) and let \(l\) be the least multiple of \(e\) at least \((d+a)/2\). Use a dyadic \(Q\mid n\) and one distinguished residue \(c_i\bmod Q\) for each \(0\le i<d\), with \(c_i\equiv i\bmod d\), chosen below. Put \(V=\sum_iX^{c_i}\). Sample \(b\) uniformly in \(\mathbb F_{p^e}^k\). Cap the rejection sampler for each base-field coordinate at \(\lceil 4d\log_2(2n)\rceil\) trials, returning fixed NO on exhaustion. Each trial accepts with probability at least one half. Conditional on success the tuple is uniform. Form
\[
 D_Q(x)=V D_Q(y),\qquad S(x)=b S(y),\qquad
 Q_0(x,y)=\|x\|^2+a\|y\|^2 .
\]
Tuple multiplication is componentwise. These are homogeneous \(R_n\)-linear constraints in finite rings, defining a finite-index submodule of \(R_n^2\). Modular integer linear algebra computes its basis and induced marked action with polynomial written cost.

The base cutoff is \(d+a\). If \(y=0\), the homogeneous bound excludes every nonzero word. For odd coefficient sum of \(y\), reducing the first equation modulo \(X^d-1\) gives \(D_d(x)=v\), since \(Xv=v\). The cutoff forces \(y\) to be a signed monomial and \(x\) to have norm squared exactly \(d\). Normalize by this monomial. Then \(y=1\) and \(x\) has exactly one signed coefficient in each designated class \(c_i\bmod Q\).

For nonzero even \(y\), since \(4a>d+a\), the only possibility is a signed pair on distinct sites. Every component of \(S(y)\) is nonzero by the order \(2n\). The required \(x\) has even total parity and \(\|x\|_1\le\|x\|^2\le d-a\le l\). For each of fewer than \(2n^2\) pairs, decode the required syndrome and check its energy and the full equation \(D_Q(x)=V D_Q(y)\). Output a fixed NO instance if any passes. For each fixed pair the required syndrome is uniform, and at most \((2n+1)^{d-a}\) words have Lee weight at most \(d-a\). The rejection probability on a uniform tuple is therefore at most
\[
                 2n^2(2n+1)^{d-a}/p^l=n^{-\Omega_\epsilon(d)},
\]
using \(p\ge2n-1\) and \(l-(d-a)\ge3\eta d/2\). This includes all rejected tags. On acceptance every nonzero word through the cutoff has the normalized description above.

## Encoding edges without interactions from the filler

Choose an odd prime \(2d<P<4d\) by Bertrand's theorem and exhaustive testing. Set \(c_i=i+4d(i^2\bmod P)\) for \(0\le i<d\), using residues from zero to \(P-1\). Take \(Q\) to be the smallest power of two greater than \(8dP+2d\). Thus \(Q=O(d^2)\) and \(Q\mid n\) for all sufficiently large inputs. The residues \(c_i-c_j\bmod Q\) identify every ordered pair \(i\ne j\) uniquely. Center the difference to recover its true integer value. Its centered residue modulo \(4d\) gives \(i-j\). After subtracting that and dividing by \(4d\), reduction modulo \(P\) gives \((i-j)(i+j)\). Here \(i-j\) is invertible modulo \(P\) and \(0\le i+j<P\), determining the pair.

Use blocks \(0\le i<s\) as payload, with two allowed **positive** positions \(c_i\) and \(c_i+Q(i+1)\) for false and true. They lie within the first half of the degree for large \(d\). The remaining \(f=d-s\) blocks allow every signed position in their designated residue class, \(H=2n/Q\) choices each. Each edge uses the absolute lag between its true positions. An ordered contribution to this lag determines its ordered pair of blocks modulo \(Q\), so no filler can contribute. In its designated pair, the four possible differences of the quotient offsets are \(0,i+1,-(j+1),i-j\), with the last different from the first three for \(i\ne j\). Thus only the true/true choice contributes. The true sites are increasing with \(i\), because \(Q>\max c_i\). Using their actual positive lags and the negacyclic shift counts each edge once with positive sign. A rotated tag is always normalized before this argument.

## Mixing with complete multiplicative cosets

Fix one assignment and choose independent uniform signed positions in all filler blocks. For a nontrivial additive character of the syndrome tuple, the mean character on any one of these blocks has absolute value at most
\[
                       B=\min(1,Ck\sqrt p/H)
\]
with an absolute constant \(C\). In the split case, a signed choice gives a locator \(z\) uniform on \(\omega^{c_i}\langle\omega^Q\rangle\), of size \(H\). The character phase is \(F(z)=\sum_{j=1}^k t_j z^{2j-1}\) with coefficients not all zero. Substitute \(z=\omega^{c_i}u^{(p-1)/H}\) and average over \(u\in\mathbb F_p^\times\). The resulting nonconstant polynomial has degree at most \((2k-1)(p-1)/H<p\), since \(H>2k\) here. The usual additive Weil bound, with the term at zero removed, gives the displayed inequality.

In the reciprocal case \(z\) runs over the corresponding coset in the norm-one group of \(\mathbb F_{p^2}\). The phase on the torus over the algebraic closure is \(\sum_j(t_j z^{2j-1}+t_j^p z^{-(2j-1)})\). Its two poles have orders equal to the largest occupied degree, smaller than \(p\). The additive sheaf is therefore geometrically nonconstant, also after any tame multiplicative character twist. The complete mixed sum is bounded by \(2(2k-1)\sqrt p\) by the Weil bound on the torus. Character projection onto the given coset has total absolute coefficient weight one. Dividing by \(H\) gives the stated bound. [Torus calculation and a variant using separate intervals](RECIPROCAL_TAG_ISOLATION.md#mixing-in-the-filler-blocks)

There is a further saving from exact Lee decoding. For any fixed \(l\) filler blocks, different choices have distinct syndromes: their total Lee weight is \(l\) and their total parity is fixed. Write \(\phi_i(\chi)\) for the single-block characteristic function. Orthogonality gives
\[
           \sum_\chi\prod_{i=1}^l|\phi_i(\chi)|^2=p^l/H^l .
\]
The other \(f-l\) blocks give a factor at most \(B^{2(f-l)}\) at nontrivial characters. The fixed assignment simply translates the syndrome distribution. For its number of completions \(N_b\) at uniform \(b\), Plancherel now gives
\[
          \frac{\operatorname{Var}(N_b)}{(\mathbb E N_b)^2}
                   \ \le\ (p/H)^l B^{2(f-l)} .
\]
This also bounds the probability of no completion.

For the exponent, write \(A=\log_n p\) and \(\delta=\epsilon/100\). For sufficiently large \(n\), \(H\ge n^{1-3\delta}\) and \(B\le n^{-1+A/2+5\delta}\). The base-\(n\) logarithm of the variance bound is at most \((A-2)f+l+10\delta d\). Substituting \(A\le4/3-\epsilon,\ f\ge(1-\eta)d,\ l\le(2/3+\eta)d\) gives at most \(-\epsilon d/2\) for all sufficiently large \(d\). A union bound over all \(2^s\) assignments costs \(n^{-\Omega_\epsilon(d)}\). The algorithm needs none of the completions to construct the instance.

## Reading the independence number in the first minimum

Let \(A_0\) be the \(2s\) allowed payload positions, \(A_1\) their true positions, and \(\mathcal E\) the set of true-site edge lags. Regard each indicator polynomial as a multiplication operator. For the signed shift \(J\), define
\[
 D_1(x,y)=-W\langle x,\mathbf1_{A_0} y\rangle
           -\langle x,\mathbf1_{A_1} y\rangle
           +2\sum_{h\in\mathcal E}\langle x,J^h x\rangle .
\]
This quadratic form is invariant under simultaneous signed rotation. At the normalized base floor, \(\langle x,\mathbf1_{A_0}\rangle\le s\), with equality exactly for an allowed positive choice in every payload block. The other two terms together have magnitude at most \(D_0=d(1+2|\mathcal E|)\). With \(W=2D_0+2\) every unpermitted word costs strictly more than \(-Ws+D_0\). A permitted word with true set \(U\) has score \(-Ws-|U|+2|E(U)|\). Deleting an endpoint of an edge strictly improves this score. Thus every such score is at least \(-Ws-\alpha\) for graph independence number \(\alpha\), with equality attained whenever the maximum independent set has a completion.

On the entire real space \(|D_1|\le B_0Q_0\) for \(B_0=(W+1)n+2|\mathcal E|+1\), by the operator norm bound for convolution by an indicator and \(2\|x\|\|y\|\le Q_0\). Put \(t=1/[4B_0(d+a+1)]\). The form \(Q_0+tD_1\) is positive definite. Every base grade at least \(d+a+1\) still costs more than \(d+a\), even on arbitrarily large input vectors. For a requested positive independent-set size \(b_*\le s\), compare the squared minimum with \(d+a-t(Ws+b_*)\). This proves the theorem, including soundness on uniform tuples missing some assignments. Twice the denominator of \(t\) clears the Gram and cutoff; the basis, mark and Gram all have polynomial bit lengths. Finitely many small source sizes can be treated directly.

## Why the prime supply matters

Even the preliminary count at \(l=d/2\) has logarithmic main term \(d\log(2n/(d\sqrt p))\), with maximum \(2n/(e_{\rm Euler}\sqrt p)\) over positive real \(d\). A polynomial bound of unspecified degree on the first prime in the progression does not suffice. In the split case \(2n\mid p-1,\ p<(2n)^2\) already makes \(p\) a Proth prime. Infinitude of Proth primes remains open, and infinitude alone would not provide the polynomial-size coverage in the hypothesis. The reciprocal progression is a separate possible supply. A specially chosen heavy syndrome might outperform the uniform argument. [Prime-window audit and finite primes](SPLIT_PRIME_WINDOW.md) · [Proth prime background](https://doi.org/10.1007/s11139-021-00536-2)

The smaller-degree reciprocal replay checks all competing tags, and the larger layout replay there checks the earlier interval version of the score. They do not establish a prime-distribution theorem or measure asymptotic character mixing. [Reciprocal replay](../../../code/research-audits/lee-local-density/check_reciprocal_tags.py)
