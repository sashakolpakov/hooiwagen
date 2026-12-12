# What an affine congruence retains on a dense binary coset

Consider a reduction from a closest-vector instance to a homogeneous shortest-vector instance. Suppose one candidate original solution has \(M\) auxiliary completions, all in the same tag-one fiber. A fresh congruence can retain a completion with measurable probability. The same congruence must also be applied to differences in the tag-zero fiber. We give bounds for both costs. Squared lengths are used throughout.

## A congruence respecting the full ring action

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\) a power of two. Let \(F\) be any fixed family of \(M>0\) distinct words in \(R\), each of squared coefficient norm at most \(h\), with \(h\ge1\). The sampling algorithm uses \(n,Q\) alone. Choose uniformly a prime \(q\equiv1\bmod 2n\) in \([Q,2Q]\), uniformly a root \(\omega\) of order \(2n\) in \(\mathbb F_q\), and uniformly an offset \(b\in\mathbb F_q\). The homogeneous equation \(x(\omega)=b\,y(\omega)\) on \((x,y)\in R^2\) implements the offset in the slice \(y=1\). The probability statement below also allows a prescribed target depending on \(q,\omega\) if an independent uniform offset is added afterwards.

Write \(P\) for the number of admissible primes, assumed positive, and set
\[
 \kappa=\frac{\log(4h)}{2P\log Q},\qquad Q>1.
\]
For any distinct \(x,x'\in F\), \(D=N_{\mathbb Q(\zeta_{2n})/\mathbb Q}(x-x')\) is a nonzero integer. By Parseval and AM–GM, \(\log|D|\le (n/2)\log(4h)\). Each matching root at \(q\) contributes a distinct degree-one prime ideal dividing the difference and a factor \(q\) to the norm. Thus there are at most \(n\log(4h)/(2\log Q)\) matching prime-root pairs. Uniform sampling over \(nP\) pairs gives collision probability at most \(\kappa\).

If \(C\) counts ordered collisions including the diagonal, the image has size at least \(M^2/C\) by Cauchy–Schwarz. Taking expectations and using \(q\le2Q\) gives
\[
 \Pr\bigl[\exists x\in F:\ x(\omega)=b\bigr]\ \ge\
 \frac{1}{\,2Q/M+2Q\kappa\,}.
\]
The proof and sampler require no listing of \(F\). For fixed \(\alpha>0\), sufficiently large \(n\), and \(\log Q\ge n^\alpha\), Siegel–Walfisz gives \(P\gg_\alpha Q/(n\log Q)\). Sampling candidates uniformly in the progression and testing primality takes \(O_\alpha(\log Q)\) trials in expectation. Raise a uniform element of \(\mathbb F_q^\times\) to \((q-1)/(2n)\) and reject unless its \(n\)-th power is \(-1\). This takes two trials in expectation and gives a uniform primitive root. Thus in this regime the lower bound is \(1/(2Q/M+O_\alpha(n\log(4h)))\), with preparation polynomial in \(n,\log Q\). The explicit \(P\)-bound above also applies outside this asymptotic regime. An additional fixed bad nonzero homogeneous word of squared norm at most \(4h\) satisfies the zero congruence with probability at most \(\kappa\) by the same norm argument. [Prime-counting input and related collision estimates](../../LIVE_SPLIT_PRIME_TRELLIS.md) · [Siegel–Walfisz, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

## How many homogeneous words must survive

Now suppose \(F\subset\{0,1\}^n\) has weight exactly \(h\ge1\) and lies in one affine auxiliary lattice \(z_0+I\). Let \(\varphi\) be any additive homomorphism to any finite abelian group \(G\), of size \(g\), defined on the ambient lattice or on \(I\) after translation by a reference member of \(F\). Write \(\delta=|\varphi(F)|/g\) with this convention. Several simultaneous homomorphic constraints count as one map to their product. Neither the choice of map nor its dependence on \(F\) is restricted in the counting result.

For \(0\le l<h\), set \(s=h-l\) and
\[
 m_l=M\binom hl/\binom nl,\qquad \rho=\log_2 3 .
\]
Then the nonzero homogeneous words \(u\in I\cap\ker\varphi\) with \(\|u\|^2\le4s\) number at least
\[
 \max\left(0,\ \left\lceil\frac{m_l^{\,\rho}}{g(4s+1)}\right\rceil-1\right).
\]
In particular, at \(l=0\) this gives at least \(\delta M^{\rho-1}/(4h+1)-1\). At \(l=1\) it gives the same conclusion with \(m_1=Mh/n\) and cutoff \(4h-4\) when \(h\ge2\). If \(M\) grows faster than quasipolynomially and \(\delta\) is inverse-polynomial, even this strictly smaller cutoff contains superquasipolynomially many distinct words.

To prove the claim, average over all \(l\)-subsets of the coordinates. Some subset is contained in at least \(m_l\) words of \(F\). Call that subfamily \(E\). Fix those bits and delete them. All differences in \(E-E\) have squared norm at most \(2s\). The sharp binary-cube sumset bound with \(A=E\) and \(B=\mathbf1-E\) gives \(|E-E|\ge |E|^{\log_2 3}\), since translation preserves size. Some fiber \(S\) of \(\varphi\) on \(E-E\) has at least \(m_l^\rho/g\) members. For independent uniform \(u,v\in S\),
\[
 \mathbb E\|u-v\|^2=2\mathbb E\|u\|^2-2\|\mathbb E u\|^2\le4s .
\]
Integrality and Markov's inequality imply \(\Pr(\|u-v\|^2\le4s)\ge1/(4s+1)\). Choose a reference \(v\) attaining at least this fraction. The resulting differences are distinct, vanish under the map, and lie in \(I\). Remove zero. The Boolean sumset inequality used here is due to Hajela–Seymour and Landau–Logan–Shepp. [Hajela and Seymour](https://doi.org/10.1007/BF02579363) · [Landau, Logan and Shepp](https://faculty.wharton.upenn.edu/wp-content/uploads/2012/04/Hajela-and-seymour.pdf) · [Modern sumset formulation, Corollary 2](https://arxiv.org/html/2607.01458v1)

There is an elementary version at a larger cutoff with a stronger count. For \((x,x')\in F^2\), the base-two coefficients of \(2x+x'\) uniquely specify the ordered pair. These \(M^2\) vectors therefore have a single bucket of size at least \(\lceil M^2/g\rceil\). Subtracting any member of that bucket gives at least \(\lceil M^2/g\rceil-1\) distinct nonzero homogeneous words of squared norm at most \(18h\), by the triangle inequality applied to two binary differences of norm at most \(\sqrt{2h}\). Translation of the bucket labels works equally well when the map was only defined on \(I\). In an arbitrary Euclidean norm for which every auxiliary completion costs at most \(h\) about the same center, the same base-two injectivity in the written binary chart gives the bound with cutoff \(36h\).

## Consequence for the attempted exact reduction

If a tag-one payload is fixed while its \(F\) auxiliary words vary, subtracting two differences of completions cancels both the payload and the tag. Thus the words counted above are genuine pure auxiliary vectors in any additive graph containing the completions before imposing the final congruence. The \(4s\) energy bound applies when the squared metric on those auxiliary differences is the coefficient norm, with the corresponding rescaling if it is a scalar multiple. A positive success probability for a fresh uniform offset is precisely its occupied fraction \(\delta\). For a random choice of maps, the counting bound holds conditional on each map. In particular on every map that clears the full homogeneous \(4h\)-ball the occupied fraction is at most \((4h+1)M^{1-\rho}\). Many preselected maps with fresh independent uniform offsets buy at most their summed success probabilities.

For example, suppose a separable embedding uses squared energy \(D\,q_{\rm source}+q_{\rm aux}\) plus a nonnegative tag penalty. On an integral source, \(D>h\) is the simple way to give a one-grade source improvement priority over every auxiliary contribution between \(0\) and \(h\). If the winning source grade is at least four, its cost is already strictly above \(4h\). At such a cap the simultaneous claims that a uniform offset often retains the prescribed payload and that all cheaper pure auxiliary words have been eliminated are incompatible for a large binary completion family. This argument leaves open other metrics, adaptive choices targeted to a solution, algorithms which can use the surviving competitors, and embeddings that operate at a smaller relative cutoff. The positive hash bound establishes probability of retention. It does not provide a procedure to find a retained minimizing word.

One other way of reading projected mod-two labels illustrates the cost of ignored sites. In the tag-one slice a separable residual \(\|a x-2z+b\|^2\), minimized in \(z\in R\), can check a specified parity at each of \(d\) sites by choosing \(b\) integral there. Choosing \(b=1/2\) at each ignored site makes its least squared cost \(1/4\) in either parity. The resulting price is \((n-d)/4\) plus the Hamming mismatch count. With a positive weight on this row and a free \(z\)-track, \(x=y=0,z=1\) costs four times that weight. More than sixteen ignored sites already put this pure word below every tagged word in a sum of nonnegative rows. [Projected binary hash](AFFINE_BINARY_HASH.md)

## Exact finite check

For the pre-existing degree-128 coset of binary weight four with checks \(x(3)=40,\ x(3^3)=137\bmod257\), a pair-table computation recovers all 169 representatives. The extra map \(x\mapsto x(3^5)\) occupies 141 of 257 labels. The 28,393 distinct differences have a largest fiber of size 128. Subtracting one reference member in that fiber already gives 107 distinct nonzero homogeneous words through squared length 16. All were checked in the original two syndromes and the extra congruence. The smallest squared length among the words so obtained is 12. This is a deterministic check of the tradeoff for one map using the existing prime. [Replay](../../../code/research-audits/lee-local-density/check_affine_hash_cost.py) · [Original coset](../../DENSE_ODD_SYNDROME_COSETS.md)
