# How much odd-prime asymmetry a protected block floor requires

If the homogeneous minimum is large, the restriction of the odd checks to one coefficient lane must distinguish many short words. If a uniform syndrome also completes a specified assignment, the number of filler choices bounds the total size of the odd quotient. Comparing these two counts forces a quantitative excess at prime ideals that split over the lane field.

## A lower bound in one lane and an upper bound in all lanes

Let \(n\ge8\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and \(q(x)\) the squared coefficient norm. Let \(d\mid Q\mid n\) be powers of two. A normalized floor word has one signed coefficient in each of \(d\) distinct classes \(c_i\bmod Q\), with \(c_i\equiv i\bmod d\). Prescribing an assignment fixes the signed positions in \(s\) payload classes. Each remaining class has at most \(2n/Q\) choices. The dyadic check takes the parity of the coefficient sum in each class modulo \(Q\), with kernel \((1-X^Q)R\). These are the hypotheses of the [protected first-minimum construction](BLOCK_FLOOR_FIRST_MINIMUM.md).

Let \(J\subset R\) be any odd-index integral ideal, \(M=[R:J]\), and \(K=(1-X^Q)J\). The dyadic and odd factors are coprime, so their product is the common kernel. Assume its squared minimum is \(\mu(K)>d+a\), where \(a>0\) and \(t=\lfloor(d+a)/2\rfloor\ge1\). For a dyadic \(h\mid n\) define

\[
 F_h=\mathbb Q(X^h),\qquad O_h=\mathbb Z[X^h],\qquad
 D_h=[O_h:J\cap O_h].
\]

**Lane bound.** Each of the following gives a lower bound \(L_h\) on \(D_h\).

1. If \(h\mid Q\) and \(Q/h\ge t\), then \(L_h=(n/Q)^t\).
2. If \(Q\mid h\) and \(n/h\ge t\), then \(L_h=\binom{n/h}{t}\).

For the first assertion choose \(t\) distinct classes modulo \(Q\) consisting of sites divisible by \(h\). Take all positive words with one site per chosen class. For the second take all \(t\)-subsets of the sites divisible by \(h\). All these sites are in class zero modulo \(Q\). In either experiment the dyadic syndrome is constant. Two distinct words have squared distance at most \(2t\), since their coefficients are zero or one. Therefore their odd syndromes are distinct. All the words lie in \(O_h\), whose image modulo \(J\) has size exactly \(D_h\).

**Uniform syndrome bound.** If a specified assignment has a completion with probability \(\delta>0\) at a uniform odd syndrome, then \(M\le (2n/Q)^{d-s}/\delta\). Indeed the filler choices hit at most \((2n/Q)^{d-s}\) residues. More generally, if the maximum point probability is at most \(b/M\), multiply this upper bound by \(b\). A point mass can have \(b=M\). The quotient \(R/J\) is the actual image, including redundancies in the written checks. Uniform sampling in a larger codomain can only decrease the probability of success.

Combining either lane bound with this estimate gives, in natural logarithms,

\[
 2\log D_h-\log M\ \ge\
 2\log L_h-(d-s)\log(2n/Q)+\log(\delta/b). \tag{1}
\]

For the first bound the right hand side is at least \((a+s-2)\log(n/Q)-(d-s)\log2+\log(\delta/b)\). If \(Q=\Theta(d^2)\), \(a=\Theta(d)\), one can take the largest dyadic \(h\le Q/t\), of order \(d\).

The second bound reaches larger sibling groups. For the one-sided layout \(d/3\le a\le d\), \(d\le n^{1/100}\), \(Q=\Theta(d^2)\), take \(h\) the largest dyadic integer at most \(n^{1/8}\). For all sufficiently large \(n,d\) we have \(Q\mid h\), \(t\le d\), and
\(\log\binom{n/h}{t}\ge t\log(n/(ht))\ge (173/200)t\log n\).
Since \(2t\ge 4d/3-2\), the right hand side of (1) is \(\Omega(d\log n)\) at constant \(\delta\) and \(b=1\).

## Exactly which prime powers contribute

For each lower odd prime ideal \(\mathfrak q\) below \(J\), write \(e_P=v_P(J)\) at every prime above it, assigning omitted primes zero. The extension is unramified and Galois at \(\mathfrak q\). Its \(h/f_\mathfrak q\) upper primes have common relative residue degree \(f_\mathfrak q\). An element of \(F_h\) has the same valuation upstairs as downstairs. Hence

\[
 v_\mathfrak q(J\cap O_h)=\max_{P\mid\mathfrak q}e_P,\qquad
 \log M=\sum_\mathfrak q f_\mathfrak q
     \Big(\sum_{P\mid\mathfrak q}e_P\Big)\log N\mathfrak q.
\]

In particular the left hand side of (1) is exactly

\[
 \sum_\mathfrak q
 \left(2\max_{P\mid\mathfrak q}e_P-
      f_\mathfrak q\sum_{P\mid\mathfrak q}e_P\right)\log N\mathfrak q .
 \tag{2}
\]

A positive term requires \(f_\mathfrak q=1\) and one exponent strictly exceeding the sum of its siblings' exponents. Its contribution is exactly the excess times \(\log N\mathfrak q\). The sum of these positive contributions must cover (1), even if the checks also contain many balanced powers or primes of higher residue degree. For \(h\asymp n^{1/8}\) above, each positive term requires concentration among \(\Theta(n^{1/8})\) siblings.

For \(h>1\) the rational characteristics of those primes obey a splitting condition. The Galois element \(\tau=1+n\bmod 2n\) sends \(X\) to \(-X\) and fixes \(F_h\). At \(p\) the decomposition group is \(\langle p\bmod 2n\rangle\); relative degree one requires its intersection with the subgroup fixing \(F_h\) to be trivial. If \(p\) has order at least four, the involution in this cyclic group is an odd square, hence is \(1\bmod8\). Of the three nontrivial involutions \(1+n,-1,n-1\bmod 2n\), only \(1+n\) is \(1\bmod8\). The class \(1+n\) itself also generates a group containing \(\tau\). Thus only \(p\equiv1,-1,n-1\bmod 2n\) can have relative degree one. All satisfy \(p\equiv\pm1\bmod n\). When \(n/h\ge2\), these three classes do have relative degree one, since the latter two induce complex conjugation on \(F_h\). When \(F_h=\mathbb Q\), only \(p\equiv1\bmod 2n\) works.

## A bound for each fixed affine syndrome

Assume \(h\mid d\). Write \(K_{\rm sep}=(K\cap O_h)R\). Because \(R=\bigoplus_{j<h}X^j O_h\), each coset of \(K_{\rm sep}\) is a product of single-lane cosets. One coset of \(K\) is the disjoint union of

\[
 W_h=[K:K_{\rm sep}]=D_h^h/M
\]

such products. Indeed \(1-X^Q\in O_h\), so the dyadic factor already extends. The odd index is \([R:(J\cap O_h)R]/[R:J]\). The \(d\) occupied classes are balanced across the \(h\) lanes because \(c_i\equiv i\bmod d\). Every projected floor word thus has squared norm \(d/h\). Within one product coset the difference of two choices in a single lane, supported on that lane alone, lies in \(K\).

At \(h=2\) write \(\mu=\mu(K)\). For \(T\) distinct choices in one lane the pair-distance identity gives

\[
 \tbinom T2\,\mu\ \le\
 T\sum_i\|v_i\|^2-\Big\|\sum_i v_i\Big\|^2\ \le T^2d/2.
\]

Hence every affine syndrome contains at most \(W_2\lfloor\mu/(\mu-d)\rfloor^2\) floor words. By (2), \(\log W_2=\sum_{\mathfrak q\ {\rm split}}|e_P-e_{\tau P}|\log N\mathfrak q\), counting each split pair once. If \(J=\tau J\), then \(W_2=1\), so the bound is at most nine when \(a>d/3\). For \(4\le h\mid d\), two choices in one lane have squared distance at most \(4d/h\le d<\mu\), so each full affine syndrome contains at most \(W_h\) floor words. These pointwise bounds apply even to deliberately planted offsets, graph-dependent checks, and further restrictions on the allowed words. They imply the corresponding bound on the number of distinct assignments represented by one offset. Equation (1) additionally uses a bound on the largest syndrome probability.

## Additional dyadic checks and input cost

Put \(\pi=1-X\). Adding any homogeneous dyadic ideal changes the common dyadic exponent from \(Q\) to \(E\ge Q\), giving \(K=\pi^EJ\) up to units. For \(Q\le E<n\), let \(Q_0,Q_1\) be the two powers of two immediately bracketing \(E\), both equal to \(E\) when it is a power of two. The identity \((1-X^{Q_0})R=\pi^{Q_0}R\) shows that a specified \(\pi^E\)-coset fixes every block parity modulo \(Q_0\). The distinct classes \(c_i\bmod Q\) have disjoint refinements modulo \(Q_0\). In a nonempty dyadic fiber each filler must therefore use a single class modulo \(Q_0\) and has at most \(2n/Q_0\) choices. For the injections use \(Q_1\) in place of \(Q\), since congruence modulo \(\pi^{Q_1}\) implies congruence modulo \(\pi^E\). Thus (1) uses \(L_h(Q_1)\) and the upper alphabet \(2n/Q_0\), under the stated uniform or largest-point-mass condition given the dyadic offset. The ratio \(Q_1/Q_0\le2\) costs at most \(O(d)\) in the first-range logarithmic comparison when \(a=O(d)\). Large \(E\) can also reduce both alphabets and the available lane scales. At \(E\ge n\) the dyadic coset fixes the entire binary support, since \(\pi^nR=2R\). Two different positive positional payloads cannot then share that coset.

The pointwise count holds at arbitrary \(E\) with the exact factor \(W_h=2^{h\lceil E/h\rceil-E}D_h^h/M\). Indeed total ramification makes the contraction of \(\pi^ER\) to \(O_h\) have lower dyadic exponent \(\lceil E/h\rceil\). Neither the lane radii nor the distance estimate changes.

Given an ordinary integer basis of \(J\), compute \(M\) by determinant. Imposing zeros outside indices divisible by \(h\) gives \(J\cap O_h\) by integer kernel and Hermite normal form. Its determinant in the power basis of \(O_h\) gives \(D_h\). If \(K\) alone is given, saturate by \(2\) to recover \(J\); the number of strict enlargement steps is at most the bit length of \([R:K]\), and \(E=v_2([R:K])\). The same integer methods find the actual kernel and image size of a written system of modular checks. The indices at every dyadic scale are computable deterministically in polynomial time in the ordinary written input length; no prime factorization is needed. Formula (2) interprets the resulting integers. Smith form enumerates the \(W_h\) product cosets with polynomial work per coset. The pointwise count gives no search cost for a closest vector inside a single lane.

The [earlier lane argument](BLOCK_FLOOR_COMPLEXITY_CONSEQUENCES.md) treats exact descent and the need for at least one prime splitting at the last step. The [odd-fiber list decoder](ODD_FIBER_RANK_AND_FLOOR_LISTS.md) exploits almost complete fibers. The [prime-supply audit](BLOCK_FLOOR_PRIME_SUPPLY_AUDIT.md) prices consecutive Lee moments. Here the necessary concentration at each scale follows from the actual quotient of any mixed odd ideal supporting this particular floor and homogeneous gap. One large rational prime could pay the entire excess. No upper bound on the smallest contributing prime, or prime-supply necessity for a different hardness reduction, follows.
