# What exhaustive pair closure proves about a minimum

There is a complete version of the artificial-cut search. Start with a symmetric set of additive generators of the original lattice \(L\). Given two words from the pool, construct an integral child \(M\subseteq L\) containing both. Add the child's Voronoi relevant vectors, including those longer than its shortest vector. The [agreement children](ADAPTIVE_AGREEMENT_SEARCH.md) have bounded dimension at fixed ring rank, so this step costs polynomial time per pair. The proof of eventual coverage works even with \(M=L\cap\operatorname{span}_{\mathbb Q}(u,v)\).

## Finite completion with an explicit energy cap

Use the convention that \(v\ne0\) is relevant in \(M\) when \(v,-v\) are the only shortest elements of \(v+2M\). Equivalently every decomposition \(v=a+b\) into nonzero elements of \(M\) has \(\langle a,b\rangle<0\). Indeed \(a-b\) is in the same parity class and \(q(v)-q(a-b)=4\langle a,b\rangle\). Conversely every alternative representative determines the two summands by half its sum and difference with \(v\).

Every \(z\in M\) decomposes into relevant vectors with total squared energy at most \(q(z)\). If \(z\) is nonzero and nonrelevant, split it with nonnegative inner product. Each summand has smaller energy and their energies add to at most \(q(z)\). Recurse using discreteness, and use the empty sum for zero. There are at most \(2(2^d-1)\) signed relevant vectors in dimension \(d\). Compute them by exact convex integer optimization over each nonzero parity class. After finding a shortest representative, test for any other vector besides the two signs at that energy by choosing one differing coordinate and side for each forbidden vector. A known representative and the inverse Gram provide polynomial-bit box bounds. The fixed-dimensional calls include all ties and work for the inherited rational Gram. [Fixed-dimensional bounded integer optimization](https://arxiv.org/abs/1006.4661)

Take an original integer basis \(b_i\) with Gram \(G\) and a squared upper bound \(B\ge\mu(L)\) furnished by a nonzero input vector. Start with the signed basis. Extra initial words through the same cap may be included. Use the cap
\[
 H=\max\left\{\max_i G_{ii},\
       \sum_i \left\lceil\sqrt{B(G^{-1})_{ii}}\right\rceil G_{ii}\right\}.
\]
This bounds the total squared energy of the signed-basis expression of every \(f\) through \(B\). Add only child relevant vectors of energy at most \(H\). The pool is finite. Price each new pair and continue until there are no unpriced pairs.

For any such \(f\), take an expression by terminal pool words minimizing their total squared energy, which is at most \(H\). If two terms have negative inner product, their sum has energy strictly smaller than their total. Replace the pair by its child's relevant decomposition of the sum. All replacement atoms fit the cap, belong to the pool and decrease the expression cost, a contradiction. Thus there is a pairwise nonnegative expression for \(f\). If \(f\) is a global minimum this expression consists of one term, since two would already contribute at least \(2\mu(L)\). The same conclusion holds if \(f\) is globally relevant, by splitting off the first term. The closure therefore supplies a shortest vector and a stopping rule. Its general packing bound \((1+2\sqrt{H/\mu(L)})^{\dim L}\) for the pool need not be quasipolynomial.

A different search can stop earlier by testing all straight-line derivations of bounded size. With \(N_0\) initial words, choosing parents, one of a fixed number of children, and a signed relevant output at each of \(t\) operations costs at most \([C_s(N_0+t)^2]^t\operatorname{poly}(S,t)\) at fixed ring rank with the cap \(H\). Root rotations can be tried for another \(O(n^2)\) factor per operation. Terminal closure proves finite existence, while a small operation count for a minimum would give a much stronger runtime. Charging the number of operations accounts for joins between two previously separate histories.

With a known relevant list in a finite-index ambient lattice, a [midpoint search](MIDPOINT_FACET_SEARCH.md) selects matching pairs by quotient label and gives a total bound in terms of the actual midpoint ball.

## A quantitative derivation bound independent of metric height

Suppose a global minimum \(f\) has an expression in the signed starting pool of total squared energy \(U_0\le K\mu\), where \(\mu=q(f)\). For a current expression of \(m\ge2\) terms and total \(U\), the average of \(2\langle u,v\rangle\) over its unordered pairs is \((\mu-U)/\binom m2\). Since \(U\ge m\mu\), one pair reduces total energy by at least \(2U/m^2\ge2\mu^2/U\) when replaced by its child's relevant decomposition. Thus \(U^2\) falls by at least \(2\mu^2\) at each replacement. In at most \(K^2/2\) pair queries the expression has one term, the sought minimum. A query makes its whole bounded-size relevant list available. The proof chooses pairs existentially. The derivation search above charges for guessing them. If each gate returns only one word, repeat the query once for each distinct replacement atom used, an additional factor bounded in terms of the ring rank. There is a simpler search when \(K\) is small. Each starting atom costs at least \(\mu\), so trying all sums of at most \(\lfloor K\rfloor\) signed atoms recovers the minimum in \((1+N_0)^{\lfloor K\rfloor}\operatorname{poly}(S,K)\) time under this promise. The pair argument supplies a separate guarantee about the length of a derivation using the actual child lists.

There is an input-only preparation guaranteeing \(K=D^{O_s(1)}\) for **every** minimum, \(D=sn\), even when the metric entries have very large bit length. This supplies a polynomial operation bound for the full class. Searching all those operations still exceeds the desired time.

1. Run [theorem B(b)](PUBLISHED_BOUNDARY.md) on the primal lattice. Sort its independent words by length \(\ell_i\); then \(\ell_i\le\Phi_D\lambda_i(L)\) still holds, since at least \(i\) original outputs obey that upper bound. Set \(a\) equal to the first word and start with its \(K_{\rm field}=\mathbb Q(\zeta_{2n})\)-span and length bound \(T=\ell_1\). A chosen set of field-independent words and their root rotations gives a rationally independent frame of length at most \(T\) in this space. If the space has integer dimension \(d<D\) and \(\ell_{d+1}>\Phi_D T\), then \(\lambda_{d+1}(L)>T\). Every vector of length at most \(T\) is already in the space. Otherwise some word among the first \(d+1\) lies outside, so adjoin it and increase \(T\) to the larger of the old bound and its length. Each enlargement adds a field dimension. One can use the integer \(16D\) everywhere in place of \(\Phi_D\). After at most \(s\) choices, intersect the final rational span with \(L\) to obtain \(L_0\), with all minima and a full frame in \(L_0\) of length \(T\le(16D)^s\sqrt\mu\).
2. Build a well-conditioned **sublattice** of \(L_0\). Put \(C=4d^2T\), now using the final \(d=\dim L_0\). Orthogonalize a rational basis of the span with the original rational Gram. Multiply each orthogonal vector by a power of two to give its length in \([C,2C)\), using squared rational comparisons. Round each resulting target in the coordinates of the short independent frame. This gives \(d\) actual columns of \(L_0\). Each rounding error has length at most \(dT/2\); the operator norm of the combined error is at most \(d^{3/2}T/2\). Hence the column map \(A\), from standard Euclidean coordinates to the physical span, has singular values in \([C/2,3C]\). All coordinates and rounding steps have polynomial bit size. Write \(N=[L_0:A\mathbb Z^d]\). Minkowski's first theorem gives \(\det L_0\ge(\sqrt\mu/\sqrt d)^d\) in covolume notation. It follows that \(\log(2N)=O_s(D\log(2D))\).
3. Take an actual additive basis \(b_i\) of \(L_0\). For each \(0\le j<\lceil\log_2 N\rceil\), center \(2^j b_i\) modulo \(A\mathbb Z^d\) by rounding its coordinates in \(A\). Put these representatives, the columns of \(A\), and their negatives in the pool, omitting zeros. Each representative has length at most \(3C\sqrt d/2\). For any minimum \(f\), reduce each of its \(b_i\)-coefficients modulo \(N\), which kills \(L_0/A\mathbb Z^d\). Binary expansion expresses \(f\) modulo the sublattice as a sum of at most \(m_0=d\lceil\log_2 N\rceil\) stored representatives. For the residual \(A\beta\), \(\beta\in\mathbb Z^d\), the singular-value bound gives
   \[
      \|\beta\|_1\le (2\sqrt d/C)\big(\sqrt\mu+3m_0 C\sqrt d/2\big)
                   \le 2\sqrt d+3m_0d .
   \]
   Therefore the total squared energy of this initial signed expression is at most \((35m_0d+20d)C^2=D^{O_s(1)}\mu\). It gives a computable cap \(H\) for the relevant-output search. A numerical lower bound \(\mu\ge q(a)/(16D)^2\) makes the gate budget explicit on the successful preprocessing run. The construction also covers \(N=1\), when the residual alone suffices.

This preparation uses one quasipolynomial zero-error fixed-rank approximation with a reported failure outcome and polynomial exact arithmetic. The gate-count guarantee is for the finite relevant lists returned by each child. If arbitrary vectors of a two-parent span are allowed for free, ordinary summation of a lattice-basis expression already gives a linear operation count. The sublattice and its centered representatives need only have good additive geometry. Each pair is subsequently priced in an actual original child containing it. The degree-16 replay constructs the starting pool before computing the minimum. All 64 minimizing vectors admit the claimed representations both in an HNF basis and after a 150-bit integral shear of that basis. [Exact starting-pool replay](../code/experiments/relevant_pair_budget.gp)

## Keeping the dependence on module rank explicit

Write \(r\) for the module rank and \(D=rn\). In the preparation above,
the retained primal frame has maximum length
\(T\le(16D)^r\sqrt\mu\), the auxiliary sublattice scale is
\(C=4d^2T\), and \(d\le D\). The determinant estimate gives
\(\log(2N)=O(rD\log(2D))\), so the number of centered binary
representatives, and the quotient-expression length bound, obey

\[
 m_0=O(rD^2\log(2D)),\qquad
 N_0=O(rD^2\log(2D)).
\]

The displayed energy estimate \((35m_0d+20d)C^2\) therefore gives

\[
 K\le O(rD^7\log(2D))\,(16D)^{2r}.
\]

There are at most \(K^2/2\) existential pair queries. If one gate must
name only one output, the relevant list in a child of dimension at most
\(12r\) costs an additional \(2^{O(r)}\) gates. Consequently a safe
uniform bound for a successful relevant-word derivation is

\[
 2^{O(r)}(16D)^{4r}D^{O(1)}=D^{O(r+1)}.                    \tag{R}
\]

The factor \(16^{4r}\) is retained rather than absorbed into a
rank-independent polynomial in \(D\). For growing \(r\), the sharper
notation \(D^{4r+O(1)}\) does not follow just by dropping that factor.

At polylogarithmic module rank, (R) is a quasipolynomial *number of
gates*. Exhaustively guessing those gates still does not give
quasipolynomial total time. The
[explicit endpoint bounds](AGREEMENT_DERIVATIONS.md#explicit-dependence-on-the-module-rank)
instead give quasipolynomial processing for polylogarithmic operation
count or history-wide span, with their own input-menu costs charged.
No such uniform compression of (R) is proved here.

## Exponentially many relevant vectors below twice the native minimum

The obstruction to computing a whole relevant pool occurs already for rank-one split-prime ideals with the original coefficient norm. Put \(2^{n/4}\le p<2^{n/4+1}\), \(p=1\bmod 2n\), and \(P=(p,X-\omega)\) as usual. For almost all such primes as dyadic \(n\) grows, every choice of \(\omega\) has at least
\[
                  2^{(.000006-o(1))n}
\]
distinct signed relevant vectors of squared energy below \(1.99\mu(P)\).

For the lower bound on \(\mu(P)\), let \(z=1/57\). The number of coefficient words through squared energy \(0.034n\) is at most
\[
  \left[57^{.034}\left(1+2z+\frac{2z^4}{1-z^5}\right)\right]^n<2^{.249n}.
\]
The theta-series tail uses \((j+1)^2-j^2\ge5\) for \(j\ge2\). The strict numerical inequality follows by raising to the 1000th power and comparing rational integers. Each nonzero word in this ball has norm of absolute value at most \((.034n)^{n/2}\), so it accounts for \(O(\log n)\) native primes. Comparing with the split-prime count gives \(\mu(P)>.034n\) off an exponentially small fraction of primes, simultaneously for all their primitive roots. [Prime-count and divisibility argument](RAMIFIED_BLOCK_TRANSFER.md)

For the upper shell use the certified [finite harmonic code bound](FINITE_HARMONIC_JOIN.md). Among signed words of weight \(k=\lceil.035073n\rceil\) one evaluation bucket has \(N\ge 2^{(.004299-o(1))n}\) words. Choose an inclusion-maximal subset whose normalized pairwise inner products are at most \(.0363\). Its size is at most \(A=2^{(.004293+o(1))n}\). Every word outside this subset has normalized inner product greater than \(.0363\) with one of its members. Assign each word to one such center and each center to itself. Some center receives at least \(N/A\) words. Their nonzero differences from that single center are distinct, lie in \(P\), and have squared energy below \(2k(1-.0363)\le .067600n\) for sufficiently large \(n\). The ratio \(.067600/.034\) is below 1.99. Finally, any nonzero lattice vector of energy below \(2\mu(P)\) is relevant: splitting it into two nonzero terms with nonnegative inner product would cost at least \(2\mu(P)\). Identifying all scalar root rotations divides the count by at most \(2n\). [Certified harmonic constants](../code/experiments/finite_harmonic_join.py)

This shows why listing all near-minimum relevant vectors, or saturating all pairs without an energy cap, cannot give the desired total bound. For a capped closure the terminal-pool argument applies only to vectors whose initial expression cost fits the cap. It also limits what can be required of a prepared pool of polynomial size. A signed pool of size \(N_0\) has at most \((1+N_0)^{\lfloor K\rfloor}\) sums of total energy at most \(K\mu(P)\), since every nonzero term costs at least \(\mu(P)\). Representing this entire near-minimum shell therefore requires \(K=\Omega(n/\log n)\) for some words. A fast search needs a short derivation of just one minimum. [Search through unbounded intermediates without listing the pool](AGREEMENT_DERIVATIONS.md)
