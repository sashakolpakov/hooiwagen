# Searching the native physical shell with rounded modular checks

When appending a common suffix preserves prefix priority, a later exact decision procedure truncates the large-modulus search after the first distinct labels. It can also learn a comparison of conjugate readings that exposes a native witness early. [Selecting a native word by its place in an ordered search](NATIVE_PROJECTIVE_KEY_SEARCH.md)

At a specified energy threshold on the rank-one split-prime input, an exact decision and witness search uses \(O(\log n+\log p)\) physical shell queries. Each empty query gives a new quadratic constraint satisfied by every rotation of a putative native witness. After at most \(16\lceil\log_2(2n)\rceil\) such constraints the search has a certificate of emptiness. A nonempty query either returns a native word or reveals a foreign residue the next query can exclude. The unresolved cost is the size of the auxiliary residue table, which can reach \(p\). On the native range \(p<2^n\), two distinct binary words share a residue, giving a nonzero difference of squared norm at most \(n\). Trying energies \(1,\ldots,n\) adds at most a factor \(n\) to the price count for exact SVP. The adaptive argument is in [An adaptive sequence of cuts with a finite end point](#an-adaptive-sequence-of-cuts-with-a-finite-end-point).

Let the native congruence be σ(x)=∑ω^j x_j mod p, and let X be an input-priced physical shell or slice of n integer coordinates with squared norm at most B≥1. Assume that p is an odd prime, ω has order 2n, and the coefficient metric is Euclidean. Write N=|X|. Throughout one may exclude the zero word from X. For each auxiliary modulus q≥2 choose independently a uniform κ in Fp. At coordinate j stochastically round q·center_p(κω^j)/p to the two adjacent integers with probabilities giving that mean. Round independently at the different coordinates and rows. Write R(x) for the resulting integral row applied to x, reduced modulo q. All random choices can be made with exact uniform integers modulo p. The auxiliary moduli may be fixed pairwise coprime integers. The argument uses the independence of the sampled multipliers and roundings.

For fixed x, before reduction the integral reading differs from a real representative of qκσ(x)/p modulo q by a centered error E. Conditional on κ, the independent errors have variances summing to at most B/4 and each error has range length |x_j|. The exponential moment bound for a centered variable in an interval of length d is exp(t²d²/8), by convexity of exp or by bounding the tilted variance by d²/4 and integrating twice. Hence
$$
 Pr(|E|>v\mid κ)\le 2e^{-2v^2/B}.
$$
These bounds require zero knowledge of the support and signs.

For a native x, D=|center_q R(x)| satisfies D≤|E|. For a foreign x, the unrounded phase is uniform on the p equally spaced points of the circle of length q; conditional on that phase use the same tail bound. For any nonincreasing function g taking values in [0,1], the distance d of a uniform grid point from zero satisfies E g(d)≤1/p+(2/q)∫₀^∞ g(u)du, since Pr(d≤t)≤1/p+2t/q. In particular
$$
 \Pr(D\le w)\le 1/p+(2/q)(w+\sqrt{\pi B/2})
$$
by the conditional bound min(1,2 exp(−2(d−w)₊²/B)). Replacing the band by the weight exp(−D²/B) and integrating w gives
$$
 \mathbb E e^{-D^2/B}\le 1/p+C\sqrt B/q,\qquad C=\sqrt\pi+\sqrt{2\pi}.
$$

Take k independent rows. Retain exactly the full physical words such that the sum of the k squared centered readings is at most kB. In a parity split x=u(X²)+Xv(X²), every coordinate of that sum is a function of the sum of both auxiliary block readings. All choices of both blocks are included. For each true x the acceptance probability is at least 3/4 by the variance bound and Markov. Every foreign word passes with probability at most
$$
 s=\min(1,e^k\textstyle\prod_i (1/p+C\sqrt B/q_i)).
$$
Indeed passing makes the product of the k exponential weights at least exp(−k). This proves a joint ball criterion with square-root energy scaling, without a bound on the worst of the k roundings of a minimum.

Let Q=∏q_i. Exact suffix counting in energy, the CRT residues, and any previously priced slice state, followed by reversible unranking, prepares the uniform superposition on accepted physical words whenever this set is nonempty. The gate count includes Q poly(n,B,log p) per construction for fixed energy-only slices, up to polynomial bit and approximation factors; one can define suffix counts with the whole final-ball indicator as the terminal values in any fixed initial CRT state, avoiding a sum over Q final bins at each digit. A padded sequential scan of the classical Q table implements an addressed lookup without a QRAM assumption. An empty set gives a fixed flagged fallback. The Q product is charged even though the final ball is small. If X is the first shell and contains K>0 true words, write T for the number of them retained and Z for total retained. Taking T/Z=0 when Z=0 yields
$$
 \mathbb E[T/Z]\ge (\mathbb E T)^2/(\mathbb E[TZ])
     \ge (9/16)K/[K+(N-K)s],
$$
since T≤K. This is unconditional positive overlap on a compact, input-selected boundary. Exact p membership of the output can be enforced by a reversible physical embedding: write t=center_p σ(x), and output x+(Ap−1)t e₀ for any integer A>2√B+2. Division of its first coordinate by Ap−1 and rounding recovers t, so the other registers can be erased. Every native input is fixed, and foreign images cost more than B. This embedding allows high-energy outputs away from the first shell.

The preparation cost includes the joint residue table at the specified threshold.

## Pricing a slice with few predecessors at each residue

At an exact shell or slice fix a priced candidate order. Let H be the number of distinct foreign residues preceding the first native candidate and F the maximum number of predecessors of a single residue. If none is native, use all candidates. These are complexity parameters only. Set w=ceil(2√B) and P_F=2(w+t₀+B/(4t₀)) with t₀=√((B/2)ln(2 max(F,1))). A given residue r with up to F candidate words has all their unrounded phases equal. A union bound conditional on κ bounds the chance at least one passes by min(1,2F exp(−2(d−w)₊²/B)). Integrating in d as above, splitting the tail at t₀, gives ≤1/p+P_F/q. No independence between those predecessor words is required. A fixed native word misses its band with probability at most 2 exp(−8). The slice pricer returns one attained word with shortest order among those passing, or empty. If H(1/p+P_F/q)≤1/16, one trial returns a true word with probability at least 1−1/16−2 exp(−8) on a positive slice, and returns empty with probability at least 15/16 on an empty one.

For unknown H,F double q from min(p,ceil(4√B)) until p, capping there and using the original exact modular DP at p. At each q<p repeat R independent trial prices. Return any verified native YES. Declare NO when strictly more than half of R prices are empty, else double. If any true word exists an empty price requires its miss, so a binomial tail and union bound over ≤2+log₂p rounds make the false-NO probability ≤δ for R=O(log((2+log p)/δ)). On a negative slice no false YES is possible. For H<p/32 any q≥32 max(1,H)P_F in this schedule has failure-to-terminate probability exponentially small in R on either type of slice. On positive slices this follows by repeated correct YES; on negative slices it follows by the majority-empty threshold. Conditional independence for fresh rounds still holds after failure. Thus the geometric dyadic tail pays at most a constant factor beyond the first such q. If H≥p/32, the exact p cap already has the claimed cost. The expected total sum of table moduli is
$$
 O\big(R\min(p,(1+H)\sqrt{B\log(2+F)})\big).
$$
Costs per modulus are those of an ordinary single-row dynamic program, O(n (1+B)^{3/2}) transitions for ordinary energy slices plus polynomial bit factors. The original deterministic rounded-row guarantee is O((1+H) B) for the corresponding modulus cost and has stronger preservation of every native word; combine schedules as desired. At low log F this is a total cost improvement on entire high-dimensional slices. On a source restricted to a physical ball of squared radius ≤aµ with a<1/2, each residue has at most 1/(1−2a) words by the pairwise squared-distance identity, including at arbitrary translated centres. One still charges the inherited restrictions and the actual H. On an unrestricted dense native first shell neither H nor log F has a proved helpful uniform bound.

## Deterministic coverage and an emptiness certificate

For any fixed input multipliers κ_i, there is a joint rounding menu of at most s² choices, covering every native word at the same cutoff kB. Choose a prime s≥max(nk,√B,2), bounded by twice this quantity up to integer rounding, and index the nk row/site pairs by distinct z in Fs. For a desired fraction α in [0,1], take a threshold integer j nearest sα. The rounding mask indexed by (a,c) in Fs² rounds upward exactly when the representative of az+c in {0,…,s−1} is below j. Across distinct sites these increments are pairwise independent for a uniform mask. A row error at f of squared norm at most B now has variance ≤B/4 and mean of magnitude ≤B/(2s). Its expected square is ≤B/2. At least half the s² masks therefore retain each affordable native point in the collective ball. This is a deterministic cover for every prescribed κ_i simultaneously; the probability estimate for foreign points above uses independently rounded rows. A version with independent pairwise masks per row uses s^{2k} choices. Within each such row, Chebyshev and the grid integral still give O(√B/q+1/p) foreign band bounds averaged over the uniform multipliers and masks at width O(√B); independence across the row masks supports the collective Laplace estimate with a changed absolute constant.

There is also a directly checkable NO certificate from independently empty row DPs. If the price in band w for a single row is empty, any native f in X must have |⟨e_i,f⟩|>w, where e_i is the written rational difference of this rounded row and its unrounded lift q_i·center_p(κ_iω^j)/p. Thus any set A of empty rows certifies the entire X free of native words whenever B·Σ_{i∈A}e_i e_iᵀ ≼ |A|w² Id and A is nonempty. Compute the rational PSD comparison in the original metric. This requires no independence, and a failed comparison is inconclusive.


## Zero-error decisions using the actual ring symmetry

Let \(X\) be a rotation-invariant shell or ball, \(J\) the negacyclic shift, and \(w=\lceil4\sqrt B\rceil\). The candidate order is fixed before the fresh draws and can be arbitrary if its price with an added residue counter is available. Draw \(R\) independent stochastic rows with rational errors \(e_i\). Write \(A\) for the indices returning empty. The exact rational test
\[
 A\ne\varnothing,\qquad
 B\,G_A\preceq n|A|w^2 I,\qquad
 G_A=\sum_{i\in A}\sum_{j=0}^{n-1}J^j e_i e_i^\top(J^j)^\top
\]
certifies a negative query. Indeed a native \(x\in X\) would have \(|e_i\cdot J^{-j}x|>w\) at every indicated rotation, since its unrounded phase is zero modulo the auxiliary modulus and every rotation belongs to \(X\). Summing squares contradicts the test. One empty price pays for all its rotations. Emptiness refers to a dynamic program over actual physical words.

For an \(n\)th root \(\zeta\) of \(-1\), put \(e(\zeta)=\sum_j e_j\zeta^j\). The eigenvalues of the orbit Gram of one row are \(|e(\zeta)|^2\), by Fourier orthogonality. Applying the scalar tail bound to real and imaginary parts gives
\[
 \Pr(|e(\zeta)|^2/n>v)\le4e^{-v},\qquad
 \mathbb E\exp(|e(\zeta)|^2/(2n))\le5 .
\]
Thus the probability that the sum of all \(R\) orbit Grams has largest eigenvalue exceeding \(8nR\) is at most \(n(5e^{-4})^R\). With \(R=C\lceil\log(2n)\rceil\) for a sufficiently large absolute constant \(C\), at a modulus satisfying the predecessor bound above with \(P_F\) evaluated at the current width the following holds. On a negative query, with probability greater than \(3/4\) at least half the tables are empty and \(G_A\preceq 8nR I\). Then the exact test passes. On a positive query a verified witness is found with probability greater than \(3/4\). These probabilities control runtime only.

Double from \(\min(p,\lceil4\sqrt B\rceil)\) and use the exact native table at \(p\). At every earlier stage return only a verified witness or a checked certificate. The same geometric tail as in the thin-fiber price gives an **exact decision and witness** at expected total table modulus
\[
 O\!\left(\log(2n)\min\{p,(1+H)\sqrt{B\log(2+F)}\}\right).
\]
Price the rational matrix arithmetic as well. It costs polynomially many bit operations in \(n,\log(pqB)\) per batch. For a fixed slice breaking rotation symmetry, one can instead use the ordinary Gram sum of \(R=O(n)\) independent empty-price tests. A Euclidean \(1/4\)-net of at most \(9^n\) points and \(\mathbb E\exp(|e\cdot u|^2)\le3\) for every unit \(u\) bound the failure of \(\|\sum e_i e_i^\top\|\le8R\) by \(9^n(3e^{-4})^R\). This gives the same zero-error reasoning with a factor \(n\) in place of \(\log(2n)\).

## Choosing an asymmetric half before the target is known

Let \(X_0\) be the invariant physical shell or ball being decided. It suffices to price a restricted slice \(X\subset X_0\) if every native \(f\in X_0\) has at least \(\delta n\) of its first \(n\) rotations in \(X\), for a known \(\delta>0\). Use \(w=\lceil4\sqrt{B/\delta}\rceil\). For an empty price, the sum over those rotations alone is greater than \(\delta n w^2\). Thus the exact test is \(B G_A\preceq\delta n|A|w^2 I\), and the preceding spectral argument applies. The predecessor estimates refer only to words in the restricted slice. The expected total table modulus becomes
\[
 O\!\left(\log(2n)\min\{p,(1+H)\sqrt B\,
             (\delta^{-1/2}+\sqrt{\log(2+F)})\}\right).
\]
The slice and the order must support the extra residue counter. An exact query on \(X\) suffices at the cap \(p\) by the coverage hypothesis.

In the actual even/odd tower split, price only words whose even half has energy at most that of the odd half. Each rotation by one site interchanges the two energies, so \(\delta=1/2\) works for every word. The DP tracks the two exact partial energies and enforces the original rounded reading of their sum. This cuts the child-energy choices before either word is known. Both physical halves still enter feasibility.

Suppose a completed empty price \(i\) imposed a physical window \(x^\top Q_i x\le t_i\) as well as its rounded band of width \(w_i\), where \(Q_i\succeq0\) is rational and \(t_i,w_i>0\). For any native \(x\in X_0\), at each rotation either its window or its rounded band would have failed. In the latter case the squared rounding error exceeds \(w_i^2\). Put
\[
 D_i=\sum_{j=0}^{n-1}J^j
   (Q_i/t_i+e_i e_i^\top/w_i^2)(J^j)^\top .
\]
For any nonnegative rational weights \(\lambda_i\) with positive sum, every surviving native vector satisfies
\[
 x^\top\Big(\sum_i\lambda_i D_i\Big)x>n\sum_i\lambda_i .
\]
This is a cut in the original physical coordinates from the actual empty prices, valid also if the windows were chosen after previous prices. If \(B\sum_i\lambda_iD_i\preceq n(\sum_i\lambda_i)I\), it certifies emptiness of the whole query. A bound on the volume decrease or the cost of searching the surviving directions would require another argument.

## An adaptive sequence of cuts with a finite end point

There is a stronger guarantee for the number of empty physical prices. It holds even when the multiplier and the auxiliary modulus for each trial are chosen from all earlier answers. Start with \(W=I\), and for a rounding error \(e\) form
\[
 A=\frac{1}{n}\sum_{j=0}^{n-1}J^j e e^\top (J^j)^\top,\qquad
 \eta=1/32,\qquad M(A)=(I+\eta A/n)^n .
\]
Resample the rounding until \(\operatorname{tr}(WM(A))\le(1+\eta)\operatorname{tr}W\). Price the resulting actual physical band with \(w=\lceil2\sqrt B\rceil\). If it is empty, save \(A\) and update \(W\leftarrow WM(A)\). Leave \(W\) unchanged on a foreign reply. All these real symmetric orbit matrices are diagonal in the same Fourier basis. Their products in the update are rational positive definite.

**Cost of obtaining a row.** Conditional on any multiplier, a Fourier eigenvalue \(a=|e(\zeta)|^2/n\) of \(A\) has mean at most \(1/4\) and tail at most \(4e^{-v}\) above \(v\). Its moments of degree \(j\ge2\) are at most \(4j!\). Consequently
\[
 \mathbb E(e^{\eta a}-1)
 \le \eta\left(\tfrac14+\frac{4\eta}{1-\eta}\right)<0.38\eta .
\]
The scalar polynomial \(M(a)\le e^{\eta a}\). The normalized eigenvalues of the previously computed \(W\) are fixed probability weights, so Markov's inequality gives acceptance probability greater than \(0.62\) for every multiplier, even conditional on the entire history. The comparison uses rational arithmetic. There is no Fourier approximation in the row selection.

**What the cuts prove.** On an empty price, any native \(f\) in the invariant query must satisfy \(f^\top A f>w^2\). At every empty update the trace grows by at most \(1+\eta\). Since \(0\le a\le\|e\|^2\le n\), one has \(\log M(a)\ge a/33\). After \(k\) empty updates this gives simultaneously in every Fourier direction
\[
 \lambda_{\max}\Big(\sum_{i=1}^k A_i\Big)
 \le33\log\operatorname{tr}W
 \le33\log n+(33/32)k .
\]
At \(k=16\lceil\log_2(2n)\rceil\) the right side is at most \(4k\). Thus \(B\sum_i A_i\preceq kw^2 I\) certifies that the entire physical query is empty. The test may succeed earlier. For an orientation slice of guaranteed density \(\delta\), replace the width by \(\lceil2\sqrt{B/\delta}\rceil\) and test \(B\sum A_i\preceq k\delta w^2I\). Numerators of unnormalized matrix products have polynomial bit length: the rational error entries have common denominator \(p\) and absolute value below one. Taking the \(n\)th power and multiplying \(k\) factors uses \(O(nk(\log p+\log(2n)))\) bits per entry after clearing explicit common denominators. Thus an adaptive choice of orientations or multipliers does not incur an uncharged precision loss.

There is an exact alternative for the other outcome. On a foreign reply save the actual nonzero prime residue and double \(q\), capped at \(p\). Before the next price choose a uniform nonzero \(\kappa\) subject to \(q|[\kappa z]_p|/p>w+B\) for each previously returned residue \(z\). Every affordable word at any saved residue then fails the band, since its deterministic rounding error has magnitude at most \(\|x\|_1\le B\). Start at \(q=\min(p,\lceil16(w+B+1)\rceil)\). Before the cap, after \(j\) foreign replies the discarded multiplier fraction is at most \(3j(w+B)/q<1/2\), by counting the rejected residues for each \(z\). At the cap use the exact physical price. This version always returns either a witnessed YES or a certified NO. It uses \(O(\log n+\log p)\) physical prices, including every foreign reply. The [callable exact-shell selector and independent replay](../code/experiments/native_adaptive_shell.py) implement this schedule. The cost of **one** price can still grow to a table indexed by \(p\). A uniform quasipolynomial price for the increasingly selective nonempty bands would turn this iteration bound into a total complexity bound on the native family.

## Arbitrary finite coefficient quotients

There is a separate bound when several original checks cannot be replaced by one prime check. Suppose \(M\subset\mathbb Z^d\) is a full-rank coefficient lattice, \(A=\mathbb Z^d/M\), and \(D=|A|\ge2\). For the same fixed physical slice and priced order, let \(H\) count distinct predecessor classes in \(A\). There is an exact, input-only search with expected time
\[
 \mathrm{poly}(d,B,\log D,\text{input bits})\,
 \min\{D,\ q^{O(1+\log(2+H))}\}
\]
for the ordinary digit counters, multiplied by the cost of any extra slice counters. Here \(q\) is polynomial in \(d,B,\log D\). In particular this is quasipolynomial for polynomial numerical \(B\) and quasipolynomial \(1+H\). A full-rank nonfree module in a coefficient realization is included. The numerical energy after any metric conversion must be charged.

Use Smith normal form to sample a uniform character of \(A\) by choosing each cyclic coordinate independently. Write its values on the input basis as \(\alpha_j\in[0,1)\) in turns, and round \(q\alpha_j\) independently as above. For a residue \(z\ne0\), the exact phase is uniform on a grid of size \(\operatorname{ord}(z)\), including when the order is two. This follows by restricting characters to the cyclic subgroup generated by \(z\), or directly from Smith coordinates.

Let \(h_{\max}=2\lceil\log_2(2D)\rceil+16\). Set \(w=\lceil4\sqrt{h_{\max}B}\rceil\) and take an integer \(q\ge 32(w+B+1)\) within a factor two of this lower bound. The deterministic error bound \(|e\cdot x|\le\|x\|_1\le B\) implies that **any** affordable word of a fixed foreign class can pass only if that class's common unrounded phase is within \(w+B\) of zero modulo \(q\). The probability is at most \(1/\operatorname{ord}(z)+2(w+B)/q\le9/16\). Use \(h\) independent characters and require all \(h\) bands in a single word DP. A foreign class has any survivor with probability at most \((9/16)^h\). A fixed native word misses with probability at most \(2h\exp(-2w^2/B)\). Hence once \(H(9/16)^h\le1/16\), a table returns a native witness on a positive query, or an empty answer on a negative query, each with probability at least \(0.93\).

For a batch of \(R=C(d+\log(2q))\) independent joint tables, put all \(h\) error vectors of each empty table into the ordinary Gram sum. A true native point would produce at least \(w^2\) of squared error in each empty table. If half the tables are empty and the sum of all \(hR\) outer products has norm at most \(8hR\), the exact certificate for their empty subset succeeds because \(w^2\ge16hB\). The same net bound gives spectral failure at most \(9^d(3e^{-4})^{hR}\). A binomial tail bounds the probability of fewer than half empty on a negative query. With the displayed \(R\) and sufficiently large \(C\), the probability of continuing a sufficiently large stage is at most \(1/(4q)\). No symmetry assumption on the slice is needed.

Increase \(h\) by one from 1 with fresh batches, switching to the exact Smith-group DP as soon as \(q^h\ge D\). Every stage is capped by \(D\); total table sizes up to the cap form a geometric sum. Beyond the first sufficient stage the cost grows at most by \(q\) per stage while the conditional continuation probability is at most \(1/(4q)\). This proves the claimed expected bound without knowing the predecessor count or occupancies in advance. For energy-first search of a whole ball, small \(H\) can already imply a small sparse exact table. The joint-character result also applies when a pin, score or candidate order keeps \(H\) small while intermediate tables of true group elements are large.

## Exact replays

For \(n=128,p=5{,}233{,}184{,}513,\omega=3{,}567{,}123{,}032\), two predetermined moduli \(127,131\) give 16,637 joint boundary states. An independent signed-site enumeration checks all nonzero native words through energy seven. There are 2,560, all at energy seven. With seed 20261204, 2,556 survive among 32,728,383,172 accepted physical words. The ambient shell contains 12,099,984,537,600 words. The probability of a minimum in the uniform prepared source rises from \(2.12\cdot10^{-10}\) to \(7.81\cdot10^{-8}\). The replay computes the exact counts classically. It also checks pricing on three degree-eight slices against exhaustive physical enumeration. [Native source and thin-fiber replay](../code/experiments/native_rms_filter.py)

A second replay obtains a certified NO at energy two and a verified YES at energy 17 for \(n=8,p=65537,\omega=4\), using final auxiliary moduli 1,536 and 136 respectively. Enumeration of all 384,673 physical words through 17 verifies the first shell and its 16 minima. At the degree-128 input an empty energy-one row fails the ordinary single-row matrix test while all its rotations certify emptiness. [Orbit-Gram decision replay](../code/experiments/native_orbit_price.py)

The adaptive update also has a test where the individual orbit certificates fail. At \(n=64,p=67073,\omega=1266\), use the 128 actual words at energy one. Sixteen distinct empty bands at auxiliary modulus 3,072 were selected from a deliberately constructed menu of legal roundings. Each of the 16 individual full-orbit tests fails. The combined test fails through the fifteenth cut and certifies emptiness at the sixteenth. The replay evaluates the rational updates exactly and records all 187 candidate prices, including discarded trials. Its choice of roundings tests the implication behind the cuts; the stochastic sampling probability comes from the proof. [Adaptive potential replay, requires python-flint](../code/experiments/native_moment_cuts.py)

For the noncyclic version, a rank-two module over \(\mathbb Z[X]/(X^4+1)\) has quotient \((\mathbb Z/65536)^4\oplus\mathbb Z/2\). Three joint checks certify emptiness at energy three; two find a native word of energy four. Independent exhaustive pricing agrees on all 129 table queries, and enumeration finds eight minima. [Noncyclic character replay](../code/experiments/noncyclic_rms_feedback.py)

In the unrestricted first-shell search the counts \(H,F\) depend on the order, and the prepared-state probability includes the full count of surviving foreign words. Bounding these costs from every input, or choosing an order that makes them affordable, remains the target-selection question. [Earlier affine path search](NATIVE_AFFINE_PATH_SEARCH.md)
