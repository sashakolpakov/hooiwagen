# Can a choice of rotation windows guarantee quasipolynomial search?

For the general rotation-window algorithm using an exact integer projection-image test and a real projected-energy price, the answer is **no**. On a family of rank-one inputs, every choice of quasipolynomially many polylogarithmic-dimensional windows admits exponentially many distinct cycles already below the minimum. The underlying lattice points of those cycles generate the entire input lattice. This also defeats the integer-span cut after intersecting all the windows on a common lift.

There is a separate obstruction if a scalar chart assigns the **exact whole-word energy** by a sum of local quadratic costs. On almost all primes in the same input range, short consecutive label windows, a small residual membership group and a short list of energy lags cannot coexist in such a chart, even after passing to a subideal containing a shortest vector. The joint-channel version includes redundant scalar measurements. For rank one, the positive algorithm below constructs every needed candidate from the original input under the short-range and small-index hypotheses.

## What does a projected-energy window know?

Let $n$ be a dyadic degree, $R=\mathbb Z[X]/(X^n+1)$, and $P=\{f:f(\omega)=0\bmod p\}$ for a root of order $2n$. Use the Euclidean power-basis metric. There are polynomial-bit inputs with

$$
 2^{n/4}\le p<2^{1+n/4},\qquad \mu(P)>n/64.
$$

Here and below $\mu$ is a **squared** length. One way to see the lower bound is to count the nonzero words of squared length at most $n/64$. There are at most $2^{3n/16}$, and each nonzero field norm has only $O(\log n)$ prime divisors of this size. There are $\gg 2^{n/4}/n^2$ split primes in the interval. [Counting proof and input bases](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

A window has a rational matrix of dual rows $A$, requires its label to belong to $A P$, and compares its least **real** lift energy with the threshold $b$. In physical Euclidean coordinates the price of the label $Ax$ is $\|\Pi_Wx\|^2$, where $W$ is the row span. This identity includes ill-conditioned rows. Take any collection of $m$ such windows of rank at most $t$, including the rotated instances used along a cycle. Put

$$
 \|x\|_{\cal W}=\max_W\|\Pi_Wx\|,\qquad
 s=10(\log n+2)p^{1/n},\qquad
 \beta=\frac{2s}{\sqrt\pi}\sqrt{\log(6m)+t\log 5}.
$$

**Uniform covering.** Every translate of $P$ contains a point with $\|x\|_{\cal W}\le\beta$. To prove it, the coefficient shift is an isometry of $P^*$ with irreducible characteristic polynomial. Its canonical lattice filtration is invariant under this shift, so $P^*$ is semistable. Every sublattice of $p^{1/n}P^*$ consequently has covolume at least one. The reverse Minkowski theorem gives $\sum_{0\ne w\in P^*}e^{-\pi s^2\|w\|^2}\le1/2$. [Rank-one semistability](HN_LINE_EXPOSURE.md) · [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

Poisson summation now puts the Gaussian mass, with parameter $s$, of every translate between $s^n/(2p)$ and $3s^n/(2p)$. For a Gaussian draw $Z$ on any one translate and any unit vector $u$, completing the square gives $\mathbb E\exp(\lambda\langle u,Z\rangle)\le 3\exp(s^2\lambda^2/(4\pi))$. Its upper tail at $a$ is at most $3e^{-\pi a^2/s^2}$. A $1/2$-net of a unit sphere of dimension at most $t-1$ has size at most $5^t$. If a projection has length above $\beta$, some net direction has pairing above $\beta/2$. Taking the union over the $m$ nets gives failure probability at most $1/2$. This argument proves existence on every translate, with no sampling-cost assumption.

**Cycle count.** Put $b=\lfloor n/128\rfloor$ and $k=\lfloor\sqrt b/\beta\rfloor$. For sufficiently large $n$ with $t,\log m$ polylogarithmic, $k\ge2$. In each of the $k^n$ cosets $a+kP\subset P$, apply uniform covering to $a/k+P$ and multiply the resulting representative by $k$. This produces $k^n$ distinct actual points of $P$ with $\|x\|_{\cal W}^2\le b$. All pass every integer-image test. Each pairing with a row $v$ is bounded by $\|v\|\sqrt b$, so they also pass the frame's Cauchy alphabet cap through its incumbent. An injective full rotation frame gives distinct signed cycles. Even deleting the zero cycle leaves

$$
 N(b)\ge k^n-1=\exp\big((1/2-o(1))n\log n\big)
$$

as a lower bound in this regime. Every nonzero point counted here has true energy above $b$. The proof applies after the collection of windows has been chosen from the input. A quasipolynomial number of different frames can be imposed together on the same point.

**Integer-span cut.** Fix any $v\in P$. Subdivide the segment from zero to $v$ into steps of window seminorm at most $\epsilon>0$. Keep the two endpoints and round each intermediate subdivision point to $P$ with error at most $\beta$ in that seminorm, by the covering statement. Consecutive rounded points differ by elements of $P$ of window seminorm at most $2\beta+\epsilon$. Their sum is $v$. For large $n$, $2\beta+\epsilon<\sqrt b$. Thus even the **common** surviving physical points generate $P$. Passing to the integer span of all walks and pulling back to $P$ gives exactly $P$. Taking a different window after this test cannot force a strict index increase.

The same argument controls integer spans of polynomial features. Take a finite generating set of $P$ from the short differences just constructed. For a polynomial map of degree at most $d$, the multivariate Newton expansion on integer combinations of the generators expresses every value as an integral affine combination of values on sums of at most $d$ generators. Finite differences use only such sums, and the binomial polynomials take integer values also at negative integers. If zero is excluded, its value is an integral affine combination of the values at $g,2g,\ldots,(d+1)g$ for any nonzero generator $g$. Consequently the full affine value span survives whenever $(d+1)(2\beta+\epsilon)\le\sqrt b$. This concerns integral span constraints. Positivity, exact physical energy and selection of only some minimizing vectors are stronger requirements.

## Can an exact additive energy and a small membership group repair the scalar chart?

Consider any integral ideal $L\subseteq P$ containing a nonzero word $f$ with $q(f)\le B$. This allows previous cuts to restrict the ideal. Suppose a scalar label map, with the usual reversal of label order absorbed in the coordinates, has $J=\gamma L\subseteq R$ and maps $f$ to $y=\gamma f$ with integer coefficients bounded by $H$. First assume $B,H\le n^{O(1)}$. Let $\Lambda_j$ be the image of $J$ on its first $j$ consecutive coefficients. Define $C_t\subseteq R$ by requiring every signed rotation's first $t$ coefficients to lie in $\Lambda_t$. It is an integral ideal containing $J$.

Suppose the true energy $q(y/\gamma)$ is a linear combination of at most $s_0$ signed cyclic autocorrelations of $y$, as a quadratic form on $J$. The lag choices may depend on the input. Include lag zero among the recorded features. Write $M=[C_t:J]$, the order of the residual membership group. For $t\le n/2$, the number of primes in the native interval admitting any such chart with these caps is at most

$$
    \exp\big(O((t+s_0+1)\log n+\log(2M))\big).
$$

The conclusion also applies if the exact energy is given on the full ideal $J$ by a sum of *arbitrary* position-dependent functions of consecutive width-$t$ windows. To see this let $d=[R:J]$, so $d e_i,d e_j\in J$ for any coefficient basis vectors. Evaluate the mixed difference of the sum at $0,d e_i,d e_j,d(e_i+e_j)$. If no window sees both positions, each summand contributes zero. The true quadratic form contributes $2d^2G_{ij}$, forcing $G_{ij}=0$. Scalar-action invariance makes the remaining quadratic form a sum of the lags of cyclic distance less than $t$. The argument also works on a bounded cube when it contains these four points for every pair. A table required to agree with the energy only on a smaller cube can avoid this identity.

The constants allow fixed polynomial bounds for $B,H$. In particular, for almost all native primes some term $(t+s_0+1)\log n+\log(2M)$ must be $\Omega(n)$. The proof counts possible mathematical objects across primes and does not assume an algorithm for finding canonical representatives.

1. **Count local image lattices.** The nonzero bounded $y\in J$ gives $N(J)\le |N(y)|\le(\sqrt n H)^n$. For $1\le j\le n$, let $d_j\mathbb Z$ be the last-coordinate fiber in $\Lambda_j$ over zero prefix. Then $\prod d_j=N(J)$. Deleting the first coordinate and using shift invariance gives $d_j\mid d_{j+1}$, hence $d_t\le N(J)^{1/(n-t+1)}=n^{O(1)}$. The image $\Lambda_j$ is specified over $\Lambda_{j-1}$ by a homomorphism $h_j:\Lambda_{j-1}\to\mathbb Z/d_j$. Its reduction modulo $d_{j-1}$ is prescribed by $h_{j-1}$ on the suffix of the prefix. Start with $\Lambda_1=d_1\mathbb Z$. After fixing the $d_j$, the number of choices through step $t$ is at most $\prod_{j=2}^t(d_j/d_{j-1})^{j-1}\le d_t^{t-1}$. Including all diagonal choices gives $n^{O(t)}$ possibilities for $\Lambda_t$, hence for $C_t$.
2. **Count residual ideals.** Since $R$ is the cyclotomic integer ring, $J=C_t\mathfrak a$ for an integral ideal of norm at most $M$. There are at most $M^2\zeta_K(2)=O(M^2)$ such ideals. For the uniform constant, there is a single dyadic prime of norm two. Every odd prime ideal has norm congruent to $1\bmod 2n$, with at most $n$ prime ideals of any given norm. The logarithm of their Euler product at two is $O(n\sum_{j\ge1}(1+2nj)^{-2})=O(1/n)$.
3. **Choose a representative before seeing the prime.** For each possible label ideal $J$, alphabet bound and set of recorded lags, group the bounded label words by their recorded autocorrelations. Each feature is an integer of size at most $nH^2$. Choose one canonical word $y'$ of **that ideal** per nonempty feature vector. This gives only $n^{O(t+s_0+1)}O(M^2)$ words over all choices. For the actual chart take the features of $y$. The matching $y'$ is nonzero by lag zero, and $f'=y'/\gamma\in L\subseteq P$ has the same bounded physical energy.
4. **Recover the prime restriction despite the unknown scalar.** In coefficient metric write $\bar z$ for the action $X\mapsto X^{-1}$. The lag assumption and the nondegenerate trace pairing give $1/(\gamma\bar\gamma)$ in the rational span of the selected symmetric lag elements. Indeed polarization of the quadratic form on the full-rank $J$ gives the identity over $K$; taking one argument to be 1 identifies its multiplier. For fixed $y'$ and lags, the integral polarization $f'\bar f'=y'\bar y'/(\gamma\bar\gamma)$ therefore lies in a fixed rational space of dimension at most $s_0+1$. Each coefficient is a physical autocorrelation of absolute value at most $B$. Projection to independent pivot coordinates gives at most $(2B+1)^{s_0+1}$ possible full polarizations. Each nonzero polarization has norm at most $B^n$ by AM–GM and its norm is divisible by $p$ because $f'\in P$. A fixed polarization therefore allows only $O(1+\log B)$ prime divisors in the native interval. This proves the claim.

Keeping the alphabet and energy caps explicit in steps 1–4 gives the bound
$$
\exp\big(O((t+s_0+1)\log(2nH(B+1))+\log(2M))\big).
$$
Indeed $d_t\le (\sqrt n H)^2$, each recorded label correlation has at most $2nH^2+1$ values, and each physical polarization pivot has at most $2B+1$ values. Thus even a quasipolynomial alphabet and residual group, with polylogarithmic width and lag count, cover at most $\exp(\operatorname{polylog}n)$ primes.

A second version dispenses with the bound on $M$. Suppose at most $D$ raw label cycles through $q(f)$ survive the local image test, alphabet and exact additive energy, **before testing residual membership**. The same argument chooses up to the first $D$ words per feature vector in $C_t$. Every bounded word with the true feature vector has the same additive energy. All its windows are integral-image admissible, and any additional real projected-energy tests at the full threshold pass on its real decoded vector. The true word must occur among the $D$ representatives. Apply step 4 to that word. The prime count now has $\log(2D)$ in place of $\log(2M)$. This variant assumes the raw count bound; it does not bound a lucky early hit or the cost of an implicit oracle for a large finite group.

## What if a window records several different rotations or scalar channels?

Suppose the rank-one physical input has several scalar channels $(\gamma_1 f,\ldots,\gamma_\ell f)$ in $R^\ell$. Impose one consecutive width-$t$ integer-image test on their joint alphabet. Its integer dimension is $d=\ell t$. Define $J=\gamma L$, its window image $\Lambda$, and its local-window closure $C_t$ as before, now in the vector label space. Allow $s$ quadratic features, each a signed cyclic cross-correlation between two channels at a chosen lag. The lag positions can be arbitrary for the obstruction. Record also the sum of their individual energies to distinguish zero.

**Counting the possible joint images.** The rotations of a nonzero bounded label word span the rational space of $J$, since its preimage generates the physical field as a rational module under rotation. Thus the window projection of at most $d$ rotated columns of this word gives an independent spanning set of $\Lambda_{\mathbb Q}$. Every entry is bounded by $H$. There are at most $(2H+1)^{O(d^2)}$ choices for the columns. Their integral span $U$ has index at most $(\sqrt d H)^d$ in its saturation, by Hadamard applied to a nonzero maximal minor. The possible lattices $U\subseteq\Lambda\subseteq\operatorname{sat}(U)$ correspond to subgroups of this finite quotient, each generated by at most $d$ elements. Enumerating all generator tuples bounds their number and construction cost by $(2dH)^{O(d^2)}$ up to polynomial arithmetic costs. This works even when the window projection has deficient rank.

**Prime restriction.** If $[C_t:J]\le M$, the rational span of $C_t$ is a field line. Projection to any nonzero channel identifies $C_t$ with a fractional ideal. Hence $J=\mathfrak a C_t$ with $N(\mathfrak a)\le M$. For each such $J$ and each bounded cross-correlation profile, choose one representative $y'\in J$. In a genuine chart the representative of the winning profile has a preimage $f'$ of the same energy. For the native coefficient metric, polarization on the physical field line gives
$$
  1=\sum_j c_j\operatorname{Sym}(X^{k_j}\gamma_{i_j}\overline{\gamma_{h_j}}),
  \qquad \operatorname{Sym}(u)=(u+\bar u)/2.
$$
Multiplication by $f'\bar f'$ places that polarization in the fixed rational span of the corresponding $\operatorname{Sym}(X^{k_j}y'_{i_j}\overline{y'_{h_j}})$. Its bounded pivot coordinates and norm restrict the possible native primes exactly as in the scalar proof. The total prime count is at most
$$
 \exp O\big(d^2\log(2dH)+(s+1)\log(2n\ell H(B+1))+\log(2M)\big).
$$
Alternatively, if at most $D$ words of $C_t$ pass the alphabet and the formal summed cost through the winning energy, take the first $D$ words per profile. The actual winning word occurs on this list. Its own polarization satisfies the identity and the bound with $D$ replacing $M$. This version counts before any extra filter on words outside the true field line. A succinct rule acting on a large residual group need not enumerate its elements.

## Can the input supply these channels and their pricing rule?

Yes, for a rank-one input with a chart of the specified size and short-range exact energy. The following procedure needs the physical input and the parameters $\ell,t,H,M$. It needs **neither** the scalar channels **nor** the coefficients of the local energy. The promise is that $J=\gamma I\subset R^\ell$ for the supplied module $I$, a minimum has a label in the cube of radius $H$, all energy lags have cyclic distance less than $t$, and $[C_t:J]\le M$. For a general invariant metric and a possibly nonprincipal fractional ideal write
$$
 q(x)=\operatorname{Tr}(\alpha x\bar x)/n,\qquad g=N(\alpha I\bar I)^{1/n}.
$$
The ideal presentation follows by taking the orbit of any nonzero physical rational vector and computing its Hermitian pairings. Released preprocessing gives a verified incumbent $B\le C(n)g$ for a fixed polynomial $C$, using its length approximation and Minkowski's inequality. Verify $B^n\le C(n)^n\det G$ before enumeration and retry a declared preprocessing failure. [Rank-one metric coordinates](HIDDEN_DIAGONAL_DOMINANCE.md#intrinsic-profile-and-its-size) · [Preprocessing](PUBLISHED_BOUNDARY.md)

1. Enumerate all possible joint images $\Lambda$ by the bounded-column construction above. Form $C_t$ by HNF intersections. Retain the candidates whose rational span is a field line. Enumerate $J=\mathfrak a C_t$ over integral ideals of norm at most $M$ and check the actual window image. Concretely, factor $X^n+1$ modulo the rational primes through $M$, keep prime ideals of norm at most $M$, and enumerate products of length at most $\lfloor\log_2 M\rfloor$ under the norm cutoff. This costs $(2nM)^{O(1+\log(2M))}\operatorname{poly}(S)$, even when finite-field factoring is charged polynomially in the numerical characteristic.
2. Find **one actual representative in $J$ per attainable profile** of the full bounded label word. Record all local cross-correlations at lags of distance less than $t$, using $s=O(\ell^2 t)$ counters, and keep a nonzero flag. For a fixed start vertex use signed walks of length $n$ to its negative, with each width-$t$ label window in $\Lambda$. Charge terms involving the first digit of each window, including its signed wrap. Partial values of each correlation lie in $[-nH^2,nH^2]$. Edges can have negative contributions. No energy pruning is needed.
3. Membership in $J$ during this dynamic program uses only $[C_t:J]$ states in addition to the pattern counters and vertices. For each layer and vertex that is both reachable and has a suffix to the sign-reversed start, choose one reference prefix. Two prefixes there differ, when padded with zeros, by an element of $C_t$, since the same suffix completes both. Track their difference from the reference in $C_t/J$. Changing reference on an edge adds a known group element. At termination add back the terminal reference, test membership and backtrack. This costs $(2H+1)^{O(d)}M(2nH^2+1)^{O(s)}\operatorname{poly}(S,\log H,\log M)$ per ideal, including storage of one bounded representative per profile.
4. Given any retained nonzero representative $y'$, form the rational span $V$ of its symmetric lag products from all recorded features. For the profile of a minimum the physical preimage $f'$ has energy at most $B$. The energy identity on the physical field line, with $\alpha$ replacing 1, gives
   $$
     h=\alpha f'\bar f'\in V\cap(\alpha I\bar I),\qquad
     \|h\|_{c}\le \sqrt n B .
   $$
   Here $\|\cdot\|_c$ is the power-basis Euclidean length. Positivity of all embeddings of $h$ bounds each coefficient by $\operatorname{Tr}(h)/n\le B$. Every nonzero element of the ideal $\alpha I\bar I$ has length at least $g$ by norm divisibility and AM–GM. Enumerate the intersections through this radius by HNF and LLL. In dimension $k\le s$, LLL gives Gram–Schmidt lengths at least $2^{-(k-1)/2}$ times the lattice minimum. The cost per representative is $2^{O(s^2)}(1+\sqrt n B/g)^{O(s)}\operatorname{poly}(S,\log H,\log M)$. It is independent of the numerical metric height and of any unknown energy coefficients.
5. Pick a nonzero coordinate $y'_i$ and write $J_i$ for the ideal image of $J$ on that coordinate. The principal ideal of the desired physical preimage is determined before choosing a generator.
   $$
     (f')=(y'_i) I/J_i.
   $$
   Test that this right-hand ideal $A$ is contained in $I$, that $h/\alpha$ is totally positive, and that $A\bar A=(h/\alpha)R$. Apply the prescribed-generator algorithm to $A$ with polarization $h/\alpha$. Verify each returned physical word in the original metric and lattice. For the winning profile this recovers a minimum, since all generators with that polarization have energy $\operatorname{Tr}(h)/n$. One can also recover the channels as $y'_j/f'$. Choosing another solution of the prescribed-generator problem rotates every channel by a common root of unity, preserving the cube. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thmtheorem3)

Taking the least verified energy returns a global minimum under the stated coverage promise. All enumeration bounds are quasipolynomial for polylogarithmic $d,\log H,\log M$ in the written input size. A recovered chart whose label cube contains the full incumbent ellipsoid has verifiable coverage by the dual-row Cauchy bound. Without coverage an output remains a feasible incumbent.

The positive algorithm uses the supplied $I$. If only an **unknown** subideal $L\subset I$ admits the chart and retains a minimum of $I$, then the ideal computed in step 5 equals $(f') I/L$. With a declared numerical cap on $[I:L]$, enumerate ideal factors of that bounded norm before generator recovery. The same quasipolynomial cost holds for a quasipolynomial cap. The negative prime-count theorem allows unknown subideals of any index.

**Exact checks.** A rank-one reference-prefix replay compared the residual counter against exhaustive search of 10,657 locally valid words. It used a group of order 41 inside an ambient quotient of order 832,483,208, recovered all eight minimizers at energy 652,864, and handled a minimizing path whose first local cost was negative. This checks the counter and signed wrap, independently of channel discovery. [Reproducible quotient replay](../code/experiments/reference_prefix_quotient_dp.py)

On the native degree-128 instance with $p=4294968833$ and $\omega=3579871529$, the width-two digit-and-carry replay with parameters $(L,M,K)=(4,7,1)$ retained 347,119,052,800 distinct physical words at energy six, out of 347,119,309,824 unrestricted words. An independent pointwise shell contraction gave zero at energies one through five and 256 at energy six. Two coordinate choices reduced 256 candidates to six, then one. The returned word was $1+X+X^{65}+X^{78}-X^{110}-X^{114}$. Its largest residue table had 32,769 entries. The contraction expands the shell into products of root sums and prices their coefficients by joining two partial histograms. Its dependence on the shell energy still permits exponential tables at a linear minimum. These counts illustrate the distinction between explicitly listing windows and computing the zero residue directly.

## Which stronger price would actually suffice?

Let the ring rank be fixed but arbitrary. Use the primal/dual frame preparation to obtain an incumbent, a polynomial alphabet bound $H$ through that incumbent, and $r$ dual rows $v_i$ whose full signed rotation orbits span the rational dual. A minimum has some nonzero label in these orbits. Rotating it preserves membership and energy. Thus exact integral pricing of the single-row fibers $v_i(x)=a$, for $0<|a|\le H$, would recover a minimum in at most $2rH$ prices. Each price here minimizes the full energy over integral completions. The dimension of the affine fiber is one below the original integer dimension. [Frame and alphabet preparation](AGREEMENT_DERIVATIONS.md#small-final-labels-in-an-arbitrary-input-metric)

There is a converse cost check for a *general* single-row integral price. Given a primitive-coset instance $(L,q,\delta+\pi L,B)$, $\pi=1-X$, form the rank-$(r+1)$ module

$$
 M_\delta=\{(x,u)\in L\oplus R:x-u\delta\in\pi L\},\qquad
 Q(x,u)=q(x)+(B+1)\|u\|_2^2.
$$

This has a polynomial-bit HNF presentation and an integral invariant metric. Impose the one coordinate label $u_0=1$ and threshold $2B+1$. Every feasible $u$ must have squared integer norm one, so $u=1$, and the remaining condition is exactly $x\in\delta+\pi L,\ q(x)\le B$. Conversely any such $x$ supplies a feasible point. Thus granting arbitrary input single-row integral prices at quasipolynomial cost already supplies the primitive decoder used in the full fixed-rank SVP reduction. A constructive special price would have to exploit the choice of row or a joint arithmetic property. [Primitive-coset reduction](PRIMITIVE_COSET.md)

The obstruction for the general projected-energy algorithm is unconditional. The existence of a quasipolynomial selector using input-dependent nonlinear windows, sparse endpoint certificates, or an implicit large-group contraction remains open.

Two native procedures now take their choices from the input. A finite-field moment calculation discovers an unknown direction when the residue counts change at only a bounded number of labels. A separate relation search learns rational coefficients for subtracting cheaper shells. Each procedure specifies the data it needs for a count and bounds the cost of finding that data. Their coverage at a linear minimum is open. [Unknown jump directions](NATIVE_JUMP_DIRECTION_SEARCH.md) · [Tensor contraction and reference shells](NATIVE_TENSOR_CONTRACTION.md)
