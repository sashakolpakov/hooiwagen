# Successive differences and exact rational formulas for a cyclic score

Alexander Kolpakov

Let \(m\ge3\) be odd and let \(b\in\mathbb Z^D\) have additive order \(m\) modulo \(m\). For \(k\in\mathbb Z/m\), put

\[
 F(k)=\sum_{i=1}^D \operatorname{dist}(k b_i/m,\mathbb Z)^2,
 \qquad C=D/4,\qquad \mu=\min\{1,\min_{k\ne0}F(k)\}.
\]

The zero class contributes the nonzero cube minimum one. The score is the exact squared norm of the centered word for its label. The same-rank cyclotomic compiler gives such a score with geometric coefficient progressions and an exact decoder for a minimizing word. We consider methods that search for this minimum without listing the individual nearest-point responses. [Same-rank compiler](SAME_RANK_CYCLIC_CUBE.md) · [Nearest-point envelopes](../../CYCLIC_GLUE_PROFILES.md)

## A variation bound in every generator order

For every unit step \(h\bmod m\), write \(L_m=1+\lceil\log_2 m\rceil\). Then

\[
 \sum_{k\bmod m}\big(F(k+h)-F(k)\big)^2
       \ \ge\ \frac{4m F(h)}{\pi^4 L_m^2}
       \ \ge\ \frac{4m\mu}{\pi^4 L_m^2}.                    \tag{1}
\]

Use the periodic Bernoulli polynomial \(B_2(t)=\{t\}^2-\{t\}+1/6\). Its nonconstant Fourier coefficients are \(1/(2\pi^2j^2)\), and
\(\operatorname{dist}(t,\mathbb Z)^2=1/12-B_2(t)+B_2(2t)/2\). Let \(W_\ell\) be the normalized finite Fourier coefficients of \(\sum_i B_2(kb_i/m)\) at \(\ell\ne0\). Absolute convergence permits sampling term by term. Every coefficient is nonnegative. For each occurrence of a nonzero \(b_i\bmod m\), harmonic one contributes \(1/(2\pi^2)\) to \(W_{b_i}\). Multiplicities increase the corresponding squared coefficient. [Fourier series of the Bernoulli polynomials](https://dlmf.nist.gov/24.8)

Use the norm \(\|v\|_h^2=\sum_{\ell\ne0}\sin^2(\pi h\ell/m)|v_\ell|^2\). The first-harmonic contributions and \(|\sin(\pi t)|\ge2\operatorname{dist}(t,\mathbb Z)\) give \(\|W\|_h^2\ge F(h)/\pi^4\). Doubling permutes the nonzero frequency indices. If \(U\) denotes this permutation, \(\widehat F_{\ne0}=-(I-U/2)W\). On this space

\[
 \|U^jv\|_h\le \min(2^j,m/2)\|v\|_h .
\]

The first bound uses \(|\sin(2^jz)|\le 2^j|\sin z|\) and the second uses \(h\) a unit and \(\min_{\ell\ne0}|\sin(\pi h\ell/m)|\ge 2/m\). Inverting by \(\sum_{j\ge0}2^{-j}U^j\) costs at most \(L_m\) in this norm. Parseval identifies the left side of (1) with \(4m\|\widehat F_{\ne0}\|_h^2\).

### A minimum search using an interval's mean and variance

For a block \(I\) of \(N\) labels let \(a_I\) and \(v_I\) be the population mean and variance of \(F\). The distribution-free lower bound \(a_I-\sqrt{(N-1)v_I}\) is sharp for real populations with these statistics, since the other \(N-1\) entries can coincide. On an arithmetic progression both statistics have polynomial bit cost. Expanding \(F^2\) needs just the index and two rounding quotients for each term. [Exact coupled floor sums](COUPLED_FLOOR_SUM_AUDIT.md)

If this bound discharges a block through any nonnegative threshold, then for \(N\ge2\)

\[
     \sum_{k\in I}(F(k)-a_I)^2=Nv_I\le 2C^2.                \tag{2}
\]

Successive differences of the entries in that block therefore have total squared sum at most \(8C^2\). A singleton costs no internal difference. For a partition in one fixed unit order, each boundary edge costs at most \(C^2\). Deleting zero adds at most two edges, and explicitly priced endpoints may be counted as singleton blocks. A fixed-order overlapping interval cover can also be trimmed to a partition with at most twice as many blocks, splitting at the seam when necessary. On each trimmed interval the sum about the original block mean only decreases. Sign symmetry saves at most a factor two by reflecting the cover. It follows from (1) that discharging the nonzero domain requires

\[
                  \Omega\!\left(\frac{m\mu}{D^2 L_m^2}\right)-O(1)
                                                               \tag{3}
\]

blocks and separately evaluated labels. This includes certificates for the empty cap \(\mu/2\) and searches trying to exclude all improvements with a known incumbent of grade \(\mu\).

On unary high-minimum compiler families, \(D=n\), \(\mu m^{2/n}\ge\alpha n\) with fixed \(\alpha>0\), and \(\mu\le1\). Thus \(m\ge(\alpha n)^{n/2}\), and (3) is \(2^{\Omega(n\log n)}\). This holds for arbitrarily larger \(m\) because, for sufficiently large \(n\), \(x^{1-2/n}/(2+\log_2 x)^2\) is increasing throughout this range. Different global unit choices may depend on the input. The result concerns the indicated scalar moment bound. Additional information about the actual support can certify a different lower bound. [High-minimum ideal classes](../../IDEAL_CLASS_MINIMUM.md) · [Their transport and earlier lower bounds for coordinate windows](CYCLIC_INTERVAL_WINDOW_COST.md#interval-dependent-common-readings-at-high-normalized-minimum)

## Learning an exact score on a progression

For a supplied progression \(k=a+hj\bmod m\) of length at most \(m\) and unit step, the following test optimizes the actual scores on its nonzero labels. Exclude label zero by splitting at its unique index when present. Fix numerical degree budgets \(u,v\ge0\). On an index interval find rational polynomials \(p,q\) such that

\[
        q\ne0,\qquad \deg q\le u,\quad \deg p\le v,\qquad
                    q(j)F(a+hj)=p(j)\quad\text{at every index}.    \tag{4}
\]

Form the rational Gram matrix, summing over those indices, of the functions \(1,j,\ldots,j^v,F,jF,\ldots,j^uF\). A kernel vector with a nonzero \(q\) gives (4) exactly. Linear elimination also decides when none exists. All entries use an index polynomial of degree at most \(2\max(u,v)\), multiplied by \(1,F\), or \(F^2\). The dimension of each weighted floor sum is at most three, independently of the two degree budgets. Its written coefficients, power sums and output have bit length polynomial in \(D,u+v+1\) and the input bits, including \(\log m\). The computation charges the numerical degrees. For example, if \(F\) equals an unknown degree-\(d\) polynomial except at \(s\) indices, a locator vanishing on those indices gives \(u=s,v=s+d\). The procedure acquires the formula and tests it on the full block at the stated cost. [Fixed-dimensional weighted summation, Lemma 3.1](https://arxiv.org/abs/math/0410111) · [Prior evaluation and bit bounds](COUPLED_FLOOR_SUM_AUDIT.md)

If (4) holds, isolate the real roots of \(q\) and of \(p'q-pq'\), omitting an identically zero derivative. On each intervening interval \(p/q\) is monotone or constant. Test the extreme admissible integers there, every integral critical point, and the actual score at each integral zero of \(q\), including removable singularities. Endpoints are clipped to the given integer interval. Exact real-root isolation and integer comparisons have polynomial bit cost in the numerical degrees and coefficient heights. For example isolating intervals can be refined to width below one, with neighboring integers tested exactly. Thus acceptance yields the least physical grade on the progression and an attaining word without materializing nearest-point responses. [Polynomial bit bounds for real-root isolation](https://arxiv.org/abs/1011.0344)

For a fixed step, (4) is hereditary on subintervals. Binary search for the longest passing prefix, optimize it, and repeat. If the interval has an optimal partition into \(P\) passing pieces, greedy uses exactly \(P\), since removing a longest passing prefix leaves no more remaining pieces than removing the first piece of the optimal partition. Singletons always pass. This costs \(O((P+1)\log(2m))\) polynomial-cost tests, including failures. A budget on pieces allows clean rejection. Conversely, on each passing piece the actual sequence consists of \(O(1+u+v)\) monotone runs after intersections with integer indices and separation of exceptional zeros. The squared successive differences across one monotone run sum to at most \(C^2\), as do individual run boundaries. Thus (3) also lower-bounds the sum of the run budgets \(O(1+u+v)\) on any complete partition in a fixed unit order.

Different steps can share a minimum certificate. Take a supplied or computed bank of passing progressions. On the nonzero domain let \(W(t)=1\), or take \(W(t)=[F(\mathcal Tt)-F(t)]^2\), where \(\mathcal T\) is the ordinary cyclic successor on \(1,\ldots,m-1\). In the latter case the support of \(W\) contains a minimum whenever the score is nonconstant, since a nonempty proper minimum level has an outgoing edge. If \(\sum W=0\), any nonzero label has the common grade. Use rational linear algebra to ask whether a combination of the progression indicators equals one in the weighted Gram norm on this support. Each entry sums \(W\) on the intersection of at most two progressions. Integer variables for their indices, the common label, modular quotients and the at most two physical rounding quotients suffice in fixed dimension. Split at the successor seam. Each progression has injective index parametrization, so the sum counts each label once. A zero residual certifies coverage and the least of the individually optimized blocks attains the global minimum among nonzero labels. Compare with the cube axis. A positive residual may occur for a literal cover whose indicators have insufficient span. A supplied disjoint covering partition always passes for \(W=1\). The cost is polynomial in the bank size, the numerical degrees and written bits, including failed candidate tests. No universal small bank is assumed. [Changed departures and their exact weighted floor sums](CHANGED_RAYS_OF_THE_CYCLIC_SCORE.md)

For a fixed even overlap budget \(r_0\ge2\) there is an exact test for bounded-overlap coverage without a signed partition. Write \(H(t)\) for the number of bank progressions containing \(t\). The polynomial \(\binom{H-1}{r_0}\) is nonnegative at every integer \(H\ge0\), equals one at zero, and vanishes exactly at \(1,\ldots,r_0\). Thus

\[
                \sum_{t\ne0} W(t)\binom{H(t)-1}{r_0}=0
\]

holds precisely when every supported label is covered between one and \(r_0\) times. Expand the polynomial in \(\binom{H}{s}\), \(0\le s\le r_0\). Each such sum uses the intersections of \(s\) bank members. The same counting method uses \(O(r_0+1)\) integer variables per intersection, with at most two physical rounding quotients. For a bank of size \(B_0\) this costs \((B_0+1)^{O(r_0)}\) fixed-dimensional weighted sums, each polynomial in the written data at fixed \(r_0\). The test handles overlaps across entirely different unit steps and charges rejected banks.

For a simple example take one coordinate, an odd \(m\ge5\), and \(b=(m-1)/2\). On the even labels the score is \(k^2/(4m^2)\), and on the odd labels it is \((m-k)^2/(4m^2)\). The two disjoint progressions of step two pass (4) at degree two, certify coverage, and give \(\mu=1/m^2\) at \(k=2,m-2\). In the ordinary step-one order the nearest integers to \(kb/m\) take \(\Theta(m)\) distinct values. This is a scalar example of the positive algorithm.

## What if every block chooses its own step?

Two bounds apply to full covers even when the blocks overlap. They also apply when the certificate only covers departures at which the ordinary cyclic successor changes the score. Both use actual labels of the marked cube and allow adaptive choices.

First take a centered shortest word \(w\) of grade \(\mu<1/4\). Its signed rotation by \(i=X^{n/2}\) is orthogonal to \(w\), since the rotation is orthogonal and squares to \(-I\). Every \(\alpha=a+bi\) with \(1\le a,b\le R=\lfloor 1/(8\sqrt\mu)\rfloor\) gives a centered word \(\alpha w\) of grade \(\mu(a^2+b^2)\). These \(R^2\) words have distinct nonzero labels because their coordinates have absolute value below \(1/4\) and multiplication by a nonzero field element is injective. We use the bounds below for \(R\to\infty\).

There are \(R^{2-o(1)}\) distinct grades on this grid, spaced by at least \(\mu\). Indeed the number of representations of \(v=a^2+b^2\le2R^2\) is at most \(4\tau(v)\) by unique factorization in \(\mathbb Z[i]\). For every \(\epsilon>0\), \(\tau(v)\le C_\epsilon v^\epsilon\) follows by using \(e+1\le p^{\epsilon e}\) at sufficiently large primes and a finite constant for each smaller prime. For \(b'\) values with adjacent gaps at least \(\mu\), their sum of squared deviations about any center is at least \(\mu^2 b'(b'^2-1)/12\). This follows by summing the squared pair differences and dividing by \(b'\). Hence (2) permits only \(O(1+(D/\mu)^{2/3})\) of these distinct grades in one discharged subset. Any complete mean/variance certificate, including independently chosen steps and separate singleton calls, needs at least \(\mu^{-1/3+o(1)}/O(D^{2/3})\) blocks as \(\mu\to0\). This argument allows arbitrary subsets.

The rational test (4) permits strongly varying scores, so a different argument is needed. On one of its progressions extend the clock to all labels by taking \(j\in\{0,\ldots,m-1\}\). For the Gaussian grid, \(j(\alpha)\) is an affine additive function of \((a,b)\) modulo \(m\), since multiplication by \(i\) induces an ordinary endomorphism of the cyclic quotient. Choose \(L=\lfloor R^{1/3}\rfloor\). Among the \((L+1)^2\) clock increments corresponding to \([0,L]^2\), two are at circular distance at most \(m/(L+1)^2\). The residues are distinct because a nonzero Gaussian difference \(\beta\) there satisfies \(0<\|\beta w\|<1\), so cannot have zero label. Their difference gives a step \(\beta\) with \(0<\|\beta\|_\infty\le L\), whose clock increment has centered integer representative \(s\) with \(0<|s|\le m/(L+1)^2\).

Partition the grid into arithmetic rows of step \(\beta\). At most \(2RL\) starting sites lie next to its boundary, as a starting site has its predecessor outside the square. Along each row the clock increases by \(s\) modulo \(m\). Splitting it where the ordinary representatives wrap gives \(O(RL+R^2|s|/m)=O(R^{4/3})\) segments altogether. To see the bound, a row of length \(K\) needs at most \(2+K|s|/m\) segments. Intersecting with the named clock interval restricts a segment to one consecutive part.

On a surviving segment write \(\alpha=\alpha_0+t\beta\), \(j=j_0+st\). The polynomial \(p(j_0+st)-q(j_0+st)\mu|\alpha_0+t\beta|^2\) has degree at most \(d_0=\max(v,u+2)\). Unless it vanishes identically it accounts for at most \(d_0\) grid points. If it vanishes identically, then \(p/q\) as a rational function is a quadratic polynomial whose real minimum is \(\mu\,\operatorname{dist}(0,\alpha_0+\mathbb R\beta)^2\). Every identically vanishing segment for this progression must be on one of the at most two parallel real lines at that distance from the origin. Each contains at most \(R\) grid points, as one of its coordinate projections is injective. Altogether this progression accounts for \(O(d_0R^{4/3}+R)\) labels of the grid. Covering the grid, even with overlapping, independently chosen progressions and differing degree budgets, therefore requires

\[
                 \sum_{\text{blocks}} (1+d_0)\ =\ \Omega(R^{2/3})
                        =\Omega(\mu^{-1/3}).                       \tag{5}
\]

For a changed-departure certificate using the ordinary cyclic successor, (5) still holds. More generally, take the successor in any unit-step order modulo \(m\), skipping zero. Except at the single skipped-zero seam it adds a fixed nonzero label \(h\). If a grid label has unchanged score, both \(\alpha w\) and the centered word at its successor have Euclidean norm at most \(\sqrt2/8<1/4\). Their difference is a representative of \(h\) of length strictly less than \(1/2\). There is at most one such representative \(u\), since the difference between two would be an integral vector of length less than one. It is nonzero. Every unchanged point away from the seam therefore satisfies

\[
                  2\langle aw+biw,u\rangle+\|u\|^2=0 .
\]

In the \((a,b)\)-plane this is a single affine line or the empty set. Hence at most \(R+1\) grid labels fail to be changed departures. The \(R^2-O(R)\) remaining ones suffice for the same lower bound (5), even though the covering progressions themselves may all use different steps. For the variance bound, any transitive bank of moves on the nonzero labels has an outgoing change from each proper grade level. Thus its full set of changed departures contains representatives of every one of the separated grid grades, regardless of the locations of those representatives. Equation (2) yields the same arbitrary-subset lower bound when the certificate is required only on these departures.

In the deterministic same-rank pencil the source has known incumbent \(B\), and its compiled grade obeys \(\mu\le B/(s-\|W_{\rm pencil}\|)^2\), with \(s\) the allowed increasing scale and \(W_{\rm pencil}\) the fixed additive part of that pencil. Choosing \(s-\|W_{\rm pencil}\|\ge n^n\sqrt B\) on its legal progression costs polynomially many written bits and retains the normalized high-minimum bound. On those sources both arbitrary-block obstructions are \(2^{\Omega(n\log n)}\). An independently certified smaller set containing a global minimum, or an algorithm acting directly on the cyclotomic module, is outside these bounds.
