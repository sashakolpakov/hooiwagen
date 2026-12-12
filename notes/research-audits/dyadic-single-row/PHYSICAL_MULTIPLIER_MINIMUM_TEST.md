# Certifying a candidate from its conjugate values

Alexander Kolpakov

Let $K=\mathbb Q(\zeta_{2n})$, let $F=K^+$ have degree $d=n/2\ge2$, and write $\mu$ for the minimum squared length. The input is a marked unary ideal lattice $I$ with arbitrary invariant integral metric, and a current nonzero word $x$. Put $D=[I:Rx]$, $A=(x)I^{-1}$, and let $h_i>0$ be the values of the Hermitian squared length of $x$ at the real places of $F$. Thus $q(x)=d^{-1}\sum h_i$ and $g=(\det G)^{1/n}=\operatorname{GM}(h)/D^{1/d}$. Take the determinant of the integral scalar orbit of $x$ for $D$. Coefficient $j$ of $h$ is the ordinary inner product of $x$ and $J^jx$, by the normalized trace pairing on the power basis.

## A sufficient test on the actual candidate

For any competitor $y\ne0$, put $z=y/x$ and $u=z\bar z$. Then $z\in A^{-1}$ and $u\in\mathfrak a^{-1}$ for $\mathfrak a=N_{K/F}A$, with $N_F\mathfrak a=D$. If $u\ne1$, integrality gives $|N_F(u(u-1))|\ge D^{-2}$. For budget $B>0$ set $a_i=h_i/B$. Every affordable word satisfies $\sum a_i u_i\le d$. For any chosen positive rational $t$, an upper bound for the norm is
$$
 E=e^{td}\prod_{i=1}^d M(ta_i),\qquad M(b)=\sup_{v\ge0}v|v-1|e^{-bv}.
$$
Evaluate the two positive roots of $b v^2-(b+2)v+1=0$ and take the larger function value. At $B=q(x)$ the strict certificate $E D^2<1$ proves that $x$ is shortest. Every word through the cap then has the same Hermitian squared length as $x$ at every embedding. For $D=1$ all ties are its root rotations by Kronecker. For larger $D$ the test proves the value and a witness without having to count ties.

For example fix $t=2$ and enclose $\log(E D^2)$ to absolute error $1/32$. Accept only when the whole interval is negative. Polynomial-bit interval arithmetic suffices: the positive algebraic $a_i$ have polynomial-bit logarithmic magnitude, $\max a_i\le d$ at this budget, and the critical values $bv$ are $O(1+b)$. Use $v_-=2/(b+2+\sqrt{b^2+4})$ to avoid cancellation. An inconclusive interval gives no certificate. This is the classical auxiliary-polynomial norm inequality applied to a candidate-relative ideal. See the [trace algorithm](../../HYBRID_TRACE_LINE_SVP.md) and its [prior comparison](../original-target-2026-12-05/continuation/UNEQUAL_FILTER_PRIOR_AUDIT.md).

For a rational spectral test, divide the weights by the least weight outside a distinguished place. Suppose the other weights then lie in $[1,1.01]$ and the distinguished weight is $w\in(0,1]$. Any affordable multiplier at the current budget satisfies $\sum_{i>0}(u_i-1)\le(d-1)/100+1$ and $u_0\le2d/w$. Differentiation gives $v|v-1|e^{-2(v-1)}<0.86$ for $v\ge0$; the two interior extrema occur at $1\pm1/\sqrt2$. Hence $\prod_{i>0}u_i|u_i-1|\le8(9/10)^{d-1}$. The sufficient test
$$
                    32(d/w)^2D^2(9/10)^{d-1}<1                    \tag{1}
$$
can certify an actual minimum even at an exponentially light place. Use rational outward bounds on the spectrum when evaluating it. This improves the price of certifying a supplied word on some inputs covered by earlier near-determinant algorithms.

## How dense a strictly improving multiplier can have to be

Here take a supplied generator $x$, so $D=1$ and $z\in R$. Keep the same weight bounds. Whenever a nonroot $z$ ties or improves $x$, the preceding norm inequality forces
$$
                 |\sigma_0 z|^2\ge 8^{-1/2}(10/9)^{(d-1)/2}.
$$
Indeed $u_0|u_0-1|$ must be at least $8^{-1}(10/9)^{d-1}$; for large $d$ this forces $u_0>1$. In particular $\max_j|z_j|\ge|\sigma_0z|/n$ in the integral power basis. There is a sharper support consequence. Write $P$ for real orthogonal projection of the integer coefficient vector onto the two Fourier directions of the distinguished complex-conjugate pair. Parseval gives $\|(1-P)z\|^2=d^{-1}\sum_{i>0}u_i<2$. Its projected coefficient at $j$ is $(2/n)\operatorname{Re}(\sigma_0z\,e^{-ij\theta_0})$. At distinct zero coefficients $j,k$, these two squared projections sum to at least
$$
 (4/n^2)|\sigma_0z|^2(1-|\cos((j-k)\theta_0)|)
 \ \ge\ 8|\sigma_0z|^2/n^4 .
$$
The first bound is the smaller eigenvalue of the sum of two real unit-direction projectors. The second uses the odd Fourier angle and $1-\cos(\pi/n)\ge2/n^2$. The sum is at most $\|(1-P)z\|^2$. Thus, for all sufficiently large dyadic $n$, **every nonroot improving multiplier has at least $n-1$ nonzero coefficients and exponential coefficient height** (numerical size). No restriction on its ideal norm was imposed.

This situation can occur with arbitrarily bad starting generators even when every shortest word generates the ideal. In each sufficiently large fixed degree take $b=1024+\zeta$. In the canonical ideal $bR$, all minima are $b$ times roots: $q(b)=1024^2+1$, whereas every nonroot integral multiplier has coefficient energy at least two and costs at least $2(1023)^2$. Dirichlet's unit theorem gives a full lattice of real log absolute values in the sum-zero hyperplane. Recurrence on its compact quotient gives times $t_j\to\infty$ and log units at distance $o(1)$ from $t_j(1-d,1,\ldots,1)$, by simultaneous rational approximation in lattice coordinates. Denote these units by $v_j$. For supplied generators $x_j=bv_j$, the ratios of all weights outside the distinguished place are eventually less than $1.01$: $(1025/1023)^2<1.01$. The distinguished weight relative to those places tends to zero and $q(x_j)/q(b)\to\infty$. Thus even a menu of *all* multipliers with two omitted coefficient positions, regardless of coefficient size and even including nonunits, can be locally stuck at an arbitrarily bad generator. The inverse unit gives an improving dense move. The construction proves existence, without charging a search for the recurrent sequence as an algorithm.

A priced escape on sufficiently deep inputs is ordinary Gram-LLL on the orbit $Rx$. It returns an actual multiplier and word of squared cost at most $2^{(n-1)/2}\operatorname{GM}(h)$. Compare this bound or the measured energy to $q(x)$. The one-place example eventually passes it. This is an existing reduction step and leaves a gap between its guarantee and (1). For a different escape from sparse moves, Pisot units have one expanding place and contract at every other place. Porter, Bali and Leibak already use their conjugates to bound the reduction domain of unary trace forms. [Pisot-unit reduction](https://arxiv.org/pdf/2302.00505)

## A ceiling for scalar polynomials with a fixed norm divisor

Consider any nonzero $P\in F[T]$ of degree $k\ge1$, chosen using the entire input. Allow any positive rational fixed divisor $M$ for which
$$
 N_F P((y/x)\overline{(y/x)})\ \in M\mathbb Z \qquad(y\in I).
$$
To force $P$ to vanish on affordable words the proposed test seeks a bound strictly below $M$ on $|\prod_i P^{\sigma_i}(u_i)|$ over positive real tuples with $\sum_i h_i u_i\le dB$. This permits exact optimization of the continuous product and even polynomials whose evaluated field norm alone satisfies divisibility.

With $a_i=h_i/B$, take $u_i(\theta)=(1+\cos(\theta+2\pi i/d))/a_i$, $0\le i<d$. The rotated cosines sum to zero, so each tuple is on the cap boundary, and it is strictly positive outside finitely many angles. For any complex root $r$, Jensen's circle formula on the monic polynomial $z^2+2(1-a_i r)z+1$ gives
$$
 \mathbb E_\theta\log|u_i(\theta)-r|\ge-\log(2a_i).
$$
The singularities are integrable. Adding across roots and places, for leading coefficient $c$ the supremum is at least $|N_F c|[B/(2\operatorname{GM}(h))]^{kd}$. This also holds as a supremum on the open simplex by continuity. The tuples here are real completions rather than claimed lattice words.

At a prime $\mathfrak p$ of $F$ let $q=N\mathfrak p$ and take a local generator $z$ of $A^{-1}$ in the quadratic algebra above $\mathfrak p$. Then $\eta=N_{K/F}z$ has valuation $-v_\mathfrak p(\mathfrak a)$. Write $b_\mathfrak p$ for the minimum valuation of $P$ on the local norm-values of $A^{-1}$. This finite integer exists by compactness and by the existence of nonzero evaluations. At every rational prime $p$,
$$
 \sum_{\mathfrak p\mid p} f_\mathfrak p b_\mathfrak p \ge v_p(M).
$$
Indeed, approximate minimizing local elements simultaneously at the places above $p$ by one element of $I/x$, using the Chinese remainder theorem. Finite valuations are locally constant there. The resulting global evaluation is nonzero. Only finitely many $b_\mathfrak p$ are nonzero, by coefficient and ideal denominators and any fixed nonzero global evaluation.

At an odd place the available norms include $\eta O_\mathfrak p^\times$. The extension is split or unramified. In the latter case lift a suitable finite-field norm and correct the principal-unit error by a base-field square root. Choose $k+1$ unit inputs $v_j$ so that modulo $\mathfrak p^l$ their indices agree precisely modulo $(q-1)q^{l-1}$, by enumerating all nonzero first digits and then all successive digits in base $q$. In Lagrange interpolation at $\eta v_j$, each denominator product after removing $\eta^k$ has valuation at most
$$
 L_\mathfrak p(k)=\sum_{l\ge1}\left\lfloor k/[(q-1)q^{l-1}]\right\rfloor .
$$
At each depth this counts the maximum number of the other $k$ indices with the same residue as $j$. Consequently $v_\mathfrak p(c)\ge b_\mathfrak p+k v_\mathfrak p(\mathfrak a)-L_\mathfrak p(k)$. At the dyadic place $\varpi=2-\zeta-\bar\zeta$ is a real uniformizer. The identity $N(1+(1-\zeta)t)=1+\varpi(t+t^2)$ and Hensel lifting at $t=0$ give all $1+\varpi^2 O_\mathfrak p$ as norms. Interpolate inside this ball times $\eta$, charging $2k+\sum_{l\ge1}\lfloor k/2^l\rfloor\le3k$. Set $L_\mathfrak p(k)=3k$ here.

Multiplication over finite places yields
$$
 |N_F c|\ge M D^k\Delta^{-kd},\qquad
 \log\Delta=(kd)^{-1}\sum_\mathfrak p L_\mathfrak p(k)\log N\mathfrak p .
$$
The odd contribution vanishes unless $q\le k+1$ and costs at most $kq/(q-1)^2$ in valuation. By Frobenius in the real cyclotomic field each odd residue norm is $1$ or $-1$ modulo $2n$, with at most $d$ primes for each numerical $q$. Summing $\log(q)q/(q-1)^2$ over these two progressions and adding the single dyadic place gives $\log\Delta=O((1+\log^2(2k))/n)$. The archimedean and finite calculations combine to give
$$
 \sup_{\ \sum h_i u_i\le dB}\big|\prod_iP^{\sigma_i}(u_i)\big|
                      \ \ge\ M[B/(2g\Delta)]^{kd}.                   \tag{2}
$$
For $\log^2(2k)=o(n)$, including degree quasipolynomial in $n$, this leaves a ceiling of $2+o(1)$ on $B/g$ for the stated uniform scalar vanishing test. This includes the full fixed norm divisor, input-dependent algebraic coefficients and exact optimization on the real trace simplex. Additional conditions relating the conjugate values, bounding individual parts of the simplex separately, or divisibility known only on the affordable words require different arguments. The calculation does not bound algorithms using those operations.

The interpolation argument uses residue classes balanced at each prime power, as in [Bhargava's work on fixed divisors and polynomial functions](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/). A related use of capacity to limit auxiliary-polynomial root bounds appears in [Chinburg, Hemenway, Heninger and Scherr](https://arxiv.org/abs/1605.08065). Here the trace simplex, the divisor over all ideal words and the scale $g$ determine the bound (2).

## A degree-4096 candidate with index 65537

Take $n=4096$, $p=65537$, $\mathfrak p=(p,X-13)$, $v=2-X-X^{-1}$, $a=16/n^2$ and $b=v^{16}/(v^{16}+a^{16})$. Use the coefficient metric on $I=b\mathfrak p^{-1}$ and test the supplied $x=b$. The residue evaluation $13^n=-1\bmod p$ shows $D=p$. A rational rescaling clears denominators if an integral Gram is required. At the first place $1/4\le v/a<5/8$, and at each of the other real places $v/a\ge9/4$, by $2t/\pi\le\sin t\le t$ on $[0,\pi/2]$. Thus the ratio of the largest to the smallest of the other weights is at most $(1+(4/9)^{16})^2$. After normalizing those weights as in (1), the distinguished weight lies between $4^{-33}$ and $(5/8)^{32}(1+(4/9)^{16})^2$. Substitution in (1) bounds its left side by $2^{-100}$, certifying that $b$ is shortest. The [exact arithmetic check](../../../code/research-audits/dyadic-single-row/check_physical_multiplier_certificate.py) verifies these rational bounds and the residue root. The calculation starts from the supplied candidate.
