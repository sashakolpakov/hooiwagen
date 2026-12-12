# Exact decoding from bounded square profiles

For coefficient energy $B=O(n)$, a supplied sign window can be priced in polynomial time even when it has arbitrarily many independent sign parameters. Squaring eliminates those signs. More generally, a supplied rank-$r$ space of squared evaluation profiles gives an exact search in $(2B+1)^r\operatorname{poly}(S)$ time, including a separately specified efficient membership test. This is a readout theorem. It does not construct a window containing a minimum on every input.

## The integer coefficient bound

Let $n$ be dyadic, $R=\mathbb Z[\zeta_{2n}]$, $K=\mathbb Q(\zeta_{2n})$, and let the odd prime $p\equiv1\pmod{2n}$ have primitive root $\omega$ of order $2n$. Write $\rho_j=\omega^{2j+1}$ and use the coefficient energy $q(f)=\sum_{i<n}f_i^2$. Assume $B\in\mathbb Z_{\ge1}$ and $p>2B$.

For $f\in R$, every coefficient of $h=f^2$ satisfies
$$
 |h_j|=\left|\sum_{i<n}\epsilon_{ij}f_i f_{(j-i)\bmod n}\right|
 \le\left(\sum_i f_i^2\right)^{1/2}
       \left(\sum_i f_{(j-i)\bmod n}^2\right)^{1/2}=q(f),
 \qquad \epsilon_{ij}\in\{1,-1\}.
 \tag{1}
$$
The signs implement reduction modulo $X^n+1$. Thus the residue of $f^2$ determines its exact integer coefficients whenever $q(f)\le B$: take the unique centered representatives modulo $p$. This uses the algebraic square, not $f\bar f$.

## Bounded-rank square-profile search

Suppose an explicitly supplied space $V\subset\mathbb F_p^n$ of dimension $r$ contains $(f(\rho_j)^2)_j$ for every desired word in a supplied search family $\mathcal W$. A square-profile space is allowed to contain additional profiles. Inverse DFT gives a coefficient space $H$ of the same dimension. Its normalization is
$$
       h_i=\frac1n\sum_{j<n}\rho_j^{-i}h(\rho_j)\pmod p.
$$
Choose $r$ coordinate rows on which $H$ projects isomorphically. Enumerate their proposed **integer** values in $[-B,B]^r$. Each choice determines a unique element of $H$. Center all its coefficients and regard the resulting vector as $h\in R$. Find all roots of $Y^2-h$ in $K$ by exact number-field polynomial factoring. There are at most two roots unless $h=0$, which only produces the excluded zero word. Test each root for integrality, $0<q(f)\le B$, membership in the original lattice, membership in $\mathcal W$, and any actual digit pins.

Every desired word appears: its true square has the enumerated pivot coefficients, and (1) makes its centered lift exact. Every accepted output is checked in the original problem. The number of profiles is at most $(2B+1)^r$, the output count is at most twice that, and the bit cost is
$$
 (2B+1)^r\operatorname{poly}(n,\log p,\log(B+1),S_{\mathcal W}),
 \tag{2}
$$
when the family has polynomial-time membership. Exact polynomial factoring over the explicit number field supplies the root step. Candidate coefficients have $O(\log p)$ bits; genuine squares have $O(\log(B+1))$ bits. One may discard any lift with a coefficient outside $[-B,B]$ before factoring. For $r=0$ there is no nonzero desired word under the same cap. This $r$ is a profile rank, not the original module rank.

Membership is part of the cost, not an assumed short-vector oracle. A supplied native ideal or other integral lattice is checked by its basis and integer normal forms. For an explicitly generated multiplicative torus coset, quantum discrete logarithms followed by Smith normal form give a polynomial-cost membership test, as in [joint torus windows](JOINT_TORUS_WINDOWS.md). Sign windows have the following classical test.

## Sign windows and free scales

On the active roots let
$$
 f(\rho_i)=a_i(-1)^{A_i e},\qquad e\in\mathbb F_2^t,
 \tag{3}
$$
with known $a_i\ne0$ and row vectors $A_i$. Prescribed inactive roots have value zero. The squared profile is the single **known vector** $(a_i^2)_i$, so one centered lift and one quadratic factorization suffice. For a candidate, test the zero pattern, require $f(\rho_i)/a_i\in\{1,-1\}$, and solve the resulting binary linear system for $e$. No enumeration of the $2^t$ parameters occurs. Such a window contains at most two nonzero words through the cap.

If there is one unknown common scalar, $f(\rho_i)=\lambda a_i(-1)^{A_i e}$, the squared profiles lie in a one-dimensional space. Choose any nonzero coefficient of its inverse DFT. Its true integer value is one of the $2B$ nonzero integers in $[-B,B]$. These $2B$ choices suffice, rather than a scan of $\mathbb F_p^\times$. For membership choose an active anchor $i_0$, divide all ratios by $f(\rho_{i_0})/a_{i_0}$, and solve
$$
 \operatorname{signbit}\!\left(
 \frac{f(\rho_i)/a_i}{f(\rho_{i_0})/a_{i_0}}
 \right)=(A_i+A_{i_0})e.
$$
The anchor then determines $\lambda$. With $c$ independently scaled blocks, the square-profile rank is at most $c$; use one anchor per block in the same binary system. Therefore $B=n^{O(1)}$ and polylogarithmic $c$ give quasipolynomial readout. A guarantee that input-generated windows cover a minimum is still needed.

## Two actual pins can encode general search at a different cap

The low-cap hypothesis is substantive. Take a 3-CNF with $m$ clauses on signs $s_i\in\{1,-1\}$, and let
$$
 P(s)=\sum_{C}\prod_{(i,\varepsilon)\in C}\frac{1-\varepsilon s_i}{2}
     =\sum_\chi b_\chi\chi(s).
 \tag{4}
$$
This is the integer number of violated clauses, between zero and $m$. There are at most $8m$ nonconstant monomials before combining equal ones. Choose dyadic $n\ge\max(8,2M+4,m)$, where $M$ is the number of nonconstant monomials retained, and a split prime $p\equiv1\pmod{2n}$. Then $p>m$. A prime of polynomial size exists and can be found in polynomial time by scanning: the least-prime bound in [Xylouris, *On Linnik's constant*](https://arxiv.org/abs/0906.2749) is $C(2n)^{5.2}$.

Fix the native spectral site $\omega$ to zero. Allocate two other sites $\rho,\lambda$ to each nonconstant monomial $\chi$, and assign their values $u\chi(s),v\chi(s)$, where
$$
 u+v=0,\qquad \rho^{-1}u+\lambda^{-1}v=n b_\chi.
 \tag{5}
$$
These equations have a unique solution; retained coefficients are nonzero modulo $p$, so $u,v\ne0$. Give every remaining site the constant character. At least three such sites remain. Choose their nonzero weights so their total inverse-DFT contributions to coordinates zero and one are respectively $1$ and $b_1$. This is always constructive: set all but three weights to one, vary the third among $1,2,3,4$, and solve for the other two. Each solved weight is a nonconstant affine function of the varying one, so at most two trials are forbidden. All nonnative sites are therefore active.

The inverse DFT now has the exact residue identities $L_0=1$ and $L_1=P(s)$. Center every physical digit to obtain an integer native word. Every such lift has
$$
                  q(f)\le B_{\rm wide}=n(p-1)^2/4.
$$
The two **actual integer** pins $f_0=1,f_1=0$ hold exactly when the formula is satisfied. No parity condition on the physical digits is imposed. The monomial characters are supplied by a sign group of arbitrary rank. This proves NP-hardness of this general, high-cap, pinned-window feasibility problem; it proves no hardness assertion about native minimum-shell SVP. In particular $p>2B_{\rm wide}$ fails.

Equations (5) also encode an arbitrary sparse univariate polynomial using characters $T^e$ on a cyclic parameter. This is a separate sparse-root encoding; one cyclic sign character does not represent arbitrary independent Boolean signs.

## Exact replay and scope

Run `python3 experiments/square_profile_windows.py` with PARI/GP's `gp` on `PATH`. Python uses only its standard library. The [replay](../code/experiments/square_profile_windows.py) checks:

- A formula-derived all-active construction at $n=32,p=193$: exactly five of eight assignments satisfy the formula and exactly five pass the actual pins. The general lifting cap is $294912$.
- A cyclic polynomial $(T-2)(T-3)$ at $n=8,p=17$: exactly parameters $2,3$ pass the pins.
- A supplied sign window at $n=8,p=17,B=3$: one fixed-scale or six projective quadratic factorizations recover the same pinned word as independent enumeration of respectively $128$ or $2048$ parameter choices.
- A genuinely two-dimensional square space: $48$ nonzero profile guesses agree with an independent check of all $3^8$ ternary coefficient words through the cap.

The low-cap replay offsets and square spaces are deliberately supplied from small words. They test exact decoding and membership, and do not claim discovery of an unseeded winning window. This mathematical proof is not a Lean formalization.

## Primitive content and rational square lines

There is a finite test for all rational scales on an integral projective line. Define the coefficient content of a nonzero word to be the positive gcd of its integer power-basis coefficients. If $g\in R$ has content one, then
$$
                    \operatorname{content}(g^2)\in\{1,2\}.
 \tag{6}
$$
For an odd prime $\ell$, the algebra $R/\ell R$ is reduced: $X^n+1$ has no repeated roots in odd characteristic. Thus $g^2\in\ell R$ would imply $g\in\ell R$, contradicting content one. At two, let $\pi=1-\zeta$. There is one prime above two and $2R=\pi^nR$ up to a unit. Since $g\notin2R$, one has $v_\pi(g)<n$, so $v_\pi(g^2)<2n$. Consequently $g^2\notin4R$. This proves (6).

Let $h$ have content one, with a fixed choice of sign. If $f^2\in\mathbb Qh$, write $f=a g$ with $a$ the coefficient content of $f$. Since $h$ is primitive, any rational scalar taking it to an integral coefficient vector is an integer. Equation (6) therefore gives
$$
                 f^2=\varepsilon a^2\delta h,
             \qquad \varepsilon\in\{1,-1\},\quad\delta\in\{1,2\}.
 \tag{7}
$$
For native coefficient SVP, negative signs are absorbed by multiplication of a square root by $i$, preserving the original ideal and energy. Hence roots of just $Y^2-h$ and $Y^2-2h$ suffice for pricing every possible rational square line. Root rotations of the profile need only two representatives, $h$ and $\zeta h$: even rotations multiply a square root by a root unit. The necessary condition that $|N_K(h)|$ be a perfect square is an inexpensive exact filter; it is not sufficient.

After finding a root, divide its coefficient content to obtain a primitive vector $g$. The rational line intersects $R$ in $\mathbb Zg$. Its intersection with the native prime $P$ is $\mathbb Zg$ if $g(\omega)=0$, and $p\mathbb Zg$ otherwise. This gives its exact nonzero original price without an unknown rational-scaling search.

## A necessary combination length on dense minima

A coefficient-metric minimum $f$ in an odd native prime is coefficient-primitive. If its content $a>1$ is prime to $p$, division by $a$ gives a shorter word in $P$. If $p\mid a$, its energy is at least $p^2$, whereas $\zeta-\operatorname{center}(\omega)$ is an original nonzero word of energy at most $1+(p-1)^2/4<p^2$.

Write $\mu=q(f)$. Orthogonality of the power basis under normalized trace, followed by Jensen's inequality, gives
$$
 q(f^2)=\frac1n\sum_\sigma|\sigma f|^4
       \ge\left(\frac1n\sum_\sigma|\sigma f|^2\right)^2=\mu^2.
 \tag{8}
$$
Suppose supplied integral profiles $h_j$ have energy at most $R$, and a nonzero integer combination $H=\sum_j a_jh_j$, with $L=\sum_j|a_j|$, has a root-rotated rational square line containing a minimum. Dividing the coefficient content of $H$ only decreases its energy. Equations (7)--(8) and the triangle inequality imply
$$
             \mu^2\le4q(H)\le4L^2R,
             \qquad L\ge\frac{\mu}{2\sqrt R}.
 \tag{9}
$$
In particular, on the [dense native families](RAMIFIED_BLOCK_TRANSFER.md) with $\mu>n/64$, a menu of $R\le Cn$ rows requires $L>\sqrt n/(128\sqrt C)$. A signed sum must use at least this many terms, counted with multiplicity. This bound concerns integer coefficient budgets; unrestricted rational combinations and higher-dimensional profile spaces are not covered. It does not assert that every LLL row has energy $O(n)$.

The scale mismatch can occur even at the shortest scale of $P^2$: Minkowski's cube bound supplies a nonzero word of energy at most $n p^{4/n}=O(n)$ in the native prime range, while a primitive profile for a minimum square has energy at least $\mu^2/4=\Omega(n^2)$. Shortness in $P^2$ alone therefore need not acquire the desired square line.

## Input-only square-ideal acquisition scan

The separate [square-ideal scan](../code/experiments/square_ideal_profile_scan.py) uses no target word. Its fixed menu is the first twelve split primes in each of degrees eight and sixteen, the smallest primitive root, and exact-Gram $0.99$-LLL at reorderings $1,3$. Hensel lifting $\omega$ modulo $p^2$ gives the coefficient kernel for $P^2$. Every reduced basis has determinant $p^2$ and every pulled-back row is checked at that Hensel root. The menu includes all rows and both signs of every pooled pair. It tests the projective scales and rotations above, and also checks the original unscaled rows. All returned roots are squared exactly and their rational lines are priced in the original $P$.

The 24-case replay tested 576 raw rows and 14784 raw signed pairs. After projective deduplication it computed 8812 resultants; adding 576 separate unscaled-row checks gives **9388 total resultants**. The exact norm filter left 8668 distinct quadratic requests. Projective roots occurred on seven degree-eight inputs and one degree-sixteen input. Seven of these eight best prices tied plain original-root $0.99$-LLL; the remaining one was worse. Unscaled row roots occurred on three degree-eight inputs, also tying that control. There were **zero strict improvements**. The observed runtime was about 8.4 seconds; no global minimum claim is attached to this comparison.

Run `python3 experiments/square_ideal_profile_scan.py`; optional `--json output.json` writes all records. It requires python-flint and PARI/GP on `PATH`, has no scratch imports, and writes no file unless requested. The fixed finite scan is evidence about this menu, not a uniform coverage result.
