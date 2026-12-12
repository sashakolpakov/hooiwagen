# Deterministic exact SVP on a hidden tower of trinomial metrics

The more general coefficient theorem also recovers both unknown multipliers of each trinomial from the same marked input, and handles $A\ge3|B|$ including the mixed boundary ties. [Arbitrary-height proof](UNKNOWN_HEIGHT_TRINOMIAL_TOWER.md) · [Local reading copy](../manuscripts/hidden-trinomial-tower/reading-cyclotomic-filters.pdf)

Write $K_m=\mathbb Q(\xi_m)$, $R_m=\mathbb Z[\xi_m]$, where $m$ is a power of two, $\xi_m$ has order $2m$, and $\xi_m^2=\xi_{m/2}$. The input is a positive rational Gram matrix and the action of $\xi_n$ on a rank-one $R_n$-lattice. Choosing the scalar orbit of a nonzero input basis vector and using the trace pairing gives a fractional ideal $I\subset K_n$ and a totally positive $\alpha\in K_n^+$ with squared length $q(x)=\operatorname{Tr}_{K_n/\mathbb Q}(\alpha x\bar x)/n$. These computations are rational linear algebra.

**Theorem.** Let $2\le d\mid n$ be dyadic. Suppose there are a fractional $R_d$-ideal $B$, a scalar $c\in K_n^\times$, a totally positive $\beta\in K_d^+$, and an odd integer $a_m$ at each degree $m=2d,4d,\ldots,n$ such that
$$
 I=cBR_n,\qquad \alpha c\bar c=\beta H,\qquad
 H=\prod_{m=2d,4d,\ldots,n} f_{m,a_m},\qquad
 f_{m,a}=4+\xi_m^a+\xi_m^{-a}.
$$
A deterministic classical algorithm recognizes this condition and returns the squared minimum and **all** shortest vectors in $2^{O(d)}\operatorname{poly}(S)$ bit operations, where $S$ is the marked input length. None of $B,c,\beta,a_m$ need be supplied. Trying the possible terminal degrees in increasing order gives the same bound in terms of the smallest successful $d$. In particular $d=O(\log^2 n)$ gives $\exp(O(\log^2 n))\operatorname{poly}(S)$ time, and $d=O(\log n)$ gives polynomial time.

## Recovering each exponent from an ideal

The fractional ideal $V=\alpha I\bar I$ is intrinsic to the marking. Initially $V=H\beta B\bar B R_n$ under the promise. At degree $m$ let $\tau(\xi_m)=-\xi_m$. The remaining lower factors and the base ideal extend from $K_{m/2}$, and $\tau f_{m,a}=8-f_{m,a}$. Thus the top exponent satisfies
$$
        (8-f_{m,a})V=f_{m,a}\,\tau V.                 \tag{1}
$$
Test (1) by rational Hermite normal form for each odd $1\le a<m$, one representative modulo sign and $2m$.

At most one test succeeds. Write $\pi=1-\xi_m$, $v_\pi(2)=m$ and $f_a=f_{m,a}$. For $m\ge4$, $v_\pi(f_a)=2$ since $v_\pi(1+\xi_m^{2a})=2$ and $v_\pi(4)=2m$. Each conjugate of $f_a$ is strictly greater than two. Therefore $|N(f_a)|>2^m$, whereas its dyadic part is four. There is an odd prime ideal $P\mid f_a$, and $8-f_a$ is a unit there. If a second exponent $b$ passed, equality of the two quotients $(f_a)/(8-f_a)$ and $(f_b)/(8-f_b)$ would imply $P\mid f_b$. In the residue field both $\xi_m^a$ and $\xi_m^b$ solve $Z^2+4Z+1=0$. The roots are $\xi_m^a$ and $\xi_m^{-a}$. The image of $\xi_m$ retains order $2m$ since $\xi_m^m=-1$ in odd characteristic and $2m$ is a power of two. Hence $b\equiv\pm a\bmod 2m$. The odd prime proves uniqueness without requiring the algorithm to compute it.

Divide $V$ by the recovered $f_{m,a}$, contract the quotient to $K_{m/2}$, and check that extension recovers the quotient ideal. Continue with this contraction. In a promised tower these tests pass by faithful extension and contraction of fractional ideals. Fewer than $n$ exponent trials suffice over the whole tower. A failed test rules out every terminal degree below that step. A successful sequence still requires the following base test.

## Recovering the hidden lower ideal

For a proposed terminal degree $d<n$, form $\alpha_0=\alpha/H$. Choose a generator $\sigma$ of the cyclic group $\operatorname{Gal}(K_n/K_d)$, for instance $\xi_n\mapsto\xi_n^{1+2d}$. Form
$$
       J=I/(\sigma I),\qquad w=(\sigma\alpha_0)/\alpha_0 .
$$
Test $J\bar J=wR_n$. If it holds, the deterministic prescribed-generator algorithm of Lenstra and Silverberg tests whether $J=(u)$ with $u\bar u=w$, and returns one such $u$ when possible. Under the promise $c/\sigma c$ is a solution. Any two solutions differ by an algebraic integer unit whose every conjugate has absolute value one, hence by a power of $\xi_n$. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3)

For the $2n$ root multiples $v$ of $u$, solve $z=v\,\sigma z$ by rational linear algebra. A nonzero solution $z_0$ gives exactly the fixed space $z_0K_d$ by division. Compute $C=I\cap z_0K_d$ by integer normal form and test $CR_n=I$. The module $C/z_0$ is a fractional $R_d$-ideal. The norm equation gives $\sigma(\alpha_0 z_0\bar z_0)=\alpha_0 z_0\bar z_0$, so this scalar is a positive lower-field metric. Therefore an accepted trial gives an actual presentation of the claimed kind. The true $c/\sigma c$ provides one accepted trial whenever the condition holds. For $d=n$ one can take $C=I$ immediately.

All intermediate descriptions have polynomial bit length. The known product of the recovered factors has coefficient $\ell_1$ norm at most $6^{\log_2 n}$. Its inverse is computed by rational linear algebra on a multiplication matrix. Each stripped ideal may be computed directly as the intersection of the original $V$ divided by the accumulated product with the current subfield. This avoids any compounding of intermediate basis bounds. HNF tests, ideal arithmetic and fixed-space intersections use matrices of polynomial dimension and bit length. The prescribed-generator call also has polynomial input and output length. For unknown $d$, cache the unique sequence of quotients and test its possible stopping points starting with the smallest degree.

## Why solving the base returns the complete shell

The extension $I=CR_n$ is the direct sum of $\xi_n^j C$ for $0\le j<n/d$. These blocks are orthogonal in the unweighted metric $\alpha_0$, since distinct relative powers have relative trace zero. Reinsert the recovered factors one degree at a time. At an edge of degree $m$ write a word in the rescaled coordinates as $z=s+\xi_m t$, with $s,t$ in the same lower ideal, and let $q_-$ be the preceding lower metric. The relative mean of $f_{m,a}$ is four, so either occupied block alone costs exactly four times its lower cost. Also $f_{m,a}>2$ everywhere. For every nonzero word, positivity and the relative trace give
$$
          q(z)>2\big(q_-(s)+q_-(t)\big).
$$
If both coordinates are nonzero this is strictly above $4\mu_-$, where $\mu_-$ is the lower squared minimum. It follows inductively, with $k=\log_2(n/d)$, that
$$
       \mu=4^k\mu(C,q_{\alpha_0}),\qquad
       \operatorname{Min}(I,q)=
       \bigcup_{j=0}^{n/d-1}\xi_n^j\operatorname{Min}(C,q_{\alpha_0}).
$$
Use the deterministic Voronoi algorithm in dimension $d$ on $C$. Every shortest vector is Voronoi relevant: another vector of no greater length in its class modulo $2C$, distinct up to sign, would give two nonzero half-sums whose squared lengths add to at most the squared minimum. Retaining the shortest relevant vectors therefore returns all ties. Generating their $n/d$ rotations and transforming to the physical input basis fits the claimed bound. [Micciancio and Voulgaris](https://eccc.weizmann.ac.il/report/2010/014/)

## Normalized minimum and finite check

Let $g=(\det G)^{1/n}$ and $g_B$ be its base analogue. With $r=2+\sqrt3$, the determinant-scale multiplier at degree $m$ is $r(1+r^{-m})^{2/m}$, since $f_{m,1}=(\xi_m+r)(\xi_m+r^{-1})/\xi_m$ and $\Phi_{2m}(X)=X^m+1$. An odd exponent permutes the conjugates. The product of the correction factors is bounded above and below by positive absolute constants, uniformly in $d,n$. Thus
$$
 \frac{\mu}{g}\asymp
 \left(\frac nd\right)^{\log_2(4/(2+\sqrt3))}
 \frac{\mu(B,\beta)}{g_B},\qquad \log_2(4/(2+\sqrt3))=0.1000313730\ldots .
$$
The exponent and the original recursively weighted family already appear in the earlier quantum recognition theorem. An earlier extension also starts from a degree-64 ideal. The deterministic improvement here comes from identifying the individual trinomial ideals without factoring and using a single lower-field descent after removing the entire metric product. [Earlier tower and exponent](RECURSIVE_NEAR_ISOMETRY.md) · [Earlier ideal extension](OBLIQUE_OVERIDEAL_DESCENT.md)

The GP replay recovered the exponents $(5,3,1)$ and $(7,1)$ from two scrambled degree-16 marked inputs. Independent full Gram enumeration gave squared minima $64$ and $32$, with $32$ and $96$ signed minimizers. The second base has 24 shortest words and includes nongenerators. These checks exercise the exponent recovery and the exact shell prediction. The prescribed-generator step above uses the cited deterministic theorem. [Exact GP replay](../code/experiments/dyadic_metric_cascade.gp)
