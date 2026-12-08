# A sampled closest word with every prescribed block label

Let $n=dm$ be a power of two, with $m$ even. Put $R=\mathbb Z[X]/(X^n+1)$ and $g=X^d-1$. Suppose a prime $p\equiv1\pmod{2n}$ and an element $\omega$ of order $2n$ are given. Choose $d/2\le k<n$ with $2k<p$. Write $S(f)=(f(\omega^{2j-1}))_{1\le j\le k}$ in $\mathbb F_p^k$. The homogeneous ideal is $L=gR\cap\ker S$. Let $a=1+X+\cdots+X^{d-1}$.

The quotient $R/gR$ is $\mathbb F_2[X]/(X^d-1)$. Thus $z\in a+gR$ has odd coefficient sum on every residue class of indices modulo $d$, and its coefficient squared norm is at least $d$. Equality holds exactly for the words

$$z=\sum_{i=0}^{d-1} X^{i+d j_i},\qquad 0\le j_i<2m.$$

Here $j_i\ge m$ represents a negative physical coefficient. Every such word in the affine set $z\in a+gR$, $S(z)=c$, is a closest word there. Every nonzero word in $L$ has Lee norm at least $2k+1>d$, hence squared norm greater than $d$, by the signed odd-moment decoding bound. Equivalently, a signed word of Lee length $s\le2k$ with zero syndrome has its signed-root locator $\prod_{l=1}^s(1-u_l T)$ even through degree $2k$ by Newton's recurrence (odd power sums vanish and $p>2k$). Its signed roots occur in antipodal pairs, incompatible with reduced signed coefficients. [Signed odd moments and uniqueness](../../NEGACYCLIC_LEE_GRAPH.md)

## The quotient records a bit from each block

The affine map $z\mapsto (z-a)/g\bmod gR$ is defined on the entire first coset. At a closest word it equals $\sum_i (j_i\bmod2)X^i$. Indeed $(X^{dj_i}-1)/(X^d-1)$ reduces to $j_i$ in $R/gR$. Division by $g$ is an injective change of coordinates on $gR$, since $R$ is a domain. In particular the labels are naturally elements of a ring quotient, with no chosen coefficient window upstairs. Fixing any pattern $v\in\{0,1\}^d$ leaves $m$ possible signed monomials per block. Their evaluations at $\omega$ range over the multiplicative coset $\omega^{i+dv_i}\langle\omega^{2d}\rangle$, of order $m$.

Define

$$B=\min\!\left(1,\frac{((2k-1)(p-1)/m-1)\sqrt p+1}{p-1}\right),\qquad V=(p/m)^k B^{2(d-k)}.$$

In the following bounds assume $k\le d$. For uniformly random $c\in\mathbb F_p^k$, except with probability at most $4\,2^d V$, **every** quotient label has at least $m^d/(2p^k)$ closest words. A planted version first chooses some desired label $v_0$, then samples its $d$ block monomials independently and uniformly, and outputs their sum $z_0$ and $c=S(z_0)$. This supplies one exact closest word. Its joint-label guarantee has failure probability at most $4\,2^d V+\sqrt V/2$. The sampler uses $d\log_2 m$ independent random bits and polynomially many operations in $n,\log p$. Constructing a closest word at a second specified label is not an operation promised by this estimate.

For the proof fix $v$. Let $P_v$ be the syndrome law for its independent choices, and let $\phi_i(b)$ be the Fourier coefficient for the $i$th choice at $b\in\mathbb F_p^k$, using additive characters. For $b\ne0$, $P_b(U)=\sum b_j U^{2j-1}$ is nonconstant. On a coset $wH$ of order $m$, its character average is a full average over $u\in\mathbb F_p^\times$ of $e_p(P_b(wu^{(p-1)/m}))$. The degree is at most $(2k-1)(p-1)/m$ and its highest exponent is prime to $p$ (both factors are prime to $p$). The polynomial additive Weil bound, followed by deletion of $u=0$, gives $|\phi_i(b)|\le B$. This also applies when the displayed bound exceeds one, since the trivial bound is one. [Weil's bound for complete additive sums, polynomial case](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

For any $k$ chosen blocks the map from their signed choices to their total syndrome is injective. Two choices with the same syndrome give a difference of Lee weight at most $2k$; equal resulting vectors determine all choices by their distinct block positions. Thus the partial syndrome is uniform on $m^k$ points. Plancherel on $\mathbb F_p^k$ gives $\sum_b\prod_{i<k}|\phi_i(b)|^2=p^k/m^k$. Independence and the uniform character bound on the other blocks imply

$$\mathbb E_{c\ {\rm uniform}}(p^k P_v(c)-1)^2=\sum_{b\ne0}\prod_{i<d}|\phi_i(b)|^2\le V.$$

Chebyshev and the union bound prove simultaneous coverage with the claimed multiplicities. Cauchy–Schwarz gives total variation at most $\sqrt V/2$ between $P_{v_0}$ and uniform, proving the planted statement. The unconditioned syndrome law is the average of these $P_v$ and meets the same total variation bound.

For example take $k=d/2$, $p\le n^{3/2-\epsilon}$ with $0<\epsilon<1/2$, and $d$ the largest dyadic integer at most $n^\delta$, with fixed $0<5\delta<2\epsilon$. Then $m=n/d$ and $B\le O(k\sqrt p/m)$. Consequently $V\le [O(d^5 p^2/n^3)]^{d/2}=\exp(-\Omega_{\delta,\epsilon}(d\log n))$, which absorbs $2^d$. Every label has $\exp(\Omega(d\log n))$ genuine closest words with the stated high probability. For $p=O(n)$ any fixed $\delta<1/5$ works. The estimates are conditional on the supplied small split prime. They do not give that prime supply at arbitrary dyadic degrees.

## Literal prescribed sites and restricted choices

One can also prescribe the coefficients of any $u$ named physical positions in distinct blocks to be literal zeros or positive ones. To prescribe one, choose that signed monomial with positive sign; to prescribe zero, choose a particular different position. Do this without using any other position from the prescribed blocks. The other $d-u$ blocks still contribute independent signed choices from cosets of size $m$, and may simultaneously carry their own quotient parity bits. For each joint pattern the same proof gives $V_u=(p/m)^k B^{2(d-u-k)}$ when $d-u\ge k$. Thus the uniform-syndrome probability that any joint pattern has fewer than $m^{d-u}/(2p^k)$ witnesses is at most $4\,2^d V_u$. A first witness at a chosen pattern may again be sampled, at an additional failure cost of $\sqrt{V_u}/2$. For fixed strict slack in the preceding exponent comparison, $u$ can be a sufficiently small positive fraction of $d$. All $u$ physical positions can be named in advance.

These are constructions of common data and linear readouts for shortest affine representatives. A reduction to an unrestricted shortest-vector problem must separately enforce the intended constraints and account for other short homogeneous vectors and nonconstant ring tags.

## A growing alphabet in an invariant quotient

For any dyadic $\ell\mid m$, the quotient $R/(X^{d\ell}-1)$ is $\mathbb F_2[X]/(X^{d\ell}-1)$. A closest word has exactly one nonzero residue in each block $i$, at site $i+d(j_i\bmod\ell)$. Fix these $d$ symbols arbitrarily from an alphabet of size $\ell$. Each block then has $L=2m/\ell$ independent signed choices, giving an evaluation coset of order $L$. With $B_L$ the displayed character bound using $L$ in place of $m$, the same reasoning shows that, except with uniform probability at most

$$4\ell^d (p/L)^k B_L^{2(d-k)},$$

every one of the $\ell^d$ patterns occurs at least $L^d/(2p^k)$ times. The planted version adds at most $\tfrac12\sqrt{(p/L)^k B_L^{2(d-k)}}$ to the failure probability. For $k=d/2$, $p=O(n)$, and dyadic $d,\ell$ of orders $n^\delta,n^\beta$, any fixed $\delta,\beta>0$ with $5(\delta+\beta)<1$ suffices. Indeed the failure bound is at most $4[O(d^5\ell^5 p^2/n^3)]^{d/2}$. The $d\log_2\ell$ bits label one-out-of-$\ell$ choices in a specified ring quotient. Passing from that representation to arbitrary Boolean tests on its binary address is a separate operation.
