# Recognizing a unary band profile without a spectral lower bound

Let $n\ge4$ be dyadic, $K=\mathbb Q(\zeta)$ with $\zeta$ of order $2n$, and $R=\mathbb Z[\zeta]$. A rank-one marked input gives an ordinary integral lattice, its positive rational invariant Gram, and its integral mark $J$. A free generator $e$ has profile $h=\sum_{j<n}\langle e,J^j e\rangle\zeta^j$. A band of width $w$ means that the exponents of $h$ belong to $[-w,w]$ modulo $2n$, with the usual sign at $n$. Put $m=2w<n$. At $w=0$ the profile is a positive rational scalar and the prescribed-generator test below suffices.

For $m\ge1$ put

$$
L(m,n)=10^{12}(m+1)^3\log(4m+4)\log(2n+2).
$$

If $n\ge4(L(m,n)+4m^3+1)$, a **deterministic classical** algorithm lists every eligible profile and an actual generating vector for each one, or certifies that none exists. It costs $2^{O(m^2)}\operatorname{poly}(n,\beta)$ bit operations, where $\beta$ is the written input length. The entries can have arbitrary height, and no bound on the smallest eigenvalue of the hidden Gram is required. For an integer-only sufficient test replace the two logarithms in $L$ by the bit lengths of their arguments. The degree condition holds eventually for $m=O(\log n)$. Trying all odd relabelings of the root costs a polynomial factor.

For degrees below the stated threshold this proof supplies no structural recognition guarantee. An unrestricted all-profiles statement would already fail at $n=4,w=1$. The standard lattice $R=\mathbb Z[\zeta_8]$ has generators $(1+\sqrt2)^j$ for all $j\ge0$. Their distinct profiles $(1+\sqrt2)^{2j}$ all have width one because $\sqrt2=\zeta_8+\zeta_8^{-1}$.

The coefficient slice, polynomial gcd and prescribed-generator steps come from the earlier hidden band algorithm. The new step replaces its spectral hypothesis by a lower bound on the *product* of evaluations for the polynomial left after removing the gcd. The manuscript's trinomial solver uses the same two-logarithm theorem for an individual quadratic phase associated with a supplied three-term multiplier. [Hidden band metric recovery](../../HIDDEN_BAND_METRIC_RECOVERY.md) · [Trinomial argument](../../manuscript/src/dyadic-decoding/trinomial-svp.tex) · [Baker and Wüstholz, *Logarithmic forms and group varieties*](https://doi.org/10.1515/crll.1993.442.19)

## Bounding the cyclic resultant

Write $M(f)$ for the Mahler measure of a nonzero integer polynomial. For every $f$ of degree at most $m<n$,

$$
\log |N_{K/\mathbb Q} f(\zeta)|
\;\ge\; n\log M(f)-L(m,n)(1+\log M(f)).                 \tag{1}
$$

For each complex root $\alpha$ of $f$, take $\xi=\alpha$ if $|\alpha|\le1$ and $\xi=1/\alpha$ otherwise. The resultant with $X^n+1$ has absolute value $M(f)^n\prod_\alpha|1+\xi^n|$, counting multiplicities. None of the factors vanishes because a root of $X^n+1$ has degree $n$. A zero root contributes one. For a root of unity of order $v$, $\varphi(v)\le m$ gives $v\le2m^2$ by the Euler product. The nontrivial root of unity $-\xi^n$ has order at most $2v$, giving $|1+\xi^n|\ge2/v$.

For the remaining $\xi$, it suffices to consider $|1+\xi^n|<1/2$. On this disk the principal logarithm satisfies $|\log(-\xi^n)|\le2|1+\xi^n|$. Write it as the nonzero form $n\log\xi-j\log(-1)$ with $j$ odd, $|j|\le n+1$, and $\log(-1)=i\pi$. Let $f_0$ be the primitive minimal polynomial of $\alpha$ and $D=\deg f_0\le m$. It divides $f$. The absolute logarithmic Weil height of $\xi$ is $(\log M(f_0))/D$ and $|\log\xi|\le\pi+\log M(f_0)$. The Baker–Wüstholz modified heights can therefore be bounded by $(1+\pi+\log M(f_0))/D$ and $\pi/D$ for $\xi$ and $-1$, respectively. Their product times $18\cdot3!\cdot2^3(32D)^4\log(4D)\log(2n+2)$ bounds the negative logarithm of the nonzero form. Adding $\log2$ and summing over at most $m$ roots gives (1), including the elementary cases above. All logarithms in the allowance are natural. The proof uses the estimate analytically and does not compute the complex roots or their logarithms.

## Recovering the profile and its basis

Clear rational denominators of the entire ordinary Gram and divide by its integral entry content. Keep the scale for reporting the original profile. This makes the polynomial $t(X)$ represented by $X^w h(X)$ primitive in the hidden basis, since contents agree under integral basis changes and $2w<n$ prevents exponent collisions. Form the pairing ideal $V$ from all written pairings $H(x,y)=\sum_{j<n}\langle x,J^j y\rangle\zeta^j$. On an eligible free input $V=hR=t(\zeta)R$. Compute $V\cap\operatorname{span}_{\mathbb Q}(1,\zeta,\ldots,\zeta^m)$ by HNF. Ordinary coefficient-metric LLL gives a nonzero polynomial $p$ of degree at most $m$ with $\|p\|_2\le2^{m/2}\|t\|_2$.

Take the primitive polynomial gcd $d$ of the unknown $t$ and the known $p$, and write $t=dg$, $p=dv$. Both quotients are integral, $g$ is primitive, and $g,v$ are coprime over $\mathbb Q$. The inequalities $M(a)\le\|a\|_2\le\|a\|_1\le2^{\deg a}M(a)$ and multiplicativity give $M(v)\le2^{3m/2}M(g)$. Also $v(\zeta)\in g(\zeta)R$ by cancellation.

If $g$ is nonconstant, the nonzero integer $a=\operatorname{Res}(g,v)$ annihilates $R/g(\zeta)R$. At any prime $\ell$ the group modulo $\ell$ is a quotient of $\mathbb F_\ell[X]/(X^n+1,g)$ of dimension at most $m$ by primitivity. The primary part therefore has at most $m$ generators, and $|N g(\zeta)|\le|a|^m$. Hadamard on the Sylvester rows gives $|a|\le2^{(7/2)m^2}M(g)^{2m}$. For $z=\log M(g)$, (1) now gives

$$
(n-L(m,n)-2m^2)z\le L(m,n)+4m^3.
$$

The stated degree threshold yields $M(g)\le e$. A constant primitive $g$ already has measure one. All coefficients of $g$ and $v$ are consequently bounded by $e\,2^{5m/2}$. Enumerate the two nonzero polynomials within these bounds, trying $t=p g/v$ by exact polynomial division. Reject failures of integrality, content, symmetry, positivity, band support or $(t(\zeta))=V$. All trials together cost $2^{O(m^2)}\operatorname{poly}(n,\beta)$. The written slice, LLL vector and exact quotient have polynomial bit height in the input and $m$, even when the numerical coefficients are large.

For each surviving profile, take a rational rank-one field chart $(I,\alpha)$ and use prescribed generation on $I$ with absolute square $h/\alpha$. Verify the integral basis and its entire marked Gram, restore the original scale, and discard duplicate profiles. For a fixed profile all generating vectors differ by a root of unity, so its $2n$ generators can also be returned. This is the deterministic polynomial-time CM-order algorithm. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

## Index, subfield and optimization scopes

* A free submodule of additive index at most $H$ can be sought in the full catalogue of maximal-submodule chains, costing $\operatorname{poly}(n,H,\beta)$ at unary rank. Normalize the Gram separately on each trial and verify its chart in the original lattice. The two-sided comparison with $[L:L\cap B],[B:L\cap B]\le H$ uses the earlier two-ideal catalogue at the same polynomial-in-$H$ price. These factors multiply the structural search cost. [Submodule catalogue](HIDDEN_LOW_TREEWIDTH_MARKED_GRAM_MATRICES.md) · [Two-sided comparison](../../HIDDEN_BAND_METRIC_RECOVERY.md)
* Bands in $\eta=\zeta^a$ can instead be recognized at the degree $s=n/\gcd(n,a)$ of $F=\mathbb Q(\eta)$, taking the signed power with $\eta$ primitive of order $2s$. Every nontrivial such subfield admits this choice. For $m<s$ the powers of $\eta$ give distinct signed coefficient positions for the band, so the same content normalization works. If $h\in F$, the pairing ideal contracts to $V\cap F=h\mathcal O_F$ on a true free chart. Take the coefficient slice and apply (1) at $(m,s)$, then test the candidate $h$ on the **original** $I$ and original metric. One can try all such $a$. The degree threshold here uses $s$. On an eligible chart the powers of $\zeta$ in the $n/s$ relative positions give mutually orthogonal copies of the $F$-lattice by the relative trace.
* A verified basis gives exact model recognition at any condition number. Optimizing on that basis still requires an algorithm for the recovered metric. For example, the spectral window or the signed-dominance test in the earlier band solver suffices. An arbitrary-target inverse-diagonal bound can be tested exactly on the recovered Gram. When the ambient degree is small enough, ordinary exact lattice algorithms can directly solve the optimization task without certifying a band model.
