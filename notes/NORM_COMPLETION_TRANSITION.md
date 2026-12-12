# Listing Hermitian norm representations near the determinant ratio two

Let $K=\mathbb Q(\zeta_{2n})$ have dyadic degree $n$, let $I$ be a fractional ideal of $R=O_K$, and let $h\in K^+$ be totally positive. We seek **all** $x\in I$ such that $x\bar x=h$. Set $D=(h)/(I\bar I)$. Reject a nonintegral $D$ and put $X=\sqrt{N_KD}$. At any solution the integral cofactor $A=(x)/I$ satisfies $A\bar A=D$ and $NA=X$. Let $S$ be the input bit length. All logarithms below are natural unless a base is given.

**Theorem.** For any fixed $\epsilon>0$, if $X^{2/n}\le 2\exp(n^{-\epsilon})$, all representations can be listed in bounded-error quantum time
$$
  \exp\!\left(O\!\left(n^{8/9}+
        \frac{n^{1-\epsilon}}{\log(2n)}\right)\right)\operatorname{poly}(S).
$$
There is no restriction on the number of primes or their splitting pattern. The algorithm also gives quasipolynomial listing when a polylogarithmic number of high-weight conjugate pairs suffice to restore an inverse-polylogarithmic margin below two. At literal equality $X^{2/n}=2$, $X=2^{n/2}$ is a power of two. The only possible prime of $D$ is then the unique dyadic prime, so the forced-factor step below followed by one deterministic prescribed-generator test suffices. This theorem treats one supplied Hermitian value. [Earlier fixed-slack norm completion](DYADIC_NORM_COMPLETION.md) · [Earlier prime-support refinement](DYADIC_NORM_SUPPORT.md)

**Size of the true answer.** For any fixed $C$, including $C>2$, the number of solutions with $X^{2/n}\le C$ is at most $(3/2)\exp(100\pi C(\log n+2)^2)$. In the metric $q_h(y)=\operatorname{av}(y\bar y/h)$, every solution has length one. The normalized length determinant of $I$ is $X^{-1/n}$ and the scalar acts irreducibly, so scaling lengths by $X^{1/n}$ makes the lattice stable. Each solution contributes at least $\exp(-100\pi C(\log n+2)^2)$ to the Gaussian mass bounded by $3/2$ in the reverse Minkowski theorem. Thus at a fixed determinant ratio the algorithmic issue is recovering a list of quasipolynomial size. [Regev and Stephens-Davidowitz](https://annals.math.princeton.edu/2024/199-1/p01)

## Buying a margin with prime allocations

Factor $D$ using quantum integer factoring and finite-field ideal arithmetic. At every conjugation-fixed prime $P$ an odd exponent is impossible. Absorb $P^{v_P(D)/2}$ into $I$ at even exponents, leaving exactly the same solutions. Recompute $D,X$, and denote the resulting parameter by $X_0\le X$. The remaining primes come in pairs $(P_i,\bar P_i)$ with common exponent $e_i$. A solution cofactor allocates $a_i$ to $P_i$ and $e_i-a_i$ to $\bar P_i$, for some $0\le a_i\le e_i$. The contribution to $\log X_0$ is $w_i=e_i\log NP_i$. Each $NP_i\ge2n+1$, since in odd residue characteristic the reduction of $\zeta_{2n}$ has order $2n$.

Choose $0<\delta\le1/8$, rational. In any order, take the shortest prefix whose weight is at least
$$
   T=\left[\log X_0-\frac n2\log\!\left(\frac2{1+2\delta}\right)\right]_+.
$$
Empty prefixes are allowed. This stopping test uses integer powers and a rational threshold. For each orientation of the prefix, multiply $I$ by $\prod_iP_i^{a_i}\bar P_i^{e_i-a_i}$ to obtain $I'$. The solution sets partition according to these exact allocations: $x\in I'$ forces at least the displayed exponents, and $x\bar x=h$ forces their sum to be exactly $e_i$. All trials have the same remaining parameter, with $(X')^{2/n}\le2/(1+2\delta)$.

Before the last selected pair the total weight is less than $T$. Since $\log(e_i+1)\le e_i\log2$, the logarithm of the number of branches is bounded by
$$
  \frac{T\log2}{\log(2n+1)}+\log(e_{\rm last}+1).
$$
The last factor is only polynomial in $S$: $e_{\rm last}\le\log_2(ND)$ and $\log ND=\operatorname{poly}(S)$. This separately prices a pair whose weight overshoots the entire threshold. The proof works in particular with decreasing weights, which can stop after a few large pairs. Preprocessing has polynomial bit cost per trial.

## The decoder at a variable margin

For each $I'$ use the conductor-halving algorithm with $\gamma=1+\delta$. At degree $m$ and current parameter $Y$, the relative tag $x\,\overline{\tau x}$ lies in a computed residue class of twice an ideal. Here $\tau$ negates the current scalar. The normalized tag has length one, and the minimum normalized subdeterminant of twice that ideal in length units is $2Y^{-2/m}$. On every true path $Y^{2/m}\le (X')^{2/n}$, since the extension of the child cofactor divides the parent cofactor. Therefore the certified radius is at least $(1+2\delta)/(1+\delta)>1$. Verify the tags and recurse on the corresponding saturated half-field lines. False nodes failing the cofactor, integrality, or covolume bound can be discarded. At degree two the remaining cofactor is a positive integer strictly below two. The original descent gives explicit tag congruences, Gaussian termination and a polynomial bit-length bound obtained by LLL refreshing in the root coordinates. The same refresh applies to each prefix trial, since $I'$ has polynomial bit length. [Descent and bit-height proof](DYADIC_NORM_COMPLETION.md)

In the published list decoder $J$ is the least list index for $\gamma$. It satisfies $J=O(1+\delta^{-1}\log(e/\delta))$. Each call at ring rank one has auxiliary rank at most $\max(2,2J-1)$, outputs at most $3^{J-1}$ points, and costs
$$
           \exp(O(J^4\log^2(2n)+J^8))\operatorname{poly}(S).
$$
Indeed the logarithm of its sampling dimension is $O(J^2\log(2n)+J^4)$ and the logarithm of the dimension-dependent step bound is the square of that quantity up to an absolute factor. The list tree has depth at most $\log_2 n$, so it adds $O(J\log(2n))$ to the log cost. Certified calls may be repeated on failure. Accounting for the whole bounded tree gives the same expected-time order, or bounded error by truncation and amplification. Each output is checked in the original ideal. [Theorem B(a), list size and index](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414) · [Uniform rank and step bounds](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean#L52)

Set
$$
 \delta=\min\!\left\{\tfrac18,\,
 \frac{\lceil\log_2(2n)\rceil}{2^{\lceil(\log_2 n)/9\rceil}}\right\}.
$$
For large $n$, this has order $n^{-1/9}\log(2n)$, giving $J=O(n^{1/9})$. Also $T\le[\log(X/2^{n/2})]_++n\delta$. The uniform bound we have obtained is
$$
 \exp\!\left(O\!\left(n^{8/9}+
       \frac{[\log(X/2^{n/2})]_+}{\log(2n)}\right)\right)
       \operatorname{poly}(S).
$$
The near-boundary hypothesis gives the stated theorem. The factor $\log(2n)$ in the choice of $\delta$ offsets the logarithm in the published list-index bound.

**High-weight pairs.** More generally, if after the forced factors one can reach $(X')^{2/n}\le2/(1+2\delta)$ by enumerating $k$ pairs, the prefix overhead is at most $\prod_{i=1}^k(e_i+1)$. Decreasing-weight order finds such a prefix with no more pairs. In the near-boundary regime $\log X=O(n)$, so $k=\operatorname{polylog}n$ and $\delta^{-1}=\operatorname{polylog}n$ give $\exp((\log n)^{O(1)})\operatorname{poly}(S)$. For example, if these pairs have total weight $\Omega(n/(\log n)^a)$ for fixed $a$, choose $\delta$ a sufficiently small constant times $(\log n)^{-a}$. This dominates the possible $O(n^{1-\epsilon})$ excess. The algorithm can test dyadic slack choices using the actual residual. With constant slack and $k=O(\log n)$ the bound sharpens to $\exp(O(\log^2(2n)))\operatorname{poly}(S)$. A listing bound at unrestricted cofactor and arbitrary support is a different question. [Uniform large-output examples](PRESCRIBED_NORM_LIST_OUTPUT.md)
