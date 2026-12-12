# The ideal of a shortest value ratio can miss the public ratio ideal by exponential index

Write $R=\mathbf Z[\zeta]$, where $\zeta$ is a primitive $2n$th root and $n\ge8$ is dyadic. Let $\tau(\zeta)=-\zeta$, write a bar for complex conjugation, and let $q_0(x)=\operatorname{Tr}(x\bar x)/n$. On a fractional ideal $I$ use $q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n$, where $\alpha$ is totally positive and real. The public Hermitian value ideal is $V=\alpha I\bar I$. For any nonzero word $x$, its individual value $h_x=\alpha x\bar x$ satisfies
\[
 (h_x)=V C\bar C,\qquad
 (h_x/\tau h_x)=\frac{V}{\tau V}\frac{C\bar C}{\tau(C\bar C)},
 \qquad C=(x)I^{-1}.
\]
The standard ratio algorithm takes a generator of $V$ as its target. Substituting a shortest word's value for that generator can fail on the entire first shell, even at a highly favorable archimedean ratio. The relative quotient attached to $x/\tau x$ has a related asymmetric cofactor. [Principal ratio acquisition](RATIO_TO_SUM_FILTER_ACQUISITION.md) · [The word quotient and its cofactor](SLOPE_IDEAL_DESCENT.md)

## A nonprincipal example in every sufficiently large degree

Choose a prime $p\equiv1\bmod 2n$ of size $n^{O(1)}$. Linnik's theorem supplies one, and scanning successive integers in this progression with a primality test finds one in polynomial time. Choose a prime $P\mid p$, set
\[
 k=\left\lfloor\frac{n}{8\log_2 p}\right\rfloor,\quad
 B=P^k,\quad H=N(B)=p^k,\quad I=B^{-1},\quad
 T=\zeta+\zeta^{-1},\quad \alpha=1+T/8 .
\]
Here $k\ge1$ for all sufficiently large $n$ and
$2^{n/8}/p<H\le2^{n/8}$. At the completely split prime $p$, the four distinct automorphisms $1,\ \bar{\phantom{x}},\ \tau,\ \tau\bar{\phantom{x}}$ give four distinct primes. The ideal and the metric admit polynomial-bit ordinary presentations. For instance, $HI\subset R$ and scaling the Gram by $8H^2$ makes it integral. Common rational scaling preserves the shell, the ratio, and all determinant-normalized comparisons. [Xylouris, least primes in arithmetic progressions](https://doi.org/10.4064/aa150-1-4)

The denominator of $x\in I$ divides $B$. Every nonintegral $x\in I$ therefore has $q_0(x)\ge n/(4\log_2 H)\ge2$. This uses the dyadic denominator inequality. The ideal $B$ is nonprincipal: if $B=(b)$, the element $b/\bar b$ would have squared coefficient length one and denominator $\bar B$, since $B$ and $\bar B$ are coprime. This contradicts the same inequality. The only integral vectors with $0<q_0(x)<2$ are the signed coefficient axes. Every embedding of $\alpha$ is at least $3/4$ and its mean is one. Hence the entire first shell consists of the $2n$ roots of unity, all of length squared one. Every other nonzero word has squared length at least $3/2$. [Denominator inequality](SHARP_DENOMINATOR_ENERGY_GAP.md)

Every minimizing word gives the same value $h=\alpha$ and ratio
\[
 y=\frac{8+T}{8-T},\qquad h+\tau h=2.
\]
In particular $y$ generates the full real field, since $T=8(y-1)/(y+1)$. Set $J=B\bar B$ and $J'=\tau J$. Then
\[
 V=\alpha J^{-1},\qquad A=V/(\tau V)=y J'/J.
\]
The coprime integral ideals $J$ and $J'$ have norm $H^2$. Thus $1\notin J'/J$, so **every shortest ratio lies outside $A$**. The smallest fractional $R$-ideal containing both $A$ and $y$ is
\[
 A+yR=yJ^{-1},\qquad [A+yR:A]=N(J')=H^2=2^{n/4-O(\log n)} .
\]
Even its additive order in $(A+yR)/A$ is $H$. Indeed for $m\in\mathbf Z$, $my\in A$ exactly when $m\in J'$ by coprimality, and $J'\cap\mathbf Z=p^k\mathbf Z$. The index prices enlarging this particular ideal. An algorithm can use other translates or other modules.

## Determinant and sum comparisons

The homogeneous quotient construction can keep the omitted factor in its determinant estimate. Here its denominator ideal is $J'$, its norm is $H^2$, and the paired common part is $J+J'=R$. The sufficient degree-$d$ track inequality on this family is
\[
 \sqrt d\left(
 \frac{H^{2/n}\operatorname{GM}(1+y)}{2^{3/2-1/d}}\right)^{d-1}<1.
\]
In fact $1+y=2/(1-T/8)$. Pairing $T$ and $-T$ gives
$\operatorname{GM}(1-T/8)\ge\sqrt{15}/4$ because $|T|\le2$ at every embedding. Thus $H^{2/n}\operatorname{GM}(1+y)\le 2^{1/4}8/\sqrt{15}$. This passes the displayed test already at **$d=16$**: after taking logarithms and clearing denominators the strict bound is $15^{120}>2^{467}$. The exact sum stage also simplifies on this branch. Setting $W=(1+1/y)V=2J^{-1}$ gives $W\cap\tau W=2R$, since $J+J'=R$.

These inputs already satisfy the earlier unshifted trace theorem in their original metric. The squared determinant scale of $I$ is $g=\operatorname{GM}(\alpha)H^{-2/n}$. Its squared minimum divided by $g$ is at most $2^{1/4}\,4/\sqrt{15}<1.23<1.7$. The example separates direct affine ratio membership from the homogeneous inequality and from earlier methods. It supplies no lower bound on exact SVP. [Existing fixed-determinant-ratio algorithm](TRACE_BOUND_EXACT_SVP.md)

The standard-Python replay uses exact split residue arithmetic modulo $p^{2k}$ to check the missing ratio, the index and the contracted sum ideal. It independently computes the field norm used in both determinant inequalities from the real tower and from a quadratic resultant. At $(n,p,k)=(128,257,1)$ and $(256,7681,2)$ the respective indices are $66\,049$ and $3\,480\,735\,803\,013\,121$. Both pass the rank-16 and trace gates. The shell proof uses the denominator inequality. The replay performs no lattice search or quantum call. [Exact replay](../code/experiments/shortest_value_ratio_index.py)
