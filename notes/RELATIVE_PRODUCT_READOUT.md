# Selecting factors from a positive relative-product price

Let $k_0=\mathbb F_q\subset k=\mathbb F_Q$ be ternary fields, $d=[k:k_0]$, and $T=\operatorname{Tr}_{k/k_0}$. Use their canonical additive characters $\psi_0,\psi$. Fix $l$ independent elements $\beta_j$ over $k_0$ and target coordinates $s_j\in k_0$. Suppose a real signed physical price has a written expansion

$$
 F(u,v)=\sum_{i=1}^L c_i\psi(A_i u+B_i v)
$$

with exact coefficients and efficient sign comparisons. If its sum over $u\ne0$ and $T(\beta_j uv)=s_j$ is strictly positive, one can select $(u,v)$ in this domain with $F(u,v)>0$. The algorithm is Las Vegas. For polylogarithmic $l$, quasipolynomial $L$ and polynomial written field data, it takes quasipolynomial expected time. The same holds with $v\ne0$ imposed. The signed total itself is priced by [relative product traces](RELATIVE_PRODUCT_TRACES.md), subtracting the $u=0$ axis when it belongs to the window.

## Strata for the first factor

Put $V=\operatorname{span}_{k_0}\{\beta_j\}$. Define the linear form $b_s$ on $V$ by $b_s(\sum t_j\beta_j)=\sum t_js_j$. At $y=1/u\ne0$, the sum of $F(u,v)$ over all allowed $v$, divided by the common positive multiplicity $Q/q^l$, is

$$
 Z(y)=\sum_{i:B_i y\in V}c_i\,\psi_0\big(T(A_i/y)+b_s(B_i y)\big).
$$

This is orthogonality on the affine space of allowed products $uv$. For $B_i\ne0$, the indicated support is a linear flat $B_i^{-1}V$ of dimension $l$. A zero $B_i$ contributes on every $y$. If $v=0$ must be excluded and $s=0$, subtract $(q^l/Q)F(u,0)$ from this normalized price. This adds at most $L$ terms of the everywhere-supported kind. Use the enlarged term count in the bounds below.

Construct the distinct intersections of the support flats, the ambient space and zero by linear algebra. There are $(1+L)^{O(l+1)}$ of them because, after choosing a first nonambient flat, each further necessary intersection strictly decreases dimension. For a nonzero flat $W$ in this list, use the stratum obtained by deleting zero and all proper intersections with support flats. These disjoint strata cover $k^\times$. Each term is either absent or present on an entire stratum.

Compute the **total of the actual $Z$** over each $W\setminus\{0\}$ first. For each term integrate over its intersection with $W$. In positive dimension $r\le l$ parametrize the intersection by $Y(t)=\sum_{j=1}^r w_jt_j$ with independent $w_j\in k$. The phase is $T(A/Y(t))$ plus a linear form in $t$. Its sum is given by the same norm-denominator and Artin–Schreier hypersurface count as in the relative-trace proof. Here $t\mapsto-t$ makes the character sum real. When the intersection is the full ambient space and $d>l$, the term necessarily has $B=0$. Invert $y$ and sum its single additive character on $k^\times$ directly. Subtract the totals of already priced proper *strata* in order of increasing dimension. A strictly positive total yields a positive stratum. This pricing does not assume the support terms on a flat agree with the support terms on its faces.

## Sampling on a positive stratum

For a real-valued function $Z$ of positive mean in a finite uniform domain, suppose $\|Z\|_\infty^2\le 2L\,\mathbb E Z^2$. Then

$$
 2\mathbb E Z_+\ge\mathbb E|Z|\ge\mathbb E Z^2/\|Z\|_\infty,
 \qquad \Pr[Z>0]\ge 1/(4L).
$$

The norm estimate follows when $Z$ is a combination of at most $L$ unit-modulus functions whose normalized Gram matrix has least eigenvalue at least $1/2$. The coefficient vector bounds $\|Z\|_\infty$ by Cauchy–Schwarz.

In the ambient stratum with $d>l$, substituting $u=1/y$ leaves ordinary additive characters. Merge identical characters. The deleted fraction in the full $u$-space is at most $(1+Lq^l)/Q$, including zero. The remaining normalized correlations of distinct characters are bounded by this fraction divided by the surviving fraction. If the deleted fraction bound is at most $1/(4L)$, the Gram criterion and uniform sampling apply. Otherwise $Q\le4L(1+Lq^l)$, and $d>l$ implies $q\le 8(L+1)^2$. Thus a full scan on this branch costs $(1+L)^{O(l+1)}$.

For a positive-dimensional stratum in $W$ of dimension $r\le l$, each present function has phase $T(A/Y(t))+\lambda(t)$ with $\lambda$ linear over $k_0$. Merge identical rational phases over $k_0$. Indeed, over $k$ one has

$$
 T(A/Y(t))=\sum_{i=0}^{d-1}
 \frac{A^{q^i}}{\sum_j w_j^{q^i}t_j}
 \qquad(t\in k_0^r\setminus\{0\}).
$$

Group proportional denominator forms and discard zero residues. Each difference of unmerged phases therefore has either at least one simple pole hyperplane, or just a nonzero linear part. The grouped forms and the remaining linear part give an exact algebraic test for equality. Constant phases, if introduced in the presentation, can be absorbed into the coefficients.

For clarity, sample a random affine line $t=a+\tau b$ by independent uniform $a,b\in k_0^r$. With probability at least $1-(d+d(d-1))/q$ every remaining pole form is nonzero on $b$ and the pole locations on the line are distinct. For two nonproportional forms $P,R$ the collision equation $P(a)R(b)-R(a)P(b)=0$ is a nonzero polynomial of degree two. Schwartz–Zippel applies on the subfield grid even though its coefficients are in $k$. On a good line the restricted nonconstant rational phase has at most $d+1$ simple poles including infinity. Its character sum has magnitude $O((d+1)\sqrt q+d+1)$. For example, the three constant twists of the Artin–Schreier cover have genus $2s'-2$ for $s'$ simple poles. The Hasse–Weil bound controls each absolute-trace bin by counting that twist, with $O(s'+1)$ boundary points. This gives the stated absolute estimate even for a complex line sum. If no pole remains, a nonzero linear phase has zero average on the whole space. [Artin–Schreier genus formula, §2](https://www.math.colostate.edu/~pries/Preprints/12paper34clean1210.pdf)

Averaging over the lines bounds the correlation on $W$ by $O((d+1)/\sqrt q+(d+1)^2/q)$, assigning any removable origin value zero. Deleting the at most $L$ proper intersections and zero removes a fraction at most $(L+1)/q$. Once $q$ exceeds a sufficiently large absolute constant times $(L+1)^2(d+1)^4$, the normalized off-diagonal correlations on the stratum are at most $1/(2L)$. The Gram criterion applies, and sampling uniformly in $W$, skipping deletions and testing $Z(y)>0$, takes $O(L+1)$ expected trials. One can use the algorithmic threshold $q>2^{16}(L+1)^2(d+1)^4$: on a good line each of the three absolute-trace bin counts differs from one third of the affine domain size by at most $(4(d+1)\sqrt q+2d+6)/3$. The bad lines and removed fraction give the preceding bound with room at this threshold. At smaller $q$, enumerating the at most $q^l$ points of $W$ is within $(2+d+L)^{O(l+1)}$.

After an accepted sample, $u=1/y$ is explicit. The remaining $v$ form an affine space given by linear equations over $\mathbb F_3$. The sum of each $\psi(B_i v)$ on any subspace prefix follows from linear algebra, including its translation phase. Repeatedly take a trit branch of positive total, subtracting $v=0$ if required. This recovers $v$ in $O(\log Q)$ refinements. Where one reading pair represents several physical records, a further physical readout is needed. The compatible basis-box readout and its assumptions are described in [product digit selection](PRODUCT_DIGIT_SELECTION.md).

The selection guarantee starts from a positive signed price. It does not supply such a price at an arbitrary first shell.

## Finite check

Over $\mathbb F_{81}/\mathbb F_9$ take $\beta=1$ and the real price $2\operatorname{Re}(\psi(u+v)+\psi((1+\eta)u+\eta v))$, where $\eta$ is the primitive 16th root from the native grid. The two reciprocal-factor lines have eight nonzero points each. The outer stratum has 64. At all nine relative-trace targets every one of the 80 first-factor prices agrees with the literal sum over admissible second factors. At target $s=\eta^2$, the $\mathbb F_9^\times$ stratum has signed total 36, both signs occur, and four of its eight factors have positive price. This small check enumerates the field and checks the stratum formulas; the large-field bound above comes from the character estimate. [First-factor and native moment replay](../code/experiments/native_kloosterman_moments.py)
