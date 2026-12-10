# Recovering a totally positive element from an ideal residue and a trace bound

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\). Given a fractional ideal \(H\), \(r\in H\), a positive integer \(m\), and a bound \(B>0\), put \(g=(NH)^{1/n}\). If \(mg\ge2B\), a single rank-two marked canonical filtration finds the unique totally positive \(z\in r+mH\) with \(\operatorname{Tr}(z)/n\le B\), or reports an empty list. This includes equality. It costs bounded-error expected \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) bit operations for rational \(B\) or the bound \(B=ng\) used below. The method only uses the written ideal and residue. It also works when the source of the residue was a weighted ideal in a different class.

For two distinct candidates \(z,z'\), the norm of their difference to the power \(1/n\) is at least \(mg\). Positivity at all embeddings gives
\[
  |N(z-z')|^{1/n}\le n^{-1}\sum_\eta |\eta z-\eta z'|
                   <n^{-1}\operatorname{Tr}(z+z')\le 2B.
\]
The following algorithm reaches this elementary uniqueness threshold. A Euclidean ball enclosing the positive simplex can require a larger modulus by a factor of order \(\sqrt n\). Earlier algorithms use translated coefficient modules and Laguerre bases to list possible values in a named residue. Here a rank-two graph finds a unique lift up to a sharp trace-and-norm threshold. [Earlier positive-value coset lists](LAGUERRE_VALUE_COSETS_AT_LARGER_RADII.md)

## A two-column lattice for the positive simplex

Reject \(B<g\) by AM–GM. Form
\[
    L=\{(u,v)\in H\oplus R: u-rv\in mH\}.
\]
This congruence has index \(m^n\) in \(H\oplus R\). First consider the invariant metric whose Hermitian square at each place is
\[
        |v-u/(2B)|^2+\mathrm e^2 |u/(2B)|^2.
\]
Its normalized trace defines the real squared norm. The squared determinant scale of the rank-two lattice is \(\mathrm e m g/(2B)\). Indeed the placewise two-column change has determinant of absolute value \(\mathrm e/(2B)\) and the normalized coefficient metric of \(R\) has covolume one.

An attained \(z\) gives the submodule \(R(z,1)\) in \(L\), already saturated by the last coordinate. Its squared scale is the geometric mean of \(f(t)=(1-t)^2+\mathrm e^2t^2\) at \(t_\eta=\eta z/(2B)\). The quadratic \(f\) interpolates \(\exp(2t)\) at zero and matches its value and derivative at one. The Hermite interpolation remainder on the real interval containing \(0,1,t\) gives
\[
        \exp(2t)-f(t)\ \ge\ \tfrac43 t(t-1)^2 \quad (t\ge0).
\]
This also follows at the repeated nodes by continuity. Since the average of the \(t_\eta\) is at most \(1/2\), the line scale is at most \(\mathrm e\). Strictness follows from positivity and at least one \(t_\eta\le1/2\).

For a rational implementation choose rational \(A\ge B\) and \(0<E\le\mathrm e\), replacing \(B,\mathrm e\) by \(A,E\) in the metric. Write \(\varepsilon=(g/(8nB))^n/100\). It suffices to have \(A/B\le1+\varepsilon\) and \(E/\mathrm e\ge1-\varepsilon\). One may first obtain any smaller positive dyadic precision budget by approximating \(g/B\) from below within a factor of two. All these approximations have polynomial bit cost, also at equality in the modulus bound.

Indeed put \(t_\eta=\eta z/(2A)\). Then \(t_\eta\le n/2\), and \(|Nz|\ge NH\) implies
\[
       t_\eta\ge\frac{(g/A)^n}{2n^{n-1}}.
\]
For one \(t_\eta\le1/2\), the interpolation remainder yields \(\log f(t_\eta)\le 2t_\eta-t_\eta/(3\mathrm e)\). For all other places use \(\log f(t_\eta)\le2t_\eta\). Replacing \(\mathrm e\) by \(E\) only decreases these line norms. The line scale is thus at most \(\mathrm e\exp(-(g/A)^n/(6\mathrm e n^n))\). Since \(A\le2B\), the exponent saving exceeds \(4\varepsilon\), while the ambient scale \(E m g/(2A)\) is at least \(\mathrm e(1-\varepsilon)/(1+\varepsilon)\). This gives strict separation for the rational metric.

A line of scale strictly below the ambient scale forces instability. The first canonical term therefore has field rank one and is that line. For example, if a second independent line of scale no greater existed, the exterior determinant and placewise Hadamard inequality would bound the square of the ambient scale by the product of the two line scales. This contradicts strictness. Compute the first term even on a failed trial, discard higher rank and lines with zero second coordinate, then divide the coordinates of any nonzero vector in a returned line. Test membership in the original coset, reality, positivity and the original trace inequality. All tests use the original written data and exact number-field operations. [Canonical filtration and its cost](HN_DECODING_INDEX.md)

## The sharp threshold using the norm of the ideal

More generally suppose every desired positive element has $|Nz|^{1/n}\ge G$ for a known $G\le B$. Taking $G=g$ needs no additional information. The algorithm recovers the unique candidate whenever
\[
                       mg>2\sqrt{B^2-G^2}.                              \tag{1}
\]
Geometric-mean superadditivity on nonnegative vectors, applied to $(z+z')^2=|z-z'|^2+4zz'$ placewise, gives the matching uniqueness bound. In fact $|N(z-z')|^{2/n}+4G^2\le (2B)^2$. Superadditivity follows by dividing each input by its geometric mean and applying the weighted arithmetic–geometric mean inequality at each place. Zero entries follow by continuity.

For $B=G$ equality in AM–GM requires $z=B$ at all embeddings, so test this scalar directly. For $0<G<B$ normalize $a=G/B$ and put
\[
 d=\sqrt{1-a^2},\quad l=1-d,\quad u=1+d,\quad
 \lambda=1/d^2,\quad \mu=a^2/d^2,\quad
 t=\lambda(l-1)-\mu\log(l/a).
\]
Set $c=1+d\tanh t$, $s=d/\cosh t$. Use the graph metric
\[
        |u_0/B-cv|^2/s+s|v|^2
\]
on a pair $(u_0,v)$ in $L$. Its ambient squared determinant scale is $mg/B$. The line of a positive element has scale $\operatorname{GM} f(\eta z/B)$, where $f(x)=((x-c)^2+s^2)/s$. For every $x>0$,
\[
        \log(f(x)/(2d))\le \lambda(x-1)-\mu\log(x/a).                 \tag{2}
\]
Indeed at $l,u$ the values on both sides are $t,-t$, respectively, by $lu=a^2$ and the definitions of $c,s$. Their derivatives are $-1/d,1/d$ at those two arguments. For the difference of the right and left sides, the derivative has denominator $x((x-c)^2+s^2)$ and a cubic numerator with positive leading coefficient and negative constant term. It has roots $l,u$ and a third root strictly between them by Rolle's theorem. Its signs are therefore negative, positive, negative, positive. Both outer critical points are global minima of value zero. This proves (2). Averaging (2) over the embeddings uses $\operatorname{av}(\eta z/B)\le1$ and $\operatorname{GM}(\eta z/B)\ge a$. The line scale is at most $2d$, strictly below the ambient scale by (1). The same first-term and exact verification steps apply, including the norm test if $G>g$.

For $G=g$ and rational $B$, or $B=ng$, the strict gap and the positive parameters have inverse magnitudes of polynomial bit length. For example the sign of $(m^2+4)g^2-4B^2$ is decided by taking the $n/2$-th powers of its two positive terms. The resulting rationals have polynomial bit size, which also gives a polynomial bit bound for separating them when unequal. Apply the same argument to $B^2-g^2$. To evaluate $t$ one may use $l=a^2/(1+d)$ and $t=-1/d+(1-d^2)\operatorname{atanh}(d)/d^2$. The elementary bounds $d\le\operatorname{atanh}(d)\le d/(1-d^2)$ give $-d\le t\le0$ and $s\ge d/\cosh(1)$. Thus all parameters and the inverse of the positive two-column Gram have polynomial bit height in these computations, in the sense that their magnitudes and inverse eigenvalue are bounded by powers of two with polynomial exponents. Certified approximations give a rational Gram between $(1-\eta)$ and $(1+\eta)$ times the real Gram, with $(1+\eta)2d<(1-\eta)mg/B$. Entrywise error smaller than $\eta$ times a certified least eigenvalue bound divided by four suffices. The filtration is run only on the rational Gram. Other written algebraic $G,B$ use their actual comparison and approximation costs.

Equality in (1) can give two distinct **first** profiles of the same weighted source at a dyadic modulus. In $K=\mathbb Q(\zeta_8)$ take $I=R$, $\alpha=2+\sqrt2$, and hence $H=\alpha R=\sqrt2 R$, $G=g=\sqrt2$. The unit $1+\sqrt2$ and its inverse lie in $R$. The words $1$ and $(1+\sqrt2)^{-1}$ have profiles $2+\sqrt2$ and $2-\sqrt2$ and grade two. Every nonzero word has integral grade at least $\sqrt2$, so both are shortest. Their profiles agree modulo $2H$, and $2g=2\sqrt{2^2-g^2}$. The norm-sensitive strict inequality supplies the original endpoint $mg=2B$ for free whenever $G>0$. The preceding interpolation argument gives a second metric for that endpoint.

### Listing at equality

When $G=g$, $B$ is rational, and $mg=2\sqrt{B^2-g^2}>0$, all candidates can still be found in the same time bound. There are at most two. If distinct $z,z'$ occur, the inequalities in the uniqueness argument are equalities. AM–GM forces $z+z'=2B$. The equality criterion for geometric-mean superadditivity forces $(z-z')^2$ and $zz'$ to be proportional at every place with the same proportionality factor. Their sum with weights $1,4$ is constant, so $zz'=g^2$. Thus both candidates are roots of $X^2-2BX+g^2$. Its coefficients are rational because at the endpoint $g^2=4B^2/(m^2+4)$. Find all its roots in $K$ and test them. If any qualifies, this gives the entire list.

Otherwise every prospective solution gives a strict, effectively separated inequality in (2). To see the bit bound, let $P(x)=x^2-2x+a^2$. Choose an integer $D\ge1$ clearing the denominators of $P(z/B)$ for every $z\in H$, using the square of a common denominator for $H/B$ and the denominator of $a^2$. When $P(z/B)\ne0$, its norm has absolute value at least $D^{-n}$. At some embedding $x=\eta z/B$ we have $|P(x)|\ge D^{-1}$. Since $x\le n$, both distances $|x-l|,|x-u|$ there are at least $1/((n+2)D)$.

Write $F$ for the nonnegative difference in (2). The middle root of $F'$ equals $v=c^2+s^2$ by the constant coefficient of the cubic numerator. Its two distances to $l,u$ are at least $d(1-d)\ge da^2/2$, using $-d\le \tanh t\le0$. Move from the contact point $l$ or $u$ towards $x$ in the interval on which $F$ increases away from that point. For its first
\[
           \eta_0=\min\{da^2/4,1/((n+2)D)\}
\]
of length, the distance to the other contact is at least $d$ and that to $v$ is at least $da^2/4$. The derivative formula gives $|F'|\ge a^2 y/(12(n+2)^3)$ at distance $y$ from the starting contact, since its denominator is at most $3(n+2)^3$. Integration shows the log saving averaged across embeddings is at least $a^2\eta_0^2/(24n(n+2)^3)$. This has inverse of polynomial bit length, so the same rational approximation and first-term test find any remaining candidate. For $B=ng$ and integral $m$ the sharp equality cannot occur, as $n^2-1$ lies between consecutive squares.

For a written integral ideal $S$ and an affine value class modulo $SH$, the strict version of (1) uses $(NS)^{1/n}$ in place of $m$. The graph index is $NS$, positive differences lie in $SH$, and the proof and rational metric estimates are otherwise unchanged. This prices a supplied class also when several finite places are specified together.

### Searching near a positive profile ray without a residue or a known grade

Let $H=\alpha I\bar I$ on a weighted unary input and take a written totally positive $w$. Put $H'=H/w$ and $g'=(NH')^{1/n}$. For a first profile $h=\alpha x\bar x$, write $z=h/w$ and define its dimensionless spread
\[
       D_w(h)=\big((\operatorname{av} z)^2-(\operatorname{GM}z)^2\big)/(g')^2 .
\]
Here $\operatorname{GM} z/g'=\operatorname{GM}h/g\le n$, independent of the condition number of $w$. Fix rational $0<\delta<1/4$. One can find a list containing every first profile with $D_w(h)\le 1/4-\delta$ by using $m=1$, so the trials start with no finite-place data.

Try grid values $b\ge1$ at multiples of $\delta/2$, up to the first multiple at or above $n^2+1$. Set $B_b=g'\sqrt b$ and $G_b=g'\sqrt{\max(1,b-1/4+\delta/2)}$. At the first grid value at or above $(\operatorname{av}z/g')^2$, the spread hypothesis gives $\operatorname{GM}z\ge G_b$, and integrality gives the other lower bound $g'$. Also $2\sqrt{B_b^2-G_b^2}\le g'\sqrt{1-2\delta}<g'$. Thus (1) yields at most one exact positive $z$ on each trial. Keep $wz$, testing the original cap and deduplicating. The normalized algebraic ratios in these tests are square roots of known rationals, with the strict displayed relative gap. All comparisons and rational metric approximations therefore retain a polynomial exponent on original height. There are $O((1+n^2)/\delta)$ trials. A named positive ray and a fixed positive slack cost strict quasipolynomial time even if its largest and smallest embedding magnitudes have a binary-large ratio. The ray $w=1$ needs no template input. These conditions use the arithmetic and geometric means in the transported ideal. Earlier tensor-tube searches use Euclidean distances in the physical tensor metric. [Tensor tubes and the independent norm-realization step](TENSOR_PROFILE_TUBES_IN_THE_ORIGINAL_METRIC.md)

This yields a shortest-word solver on sources for which a tried ray meets the displayed bound on an actual first profile and at least one such recovered profile passes a priced norm-realization test. Use a stated budget on all trials and take the cheapest actual realization. To see the limitation of the constant ray on canonical unitary ideals, $\operatorname{av}h$ is an integer and $H=R$. The integer $\operatorname{av}h$ itself has zero spread and belongs to the same trial. Uniqueness thus forces $h$ to be rational whenever its spread lies in the stated range. [Spread on high-minimum canonical classes](FLAT_PROFILE_GRADE_AND_SPREAD.md)

## Profiles on arbitrary weighted unary ideals

Let \((I,\alpha)\) be a weighted unary source, \(H=\alpha I\bar I\), and \(g=(NH)^{1/n}\), now also the original squared determinant scale. For \(0\ne x\in I\) write \(h=\alpha x\bar x\in H\) and \(C=(x)I^{-1}\subseteq R\). Use the phase homomorphism \(\Phi\) on all fractional ideals at the working dyadic precision. Let \(\pi=1-\zeta\), \(e=v_\pi(H)\), and \(s_H=(\pi\bar\pi)^{e/2}\). This is a real local generator of \(H\), since \(v_\pi(\alpha)\) and \(2v_\pi(I)\) are even. Negative valuations are allowed. Write \(\gamma\zeta=\zeta^5\), \(\partial y=\gamma y/y\), and \(\mathcal T=\langle\zeta\rangle\). Use the address at rational modulus \(4n\)
\[
        A_H= [\partial(h/s_H)]\,\partial\Phi(C)
            = [\partial(\alpha x^2/s_H)]/\partial\Phi(I)
                \quad\text{modulo }\mathcal T .
\]
The derivatives are taken on local field elements before reducing their unit values. This expression survives every scalar change of chart, as \(H,h,C\) are unchanged. For any particular source and local generator \(b\) of its ideal it differs from the squared address of \(x/b\) by the computable unit \(\partial(\alpha b^2/s_H)/\partial\Phi(I)\). [Classical phase computation](A_CLASSICAL_DYADIC_FRAME_FOR_EVERY_WEIGHTED_UNARY_IDEAL.md) · [Canonical unimodular profile inversion](EXACT_PROFILES_FROM_INTRINSIC_DYADIC_ADDRESSES.md)

Given just **the ideal \(H\) and the address \(A_H\)**, one can list every possible exact \(h\) through physical grade \(ng\) in strict quasipolynomial time. Conjugation kills the phase and root ambiguities in \(A_H\bar A_H=(\partial(h/s_H))^2\). Solve this finite unit square equation at \(4n\) using the dyadic unit presentation. For any one solution \(r_0\), the two signed residues \(\pm r_0\) modulo \(2n\) contain every possibility for \(\partial(h/s_H)\), since the smaller valuation of the sum and difference of two local unit roots is at most \(v_\pi(2)=n\). Try \(j=v_\pi(h/s_H)\) from zero to \(\lfloor n\log_2 n\rfloor\). Indeed \((h)/H=C\bar C\) is integral with norm at most \(n^n\). At a shortest word one can restrict to \(0\le j<n\) by division by \(1+i\) on the original ideal. For each sign solve
\[
        \partial u=(\pm r_0)(\gamma\pi/\pi)^{-j}\pmod {2n}.
\]
On a hit a solution is \(u=h/(s_H\pi^j)\). The nonempty solutions form one translate of the fixed-unit group of cardinality \((2n)^2n^2/8\). List them by the signed cycles on power-basis coefficients. Each gives a coset of \(2nH\) in \(H\) through its local value \(s_H\pi^j u\). Lift a representative by HNF, taking the valuation of the local generator out before reducing. The preceding positive-simplex algorithm with \(m=2n, B=ng\) returns **at most one** exact totally positive element per trial. Check each recovered normalized derivative square against the supplied norm of the address and deduplicate. The resulting polynomial-size cover includes all physically attainable profiles sharing the address and \(H\). Actual occupancy on an ideal can still require testing the phase and the ordinary cofactor class. The algorithm amplifies the polynomially many marked calls to any stated aggregate success probability. [Finite unit count and lift](MODULAR_SECOND_DIFFERENCES_ON_THE_ORIGINAL_UNARY_IDEAL.md#numerical-modulus-independent-of-the-order-of-sigma) · [Attained norm allocation on the actual source](CLASS_TREES_WITH_NORM_ONE_DECODING_AT_THE_LEAVES.md)

In the other direction, a named \(h\) gives the real factor and the class of \(C\bar C\). It does not specify \(\partial\Phi(C)\) for any attained allocation on the original ideal. The input-only selection of a minimizing address remains open.
