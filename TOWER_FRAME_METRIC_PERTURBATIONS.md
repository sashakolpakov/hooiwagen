# Exact SVP in a dense invariant metric on a hidden tower overideal

Consider the random tower of ideals $A$ in dyadic degree $n$ from [the orientation theorem](HIDDEN_TOWER_ORIENTATION_SVP.md). At each prescribed rational prime, a fair bit selects one of two conjugate primes in its birth field, and that prime is extended to the top field $K$. Write $R=O_K$, $D=A\bar A$, and $M=(N_K A)^{1/n}$. The choice of conjugate changes $A$ and leaves $D$ fixed. Here $D$ must be public or computable from the specified construction and $n$. The choices forming $A$ are hidden.

Let $h\in K^+$ be totally positive. The physical lattice is $A^{-1}$ with squared norm
$$
                q_h(y)=\operatorname{av}(h\,y\bar y).
$$
The mean and geometric mean refer to the embeddings of $K$, equivalently those of $K^+$ on real elements. The input is a rational Gram matrix and its marked multiplication by $\zeta=\zeta_{2n}$ in an arbitrary integral basis. Multiplying the metric by a positive rational scalar is absorbed into $h$.

**Theorem.** Fix $c_1<c_{\rm tr}$, where one may take $c_{\rm tr}=1.73345844$ in the positive-scalar trace algorithm. Let $1\le E\le C\log^A(2n)$ be an integer cap, with fixed $A,C$. Suppose the unknown physical weight satisfies
$$
       \operatorname{av}(h)\le c_1\operatorname{GM}(h),
       \qquad \operatorname{av}(h)\le E\min_\sigma\sigma h.                \tag{1}
$$
For every fixed $\gamma<2/3$ the tower parameters can be chosen so that, on a $1-\exp(-n^{\Omega(1)})$ fraction of masks, a bounded-error quantum algorithm returns **every shortest vector in the original Gram**. The good-mask event holds simultaneously for all $h$ in (1). Its time is $n^{O(\log n+E)}\operatorname{poly}(S)$ with $S$ the written bit length including the public data. In particular $E=O(\log n)$ gives literal $n^{O(\log n)}\operatorname{poly}(S)$, and every indicated polylogarithmic cap gives quasipolynomial time. On these inputs the squared minimum $\mu$ and squared determinant root $g$ satisfy
$$
                        M^2\le\mu/g\le c_1 M^2,\qquad M^2\ge n^\gamma
$$
for all sufficiently large $n$. The mask probability and the success probability of the algorithm on each good mask are separate.

## Integrality at the required cap

We record the modification of the cap-one proof. Use the orientation theorem's notation $d_l=n/2^l$, $s=\lfloor a\log_2 n\rfloor$, $c=2^b<\sqrt2$, $\theta=b/(1/2+b)$ with $a<1$ and $a(2b+\theta)<1$. If a fractional $y\in A^{-1}$ has $q_0(y)=\operatorname{av}(y\bar y)\le E$, take its earliest denominator cohort $l$ and a field coefficient $z$ in degree $d_l$ retaining a pole there. At any further level $m$, the singleton finite Fourier transform at this prime makes all $2^{m-l}$ coefficients of $z$ nonzero. One therefore has squared length at most $E/2^{m-l}$. AM–GM applied to that coefficient and its denominator gives the orientation theorem's inequality (1) with left side
$$
                         \tfrac12\big((m-l)\log2-\log E\big).
$$
Set $L=s-l$ and $m=l+\lceil\theta L+(1-\theta)\log_2 E\rceil+2$. When $m\le s$, subtracting the later-cohort term gives a fixed positive margin, since $(1/2+b)(1-\theta)=1/2$. The number $t$ of distinct rational-prime bits whose orientation is required by $z$ is then
$$
                  t\gg \frac{d_l}{2^{\theta L}E^{1-\theta}\log n}.
$$
If $m>s$, then $L\le\log_2 E+O_b(1)$. The denominator bound $\log_2 N\operatorname{den}(z)\ge d_l/(4E)$ and the per-bit weight $O(2^L\log n)$ give $t\gg d_l/(E^2\log n)$ here. A common lower bound in both cases is $d_l/(2^{\theta L}E^2 O(\log n))$. [Denominator bound at arbitrary squared cap](SHARP_DENOMINATOR_ENERGY_GAP.md)

Leave a uniformly chosen $1/\log n$ fraction of each cohort unrevealed, rounded up. As in the orientation theorem, a fixed bad mask and selected witness expose $\gg t/\log n$ required bits to this fresh randomness with probability at least $1/2$. Conversely, conditional on the revealed orientations the reciprocal determinant root of the allowed coefficient ideal is $O(c^L)$. The reverse Minkowski bound gives at most $\exp(O(Ec^{2L}\log^2 n))$ candidates through this squared cap. Each still needing $u$ specified unrevealed orientations has conditional success probability at most $2^{-u}$. Thus the probability of any nonintegral word through $E$ is at most
$$
  2\sum_{l<s}\exp\left(O(Ec^{2(s-l)}\log^2 n)
             -\Omega\left(\frac{d_l}{2^{\theta(s-l)}E^2\log^2 n}\right)\right).
$$
The strict power margins $a<1$ and $a(2b+\theta)<1$ absorb these polylogarithmic factors uniformly in $l$. This establishes the good event used below. The count is a probability estimate and requires no enumeration of its candidate set. [Full partial-revelation proof](HIDDEN_TOWER_ORIENTATION_SVP.md#counting-after-a-partial-revelation) · [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Acquiring a coordinate orbit and pricing the original norm

Convert the marked input to a fractional ideal $I$ and a totally positive $\alpha$ giving squared length $\operatorname{av}(\alpha x\bar x)$. In a hidden physical chart there is a scalar $w\ne0$ with $I=wA^{-1}$ and $\alpha w\bar w=h$. The computable ideal $V=\alpha I\bar I$ satisfies $VD=hR$. Its contraction $\nu=(VD)\cap K^+$ is $hO_{K^+}$, so $\kappa=(N_{K^+}\nu)^{2/n}=\operatorname{GM}(h)$ is known. Choose a rational cap strictly between $c_1\kappa$ and $c_2\kappa$ for fixed $c_1<c_2<c_{\rm tr}$, using rational bounds on this root. The scalar stage of the trace theorem lists all totally positive members of $\nu$ through that cap. Keep only $b$ with $bR=VD$. The bounded list contains the true $h$ on a successful call. [Rank-one conversion and positive-scalar trace algorithm](TRACE_BOUND_EXACT_SVP.md#recovering-positive-values-from-a-fractional-ideal)

For each retained $b$ run the asymmetric prescribed-norm algorithm for $x\in I$, $x\bar x=b/\alpha$. Check every proposed witness in the original coordinates. Use one verified word per successful search, or one per terminal Gaussian line. Expanding all Gaussian representations is unnecessary. The number of lines and the per-search work are uniformly capped by the fixed-margin algorithm. For $b=h$, the true word $w$ has cofactor $(w)/I=A$ with exactly the affordable birth-level defects of the orientation theorem. Moreover **any** solution at this $b$ has $q_0(x/w)=1$. On a good mask $x/w$ is integral and therefore a signed power of $\zeta$. Thus every solution of the true scalar supplies the same coordinate orbit. Other scalars can have different successful witnesses. Processing all scalar candidates prevents an earlier success from hiding the true orbit. [Prescribed norm, including the Gaussian leaf and height control](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md)

For each retained word $x$, enumerate the nonzero $v\in R$ with integer coefficient squared norm at most $E$. Insert the physical words $vx$ into a set and evaluate the given rational Gram on them. Every inserted word belongs to the original lattice by the scalar action. The work per witness is $n^{O(1+E)}\operatorname{poly}(S)$ since a qualifying integer vector has coefficient $\ell^1$ norm at most $E$. One may enumerate signed unit-coordinate sums up to this length and use exact deduplication.

The physical word $1$ has squared length $\operatorname{av}(h)$. Every minimizer $y$ satisfies $q_0(y)\le\operatorname{av}(h)/\min h\le E$, hence $y\in R$ on the good event. The true recovered word therefore generates every minimizer in the capped enumeration. Return all physical words having the least value in the union. This pays only the declared cap even when another candidate would suggest a more expensive coordinate search. The finite branch list can be amplified at fixed overhead or to any desired error at logarithmic overhead.

Finally $g=\operatorname{GM}(h)M^{-2}$ by the determinant of the metric and the ideal index. For any nonzero integral $y$, AM–GM gives $q_h(y)\ge\operatorname{GM}(h)|N_K y|^{2/n}\ge\operatorname{GM}(h)$. The physical word $1$ gives the upper bound in the theorem. This comparison allows the smallest embedding of $h/\operatorname{GM}(h)$ to tend to zero within (1).

## A dense metric whose complete minimizing orbit differs from the acquired one

Take $r=3/5$ and $h=((1-r\zeta)(1-r\zeta^{-1}))^{-1}$. The Gram entries for two coefficient positions at signed displacement $j$, $0\le j\le n$, are
$$
           c_j=\frac{r^j-r^{n-j}}{(1-r^2)(1+r^n)}.
$$
This follows by summing the geometric Fourier series over the roots of $X^n=-1$. Also $\operatorname{GM}(h)=(1+r^n)^{-2/n}$. Thus $\operatorname{av}(h)/\operatorname{GM}(h)\to25/16$. Since $\min h\ge(1+r)^{-2}$ and $c_0<(1-r^2)^{-1}$, the coefficient cap $E=4$ works. Its sharp ratio $\operatorname{av}(h)/\min h$ tends to four. The word $1-\zeta$ has energy $2(c_0-c_1)$, with ratio to the coordinate energy tending to $4/5$.

In fact the complete shell on every $E=4$ good mask, for dyadic $n\ge16$, is
$$
                       \{\zeta^j(1-\zeta):0\le j<2n\}.
$$
The strict cap shows any competitor has integral coefficient squared norm at most three. Among signed pairs the strictly decreasing $c_j$ for $0\le j\le n/2$, together with $c_{n-j}=-c_j$, gives precisely the asserted orbit. Its price is below $c_0$ since $c_1/c_0>1/2$. For three occupied sites in a semicircle let the two successive gaps be $u,v$, so $u+v\le n/2$. After signed rotation all three pair correlations are nonnegative. The two largest are $c_u,c_v$, so the price is at least $3c_0-2(c_u+c_v-c_{u+v})$. Using $c_j/c_0\le r^j$ there and $c_j/c_0\ge r^j-r^{n/2}/(1-r^n)$, the price divided by $c_0$ is at least
$$
             3-4r+2r^2-\frac{2r^{n/2}}{1-r^n}>1.
$$
When the three sites lie in no semicircle, their three positive cyclic gaps are at most $n/2$ and at least two are at least $n/4$. The absolute correlations then give a normalized price at least $3-2r-4r^{n/4}>1$. Both inequalities hold already at $n=16$.

As a finite check, direct exact enumeration of all signed integral coefficient words of energies one, two and three in degree 16 gives respective minimum prices, divided by $c_0$, of $1$, $3816490879/4767026372$, and $1572927384/1191756593$. Each value has multiplicity 32 within its grade. This checks the metric calculation on $R$. The exclusion of fractional competitors in the random overideal uses the probability theorem.

The example has strict margins both in the scalar trace test and in the comparison with the other orbits. It therefore lies inside an open set of positive invariant metrics with the same minimizing orbit. For example, a sufficiently small fixed relative change at every embedding changes every squared length by the same relative bounds. Nonadjacent integral pairs cost at least $2(1-r^2)c_0$, words of coefficient energy at least four cost more than $c_0$, and the displayed triple bounds are uniform for $n\ge16$. Positive rational rescaling preserves the scalar and metric ratios.
