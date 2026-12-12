# Reading a conductor line from two independent pairs

Two pairs of longer native words can identify a shortest conductor line even when the pairs require different multiplier planes. The planes and their multipliers are unknown. At degree 16 and prime 47809, the two-pair search lowers the input LLL squared length from 9 to the certified minimum 8. On the recovered orbit every multiplier plane contains at most two of the source lines. On a separate degree-64 input, every multiplier plane through a shortest line contains at most one source line from the tested pool. These statements use exact number-field comparisons.

## The row supplied by a pair

Let $K=\mathbb Q(X)$ for a primitive $2n$-th root of unity with $n\ge8$ a power of two. Write $Y=X^2$, $Z=Y^2$, $F=\mathbb Q(Y)$, $E=\mathbb Q(Z)$, and let $\sigma$ fix $F$ and negate $X$. Write $Jf=Xf$. A physical nonzero $f=a+Xb$ defines the projective $F$-line $[a:b]$. A multiplier plane through $[f]$ and $[Jf]$ is the set of $F$-lines represented in $Ef+E cXf$ for some unknown $c\in F^\times$. It is a projective copy of $\mathbb P^1(E)$ in $\mathbb P^1(F)$. [Reciprocal conductor planes](RECIPROCAL_ANCHOR_ORIGINS.md)

Use the phase $f/\sigma f=U+XV$. This has relative norm $U^2-YV^2=1$, and replacing $f$ by $Xf$ negates the phase. For source lines $g=[a_1:b_1]$, $h=[a_2:b_2]$, put $D=a_1b_2-b_1a_2$. Distinct lines have $D\ne0$. Compute
$$
 \alpha=-\frac{a_1b_2+b_1a_2}{D},\qquad
 \beta=\frac{a_1a_2+Yb_1b_2}{D}.
$$
The four points $g,h,[f],[Jf]$ lie on one multiplier plane exactly when
$$
                         \alpha U+\beta V\in E .
$$
Indeed the cross ratio is $P/Q$ with $P=\det(f,g)\det(Jf,h)$ and $Q=\det(f,h)\det(Jf,g)$. In the finite slope chart $z=a/b$ its Cayley transform $(P+Q)/(P-Q)$ is the displayed linear form, since $U=(z^2+Y)/(z^2-Y)$ and $V=2z/(z^2-Y)$. The determinant formula extends to infinity. The denominator $P-Q$ is nonzero as $g,h$ are distinct and $Y$ is a nonsquare in $F$. The Cayley transform is an $E$-projectivity, so it also handles $P/Q=0,\infty$. If one of $[f],[Jf]$ equals a source, there are only two or three distinct points and the equation still holds. Any subline through $[f],[Jf]$ admits the stated multiplier presentation by scaling the columns for those two points.

Write $U=u+Yv$ and $V=s+Yt$ with entries in $E$. Taking the odd coefficient of $\alpha U+\beta V$ gives one homogeneous $E$-linear row on $(u,v,s,t)$. All rows and their proportionality classes are obtained before the target, using only the source pairs.

## Why two independent rows suffice

The physical projective phase lies on the quadric
$$
                         2uv-s^2-Zt^2=0
$$
because the odd coefficient of the norm vanishes. This quadric contains no projective $E$-line. The binary form $s^2+Zt^2$ is anisotropic since $-Z$ is a primitive $2[E:\mathbb Q]$-th root of unity with no square root in $E$. If a two-dimensional totally isotropic subspace existed, it would contain a nonzero vector with $u=0$. That vector must have $s=t=0$ and $v\ne0$. Polarization against it forces $u=0$ on the entire subspace, which then has dimension at most one.

Consequently the joint kernel of two independent rows intersects the quadric in at most two projective $E$-points. Obtain them by one binary quadratic. At such a point compute $N=U^2-YV^2\in E^\times$. Discard it if $N$ has no square root in $E$. Otherwise choose $c_0^2=N$. One physical line is $[c_0+U:V]$, using $[0:1]$ when both entries vanish. This follows from $f=1+h$ for a norm-one phase $h\ne-1$, since $f/\sigma f=h$. The opposite square root gives the $J$-mate. Price one line of each pair in the original lattice and metric if $J$ is an isometry. With $M$ supplied source lines, at most $\binom{M}{2}$ rows and $O(M^4)$ row-pair trials suffice. The arithmetic uses fixed-degree univariate root finding over the given cyclotomic fields. The saturated lower-field child searches have their own cost.

For a hidden minimum outside the source lines and their mates, color each source by which multiplier plane through $[f],[Jf]$ contains it. Its color is the odd/even ratio of its coordinates in the basis $(f,Jf)$, taken modulo $E^\times$. The rule needs two same-color pairs supplying independent rows. The pairs may have different colors. There is an input-computable sufficient collision count. A projective row determines $(\alpha,\beta)$ up to common $E$-scaling because the odd-coefficient pairing is nondegenerate. The ratio $[\alpha:\beta]$ determines a symmetric bilinear equation on its two source points, a nonzero combination of $a_1a_2+Yb_1b_2$ and $a_1b_2+b_1a_2$. Its matrix is invertible since $Y$ is a nonsquare. Each first point has at most one partner for this row. Thus all pairs producing a given row are disjoint, and their largest actual multiplicity can be counted directly. More collisions than that maximum guarantee two independent rows. A miss excludes this collision pattern for the tested pool. It does not supply a new pool on an arbitrary input.

## Finite checks

At $n=16$, $p=47809$, $\omega=3069$, use the native HNF basis reduced by exact-Gram LLL at $\delta=0.75$. Nine rows cost strictly more than the incumbent 9. First use them directly and include their rotated lines. The resulting 16 distinct source lines give 64 rows, 2,016 row-pair tests and best squared length 9.

For the second pool, combine each of the nine rows only with its own rotations. Choose the sign giving nonnegative inner product, including both signs at ties. Each of the 169 constructed words costs at least twice its input row's energy. They give 45 pairs of lines up to $J$. Order by least physical energy and lexicographic word, retain the first 17 pairs and include both orientations. This menu and its size were selected in exploratory tests. All 34 oriented source lines are priced before the comparison, and their best cost is 9. Their 287 distinct rows give 41,041 independent row-pair trials, 42 candidate pairs of lines up to rotation, and a total of 59 distinct physical line prices including the source checks. The best has squared energy 8. One returned word is
$$
 X^3-X^4+X^5+X^6-X^8+X^9-X^{12}+X^{14}.
$$
The replay checks the original prime equation and independently enumerates the original reduced lattice to certify the minimum. On that minimizing pair of lines, the largest color class has size two. The producing source indices $(0,20)$ and $(10,32)$ are distinct and require two different multiplier planes. A direct difference of two rows of the full LLL basis was already known to reach 8 on this input. [Two-pair replay](../code/experiments/independent_anchor_phase_pairs.py) · [Earlier comparison](RECIPROCAL_ANCHOR_ORIGINS.md)

At $n=64$, $p=70657$, the 129 native grade-six sources give 256 distinct oriented lines. A separate coverage audit first constructs that pool and then independently enumerates all 21 signed rotation orbits attaining the minimum 5. For each orbit, all 256 source colors differ. Exact arithmetic verifies all 5,376 tags. Thus even one same-color pair is absent for every minimum and every multiplier in this pool. The 17 phases reached by reusing failed origins also exhaust that particular feedback rule. [Feedback tests](RENEWING_RECIPROCAL_PHASES.md)

Its 16,384 distinct rows would give 134,209,536 row-pair trials. This is a retrospective exclusion of this particular supplier. The earlier four-anchor construction with different incidence conditions still reaches three minimum orbits on the same input. [Exact phase audit](../code/experiments/degree64_phase_pair_coverage.py) · [Four-anchor construction](FOUR_ANCHOR_SUBLINE_SEARCH.md)

A separate arithmetic selector works when a table predicts enough products of neighboring field evaluations up to an unknown scale. [Scaled product readings](SCALED_CONDUCTOR_PRODUCT_READINGS.md)

Cross-ratios also recover a conductor line from sufficiently many scattered phase observations subject to a common unknown projective map, including when every opposite pair has been removed. [Projectively scrambled readings](UNMARKED_PROJECTIVE_CONDUCTOR.md)

The same 129 degree-64 rows supply three shortest-vector orbits when their two components are allowed different local signed rotations. The replay searches the covered physical pairs before counting the unrestricted shell. [Separate component readings](NATIVE_SEPARATE_HALF_READINGS.md)
