# The coupled critical family reduces to one scalar list

Consider the [coupled module](../../../CRITICAL_BAND_NORM_FOLDING.md#coupled-modules-at-the-larger-coefficient-scale) at fixed $r≥5$. Write $D=1-J$, $c=2B-A>0$, and use the original scalar energy $q(u)=B\|Du\|^2-c\|u\|^2>0$ for $u\ne0$. Let $\mu$ be its scalar minimum. For every such positive definite width-one model,

$$
\mu(Q_r)=\min\{r^2\mu,\ 2rB-c(n-1)\}.
$$

The first candidate is attained by the diagonal copies of all shortest scalar words. The second is attained by putting a single signed rotation of the length-$n-1$ interval on any one track. Take whichever family attains the displayed minimum, including both if tied. These account for every shortest vector.

## Complete description of the ball

The variance identity gives

$$
Q_r(x_1,\ldots,x_r)=q\!\left(\sum_a x_a\right)
                      +B\sum_{a<b}\|D(x_a-x_b)\|^2 .
$$

For $v\ne0$ the integer difference $Dv$ has positive even squared norm, because $D$ is invertible over $\mathbb Q$ and the coordinate sum of $Dv$ is even. Consequently every distinct pair of tracks costs at least $2B$ in the second term. Any partition of $r$ tracks other than $(r)$ or $(r-1,1)$ has at least $2r-4$ unequal pairs: the maximal concentration subject to class size at most $r-2$ is $(r-2,2)$. As $2r-4>r$ for $r≥5$, no such partition lies in the ball $Q_r≤2rB$.

For $(r-1,1)$ there are $r-1$ copies of a common word $u$ and one exception $u+v$. The variance identity forces $\|Dv\|^2≤2r/(r-1)<4$, hence $\|Dv\|^2=2$. These $v$ are precisely the signed negacyclic rotations of intervals of length $1,\ldots,n-1$: up to signed rotation $Dv=1-J^k$ for $0<k<2n$, $k\ne n$. Dividing by $1-J$ and using $J^n=-1$ gives the claimed intervals.

The two possible costs are exactly

$$
Q_{\rm diag}=r^2q(u),\qquad Q_{\rm mix}=2B(r-1)+q(ru+v).
$$

In an affordable mixed tuple, $q(ru+v)≤2B$ and $q(v)=2B-c\,\operatorname{length}(v)<2B$. The triangle inequality in the scalar metric implies $q(u)≤8B/r^2≤2B/r$. Thus **one scalar list through $2B/r$ suffices for the entire ball**. For each listed $u$, test its diagonal and each of the $O(rn^2)$ choices of exception and interval against the original Gram. Include zero in the list. All returned words and their energies are verified; a bounded-error scalar list makes completeness bounded-error.

Furthermore, if $u\ne0$, comparing an affordable mixed word to the diagonal at the same $u$ gives

$$
Q_{\rm mix}-Q_{\rm diag}=2B(r-1)+2\langle ru,v\rangle_q+q(v)
                         \ge2B(r-1)-8B+q(v)>0 .
$$

Here $\|ru\|_q≤2\sqrt{2B}$ and $\|v\|_q≤\sqrt{2B}$. A single-track interval gives an incumbent below $2rB$. The only mixed minima therefore have $u=0$, and their energy decreases strictly with interval length. This proves the minimum and tie classification.

## What the larger-scale example covers

For $B=2^n$ and $1≤\Delta=A-2B\cos(\pi/n)<3$, the scalar squared determinant scale $g=(\det G)^{1/n}$ satisfies **$g>B/4$** at all dyadic $n≥4$. In fact, with $d=n/2$, the [exact real norm bound](CRITICAL_BAND_INTERVAL_AUDIT.md#full-shell-and-hidden-chart) gives

$$
\frac gB\ge\left(\frac{\Delta\,d}{B\sin(\pi/n)}\right)^{1/d}
          =\frac14\left(\frac{\Delta\,d}{\sin(\pi/n)}\right)^{1/d}.
$$

Each nonzero scalar word has energy at least $g$: apply arithmetic-geometric mean to the conjugates of $h u\bar u$ and use the nonzero integral field norm of $u$. The [arbitrary-cap trace theorem](../../../TRACE_BOUND_EXACT_SVP.md) therefore applies to the above scalar list, because $(2B/r)/g<8/r≤8/5<1.7$.

* For $r≥6$, an affordable mixed word has $q(u)≤8B/r^2<B/4$, hence $u=0$. The ball consists of the single-track intervals, zero, and the diagonal scalar ball through $2B/r$.
* For $r≥8$ the diagonal ball also has only $u=0$. The minimum is explicitly $2rB-c(n-1)$, with exactly $2nr$ shortest vectors. The entire ball is elementary in the specified coordinates.
* At $r=5$ the description with translated intervals above is exact. It does not assert that a mixed word with nonzero common track occurs at any particular degree. Such a word cannot minimize.

For an unknown integer presentation the stated input still promises a marked copy of this *specified* scaled model. The cited module-isometry algorithm provides a verified coordinate isometry in bounded-error quantum quasipolynomial time at fixed rank. The cost remains for a hidden presentation even when the model's first shell has a closed formula.

As finite checks, direct PARI/GP enumeration of the scalar Gram and the full 20-dimensional Gram at $(n,r)=(4,5)$ gave the following results. The $(25,16)$ coefficients are the specified $B=2^n$ example. The $(17,12)$ coefficients are a separate control for the general decomposition; in it $h=(3-2\sqrt2)^2$ is the square of a real unit.

| $(A,B)$ | Scalar minimum | Coupled minimum | Shortest words | Nonzero words through $2rB$ |
|---|---:|---:|---:|---:|
| $(25,16)$ | 11 | 139 | 40 | 120 |
| $(17,12)$ | 1 | 25 | 8 | 688 |

The two runs select opposite branches of the exact minimum formula. The counts use the ordinary integer Grams directly with PARI's qfminim.

The general relative determinant reduction in the peer note is sound: a positive Hermitian contraction has all local eigenvalues in $(0,1]$, so their product over the tracks and the $m$ extensions of a lower embedding bounds each of those eigenvalues from below as a scalar operator minorant. The induced scalar block determinant scale is $g_{\rm parent}^{rm}$. With one track fixed at $m=1$, the energy of a variation is at least $1/r$ times its squared Euclidean norm from the track-difference subspace. These facts verify the proposed application, while the variance identity above already proves its algorithmic conclusion without a relative-norm step. This family makes no claim about the scalar minimum above $2B/r$, general hidden coupled modules, or arbitrary-target CVP.
