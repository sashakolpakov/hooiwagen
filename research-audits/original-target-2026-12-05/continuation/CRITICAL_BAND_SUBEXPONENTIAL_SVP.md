# Subexponential exact SVP at the critical width-one band

Let $n\ge8$ be a power of two, let $J$ be the signed cyclic shift on $\mathbb Z^n$, and put
\[
 G=AI-B(J+J^{\mathsf T}),\qquad B=2^n,\qquad
 \delta=A-2B\cos(\pi/n)>0 .
\]
The algorithm below enumerates the entire ball $x^{\mathsf T}Gx\le2B$ deterministically in $2^{O(n/\log n)}\operatorname{poly}(\beta)$ bit operations when $\log^+(1/\delta)=O(n)$, for input length $\beta$. If $A\le2B$, this includes the minimum and every shortest vector since any coordinate unit costs $A$. In particular the theorem applies unconditionally to the documented family where $A$ is the smallest odd integer at least $2B\cos(\pi/n)+1$: there $1\le\delta<3$ and $A<2B$. For $A=\lceil2B\cos(\pi/n)\rceil$ the same conclusion holds whenever the indicated lower bound on its gap is verified. The proof does not require an a priori distribution for the binary digits of the cosine. It applies even when all useful lower-field blocks have large ordinary coefficients. [The two width-one parameter choices and chart recovery](TWO_INDEX_BAND_SPECTRAL_FLOOR.md)

## The first difference has two exceptional frequencies

Write $D=I-J$, $\lambda_1=4\sin^2(\pi/(2n))$, and $y=Dx$. The matrix $D$ is nonsingular and
\[
       G=B(D^{\mathsf T}D-\lambda_1 I)+\delta I .
\]
Let $P$ denote the orthogonal projector to the real span of $\cos(j\pi/n),\sin(j\pi/n)$ in coefficient positions $0\le j<n$. This is the bottom eigenspace of $D^{\mathsf T}D$. Every other eigenvalue is at least $4\sin^2(3\pi/(2n))\ge4\lambda_1$, by the triple-angle identity. Thus through the cutoff,
\[
       \|(I-P)y\|^2\le8/3,\qquad \|y\|^2\le8B/\delta .
\]
Take a rational or integer upper bound $Y^2\ge\max(1,8B/\delta)$. The protected family can take $Y^2=8B$. In the ceiling variant, enclose the cosine by rational intervals at successively doubled precision until a positive lower bound within a factor two of $\delta$ is obtained. The nonzero gap is an element of the degree-$n$ cyclotomic field, and the absolute values of all its conjugates are bounded by $|A|+2B$, so its reciprocal has polynomially many bits even without the stronger gap condition. The resulting bit cost is polynomial. The sharper hypothesis controls the enumeration time.

Choose a dyadic $\ell\mid n$ with $\ell\asymp\log n$ as quantified below, and write $d=n/\ell\ge4$. The block at $b$, $0\le b<\ell$, comprises $y_b=(y_{b+\ell j})_{j<d}$. A soft sinusoid $v\in P\mathbb R^n$ restricts to the corresponding two-dimensional soft plane in every block, and $\|v_b\|^2=\|v\|^2/\ell$ by orthogonality of the sine and cosine on those $d$ points. Put $P_d$ for the block projector. With $\xi=(I-P)y$ there is some $b$ with $\|\xi_b\|^2\le8/(3\ell)$. Consequently the integer block $c=y_b$ satisfies
\[
        \|(I-P_d)c\|^2\le 8/(3\ell),\qquad \|c\|^2\le Y^2.             \tag{1}
\]

## One rational lower-dimensional ball contains the required block

Let $D_d=I-J_d$, where $J_d$ is the degree-$d$ signed shift, let $\lambda_d=4\sin^2(\pi/(2d))$, and put $s=1/(\ell(1+Y^2))$. In the main branch $s\le1/4$. Compute a rational $t_d$ between $(1-2s)\lambda_d$ and $(1-s)\lambda_d$, and form the exact rational matrix
\[
         M_d=I-t_d(D_d^{\mathsf T}D_d)^{-1}.
\]
The sandwich for $t_d$ is obtained by approximating $\lambda_d$ with absolute error at most $s/(4d^2)$ and multiplying the result by $1-3s/2$, since $\lambda_d\ge4/d^2$. Standard rational interval evaluation costs polynomial time in the written bit lengths, including $\log(1/s)$. On the soft space $M_d$ has eigenvalue between $s$ and $2s$; elsewhere all eigenvalues lie in $[3/4,1]$. Therefore, with $M_0=I-P_d+sP_d$,
\[
     \tfrac34 M_0\preceq M_d\preceq 2M_0,\qquad
     v_d=(\det M_d)^{1/(2d)}\ge s^{1/d}/\sqrt2.
\]
Every block in (1) satisfies $c^{\mathsf T}M_dc\le 8/\ell$. This is one ellipsoid, independent of the block position $b$.

**Number of integer points.** The coefficient lattice with Gram $M_d$, divided in length by $v_d$, is stable: every nonzero sublattice has covolume at least one in its span. To see this, take the primitive sublattice of largest rank among those minimizing covolume to the reciprocal rank power. The minimum exists by exterior-power discreteness. For primitive sublattices, covolumes of the intersection and the saturation of the sum have product at most the product of the two original covolumes; this follows by orthogonal projection from the intersection, with zero-rank covolume one. Hence sums of minimizing spans are minimizing, so the largest minimizing span is unique. The isometry $J_d$ preserves it, and $X^d+1$ is irreducible over $\mathbb Q$. The span must be full, proving stability after the determinant normalization.

The reverse Minkowski theorem bounds the sum of $\exp(-\pi t_0^2\|v\|^2)$ over this stable lattice by $3/2$ for $t_0=10(\log_2 d+2)$. Every retained point contributes at least $\exp(-\pi t_0^2(8/\ell)/v_d^2)$. Thus the number $N$ of candidate blocks satisfies
\[
         \log(2N)=O\!\left(1+\frac{\log^2(2n)}{\ell}
                               [\ell(1+Y^2)]^{2/d}\right).             \tag{2}
\]
[Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

**Producing the list.** Compute the Voronoi-relevant vectors of the rational Gram $M_d$ by the deterministic single-exponential Voronoi algorithm. Starting at zero, search its lattice adjacency graph by adding each signed relevant vector and retaining just the points in $c^{\mathsf T}M_dc\le8/\ell$. For every nonzero lattice point $c$, the origin is not its nearest lattice point. Some facet inequality of the origin's Voronoi cell is therefore strictly violated at $c$, giving a relevant vector $v$ with $\|c-v\|_{M_d}<\|c\|_{M_d}$. Hence the search reaches every point of the ball. There are at most $2(2^d-1)$ signed relevant vectors. Exact Gram arithmetic, a visited dictionary and the initial preprocessing give $2^{O(d)}N\operatorname{poly}(\beta)$ bit work. The initial algorithm uses rational inner products, and the coordinate lengths of ball points and of the relevant vectors have polynomial bit length by the lower eigenvalue bound and the covering bound from rounding the coefficient basis. [Micciancio and Voulgaris, deterministic Voronoi algorithm](https://cseweb.ucsd.edu/~daniele/papers/Voronoi.pdf)

Choose $u=\max(1,\lceil\log_2(2+Y^2)/n\rceil)$ and let $\ell$ be the largest power of two at most $\log_2 n/[32(u+1)]$. For bounded $u$ this exists, is $\Theta(\log n)$, divides $n$ and gives $d\ge4$ for all sufficiently large $n$. The remaining bounded dimensions can use ordinary exact SVP or enumerate the ball directly by the same Voronoi search in the original Gram. With this choice $[\ell(1+Y^2)]^{2/d}\le n^{1/16}$ for all sufficiently large $n$, since $\log_2\ell\le n$. Equation (2) gives $\log(2N)=o(n/\log n)$. The expensive preprocessing thus takes $2^{O(d)}=2^{O(n/\log n)}$ and the candidate list fits that bound. More generally any unbounded $\log(2+Y^2)/n=o(\log n)$ still allows $\ell\to\infty$ and an $e^{o(n)}$ algorithm. An unconditionally linear-bit ordinary amplitude bound for the ceiling family would suffice for the displayed stronger rate.

## Complete each candidate block with exact checks

For each $c$ in the list try each block position $b$. On the rational affine space $y_b=c$ minimize $y^{\mathsf T}H_y y$ over the reals, where $H_y=D^{-\mathsf T}G D^{-1}$ is positive definite and rational. Solving its restricted linear equations gives the exact rational center $a$. For any variation $v_b=0$ one has $\|Pv\|\le\sqrt{1-1/\ell}\|v\|$: take the supremum of $|\langle v,f\rangle|$ over unit soft sinusoids and use their block mass $1/\ell$. The spectral inequality above consequently implies
\[
          v^{\mathsf T}H_y v\ge (3B/(4\ell))\|v\|^2 .
\]
If an affordable $y$ occurs in this fiber, affine optimality at $a$ gives $\|y-a\|^2\le8\ell/3$. Coordinatewise nearest-integer rounding gives $\|y-\operatorname{round}(a)\|^2\le32\ell/3$. Enumerate integer corrections up to this ordinary energy, using at most $(2n+1)^{\lceil 32\ell/3\rceil}$ trials since integer $\ell_1$ norm is bounded by integer squared norm. Check the block, solve $Dx=y$ over the rationals, and test integral $x$ and $x^{\mathsf T}Gx\le2B$ in the original form. This is $e^{O(\log^2 n)}$ work per block. Retaining distinct verified vectors gives the entire ball and its exact grades. For the finite check, the same rational center and surrogate avoid numerical decisions altogether.

There is also a polynomial-cost completion for the particular good block in the averaging argument. Extend $P_dc$ to the unique full soft sinusoid $a'$ with that block; the extension of a block-plane vector multiplies its norm by $\sqrt\ell$. At a good block this gives $\|a'-Py\|\le\sqrt\ell\,\|\xi_b\|\le\sqrt{8/3}$ and $\|a'-y\|\le2\sqrt{8/3}$. The extrapolate at coordinate $j$ is
\[
             a'_j=\frac2d\sum_{k=0}^{d-1}c_k\cos((j-b-\ell k)\pi/n).
\]
Use rational cosine intervals to obtain a rational vector within $1/4$ in Euclidean norm of $a'$, then round it coordinatewise. Searching all integer corrections of squared norm at most $64$ covers every true word for at least one tested block. The required trig precision is polynomial in the bit length of $c$ and $\log n$; all final membership and energy tests are exact. This gives the same subexponential bound without an $\ell$-dependent exponent in the completion.
