# Cutting a shortest-vector search with an artificial symmetry

Let $L$ be the input lattice and $q(x)=x^{\mathsf T}Gx$ its original positive quadratic form. Write $\mu(L)$ for the least nonzero squared length. An integral direct sum $L=U\oplus V$ gives us the freedom to change $u+v$ to $u-v$. This sign change preserves membership even when it changes length. Comparing the two lengths gives information about an unknown minimum.

## Cuts valid before the minimum is known

Let $P$ project onto $U$ along $V$, and write $u=Px,\ v=(1-P)x$. Every global minimum satisfies $q(u+v)\le q(u-v)$, or $\langle u,v\rangle_G\le0$. If the two summands are modules over the lower cyclotomic ring, we also have

$$
q(x)\le q\bigl(u+\epsilon v\bigr)
$$

for every lower-field root of unity $\epsilon$. Each comparison uses a bijection of $L$, so it applies on the pure summands as well. For a mixed pair, the rotations give distinct relative orientations. Comparing their original energies retains an orientation of least energy.

For $X=xx^{\mathsf T}$, every such comparison with map $A$ is a linear halfspace

$$
\operatorname{tr}\bigl((A^{\mathsf T}GA-G)X\bigr)\ge0.
$$

All splits use the same $X$. Their inequalities accumulate, and a violated inequality at an actual vector gives the shorter vector $Ax$. A positive semidefinite trial matrix can also violate a cut before an integer candidate is available.

There is a stronger comparison on the mixed part. Keep the two pure children $U,V$. If $u,v\ne0$, they are independent and all vectors $u-kx$, $k\in\mathbb Z$, are nonzero members of $L$. For any shortest mixed $x$, taking $k=0,1$ gives

$$
2\langle u,v\rangle_G\le-\max\{q(u),q(v)\}.
$$

Thus mixed components of a minimum must meet at an angle of at least $120^\circ$. All integer comparisons with $A=P-kI$ have a cheap separation test. For any rational $X\succeq0$ with $h=\operatorname{tr}(GX)>0$, the least cut value occurs at the integer nearest $\operatorname{tr}(P^{\mathsf T}GX)/h$, by expansion of the quadratic in $k$. At an actual vector this tests shortestness in the entire plane lattice $\mathbb Zx+\mathbb Zu$. Indeed, the reduced $y=u-kx$ satisfies $|\langle x,y\rangle_G|\le q(x)/2$. If $q(y)\ge q(x)$, then $q(ax+by)\ge(a^2-|ab|+b^2)q(x)$ for all integers $a,b$. On pure vectors the $k=0,1$ tests can return zero, which is why we keep the pure children.

## When several cuts certify a degree reduction

Choose integral projections $P_1,\ldots,P_s$, each with two lower-field children of half the original dimension. Write $D_i$ for the list of projections and their complements. A certificate consists of rational weights $w_i\ge0$ summing to one with

$$
\sum_i w_iD_i^{\mathsf T}GD_i\preceq G.
\tag{1}
$$

**The minimum on the union of the $2s$ children equals $\mu(L)$.** If a minimum $x$ is pure in any split, the union already contains it. Otherwise every $D_ix$ is nonzero, so every output has energy at least $\mu(L)$. Equation (1) bounds their weighted mean by $\mu(L)$. Every positive-weight output therefore attains the minimum. The weights and matrix inequality can be verified with exact rational arithmetic. This certificate deals with all mixed cases at once.

For a single split with Gram matrix $\left(\begin{smallmatrix}A&C\\C^{\mathsf T}&B\end{smallmatrix}\right)$, equal weights give the simple test

$$
\begin{pmatrix}A&2C\\2C^{\mathsf T}&B\end{pmatrix}\succeq0.
$$

It says that $|\langle u,v\rangle_G|\le\|u\|_G\|v\|_G/2$ for all $u,v$ in the two real spans. Then $q(u+v)\ge(q(u)+q(v))/2$. A pure vector supplies a witness at every attainable threshold.

Two splits can succeed together even when both single-split tests fail. Take an orthogonal pair with energy $\|a\|^2+\|b\|^2$ over the lower ring. Split it first as $(a-b,0)+(b,b)$, then as $(0,a+b)+(a,-a)$. The four component energies have mean exactly $\|a\|^2+\|b\|^2$, by the parallelogram law. The first two alone fail the mean test at $a=0$, and the last two fail it at $b=0$.

The single-split certificate also succeeds on metrics that lack the original conductor isometry. For example take $R=\mathbb Z[\zeta_{2n}]$, $n\ge4$ a power of two, with normalized trace metric of weight $\alpha=4+\zeta+\zeta^{-1}$. In the even/odd split over $\eta=\zeta^2$, the two diagonal blocks are $4I$ and the off-diagonal block is multiplication by $1+\eta$ or its adjoint. Its operator norm is less than two. Hence the child coefficient lattices, each with metric $4I$, suffice. To see why the original symmetry test fails, put $\sigma\zeta=-\zeta$. An integral semilinear isometry of $R$ would imply $(\alpha)=(\sigma\alpha)$. Their sum is $8$, so this ideal would be supported above two. At $\pi=1-\zeta$ the valuation of $\alpha$ is exactly two since $v_\pi(1+\eta)=2<v_\pi(4)$. Its norm would therefore be four. In fact every embedding of $\alpha$ exceeds two. [Original conductor isometry test](CONDUCTOR_FOLD.md)

If certificates are constructed at every level, $s$ splits per node give at most $(2s)^{O(\log n)}$ nodes down to fixed degree. This yields a quasipolynomial bound for polynomial $s$ when the child ranks stay fixed and the construction and matrix bit costs at every node are quasipolynomial in the original input. A single efficiently constructed split at every node gives a binary tree with $O(n)$ nodes. These counts charge the tree once the splits and certificates have been constructed.

## A native prime with a failed symmetry test

Take $I=(p,\zeta-\omega)$ with coefficient squared norm, where $\omega$ has order $2n$ modulo the completely split prime $p$. Put $S=\mathbb Z[\eta]$, $J=(p,\eta-\omega^2)$, $m=n/2$. Every lift $t\in S$ of $-\omega\bmod J$ gives an integral direct sum

$$
 I=J\oplus(t+\zeta)S,\qquad
 a+\zeta b=(a-tb)+(t+\zeta)b.
$$

Indeed evaluating at the prescribed root puts $a-tb$ in $J$. Conversely both summands evaluate to zero. The coefficient of $\zeta$ determines $b$, proving directness. In particular the associated sign flip is defined on the actual ideal. The natural conductor isometry test fails here since $I\bar I$ is moved by $\sigma$ for $n\ge4$.

At $n=64,\ p=67073,\ \omega=1266$, two nearest-plane roundings in the degree-32 child construct the lifts

$$
t_0=-\eta^6+\eta^{10}+\eta^{12}-\eta^{21},
\qquad t_1=-\eta^2-\eta^{12}-\eta^{21}.
$$

Starting at $\zeta-1266$, take the complementary projection of the first split and then of the second. The resulting vectors $\zeta+t_0,\zeta+t_1$ have squared lengths $5,4$, down from $1{,}602{,}757$. The lifts use only the prime, root and two rotations of a reduced child basis. Exhaustion of smaller energies certifies that four is the exact minimum. This is a finite witness for repeated progress. [Split construction and integer replay](../code/experiments/artificial_symmetry_cuts.py) · [Independent shortest-shell replay](../code/experiments/native_cofactor.py)

### What repeated first-edge cuts can certify here

On this same input, every nonzero lower-field-linear endomorphism $A:I\to I$ satisfies

$$
\|A\|_{\rm Frob}^2/n\ge1
$$

in the physical coefficient chart, with strict inequality for any nontrivial projection. Consequently the fractional matrix $X=I_n/n$, of trace one, satisfies **all** the mixed comparison halfspaces above. No convex mean (1) of proper first-edge projections can certify that the children contain a minimum on this input.

To prove this, decompose $A=M_a+M_b\sigma$ over $F=\mathbb Q(\eta)$, where $M_c$ denotes multiplication by $c\in K=\mathbb Q(\zeta)$. This decomposition follows by evaluating at $1,\zeta$. Conjugation by $M_\zeta$ changes the sign of the second term and preserves $I$. Therefore $2a\in R$ and $2b\in I(\sigma I)^{-1}$. The two terms are orthogonal in the Frobenius inner product by the same isometric conjugation. Also $\|M_a\|_{\rm Frob}^2=nq(a)$ since each column is a signed rotation of $a$.

Every nonzero integral $r\in I(\sigma I)^{-1}$ belongs to $I$, because the primes $I,\sigma I$ are distinct. It has $q(r)\ge4$. A nonintegral $r$ belongs to $(\sigma I)^{-1}$, carried isometrically to the coefficient dual $I^*=(\bar I)^{-1}$ by $\sigma$ and conjugation. The exact native dual replay gives least nonintegral squared length $249571/67073>3$. If both $a,b$ are nonzero, this proves $4(q(a)+q(b))>1+3$. For a pure multiplication $a\in R$; for a pure semilinear map $b\in I(\sigma I)^{-1}$. In either case the required inequality follows, and these pure maps are invertible over the field when nonzero. [Exact dual computation](../code/experiments/native_cofactor.py)

Thus the comparison cuts can expose a minimum even on an instance where their convex relaxation retains a fractional point at every positive energy scale. An ellipsoid-style total bound needs a way to exploit integrality or a different source of cuts and a quantitative bound on the remaining search. The Lean check verifies the scalar energy inequalities and extraction from one split or a positively weighted family of paired projections. The arithmetic construction, general certificate (1), and trace obstruction are proved above. [Lean proof](../formalization/ArtificialSymmetryCut.lean)

### What a lower-field map reveals about a native shortest vector

Let $t\ge2$ divide $n$, let $F=\mathbb Q(\zeta^t)$, and put $m=n/t$. Write $J$ for multiplication by $\zeta$, $\mu=\mu(I)$, and $\delta=\min\{q(y):y\in I^*\setminus R\}$. Consider an $F$-linear map $A:K\to K$ with $A(I)\subset I$. All norms here are in the original coefficient metric.

First suppose $A(R)\subset R$. Form the $t$ integer words
$$
                    u_j=J^{-j}A(\zeta^j),\qquad 0\le j<t .
$$
The induced additive endomorphism of $R/I=\mathbb F_p$ is multiplication by one scalar. Thus every $u_j$ has the same residue at $\omega$. The other $n-t$ normalized columns repeat these words by $F$-linearity. For multiplication $M_v$ by $v\in K$, the centered squared distance is
$$
 V(A)=\min_{v\in K}\frac{\|A-M_v\|_{\rm Frob}^2}{n}
     =\frac1{t^2}\sum_{i<j}q(u_i-u_j).
$$
Indeed the minimizing $v$ is the arithmetic mean of the $u_j$. If $A$ is not multiplication, at least $t-1$ unordered pairs differ. **Their shortest nonzero difference is an original lattice word of energy at most $t^2 V(A)/(t-1)$.** It costs $O(t^2)$ word comparisons to find it. This bound is exact as an optimization problem. For any shortest $f\in I$, prescribe one normalized column to be $f$ and the other $t-1$ to be zero. The resulting $F$-linear map takes all of $R$ to $I$ and has $V(A)=(t-1)\mu/t^2$. Thus optimizing the centered distance over integral nonscalar maps already recovers native exact SVP, even if a large common multiplier is allowed.

For the degree-64 lifts above, take the complementary projection onto $(t_i+\zeta)S$. Its two normalized columns are zero and $\zeta^{-1}(t_i+\zeta)$. Their difference has squared length five for the first lift and four for the second. Once the second split has been constructed, its columns alone give the minimum. [Exact replay](../code/experiments/artificial_symmetry_cuts.py)

Now suppose $A(R)\not\subset R$. Every row belongs to $I^*$, since $A(I)\subset R$. In fact at least $2m$ rows are fractional. To see this, let $h^{\mathsf T}=(1,\omega,\ldots,\omega^{n-1})$ over $\mathbb F_p$. The matrix $pA$ is integral because $pR\subset I$, and its reduction kills $\ker h^{\mathsf T}$. Hence $pA\bmod p=b h^{\mathsf T}$ for a nonzero column $b$. Its image is in $\ker h^{\mathsf T}$ because $A(pR)\subset I$. Commuting with $J^t$ gives $J^t b=\omega^t b$. Each occupied class of indices $j\bmod t$ has $m$ nonzero entries and contributes $m\omega^j b_j$ to $h^{\mathsf T}b$. A single occupied class cannot give zero, as $p>n$. The occupied indices are exactly the fractional rows of $A$. Reading the shortest such row therefore supplies a fractional dual word of squared length at most $t\|A\|_{\rm Frob}^2/(2n)$.

In particular every nonzero proper-rank $F$-linear map preserving $I$ satisfies
$$
             \frac{\|A\|_{\rm Frob}^2}{n}\ \ge\
             \min\left\{\frac{2\delta}{t},\,\frac{(t-1)\mu}{t^2}\right\}.
$$
A nonzero field multiplication has full rank, so the integral case follows from $V(A)\le\|A\|_{\rm Frob}^2/n$. On almost every native prime in $[2^{n/4},2^{n/4+1})$ in the split progression, $\mu>n/64$ and $\delta>(\log n)/(8\pi^2)$. For a half-degree cut the lower bound grows as $\Omega(\log n)$. Even a family mixing arbitrary dyadic jumps $2\le t\le(\log n)/(8\pi^2)$ has normalized trace greater than one at every proper-rank map for large $n$. Taking traces therefore rules out the full-space mean certificate (1) for the whole family. The degree-64 projection sequence above illustrates how an actual integer vector can still improve. [Native primal and dual estimates](PROFILE_REALIZABILITY.md)

## An integer cut that removes the surviving point

Fix a native prime and an integer energy $1\le E<p$. Write $m=n/2$, $d=m-1$. A vector $f=\sum_i x_i\zeta^i\in I$ of squared length $E$ has an integral autocorrelation profile

$$
f\bar f=E+\sum_{j=1}^{d} c_j(\zeta^j+\zeta^{-j}).
$$

This profile is unchanged by every scalar root rotation of $f$. The coordinate $c_j$ equals $\langle x,J^j x\rangle$ and is linear in $X=xx^{\mathsf T}$. The half-turn pair at $j=m$ contributes zero. Expanding the other pairs, folding their indices and evaluating at $\omega$ gives

$$
\sum_j|c_j|\le \sum_{i<k}|x_ix_k|
\le (E^2-E)/2,\qquad E+\sum_j s_jc_j=0\bmod p,\qquad
s_j=\omega^j+\omega^{-j}\bmod p .
\tag{2}
$$

Here $\sum_i|x_i|\le E$ uses integer coefficients. The fractional matrix $X=E I_n/n$ has profile $c=0$ and fails (2) at every such energy.

**Separation procedure.** Write $[a]_p$ for the representative of $a$ in $[-(p-1)/2,(p-1)/2]$. At a rational trial profile $z\in\mathbb R^d$, round to the nearest integer vector $r$. In polynomial bit time one of the following happens.

1. If $\|z-r\|_1\ge1/4$, take the signs of the coordinate errors, accumulating terms until the sum of their absolute values first reaches $1/4$. This produces a signed coordinate sum $L$ whose value on every genuine profile is integral and whose value at $z$ lies at distance at least $1/4$ from the integers. The last term adds at most $1/2$. Its normal has Euclidean norm at most $\sqrt d$.
2. If $\|z-r\|_1<1/4$ and $e=E+\sum_js_jr_j\ne0\bmod p$, compute $t$ with $te=(p-1)/2\bmod p$. Use the affine functional

   $$
   L(c)=\frac{[t]_p E+\sum_j[t s_j]_p c_j}{p}.
   $$

   Its value is integral at every genuine profile. At $r$ the fractional part is $(p-1)/(2p)$. Moving to $z$ changes the value by less than $1/8$. Thus its distance to the integers at $z$ exceeds $5/24$, and the normal has norm at most $\sqrt d/2$.
3. Otherwise $r$ satisfies the congruence and lies within $\ell_1$ distance $1/4$ of $z$. It is an explicit candidate profile. Positivity, the energy bounds and realization as $f\bar f$ for $f\in I$ still matter.

In the first two cases, put $k=\lfloor L(z)\rfloor$. Keep the two branches $L(c)\le k$ and $L(c)\ge k+1$. Together they retain all genuine profiles. The distance from the trial to **either** branch is at least $1/(4\sqrt d)$, uniformly in $p$. For a Euclidean search ball centered at the trial, moving each child center perpendicularly to its bounding hyperplane reduces its squared enclosing radius by at least $1/(16d)$, by Pythagoras. This is a per-child progress bound. Both children can survive.

The same split gives a single halfspace after introducing $Y=cc^{\mathsf T}$. Expand $(L(c)-k)(L(c)-k-1)\ge0$ and replace the quadratic entries by $Y_{ij}$. This inequality holds at every integral profile and is strictly violated at $(z,zz^{\mathsf T})$. If $L(c)=\lambda+v^{\mathsf T}c$ and $\theta=L(z)-k$, a general lifted trial $(z,Y)$ passes precisely when $v^{\mathsf T}(Y-zz^{\mathsf T})v\ge\theta(1-\theta)$. This identifies the extra variance a fractional trial can use to survive. [Formal consecutive-integer and variance inequalities](../formalization/ArtificialSymmetryCut.lean)

**Certificate for the degree-64 example.** Form $A=\{0\}\cup\{\pm s_j:1\le j\le31\}$ in $\mathbb F_{67073}$. At $E=1,2,3$, the bound in (2) is at most three, so any valid profile would imply $-E\in A+A+A$. The exact replay finds $|A|=63$, $|A+A|=1957$, and $(A+A)\cap(-E-A)=\varnothing$ for each of the three targets. Together with the artificial split's length-four witness this certifies optimality directly from the prime congruence. This lower bound uses a pair-sum table and three lookup passes. It requires no list of original lattice vectors.

At a growing energy $E$, the direct sumset certificate has word length up to $E(E-1)/2$. The two-sided separation procedure also leaves the total number of surviving branches and the cost of realizing a candidate profile open. Thus the integer cut fixes the specific fractional-point obstruction while the unrestricted runtime remains unresolved. [Exact replay](../code/experiments/artificial_symmetry_cuts.py)

### Constructing the cut for general input lattices

The separation step works for any nonempty affine lattice $w+\Lambda\subseteq\mathbb Z^d$ supplied by integer generators, including lower-dimensional ones. In case 2 above, Smith reduction finds a row $u$ for which $g=u(r-w)$ violates the corresponding cyclic condition. If the invariant factor is $s>0$, the order of $g\bmod s$ is $h=s/\gcd(g,s)\ge2$. Solve for $k$ with $kg/s=\lfloor h/2\rfloor/h\bmod1$. Center each coefficient of $ku/s$ modulo one to obtain a row $a$ with $|a_j|\le1/2$. Then $a(c-w)$ is integral for every $c\in w+\Lambda$ and has distance at least $1/3$ from the integers at $r$. If the failing Smith row calls for equality and $g\ne0$, centering $u/(2|g|)$ gives distance $1/2$ instead. The same perturbation proof and per-child radius bound apply. No prime factorization is required.

For example, start with the actual lattice basis and the input Gram and scalar-action matrices $G,J$ in integer dimension $D$. An orbit of a vector has the invariant matrix profile

$$
C(x)=\sum_{k=0}^{n-1}J^kxx^{\mathsf T}(J^k)^{\mathsf T},
\qquad \operatorname{tr}(GC(x))=nq(x).
$$

Use the upper triangular entries as integer coordinates. The exact integer span of the profiles is generated by $C(e_i)$ and $C(e_i+e_j)-C(e_i)-C(e_j)$ for $i<j$, by quadratic expansion in this basis. Intersect the span with the shell equation $\operatorname{tr}(GC)=nE$ using integer linear algebra, clearing denominators when needed. The intersection is empty or gives the required $w+\Lambda$. There are polynomially many generators, and computing $J^k$ for $k<n$ uses polynomial bit lengths in the original input. A description as a free ring module is unnecessary. This implements the separation step for arbitrary invariant metrics. Membership in the generated affine lattice is a necessary condition for realization by a vector on the shell.

On a growing native prime family, even the exact integer profile lattice and comparisons across several conductor levels leave superexponentially many positive profiles at the true minimum. A separate factorization algorithm recovers vectors from specified ordinary autocorrelations. [Integral profiles surviving repeated cuts](PROFILE_REALIZABILITY.md)

Counting nonzero integral child vectors gives a polynomial-time exact tower on a growing family with asymmetric metrics. A separate integer-profile test can cover a whole boundary region by half-degree children. [Integral child certificate](INTEGRAL_ROW_FOLD.md) · [Common profile faces](INTEGRAL_PROFILE_FACES.md)
