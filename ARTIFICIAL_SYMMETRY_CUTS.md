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

Starting at $\zeta-1266$, take the complementary projection of the first split and then of the second. The resulting vectors $\zeta+t_0,\zeta+t_1$ have squared lengths $5,4$, down from $1{,}602{,}757$. The lifts use only the prime, root and two rotations of a reduced child basis. Exhaustion of smaller energies certifies that four is the exact minimum. This is a finite witness for repeated progress. [Split construction and integer replay](experiments/artificial_symmetry_cuts.py) · [Independent shortest-shell replay](experiments/native_cofactor.py)

### What repeated first-edge cuts can certify here

On this same input, every nonzero lower-field-linear endomorphism $A:I\to I$ satisfies

$$
\|A\|_{\rm Frob}^2/n\ge1
$$

in the physical coefficient chart, with strict inequality for any nontrivial projection. Consequently the fractional matrix $X=I_n/n$, of trace one, satisfies **all** the mixed comparison halfspaces above. No convex mean (1) of proper first-edge projections can certify that the children contain a minimum on this input.

To prove this, decompose $A=M_a+M_b\sigma$ over $F=\mathbb Q(\eta)$, where $M_c$ denotes multiplication by $c\in K=\mathbb Q(\zeta)$. This decomposition follows by evaluating at $1,\zeta$. Conjugation by $M_\zeta$ changes the sign of the second term and preserves $I$. Therefore $2a\in R$ and $2b\in I(\sigma I)^{-1}$. The two terms are orthogonal in the Frobenius inner product by the same isometric conjugation. Also $\|M_a\|_{\rm Frob}^2=nq(a)$ since each column is a signed rotation of $a$.

Every nonzero integral $r\in I(\sigma I)^{-1}$ belongs to $I$, because the primes $I,\sigma I$ are distinct. It has $q(r)\ge4$. A nonintegral $r$ belongs to $(\sigma I)^{-1}$, carried isometrically to the coefficient dual $I^*=(\bar I)^{-1}$ by $\sigma$ and conjugation. The exact native dual replay gives least nonintegral squared length $249571/67073>3$. If both $a,b$ are nonzero, this proves $4(q(a)+q(b))>1+3$. For a pure multiplication $a\in R$; for a pure semilinear map $b\in I(\sigma I)^{-1}$. In either case the required inequality follows, and these pure maps are invertible over the field when nonzero. [Exact dual computation](experiments/native_cofactor.py)

Thus the comparison cuts can expose a minimum even on an instance where their convex relaxation retains a fractional point at every positive energy scale. An ellipsoid-style total bound needs a way to exploit integrality or a different source of cuts and a quantitative bound on the remaining search. The Lean check verifies the scalar energy inequalities and extraction from one split or a positively weighted family of paired projections. The arithmetic construction, general certificate (1), and trace obstruction are proved above. [Lean proof](lean/ArtificialSymmetryCut.lean)
