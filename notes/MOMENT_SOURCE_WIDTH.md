# Physical moment degree in a free child

Fix a lattice of rank $n$ with positive definite physical metric, integral squared energy $E$, and squared minimum $\mu$. Consider the centered physical representatives in [the joint moment construction](ACTUAL_GLUE_MOMENTS.md). Even fixing the correct shared residue and every digit of the opposite child can leave a signed energy test with no positive direction at the true minimum. The obstruction below applies to *all* polynomials in the physical coordinates of the stated degree. Their coefficients may depend on the entire input, the shared residue and the fixed child.

## A cube in the same physical fiber

Write $U$ for the change of basis to the two pure child lattices. In one free child of rank $d$, the basis coordinates of a point are $a$, the auxiliary period matrix is $T=MI-J$, and $J$ is the signed cycle with $J^d=-I$. At fixed shared residue the allowed coordinates form a translate of $\mathbb Z^d$. An integer move therefore preserves the original residue, the lattice constraint and the other child. A point is its centered representative when $T^{-1}a\in[-1/2,1/2)^d$.

Suppose the period uses the sufficient safe choice $M\ge3$, $M-1>2r$, where $\|a\|_\infty\le r$ holds for every affordable point. The trace bound on the diagonal block of $U^{-1}G^{-1}U^{-t}$ supplies such an $r$ at the trial budget itself. For an affordable word $x$, choose each sign $\epsilon_i$ toward zero in $a_i$, with either choice at zero. The $2^d$ integral moves

$$
 a+\operatorname{diag}(\epsilon)b,\qquad b\in\{0,1\}^d,
$$

stay within coordinate magnitude $\max(r,1)$. In fact

$$
 T^{-1}=\frac{\sum_{j=0}^{d-1}M^{d-1-j}J^j}{M^d+1},
 \qquad
 \|T^{-1}\|_\infty=\frac{M^d-1}{(M-1)(M^d+1)}<\frac1{M-1}.
$$

Every moved point lies strictly inside the centered cell. These are distinct genuine source words, although most can exceed the budget. The cube requires the coordinate bound only at its anchor $x$. The same argument applies in the one-register affine lattice chart. For an affine translate use its actual free block coordinates, including the offset, in the bound for $r$.

## A pointwise bound for every polynomial

Set $D_{d,k}=2^{-d}\sum_{j=0}^{\min(k,d)}\binom dj$. A physical polynomial $P$ of degree at most $k$ restricts to a multilinear function of degree at most $k$ on the cube. Orthogonality of the Boolean characters and Cauchy–Schwarz give, at *every* cube vertex $v$,

$$
 |P(v)|^2\le D_{d,k}\sum_{y\text{ in the cube}}|P(y)|^2.
$$

If the source removes the origin, the squared mass at any other vertex is still at most $D_{d,k}/(1-D_{d,k})$ times the surviving cube mass when $D_{d,k}<1$.

Here is a uniform bound on low-energy points in a fiber. In the affine $d$-dimensional space of the free block, assume distinct lattice-translate points have distance at least $\sqrt{\mu_0}$. Let $R^2$ be the available squared radius after subtracting the squared norm of the perpendicular offset. For $R^2\ge\mu_0/2$, the number of points in that closed ball is at most

$$
 Q_d(R)=4(d+1)^2(2R^2/\mu_0)^{d/2}.
$$

Translate by the perpendicular foot and pad each point $y$ to $(y,\sqrt{R^2-\|y\|^2})/R$ on $S^d$. Distinct padded points have inner product at most $c^2=1-\mu_0/(2R^2)$. In any open cap of height threshold $c\ge0$, their tangent-plane projections have pairwise nonpositive inner product, so the cap contains at most $2d+2$ points. For the elementary obtuse bound, normalize the nonzero projections. Their Gram matrix has diagonal one and off-diagonal entries in $[-1,0]$. Its squared Frobenius norm is at most twice the trace since the sum of all its entries is nonnegative. Cauchy–Schwarz on the eigenvalues then bounds the number by twice the rank. A zero projection in this open cap excludes all other points. The cap has normalized area at least $(1-c^2)^{d/2}/[2(d+1)]$, by projection onto the tangent-coordinate ball and $\operatorname{vol}(B^{d+1})\le2\operatorname{vol}(B^d)$. Average over cap centers. For $R^2<\mu_0/2$, enlarging to $\mu_0/2$ gives the same bound with base one. Empty balls may be discarded.

## Failure at the true energy

In a homogeneous native lattice set $e=\mu$, $\mu_0=\mu$, and let $Q=4(d+1)^2[2(1+1/\mu)]^{d/2}$. The preceding bound applies to all points of energy at most $e+1$ in each slice fixing both the shared residue and the opposite block. Their differences belong to the original lattice. Define $D=D_{d,k}$. If $2QD\le1$, then on each slice the full signed guard is nonpositive for every such $P$,

$$
 \sum_y (1-(E(y)-e)^2)|P(y)|^2\le0 .
$$

Take a target $x$ at energy $e$. Of the total squared polynomial mass on its cube, at most $QD$ times that total is at points through $e+1$, including a possible punctured origin. All remaining cube mass contributes with negative sign in the actual domain and has absolute multiplier at least one. Hence $|P(x)|^2$ is at most $D/(1-QD)$ times the total absolute negative contribution of its slice. There are at most $Q$ targets. Summing proves the assertion. Overlapping anchor cubes are allowed. At a slice without targets every summand is nonpositive.

The same bound holds on any union selected by an arbitrary predicate of the shared residue and the opposite register. A homogeneous one-register chart uses $d=n$. On an affine descendant use an actual spacing lower bound $\mu_0$ for differences in the free block and the effective radius at $e+1$ in the displayed packing estimate. A guard on a centered cell further clipped *inside the varying free register* requires the cube-containment hypothesis to be checked afresh. An exact row test that admits a smaller period than the safe rule may likewise require another argument.

On dense native first shells with $\mu=\Omega(n)$ and $d=\Theta(n)$, $QD=2^{-d/2+o(d)}$ for $k=o(d)$. In particular polylogarithmic physical degree fails even on a slice containing a genuine shortest word. More generally any fixed $k/d<1/2$ with $H_2(k/d)<1/2$ by a fixed margin gives exponential decay. This conclusion concerns a detector using physical polynomials and the signed energy guard. Additional cuts on the free coordinates, other feature classes and optimization of the integral fibers can change the result.

## Tighter periods and an affine radius cut

There is also a consequence when a smaller period is certified by the exact row inequalities. At trial cap $B>0$, write $h_j$ for each varied free-coordinate row of $U'^{-1}$, in physical coordinates. Suppose $4B\|h_j\|_{G^{-1}}^2<1$. For $M\ge3$, take an anchor $x$ at which all $|h_jx|\le1/3$. Orient the unit basis moves against the signs of $h_jx$. The diagonal coefficient of $T^{-1}$ is less than $1/M$ and the off-diagonal absolute row sum is less than $1/[M(M-1)]$. The absolute coordinate after any subset of moves is therefore strictly smaller than

$$
 \max(1/3,1/M)+1/[M(M-1)]\le1/2.
$$

Thus the entire cube stays in the same slice even without the sufficient safe period. Apply the preceding pointwise argument if every target in that slice has these interior readings. If a signed test with $2QD\le1$ succeeds on a union of slices, at least one actual target $x$ must have $|h_jx|>1/3$ for a varied row. This yields a directly computable alternative. Try all $2d$ centers

$$
 c_{j,\pm}=\frac{\pm G^{-1}h_j^t}{3\|h_j\|_{G^{-1}}^2}.
$$

At the matching sign, expansion of the square gives $q(x-c_{j,\pm})\le B-1/(9\|h_j\|_{G^{-1}}^2)<5B/9$. The original congruences can be retained on this affine search. A nonzero existing search center translates all these expressions. On a fixed affine flat one can work in its own coordinates and include its perpendicular energy separately. The cap argument gives no promise that an interior target can be detected.

For a specified residue there is a separate constructive consequence of a small exact-row period. The coordinate duals of the child basis restricted to the free child are the rows of $T U'^{-1}$ on that subspace. Thus they all have dual norm at most $(M+1)/(2\sqrt B)$. Their pairings with every point of the affine child have a known fractional part at the specified residue. A signed pairing tree with these duals recovers every point through $B$ in $d^{O(1+M^2)}$ times polynomial bit cost, with harmless replacement of $d$ by $d+2$ at small rank. For completeness, at each center round all dual readings to the required translates of $\mathbb Z$ and test the unique reconstruction. If a target reading disagrees, its error in one of the two signed directions is at least $1/2$. With dual norm bound $T_0$, move the center in that direction by the metric dual divided by $2T_0^2$. The target's squared distance drops by at least $1/(4T_0^2)$. Trying the $2d$ moves to depth $\lfloor4BT_0^2\rfloor+1$ proves the bound. A known affine offset can be removed first. This gives an exact completion for a named physical fiber. In a one-register chart it applies directly to the given lattice translate.

## Exact homogeneous sources at every period

Suppose a homogeneous one-register chart satisfies the strict affordable-point containment test. The cube needed for the degree obstruction then exists at every admissible $M\ge2$, including periods smaller than the sufficient safe choice.

For an even period $M=2m$, choose independent spins $\epsilon_i\in\{-1/2,1/2\}$ and independent digits $b_i$ from the $m$ consecutive values $-(m-1)/2,\ldots,(m-1)/2$. Then

$$
 a=(mI-J)\epsilon+b
$$

is integral. This gives $M^d$ nonzero representatives. To verify the center bound, let $D=M^{d-1}/(M^d+1)$ be the diagonal entry of $T^{-1}$ and $A=(M^{d-1}-1)/[(M-1)(M^d+1)]$ the sum of the absolute off-diagonal entries in each row. Then

$$
 \|T^{-1}(mI-J)\|_\infty+(m-1)\|T^{-1}\|_\infty
 =1-mD+mA+(m-1)(D+A)=1-\frac1{M^d+1}.
$$

Hence $\|T^{-1}a\|_\infty<1/2$. For injectivity, take differences between two assignments. If $\Delta\epsilon_i=\pm1$, the bound $|m\Delta\epsilon_i-(J\Delta\epsilon)_i|\le m-1$ forces $(J\Delta\epsilon)_i=\Delta\epsilon_i$. This propagates around the negative cycle and contradicts $J^d=-I$. With identical spins, identical words have identical digits. A zero word would likewise force $\epsilon=J\epsilon$, since opposite signs at any site would require $|b_i|=(m+1)/2$. Counting the $M^d+1$ representatives shows that every nonzero word occurs. Keeping $b$ fixed exposes a full $d$-dimensional affine Boolean cube through any such word.

For an odd period $M\ge3$, all $M^d$ integral words $a$ in $[-(M-1)/2,(M-1)/2]^d$ are strictly centered by the exact inverse row norm. The one missing representative is $T(-\mathbf1/2)$, which is integral and lies at the included lower boundary. The strict row test excludes it from the affordable points. From any point of the integral box, each coordinate has at least one adjacent choice in the box; these choices give the required cube.

These exact descriptions concern homogeneous integral coordinates. A fixed nonzero shared residue generally produces a translate and the earlier fiber tests apply. At $M=2$ there is no $b$ digit. The energy of every nonzero representative is then a binary quadratic with computable coefficients. If flipping a subset of spins makes all pair couplings nonpositive, a minimum cut prices its exact minimum. Each nonpositive coupling is a nonnegative multiple of the indicator that its two signs differ, plus a constant. Sign propagation on the interaction graph detects the required flips. One may also enumerate a small set of exceptional spins and include their remaining linear fields as source or sink capacities.

## Even a named nonzero ternary product can retain low-degree uniformity

Let $n\ge4$ be dyadic, $Q=3^{n/2}$ and $k=\mathbb F_Q$. Take all $3^n$ balanced coordinate words $z\in\{-1,0,1\}^n$ in an integral basis of a native ideal of prime index $p\ne3$. Each gives its genuine physical word $x$. The lattice basis is invertible modulo three. Reduction at a primitive $2n$-th root $\eta$ and its inverse gives an $\mathbb F_3$-linear bijection $z\mapsto(u,v)=(x(\eta),x(\eta^{-1}))\in k^2$. Indeed the two Frobenius orbits are distinct and each has length $n/2$. The product $h=uv$ is an actual residue of $x\bar x$. Fix any $h\ne0$, including a label of a minimum if the chosen grid contains such a minimum with nonzero label. Its fiber has $Q-1$ points.

For every nontrivial additive character the normalized Fourier coefficient on this fiber has absolute value at most $\beta=2\sqrt Q/(Q-1)$. Write the character as $\psi(au+bv)$ using the absolute trace. Summing on $v=h/u$ gives $-1$ before normalization when exactly one of $a,b$ is nonzero. Otherwise the nontrivial sum is $\operatorname{Kl}(abh)$, of absolute value at most $2\sqrt Q$ by the elliptic-curve point-count identity and the Hasse bound. [Elliptic-curve connection](https://www.cecm.sfu.ca/~lisonek/C3.html) · [Exact native computation](../code/experiments/native_kloosterman_moments.py)

A physical polynomial $P$ of degree at most $j$ uses at most

$$
 A=\sum_{i=0}^{\min(j,n)}2^i\binom ni
$$

ternary Fourier characters on the full grid. Each coordinate monomial in $z$ depends on at most $j$ sites, and $x$ is linear in $z$. The Fourier support bound holds in the original ternary coordinates even after passing each resulting normal through the trace duality. In the fiber average of $|P|^2$, the diagonal of the character Gram matrix is one and every off-diagonal entry has magnitude at most $\beta$. Therefore

$$
 \mathbb E_h |P|^2\ge [1-\beta(A-1)]\,\mathbb E_{\rm grid}|P|^2 .
$$

Pointwise Cauchy–Schwarz on the Fourier expansion gives $|P(x)|^2\le A\,\mathbb E_{\rm grid}|P|^2$. Whenever the bracket is positive, the fraction of a nonzero polynomial's squared fiber mass at any particular word is thus at most

$$
 \frac{A}{(Q-1)[1-\beta(A-1)]}.
$$

At $e=\mu=\Omega(n)$ the spherical-cap bound above limits the number of physical words through $e+1$ to $2^{n/2+o(n)}$. For $j=o(n)$ one has $A=2^{o(n)}$, while $Q=3^{n/2}$. The fraction of squared fiber mass at those low words is exponentially small, uniformly in every nonzero $h$ and every polynomial of that degree. In particular, all other words contribute negatively to the signed energy guard with absolute multiplier at least one, and the guard has no positive direction. This applies even to input-dependent bases, polynomials and nonzero labels, on the full balanced-coordinate grid described here. It gives no bound for a further restricted grid or a different mark family.

### Energy-Gram rejection at an occupied grade

Suppose some word anywhere in the full balanced grid has energy $e$. Let $P(x)=p(E(x))$, where $p(e)=1$ and the *physical* degree of $P$ is at most $j$ (one can take $j=2\deg p$ for a quadratic energy). Pointwise Fourier leverage at that word gives $\mathbb E_{\rm grid}|P|^2\ge1/A$. Thus every nonzero product label $h$, even one containing no grade-$e$ word, satisfies

$$
 \sum_{uv=h}|p(E(x))|^2
 \ \ge\ (Q-1)\,[1-\beta(A-1)]/A.
$$

When the lower bound is at least $2n$, subtracting the required signed-rotation contribution $2n|p(e)|^2$ from such a fiber's energy Gram cannot produce a negative direction. Rescale any polynomial with $p(e)\ne0$ to get the displayed normalization. If $p(e)=0$, the subtracted term already vanishes. The conclusion extends to a union containing one such complete fiber, since all other summands are nonnegative. In particular it applies after selecting product labels compatible with $e\bmod 3$, provided the union contains an entire nonzero fiber.

For $j=o(n)$ the lower bound exceeds $2n$ for all sufficiently large dyadic $n$. An occupied grade therefore gives a limitation even on rejection of incorrect labels. The argument requires a witness somewhere in the grid and gives no such lower bound at an empty grade. Using $2n$ as a necessary multiplicity for a *correct* label separately requires that the grid retain the signed orbit whose contribution is subtracted. The exact low-degree rejections in the [degree-eight example](TERNARY_PRODUCT_FIBERS.md) do not ensure that the same test rejects labels on large inputs.
