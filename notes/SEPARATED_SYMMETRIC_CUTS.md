# Two symmetric lattices with quantitative separation from the target subspace

Let $R=\mathbb Z[X]/(X^n+1)$ for a power of two $n\ge2$, and $K=\mathbb Q[X]/(X^n+1)$. Use the ordinary squared coefficient norm $q(x)=\sum_{a,j}x_{a,j}^2$. For matrices over $K$, the adjoint $*$ is conjugate transpose with $\bar X=X^{-1}$. Given an integer $Q\ge2$ and $s\ge1$ rows $\beta_i\in Q^{-1}R^{1\times r}$, define

$$
 L=\{x\in R^r:\ \beta_i x\in R\text{ for all }i\}.
$$

There is a deterministic construction of $B\in Q^{-1}R^{N\times r}$ and an odd positive integer $h$ with

$$
 B^*B=h^2I_r,\qquad h=O\!\left(n\sqrt{rs\lceil\log_2 Q\rceil}\right),
 \qquad N=O\!\left(r^2n^2s\lceil\log_2 Q\rceil\right).
$$

In real coefficient space let $W=\operatorname{im}_{\mathbb R}B$. Its integral points are exactly $BL$, and every $w\in R^N\setminus W$ has $\operatorname{dist}(w,W)\ge1/[4(h+1)]$. Two symmetric lattices of ring rank $r+N$ then have intersection $L\oplus hQ^2R^N$, with every minimum on the original axis. The second lattice is a rotated coefficient cube of spacing $1/h$. The numerical bound on $h$ uses the bit length of $Q$. The auxiliary rank grows with this bit length and the conductor degree.

## Constructing the check rows

Work first with one row $\beta$, reducing its coefficients modulo integers if desired. Set $b=\lceil\log_2 Q\rceil$ and include the mandatory multipliers $k_j=2^j$ for $0\le j<b$. Let $D$ be the least nonnegative residue of $-\sum_{j<b}4^j\bmod Q^2$. For each digit $d_j$ of the base-four expansion of $D$, append $d_j$ more copies of $2^j$. Since $D<Q^2\le4^b$, the list has at most $4b$ entries and $Q^2\mid\sum_i k_i^2$.

Round the coefficients of $k_i\beta$ to the nearest integers, giving rows $z_i\in R^{1\times r}$. At each coefficient position take the representative in $[0,Q)$ of $-\sum_i k_i z_i\bmod Q$. Add its $j$th binary digit to that position of the mandatory row paired with $2^j$. Put $t_i=k_i\beta-z_i$ after these corrections. All coefficients of $t_i$ have absolute value at most $3/2$, and $\sum_i k_i z_i\in QR^{1\times r}$. The Gram matrix of this list is integral by the identity

$$
\sum_i t_i^*t_i
=\Big(\sum_i k_i^2\Big)\beta^*\beta
-\beta^*\Big(\sum_i k_i z_i\Big)
-\Big(\sum_i k_i z_i\Big)^*\beta+\sum_i z_i^*z_i .
$$

For integral $x$, the rows detect the original check since $k=1$ occurs. They also detect failure at a fixed numerical distance. A nonintegral coefficient of $\beta x$ has distance at least $1/Q$ from $\mathbb Z$. While that distance is below $1/4$, doubling the coefficient doubles the distance. Thus some mandatory multiplier $2^j$ with $j<b$ produces a coefficient at distance at least $1/4$. Subtracting $z_jx$ preserves this distance.

## Integral completion and separation

Stack the lists for all $s$ checks. Their $m\le4sb$ rows have integral Hermitian Gram matrix $G$. Each coefficient of $G_{uv}$ has absolute value at most $M=9nm/4$ by negacyclic multiplication. Write $e_u$ for a coordinate row. Cancel each nonzero coefficient $g$ of $X^k$ in $G_{uv}$, $u<v$, by adding $|g|$ copies of $e_u-\operatorname{sgn}(g)X^ke_v$. This also cancels the conjugate entry. Nonconstant terms on a diagonal occur as $g(X^k+X^{-k})$ for $1\le k<n/2$, since the $X^{n/2}$ coefficient vanishes by conjugation. Cancel each such pair by adding $|g|$ copies of $(1-\operatorname{sgn}(g)X^k)e_u$.

The remaining diagonal integers $D_u$ are nonnegative and at most $(rn+1)M$. Cancelling an off-diagonal term adds one per copy to each of two diagonal entries, and cancelling a diagonal pair adds two to one entry. Choose the least odd positive $h$ with $h^2>\max_u D_u$. Add $h^2-D_u$ copies of $e_u$ for each $u$. The strict inequality supplies at least one identity row per coordinate. The resulting matrix $B$ satisfies $B^*B=h^2I_r$. The constant coefficient of the trace is $rh^2$, and each appended integral row contributes at least one. Thus $N\le m+rh^2$, proving the stated size bounds. All rows are generated explicitly in polynomial bit time.

For real $x$ with $Bx\in R^N$, the identity rows force $x\in R^r$ and the mandatory checks force $x\in L$. Conversely $BL\subset R^N$. For $w\in R^N$, choose $x$ with $\|w-Bx\|=\delta=\operatorname{dist}(w,W)$. Let $x_0\in R^r$ be read from the identity coordinates of $w$. Then $\|x-x_0\|\le\delta$, so $\|w-Bx_0\|\le(h+1)\delta$. If $(h+1)\delta<1/4$, every mandatory output coefficient is within $1/4$ of an integer. The doubling argument gives $x_0\in L$. Now $w-Bx_0$ is integral and has length below one, proving $w=Bx_0\in W$.

## The two-chart theorem

Write $F=B/h$ and $P_W=FF^*$. Since $F^*F=I$, the operator

$$
 U=\begin{pmatrix}0&F^*\\ F&I-P_W\end{pmatrix}
$$

is a rational $K$-linear self-adjoint isometry with $U^2=I$. Set $C=hQ^2$ and take

$$
 E_1=R^r\oplus CR^N,\qquad E_2=h^{-1}UR^{r+N}.
$$

The first lattice is rectangular with rational coordinate scales. The second is a similarity image of the standard cube. Both have the coefficientwise integral Galois isometries along the full conductor tower, transported by $U$ in the second chart. The denominators of $U$ divide $h^2Q^2$, so both chart descriptions have polynomial bit length.

Membership in $E_2$ means $hU(x,y)\in R^{r+N}$. On the axis this is $Bx\in R^N$, equivalent even for real $x$ to $x\in L$. For $z\in R^N$ the blocks of $hU(0,Cz)$ are $CB^*z$ and $hCz-(C/h)BB^*z$. Both are integral since $QB$ is integral and $C/h=Q^2$. Subtracting this transverse contribution gives

$$
 E_1\cap E_2=L\oplus CR^N .
$$

The vector $Qe_1$ belongs to $L$ and has energy $Q^2<C^2$. Consequently every shortest vector of the intersection has auxiliary part zero and projects to a shortest vector of $L$.

There is a global separation in physical coordinates as well. For $(x,y)\in E_2$, write $(u,v)=hU(x,y)\in R^r\oplus R^N$. Orthogonal decomposition gives

$$
 h^2\|y\|^2=\|u\|^2+\|(I-P_W)v\|^2.
$$

If $y\ne0$, then either $u$ is nonzero and integral or $v\notin W$. Hence $\|y\|\ge1/[4h(h+1)]$, independently of the length of the point.

## Finite checks for arbitrary input modules

For an original integral invariant metric at fixed ring rank, first apply the deterministic coefficient reduction. It produces a full submodule $L\subset R^r$ in the standard coefficient metric. Its decoder sends every shortest image vector to an original shortest vector by the proved energy gap. [Coefficient reduction and decoding](COEFFICIENT_REDUCTION.md)

No free $R$-basis of $L$ is required. Put $Q=[R^r:L]$. If $Q=1$, a signed coordinate unit is already shortest. Otherwise use the inverse transpose of an integer basis matrix of $L$ to obtain a basis of the Euclidean dual $L^*$. For each dual basis vector $v$ take the row $\beta=(\bar v_1,\ldots,\bar v_r)$, so $Q\beta$ is integral. The coefficients of $\beta x$ are the pairings with the scalar rotations of $v$, up to order and signs. They are integral for $x\in L$ by scalar stability. Conversely, integrality of the constant coefficients over the entire dual basis implies $x\in L$. This direct construction uses $s=rn$ and polynomial bit time. At fixed $r$ the finite-dual generator algorithm can reduce to $s=r$ by local generation and CRT, with HNF verification. [Encoding with $r$ checks](DYADIC_GRAPH_LIFT.md#encode-the-module-with-r-checks)

The finite replay verifies the Gram identity, the congruences, the dilation and exact projected distances for an odd composite modulus at rank two, two dyadic checks, and a 97-bit modulus. The theorem supplies a separated intersection and its shortest-vector decoder. Its runtime bound covers the construction of the charts. [Exact separation replay](../code/experiments/separated_symmetric_embedding.py)

## A one-sided cut with an exact price

Fix positive integer squared energy $E$ and put $T=h^2E$. Let $M$ be the ordinary dimension of the output cube. Consider

$$
S_T=\{w\in\mathbb Z^M:\|w\|^2=T\},\qquad K_E=W\cap\operatorname{conv}(S_T).
$$

Every original word $x$ of energy $E$ gives $Bx\in K_E$. One can maximize any given rational linear functional on $K_E$ in time polynomial in $M,T$ and the bit heights. Use a layered graph with states $(j,t)$ recording the number of coordinates and the squared energy spent. An arc labeled by an integer $a$ goes to $(j+1,t+a^2)$ when $t+a^2\le T$. Paths from $(0,0)$ to $(M,T)$ describe the integer words of that energy. By path decomposition, unit flows project to exactly their convex hull. Coordinate $j$ is the sum of its layer's arc labels weighted by their flows. Impose the rational linear equations $w=Bx$ on the projected coordinates and optimize by linear programming. There are $O(M(1+T)^{3/2})$ arcs. The dependence on $T$ is numerical. On the split-prime family $E=O(n)$ and $\log Q=O(n)$, so each such linear optimization costs polynomial time.

An upper bound gives a halfspace containing the whole original shell. For an integral functional on original words one may round the bound down. Previously certified cuts can be retained as linear inequalities in subsequent programs. Pricing on the whole cubic shell by dynamic programming also gives a valid upper bound and a word attaining that cube price.

A true vector gives a point of $K_E$ of squared norm $T$. If the original shell is empty, **every** $z\in K_E$ satisfies $\|z\|^2\le T-\delta^2$ for $\delta=1/[4(h+1)]$. Write $z=\mathbb E w$ for a distribution on $S_T$. All outcomes are off $W$ in the empty-shell case. Thus

$$
T-\|z\|^2=\mathbb E\|w-z\|^2\ge\mathbb E\operatorname{dist}(w,W)^2\ge\delta^2 .
$$

A feasible flow with $\|z\|^2>T-\delta^2$ already suffices to recover a witness. Decompose the flow into paths, removing at least one positive arc on every extraction. If all their words were off $W$, the same variance bound would give $\|z\|^2\le T-\delta^2$. Test the path words for membership in $W$ by exact rational arithmetic and read a successful word's identity coordinates. At squared radius $T$ the variance is zero and the point itself is an on-subspace integer word. The flow program pays for linear optimization and for this extraction. Finding a point near the outer radius, or certifying that the entire radius is smaller, requires a further argument. The center can remain feasible on empty original shells.

### A cut before the solution is known

For $L=(2+i)\mathbb Z[i]$, take one identity row and fifteen copies of $(2-i)/5$. Then $B^*B=4$ and the rows encode $L$ exactly. At original squared energy five the cubic shell has squared energy twenty. Use the numerator $z=2-i$ of the check as a direction. The integer price $\langle5Bz,w\rangle$ on the whole cubic shell is at most $85$. For an on-subspace word $w=Bx$ this gives $20\langle z,x\rangle\le85$, hence $\langle z,x\rangle\le4$ by integrality.

The four unit rotations give $|2a-b|\le4$ and $|a+2b|\le4$ for $x=a+bi$. They remove four of the eight Gaussian integer words of squared norm five and preserve all four satisfying the original congruence. The first cube alone accepts all eight. Pricing in direction $2+i$ attains $100$ and returns a word in the subspace. This example uses a selected direction. The general construction leaves open how to select directions with a total progress guarantee. [Exact directional-price replay](../code/experiments/symmetric_shell_pricing.py)

## Choosing the next trial from the surviving integer words

One simple repeated-cut algorithm needs only the input and the trial energy. In the original coefficient space choose any integer word $z$ of squared norm $E$ satisfying all cuts obtained so far. If it passes the original membership checks, it is a witness. Otherwise price the cubic shell in direction $Bz$. Because $Bz$ has squared norm $T$ and is nonintegral, strict Cauchy–Schwarz gives

$$
\max_{w\in S_T}\langle Bz,w\rangle<T.
$$

Every original shell solution satisfies $\langle z,x\rangle\le \lfloor\max_{w\in S_T}\langle Bz,w\rangle/h^2\rfloor<E$. This cuts off the failed trial before knowing any solution. Reoptimize among the surviving words; an empty list of feasible integer words certifies an empty shell.

The next trial can be found without materializing its shell. With $k$ prior normals, dynamic programming over coefficient positions tracks spent energy and the $k$ integer inner products with the prefixes of these normals. Each partial inner product belongs to $[-E,E]$ by Cauchy–Schwarz. Backtracking returns an actual surviving integer word. A round costs $(2E+1)^k\operatorname{poly}(n,r,N,h,E,S)$ bit operations, where $S$ is input bit length. This charges all accumulated constraints. On $(2+i)\mathbb Z[i]$ the driver certifies the first four positive squared energies empty using respectively $4,4,0,4$ directional prices. At energy five one more price rejects the first trial, and the next trial is a checked shortest vector. No search direction or witness is supplied to this driver. [Adaptive replay](../code/experiments/symmetric_shell_pricing.py)

### How far coefficient cuts alone can go

For the dense split-prime inputs, even adaptive choices of directional prices have a limitation when all integer rounding uses the original coefficient grid. Fix $E=n/64$ and a prime from the family with $\mu(P)>E$ and all nonintegral words of $P^{-1}$ of squared norm at least one. The latter follows by conjugation from the native dual bound; both properties hold simultaneously for almost all primes in the indicated interval. Use the single check $\beta$ generating $P^{-1}/R$ with $Q=p$. Every initial row $t_i$ is nonintegral since its multiplier is a power of two and $p$ is odd. In rank one the constant coefficient of $B^*B$ is the sum of the squared row norms. Consequently $h^2\ge m$ for the $m$ initial rows and $N\le m+h^2\le2h^2$. Thus $T/M\ge1/128$. [Native dual bound](PROFILE_REALIZABILITY.md#how-many-integral-profiles-survive)

For dimension $d\ge8$ and positive integer $t$, the convex hull of the exact integer sphere of squared radius $t$ contains a Euclidean ball of radius at least $\sqrt t\min(1,t/d)/8$. To verify this, fix a unit direction $v$ and reserve its four smallest absolute coordinates. At least half its squared mass remains. If coordinates there of size at least $1/\sqrt t$ carry at least a quarter of the mass, use signed integers $\lfloor\sqrt t |v_i|\rfloor$ on those positions. Their inner product with $v$ is at least $\sqrt t/8$. Otherwise the smaller remaining coordinates have total absolute value at least $\sqrt t/4$. Put signs on the largest $\min(t,d-4)$ remaining positions. They give inner product at least $\min(1,t/d)\sqrt t/4$. Both constructions spend at most $t$. Represent the remaining energy by four squares on the reserved coordinates and align their signs with $v$. The support lower bound holds for every direction, proving the inclusion.

Apply this first in dimension $M$. Since $B/h$ is an isometry and $T/M\ge1/128$, the projected relaxation $\{x:Bx\in K_E\}$ contains a ball of radius $c\sqrt E$ for an absolute $c>0$. In particular it contains every original-grid integer point in that ball, whether or not the point satisfies the prime equation. Apply the same inclusion in dimension $n$ at energy $\lfloor c^2 E\rfloor$. For sufficiently large $n$ the convex hull of these interior integer points contains a ball of radius $c'\sqrt n$, for another absolute constant $c'>0$.

Every halfspace obtained by linear pricing on the relaxation, followed by rounding its bound for a normal integral on $\mathbb Z^n$, retains **all** these interior integer points. This remains true after any number of such inequalities are imposed in subsequent linear programs. Hence every resulting halfspace retains their convex hull. An inequality with nonzero normal $a$ must therefore have right side at least $c'\sqrt n\|a\|$. Draw a uniform signed word with $E$ nonzero unit coefficients. Conditional on its support, the signs are independent; the exponential-moment bound for signed sums gives
$$
\Pr[\langle a,x\rangle>c'\sqrt n\|a\|]\le\exp(-c'^2 n/2).
$$
All these words have energy $E$ and none belongs to $P$. A union bound shows that any sequence of these cuts eliminating every such word has length $\exp(\Omega(n))$. The bound is uniform in the directions, so adaptive selection does not alter it.

This establishes a limitation for directional pricing with coefficient-grid rounding, including the adaptive driver above. Rounding a coordinate of the **lifted integer word** $Bx$ uses a functional that can be fractional on the protected original-grid points. Branching on such a functional, or requiring a constraint on each path in a flow decomposition, falls outside the argument.

## Rounding a functional that sees the original prime

For the native check $\sum_{i<n}\omega^ix_i=0\bmod p$, a periodic cut can act on the original congruence at polynomial numerical precision. Take an integer budget $B\ge1$ and a power of two $M\ge8B$ less than $16B$. For $0\le j<\lceil\log_2 p\rceil$, let $v_{ji}$ be the nearest integer to $M[2^j\omega^i]_p/p$, using centered representatives modulo $p$. With $\operatorname{dist}_M(a,0)=\min_{k\in\mathbb Z}|a-kM|$, impose
$$
\operatorname{dist}_M(v_j\cdot x,0)\le B/2 .
$$
All original words through squared norm $B$ pass: $\|x\|_1\le B$ bounds the total error from rounding the coefficients. For a wrong prime residue the doubling argument gives a $j$ for which the unrounded sum is at least $M/4$ from a multiple of $M$. The rounded one is still at least $M/4-B/2>B/2$ away. Thus the full collection decides membership on the ball. An individual cut is a union of strips; it can exclude integral points retained by every coefficient halfspace in the preceding argument.

The solver starts with no strips. It finds an integer trial by dynamic programming on energy, nonvanishing and the selected residues, tests the actual congruence, and adds a failing strip if needed. With $k$ selected rows there are at most $2(B+1)M^k$ states per coefficient position. Every rejected trial adds a distinct row. Backtracking gives an actual word, and a completed empty table certifies infeasibility at the requested shell or through the budget. Starting only from the prime and its root, the replay gives squared minima seven, three and three at $(n,p,\omega)=(4,41,3),(8,17,3),(32,641,2)$. [Exact strip-selection replay](../code/experiments/rounded_syndrome_cuts.py)

On a dense negative instance at $B=n/64$, certification for the **whole nonzero ball** by these simultaneous strips has a lower bound on actual table size. The residue map using the selected rows must be injective on the binary words supported on the first $B$ positions. A collision would give a nonzero difference of squared norm at most $B$ passing every selected strip with zero residual. Thus at least $2^B$ distinct residue tuples are reachable at the $B$th coefficient; zero continuation preserves them at the final layer. This applies to the full reachable-state table on a completed negative ball decision. It leaves open other ways to combine strips and does not give the same lower bound for an isolated exact shell.

There is a separate bound for the individual exact shell $E=n/64$. Put $q=E/2$, a power of two, and partition the $(2q-1)$-subsets of the first $n-1$ positions by the selected residue tuple of their indicator word. On a completed negative decision, distinct sets in one class cannot intersect in $q-1$ positions. Their difference would have energy $2q=E$ and zero residual. For each $A$ in one class, form the multilinear polynomial over $\mathbb F_2$
$$
P_A(x)=\sum_{D\subseteq A,\ |D|=q-1}\prod_{i\in D} x_i .
$$
On the indicator of $A'$ this evaluates to $\binom{|A\cap A'|}{q-1}\bmod 2$. By the factorization of $(1+X)^j$ according to the binary digits of $j$ in characteristic two, the value is one exactly when $|A\cap A'|\equiv q-1\pmod q$. Within the class this occurs only for $A'=A$. Consequently these polynomials are linearly independent, and each class has at most $\binom{n-1}{q-1}$ members. Appending a common one in the last position gives actual words of energy exactly $E$. Their distinct reachable residue states number at least
$$
\frac{\binom{n-1}{2q-1}}{\binom{n-1}{q-1}}=\exp(\Omega(n)).
$$
Thus processing one shell at a time still leaves an exponential full table for this cut family. The count concerns distinct states in the explicit search; it leaves open an implicit joint test or a split that retains an original minimum in a smaller field.
