# An exact shortest-vector transfer to a single soft direction

Alexander Kolpakov

For an ordinary rational positive definite Gram matrix, exact shortest-vector search reduces in deterministic polynomial bit time to the same problem in one extra dimension with matrix $I-cvv^{\mathsf T}$, $c>0$ rational and $v$ an explicitly given primitive integer column. Thus a quasipolynomial solver polynomial in the binary input length for *all* such rank-one perturbations would solve unrestricted ordinary exact Euclidean SVP at the same cost. The direction in this reduction is an ordinary real line; it need not commute with a dyadic scalar action.

Sahraei and Gastpar give an exact arrangement algorithm for $D-VV^{\mathsf T}$ with $D$ positive diagonal and $V$ of rank $k$. For fixed $k$, their equation (30) costs $O(N^{k+1}(2\lceil\psi\rceil+2)^{k+1})$ arithmetic operations with $\psi=\sqrt{\min_i G_{ii}/\lambda_{\min}(G)}$. The bound depends on the numerical coordinate range. The projection construction below uses the lifting construction of Sloane, Vaishampayan and Costa and replaces its singular projection by a positive definite metric. [Sahraei–Gastpar, Theorems 3–4](https://arxiv.org/pdf/1512.06667#page=8) · [Sloane–Vaishampayan–Costa, A Note on Projecting the Cubic Lattice](https://arxiv.org/abs/1004.3072)

## An exact positive definite reduction

Clear input denominators first. Let $G$ be an integral positive definite $N$-by-$N$ Gram matrix, $B=\min_iG_{ii}$ an incumbent and $K=2(B+1)$. Put $H=\max(2,N,\max_{ij}|G_{ij}|)$, $R=H^{N+2}$ and $T=R^{5N+10}$. Let $C$ be the lower triangular Cholesky factor of $G^{-1}$, so $CC^{\mathsf T}=G^{-1}$. Since $\det G\ge1$ and $\lambda_{\max}(G)\le NH$, both $\|C\|$ and $\|C^{-1}\|$ are at most $R$. Every $z$ with $G[z]\le B$ has $\|z\|\le R^2$.

Form an integer matrix $M$ of size $N$ by $N+1$. Inside its lower triangle approximate $TC_{ij}$ by integers with absolute error at most one. Put ones on the first superdiagonal and zeros in the remaining positions. Then $\|M/T-[C,0]\|\le 2N/T$. Such integers are deterministic and computable from rational LDL and certified square-root approximations to error $1/(4T)$, followed by rounding. The last $N$ columns form a lower unitriangular matrix $U$, so $M$ maps $\mathbb Z^{N+1}$ onto $\mathbb Z^N$. Its signed maximal minors give a primitive column $v$ generating its integer kernel. The submatrix of its first $N$ columns has least singular value at least $T/(2R)$. In particular $\|v\|\ge(T/(2R))^N$.

The map has the integer section $X_z=(0,U^{-1}z)$. Its norm is bounded by $N(4TR)^{N-1}\|z\|$, by expanding the inverse of the unitriangular matrix as a finite geometric sum. (The strictly lower part has norm at most $4TR$ by the bound on $M$.) Therefore whenever $G[z]\le B$,
$$
 \frac{\|X_z\|}{\|v\|}\le
 \frac{N(4R)^{N-1}(2R)^N R^2}{T}\le R^{4N+3}/T .
$$
Here $4R\le R^2$. The one-power difference between the two bounds on $U^{-1}$ and $\|v\|$ permits an exact grade guarantee.

Let $P_v=vv^{\mathsf T}/\|v\|^2$ and give $\mathbb Z^{N+1}$ the rational Gram
$$
 G'=T^2(I-P_v)+\frac{K}{\|v\|^2}P_v .
$$
This is a positive multiple of an identity-minus-rank-one matrix. Each nonzero kernel word costs at least $K$. For every $X$ and $z=MX$, the squared cost of its perpendicular component is $T^2z^{\mathsf T}(MM^{\mathsf T})^{-1}z$, since $I-P_v=M^{\mathsf T}(MM^{\mathsf T})^{-1}M$. With $\delta=2NR/T$, the singular values of $C^{-1}M/T$ are between $1-\delta$ and $1+\delta$. The perpendicular cost is between $(1+\delta)^{-2}G[z]$ and $(1-\delta)^{-2}G[z]$.

Let $\mu$ be the unknown source minimum. A section lift of any shortest source word has total cost below $\mu+1/4$: use $\delta<1/[64(B+1)]$ and $K(R^{4N+3}/T)^2<1/16$. An image of source cost at least $\mu+1$ costs more than $\mu+3/4$, even before its parallel component. Consequently every target minimizer decodes by $M$ to a source minimizer. Rounding the target minimum for the unscaled $G'$ gives the source minimum as well. Different section lifts and different source minimizers can have different target costs.

All written integers have polynomial bit length: $\log T=O(N^2\log H)$, and maximal minors have $O(N\log(TRN))$ bits. Exact determinants and linear algebra suffice after rounding. If an oracle requires a supplied rational vector factor in place of a rational rank-one matrix, approximate $T/\|v\|$ from below by a rational $b$ such that $(T^2-b^2\|v\|^2)\|v\|^2\in[K,2K]$. The permitted interval for $b$ has width at least $K/(2T\|v\|^3)$, so rational bisection takes polynomial bit work. The same bounds, with parallel cost at most doubled, prove the claim for $T^2I-b^2vv^{\mathsf T}$.

A small rational control uses $G=\left(\begin{smallmatrix}5&-6\\-6&9\end{smallmatrix}\right)$, so $G[(a,b)]=(2a-3b)^2+a^2$ and its minimum two is achieved only at $\pm(1,1)$. At $T=30000$ take $M$ with rows $(30000,1,0),(20000,10000,1)$. Its primitive normal is $(1,-30000,299980000)$. Direct rational two-by-two determinant checks give $0.999G\preceq T^2(MM^{\mathsf T})^{-1}\preceq1.001G$. With $K=12$, the section $(0,1,-9999)$ costs less than $2.01$. Hence every target minimizer maps to a source minimum while all kernel vectors cost at least twelve.

## A full-Gram test that prices a complete ball

Let $G$ be any rational positive definite Gram on written integer coordinates. Choose a rational rank-$k$ predictor $W$ and a positive rational diagonal $D$ that pass the exact positive semidefinite test
$$
 (I-W)^{\mathsf T}D(I-W)\preceq G .
$$
No upper bound on $G$ by the predictor is needed. For a supplied squared cutoff $B$ let $S_i=\sqrt{B(WG^{-1}W^{\mathsf T})_{ii}}$ and $H_B=N+\sum_i\lceil S_i\rceil$. Every $x\in\mathbb Z^N$ through $B$ has $t=Wx\in\operatorname{im}W$ and $|t_i|\le S_i$ by duality. Cut this rational $k$-space by the half-integer hyperplanes in each interval $[-\lceil S_i\rceil,\lceil S_i\rceil]$, also including the interval boundaries. Enumerate the rounded coordinate vectors $a$ of points of every face in the resulting box, breaking ties toward the smaller integer. Halfplanes, coincidences and lower-dimensional faces can be handled by incremental splitting with exact rational linear feasibility. There are $H_B^{O(k)}$ faces in total, and polynomial work per face and insertion suffices. A feasibility test with strict constraints uses one common positive slack, maximized with an upper bound of one. A face interior gives one representative rounding; the chosen box is bounded in $\operatorname{im}W$.

For $e=x-a$, any nonzero coordinate satisfies $|e_i|\le 2|x_i-t_i|$. Thus $D[e]\le4B$. Enumerate the complete diagonal ball of these corrections, then test every sum $a+e$ under the written $G$, discarding duplicates. At $W=0$, $a=0$ and the sharper $D[e]\le B$ holds. A diagonal ball enumeration visits at most $(N+1)$ times its output count in partial nodes: completing an affordable prefix by zeros is always affordable. This gives the exact closed ball in
$$
 H_B^{O(k)}\,\#\{e\in\mathbb Z^N:D[e]\le4B\}\,
 \operatorname{poly}(N,\text{input bits})
$$
bit time for $k\ge1$, with the direct diagonal search at $k=0$. Choosing $B=\min_i G_{ii}$ gives the complete first shell. The bound is strict $\exp(O(\log^2 N))\operatorname{poly}(\text{bits})$ when $k=O(\log N)$, $H_B=N^{O(1)}$ and $B/\min_iD_{ii}=O(\log N)$: each correction then has $O(\log N)$ nonzero entries of size $O(\sqrt{\log N})$.

One input-only choice is $W=0$, with a rational lower bound on $\lambda_{\min}(G)$ for $D$. To try genuine predictors, enumerate up to $k$ columns of $G^{-1}$, take the rational orthogonal projector onto their span for $W$, and test positive dyadic multiples of $I$ for $D$. The largest passing dyadic scalar is computable by rational semidefinite tests and binary search in its exponent; for $k<N$ it lies between half of $\lambda_{\min}(G)$ and $\lambda_{\max}(G)$, so polynomially many exponent bits suffice. The $N^{O(k)}$ charge for this menu can be included. A prescribed rational spectral plane can be tested in the same manner. No success of this particular menu on all Grams follows from the arrangement theorem.

**Marked example with a non-axis winner.** Take any dyadic $n\ge4$, set $Y=\zeta_{2n}^{n/4}$, and use the unary power-basis Gram of the integral weight $h=A(5+3(Y+Y^{-1}))+1$, where $A\ge3$ is a multiple of three. Its Gram has content one. All eigenvalues of $G$ exceed $3A/4+1$ since $Y+Y^{-1}=\pm\sqrt2$. The axis incumbent is $5A+1$. The input-only diagonal lower certificate with $W=0$ therefore reduces the whole search through this incumbent to integer coefficient energy at most six; even a dyadic floor within a factor two leaves a fixed budget. The three-term word $1-Y+Y^2$ costs $3A+3$. Every vector through that latter cost has coefficient energy at most three by the sharper floor $(5-3\sqrt2)A+1$. Energy one costs $5A+1$. Energy two costs at least $4A+2$. Energy three has three distinct signed sites, with at most two pairwise contacts at relative displacement $Y^{\pm1}$: the underlying graph is a disjoint union of four-cycles. Its cost is therefore at least $3A+3$. Hence the exact minimum is $3A+3$, unbounded at fixed content. The relaxed Gram can differ by a fixed positive relative amount while the decoder remains exact. When the finite candidate set has been tested on $G$, accuracy of order $1/\mu$ is unnecessary.

## Exact rank and robust rank on a native dyadic Gram

For the native free unary power basis, $G$ is multiplication by the real field element $h$. If $h$ is nonscalar, let $t$ be the largest dyadic divisor of all nonzero indices appearing with nonzero coefficient in $h$. Put $Y=\zeta^t$ and write $h=h_0+Yh_1$ over $\mathbb Q(Y^2)$, with $h_1\ne0$. The $t$ lanes indexed modulo $t$ are orthogonal in the coefficient basis. Within each lane, the map taking the even input positions of multiplication by $h$ to the odd output positions is multiplication by $h_1$ on $\mathbb Q(Y^2)$. This is invertible. Combining all these disjoint cross-blocks yields a nonsingular $n/2$-by-$n/2$ minor unchanged by subtracting any real diagonal. Thus $\operatorname{rank}(G-D)\ge n/2$ for every diagonal $D$, including after signed permutations. This is sharp: for $h=3+\zeta^{n/4}+\zeta^{-n/4}$, the nonconstant part squares to two, giving $C^{\mathsf T}C=2I$ for the off-block $C$. Choosing diagonal entries four on one side and five on the other makes $D-G$ positive semidefinite of rank $n/2$.

For $h=3-\zeta-\zeta^{-1}$, the off-block singular values are $2|\cos((2j+1)\pi/n)|$ for $0\le j<n/2$. At least $n/4$ are at least $\sqrt2$. Any diagonal plus a correction of rank below $n/4$ therefore incurs operator-norm error at least $\sqrt2$ by restricting to this minor. The exact rank obstruction for this example persists after every change of free unary generator by a unit: the new weight $h u\bar u$ is integral and has the same geometric mean, strictly between two and three. Indeed for $a=(3+\sqrt5)/2$ its geometric mean is $a(1+a^{-n})^{2/n}$, and strict AM–GM gives the upper bound three. A rational integral scalar cannot have that geometric mean. These rank statements concern direct decomposition in a power basis; general integer basis changes and full-Gram verifications have distinct costs.

The [exceptional Fourier-mode search](../../FEW_EXCEPTIONAL_FOURIER_MODES.md) already provides positive algorithms on coefficient charts under explicit spectral budgets. The [Hermitian covariance bounds](COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md) address a different relaxation in which a positive field tensor must be factored by an actual lattice vector.
