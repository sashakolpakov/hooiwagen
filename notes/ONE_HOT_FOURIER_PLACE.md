# Exact SVP with one exceptional Fourier place

For source rank one, a later deterministic construction transfers **every grade on two tracks**, including all ties. Its specified row is nonzero on every nonzero transferred word. The winning line can be recovered classically when the quotient gap is large. An intrinsic small-degree structure on that line gives an exact solver, while the unrestricted line can carry the original metric up to scale. [Exact two-track transfer](EXACT_TWO_TRACK_METRIC.md) · [Recovering the line](FULL_DEGREE_WINNING_LINE.md) · [A classical algorithm using a lower-field direction](ONE_HOT_AUXILIARY_LINE.md)

Let $n\ge2$ be a power of two, $K=\mathbb Q(\zeta_{2n})$, $R=\mathbb Z[\zeta_{2n}]$, and fix a module rank $r$. Start with an arbitrary integral positive Gram, its isometry $J$ with $J^n=-1$, and an integer bound $B\ge1$ in binary. Fix a precision parameter $k\ge0$, charging the value $k$ in the running time.

**Reduction.** In unconditional classical expected polynomial bit time one can transfer the entire ball through $B$, by an explicit injection and one common squared scale, to the **free module in its standard coefficient basis** $R^{6r}$. Its Hermitian matrix at the native coefficient scale is
\[
             H=1+w a^*a,\qquad a\in R^{1\times6r},\qquad w\in K^+ \text{ totally positive}.
\]
At every place $6r-1$ eigenvalues are identically one. Except at the single chosen pair $\zeta\mapsto e^{\pm\pi i/n}$, even the remaining eigenvalue lies in $[1,1+2^{-k}]$. On the underlying real space at most **two** eigenvalues exceed $1+2^{-k}$. The coefficient chart, exceptional frequency, row $a$ and weight $w$ are supplied. The exceptional eigenvalue is charged by its written bit length. A common integer rescaling makes the target Gram integral. Choosing $B$ as the least squared length of a supplied basis vector gives a reduction for exact SVP with its whole first shell. Conversely these are fixed-rank marked inputs. A uniform quasipolynomial algorithm on this restricted family would therefore settle the original exact-SVP question.

For exact shortest-vector search alone there is also a deterministic polynomial-bit construction on $2r$ tracks. In particular, the arbitrary rank-one problem already reduces to an explicitly given rank-two metric with just one exceptional Fourier plane. Two real dimensions are the smallest possible nonempty exceptional eigenspace here. Indeed the native scalar $J^{n/2}$ squares to minus the identity and commutes with $H$, so each real eigenspace is a complex vector space. The final section gives the two-track construction and distinguishes it from the exact-grade version.

On the supplied chart the repository's spectral enumeration is already quasipolynomial when the logarithm of the exceptional height is $O(\log^2 n)$ and the remaining eigenvalues stay in a fixed bulk interval. Some polynomial-bit source ideals force a height of at least $\exp(cn)$ in any linear reduction of this type. The distinction is between the height needed to represent general inputs and the height the current solver can afford. [Positive theorem](FOURIER_EXCESS_BUDGET.md)

## Keeping every grade

Use the saturated coefficient embedding to compute $f:L\to R^{s}$, with $s=6r$, $f(L)=V\cap R^s$ for an explicit $K$-plane $V$, and $\|f(x)\|_0^2=cq_L(x)$ for an integer $c$. Write $T=cB$ and compute an integral matrix $F$ whose kernel is $V$. Set $C=\lceil\sqrt T\rceil$, $U=\max(1,C\max_j\sum_i\|F_{ji}\|_1)$ and $b=2U+1$. Here $\|F_{ji}\|_1$ is the sum of absolute coefficients. Set $a=\sum_{j=0}^{h-1}b^j F_j$ for the $h$ rows. For $\|y\|_0^2\le T$, every power-basis coefficient of $F_jy$ lies in $[-U,U]$. Reduction modulo $b$ and successive division prove $ay=0$ if and only if $Fy=0$ throughout the ball. This uses the earlier exact packing calculation before reduction modulo a prime. [Saturated embedding](SATURATED_COEFFICIENT_EMBEDDING.md) · [Single-check grading](EXACT_GRADE_ONE_CHECK.md)

Write $A=\max(1,\sum_i\|a_i\|_1)$ and $W=\max(1,nCA)$. At every embedding $|\sigma(ay)|\le W$ in the coefficient ball. For nonzero $z=ay$, its absolute field norm is a positive integer. Thus $|\sigma_0 z|^2\ge W^{-(n-2)}$ at the selected pair. Choose $w$ so that $\sigma_0w\ge n(T+1)W^{n-2}$ and $0<\sigma w\le2^{-k}/A^2$ at every other place. The metric is
\[
    q_H(y)=\|y\|_0^2+\operatorname{av}_\sigma (\sigma w)|\sigma(ay)|^2 .
\]
It dominates coefficient energy. Within the coefficient ball, a nonzero residual contributes at least $2(T+1)$ from the exceptional pair alone. Conversely the penalty is exactly zero on $V$. This proves the claim for every grade, including ties and empty grades. The sole nonzero eigenvalue of the update at each complex embedding is $(\sigma w)\sum_i|\sigma a_i|^2$, as required.

## An exact rational construction of the weight

For $n\ge4$ put
\[
                  t=\frac{2+\zeta+\zeta^{-1}}{4-16/n^2}.
\]
Every conjugate is positive. At the first place $2+2\cos(\pi/n)\ge4-\pi^2/n^2>4-10/n^2$, so $t_0\ge1+1/n^2$. At every other conjugate pair the numerator is at most $4-4\sin^2(3\pi/(2n))\le4-36/n^2$, using $\sin u\ge2u/\pi$ on $[0,\pi/2]$. Thus $t_\sigma\le1-1/n^2$. Take $d$ an integer satisfying
\[
         2^d\ge \max\{n(T+1)W^{n-2},\ 2^k A^2\},\qquad w=t^{n^2d}.
\]
Bernoulli's inequality gives $(1+1/n^2)^{n^2}\ge2$ and $(1-1/n^2)^{n^2}\le e^{-1}<1/2$. For $n=2$ there is just the chosen pair, so an integer $w\ge2(T+1)$ suffices. All exponents and resulting coefficient bit lengths are polynomial in the input length and $k$. Clearing a common denominator in the ordinary Gram multiplies every grade by the same explicit integer. The normalized spectrum is understood after dividing by this known scale. The only randomized preprocessing is the four-square construction in the saturated embedding.

This family has one high eigenvalue at a conjugate pair. The scalar acoustic family has two low real modes. The direction specified by the row $a$ in the present construction can encode the entire original problem. The reduction does not give a quasipolynomial optimizer for an unbounded exceptional eigenvalue.

## Classical check

The replay constructs the rational Gram of the penalty by coefficient multiplication and independently evaluates every vector in the ambient coefficient ball. Three supplied planes in degrees 2, 4 and 8 gave respectively 9 of 23,793, 25 of 47,921 and 17 of 187,409 surviving vectors. The complete sets and exact grades agreed with independent source enumeration. The degree-eight example packs two equations and leaves a relative spectral perturbation below $2^{-40}$ away from one conjugate pair. Its rational weight denominator has 14,003 bits. The tests begin at the supplied-plane stage. Separate arithmetic checks cover the general four-square embedding. [Replay](../code/experiments/one_hot_fourier_place.py) · [Positive height range for a few exceptional places](FEW_EXCEPTIONAL_FOURIER_MODES.md)

## A rank-two example with dense shortest vectors

Let $P,Q$ be the length-$n$ Rudin--Shapiro pair from $P_0=Q_0=1$ and $(P_{j+1},Q_{j+1})=(P_j+X^{2^j}Q_j,P_j-X^{2^j}Q_j)$. Their coefficients are all $\pm1$ and $P\bar P+Q\bar Q=2n$. Take the single row $a=(P,Q)$ on the free module $R^2$. Apply the weight construction directly with $T=n$. Every word through that cap must be in the exact kernel. [Earlier use of the same pair](BALANCED_FOREIGN_MIDPOINT_READOUT.md)

Put $\pi=1-\zeta$. Modulo two, both polynomials equal $1+X+\cdots+X^{n-1}=(1+X)^{n-1}$. As $(2)=(\pi)^n$, each has exact $\pi$-valuation $n-1$. Any common odd prime ideal would also divide the two preceding polynomials, by adding and subtracting the recurrences. This is impossible at the initial pair. Thus $(P,Q)=(\pi)^{n-1}$ as an ideal, and
\[
             \ker_R a=(Q,-P)(P,Q)^{-1}=(Q,-P)(\pi/2)R.
\]
The ideal $\pi R$ consists of coefficient words with even sum, by reduction modulo $\pi$. For $z\in(\pi/2)R$ the squared coefficient norm of $(Qz,-Pz)$ is $2n\|z\|_0^2$. The shortest $z$ are exactly $(\pm e_i\pm e_j)/2$, $i<j$. The physical minimum is **$n$**, attained by **$2n(n-1)$** words. Every output has entries in $\{0,1,-1\}$ because it is a half-sum of two signed rotations of the pair. Hence each shortest word has exactly $n$ nonzero entries among its $2n$ supplied coordinates.

Here $A=2n$ and $W$ is polynomial in $n$. For fixed $k$ the logarithm of the exceptional eigenvalue is $O(n\log n)$ because $d=O(n\log n)$ and $\log t_0=O(n^{-2})$, so $\log(1+2n\,t_0^{n^2d})=O(n\log n)$. These examples have an explicit solution from their kernel. They show why enumeration at quasipolynomially many small coefficient vectors cannot cover arbitrary binary heights.

## A necessary peak height for any linear first-shell transfer

There is a limitation on attempts to improve the general reduction simply by choosing a lower peak. In every sufficiently large dyadic degree there are polynomial-bit rank-one input ideals $U$ such that **every** positive integral marked Gram on $U$ has squared minimum greater than $c n$ for an absolute $c>0$. For every injective $R$-linear map $f:U\to R^s$ the pullback of the coefficient dot product is such a Gram. In particular every nonzero image word costs more than $c n$ in coefficient norm squared, whatever the choice of $f$ and the target rank. [Metric-uniform ideal-class bound](IDEAL_CLASS_MINIMUM.md)

Suppose the target contains $pR^s$ in its native coordinates, is contained in $R^s$, and $H\succeq aI$ for a scale $a>0$. Fix $p,K$. If $E=\sum_i\log^+(\lambda_i/(Ka))\le\epsilon n$, the one-lane collision argument yields a nonzero target word of physical cost less than $ac n$. Indeed take $k=\lfloor\delta n\rfloor$ with $p^2(4K+1)\delta<c$, then take $\epsilon>0$ small enough that $\binom nk$ exceeds the $\exp(O_K(E))$ covering number. Every nonzero $f(U)$ word costs more than $ac n$, so **even a single target minimizer cannot be a nonzero image word**. In particular any same-conductor $R$-linear construction of this type preserving the winning shell on all inputs and using just one exceptional conjugate pair must sometimes have $\log(\lambda_{\max}/a)=\Omega(n)$. The lower bound applies to the peak required by a reduction, not to the running time of a solver presented with that peak. [Sparse collision and ellipsoid covering argument](FEW_EXCEPTIONAL_FOURIER_MODES.md)

Using the rational one-place Gram in degree four, the full 1,713-word coefficient ball contained precisely the predicted 24 shortest words of cost four and the origin. [Replay](../code/experiments/one_hot_fourier_place.py)

The positive result also permits small eigenvalues by accounting for the sum of the logarithmic deviations on either side of a fixed spectral interval. An exact rank-two test with both extremes required squared coefficient norm 118 for every shortest vector. [Two-sided algorithm and exact experiments](FOURIER_EXCESS_BUDGET.md)

Paz and Schnorr reduced ordinary lattice problems to one modular homogeneous equation. Here the target retains the dyadic action and uses a rational positive Hermitian penalty concentrated at one infinite place. Sahraei and Gastpar's low-rank rounding theorem treats positive diagonal Grams with a subtracted positive low-rank update and has a numerical radius parameter. The large eigenvalue here comes from a positive update. [Paz–Schnorr](https://cris.technion.ac.il/en/publications/approximating-integer-lattices-by-lattices-with-cyclic-factor-gro/) · [Sahraei–Gastpar, Theorems 3 and 4](https://arxiv.org/abs/1512.06667)

## Deterministic reduction on two tracks per source lane for exact search

For finding one shortest word the preprocessing can be **deterministic** and the output rank can be reduced from $6r$ to $2r$. First use the coefficient reduction, which deterministically produces a full submodule $L_0\subset R^r$ whose coefficient minimizers decode to original minimizers. Find the rational membership matrix $U$ for which $x\in L_0$ exactly when $x\in R^r$ and $Ux\in R^r$. These are prior algorithms in the repository. [Coefficient metric reduction](COEFFICIENT_REDUCTION.md) · [Dual module generators](DYADIC_GRAPH_LIFT.md)

Let $B\ge1$ be the squared coefficient length of a nonzero basis vector of $L_0$, $C=rn$, $A=16C(B+2)$ and $E=U-\operatorname{round}(U)$ in power-basis coefficients. At every embedding the operator norm of $E$ is at most $C$, as is its real coefficient operator norm. Put $F=AI+E$. Then $(x,Fx)$ lies in $R^{2r}$ precisely for $x\in L_0$. For $k_0=1+A^2$, $\Delta=2AC+C^2$ one has
\[
 (k_0-\Delta)\|x\|_0^2\le \|(x,Fx)\|_0^2\le(k_0+\Delta)\|x\|_0^2,
 \qquad \Delta(B+2)<k_0/4.
\]
Thus the disjoint ordered intervals of graph energies retain the exact ordering of distinct source grades through $B$, and $T=\lfloor k_0(B+1/2)\rfloor$ separates these from higher grades. Clear the denominators of the equations $y-Fx=0$, pack their residuals through $T$ as above, and apply the same explicit one-place weight. Every target minimizer lies in this graph and yields a coefficient minimizer by projection onto $x$. In particular it decodes to a shortest word of the original input. Energies tied on the source can split in this version. The earlier $6r$ construction gives the stronger exact-grade bijection.

For *any* original rank-one input, this already leaves a **free two-track** instance with residual $d[y-(A+e)x]$, where $d>0$ is integral and every coefficient of $e$ lies in $[-1/2,1/2]$. The expensive eigendirection is the line of the conjugate row $(-A-e,1)^*$. Its sine of angle with the first coordinate axis is $1/\sqrt{1+|A+\sigma e|^2}\le1/(A-n/2)$ at every embedding. One may further increase $A$ to make this angle as small as $2^{-j}$, for any requested bit precision $j$, charging $j$ in the input size. The calculation above and the polynomial-bit weight construction are preserved. Thus even near-perfect knowledge of the direction, together with the explicit row, leaves the complete rank-one search problem when the height is unrestricted.

The deterministic two-track check starts with the degree-four coefficient ideal $(1-\zeta)R$, uses $A=256$ and a nonintegral $e$, and constructs the entire rational eight-dimensional target Gram. Direct shortest-vector search returned eight signed target minimizers at 131,075. Independent ellipsoid enumeration through 163,842 recovered the origin and all 24 source minimizers of squared cost two, split evenly across three target grades. The source norm and target norm of one decoded vector were checked exactly. [Two-track full-Gram replay](../code/experiments/one_hot_two_track_search.gp)
