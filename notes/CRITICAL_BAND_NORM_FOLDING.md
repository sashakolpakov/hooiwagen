# Exact shortest-vector search by a relative norm

For a dyadic signed shift, a relative field norm gives a rational lower bound on the combined energies of interleaved coefficient blocks. It makes the repository's [rank-one trace theorem](TRACE_BOUND_EXACT_SVP.md) applicable to a nearest-neighbor lattice with exponentially separated eigenvalues.

## An algorithm with two input checks

Let $R=\mathbb Z[\zeta_{2n}]$ have its coefficient basis. Give an integer word $y$ squared cost $q_h(y)=y^{\mathsf T}H y$, where $H$ is rational, symmetric, positive definite, commutes with the signed shift, and satisfies $H\preceq I$. The physical words may be restricted to a specified sublattice of $R$ with polynomial-time membership and conversion back to their original coordinates. Put $g=(\det H)^{1/n}$. Choose a power of two $m\mid n$ with $2\le m\le n/2$, write $d=n/m$, and fix a rational squared cutoff $T>0$.

1. For some fixed rational $c<c_0=1.73345844\ldots$, check $T/m\le c g^m$. This uses integer powers and rational comparisons.
2. After fixing the positions $b\bmod m$, require the principal submatrix on the remaining positions to satisfy $H_{FF}\succeq L I$ with $T/L=O(\log n)$. A supplied rational $L>0$ is verified by exact inertia. Alternatively, given the constant in the logarithmic bound, test its corresponding rational lower bound. All block positions are equivalent by cyclic invariance.

On these inputs a bounded-error quantum algorithm lists the **entire ball** $q_h(y)\le T$ in $n^{O(\log n)}\operatorname{poly}(\beta)$ bit operations, where $\beta$ includes the written Gram, cutoff and sublattice description. The constants may depend on the fixed trace margin and the constant in the second check. When the cutoff includes an explicit nonzero word, the algorithm gives exact SVP and all ties.

Identify $H$ with multiplication by a totally positive $h\in K^+$, where $K=\mathbb Q(\zeta_{2n})$. Its conjugates are at most one. Over the subfield $E=\mathbb Q(\zeta_{2n}^m)$, compute $W=N_{K/E}(h)$ as the determinant of the multiplication map. At each embedding of $E$, its value is the product of the $m$ positive conjugates above that embedding. It is bounded above by every factor. The multiplication operators on $K$ therefore satisfy $0<W\preceq H$. Exact field arithmetic and the determinant cost polynomially many bit operations.

Write $y=\sum_b\zeta_{2n}^b y_b$ with integer blocks $y_b\in O_E$. The matrix of $W$ in this representation has identical diagonal blocks $H_W$ and zero off-diagonal blocks. Consequently
\[
 \sum_b y_b^{\mathsf T}H_W y_b\le q_h(y),\qquad
 (\det H_W)^{1/d}=g^m .
\]
The equality uses transitivity of the field norm. At least one block of every affordable word lies in the same lower-field ball through $T/m$. Scale the rational block Gram and cutoff by the same integer to clear denominators. Use the trace theorem once to list that ball, adjoining zero. Its hypothesis is precisely check 1.

For each returned block and each position, solve the remaining real least-squares problem by rational linear equations. At the resulting center $a$, every affordable completion satisfies $\|y_F-a\|^2\le T/L$. Rounding $a$ coordinatewise at most doubles the distance to that completion. Thus enumerate integer corrections of squared norm at most $4T/L$. Their integer one-norm is bounded by the same number, giving at most $(2n+1)^{\lceil4T/L\rceil}$ trials. Test each candidate against the original cost and sublattice, and deduplicate. Completeness uses a successful lower-field call. The search does not assume that a block belongs to its lower-field first shell.

## The near-singular nearest-neighbor form

Let $G=AI-B(J+J^{\mathsf T})$ on $R$, where $J$ is the signed shift and $B>0$. Assume
\[
 0<\Delta=A-2B\cos(\pi/n),\qquad A<2B,\qquad K_0=B/\Delta .
\]
Put $D=I-J$, $y=Dx$, $H=B^{-1}D^{-\mathsf T}GD^{-1}$ and $T=2$. These are rational matrices. The membership test is $D^{-1}y\in\mathbb Z^n$, and the original energy is $Bq_h(Dx)$. Coordinate units of the original lattice lie inside the cutoff.

At the odd Fourier indices put $\lambda_k=4\sin^2(k\pi/(2n))$ and $\theta=2-A/B$. The eigenvalues of $H$ are $h_k=1-\theta/\lambda_k\in(0,1]$, with $h_{\pm1}=1/(K_0\lambda_1)$. For odd $3\le k<n$, $h_k\ge 1-\pi^2/(4k^2)$ by the elementary upper and lower linear bounds on sine. The infinite product of the squared lower bounds is positive, so there is an absolute $C>0$ such that $\det H\ge C(K_0\lambda_1)^{-2}$. The third mode has weight at least $1-\lambda_1/\lambda_3\ge3/4$ for $n\ge8$ by the triple-angle formula, as do all the remaining modes outside the first pair.

Every unit sinusoid in the first two modes has exactly $1/m$ of its squared norm on each block. If a variation vanishes on that block, Cauchy–Schwarz bounds its squared projection onto those modes by $(1-1/m)$ times its squared norm. Hence check 2 holds with $L=3/(4m)$.

Take $m=4$. For any fixed
\[
          \alpha<\frac{\log_2(2c_0)}8=0.22420\ldots
\]
and $K_0\le 2^{\alpha n}$, we have $g^4\ge 2^{-8\alpha}(1-o(1))$. Thus check 1 holds for a fixed $c<c_0$ throughout all sufficiently large dimensions. The finitely many smaller dimensions permit ordinary fixed-dimensional exact ball enumeration with a polynomial bit bound in this range: $H$ has a lower bound on its least eigenvalue depending only on that dimension and the fixed exponent. The output is every $x$ through squared length $2B$, including every shortest vector. In particular **$B=2^{\lfloor n/5\rfloor}$ and $1\le\Delta<3$ have an unconditional quasipolynomial quantum algorithm**. In the bounded exceptional dimensions where the chosen diagonal is at least $2B$, the signed coordinate units attain the minimum. At equality the full first shell is obtained by testing every two-jump difference word and applying $D^{-1}$.

For a hidden marked rank-one input promised to be a copy of this coefficient lattice and metric, the [determinant-based chart search](research-audits/original-target-2026-12-05/continuation/TWO_INDEX_BAND_SPECTRAL_FLOOR.md) has a bounded arithmetic-mean/geometric-mean ratio here. Indeed $\det G=B^n\det H\,(\det D)^2$, $\det D=2$, and $A<2B$. Recover the chart with that algorithm and verify the chosen parameters exactly. On the larger instance $B=2^n$, $1\le\Delta<3$, the four-block trace inequality eventually fails. The [direct parent list](research-audits/original-target-2026-12-05/continuation/CRITICAL_BAND_QUANTUM_RANGE.md) covers that input in zero-error expected quantum quasipolynomial time. The [classical algorithm](research-audits/original-target-2026-12-05/continuation/CRITICAL_BAND_SUBEXPONENTIAL_SVP.md) gives a subexponential bound. The [partial-word population bound](CRITICAL_BAND_BLOCK_PRICE.md) explains the cost of listing all its real-extendible coordinate projections.

## Finite reconstruction

The [PARI/GP replay](../code/experiments/acoustic_block_recovery.gp) uses the exact relative norm for two blocks. It conjugates $H$ by the coefficient sign change induced by $\zeta\mapsto-\zeta$, multiplies the two commuting matrices, and verifies the block identity and positivity by rational inertia. Exact reduced ellipsoid enumeration supplies the lower-field list in place of the quantum trace routine. Affine completion, inverse-difference membership, and set equality against direct full-Gram enumeration check every word in the ball.

| Degree | Enumerated lower-field blocks | Verified original words through $2B$, including zero | Squared minimum | Shortest vectors |
| --- | ---: | ---: | ---: | ---: |
| 8 | 121 | 801 | 167 | 16 |
| 16 | 8,625 | 62,753 | 56,502 | 32 |

These are computations on the larger $B=2^n$ input at finite degrees. The four-block asymptotic quantum guarantee above follows from the trace theorem. The replay ran on a classical computer.

## Coupled modules at the larger coefficient scale

The same construction works at field rank $r$. In coefficient coordinates give a submodule of $R^r$ the normalized cost of a rational Hermitian matrix $0<H\preceq I$ over $K$. Set $g=(\det_{\mathbb Q} H)^{1/(rn)}$ and now allow $m=1$. The scalar weight is $W=N_{K/E}(\det_K H)$. At each embedding it is the product of all $rm$ positive eigenvalues above that embedding, hence is at most each of them. The sum of the $rm$ scalar block costs in this metric is at most the original cost. The downstream normalized determinant, in squared-length units, is $g^{rm}$. Replace check 1 by $T/(rm)\le c g^{rm}$ and verify check 2 for each track after fixing a scalar block in it. The same proof gives the whole ball. The determinants and remaining real linear solves have polynomial bit complexity.

For an example keep **$B=2^n$**, let $A$ be the smallest odd integer at least $2B\cos(\pi/n)+1$, and take any fixed $r\ge5$. On $R^r$ use the integral form
\[
 Q_r(x)=rB\sum_{a=1}^r\|(I-J)x_a\|^2-(2B-A)\left\|\sum_{a=1}^r x_a\right\|^2.
\]
The average of the tracks has the same two exceptional frequencies as the scalar critical example. In directions orthogonal to that average, only the first-difference energy remains. The input may come in an **arbitrary integer basis** with the scalar action marked. Given $n,r$, compute the specified $A,B$ by rational intervals. Apply the marked module-isometry algorithm to the input and this model and verify the resulting change of basis. The promise is marked integral isometry to this specified form at its stated scale. [Galactic module isometries, Theorem 31.5](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean)

Put $y_a=Dx_a$ and normalize cost by $rB$. At frequency $k$ the matrix is $I-(\theta/\lambda_k)P$, where $P=\mathbf1\mathbf1^{\mathsf T}/r$. Its eigenvalues are $h_k$ on the common track direction and $1$ on the other $r-1$ directions. It is a positive contraction. For $m=1$ the scalar determinant weight is exactly the single-track $h$. Its geometric mean tends to $1/4$ when $1\le\Delta<3$, since the exceptional eigenvalues equal $\Delta/(B\lambda_1)$, all factors are at most one, and the bulk product is bounded below by an absolute constant. The cap $T=2$ contains a coordinate unit and allows cost at most $2/r$ on at least one track in the scalar weight. The downstream ratio tends to $8/r$, at most $1.6$ for $r\ge5$. Taking $c=1.7$ gives a fixed margin. A variation vanishing on that track has squared projection onto the complement of the common track direction at least $1/r$ of its squared norm, so the conditional Gram has least eigenvalue at least $1/r$. Thus **the entire ball through $2rB$, including all shortest vectors, can be recovered in bounded-error quantum quasipolynomial time**. Finitely many exceptional dimensions are of bounded size with the specified coefficients and permit exact enumeration.

On the diagonal copy $x_1=\cdots=x_r=x$ the energy is $r^2 x^{\mathsf T}Gx$. Its part of this ball reaches only $2B/r$ in the original scalar metric. The direct parent list above also covers the full scalar ball through $2B$.

The [exact rational determinant check](../code/experiments/acoustic_fold_certificate.py) also tests the four-block rank-one criterion. At $n=1024$, $B=2^{204}$ the folded squared cutoff ratio lies in $(1.375,1.376]$, while the original ratio lies in $(2.572,2.573]$. For $B=2^{1024}$ the corresponding intervals are $(116.613,116.614]$ and $(7.805,7.806]$. All comparisons are integer inequalities using the doubled-angle Chebyshev recurrence.

### What the coupling changes

Take $A<2B$. Normalized energy is the sum of the squared deviations of the tracks from their mean and the $W$-energy of the common component, with $W=h$. Since $DR$ has even coefficient sum, distinct tracks in $DR$ have squared distance at least two. The deviations contribute $r^{-1}\sum_{a<b}\|y_a-y_b\|^2$. Through normalized energy two there are at most $r$ unequal pairs. For $r\ge5$ a nondiagonal tuple therefore consists of $r-1$ copies of a word $v$ and one copy of $v+w$, with $\|w\|^2=2$. The next smallest number of unequal pairs is $2(r-2)>r$, and squared distances in $DR$ are even. Its energy is
\[
       2(r-1)/r+q_W(rv+w)/r .
\]
If $v\ne0$, the all-$v$ tuple is a nonzero strictly cheaper competitor. Indeed $q_W(rv+w)\le2$, $b=q_W(w)\le2$, and $r\|v\|_W\le\sqrt2+\sqrt b$. Subtracting the diagonal competitor's energy gives a difference at least $[2(r-1)-2\sqrt{2b}-b]/r\ge2-8/r>0$. If $v=0$, the two jumps of $w$ describe a signed interval in $D^{-1}w$. The cheapest has length $n-1$. Consequently
\[
  \mu(Q_r)=\min\{r^2\mu(G),\,2rB-(2B-A)(n-1)\}.
\]
This specifies the scalar information used by the coupled result. For a nondiagonal affordable tuple, $q_W(v)\le8/r^2$. On the other hand $q_W(v)\ge g_W4^{1/n}$ for nonzero $v\in DR$, whose absolute field norm is at least two. Hence $v=0$ for $r\ge6$ in sufficiently large degree. For $r\ge8$, the nonzero diagonal is excluded too: $g_W4^{1/n}>1/4$ eventually by the bulk-product bound and $\lambda_1\to0$. In that range the whole ball in the known model is obtained classically from the intervals. The rank-five to rank-seven cases are the applications where this elementary argument leaves a role for the quantum guarantee.

In the [five-track exact replay](../code/experiments/acoustic_block_recovery.gp) the ordinary dimension is 40 ($n=8$). The scalar block list contained only zero. Completing it and applying the track permutations gave exactly the same 561 words as direct enumeration, including 80 minimizers of squared length 2,301. This example verifies the zero-block branch. The scalar replays above also exercise nonzero block reconstruction.

The [dual Fourier reduction](HOT_DUAL_FOURIER_SVP.md) gives a different sufficient operation for the unresolved scalar range. It would recover integer primal coordinates from ordinary shifted dual Gaussian samples at logarithmic width. Its sampling hypothesis is additional; the relative-norm algorithm above has no such hypothesis.
