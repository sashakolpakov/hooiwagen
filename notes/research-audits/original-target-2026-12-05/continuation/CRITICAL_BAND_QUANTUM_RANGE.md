# Folded Fourier weights for width-one exact SVP

Let $J$ be the negacyclic shift in dyadic dimension $n\ge4$, and let the Gram in a generating power basis be $A I-B(J+J^{-1})$. Assume $B>0$, $A<2B$ and $\delta=A-2B\cos(\pi/n)>0$. Write $K=B/\delta$. In a hidden marked free rank-one presentation the basis can be recovered in deterministic polynomial time for $K≤\exp(Cn)$ with $C$ fixed, by the [geometric-mean band theorem](TWO_INDEX_BAND_SPECTRAL_FLOOR.md#the-determinant-suffices-for-the-chart-search). The [width-one norm bound](CRITICAL_BAND_INTERVAL_AUDIT.md#full-shell-and-hidden-chart) gives $A/N_+(h)^{2/n}≤2(2K/n)^{2/n}=O_C(1)$. Enumerate charts at that cap and test the promised width and ratio.

* Any noninterval with energy at most $2B$ requires $K≥(1/(4\pi)+o(1))n^2 2^{n/8}$. Below any fixed smaller prefactor the shortest shell consists of the $2n$ signed rotations of the interval of length $n-1$, for all sufficiently large $n$.
* For \(K\le e^{Cn}\) with fixed \(C\), the [certified fixed-multiple list](../../../advent-2026-working/FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19h-complete-affine-balls-in-every-fixed-native-rank) returns the entire original ball through \(2B\) in zero-error expected quantum time \(2^{O_C(\log^2(2n))}\ell^{O_C(1)}\), where \(\ell\) is the input bit length. Indeed the [norm estimate](CRITICAL_BAND_INTERVAL_AUDIT.md#full-shell-and-hidden-chart) gives \(g=(\det G)^{1/n}\ge B(n/(2K))^{2/n}\), so \(2B/g\le 2e^{2C}\). The marked unary lattice has least squared slope \(g\). In a verified generating chart a coordinate unit has cost \(A<2B\), so the list contains every shortest vector. The four-block trace construction below gives an independent bounded-error proof on its smaller range.
* For every fixed $C$, deterministic classical listing at $K≤\exp(Cn)$ takes $2^{O_C(n/\log n)}\operatorname{poly}(\text{bits})$. This includes $B=2^n$ and $\delta$ of constant order.

These results concern SVP and its specified centered ball. When both band coefficients are hidden, the cap $2B$ belongs to the recovered chart; one can label each ball with the verified chart and its threshold. Any eligible chart suffices for the intrinsic shortest shell. In the bounded initial degrees, a generic exact solver handles SVP. If a chart is wanted there, enumerate candidates for its generator through the constant geometric-mean cap times $(\det G)^{1/n}$. Rank-one semistability gives separation at least $(\det G)^{1/(2n)}$, so in these bounded dimensions the candidate list is bounded by packing. Arbitrary-target CVP remains open here.

## A metric on each interleaved block

Use unitary Fourier transforms. Frequencies in degree $n$ are the odd residues modulo $2n$. Set $\lambda_k=2-2\cos(\pi k/n)$ and $y=(1-J)x$. Then

$$
q(x)/B=\sum_k r_k|\widehat y_k|^2,\qquad
r_k=1-(2-A/B)/\lambda_k.
$$

Choose a dyadic number $\ell$ of interleaved blocks, and set $d=n/\ell$. Block $y_j$ consists of positions $j+\ell t$ for $0≤t<d$. Give its frequency $u$ modulo $2d$ the positive weight

$$
a_u=\min_{k\equiv u\bmod 2d}r_k,\qquad q_a(z)=\sum_u a_u|\widehat z_u|^2.
$$

For each fixed $u$ the vector of block Fourier coefficients over $j$ is a unitary $\ell$-point transform of the global coefficients lifting $u$, up to phases. Thus

$$
\sum_{j<\ell}q_a(y_j)=\sum_k a_{k\bmod 2d}|\widehat y_k|^2\le q(x)/B .
$$

Every point through $2B$ has at least one block through $2/\ell$. At frequencies $u=\pm1$ the common weight is $a_1=1/(K\lambda_1)$. All weights are at most one. For the other frequencies with least absolute representative $j=|u|≥3$, the minimizing lift has absolute frequency $j$, so

$$
a_u\ge1-\lambda_1/\lambda_j\ge1-\pi^2/(4j^2).
$$

The second bound follows from the sine bounds on $[0,\pi/2]$. As $d\to\infty$, uniformly in $A,B$,

$$
P:=\prod_{u\ne\pm1}a_u \ \ge\ (\pi/4)^2-o(1),\qquad
g_a=(\det G_a)^{1/d}=(a_1^2P)^{1/d}.
$$

Indeed $\sum_{j≥3}|\log(1-\pi^2/(4j^2))|$ converges. For each fixed $j$ the ratio $\lambda_1/\lambda_j$ tends to $j^{-2}$. The product of $1-j^{-2}$ over positive odd $j≥3$ is $\pi/4$ by the Wallis product. Both signs occur in $P$.

## Four blocks

For an integer block $z\ne0$, the product of the unnormalized Fourier values is a nonzero integer in absolute value by irreducibility of $X^d+1$. Arithmetic-geometric mean gives $q_a(z)≥g_a$, with the unitary Fourier normalization.

Write $y=f+e$, where $f$ is its global first harmonic. Through the cap $2B$, the [spectral-gap estimate](CRITICAL_BAND_INTERVAL_AUDIT.md#the-lightest-block) gives $\|e\|^2≤C_n=2/(1-\lambda_1/\lambda_3)=9/4+O(n^{-2})$. If a whole block vanishes at fixed $\ell$, the amplitude $Y$ of $f$ satisfies $dY^2/2≤C_n$. Integrality gives $\|e\|^2≥(1-2Y)\|y\|^2$, which for large $n$ excludes $\|y\|^2≥4$. Nonzero norm-two differences are precisely signed intervals. Thus a noninterval through $2B$ must have all four blocks nonzero for $\ell=4$. It follows that $4g_a≤2$, or $K≥\sqrt P\,2^{d/2}/\lambda_1$. With $d=n/4$ and $\lambda_1\sim\pi^2/n^2$ this proves the classical interval bound. Interval energy is $2B+(A-2B)k$ for length $k$. The cases $A≥2B$ have the [elementary variation solution](CRITICAL_BAND_INTERVAL_AUDIT.md#full-shell-and-hidden-chart).

For the quantum list keep $\ell=4$. The ratio $(1/2)/g_a$ is at most $(1/2+o(1))2^{8\alpha}$ at $K≤2^{\alpha n}$. With the strict exponent inequality this stays below a fixed $c<c_{\rm tr}$. Apply the arbitrary-cap trace theorem to the rational model below with a small inflation of its cap. Include the zero block explicitly. The constant implicit in the quantum runtime requires fixed slack; this proof does not reach its quantum exponent endpoint.

For each listed block and possible position $j$, fit the local first harmonic by orthogonal projection and extend it to all $n$ positions to obtain $f'$. This is unique for $d>2$ and fixed $j$. For any genuine block, $\|f'-f\|^2=\ell\|\Pi_d e_j\|^2≤\ell C_n$, with $\Pi_d$ local first-harmonic projection. Global orthogonality gives $\|y-f'\|^2≤(1+\ell)C_n$. This holds for the selected block even when its *unweighted* residual exceeds the block average. Coordinatewise nearest-integer rounding $z_0$ of $f'$ then satisfies $\|y-z_0\|^2≤4(1+\ell)C_n$. List all integer corrections through this constant squared radius, apply $(1-J)^{-1}$, and test integrality and the true energy in the original Gram. Deduplicate the resulting list. Positive outputs are verified exactly. Completeness uses the bounded-error guarantee of the trace theorem.

## Rational implementation and classical enumeration

The weights and real Gram lie in the real dyadic cyclotomic field of degree $n/2$; the chosen embedding uses the largest root $2\cos(\pi/n)$. Arithmetic and root isolation there give polynomial-bit rational approximations. For the quantum algorithm choose a rational symmetric $G'$ with operator error at most $\eta a_1$ for $\eta=1/n$, by approximating entries to error $\eta a_1/(2d)$ and symmetrizing. Average over signed cyclic conjugation to make $J_d$ an exact isometry. Since $G_a$ commutes with $J_d$, this preserves the bounds $(1-\eta)G_a\preceq G'\preceq(1+\eta)G_a$. Use cap $(1+\eta)2/\ell$ and clear denominators of the Gram, applying the same scale to the cap. The cap ratio increases by at most $(1+\eta)/(1-\eta)$, within the fixed slack for large $n$. The precision requires $O(\log n+\log(1+K))$ bits beyond input arithmetic since $a_1=1/(K\lambda_1)$. Extrapolation uses real cyclotomic-field arithmetic. Comparing an algebraic coordinate to a half-integer permits exact nearest-integer rounding, including ties. Coordinates of listed blocks have polynomial bit length since $a_1\|z\|^2≤q_a(z)$.

For the classical bound, choose $\ell$ a dyadic integer of order $c_C\log n$ with $c_C>0$ sufficiently small. The real block lattice with metric $G_a$ is semistable because its rationally irreducible signed shift is an isometry preserving the canonical filtration. Its normalized covolume is $\sqrt{g_a}$. Scaling by the reciprocal makes every sublattice have covolume at least one. Reverse Minkowski therefore gives, for fixed $c_1>2$,

$$
\log\#\{z\in\mathbb Z^d:q_a(z)≤c_1/\ell\}
\le\log(3/2)+100\pi(\log d+2)^2c_1/(\ell g_a).
$$

Here $g_a^{-1}≤\exp(O_C(\ell))$. A sufficiently small $c_C$ makes the right side $o(n/\log n)$. This count uses the argument applied to a different block lattice in [Native Frequency Search](../../../NATIVE_FREQUENCY_SEARCH.md#recovering-the-carrier-from-one-block). [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

One may give the classical Voronoi algorithm a rational Euclidean basis. Approximate the positive square root $T=G_a^{1/2}$ computed spectrally by a rational matrix $T'$ with $\|T'-T\|_{\rm op}≤\sqrt{a_1}/8$. Each eigenvalue square root can be approximated separately in polynomial bit time; their composite algebraic field need not be constructed. Then $(7/8)\|Tz\|≤\|T'z\|≤(9/8)\|Tz\|$. Therefore a ball for $T'$ of squared radius $(9/8)^2(2/\ell)$ contains the intended list, and its size obeys the preceding estimate at a fixed $c_1$. Compute all Voronoi-relevant vectors of $T'\mathbb Z^d$ and explore their edges from zero inside this closed ball. Every nonzero point violates some facet inequality of the origin's Voronoi cell strictly, so it has a strictly shorter neighbor. Reversing this descent proves completeness including ties. There are at most $2(2^d-1)$ relevant vectors. Preprocessing and traversal, including rejected neighbors, cost $2^{O(d)}\operatorname{poly}(\text{bits})$ times the point count. For $\ell=O(\log n)$ the integer correction radius squared above is $O(\log n)$, so listing corrections takes $\exp(O(\log^2n))$. This proves the classical claim. [Micciancio and Voulgaris, Voronoi cell computation](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

## Output-size boundary of this local search

For $K=2^{n+O(1)}$, choosing $2≤d=o(n/\log n)$ makes this particular block list exponentially long. Its lattice has covolume $a_1\sqrt P≤1/(K\lambda_1)$. Averaging a translate of a half-radius ball over a fundamental cell gives a translate containing at least its volume divided by the covolume. Subtracting one point from all the points gives distinct lattice points in the centered full-radius ball. A cube inside the half-radius ball has volume $(c/\sqrt{\ell d})^d=(c/\sqrt n)^d$ for an absolute $c>0$. The number of lattice points through $2/\ell$ is therefore at least

$$
K\lambda_1(c/\sqrt n)^d=\exp((\log 2-o(1))n).
$$

This bounds the cost of explicitly listing the block ball. It gives no lower bound for computing the original shortest vector.
