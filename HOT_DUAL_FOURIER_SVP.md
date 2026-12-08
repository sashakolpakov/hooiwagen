# Finding a short vector from shifted dual Gaussian samples

A Fourier coefficient of the heat kernel on the dual torus specifies the **coordinates** of a short primal vector. Reading those coordinates avoids resolving two adjacent squared lengths. On the critical nearest-neighbor example the missing operation is drawing a shifted dual Gaussian at logarithmic width.

Let $L$ have dimension $N$ and rational Gram $G$. Assume every nonzero sublattice has covolume at least one in its span. A semistable lattice can be put in this range with normalized covolume at most two by rationally rescaling its Gram. Let $U$ be a fixed upper bound on squared energy in these units. Set $s=10(\lceil\log_2 N\rceil+2)$. Suppose an oracle draws ordinary samples from the dual discrete Gaussian at any rational center and width $s$, to prescribed inverse-quasipolynomial total variation error.

Under these conditions all vectors through squared energy $U$ can be found with bounded error in $\exp(O_U(\log^2 N))\operatorname{poly}(\beta)$ classical operations and oracle calls, where $\beta$ is the input bit length. With an oracle of this time complexity the same bound holds for the entire algorithm. Polylogarithmic $U$ also gives quasipolynomial complexity at the corresponding accuracy. No coherent access to the oracle is required.

Put $Z(c)=\sum_{v\in L^*}\exp[-\pi\|v-c\|^2/s^2]$ and $F(c)=Z(c)/Z(0)$. Poisson summation gives
\[
 F(c)=\sum_{x\in L} a_x e^{2\pi i\langle x,c\rangle},\qquad
 a_x=\frac{\exp(-\pi s^2\|x\|^2)}{\sum_{u\in L}\exp(-\pi s^2\|u\|^2)} .
\]
The reverse Minkowski theorem bounds the denominator by $3/2$. Thus $1/3\le F(c)\le1$, and every desired coefficient is at least $a=(2/3)\exp(-\pi s^2 U)$. We can use a slightly smaller rational dyadic lower bound. [Regev and Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Evaluating the heat kernel

One shifted sample $Y$ gives a short representative $c-Y$ of the queried torus point. Poisson summation at widths $s,\sqrt2s$ bounds the probability of $\|c-Y\|>s\sqrt N$ by $3\cdot2^{N/2}e^{-\pi N/2}$ by extracting $e^{-\pi N/2}$ from the Gaussian tail. This bound is uniformly less than one for $N\ge2$; the one-dimensional case permits direct enumeration. Test the length exactly and retry a bounded number of times. The scalar multiple $s\sqrt N$ can be verified by comparing squared norms.

Connect zero to the short representative by $k=\lceil\sqrt N\rceil$ equal rational steps $h$. At center $b$ draw $v$ from the assumed sampler and compute
\[
 X(v)=\exp\big((2\pi\langle v-b,h\rangle-\pi\|h\|^2)/s^2\big).
\]
It has mean $Z(b+h)/Z(b)$ and second moment $\exp(2\pi\|h\|^2/s^2)Z(b+2h)/Z(b)\le3e^{2\pi}$. Each ratio lies between $1/3$ and $3$. Estimate each to relative error $O(\epsilon/k)$ and multiply. Median-of-means uses polynomially many samples in $k,1/\epsilon,\log(1/\eta)$ to estimate $F(c)$ to additive error $\epsilon$ with failure probability $\eta$. Set the variation error of each sampler call below $\eta$ divided by a sufficiently large multiple of the number of draws. Coupling transfers the ideal-sample guarantee. Truncating $X$ at a sufficiently large constant times $k/\epsilon$ costs bias $O(\epsilon/k)$ by the second-moment bound. Clipping its exponent before numerical evaluation gives polynomial-precision arithmetic on the sampler's written outputs.

## Classical readout on a finite torus

Take a power of two $M$ exceeding twice the largest possible absolute primal basis coordinate at energy $U$, plus two. The inequality $x_j^2\le U(G^{-1})_{jj}$ gives such an $M$ of polynomial bit length. Evaluate $F$ at $c=\sum_j t_j b_j^*/M$ for $t\in A=(\mathbb Z/M)^N$ in the dual basis. The discrete Fourier coefficient at a character labelled $w$ is the sum of $a_x$ over the lattice words $x\equiv w\pmod M$. All coefficients are nonnegative, and short words have distinct residues. Decoding the centered representative and testing it in the original Gram therefore suffices even when longer words alias at the same character.

For completeness, find all heavy coefficients by a binary tree on the characters. Each node fixes some initial low bits of successive coordinates and is a coset $w+H^\perp$ for a subgroup $H$ of $A$. Both a uniform group element $t$ and an independent uniform $u\in H$ can be generated in polynomial bit time using those fixed bits. With $\chi_w$ the character labelled by $w$, orthogonality gives
\[
 \sum_{v\in w+H^\perp}|\widehat F(v)|^2
   =\mathbb E_{t,u}\big[F(t)\overline{F(t+u)}\,\chi_w(u)\big].
\]
Use the real part. Clip the point estimates to $[0,1]$, use independent evaluation randomness, and approximate the character to inverse-quasipolynomial accuracy. Pointwise error $O(a^2)$ with sufficiently small constants and failure probability gives bias less than $a^2/8$. Bounded sampling then estimates each sum to additive error $a^2/4$ with $O(a^{-4}\log(1/\eta))$ trials. Keep nodes whose estimate is at least $a^2/2$. On successful estimates every desired word survives, and each kept node has true energy at least $a^2/4$. Parseval gives at most $4/a^2$ kept nodes at any depth. Bound the running time on failures by capping the node count at that value rounded up. There are $N\log_2 M$ levels; a union bound at that predetermined work budget supplies the promised success probability. Finding heavy Fourier coefficients from point queries is classical. Here the dyadic grid permits the subgroup proof above, and the lattice argument supplies the approximate point queries. [Akavia, significant Fourier coefficients on finite abelian groups](https://people.csail.mit.edu/akavia/FQSFT.pdf#page=17)

For the [protected scalar critical family](CRITICAL_BAND_BLOCK_PRICE.md), the ball through $2B$ has bounded squared radius in determinant-normalized units, so the lemma would return its complete exact first shell. Galactic Theorem B(d) gives a shifted sampler with a width factor containing $\sqrt N$ times the determinant smoothing parameter. On the normalized stable dual that bound exceeds the logarithmic width here. At that wider scale a vector of positive constant squared length may have an exponentially small Fourier coefficient. Sampling a continuous Gaussian and reducing modulo the dual gives a random point of the torus, whereas the proof evaluates $F$ at chosen pairs of points. This is a conditional dual route to the remaining problem. [Galactic Gaussian sampling theorem](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean) · [Direct primal sampling bound](CRITICAL_BAND_GAUSSIAN_SAMPLING.md)
