# Conditioning a modular theta transform on a residue class

An even unimodular lattice admits an exact finite Gauss sum at every rational cusp. The Gauss sum removes one phase in the modular transform. The remaining statistical cost can be computed exactly. This bears on the logarithmic-width sampler in [Finding a short vector from shifted dual Gaussian samples](HOT_DUAL_FOURIER_SVP.md).

Let $L=L^*$ have dimension $D$, put $q(x)=\langle x,x\rangle$, and write $\Theta(z)=\sum_{x\in L}e^{\pi i z q(x)}$. In the formulas below take $y>0$ with $\Theta(iy)\le3/2$. One elementary sufficient condition is $\pi y\ge 2\log(D+1)+\log3$. Indeed the degree-$2k$ polynomials $\prod_{j=-k}^{k-1}(\langle x,Y\rangle-j)$, indexed by $q(x)=k\ge1$, are linearly independent by evaluation on that shell. Its size is at most $\binom{D+2k}{2k}\le(D+1)^{2k}$, and a geometric sum gives the claim.

Take $\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in\mathrm{SL}_2(\mathbb Z)$ with $c>0$. Set $t=d/c$, $s^2=y+t^2/y$, and
\[
 z=\frac{aiy+b}{ciy+d}=\frac ac-\frac{1}{c^2(t+iy)},\qquad
 \beta=\Im z=\frac1{c^2s^2}.
\]
Draw $X\in L$ with mass proportional to $e^{-\pi\beta q(X)}$, and let $C(X)=e^{\pi i\Re(z)q(X)}$. Ordinary theta transformation and Poisson summation give
\[
 |\mathbb E C(X)|=
 c^{-D/2}(1+t^2/y^2)^{-D/4}\frac{\Theta(iy)}{\Theta(i/\beta)}.
\]
The complex empirical mean from $T$ independent draws has mean-square error $(1-|\mathbb E C|^2)/T$. Subtracting a known constant from the individual observations leaves that variance unchanged.

## Exact residue formula

For $r\in L/cL$, set $\chi_r(v)=e^{2\pi i\langle v,r\rangle/c}$, and $H_u(r)=\sum_{v\in L}e^{-\pi u q(v)}\chi_r(v)$. Poisson summation on the translate $L+r/c$ gives
\[
 P(r)=\Pr[X\equiv r]=c^{-D}\frac{H_{s^2}(r)}{\Theta(ic^2s^2)}.
\]
In that coset $X/c\in L+r/c$ has Gaussian weight $e^{-\pi q(X/c)/s^2}$. The factor $e^{\pi iaq(X)/c}$ is constant there by evenness. Applying Poisson summation to the remaining complex Gaussian gives the **normalized conditional mean**
\[
 \mathbb E[C(X)\mid r]
 =e^{\pi iaq(r)/c}\frac{(y-it)^{D/2}}{s^D}\,
 \frac{\sum_{v\in L}e^{-\pi yq(v)}e^{\pi itq(v)}\chi_r(v)}
 {H_{s^2}(r)}.
\]
Both sums in the quotient differ from $1$ by at most $1/2$. In particular the magnitude lies between $1/3$ and $3$ times $(1+t^2/y^2)^{-D/4}$.

The finite sum $G(v)=\sum_r e^{\pi iaq(r)/c}\chi_r(v)$ satisfies $G(v)=G(0)e^{-\pi idq(v)/c}$. Complete the square by translating $r$ by $dv$, using $ad\equiv1\pmod c$ and evenness. Character orthogonality and unimodularity give $|G(0)|=c^{D/2}$ by squaring its magnitude. In $\sum_r P(r)\mathbb E[C\mid r]$, the denominators $H_{s^2}(r)$ cancel. The Gauss phase then cancels $e^{\pi itq(v)}$ for each $v$. The remaining sum is exactly $\Theta(iy)$, including its unknown coefficients.

## Sampling consequences

* Every specified residue has probability between $c^{-D}/3$ and $3c^{-D}/2$. Rejection from the hot sampler costs $\Theta(c^D)$ draws in expectation. Standard amplitude amplification of that projection costs $\Theta(c^{D/2})$ preparations for $c\ge2$.
* When $|t|=O(y)$, direct conditional sampling requires width $s=O(\sqrt y)$ on a specified translate. At $y\asymp\log^2 D$ this is the width needed in the shifted-sampler argument. A transform with $a=d=1,b=0$ and large $c$ makes $s^2=y+1/(c^2y)$ and the original samples arbitrarily hot.
* If instead $s^2\ge D$, every conditional chirp has magnitude at most $3(y/D)^{D/4}$. Put $\mu=\min_{0\ne v\in L}q(v)$. The residue probabilities also satisfy $|c^DP(r)-1|\le2(\Theta(iy)-1)e^{-\pi(s^2-y)\mu}$. This follows by bounding the nonconstant terms of numerator and denominator separately. For $y\asymp\log^2D$, the distribution on residues alone is exponentially close in total variation to the uniform distribution.

A particular coherent implementation exposes the same cost. Suppose a unitary prepares the hot Gaussian state. Copy its residue into a second register, invert the preparation on the first register, and project that register onto its starting state. The second register then has unnormalized amplitudes $P(r)$. Its preparation succeeds with probability $\sum_r P(r)^2=\Theta(c^{-D})$. If one had the normalized mass register directly, its finite Fourier transform would have amplitudes proportional to $\sum_{v\equiv k\bmod cL}e^{-\pi s^2q(v)}$. Each short word would contribute positively, and $c$ can be chosen to separate all short coordinate vectors. The projection cost belongs to this explicit implementation. The calculation gives no lower bound on algorithms using the written Gram matrix or other coherent operations.
