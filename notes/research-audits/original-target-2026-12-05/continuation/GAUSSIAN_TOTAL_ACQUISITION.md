# Gaussian half totals on a closed two-track cycle

Let $n=2l$ be dyadic, $t\ge2$, $m=t^l$, $Q=m^2+1$, and $i=X^l$ in $R=\mathbb Z[X]/(X^n+1)$. For a track $x$, form the Gaussian integer
\[
 U(x)=\sum_{j<l}(x_j+i x_{j+l})t^j .
\]
Reduction modulo $m-i$ identifies $\mathbb Z[i]/(m-i)$ with $\mathbb Z/Q$, and sends $U(x)$ to $x(t)$. Thus every word with $x(t)+A y(t)=0\pmod Q$ gives a point in the Gaussian lattice of rank two
\[
 \Gamma_{A}=\{(z,w):z+A w\in(m-i)\mathbb Z[i]\}.
\]
At four prescribed integer totals, the minimum over all physical lifts is the sum of four ordinary length-$l$ scalar equality prices, one for each real or imaginary half. Each price takes $O(l)$ exact arithmetic operations. This follows from the six-carry scalar decoder, including arbitrarily large totals. [Scalar equality layers](BALANCED_BLOCK_PRICING.md)

## A closed family outside Gaussian coefficient boxes

Take $D=8n,\ t=1000n^2$, choose independent signs $\epsilon_j\in\{-1,1\}$, and let $g=D+\sum_{j=1}^{n-1}\epsilon_j X^j$, $A=g(t)\bmod Q$. The exact first shell consists of the $2n$ signed rotations of $(-g,1)$, with squared minimum $E=D^2+n$. With probability $1-2^{-\Omega(n)}$ over the signs, simultaneously for every relative rotation $j$, every signed word on this shell, and every Gaussian Gauss-reduced basis of $\Gamma_{At^j}$, its two Gaussian total coefficients in that basis have maximum magnitude at least $c 2^{n/7}/t$, for an absolute $c>0$. Here the physical second track is rotated by $-j$ before forming totals. The conclusion also applies to the maximum magnitude of the four integer components after changing $c$ by a constant.

Indeed a word of energy through $E$ has $x+gy\in(t-X)R$, with length bounded by $\sqrt{1+(D+n-1)^2}\sqrt E<t-1$. Multiplication by $t-X$ expands lengths by at least $t-1$, so $x=-gy$. Multiplication by $g$ expands by at least $D-n+1$, so $q(y)\ge2$ would cost at least $2[1+(D-n+1)^2]>E$. This proves the shell assertion. Every such pair also realizes a nonzero cycle string: its emission is $(A-g)y$, which is nonzero in $R$ since $g$ is nonconstant and $y$ is a signed monomial. A cheaper nonzero cycle would give a cheaper nonzero physical pair by taking sitewise least lifts. On any signed rotation of the dense first track, every coefficient has absolute value at least one and at most $D$. The real half alone therefore gives
\[
  |U(x)|\ \ge\ t^{l-1}-D\sum_{j<l-1}t^j\ \ge\ m/(2t).
\]

Put $R_0=2^{n/7}$. The $2^{n-1}$ choices of signs give distinct public residues. Their differences evaluate to integers of magnitude below $Q$, and evaluation at the base distinguishes their bounded signed digits. Fix a rotation and a nonzero Gaussian pair of length at most $R_0$. If $w=0$, it cannot belong to the lattice because a nonzero multiple of $m-i$ has length at least $\sqrt Q>R_0$. Otherwise the number of residue slopes admitting it is at most $|w|^2\le R_0^2$. In fact multiplication by $w$ on the finite quotient has kernel of size equal to its cokernel, a quotient of $\mathbb Z[i]/w\mathbb Z[i]$. Multiplication by $t^j$ permutes residues. There are $O((1+R_0)^4)$ pairs and $n$ rotations. At most $O(n2^{6n/7})$ of the planted slopes therefore have a vector this short on any rotation.

Let $a,b$ be a Gaussian reduced basis, ordered by length. The standard reduction condition bounds the norm of the projection of $b$ to the complex span of $a$ by $\|a\|/\sqrt2$. Since $\|a\|\le\|b\|$, its orthogonal component has length at least $\|b\|/\sqrt2$. The complex determinant has magnitude $\sqrt Q$, as seen on the basis $((m-i,0),(-At^j,1))$. Consequently both reduced vectors have length at most $\sqrt{2Q}/\|a\|\le \sqrt{2Q}/R_0$ on the surviving slopes. For $v=k a+s b$ to represent the physical totals it must have length at least $m/(2t)$, which proves the coefficient bound.

Centering $A$ modulo $Q$ and then taking centered base-$t$ digits recovers $g$ and its optimum in polynomial bit time. In particular they show that even adaptive queries restricted to quasipolynomial origin-centered coefficient boxes in these bases can miss *every* minimum. The argument imposes no obstacle to moving the search center using the written slope. It proves exponential lower bounds on rotated Gaussian shortest lengths. The fixed screening condition $M_*/Q\ge1/16$ from the finite real-Gauss study is stronger and is not established for this ensemble. Small projective subfield rows also give a different algorithm using cyclic states. [Real-Gauss panel](BALANCED_SLOPE_ACQUISITION.md) · [Subfield row algorithm](../../../SUBFIELD_HEIGHT_CYCLE_CVP.md)
