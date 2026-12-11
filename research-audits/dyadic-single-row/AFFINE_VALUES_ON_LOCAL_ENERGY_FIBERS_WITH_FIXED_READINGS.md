# Affine values on local energy fibers with fixed readings

Let $L$ be an integral unimodular lattice of rank $N$ with squared norm $q(x)=\langle x,x\rangle$. Impose $k$ independent integral linear equations with an integral solution, and write their common integral affine source as $A=z_0+K$. The direction $K$ is saturated in $L$. Set $K_e=\{w\in K:q(w)=0\bmod2\}$. Fix any integer grade $c$. Both the source and the extra condition $q(x)=c\bmod2$ on it are solved by ordinary linear algebra and integer normal forms, since $q\bmod2$ is linear. Assume $N-2(k+1)\ge12$.

Suppose first that the parity test has a solution $x_0$. For a rational affine function $\ell$ on $A_{\mathbb Q}$, the following conditions are equivalent.

1. There is a rational polynomial $F$ of some finite degree, integer-valued on the entire integral affine source, with $F-\ell$ a multiple of $q-c$ on $A_{\mathbb Q}$.
2. For every prime $p$, $\ell$ is integral on all points of $A_p=x_0+(K\otimes\mathbb Z_p)$ of exact grade $c$.
3. $\ell$ is integral on the single, explicitly computed affine lattice $x_0+K_e$.

When they hold, one of the two polynomials
\[
                             \ell,\qquad \ell+(q-c)/2
\]
already gives a lift in condition 1. Thus all degrees and all primes are covered by a polynomial-bit affine and quadratic calculation. There is no need for an integral point of *exact* grade $c$ or for knowledge of its minimum. In particular the result applies below the first positive grade and at the first grade.

### Local occupancy and the complete affine span

We use the integral hyperbolic-plane lemma for a primitive submodule cut out by $t$ independent linear equations in an integral unimodular ambient lattice when $N-2t\ge12$. It holds also for local equations over $\mathbb Q_p$. Indeed the kernel is saturated, and its reduction inside the nondegenerate ambient pairing has radical of dimension at most $t$. The kernel has a unimodular local summand of rank at least $N-2t$. At odd $p$ it contains a primitive isotropic vector with a hyperbolic partner. At two one takes primitive nulls in two disjoint unimodular subsummands of ranks at least five, selects a noncharacteristic null, and chooses a partner of even norm before making that partner null. This gives an integral pair $e,f$ with zero norms and pairing one. [Local plane lemma and its dyadic proof](SHORT_LINEAR_READINGS_ON_AN_OCCUPIED_FILTERED_TENSOR_SHELL.md)

At each prime take such a plane in $K_p$. Subtract the component of $x_0$ in this plane, leaving $x'$ perpendicular to it, still in $A_p$. The removed component has even norm at two, hence
\[
                          x_p=x'+e+\frac{c-q(x')}{2}f
\]
is an integral local point of $A_p$ of exact grade $c$. Take a fresh integral hyperbolic pair $e,f$ in $K_p\cap x_p^\perp$, now using at most $k+1$ equations. There is no real isotropy assumption in these two operations.

Let $D_p$ be the $\mathbb Z_p$-span of the differences of points of this local grade. It contains $e,f$ by comparison with $x_p+e,x_p+f$. For $w\in K_p$ perpendicular to the pair, assume $q(w)$ even at two, with no extra constraint at odd $p$. Then
\[
               x_p+w+e-\left(\langle x_p,w\rangle+q(w)/2\right)f
\]
also belongs to the local grade. Subtracting $x_p$ and the known plane directions puts $w$ in $D_p$. The hyperbolic plane splits integrally, and its norms are even at two. Conversely any difference $v$ of two points of equal grade satisfies $q(v)=-2\langle x,v\rangle$ for one of those points $x$. We obtain $D_p=K_p$ at odd $p$ and $D_2=(K_e)_2$. Also $x_p-x_0\in(K_e)_2$ at two by their common norm parity. Thus the local integral affine span is exactly the localization of $x_0+K_e$ at every prime.

Polynomial continuity and the density of $A$ in $A_p$ give $1\Rightarrow2$. The affine span at every prime gives $2\Rightarrow3$. For the converse, $\ell(x_0)$ is integral and the linear part of $\ell$ is integral on $K_e$. If $K=K_e$ no correction is needed. Otherwise $K/K_e$ has order two. On its other coset $\ell$ has a constant residue in $\{0,1/2\}$ modulo $\mathbb Z$. There $q-c$ is odd, so the stated choice of lift works on all of $A$.

If the affine equations are consistent but the grade parity is incompatible, $q-c$ is odd on all of $A$ and there is no local exact grade at two. The odd-prime construction still gives the full affine span $A_p$ at every odd prime. Exactly the rational affine functions that are integral at those odd primes can lift. In fact choose $a\ge0$ such that $2^a\ell$ is integer-valued on $A$. Then $(1-q+c)^a\ell$ is integer-valued on $A$ and specializes to $\ell$ modulo $q-c$. The exponent $a$ has a linear bound in the bit lengths of the affine values on a basis and an offset. Either parity case concerns polynomial lifts on an unbounded affine source. A function defined only on the finite global shell can satisfy additional identities.

### An application to an anchored suspension

The following applies to any polynomial tag whose restriction modulo the fixed readings and $q-c$ is $s x+v$, with known rational scalar $s$ and known vector $v$. Let $M$ be a lattice containing its polynomial values on the entire integral affine source. On the parity-compatible branch the lattice $M$ contains both $sK_e$ and $s x_0+v$. To see this, localize, apply continuity and the local affine span, then intersect all local lattices. The same proof works for a known linear map in place of the scalar. This gives an explicit source-side lattice of necessary differences, including when the finite global grade is empty.

For example let $a=q(u)$, $b(x)=\langle u,x\rangle$, and use $\Psi_1=x$, $\Psi_2=2b(x)x-q(x)u$, $\Psi_{h+1}=2b(x)\Psi_h-aq(x)\Psi_{h-1}$. This is the Chebyshev suspension proposed in the parallel discussion. On $b=1,\ q=c$, define $S_{-1}=0,\ S_0=1,\ S_j=2S_{j-1}-acS_{j-2}$. Direct substitution gives $s=S_{h-1}$ and $v=-cS_{h-2}u$. If $s=0$ the whole slice has the same tag. If $s\ne0$ its angular derivative is $s$ times the identity on $\ker b\cap x^\perp$, so the derivative of this tag itself is injective there.

In the latter case any supplied positive metric $H$ integral on $M$ restricts to an integral metric on $sK_e$. Find the outputs of $H$-norm squared at most one in $s x_0+v+sK_e$ by projecting $-(s x_0+v)$ onto the real span of $sK_e$ in the $H$ metric, subtracting the orthogonal squared distance from one, and calling the ordinary integral radius-one decoder at the resulting rational target. A negative remainder gives the empty list. Invert each listed tag by $x=(\Psi-v)/s$ and test the original equations and grade. All targets, projections and checks are in the written coordinates, and the list call uses ordinary dimension at most $N-k$. This transfers the readout for a supplied metric; finding one with a unit on a minimum-bearing slice remains an additional condition. [Integral affine list contract](../global-unconditional-audit-2026-12-06/ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md) · [Angular differential and its integrality premise](A_NONRADIAL_DIFFERENTIAL_TEST_ON_AN_OCCUPIED_GRADE.md)
