# The modular energy of one word with prescribed integer readings

Alexander Kolpakov

Let \(L\) be an integral unimodular lattice of dimension \(D\), with squared norm \(q(x)=\langle x,x\rangle\). Prescribe \(s\) independent rational linear readings \(Ax=y\) exactly. Clearing denominators and applying integer linear algebra either detects infeasibility or gives the fiber \(x_0+K\), where \(K=L\cap\ker A\) is primitive of rank \(d=D-s\). For any integer \(M\ge1\) define the finite probability

\[
 P_M(j)=M^{-d}\#\{k\in K/MK:q(x_0+k)\equiv j\pmod M\}.
\]

**Exact decision.** Suppose \(D-2s\ge6\). For odd \(M\) every residue occurs. For even \(M\) a residue occurs exactly when its parity occurs on the fiber. In a basis of \(K\), parity varies if and only if at least one basis vector has odd norm, since \(q(x_0+k)\equiv q(x_0)+q(k)\pmod2\). This gives a deterministic polynomial-bit decision from the written input without factoring \(M\). Compatible congruences on this same squared norm combine by generalized CRT. One integer word in the exact fiber witnesses their joint modular feasibility. The word's physical energy can be large.

**Counts.** Put \(K_0=\{k\in K:q(k)\equiv0\pmod 2\}\) and \([K:K_0]=2^\epsilon\), with \(\epsilon\in\{0,1\}\). For a feasible parity define the baseline mass

\[
 U_M(j)=\begin{cases}1/M&M\text{ odd},\\2^{1-\epsilon}/M&M\text{ even}.\end{cases}
\]

An infeasible parity for even \(M\) has mass zero. For odd \(p\), let \(v_p\) be the rank of the Gram of \(K\) modulo \(p\). Let \(v_2\) be the rank of the Gram of \(K_0\) in its own basis modulo two. Then

\[
 v_p\ge D-2s\quad(p\text{ odd}),\qquad v_2\ge D-2s-2\epsilon.
\]

Indeed, \(K/pK\) injects into the nonsingular \(L/pL\) by primitivity, and a codimension-\(s\) subspace has radical of dimension at most \(s\). At two, the image of \(K_0\) in \(L/2L\) has codimension \(s+\epsilon\), and the Gram on \(K_0/2K_0\) is the pullback of the restricted pairing to that image. This pairing is alternating on the image.

For \(p^a\parallel M\) take \(a'=a\) at odd primes and \(a'=a-1\) at two. With an empty sum interpreted as zero, set

\[
 E_p=\sum_{b=1}^{a'}\varphi(p^b)p^{-bv_p/2}
 \le \frac{1-1/p}{p^{v_p/2-1}-1}.
\]

Then on every compatible residue

\[
 \prod_{p\mid M}(1-E_p)\ \le\ P_M(j)/U_M(j)\ \le\ \prod_{p\mid M}(1+E_p).
\]

For odd \(p\) the integral polynomial on a basis of \(K\) is \(f(k)=q(x_0+k)\), with polar matrix twice the Gram. For even \(M\), first choose the prescribed parity on the fiber, at cost exactly \(2^{-\epsilon}\). Let \(x_1\) be a lift with that parity. In a basis of \(K_0\) use

\[
 f(k)=\big(q(x_1+k)-q(x_1)\big)/2
      =\langle x_1,k\rangle+q(k)/2 .
\]

This has integral polynomial coefficients and polar matrix the Gram of \(K_0\). The target is \((j-q(x_1))/2\bmod 2^{a-1}\). Conditional sampling gives the uniform input needed for this polynomial, since \(2^aK\subseteq2^{a-1}K_0\). The odd prime components retain their uniform input by CRT.

For a primitive character \(\chi\) of order \(p^b\), square \(|\mathbb E_k\chi(f(k))|\) and change variables from two inputs to one input and its increment \(h\). Averaging the input kills every increment except those in the kernel of the polar matrix modulo \(p^b\). A rank-\(v_p\) unit minor bounds that kernel fraction by \(p^{-bv_p}\). The bound on each character is therefore \(p^{-bv_p/2}\), independent of the affine linear term. Fourier inversion by character order gives \(E_p\), and CRT multiplies the prime-power probabilities. Under \(D-2s\ge6\), all \(E_p<1\), proving the decision, including at two when \(v_2=4\).

In particular, with \(v=D-2s-2\epsilon\ge6\), the relative error is \(O(2^{1-v/2})\) with an absolute constant independent of the modulus, the coefficients of the readings and the particular feasible fiber. This follows by summing \(p^{1-v/2}\) over all primes and bounding the product by an exponential. A nonnegative gate on several grade residues has the same bound relative to the gate under each prefix's own parity-conditioned baseline. At a fixed cut and single grade, likelihood sampling with modular counts has this bound after normalization among compatible prefixes. Both probabilities have denominator dividing \(M^d\), so exact arithmetic can resolve their small deviations with \(O(1+d\log M)\) bits. A physical cutoff inside the character sum changes the calculation. [Quadratic gates with a physical cutoff](TWISTED_SHELL_AND_QUADRATIC_WALKS.md) · [Modular phase readouts](MODULAR_PHASE_READOUT_AUDIT.md) · [Local densities for a prescribed large shell](PRESCRIBED_SHELL_ORTHOGONALITY.md)

## Exact counts when the modulus is factored

At a modulus coprime to the discriminant of \(K\), the exact distribution also has a simple dependence on the readings. Write the fiber polynomial as \(z^t C z+2b^tz+c\) in a basis of \(K\). The shift \(z\mapsto z+C^{-1}b\bmod M\) is valid even for even \(M\). It translates the homogeneous grade distribution by \(c-b^t C^{-1}b\bmod M\), which is exactly the real minimum completion energy reduced modulo \(M\). Thus at a fixed cut even exact counts at every such modulus give identical outputs on prefixes with the same real minimum completion energy. Primes dividing \(\det C\) can retain more information about the affine shift.

There is a deterministic polynomial-bit algorithm for the exact probability on every integral quadratic fiber, including fibers of small residual rank. Given the prime powers in \(M\), apply CRT. For one such power let \(F(z)=q(x_0+Kz)-j\), with \(Kz\) denoting its written basis map. The recursion applies to any integral quadratic polynomial. In residual dimension zero test the constant directly. Return one at exponent zero. At exponent \(a\ge1\), compute the number \(N\) of roots in \(\mathbb F_p^d\) and the subset \(S\) of these roots with zero formal gradient.

Both computations use field linear algebra. At odd \(p\), diagonalize, sum out a nonzero radical linear term uniformly, or complete the square on the nonsingular block. For diagonal block rank \(v>0\), determinant \(d_0\), and shifted target \(t\), the number on the block is \(p^{v-1}+p^{(v-2)/2}\chi((-1)^{v/2}d_0)(p\mathbf 1_{t=0}-1)\) for even \(v\), and \(p^{v-1}+p^{(v-1)/2}\chi((-1)^{(v-1)/2}d_0t)\) for odd \(v\). Here \(\chi\) is the quadratic character extended by zero. Both formulas follow by Fourier inversion and the one-variable Gauss sum. At two, split the alternating polar matrix into symplectic planes and its radical. A nonzero radical linear term again gives uniform values. Otherwise multiply the Walsh sums of the individual planes, evaluating each plane on its four inputs and including the constant once. Rank zero is a linear or constant test. The formal gradient equations cut out an affine space on which the quadratic is constant at odd primes and affine-linear as a function at two. Thus \(S\) itself is empty or one computable affine space.

Each nonsingular root supplies conditional probability \(p^{1-a}\) by lifting the next digit with a nonzero derivative. The combined contribution is \((N-|S|)p^{-d}p^{1-a}\). If \(S\ne\varnothing\), write its whole integral preimage as \(r+B\mathbb Z^d\), using systematic coordinates for the affine space and multiples of \(p\) on pivot coordinates. Add \((|S|/p^d)\) times the answer for \(F(r+Bz)/p\) at exponent \(a-1\). Coefficientwise divisibility also holds at two. The constant and every linear coefficient vanish modulo \(p\) by singularity at \(r\). Evaluations at the basis vectors and their pairwise sums then give divisibility of every quadratic coefficient. Sampling uniformly on this preimage gives the required conditional law. There is at most one recursive call per digit. The entries of \(r,B\) can be chosen of magnitude at most \(p\), so the coefficient bit size grows by \(O(\log(2d)+\log p)\) per digit. The probability denominator divides \(p^{ad}\). For \(M>B\), summing over grades \(1,\ldots,B\) costs \(B\) such evaluations. On the integral unimodular sources, Minkowski gives the numerical first-minimum bound \(B=D\), so this entire untruncated modular gate is polynomially priced for a factored modulus. Imposing \(q(x)\le j\) on its integer lifts requires an additional test.

## A last-empty grade with many surviving prefixes

Take a rational orthogonal cut \(U\) of dimension \(s\ge1\) in the full Euclidean span of \(L\). Write \(P=\pi_U L\), \(\mu=\lambda_1(L)^2\) and \(\delta=\lambda_1(L)\lambda_1(L^\#)\). Every even prefix in \(2P\) has a lift in \(2L\), hence passes every even grade congruence. Also \(P^\#=L^\#\cap U\). Minkowski's theorem gives \(\operatorname{covol}(P)\le(\sqrt s/\lambda_1(L^\#))^s\). Averaging translates of the open ball of radius \(\lambda_1(L)/4\) against \(2P\) finds at least

\[
 (\delta/(4s))^s
\]

points in one translate, using the inscribed cube for the ball volume and \(\operatorname{covol}(2P)=2^s\operatorname{covol}(P)\). Subtract one of the points. Each resulting prefix has real minimum completion energy below \(\mu/4\). Each pairwise difference has length below \(\lambda_1(L)/2\), so the prefixes give distinct residues modulo \(L\cap U\). For \(\mu\ge3\) take the largest even integer \(j<\mu\). Every one of these prefixes passes the exact real relaxation for \(j\) and the joint integer congruence for \(j\) modulo every finite modulus when \(D-2s\ge6\). There is no physical word of that positive grade. On self-dual sources with \(\mu\ge cD\), choosing \(s\) a sufficiently small positive fraction of \(D\) gives exponentially many such states at every cut of that rank. This bound applies to a search that materializes the surviving states. A joint operation on the norm-bounded integer fiber remains open. [Physical cut-state counts](PHYSICAL_GLUE_TREE_COST.md) · [Exact two-sided cut objective](SPARSE_SYNDROME_FIRST_MINIMUM.md)
