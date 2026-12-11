# How long must an isometric port block be?

Alexander Kolpakov

Consider the exact integer monic cycle produced by the fixed-rank compiler. Its length is a power of two \(n\ge2\). Write \(D\) for the number of integer coordinates at one physical site, so \(D=3\) for the unary compiler and \(D=4r\) for its rank-\(r\) construction with \(r>1\). The two scalar readings of a site \(w\) are \(aw\) and \(bw\), where \(a=-(\gamma,c)\) and \(bw=x\) is its first coordinate. The matching is \(aw_i=bw_{i-1}\), with \(w_{i+n}=-w_i\). The grade is \(\sum_i\|w_i\|^2\). [Monic compiler and its guard](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md)

Double each site, using the ordered input and output readings
\[
    (au,bv),\qquad (bu,av)
\]
on \((u,v)\). The first arm traverses the original cycle and the second arm its reversal. The doubled lattice is consequently the orthogonal sum of two isometric copies of the original. Let \(\Lambda_\ell\) consist of the integral doubled blocks of \(\ell\) consecutive sites that satisfy every internal match. Let \(A,B\) give the input and output readings at its two ends and \(G\) its actual sum-of-squares form. Each arm has \(\ell-1\) independent scalar equations, by inspecting the end coordinate rows successively. Thus
\[
                d=\operatorname{rank}_{\mathbb Z}\Lambda_\ell
                  =2\big((D-1)\ell+1\big).
\]

**Block-length bound.** Take \(h\ge1\) phases with \(h\ell\le n\). At each phase allow an arbitrary symmetric two-by-two endpoint price \(\Psi_j\), indexed modulo \(h\), and require positive definiteness on the real block span of
\[
             H_j=G+A^{\mathsf T}\Psi_j A-B^{\mathsf T}\Psi_{j+1}B .
\]
Suppose there are integral lattice isomorphisms \(J_j:\Lambda_\ell\to\Lambda_\ell\) which satisfy
\[
             J_j^{\mathsf T}H_{j+1}J_j=H_j,
             \qquad A J_j=B .
             \tag{1}
\]
Then
\[
             d\ \ge\ \frac{n}{\gcd(2n,h\ell)},\qquad
             \ell\ \ge\ \sqrt{\frac{n}{2Dh}} .
             \tag{2}
\]
In particular, one uniform transition needs \(\ell\ge\sqrt{n/(2D)}\), and two alternating transitions need \(\ell\ge\sqrt{n/(4D)}\). These bounds hold on every output of the indicated compiler. A simultaneous change of coordinates at each shared cut gives the same condition after pullback. At a single doubled site the site swap \(S\) and the boundary swap \(P\) give \(B=P A S\). Gauging successive cuts by \(P^i\) makes the two ports of **each site** interchangeable. Equation (1) requires an isometry from the output of one block to the input of the **next** block in their shared coordinates. [Uniform solver and doubled construction](REVERSIBLE_PORT_CYCLES.md)

### Cost of a transported block

Work in a lattice basis of the real block span. Equation (1) gives
\(A H_{j+1}^{-1} A^{\mathsf T}=B H_j^{-1} B^{\mathsf T}\). Taking traces and summing the endpoint terms gives
\[
             \sum_{j=0}^{h-1}\operatorname{tr}
                         \big(H_j^{-1}(G-H_j)\big)=0 .
\]
Consider the positive matrices \(H_j^{-1/2}GH_j^{-1/2}\) together. At most \(4h\) eigenvalues differ from one because each perturbation has rank at most four. Those eigenvalues sum to their count by the trace identity, so every eigenvalue is at most \(4h\). In particular \(G\preceq4h H_j\) for all \(j\).

Let \(\mu\) be the true monic first grade and take a minimizing word \(w\) in the forward arm with the reverse arm zero. Write \(U_i\) for its doubled \(\ell\)-site block starting at \(i\), using the signed extension across the seam. Then \(BU_i=AU_{i+\ell}\). Every actual site occurs in \(\ell\) windows and the endpoint prices cancel on summing over the \(n\) starts and all \(h\) phases. Quadratic prices agree on opposite port values at the signed seam. Hence some \(U_i\) and \(j\) satisfy
\[
                        H_j[U_i]\le \ell\mu/n .
\]
Successive maps in (1) preserve this cost and join their transported blocks exactly. Their \(h\)-fold product \(T\), starting at phase \(j\), is an integral automorphism preserving \(H_j\). Its order is finite since the isometry group of a positive definite lattice is finite. After \(h\operatorname{ord}(T)\) blocks the starting block recurs with the same sign. This produces an ordinary periodic trajectory of \(h\ell\operatorname{ord}(T)\) sites. Every one of its blocks has actual squared cost at most \(4h\ell\mu/n\le4\mu\).

### Applying the arithmetic guard at each site

The compiler starts from \(V=\mathbb Z^{rn}+\mathbb Z u/m\) with odd \(m>1\). Its scale gives \(\mu(V)<1/4\). In the integer numerator \(mV\), the first track advances by a unit \(\xi\bmod m\) at every site, with \(\xi^n=-1\bmod m\), and the first track multiplier is a unit. The monic isometry multiplies numerator grades by \(\alpha\) through the guarded level \(L=\alpha m^2\). Therefore \(\mu=L\mu(V)<L/4\). A winner has a nonzero common residue label, since every nonzero zero-label numerator has grade at least \(m^2\). All its first-track coordinates are nonzero modulo \(m\). [Cyclic scale and nonzero minimum](SAME_RANK_CYCLIC_CUBE.md#recovering-the-original-shortest-word) · [Unit first-track recurrence](ONE_DELAY_DYADIC_FIRST_MINIMUM.md#the-local-equations-for-a-cyclic-numerator)

Each transported forward site now has Euclidean norm below \(\sqrt L\). Its predecessor's first coordinate is below \(\sqrt L\) in absolute value as well, including at the join from the last block back to the first. For each individual packed residual at this site, the sum of its absolute monomial coefficients times \(\sqrt L\) is strictly below half the compiler radix. The actual scalar port match imposes the zero packed equality there, so reduction modulo the radix and successive exact divisions force each signed digit to vanish. The first such equality implies \(x_{i+1}\equiv\xi x_i\bmod m\). This uses only the site and predecessor bounds, even if the total cost of the repeated trajectory exceeds \(L\). [Individual residuals and radix choice](UNIT_LAG_INTEGER_KERNEL_FIRST_MINIMUM.md#one-equality-through-the-entire-cap)

Take a first-track coordinate \(x\) of the original starting block. Its effective modulus \(m'=m/\gcd(m,x)\) is odd and exceeds one. The order of \(\xi\bmod m'\) is exactly \(2n\), since \(2n\) is a power of two and \(\xi^n=-1\ne1\bmod m'\). Returning to \(x\) therefore forces \(2n\mid h\ell\operatorname{ord}(T)\). Write \(g=\gcd(2n,h\ell)\). The power of two \(2n/g\ge2\) divides the order of \(T\). Some eigenvalue of this finite-order rational matrix has order divisible by \(2n/g\). Its cyclotomic polynomial has degree at least \(\varphi(2n/g)=n/g\). This proves the first inequality of (2). Now \(d\le2D\ell\) and \(g\le h\ell\) give the second.

### The unchanged metric and the exact half-cycle

In the original metric one can test a simpler obstruction at every block length. Put \(a_0=\|a\|^2,\ b_0=\|b\|^2,\ c_0=a\cdot b\). For \(\ell>1\) the constraint normals in the forward block have tridiagonal Gram \(Q\) with diagonal \(a_0+b_0\) and adjacent entries \(-c_0\). Restricting the starting functional \(a w_0\) to the block subtracts \(c_0^2(Q^{-1})_{11}\) from its squared dual norm. Restricting the last functional \(b w_{\ell-1}\) subtracts \(c_0^2(Q^{-1})_{\ell-1,\ell-1}\). Reversal of \(Q\) makes these equal. Thus the two squared port norms still differ by \(a_0-b_0\), also for \(\ell=1\). The reverse arm exchanges the norms. Whenever \(a_0\ne b_0\), the ordered dual port Grams of the doubled block differ for every \(\ell\), precluding (1) with the unchanged metric.

At \(\ell=n/2\), pairing \(w_i\) with \(w_{n-1-i}\) yields a doubled open path with input \((s,-s)\) and output \((t,t)\). Unfolding preserves all integer words and their grades. If \(K_\ell^e(s,t)\) is the minimum open forward cost with physical nonzero flag \(e\), the full answer is the minimum of \(K_\ell^e(s,t)+K_\ell^{e'}(t,-s)\) over the common integers \(s,t\) and flags with \(e\lor e'=1\). The rank bound concerns acquisition by the exact adjacent isometries and endpoint prices in (1).
