# An exact graph quotient with a prescribed circle phase

Alexander Kolpakov

For every rational positive definite \(D\)-dimensional Gram matrix \(G\), deterministic polynomial bit time produces a weighted connected graph on \(D+2\) vertices, its positive definite grounded Laplacian \(H\), and an integer surjection \(M:\mathbb Z^{D+1}\to\mathbb Z^D\) with primitive kernel generator \(h\). The quotient by the **real** fiber has exactly the original metric:
\[
             \min_{y\in\mathbb R^{D+1}:\,My=x} H[y]=G[x].
\]
For integral \(x\), its integral lifts have a prescribed phase \(\ell x\bmod1\) on a finite circle. If \(t\) is a named phase, the actual translated graph energy on the fiber is
\[
       \min_{z\in\mathbb Z^{D+1}:\,Mz=x} H[z-th]
          =G[x]+\Delta^2\operatorname{dist}(\ell x-t,\mathbb Z)^2.       \tag{1}
\]
We give a dyadic phase with balanced radix decoding and an odd-modulus phase on which a supplied dyadic mark acts as multiplication. The lattice, graph and phase parameters have polynomial bit length. The numerical circle order and the scale \(\Delta\) can be large.

Sloane, Vaishampayan and Costa approximate arbitrary lattices by projections of a cubic lattice. An earlier construction uses their unit-minor matrix and a small positive penalty to transfer exact SVP to an identity-minus-rank-one form. The present graph realizes the full quotient Gram exactly and allows a prescribed arithmetic phase. Earlier same-rank coefficient constructions prepare a cyclic quotient for a different physical metric. [Projection of the cubic lattice](https://arxiv.org/abs/1004.3072) · [Earlier soft-direction reduction](DIAGONAL_LOW_RANK_MINIMIZATION.md) · [Same-rank coefficient quotient](SAME_RANK_CYCLIC_CUBE.md)

## Exact quotient and a rational margin in the graph cone

Let \(N=D+1\) and use the grounded reference Laplacian \(H_0=I_N-\mathbf1\mathbf1^{\mathsf T}/(4N)\). Its off-diagonals are \(-1/(4N)\), its row sums are \(3/4\), and \(3I/4\preceq H_0\preceq I\). Put \(P=(H_0^{-1})_{1:D,1:D}\). With two lower Cholesky factors choose lower triangular \(C\) with positive diagonal and \(CPC^{\mathsf T}=G^{-1}\). Take an integer \(U\ge\max(2,\|G\|,\|G^{-1}\|)\), where all matrix norms in the estimates are Euclidean operator norms; rational entrywise bounds suffice. Then \(\|C\|\le\sqrt U\).

Choose the integer \(T=\lceil 2^{14}N^2 U^5\rceil\). In a \(D\)-by-\(N\) matrix \(M\), approximate \(T[C,0]\) on and below its diagonal by integers within one, put ones on the first superdiagonal and zeros further to the right. Rational \(LDL^{\mathsf T}\), rational square-root isolation and rounding suffice: compute entries of \(C\) to absolute error \(1/(4T)\). The pivot ratios and entries of the rational unit-triangular factors have polynomial bit length, so this accuracy costs polynomial bit time. We have \(\|M/T-[C,0]\|\le2N/T\). The last \(D\) columns form a unit lower triangular matrix \(M_*\). Take the integer section \(Sx=(0,M_*^{-1}x)\), choose the integer kernel column \(h=(1,-M_*^{-1}M_{:,1})\), and put \(c=e_1^{\mathsf T}\). Thus \(MS=I,\ Mh=0,\ cS=0,\ ch=1,\ [S,h]\) is unimodular.

Write \(S_0=(M H_0^{-1}M^{\mathsf T})^{-1}\), \(a_0=h^{\mathsf T}H_0/H_0[h]\), and \(\rho=H_0[h]\). Orthogonal projection gives the rational identity
\[
                 H_0=M^{\mathsf T}S_0 M+\rho a_0^{\mathsf T}a_0.
\]
In fact the \(H_0\)-orthogonal minimal lift of \(x\) is \(H_0^{-1}M^{\mathsf T}S_0x\), and the remaining component of any \(y\) is \((a_0y)h\). Correct the quotient by setting
\[
 H_* = T^2 H_0 + M^{\mathsf T}(G-T^2 S_0)M
      = M^{\mathsf T}GM+T^2\rho a_0^{\mathsf T}a_0.
\]
For \(E=T^{-2}M H_0^{-1}M^{\mathsf T}-G^{-1}\) the rounding bound gives \(\|E\|\le16NU/T\le1/(2U)\). Hence \(\|T^2 S_0-G\|\le 2U^2\|E\|\). Using \(\|M/T\|\le2U\) gives
\[
             \|H_*/T^2-H_0\|\le128NU^5/T\le1/(128N).
\]

Write \(\ell_0=a_0S\). Every normalized row with \(ah=1\) is \(a=c+\ell M\), and \(a_0=c+\ell_0M\). Choose a rational \(\ell\) such that
\[
                 \|(\ell-\ell_0)M\|\le1/(256N\|h\|).
                 \tag{2}
\]
Use
\[
       H=M^{\mathsf T}GM+\Delta^2 a^{\mathsf T}a,\qquad
       \Delta^2=T^2\rho.
\]
For \(d=a-a_0\), the additional normalized operator error is at most \(2\|h\|\|d\|+\|h\|^2\|d\|^2\), since \(\rho\|a_0\|=\|H_0h\|\le\|h\|\). Thus \(\|H/T^2-H_0\|<1/(32N)\): every off-diagonal is strictly negative and every row sum is positive. These entries specify positive edge weights, with the row sums on the edges to ground. The graph superbase is the given basis and its negative sum. Real fiber optimization sets \(ay=0\); on \(z=Sx+jh,\ j\in\mathbb Z\), one has \(az=\ell x+j\), proving (1). All matrices, including the integer section and primitive kernel, have polynomial bit size by the minor bounds for \(M\). This operator margin is also an exact, checkable tolerance for the phase program.

## Programming the phase by radix digits

Let \(W\) be any nonsingular integral \(D\)-by-\(D\) matrix and let \(B>0\) be a supplied squared cap. We program a unit \(\lambda\bmod q\) so that
\[
          \ell x\equiv \lambda\,\rho_b(Wx)/q\pmod1,\qquad
          \rho_b(y)=\sum_{j=0}^{D-1} b^j y_{j+1}.                      \tag{3}
\]
Take \(b=2^s\), with \(s\) a sufficiently large power of two, and either \(q=b^D\) or \(q=b^D+1\). First approximate the \(D\) fractional parts of the raw target row \(d_0=\ell_0 W^{-1}\). Put \(\lfloor b\{d_{0,j+1}\}\rfloor\) in digit \(D-1-j\) of an integer \(0\le\lambda_0<b^D\). The fractional parts of \(\lambda_0 b^j/b^D\) differ from the targets by at most \(1/b\) on the circle. Replacing the denominator by \(b^D+1\) costs at most another \(1/b\), since \(0\le j<D\).

For \(q=b^D\), make \(\lambda_0\) odd by an adjustment of at most one. For \(q=b^D+1\), one can search consecutive integers from \(\lambda_0\), testing gcd with \(q\). Iwaniec's Jacobsthal bound implies the first unit occurs within \(O((1+\log q)^2\log^2(2+\log q))\) trials, without factoring \(q\). In the fixed-rank marked use below there is an elementary bound. Write \(D=rn\) with \(n\) dyadic. Each prime \(p\mid q\) has \(p\ge2sn+1\), since the 2-part of \(\operatorname{ord}_p(2)\) is twice the 2-part of \(sD\). Hence
\[
    \sum_{p\mid q}1/p\ \le\
    \frac{\log q}{(2sn+1)\log(2sn+1)}<1/4
\]
for sufficiently large \(s\) at fixed \(r\). In \(4(1+\lceil\log_2q\rceil)\) consecutive integers the fraction of nonunits is then less than \(1/2\), by adding at most one boundary hit per prime. [Jacobsthal bound](https://doi.org/10.1515/dema-1978-0121) · [Earlier use for unshifted rays](rounded-ray-jumps/README.md)

With the unit \(\lambda=\lambda_0+j_0\bmod q\), choose each entry \(d_{j+1}\equiv\lambda b^j/q\bmod1\) nearest the corresponding real entry of \(d_0\). Thus \(\|d-d_0\|_\infty\le (2+|j_0|)/b\). Set \(\ell=dW\). This proves (3); it gives (2) as soon as \(\sqrt D\|W\|\|M\|(2+|j_0|)/b\le1/(256N\|h\|)\). If needed double \(s\) and recompute. Since \(|j_0|\) is polynomial in \(1+sD\), the final \(s\), and hence \(\log q\), is polynomial in the written bit length. The test itself may use rational norm upper bounds.

Increase \(b\) at the same time to exceed \(4(1+C_B)\), where \(C_B\) bounds \(\max_j |(Wx)_j|\) on \(G[x]\le B\); for example round up the largest \(\sqrt{B(WG^{-1}W^{\mathsf T})_{jj}}\). Then \(|\rho_b(Wx)|\le C_B(b^D-1)/(b-1)<q/2\). From a named numerator \(t=q\ell x\bmod q\), multiply by \(\lambda^{-1}\), center modulo \(q\), and recover the balanced digits by successively reducing modulo \(b\), centering and dividing by \(b\). The strict digit bound removes half-digit ties. Apply \(W^{-1}\) and check integrality and energy. This costs polynomial bit time and is unique through the cap. Even if the image of the circle map is a proper subgroup, one still works with its actual numerator modulo \(q\). Its index is the gcd of \(q\) and the entries of \(q\ell\). All phase calculations use rational data.

## The mark on the quotient and on the circle

Let \(K=\mathbb Q(\zeta_{2n})\), and let \(J\) present multiplication by \(\zeta=\zeta_{2n}\) on a rank-\(r\) projective \(O_K\)-module, \(D=rn\). The isomorphism \(\mathbb Z^N/\mathbb Zh\to L\) induced by \(M\) transports the given mark at its original physical cost. The construction asks only for an action on this quotient.

For a scalar action on the **numerator** in (3), take \(q=b^D+1\). Identify the rational module with \(K^r\) by successively choosing \(r\) written words with independent \(K\)-orbits, using rational Gaussian elimination on their signed powers. In these coordinates clear a common denominator, giving an injective integral matrix \(W\) with finite-index image in the coefficient lattice \(O_K^r\). It intertwines \(J\) with the ordinary signed shift on each track. Interleave the \(r\) tracks of powers \(0,\ldots,n-1\). A signed shift now multiplies the evaluation \(\rho_b\) by \(b^r\) modulo \(q\), because \(b^{rn}\equiv-1\pmod q\). Therefore
\[
               q\,\ell Jx\equiv b^r\,q\,\ell x\pmod q .
\]
Every nonzero phase has orbit size \(2n\): the residual modulus of any nonzero phase is odd and greater than one, and the \(n\)th power of \(b^r\) there is \(-1\). No coprimality between \(q\) and \([\mathbb Z^D:WL]\) is necessary. Rational chart construction, denominator clearing, radix programming and decoding have deterministic polynomial bit cost; freeness of the written integral module is unnecessary.

For \(q=b^D\), the phase instead records the parity of the first raw coordinate, since \(\lambda\) is odd. A cyclic image of order divisible by four cannot carry a scalar action of an even-degree dyadic mark: a putative unit \(j\) would have \(j^n=-1\bmod4\), whereas every odd square is \(1\bmod4\). This distinction leaves the isometry on the quotient intact.

There is a deterministic menu of at most \(r\) dyadic charts such that every ordinarily primitive source word has an odd numerator in one chart after a signed rotation. The projective module modulo 2 is free of rank \(r\) over the local ring \(O_K/2=\mathbb F_2[u]/(u^n)\), \(u=\zeta-1\). Its ordinary binary dual with the transposed action is free of the same rank: on each ring copy the coefficient of \(u^{n-1}\) in a product gives a perfect binary pairing. Reduce the transposed mark modulo 2 and take \(r\) rows whose classes form a basis of the quotient by \(u\) using binary linear algebra. Their rotations span the entire binary dual by the nilpotent filtration. Lift each row with entries zero or one to an ordinarily primitive integral row, and complete it to a unimodular coordinate change \(W\) having this first row. For \(x\notin2L\), some row pairs oddly with some \(J^j x\). On its chart (3) gives an odd numerator and thus a generator of the dyadic circle. This also supplies physical parity characters on the quotient independently of how a graph search implements a parity restriction.

## Scoring a named phase with a physical odd character

At any rational \(t\) and supplied nonzero binary character \(\chi\) on the quotient, minimize \(H[z-th]\) subject to \(\chi(Mz)=1\). First find any ordinary closest lift \(z_0\) to \(th\). Return it if its projected character is odd. Otherwise write \(z-z_0\) for an arbitrary feasible competitor as a sum of nested superbase levels: express its integral potential with minimum zero on the full set of vertices and sum indicators of successive upper level sets. The inner products of different levels are nonnegative because their differences on each graph edge have the same weak sign. Each separate level has nonnegative objective increment at \(z_0\) by closestness. At least one level has odd projected character, so keeping just that level yields an odd competitor of no greater cost. Consequently a best odd competitor has the form \(z_0\) plus a single subset sum of the superbase.

On the full graph vertex set the increment for that subset is its weighted cut plus a modular (linear) vertex cost. Odd character means odd cardinality of its intersection with the vertices of character one, where a superbase vertex has the character of its projected lattice word. This is submodular minimization with one fixed modulus-two congruence and has deterministic polynomial cost after clearing rational cost denominators. Thus the nonzero-projection score for a named character and phase has polynomial bit cost. At the exact phase of a shortest \(x\) with \(\chi(x)=1\), that \(x\) pays no penalty and every feasible projected word is nonzero. Every optimal response therefore projects to an original shortest word. [Graph closest vectors](https://arxiv.org/abs/1405.7014) · [Nägele, Sudakov and Zenklusen, submodular minimization under congruency constraints](https://arxiv.org/abs/1707.06212)

At a grid phase \(t=j/q\), a wrong numerator incurs a squared penalty of at least \(\Delta^2/q^2\) in (1). More generally, if \(d_GG\) and \(d_\Delta\Delta^2\) are integral, all the lifted energies at that phase are multiples of \(1/(d_Gd_\Delta q^2)\). These are explicit separation bounds with polynomially many precision bits. The kernel scale and the number of candidate phases are charged separately from the bit cost of this construction. A supplied affordable phase can be decoded, and its rotations on the odd grid can be computed exactly. Choosing a phase of an original shortest orbit remains a separate search.

An exact rational check used \(G=\left(\begin{smallmatrix}5&-3\\-3&2\end{smallmatrix}\right)\), \(J=\left(\begin{smallmatrix}3&-2\\5&-3\end{smallmatrix}\right)\), and \(W\) interchanging the two coordinates. Here \(J^2=-I\), \(J^{\mathsf T}GJ=G\), and the known word \((1,1)\) attains the integral minimum one. With \(U=8\), the construction used \(T=4831838208\), \(b=2^{128}\), \(q=2^{256}\). Exact arithmetic verified all graph signs, \((MH^{-1}M^{\mathsf T})^{-1}=G\), an odd numerator for that word, balanced digits \((1,1)\), and translated energy one at its supplied phase. This checks the compiler and named-phase readout on this instance.

On the odd circle the explicit order calculation gives a bounded-error quantum search cost. For a physical threshold below the supplied cap, mark a label if balanced decoding returns a verified nonzero integral word through that threshold and re-encoding reproduces the label. There are either zero accepted labels or at least \(2n\), since all rotations encode distinctly. The actual numerator subgroup can replace the full circle: its order \(m\) and indexing by multiples of its index follow from the gcd computation above. Polynomial-bit arithmetic makes a uniform register over this range and a reversible acceptance circuit, or one can pad to the next power of two and reject padding. With the promised lower bound on the positive multiplicity, quantum search costs \(O(1+\sqrt{m/(2n)})\) queries at constant error, including a negative decision. Bisection over integral source grades after denominator clearing and logarithmic error amplification give a checked shortest word with high probability and polynomial bit overhead. This charges selection on every input. The size of the numerator subgroup can still exceed every quasipolynomial in the dyadic degree. [Boyer, Brassard, Høyer and Tapp, quantum search with unknown multiplicity](https://arxiv.org/abs/quant-ph/9605034)
