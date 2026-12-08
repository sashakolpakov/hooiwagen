# A fixed first-digit branch has NP-hard coarse Gaussian mass

Let \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\), \(\pi=1-X\), and \(D=2n\). On the scalar graph
\[
 L=\{(u,v)\in R^2:v\equiv Hu\bmod QR\},
 \qquad \Theta_{\mathcal C}=\sum_{z\in\mathcal C}2^{-\|z\|^2},
\]
use the ordinary squared coefficient norm. The scalar \(u(1)\bmod2\) is well-defined on \(R\) and equals reduction modulo \(\pi\).

**Theorem.** An additive-\(3D\) approximation of \(\log_2\Theta_{\mathcal C}\) decides an NP-complete problem under a deterministic polynomial-time one-query reduction for either of the following input conventions.

* The query supplies a nonzero coset \(\mathcal C=c+\pi L\).
* The query uses the single fixed branch \(\mathcal C=\{(u,v)\in L:u(1)=1\bmod2\}\), with no supplied class representative or choice of parity functional.

In both cases \(Q=2^t=n^{O(1)}\), \(H\equiv1\bmod2R\), and the reduction can supply the entire first shell. That shell is contained in the even branch. Here \(Q\) is the polynomial numerical modulus of the base construction; the proof uses its base degree in the Gaussian tail estimate. [Base graph, source gaps, and precision bounds](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md) · [Leading exponent of the unconditioned punctured theta](LEADING_THETA_EXPONENT.md)

## Which first digit is tested

Use the triangular-grid Independent Set instance, target size \(k\), and source basis of the base construction. In its free coordinates \((x,y)\in R^2\) the squared energy is
\[
 F(x,y)=\|gx-T'y\|^2+\|K y/g\|^2,\qquad g=32+X+X^L
\]
where the exponent \(L\) in \(g\) is the dyadic grid side length. Denote the compiled integral matrix by \(M\); its columns are an \(R\)-basis of the actual output graph. On YES take an independent subset \(U\) of size exactly \(k\). The source word \((\mathbf1_U,1)\) has residue \((k\bmod2,1)\) modulo \(\pi\), since the first coordinate has exactly \(k\) ones. Thus the named coset may be given explicitly as
\[
     M(k\bmod2,1)+\pi L.
\]
It has index four as a translate of \(\pi L\), since \(R/\pi R=\mathbb F_2\) and the graph is free of rank two. Every word in this coset has odd tag \(y(1)\).

For the fixed physical bit, arrange that the alternating sequence of upper and lower shears for \(M\) has odd length. It already starts upper. If it ends lower, append an upper identity shear before rounding. The grid rule rounds its zero off-diagonal entry to a coefficient vector with odd numerator sum, with error at most one grid unit. The count of factors stays bounded and choosing the precision as in the base proof preserves its relative norm bound and polynomial numerical modulus. Modulo \(\pi\), each cleared upper factor is \(E_{12}\), and each cleared lower factor is \(E_{21}\), where \(E_{ij}\) are matrix units. The diagonal vanishes and the off-diagonal unit reduces to one. The odd alternating product is \(E_{12}\); the fixed final left shear adds the first row to the second. Thus
\[
       M\bmod\pi=\begin{pmatrix}0&1\\0&1\end{pmatrix},\qquad
       (u,v)=M(x,y)\ \Longrightarrow\ u(1)=v(1)=y(1)\pmod2 .
\]
The public branch contains the same YES witness and excludes \(y=0\). Its index is two. The \(2n\) signed rotations of \(M(1,0)\) constitute the first shell by the base proof and fail both query conditions.

## Mass separation at the fixed nome

Write \(C=N+1/2-k\), \(N=2^{20}(n+1)^2\), and let \(\lambda=Q/K\) be the scale in the base construction. A source YES witness just described has compiled squared grade at most \(\lambda(C+1/16)\). On a NO instance a signed-monomial tag gives source energy at least \(C+7/8-1/128\). Every other nonzero tag has squared coefficient norm at least two, giving source energy at least \(2K^2/34^2>N+2\). The multiplicative approximation changes energies through \(C+2\) by less than \(1/128\) in source units, and keeps higher energies above \(C+1\). Hence on NO every word in either branch has squared grade at least \(m=\lceil\lambda(C+3/4)\rceil\). No assumption on untagged competitors enters this bound.

For an integer \(m\ge4n\) the number of integral words at grade \(j\) is at most \((2\sqrt j+1)^{2n}\), and summing gives
\[
  \sum_{j\ge m}(2\sqrt j+1)^{2n}2^{-j}
       \le4(3\sqrt{m+1})^{2n}2^{-m}.
\]
The geometric-series proof in the base note applies. Its scale condition \(\lambda\ge10^4(n+1)\log_2(2+\lambda(C+2))\) ensures \(m\ge4n\) and the logarithm of this prefactor is at most \(\lambda/128\). Therefore
\[
 \begin{aligned}
  {\rm YES}:&\quad \log_2\Theta_{\mathcal C}\ge-\lambda(C+1/16),\\
  {\rm NO}: &\quad \log_2\Theta_{\mathcal C}\le-\lambda(C+3/4)+\lambda/128 .
 \end{aligned}
\]
Comparison with \(-\lambda(C+3/8)\) decides the instance after additive error \(3D\) on either side by the same scale condition. The branch is nonempty in both cases, and all thresholds and displayed input data have polynomial bit size.

The hard statistic prices one named part of the first-digit partition, or even the stated single-bit union. The unconditioned sum also includes the explicitly known shorter even words. A reduction that takes the maximum over branches need not ask for the mass of this losing branch, so this theorem supplies no hardness conclusion for the global first minimum or global punctured leading exponent.

There is a concrete way to skip the hard branch when searching these outputs. Given the supplied first word \(w=M(1,0)\), saturate its \(R\)-line in \(L\) by integer linear algebra, giving \(C_w=L\cap Kw\), with \(K\) here denoting the cyclotomic field. Orthogonal projection along \(C_w\) gives a rank-one module lattice in its real orthogonal complement. Its covolume is \(\operatorname{covol}(L)/\operatorname{covol}(C_w)\ge Q^n/\|w\|^n\), since the \(n\) independent rotations of \(w\) span a sublattice of \(C_w\). Every nonzero projected vector and its rotations likewise span a sublattice of the projection. Hadamard's bound therefore gives squared length at least \(Q^2/\|w\|^2\) for each such vector. On the constructed graphs \(\|w\|^2<Q\), by \(\|w\|^2/\lambda\le1026(1+\varepsilon)^2\) and \(Q/\lambda=K_{\rm tag}>1026(1+\varepsilon)^2\), where \(K_{\rm tag}=\ell^2\) and \(\varepsilon\) is the approximation error from (2) in the base proof. Thus any word outside \(C_w\) costs strictly more than this incumbent. The two hard branches are disjoint from \(C_w\), which can also be checked by intersecting the given integer congruences with a basis of the saturated line. This certifies their exclusion from a minimum search while leaving their own log masses unevaluated.

These particular branches also lose the mass comparison. On either answer, all their words have energy at least \(\lambda(1-\varepsilon)^2K_{\rm tag}^2/34^2>\lambda N/2\) by the nonzero tag. For \(m_0=\lceil\lambda N/2\rceil\) the same box and geometric tail bound gives branch mass at most \(2^{-m_0+\lambda/128}<2^{-\|w\|^2}\). The prefactor estimate follows from the scale condition (2), since \(N/2<C+2\). The word \(w\) belongs to a nonzero first-digit class, since its first free coordinate is one. Its class alone outweighs the hard branch on YES as well as on NO. For other graphs, ruling out shortest vectors in a class need not bound its total Gaussian mass this tightly.
