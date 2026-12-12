# Preparing a whole shortest-word orbit from one unmasked root histogram

At a first shell consisting of one signed-root orbit, second and fourth moments of the physical word recover every shortest word. All these moments can be priced from the **same unmasked histogram** of the full binary input transcript. The root model must price sums along at most four simultaneous modular progressions. Its required accuracy is independent of the prior mass of the first shell. A fixed number of distinct orbits also admits a deterministic readout.

## Paying for the moments

Use independent binary trial bits \(b_i\), a canonical signed or offset binary encoding with physical coordinates affine in the bits, and the unmasked additive score \(S=s_0+\sum_i d_i b_i\bmod P\) for an odd auxiliary prime \(P\). On the affordable interval the score equals the true energy of each valid word, with exactly one transcript per word. Price the unmarked histogram \(C\), find its least positive-energy occupied score \(e\) by exact interval counts, and read \(M=C(e)\). This procedure does not receive \(e\), its orbit count, a modulus-dependent phase, or a shortest word. [Full-input compilation and energy selection](FULL_INPUT_ROOT_READOUT.md)

For a set \(I\) of distinct bit indices, write \(\tau_d C(t)=C(t-d)\). The count at \(e\) weighted by \(\prod_{i\in I} b_i\) is

\[
 \left[\prod_{i\in I}\frac{\tau_{d_i}}{2}
               \sum_{j=0}^{P-1}(-1)^j\tau_{j d_i}\ C\right](e).
\]

Indeed each independent bit contributes a factor \(1+\tau_{d_i}\). The alternating sum is twice its inverse on the odd cycle, and fixing the bit to one adds its shift. Repeated appearances of the same bit collapse by idempotence. Split each \(j\) by parity. Each resulting term sums \(C\) at a modular affine function of \(|I|\) interval variables, retaining multiplicities. The mixed-difference representation prices these by adding \(|I|\) bounded variables and their affine wrap to its fixed-dimensional polynomial-weighted lattice sum. Thus for a fixed model dimension and fixed physical moment order \(t\) the cost per monomial is polynomial, including all \(2^{|I|}\) parity choices. An oracle that prices only a single progression requires an additional argument to handle joint sums. Dividing by \(M\) gives expectations over the actual shell. A degree-\(t\) physical polynomial expands into at most \((1+m)^{O(t)}\) bit monomials for \(m\) trials, with the cost of its written coefficients included. [Exact mixed-difference models and their prices](MIXED_JUMP_PIVOT_STATE.md)

## Decoding one orbit

Let \(n\) be dyadic and \(K=\mathbb Q(\zeta)\) with \(\zeta\) of order \(2n\). In the given rational module coordinates, \(J\) acts as multiplication by \(\zeta\) on \(K^b\). One can construct such coordinates by extending a rational cyclic basis using \(J\), without an integral free basis of the module. On a nonzero word the \(2n\) signed rotations are all distinct because \(\zeta^a-1\ne0\) for \(0<a<2n\). Thus the measured count \(M=2n\) certifies one complete orbit whenever the shell includes all the original words of that energy exactly once.

Write \(y=\zeta^a f\) for a uniform word in this orbit. Choose a block \(b_0\) with \(\mathbb E[y_{b_0}\bar y_{b_0}]>0\). One exists and its true block \(f_{b_0}\) is nonzero. For each odd \(k\bmod 2n\), let \(\sigma_k(\zeta)=\zeta^k\) and \(F_k=\sigma_k(f_{b_0})\ne0\). Compute the following field-valued moments and ratios exactly:

\[
\begin{split}
 P_{k+2}&=\mathbb E[\sigma_{k+2}(y_{b_0})
                         \overline{\sigma_{k+2}(y_{b_0})}],\\
 Q_k&=\mathbb E[\sigma_k(y_{b_0})\,y_{b_0}^{\,2}
                         \overline{\sigma_{k+2}(y_{b_0})}],\\
 T_k&=Q_k/P_{k+2}=F_k f_{b_0}^{\,2}/F_{k+2}.
\end{split}
\]

The rotation factors cancel in each integrand, even across the modular endpoint in \(k+2\). The odd indices are permuted by addition of two. Therefore their product telescopes:

\[
                 \prod_{k\ {\rm odd}\bmod 2n} T_k=f_{b_0}^{\,2n}.
\]

Factor \(Z^{2n}-\prod T_k\) over \(K\). Its \(2n\) distinct roots are exactly \(\zeta^a f_{b_0}\). For every other block \(i\), the known second-moment ratio \(\mathbb E[y_i\bar y_{b_0}]/\mathbb E[y_{b_0}\bar y_{b_0}]=f_i/f_{b_0}\) reconstructs the matching block at the *same* rotation. Invert the rational coordinate chart and verify all original membership and energy conditions. Field arithmetic and factorization have polynomial bit cost here. The coordinate transforms have polynomial-bit coefficients by rational linear algebra, each physical reading has polynomial bit height by the input cap, and the product involves only \(n\) ratios. [Lenstra, polynomial factorization over algebraic number fields](https://ir.cwi.nl/pub/2541)

A uniform register on the \(2n\) recovered words prepares a pure equal-amplitude state on the entire physical shell. The index can be erased by reversible lookup because the words are distinct. This needs neither an individual word with a unique auxiliary score nor a positive mass promise on an isolation mask.

There is also a decoder entirely in the original rational coordinates. The \(n\) rays represented by \(u_j=J^jf,\ 0\le j<n\), are linearly independent. A rational relation of degree below \(n\) would give a nonzero element of \(K\) annihilating \(f\). More generally let the shell have \(d=M/2\) antipodal pairs and check if the ordinary second-moment matrix has rank \(d\). This equality certifies independence of representatives \(u_1,\ldots,u_d\), including when several rotation orbits are present. Choose \(d\) pivot coordinates of that Gram matrix. Write \(z\) for those coordinates of \(y\) and \(X\) for the unknown square matrix with columns the corresponding coordinates of \(u_j\). The following matrices use only second and fourth moments:

\[
  H=\mathbb E[zz^t]=XX^t/d,\qquad
  \mathbb E[y_a y_bzz^t]\,H^{-1}
    =X\,\mathrm{diag}((u_j)_a(u_j)_b)\,X^{-1}.
\]

The matrices on the right have joint eigenvalue tuples equal to the distinct rank-one matrices \(u_j u_j^t\). Successive rational eigenspace restrictions, or a separating linear combination as below, recover every tuple. A positive diagonal entry and its off-diagonal column give both signs of the original rational vector by exact square root. This proof requires only rational linear algebra and univariate polynomial factoring over \(\mathbb Q\).

## A fixed number of orbits

The exact root count gives the integer \(q=M/(2n)\). Form a feature vector \(\Phi(y)\) from the rational power-basis coefficients of the second and fourth polynomial integrands above, for all eligible indices and all candidate blocks, together with all \(y_i\bar y_b\). These features are invariant under signed rotations. They separate distinct nonzero orbits. Indeed equality of all their values identifies the same nonzero pivot block, the same \(2n\)-th power, and every other block's ratio to that pivot. The preceding decoder then gives the same orbit.

Write \(d\) for the length of this rational feature vector. Use linear forms \(\ell_t(\Phi)=\sum_{j=0}^{d-1}t^j\Phi_j\). Each pair of distinct feature vectors ties for at most \(d-1\) values of \(t\), so trying the integers from zero to \((d-1)\binom q2\) includes a separating form. At each trial obtain the moments of \(\ell_t\) through degree \(2q-1\). Its \(q\)-square Hankel matrix is nonsingular exactly when all \(q\) values are distinct, by its Vandermonde factorization with positive orbit weights. At the first such trial solve the usual monic recurrence and factor its degree-\(q\) polynomial over \(\mathbb Q\). The roots are the individual projected values. Mixed moments \(\mathbb E[\ell_t^j\Phi_i]\), \(0\le j<q\), then give every orbit's entire vector \(\Phi\) by Vandermonde inversion with known weights \(1/q\). Apply the single-orbit factorization separately and verify the resulting words.

The maximal physical degree is at most \(8q\). For fixed \(q\) and a fixed-dimensional root model this is polynomial in the input and root-model size. Growing \(q\) requires charging \((m+1)^{O(q)}\) bit monomials and the growing-dimensional joint summations. The theorem bypasses mask acquisition on the covered unmasked histograms. It does not establish a bounded orbit count or an affordable root model on every input.

## Extracting one distinguishable orbit among many

Choose a vector \(\psi\) of rational priced features, for example monomials of degree at most \(k\) in the separating coordinates \(\Phi\). Drop dependencies on the actual shell using \(H=\mathbb E[\psi\psi^t]\). If \(\operatorname{rank}H=q\), the functions in this invariant feature space span every function on the \(q\) orbits. The matrices \(A_i=H^{-1}\mathbb E[\Phi_i\psi\psi^t]\) give exact multiplication by \(\Phi_i\) on those functions. Their joint eigenvalues therefore recover all \(q\) features, with maximal physical degree \(4(2k+1)\). In particular affine independence of the \(\Phi\) vectors makes degree twelve sufficient even for a growing number of orbits.

A smaller span can still identify individual orbits. Form
\[
 R_i=\mathbb E[\Phi_i^2\psi\psi^t]-A_i^t H A_i .
\]
Its quadratic form at \(c\) is the squared shell norm of the part of \(\Phi_i c^t\psi\) orthogonal to the priced span. Start at \(V=\bigcap_i\ker R_i\) and repeatedly replace \(V\) by \(V\cap\bigcap_i A_i^{-1}V\) until its dimension stabilizes. This takes at most \(\dim H+1\) tests. On the resulting space all \(A_i\) act as true multiplications; they commute there and are self-adjoint in \(H\). Each nonzero joint eigenfunction is supported on the points having one common invariant vector, hence on a single rotation orbit. Conversely any nonzero function in the priced span supported on a single orbit survives every restriction and yields that orbit's joint eigenvalue tuple. Rational eigenspace restrictions suffice, since all feature values are rational. To control bit size one may compute the stable subspace by growing the row span of the \(R_i\) under right multiplication by all \(A_i\), keeping actual independent product rows of length at most \(\dim H+1\); their common nullspace is the desired subspace. The cost uses matrices of the feature dimension and physical moments of degree at most \(8(k+1)\) for the monomial example. This gives a certificate for a single orbit that does not require a bound on the total number of orbits.

## Exact unmasked check

For the Gaussian input \(x+2y=0\bmod5\), a native basis gives cap 5. A 13-bit independent cube uses one indicator per digit in \([-2,2]\) on each of the two coordinates and three binary wrap bits. The score packs the one-hot equations and the prime congruence; its range is \([-92534,113066]\). All 8192 assignments gave 5432 occupied bins modulo the auxiliary prime 1000003. Counts at energies one through five were \(0,0,0,0,4\). The readout used 162 distinct nonconstant bit monomials, obtained by exact binary-factor division of the unmarked histogram. The second moment was 5, the two quartics were \(-7-24i\) and \(25\), and the recovered fourth power was \(-7-24i\). Factoring returned \((-2,1),(-1,-2),(1,2),(2,-1)\). Independent enumeration in the original lattice verified the whole shell. This small replay stores its root histogram explicitly and checks each binary division by remultiplication. [Executable check](../code/experiments/root_orbit_moments.py)
