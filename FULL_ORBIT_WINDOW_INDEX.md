# A full orbit of readings with a common dictionary

Here a tower decoder reads a single scalar from a complete set of coupled windows. Its cost depends on the number of common operators and the energy of their integer coefficients. It allows arbitrarily many angular readings and arbitrarily large local precision.

Let \(d\) be dyadic, \(K=\mathbb Q(\xi)\) with \(\xi=\zeta_{2d}\), and \(O=\mathbb Z[\xi]\) in the coefficient metric. Let \(p\equiv1\bmod 2d\) and \(Q=p^h\). Write \(\eta\) for the lift modulo \(Q\) of a primitive \(2d\)-th root at \(p\). The input consists of centers \(c_j\in\mathbb Z/Q\) and common scalars \(g_i\in\mathbb Z/Q\) for \(0\le j<d,\ 1\le i\le r\). The admissibility condition is
\[
        \eta^j z = c_j+\sum_{i=1}^r g_i a_{ij}\pmod Q
            \quad(0\le j<d),\qquad \sum_{i,j}a_{ij}^2\le E .
\]
The \(a_{ij}\) may differ at every site. Additional Boolean, box, or digit restrictions may be dropped to obtain a superset of the target scalars. The displayed joint energy bound is still needed.

**Theorem.** If \(d\ge2r\), one affine bounded-distance call on a quotient of a rank-\(r\) module suffices to give a list of at most \((3\sqrt E)^{2r}\) scalars containing every admissible \(z\), for \(E\ge1\). Finite images and all branch representatives are computed with integral linear algebra. For fixed \(r\), polynomial \(E\), and input of polynomial bit length in \(d\), construction and verification using the released tower primitives take quasipolynomial time. A list may contain inadmissible scalars, which are harmless in a final physical verification. When \(E=0\), check the centers directly.

### Encoding the angular rows

Set \(A_i(X)=\sum_{j<d}a_{ij}X^j\), \(C(X)=\sum_{j<d}c_jX^j\), and \(D(A)=\sum_i g_i A_i\), using arbitrary integral lifts of the common scalars. In \(O/QO\), the polynomial \(\sum_{j<d}\eta^j z X^j\) evaluates to zero at each primitive split root other than \(\eta^{-1}\). At \(\eta^{-1}\) it evaluates to \(d z\). This follows from the geometric sum, since at other roots its ratio differs from one by a unit. The CRT isomorphism gives the converse. Let \(P_*\) be the prime for \(\eta^{-1}\), and \(I=\prod_{P\mid p,\,P\ne P_*}P^h\). The angular equations are equivalent to the affine constraint \(C+D(A)\in I\); their scalar output is \(d^{-1}(C+D(A))\bmod P_*^h\). They can be imposed simultaneously without enumerating values of \(z\). An integral inverse image computes emptiness, a representative, and the kernel lattice
\[
                            L=\{A\in O^r:D(A)\in I\}.
\]

### Counting the scalar values in the short directions

Put \(R_0=3\sqrt E\). Let \(W\subset L\) be the canonical filtration prefix consisting of slopes of normalized determinant at most \(R_0\). This primitive sublattice is invariant under every simultaneous multiplication by \(\xi\), by uniqueness and isometry. It is therefore an \(O\)-module. In the orthogonal quotient by its real span, every nonzero sublattice of the projected \(L\) has normalized determinant \(>R_0\). A tower call with \(\gamma=3\) on the projected affine lattice returns every projected point at distance \(\le\sqrt E\) from zero. Its first minimum exceeds \(3\sqrt E\), so at most one point is needed. The zero-dimensional quotient has one point. Lift it to any integral point of the original affine lattice. Its entire remaining uncertainty is \(W\). [Available tower routines](PUBLISHED_BOUNDARY.md) · [Canonical filtration on affine windows](HIGH_PRECISION_AFFINE_TOWER_CUT.md)

It remains to bound the image of **all of \(W\)** at \(P_*\). Let \(U\) be the \(K\)-span of all Galois conjugates of \(W\). Choose \(t\) conjugates spanning \(U\), adding one only when the span grows. Then \(t\le b=\dim_K U\le r\). Define \(\Gamma\) to be the sum of these \(t\) conjugate lattices and \(\Gamma_0=O^r\cap U\). For \(b=0\) the scalar is fixed. Otherwise
\[
                    [\Gamma_0:\Gamma]\le R_0^{db}.
\]
To see this, adjoin the conjugate lattices one at a time. The Euclidean covolume of a sum is at most the covolume of the preceding lattice times the covolume of the new lattice projected off its span. Indeed the actual kernel in the sum can enlarge the preceding lattice. The projected covolume for a rank increment \(s\) is at most \(R_0^s\). The orthogonal quotient of a lattice whose maximal filtration slope is at most \(R_0\) by any primitive sublattice has covolume at most \(R_0^{\text{quotient rank}}\). Apply this to the intersection with the preceding span, then orthogonally project the quotient off that span, a contraction. Galois acts by signed permutations in the coefficient metric. All conjugates have the same slope bound. Multiplying the increments gives \(\operatorname{covol}\Gamma\le R_0^{db}\). The saturated lattice \(\Gamma_0\) has covolume at least one because its integer exterior product has a nonzero integral coordinate.

The ideal \(D(\Gamma_0)\) is Galois invariant because \(U\) is invariant and the \(g_i\) are rational integers. At the primes over \(p\) it has a common valuation \(u\), setting \(u=\infty\) for the zero ideal. Each selected conjugate of \(W\) has image divisible by \(P^h\) except at its one conjugate of \(P_*\). Consequently \(D(\Gamma)\) vanishes modulo \(P^h\) at at least \(d-t\) primes. Reducing \(D(\Gamma_0)\) at these primes gives an image of size \(p^{(h-u)_+(d-t)}\), by CRT for ideals. This image is a quotient of \(\Gamma_0/\Gamma\). At \(P_*\) the entire \(D(W)\) image has size at most \(p^{(h-u)_+}\). Therefore
\[
              |D(W)\bmod P_*^h|
                   \le R_0^{db/(d-t)}
                   \le R_0^{2r}.
\]
Compute the actual image of a basis of \(W\) modulo \(P_*^h\) by gcd or Smith form. Add it to the evaluation of the lifted affine representative, including \(C\), and multiply by \(d^{-1}\). This proves the theorem. It requires neither enumerating vectors of \(W\) nor finding affordable coefficients \(a_{ij}\).

**Large digit energy still gives one prefix.** The additive target is the cyclic group \(\mathbb Z/p^h\), so the computed image is exactly a subgroup \(p^l\mathbb Z/p^h\). Return the one coset of that subgroup. Even when \(E\) is exponential there is no factor \(E^r\) in the cost of returning this prefix. The proof guarantees
\[
          l\ \ge\ h-\left\lfloor {db\over d-t}\log_p(3\sqrt E)\right\rfloor .
\]
In particular a uniform coefficient bound \(|a_{ij}|\le pB\) gives \(E=dr\,p^2B^2\). When \(p\) is exponential in \(d\) and \(B\) is polynomial, only \(O(r)\) digits are lost. This covers arbitrary centers at all \(d\) sites with a **single** affine tower call and fixed \(r\). It does not require carrying \(dr\) individual variables through a fixed-dimensional integer program. At sufficient remaining precision, pass that one prefix directly to the original tower decoder.

### Common lower-field operators

One can also put \(g_i\in O_{K_0}\) for a common degree-\(e\) subfield \(K_0\subseteq K\), with multiplication in \(O\). These are convolution operators on the arrays, so the input constraint is \(C+\sum_i g_i A_i\in I\). The proof uses conjugation only under \({\rm Gal}(K/K_0)\). The orbit of \(P_*\) then has \(d/e\) places. The same common valuation argument on that orbit gives the list bound \(R_0^{db/(d/e-t)}\le R_0^{2er}\) for \(d\ge2er\). No bound on the heights of the operators enters the list cardinality. Their written bit lengths enter arithmetic cost.

### Classical polynomial-time prefix with a longer precision

Ordinary LLL suffices to return a single covering prefix even for growing \(r\). The cost is additional \(p\)-adic digits. Set \(N=dr\), \(M=\max(1,\lceil\sqrt E\rceil)\). Construct the integer lattice
\[
       \widetilde L=\{(A,Mk)\in O^r\oplus M\mathbb Z:
                             D(A)+k C\in I\}.
\]
Every affordable feasible array supplies a point with \(k=1\) and length at most \(\sqrt2 M\). Compute a size-reduced \(3/4\)-LLL basis. Keep the prefix ending at the **last** Gram–Schmidt length at most \(\sqrt2 M\). If none exists the chart is empty. Every vector through that length lies in the kept lattice, by its last nonzero basis coefficient. With
\[
                   L_0=\sqrt{2(N+1)}\,2^{N/2},
\]
each kept vector has norm at most \(L_0 M\). Indeed the adjacent Gram–Schmidt inequalities bound each earlier length by \(2^{N/2}\sqrt2 M\); size reduction then gives the displayed bound. Compute one \((A_0,M)\) in the kept lattice by Bézout on its last coordinates. If none exists, the affordable chart is empty.

Let \(S_0\) be the kernel of \(k\) in the kept lattice, with its last zero coordinate suppressed. Its affine translate by \(A_0\) contains every affordable array. To control its scalar uncertainty, write the kept basis vectors as \((B_i,Mk_i)\) and choose any \(k_a\ne0\). The integral words
\[
                         k_a B_i-k_i B_a
\]
span \(S_0\) over \(\mathbb Q\), satisfy the homogeneous congruences at the \(d-1\) good places, and have norm at most \(R'=2L_0^2 M\). Form the \(K\)-span of these words and adjoin at most \(t\le r\) Galois conjugates of that span, including the original when it is nonzero, to obtain its Galois saturation of dimension \(b\). The signed root rotations of the conjugated words span this entire space over \(\mathbb Q\), all with the same norm bound \(R'\). Pick \(db\) independent words from this set. Hadamard bounds the index of the lattice they generate in the saturated integer lattice by \((R')^{db}\). At least \(d-t\) places are good for every one of those words. The same CRT argument as above bounds the scalar image of the saturated lattice at \(P_*\), hence also that of \(S_0\), by \((R')^{db/(d-t)}\). The zero-span case fixes the scalar outright.

For computation, skip the conjugates: HNF gives \(S_0\), and one gcd gives its scalar image at \(P_*\). Return the affine scalar prefix from \(A_0+S_0\). Thus the whole chart returns empty or one covering prefix in **deterministic polynomial bit time**. It can return a prefix from a spurious affine point. Its guaranteed precision is at least
\[
                h-\left\lfloor {dr\over d-r}\log_p(2L_0^2M)\right\rfloor
                         \qquad (d>r).
\]
For \(d\ge2r,\ \log_2 p\ge d/4\) and \(\sqrt E\le p^{O(1)}\operatorname{poly}(d)\), this loses \(O(r^2+r)\) digits, independently of \(h\) and of the heights of the common weights. Thus polylogarithmic \(r\) is affordable on the hard interval without a module-rank extension of the published tower theorem. After the readout the physical coset is still rank one. With an auxiliary base \(\ell^v\ge2^{d/4}\) the same bound counts lost **base-\(\ell^v\)** digits up to rounding, since the logarithmic loss in prime digits is divided by \(v\).

### From the list to the initial state

At sufficient precision each named value can be passed to a physical ideal-coset bounded-distance call. In degree \(m\) and coefficient cap \(B\), \(p^{h/m}>3\sqrt B\) suffices. This is exactly where the solved tower is used a second time. A uniform trial over the list, or a scan of the complete list, has a cost independent of the number of formal coefficient arrays. The same argument applies to a written menu of center vectors if the cost of obtaining and trying the entire menu is charged. For reports with individual uncertain high digits there is a separate price using only two good positions. [Incomplete rotated readings](ROTATED_DIGIT_WINDOWS.md)

The target hypothesis is substantive. One must obtain the centers and operators from the input and bound the energy of some coefficient array on a common physical minimum. The original native congruence on \(f\) gives one split-place zero. The constraint \(C+D(A)\in I\) here gives \(d-1\) split-place zeros. The proof does not turn the former into the latter on a polynomial-energy array for arbitrary inputs.
