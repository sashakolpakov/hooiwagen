# Counting denominator ideals of short Hermitian profiles by real boxes

Alexander Kolpakov

Let \(n\ge8\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), and \(E=F^\tau\), where \(\tau(\zeta_{2n})=-\zeta_{2n}\). Put \(m=[E:\mathbb Q]=n/4\). Give a unitary ideal \(I=I_0/\bar I_0\) its canonical squared norm \(q(x)=\operatorname{av}_F(x\bar x)\). For \(0\ne x\in I\) set \(h=x\bar x\), and let \(B\) be the denominator of the reduced fractional ideal \((h/\tau h)\) in \(F\), of norm \(H=N_F B\).

**Theorem.** Count ordinary ideal classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). Except for an \(\exp(-\Omega(n))\) fraction, every \(x\ne0\) with \(q(x)\le n\), including every shortest vector, satisfies
\[
 H\ge n^{n/4}\exp(-O(n)),\qquad N_K(BO_K)\ge n^{n/2}\exp(-O(n)).
\]
For one specified literal denominator \(B\), the number of classes admitting it through this cap is at most
\[
                  e^{O(n)}(1+n^{n/8}H^{-1/2}).                 \tag{1}
\]
The denominator fixes the numerator \(\tau B\). All constants are absolute. The [elementary twisted-cell argument](SHORTEST_PROFILE_RATIO_IDEALS.md) gives a separate proof with a smaller exponent.

## Counting a twisted real ideal

Let \(\xi\) have order \(4m\), \(E=\mathbb Q(\xi)^+\), \(J\) be a fractional ideal in \(E\), and \(b_\sigma>0\) be arbitrary scales indexed by the real embeddings. Write \(A=(N_E J\prod_\sigma b_\sigma)^{1/m}\). For all \(T>0\),
\[
 \#\left\{z\in J:\frac1m\sum_\sigma b_\sigma|\sigma z|\le T\right\}
             \le [C(1+T/(\sqrt m\,A))]^m.                     \tag{2}
\]

Use the normalized Euclidean metric \(\|v\|^2=m^{-1}\sum_\sigma|v_\sigma|^2\) on both the real and complex coordinate spaces, taking one complex embedding per conjugate pair. Set \(b''=b/A\) and \(K'=\mathbb Q(\xi)\). Apply the scales \(b''\) to the real lattice of \(J\) and the complex lattice of \(JO_{K'}\), obtaining \(L\) and \(L_c\). Their covolumes are
\[
 \det L=m^{-m/2}\sqrt{|\Delta_E|}\,N_EJ\prod b''_\sigma
       =2^{(m-1)/2},\qquad
 \det L_c=m^{-m}2^{-m}\sqrt{|\Delta_{K'}|}
              (N_EJ\prod b''_\sigma)^2=1 .
\]
Indeed \(|\Delta_E|=(2m)^m/2\), \(|\Delta_{K'}|=(2m)^{2m}\), and each complex scale occurs twice in the real volume. The real subspace embeds isometrically.

Every subgroup of \(L_c\) has covolume at least one in its real span. Multiplication by \(\xi\) is an isometry even for these arbitrary real scales, and its rational characteristic polynomial \(\Phi_{4m}\) is irreducible. To see the implication, take the least log-covolume per rank among nonzero subgroups. The minimum is attained by discreteness of each exterior-power lattice, and one may take the subgroup saturated. For saturated subgroups \(U,V\), orthogonally projecting off their intersection, adjoining the projected bases and then saturating gives
\[
   \det(U\cap V)\det(\operatorname{sat}(U+V))\le \det U\det V.
\]
Using \(\det 0=1\) and the rank identity shows that the saturated sum of two minimizers is again a minimizer. Their unique largest rational span is invariant under every lattice isometry. Irreducibility makes that span the whole space, whose covolume is one. This proves stability of \(L_c\).

Regev and Stephens-Davidowitz prove that the Euclidean covering radius of a stable rank-\(D\) lattice is at most \(\sqrt{3D}\,L_D\), where \(L_D\) bounds the isotropic constants in dimensions through \(D\). Klartag and Lehec prove that \(L_D\) is bounded by an absolute constant. Given a real target \(y\), approximate \(y/2\) within \(C_0\sqrt m\) by \(v\in L_c\). Then \(v+\bar v\in L\), since \(\mathrm{Tr}_{K'/E}(JO_{K'})\subseteq J\) and the positive real coordinate scales commute with conjugation. Its distance from \(y\) is at most \(2C_0\sqrt m\). This bounds the covering radius of \(L\) in the stated normalization. [Regev–Stephens-Davidowitz, Theorem 6.7](https://arxiv.org/pdf/1611.05979#page=32) · [Klartag–Lehec, GAFA 2025](https://doi.org/10.1007/s00039-025-00718-w)

In the normalized real space put \(\ell(v)=m^{-1}\sum |v_\sigma|\). Since \(\ell(v)\le\|v\|\), the Voronoi cells of the points with \(\ell(v)\le T/A\) lie in the cross-polytope \(\ell(v)\le U=T/A+2C_0\sqrt m\). The cells have disjoint interiors. In the normalized Euclidean volume the cross-polytope has volume \(2^m m^{m/2}U^m/m!\). Division by \(\det L\ge1\) gives \([C_1(1+T/(\sqrt m\,A))]^m\), proving (2) in a single application of the covering estimate.

## An alternative using only the Gaussian reverse Minkowski theorem

Choose \(u_\sigma=2^{k_\sigma}\), rounding \(\max(1,b_\sigma|\sigma z|/T)\) up to a power of two, allowing equality. Then \(\sum u_\sigma\le3m\) and \(\sum k_\sigma\le3m\), giving at most \(\binom{4m}{m}\) boxes. In each box replace \(b_\sigma\) by \(b'_\sigma=b_\sigma(\prod u_\nu)^{1/m}/u_\sigma\), preserving \(A\). Every point in the box satisfies \(b'_\sigma|\sigma z|\le3T\).

Apply the same normalization with \(b''=b'/A\) in each of these boxes. Its points have Euclidean radius at most \(R=3T/A\). The bound \([C\max(\log(2m),T/(\sqrt m\,A))]^m\) follows without slicing. Under the normalized Euclidean inner product, the exact dual \(L^*\) has real scales \(1/b''_\sigma\) and underlying ideal \(m\mathfrak D_E^{-1}J^{-1}\), where \(\mathfrak D_E\) is the different. Its analog of \(A\) is \(m/|\Delta_E|^{1/m}=2^{-1+1/m}\). Embedding this dual in its CM extension and applying the stability proof above gives \(\det S\ge(2^{-1+1/m})^{\operatorname{rank}S}\) for every subgroup \(S\subseteq L^*\).

Every subgroup of \(2L^*\) therefore has covolume at least one. Regev and Stephens-Davidowitz prove that this hypothesis gives \(\sum_{v\in 2L^*}e^{-\pi t^2\|v\|^2}\le3/2\) at \(t=10(\log m+2)\). Put \(s=\max(2t,R/\sqrt m)\) and \(\rho_s(L)=\sum_{w\in L}e^{-\pi\|w\|^2/s^2}\). Poisson summation gives \(\rho_s(L)=s^m\rho_{1/s}(L^*)/\det L\le(3/2)s^m\). Each point within \(R\) contributes at least \(e^{-\pi m}\). Summing over the same boxes gives the claimed estimate. [Regev–Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Applying the count to profile denominators

Put \(P=\tau B\). Then \((h)=P(CO_F)\mathfrak P_2^\epsilon\) for an integral ideal \(C\) of \(E\) and \(\epsilon\in\{0,1\}\). Indeed the quotient by \(P\) is \(\tau\)-invariant, descends at all unramified primes, and has at most one remaining parity bit at the unique prime over two. Fix a successful realization for one \(B,\epsilon\), write \(t=h_*\tau h_*\) and take its ideal \(C_*\). Then \((h\tau h)/(t)=(C/C_*)^2\) as ideals in \(E\). The odd class number implies \(C/C_*\) is principal. Dividing \(h\tau h/t\) by the square of a generator gives a totally positive unit, itself a square in this real dyadic field. Hence \(h\tau h=t z^2\) for \(z\in J=C_*^{-1}\). With \(b_\sigma=\sqrt{\sigma t}\) one has
\[
 A=(2^\epsilon H)^{1/(2m)},\qquad
 \operatorname{av}_E(b_\sigma|\sigma z|)
  =\operatorname{av}_E\sqrt{h\tau h}\le\operatorname{av}_F h\le n .
\]
The formula for \(A\) follows from \((t)=N_{F/E}(P)C_*^2\mathfrak p_2^\epsilon\), with \(\mathfrak p_2\) the dyadic prime of \(E\). [Odd class numbers, unit signatures, and descent of the ideals](SHORTEST_PROFILE_RATIO_IDEALS.md)

Equation (2) bounds the number of \(h\tau h\) by \(e^{O(n)}(1+n^{n/8}H^{-1/2})\). The pair \((h\tau h,P/B)\) determines the ideal \((h)\), using \((h)^2=(h\tau h)(P/B)\). The integral ideal \((x)I^{-1}\) represents \([I]^{-1}\) and divides \((h)O_K\). The latter has norm at most \(n^n\), odd prime-ideal norms at least \(2n+1\), and one dyadic prime, so there are \(e^{O(n)}\) divisors. This proves (1) after accounting for both parities. [Divisor count and class ensemble](../../IDEAL_CLASS_MINIMUM.md)

For \(1\le X\le n^{2m}\), \(\sum_{N_FB\le X}1\le e^{O(n)}X\) and \(\sum_{N_FB\le X}(N_FB)^{-1/2}\le e^{O(n)}\sqrt X\). Indeed at \(s=1+1/\log n\), the log Euler product over odd prime ideals is bounded by \(O(n)\) times the reciprocal-\(s\) sum along the progressions \(\pm1\bmod 2n\) starting at \(2n-1\). This is \(O(\log n)\), and the dyadic Euler factor is bounded. The two claims follow by Rankin's bound. Summing (1) gives at most \(e^{O(n)}(X+n^{n/8}\sqrt X)\) classes. Now take \(X=n^{n/4}e^{-C_3n}\) for a sufficiently large absolute constant and divide by \(|\mathcal H|\ge n^{n/4}e^{-O(n)}\). This proves the exceptional-fraction estimate. The norm squares upon extension from \(F\) to \(K\), giving the upstairs claim.

Equation (1) also bounds an input-independent menu by summing its weights at the actual denominator norms. Norms of this size still have polynomial bit length. The result leaves open how to select a denominator from the marked input and recover a shortest vector with that profile.
