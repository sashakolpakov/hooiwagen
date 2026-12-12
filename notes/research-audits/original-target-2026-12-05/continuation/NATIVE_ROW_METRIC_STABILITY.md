# A condition-number obstruction for the native binary split

Let \(N=2d\) be dyadic, \(d\ge2\), \(K=\mathbb Q(\zeta_{2N})\), \(E=\mathbb Q(\zeta_{2N}^2)\), \(R=O_K\), \(O=O_E\), and \(\zeta=\zeta_{2N}\). A prime ideal \(P\) specifies a one-place native congruence; take a split rational prime \(p\equiv1\bmod2N\), or \(p\equiv-1\bmod 2N\) and a quadratic place. Both \(R\) and \(O\) map surjectively to the same residue field. Set
\[
  \eta=(N_KP)^{2/N},\qquad
  \mu=\min_{0\ne x\in P}\|x\|_0^2 .
\]
Here \(\eta\) is the native squared determinant scale. In the binary split \(R=O+\zeta O\) the coefficient metric is unchanged and the public row is \((1,\omega)\), where \(\omega=\zeta\bmod P\). The squared determinant scale of the associated rank-one image ideal involves \((N_KP)^{2/d}=\eta^2\). [Original binary-split obstruction](../../../ONE_PLACE_SUBFIELD_SVP.md#comparison-and-an-obstruction-for-native-prime-ideals)

**Lemma.** Let \(A=(a_1,a_2)\in O^2\) reduce to a nonzero projective multiple of \((1,\omega)\), with \(J=(a_1,a_2)\). Put \(S_A=|a_1|^2+|a_2|^2\) at each embedding. Then
\[
 h(A)=\frac{N_E(S_A)^{1/d}}{N_E(J)^{2/d}}\ \ge\ \eta .
\]
Indeed \(Z=a_2-\zeta a_1\ne0\) since \(\zeta\notin E\), including when \(a_1=0\). Its residue is zero, and it lies in \(JR\). Since \(J\) is coprime to \(P\cap O\) and \(R/O\) has degree two, this gives
\[
 |N_K(Z)|\ge (N_K P)\,N_E(J)^2 .
\]
The relative norm is \(a_2^2-\zeta^2a_1^2\), whose absolute value at each embedding of \(E\) is at most the corresponding \(S_A\). Taking the norm and \(d\)-th roots gives the claimed inequality. This proof covers arbitrary content \(J\), without a principality hypothesis. Independent rotations of either lower-field track by roots in \(O\) merely rescale the row entries by units of absolute value one and conjugate the tilted Gram; the conclusion is unchanged.

**Metric stability.** Give the two tracks a positive Hermitian metric \(H\) with normalized trace and eigenvalues in \([a,b]\), \(0<a\le b\), at every embedding. Define \(h_H(A)\) by using \(S_{A,H}=AH^{-1}A^*\) in place of \(S_A\) in the height. Let \(\mu_H\) be the tilted squared minimum on the same native congruence lattice; let \(B_H\) be the shortest nonzero tilted squared length subject to the characteristic-zero row relation. Then
\[
 h_H(A)\ge \eta/b,\qquad B_H\ge\mu_H\ge a\mu .
\]
The first inequality uses \(H^{-1}\succeq I/b\) at each embedding. The other two use containment of the homogeneous relation lattice in \(P\) and \(H\succeq aI\). Thus the homogeneous test \(h_H(A)B_H<c\eta^2\) requires
\[
                     \kappa(H)=b/a>\frac{\mu}{c\eta}.
\]
For the affine-fiber test \(h_H(A)\mu_H\le c\eta^2\), the necessary inequality is weak, \(\kappa(H)\ge\mu/(c\eta)\). In particular a common scalar adjustment of \(H\) cannot improve the obstruction.

If the normal is defined over an even smaller standard subfield, norm transitivity gives the same unweighted height after extension to \(E\). With a metric defined over the binary-split field, compute its dual row weight there. The inequality is necessary regardless of whether a proposed algorithm can exploit that chart. For a *positive* affine-fiber theorem using a yet smaller field, the input metric must descend to that field or have another verified decomposition pricing all cross-block terms. A tilt can change which words are shortest; preserving a solution of the original SVP would require a separate reconstruction argument. [Proper-subfield affine extension](ONE_PLACE_SUBFIELD_AUDIT.md)

**Dense families.** In the native interval \(p\in[2^{N/4},2^{N/4+1}]\), \(\eta=\Theta(1)\) for either residue degree. For almost all admissible primes no nonzero coefficient vector through squared energy \(t=\lfloor N/64\rfloor\) lies in any of the corresponding places. To see the same assertion for the quadratic residue class, there are at most \(2^t\binom{N+t}{t}=\exp((c'+o(1))N)\) nonzero signed candidates, with \(c'<(\log 2)/4\). For one such polynomial its nonzero absolute cyclotomic norm is at most \(t^{N/2}\); hence only \(O(\log N)\) primes in the interval divide it. This argument is independent of residue degree or the choice of root. Each residue class \(\pm1\bmod2N\) has \(\gg 2^{N/4}/N^2\) primes in the interval for sufficiently large \(N\), by the progression estimate. Comparing counts proves the assertion. Thus \(\mu/\eta=\Omega(N)\) on these families, and for fixed \(c\) a passing metric needs condition number \(\Omega(N)\). This excludes uniformly bounded tilts within this particular binary-split representation. It gives no lower bound for exact SVP algorithms or for other encodings. [Native counting and prime estimate](../../../CARRY_SEPARATOR_WINDOWS.md)

The existing exact checks in native degrees 32 and 64 find squared minimum three and respectively 192 and 128 minimizers for chosen degree-one primes. Both instances exclude every tilt of condition number at most \(6/5\) for the affine threshold \(c=17/10\), by the strict rational power comparison \(3>(6/5)(17/10)p^{2/N}\). The enumerations and the inequality serve separate roles. [Metric check data](../../../../code/research-audits/original-target-2026-12-05/continuation/metric_stability_replay.json)
