# Ideal distance and the width of a subfield reference

Analytical proof, 2026-12-09. All four full working-copy reviews PASS. Full final-copy reviews by root, proof auditor, Socratic peer and as-of/results auditor PASS; mathematics and citations are frozen. No unrestricted SVP claim.

## 1. Statement and tracked input

Let \(K=\mathbb Q(\zeta_{2n})\) have sufficiently large dyadic degree \(n\), let \(R=O_K\), and write \(j\) for complex conjugation. All ideals below are nonzero fractional ideals. Define
\[
 d(A,B)=\sum_{\mathfrak p}|v_{\mathfrak p}(A)-v_{\mathfrak p}(B)|\log N\mathfrak p.             \tag{1}
\]
Norms are positive rational ideal norms; if \(A\subseteq B\), then \(d(A,B)=\log[B:A]\).

There are absolute constants \(c,C>0\) such that, outside an \(e^{-cn}\) fraction of the canonical unitary classes \(\mathcal H=(1-j)\mathrm{Cl}(K)\), EVERY representative \(I\), EVERY fractional ideal \(M\), and EVERY interval \(P\subseteq M,C'\subseteq V\) with \(C'=aBO_K\), \(a\in K^\times\), and \(B\) an ideal of any proper subfield obey
\[
                         d(I,M)+\log[V:P]\ge\frac n8\log n-Cn.                            \tag{2}
\]
No metric condition or minimum-preservation premise is imposed on \(M\) or \(C'\). For \(M\subseteq I\), the first term is \(\log[I:M]\). Large indices are not asserted to have large bit cost.

The arithmetic input is the tracked [SLOPE_IDEAL_DESCENT](../../SLOPE_IDEAL_DESCENT.md), section “A lower bound on the asymmetric cofactor,” including “Trying the other quadratic subfields.” Its source and publication bytes at parent 3b348ed7c19082c1f619d275dd1e9cce54d3413f have SHA256 1fb98e5b10b387a4e091886ee6fee62639dcc41b261538bc52dbb51b5b5a3b22. That proof gives, for each of the three involutions \(\tau\) of \(\mathrm{Gal}(K/\mathbb Q)\),
\[
                         |(1-\tau)\mathcal H|\ge n^{n/8}e^{-C_0n},                         \tag{3}
\]
with equal-sized fibers. Its ingredients are odd dyadic class numbers, norm-extension and the relative class-number estimate at each degree. We reproduce the pair count and transfer deduction needed here.

## 2. A simultaneous pair count

Every proper subfield is fixed by a nonidentity subgroup of the dyadic Galois group, and that subgroup contains an involution. Thus for some one of the three \(\tau\), \((1-\tau)[C']=0\). Write \(I/C'=U/W\) with coprime integral ideals. Then
\[
 NU\,NW=e^{d(I,C')},\qquad (1-\tau)[I]=(1-\tau)([U]-[W]).                                   \tag{4}
\]
For \(s=1+1/\log n\) and \(1<X\le n^{n/2}\), the ordered integral-pair count is at most
\[
                         X^s\zeta_K(s)^2\le Xe^{C_1n}.                                    \tag{5}
\]
The uniform Euler-product estimate is as follows. The unique prime above two contributes \(O(1)\) to \(\log\zeta_K(s)\). Degree-one odd primes satisfy \(p\equiv1\pmod{2n}\), so their contribution is \(O(n(2n)^{-s}\zeta(s))=O(\log n)\). All remaining odd primes have residue degree at least two and contribute \(O(n\sum_p p^{-2s})=O(n)\). Higher powers in each logarithmic Euler factor are absorbed by an absolute constant. Also \(X^{s-1}\le e^{n/2}\), proving (5) independently of written ideal heights.

Each pair in (4) determines one image class. Divide (5) by (3), use equal-sized fibers, and take \(X=n^{n/8}e^{-An}\) with sufficiently large absolute \(A\). A union over the three involutions shows that, outside an exponentially small fraction of \(\mathcal H\),
\[
                         d(I,C')\ge\frac n8\log n-O(n)                                    \tag{6}
\]
simultaneously for all representatives \(I\), proper subfields and scalar-extended \(C'\). Principal rescaling leaves the image class unchanged, so this covers arbitrary cyclic-chart changes and trial principal multipliers. No candidate list needs to be fixed in advance.

## 3. Transfer to an arbitrary intermediate ideal

At every prime, the valuations of both \(M\) and \(C'\) lie between those of \(V\) and \(P\). Therefore
\[
 d(M,C')\le\log[V:P],\qquad d(I,C')\le d(I,M)+d(M,C').                                      \tag{7}
\]
Combining (6) and (7) proves (2). Adaptive choices and arbitrary portfolios require no further union bound: (6) already quantified over every candidate. The conclusion applies to minimum-preserving ideal sublattices, but does not need that property.

A constant normalized interval width thus requires an ideal transfer of order \(n\log n\) in (1) on these classes. An index \(n^{\Omega(n)}\) can nevertheless have \(O(n\log n)\) bits and admit compact algebraic processing. This is neither a running-time lower bound nor a general obstruction to shortest-vector search. It does not exclude non-ideal transfers or algorithms processing large ideal distances without explicit enumeration.

## 4. Quartic values retain the field of a positive profile

Let \(\tau=\sigma_{-3}\), let \(h\in K^+\) be totally positive, and put \(\psi=h^3\tau(h)\). Then
\[
                              \mathbb Q(h)=\mathbb Q(\psi).                               \tag{8}
\]
Since \(K/\mathbb Q\) is abelian, \(\mathbb Q(h)\) is Galois and \(\tau(h)\) belongs to it, giving one inclusion. If \(\sigma\) fixes \(\psi\), then \(u=\sigma(h)/h>0\) satisfies \(u^3\tau(u)=1\). Iterating through the finite order \(L\) of \(\tau\) gives \(u^{3^L-(-1)^L}=1\), hence \(u=1\). Conversely, an automorphism fixing \(h\) fixes \(\psi\). Equality of stabilizers proves (8).

For nonzero \(x\), set \(W(x)=x^3\tau(x)\), \(h=\alpha x\bar x\) for totally positive \(\alpha\), and \(\gamma=\alpha^3\tau(\alpha)\). Then \(\gamma W(x)\overline{W(x)}=h^3\tau(h)\). Thus this actual quartic value's weighted absolute square lies in a subfield \(E\) if and only if the original positive profile \(h\) lies in \(E\). Principality of a quartic-value ideal alone supplies no proof of the descended-metric condition. This neither excludes every alternative generator nor supplies a new quartic inverse algorithm.

## 5. Provenance and exact scope

Root proposed (2) in ideal-distance form and the profile observation (8); the as-of/results auditor independently checked both proofs. The distance argument extends the tracked asymmetric-cofactor count by an elementary triangle inequality, without strengthening its asymptotic class-number input. The earlier private hidden-tower audit records external interval algorithms, but those algorithms are not dependencies of this proof. No soft-interval, higher-rank or robust-factor algorithm is imported here.

All four full working-copy and full final-copy reviews PASS. Mathematical body and citations are frozen; mathematical execution is not part of this proof.
