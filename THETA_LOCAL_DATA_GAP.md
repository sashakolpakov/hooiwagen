# A linear gap invisible to local theta data and truncated dual cosets

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\) dyadic, \(R=O_K\), and let \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\) be the coefficient squared norm. A fractional ideal \(I=J/\bar J\) with this norm is integral and unimodular. Put \(\mu(I)=\min_{x\ne0}q(x)\) and \(\Theta_I(z)=\sum_{x\in I}e^{2\pi i zq(x)}\).

**Theorem.** For every fixed \(C>0\) there are constants \(a_C,b_C>0\) such that, for all sufficiently large dyadic \(n\), two polynomial-bit rank-one inputs \(I_1,I_2\) have the following properties.

* Their canonical lattices are isometric over every \(\mathbb Z_p\), by isometries commuting with the full scalar action. In particular every finite quadratic congruence count and Gauss sum agrees under the induced identifications, also after restriction to corresponding subideals.
* For every integral \(D\subset R\) of norm at most \(e^{Cn}\), each \(D^{-1}I_i\) has no nonzero word of squared length at most \(a_C n\). Thus the complete short spectra of these overideals agree. The same agreement holds in every coset of \(DI_i\) inside its dual through this cutoff. Only the coset containing zero contributes, with multiplicity one.
* The actual minima satisfy \(\mu(I_1)-\mu(I_2)\ge b_C n\). In particular \(\Theta_{I_1}-\Theta_{I_2}\) is a nonzero cusp form, vanishes to order \(\Theta(n)\) at infinity, and has all its Fourier coefficients divisible by \(2n\).

The assertion concerns the invariant data specified above. The Gram matrices retain global information, and the theorem does not bound the complexity of computing a later theta coefficient from a Gram matrix.

## Short vectors in all small-index overideals

Write \(H=K^+\), \(d=n/2\), and count ideal classes uniformly in \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\). Its order is at least \(n^{n/4}e^{-O(n)}\). Each such class has a polynomial-bit representative \(I=J/\bar J\), and \(I\bar I=R\). The following count works for all representatives with the latter equality simultaneously. [Class number and input size](IDEAL_CLASS_MINIMUM.md)

Suppose \(0\ne y\in D^{-1}I\) has \(q(y)\le T\le n\), with \(N_KD\le e^{Cn}\). Set \(s=y\bar y\) and \(A=(y)D I^{-1}\). Then \(A\) is an integral ideal, \(s\) is totally positive with mean at most \(T\), and
\[
  s\in (N_{K/H}D)^{-1},\qquad
  A\bar A=(s)D\bar D,\qquad [I]=[D]-[A].
\]
The first formula uses \((N_{K/H}D)R=D\bar D\), including at the ramified prime, followed by contraction to \(H\). The real fractional ideal \((N_{K/H}D)^{-1}\) is a union of exactly \(N_KD\) translates of \(O_H\).

In each translate the number of elements of mean absolute embedding value at most \(T\) is at most
\[
                      [C_0(1+T/\sqrt n)]^{n/2}
\]
for an absolute \(C_0\). Indeed, the basis \(1,\zeta^j+\zeta^{-j}\) for \(1\le j<d\) is orthogonal in normalized real embedding coordinates, with lengths one and \(\sqrt2\). A centered basis cell has volume at least one and Euclidean radius \(O(\sqrt d)\). The mean absolute value is bounded by the Euclidean norm in those normalized coordinates. Translated cells around the candidate points fit in a mean-absolute-value ball of radius \(T+O(\sqrt d)\). A ball of radius \(u\) has volume \(2^d(\sqrt d\,u)^d/d!\), proving the bound uniformly in the translate.

For each \(s,D\), let \(W=(s)D\bar D\). Discard it unless it is integral. Its norm satisfies \(\log N_KW\le n\log T+2Cn\) by arithmetic-geometric mean. Every odd prime ideal has norm at least \(2n+1\), because its residue field contains a primitive \(2n\)-th root of unity. The sum of its odd-prime exponents is consequently \(O_C(n)\). The unique dyadic prime has exponent \(O_C(n\log n)\). Therefore \(W\) has at most \(e^{O_C(n)}\) ideal divisors, and in particular at most that many candidates for \(A\).

There are at most \(e^{O_C(n)}\) integral ideals \(D\) in the allowed range. For example the elementary Dirichlet-series bound \(X^2\zeta_K(2)\) suffices for \(X=e^{Cn}\), using \(\zeta_K(2)\le\zeta(2)^n\). Counting the translates, the candidate scalars and their ideal divisors bounds the number of exceptional classes by
\[
                    e^{O_C(n)}[C_0(1+T/\sqrt n)]^{n/2}.
\]
Set \(T=c_C n\), with \(c_C>0\) a sufficiently small constant. Division by \(|\mathcal H|\) shows that outside a fraction \(e^{-\Omega_C(n)}\) every eligible overideal has squared minimum above \(c_C n\). The bound holds simultaneously over all \(D\). It also allows \(D=R\).

## Separating the two minima while preserving the short dual tables

Take a robust degree-\(n\) class from the preceding count for the exponent budget \(C'=C+\log 2\). Its minimum exceeds \(c_{C'}n\). Choose a fixed dyadic \(t>2/c_{C'}\) and let \(r=n/t\), \(F=\mathbb Q(\zeta_{2n}^t)\). In degree \(r\), take a robust class \(A\) for exponent budget \(tC'\). Its unimodular minimum is at most \(r\) by Minkowski's cube bound. Set \(I_2=A R\). The normalized relative trace makes \(I_2\) an orthogonal sum of \(t\) translates of \(A\), so \(\mu(I_2)=\mu(A)\le n/t\). Extension also preserves the quotient-of-conjugates presentation and polynomial input height.

For \(D\subset R\) of norm at most \(e^{C'n}\), set \(D_F=D\cap O_F\). The injection \(O_F/D_F\hookrightarrow R/D\) gives \(N_FD_F\le e^{tC'r}\). For any \(y\in D^{-1}I_2\), expand \(y=\sum_{j<t}\zeta_{2n}^j y_j\), \(y_j\in F\). Since \(D_F y\subset A R\), all \(y_j\) belong to \(D_F^{-1}A\). If \(y\ne0\), at least one component has squared norm above \(c_{tC'}r\), and the squared norms add. Thus both root inputs have the simultaneous overideal gap claimed in the theorem, for instance with \(a_C=\tfrac12\min(c_{C'},c_{tC'}/t)\), while their minima differ by at least \(c_{C'}n/2\).

In the coefficient pairing the dual of \(DI_i\) is \(\bar D^{-1}I_i\) since \(R\) has an orthonormal power basis and \(I_i\bar I_i=R\). If the modular-form convention instead uses the even Gram \(2G\) and quadratic form \(q(x)\), its dual is \((2\bar D)^{-1}I_i\). The extra factor \(2^n\) in the ideal norm was included in \(C'\). Every coset of the subideal in either dual therefore has the stated short table.

## Local arithmetic, symmetry and modularity

For any rational prime \(p\) the semilocal ideal \(J\otimes\mathbb Z_p\) has a generator \(u_p\). Multiplication by \(u_p/\bar u_p\) carries \(R\otimes\mathbb Z_p\) onto \(I\otimes\mathbb Z_p\), preserves the coefficient trace pairing and commutes with all scalars. These local isometries preserve every corresponding ideal multiple, inducing isometries of the finite discriminant modules and matching their zero cosets. The Chinese remainder theorem gives the same identifications for composite congruence moduli. Every nonzero vector has a free orbit of size \(2n\) under multiplication by \(\zeta_{2n}\), giving the Fourier-coefficient divisibility in the theorem.

The two forms are in the same genus, so the difference of their ordinary theta series is a cusp form. Its first nonzero term is at \(q^{\mu(I_2)}\) when the exponent variable is \(q=e^{2\pi i z}\). The order is between \(a_C n\) and \(n/t\). Local representation densities determine their common Eisenstein part, while this nonzero cuspidal difference changes the minimum by a linear amount. [The genus-difference theorem](https://www.sciencedirect.com/science/article/pii/S0022314X84710651) · [Siegel–Weil genus average](https://www.ams.org/bull/2023-60-03/S0273-0979-2023-01786-2/S0273-0979-2023-01786-2.pdf#page=5)

## The two even neighbors coincide up to scalar rotation

For these canonical unimodular lattices, let \(\pi=1-\zeta_{2n}\) and assume \(8\mid n\). Oddness follows from the local isometry at two with the coefficient lattice. The even vectors form an index-two sublattice, since \(q(x)\bmod2\) is a nonzero linear functional. It is invariant under \(\zeta_{2n}\), so it contains \(\pi I\); equality follows from \([I:\pi I]=2\). The dual of \(\pi I\) is \(\pi^{-1}I\), using \(\bar\pi=-\zeta_{2n}^{-1}\pi\). Its two cosets modulo \(\pi I\) outside \(I\) are exchanged by scalar rotation, since for such a \(y\) one has \(\pi y\in I\setminus\pi I\). The discriminant group here has exponent two because \(2\in\pi^2R\).

Each outside coset together with \(\pi I\) is an even unimodular neighbor. At odd primes its elements are locally integral. At two, transport to \(R\otimes\mathbb Z_2\) by the unitary isometry. The nontrivial coset of \(\pi^{-1}R/R\) has representative \((1+\zeta+\cdots+\zeta^{n-1})/2\), so all coefficients of \(2y\) are odd there. The sum of their squares is \(n\bmod8\), showing \(q(y)\in2\mathbb Z_2\). This proves evenness, and the index two over \(\pi I\) gives unimodularity. If \(E\) is either neighbor, the isometry exchanging them gives the exact identity
\[
          2\Theta_E=2\Theta_{\pi I}+\Theta_{\pi^{-1}I}-\Theta_I .
\]
The common short-window result covers all four terms, since the shadow cosets lie in the index-two overideal \(\pi^{-1}I\).
