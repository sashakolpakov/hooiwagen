# The index needed to acquire a reflection

Let \(n\ge2\) be a power of two, \(K=\mathbf Q(\zeta_{2n})\), \(R=\mathbf Z[\zeta_{2n}]\), and \(\pi=1-\zeta_{2n}\). Give a full \(R\)-lattice \(L\) of ring rank \(r\) its positive invariant integral inner product \(B\). Write \(H\) for the Hermitian form, linear in its first argument, with \(B=\operatorname{Tr}_{K/\mathbf Q}H/n\), and write \(\mathrm N\) for ideal norm. The power basis is orthonormal for the normalized coefficient pairing. Consequently \(H(L,L)\subseteq R\), since the coefficients of \(H(y,x)\) are pairings of \(y\) with rotations of \(x\), up to signs. The same identity identifies the ordinary dual with the Hermitian dual.

Two index calculations answer different acquisition questions. The first concerns a reflection in the ordinary rational line \(\mathbf Qx\) on a scalar-stable sublattice containing \(x\). The second concerns the involution that changes sign on the entire \(K\)-line \(Kx\) and fixes its orthogonal complement. Both calculations apply to modules presented by a Gram matrix and scalar action.

## Keeping the vector and making its ordinary reflection integral

**Proposition.** Suppose \(L\) is unimodular and \(x\) is a shortest nonzero vector, with squared length \(E\). Set \(m=E/\gcd(E,2)\), \(\mathfrak b=H(L,x)\), and
\[
 N_x=\{y\in L:H(y,x)\in mR\}.
\]
There exists a full \(R\)-sublattice \(M\subseteq L\) containing \(x\) on which ordinary reflection in \(x\) acts integrally if and only if \(H(x,x)\in mR\). When this holds, \(N_x\) is the largest such \(M\), with exact index
\[
                  [L:N_x]=\frac{\mathrm N(mR)}{\mathrm N(mR+\mathfrak b)}.       \tag{1}
\]
For every fixed \(E\ge3\), this index is \(\exp(\Omega_E(n))\), uniformly in the lattice and in the choice of shortest vector.

*Proof.* A shortest vector is primitive in \(L\), hence primitive in any subgroup containing it. Ordinary reflection sends \(y\) to \(y-2B(y,x)x/E\). On a subgroup \(M\) containing \(x\), integrality of that reflection is equivalent to \(m\mid B(y,x)\) for all \(y\in M\). If \(M\) is an \(R\)-module, testing scalar rotations gives \(H(M,x)\subseteq mR\). Thus \(M\subseteq N_x\), and \(N_x\) itself works precisely when it contains \(x\). The image of \(H(\,\cdot\,,x)\bmod mR\) is \((mR+\mathfrak b)/mR\), which gives (1).

For the lower bound, let \(\mathfrak a\) be the ideal of evaluations \(\ell(x)\) for \(\ell\in\operatorname{Hom}_R(L,R)\). Local freeness gives \(x\in\mathfrak q^k L\) if and only if \(v_{\mathfrak q}(\mathfrak a)\ge k\), for any prime \(\mathfrak q\) and \(k\ge0\). Unimodularity gives \(\mathfrak b=\bar{\mathfrak a}\).

If \(2\mid m\), put \(i=\zeta_{2n}^{n/2}\). The ideal \((1+i)\) equals \((\pi^{n/2})\), and multiplication by \(1+i\) doubles squared length. Minimality implies \(v_\pi(\mathfrak b)=v_\pi(\mathfrak a)\le n/2-1\). The dyadic factor in (1) alone is at least \(2^{n/2+1}\).

For any odd prime \(\ell\mid m\), primitivity gives \(x\notin\ell L\), so \(\mathfrak b\) has valuation zero at some prime over \(\ell\). Each such prime is unramified of norm \(\ell^f\), where \(f=\operatorname{ord}_{2n}(\ell)\). Thus (1) is at least \(\ell^f\). If \(f=1\), then \(2n\le\ell-1\). Otherwise \(f\) is a power of two and
\[
 v_2(\ell^f-1)=v_2(\ell-1)+v_2(\ell+1)+v_2(f)-1.
\]
The smaller of the first two valuations is one, so \(2n\le(\ell+1)f\). In particular \(f\ge n/(\ell+1)\) in both cases. For fixed \(E\ge3\), some prime divides \(m\), proving the bound. The same lower bound on \([L:L\cap L']\) applies if \(x\) is primitive and ordinary reflective in a commensurable \(R\)-lattice \(L'\) containing it, since the reflection also preserves \(L\cap L'\) whenever its correction is an integer multiple of \(x\) there. ∎

## Finding the entire scalar line by an involution

Let \(0\ne x\in L\), put \(h=H(x,x)\), and keep the ideals \(\mathfrak a,\mathfrak b\) above. Define \(s(y)=y-2H(y,x)x/h\), and put
\[
 \mathfrak d=(h)(\mathfrak a\mathfrak b)^{-1},
 \qquad \Delta_L(Kx)=[L:L\cap sL].
\]
These quantities depend only on the line. The following formulas also apply when \(L\) has arbitrary positive determinant.

**Proposition.** The ideal \(\mathfrak d\) is integral, and
\[
                  \Delta_L(Kx)=\frac{\mathrm N\mathfrak d}{\mathrm N(\mathfrak d+2R)}. \tag{2}
\]
In particular \(s\) acts integrally on \(L\) exactly when \(\mathfrak d\mid(2)\). The largest \(s\)-invariant sublattice of \(L\) is \(L\cap sL\). For any full commensurable lattice \(M\) on which \(s\) acts integrally,
\[
            \Delta_L(Kx)\le [L:L\cap M]\,[M:L\cap M].                 \tag{3}
\]

*Proof.* Local coordinates give \(x\in\mathfrak aL\) and \(\{c\in K:cx\in L\}=\mathfrak a^{-1}\). Thus \(h\in\mathfrak a\mathfrak b\), and \(\mathfrak d\) is integral. Scaling \(x\) by \(u\in K^\times\) scales \(h,\mathfrak a,\mathfrak b\) by \(u\bar u,u,\bar u\), respectively. Since \(s^2=1\), its action identifies \(L/(L\cap sL)\) with \(sL/(L\cap sL)\). The latter quotient identifies with \((L+sL)/L\). The corrections \(2H(y,x)x/h\) therefore give its cardinality as the index of \(\mathfrak a^{-1}\) in \(\mathfrak a^{-1}+2\mathfrak b/h\). Multiplying both fractional ideals by the invertible ideal \(\mathfrak a\) preserves this index, giving \([R+2\mathfrak d^{-1}:R]\), equal to (2). The maximality of \(L\cap sL\) follows from \(s^2=1\). Finally take \(U=L\cap M\). Since \(U,sU\subseteq M\), the inclusion \(U/(U\cap sU)\hookrightarrow M/sU\) gives \([U:U\cap sU]\le[M:U]\). Also \(U\cap sU\subseteq L\cap sL\), proving (3). ∎

**Search algorithm.** Fix ring rank \(r\), an index budget \(W\ge1\), and input bit length \(S\). One can list every proper scalar line \(C\) with \(\Delta_L(C)\le W\) in bounded-error quantum quasipolynomial time when \(\log W\) is polylogarithmic in \(S\). Enumerate all full \(R\)-submodules of \(L\) of index at most \(W\). Starting at \(L\), take each kernel of a nonzero linear functional \(M/\mathfrak qM\to R/\mathfrak q\) for prime ideals with norm inside the remaining index budget. Every possible quotient has a composition series, so every required module is reached. The rank over each residue field is \(r\). Trial enumeration up to \(W\), finite-field factorization, and integer normal forms give at most \((2+nr W^{r+1})^{1+\lfloor\log_2 W\rfloor}\) paths. Hermite normal form keeps every visited module description polynomial in \(S+\log W\). [Small-index module enumeration](BLIND_SMALL_GLUE_FRAMES.md)

On each module compute its \(R\)-linear isometry group by Theorem 31.5 of *Galactic quasi-polynomial quantum algorithms for integral and module lattices*. Enumerate the group, keeping involutions whose minus eigenspace has \(K\)-dimension one. At fixed \(r\) the complete group has size at most \((2nr)^{O(r^3)}\), by bounding the possible roots of unity in a degree-\(nr\) characteristic polynomial and using the nondegenerate trace pairing on the span of the group. Saturate each resulting line in the original \(L\), remove duplicates, and verify \([L:L\cap sL]\le W\) by rational and integer linear algebra. Every required line occurs on its own \(L\cap sL\), by (2). Amplify the group calls against the stated branch count. This finds the saturated lines; computing an arbitrary shortest vector in one of them is the original rank-one problem with its restricted metric. [Theorem 31.5](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean#L340) · [Full finite-group size bound](BLIND_SMALL_GLUE_FRAMES.md)

## An exponential index on every shortest line

Let \(\Lambda_{24}\) be the even unimodular Leech lattice, of squared minimum four. Give \(L=R\otimes_{\mathbf Z}\Lambda_{24}\) the tensor product of the coefficient metric and the Leech metric. This has ring rank 24 for every \(n\). As an ordinary lattice it is the orthogonal sum of \(n\) copies of \(\Lambda_{24}\). Each shortest vector is \(\zeta_{2n}^j\otimes w\) for a Leech vector \(w\) of squared length four. [Leech lattice construction and minimum](https://people.math.harvard.edu/~elkies/M272.19/oct28.pdf#page=7)

Every such \(w\) is primitive. Perfectness of the Leech pairing gives \(\langle\Lambda_{24},w\rangle=\mathbf Z\). The saturated scalar line is \(R\otimes\mathbf Zw\), and taking \(x=1\otimes w\) gives \(h=4\), \(\mathfrak a=\mathfrak b=R\). Formula (2) yields \(\Delta_L(Kx)=2^n\) on **every** shortest line. Directly, \(s\) reflects each coefficient \(y\in\Lambda_{24}\) to \(y-\langle y,w\rangle w/2\), which belongs to \(\Lambda_{24}\) precisely when \(\langle y,w\rangle\) is even. These \(n\) independent parity tests give the same index.

By (3), any commensurable lattice making one of these scalar-line involutions integral has product of the two neighbor indices at least \(2^n\). The bound also applies to any scalar-linear unitary acting nontrivially by a phase on this line and fixing its orthogonal complement, provided it preserves the neighbor. Such a unitary has finite order, its phase is a power of \(\zeta_{2n}\), and some power of it acts as \(s\). This example bounds the neighbor-index method even though the visible orthogonal decomposition makes its own minimum immediate.

## Any reflection requires exponential index in a rootless unimodular parent

Suppose \(L\) is integral and unimodular and \(\mu(L)\ge3\) in squared length. If any scalar-stable finite-index sublattice \(M\subset L\) admits even one ordinary reflecting vector, then \([L:M]\ge(3/2)^{n/2}\). Neither retention of a shortest vector nor reflectivity of a parent minimum is required. By duality the same bound holds for \([A:L]\) of every scalar-stable finite overlattice \(A\supset L\) with a reflecting direction.

Write the primitive reflector of \(M\) as \(x=kv\), with \(v\) primitive in \(L\), \(k\) a positive integer. Put \(E=q(v)\), \(m=E/\gcd(E,2)\), and \(\mathfrak b=H(L,v)\). Reflectivity gives \(2B(y,v)/(kE)\in\mathbb Z\) for \(y\in M\). Apply this to every scalar rotation of \(y\). Then \(M\) lies in the kernel of \(y\mapsto H(y,v)\bmod mR\), and
\[
              [L:M]\ge \frac{m^n}{N(mR+\mathfrak b)}
                         \ge \frac{m^n}{N\mathfrak b}.
\]
Let \(\mathfrak a\) be the ideal of evaluations on \(v\) by the \(R\)-dual of \(L\). Locally in a free module it is the coordinate content, so \(v\in\mathfrak a L\). Unimodularity gives \(\mathfrak b=\bar{\mathfrak a}\), with the convention that \(H\) is linear on the left. Hence \(H(v,v)\in\mathfrak a\bar{\mathfrak a}\). Norm divisibility and AM–GM give
\[
          (N\mathfrak b)^2\le N_K(H(v,v))\le E^n .
\]
Thus \([L:M]\ge(m/\sqrt E)^n\). For odd \(E\ge3\) the base is at least \(\sqrt3\), and for even \(E\ge6\) it is at least \(\sqrt6/2\). If \(E=4\), membership in \((1+i)L\) would give \(q(v/(1+i))=2\), contrary to the hypothesis. At the unique dyadic prime this says \(v_\pi(\mathfrak b)<n/2\). With \(m=2\) the exact image index above is at least \(2^{n/2+1}\). This exhausts the integral lengths. The dual of an overlattice \(A\) is a scalar-stable sublattice of \(L=L^\#\) of the same index, and every reflection preserving \(A\) also preserves its dual.

This excludes creating a spanning reflection system by passing to a subexponential-index sublattice or overlattice of the rootless quaternary input, even when the desired word is a combination of several child roots. Containment is essential here. In every dyadic degree \(n\ge16\), an indecomposable quaternary graph of squared minimum four has a scalar-stable neighbor with spanning roots and index two on each side of the intersection. For \(n\ge32\) the neighbor even contains every shortest vector of the parent. Formula (3) concerns a prescribed scalar-line involution, while the index-two construction acquires roots outside the parent. [Index-two construction](TWO_SIDED_REFLECTION_NEIGHBOR.md) · [Using a verified system of reflections](REFLECTION_SPAN_SVP.md)
