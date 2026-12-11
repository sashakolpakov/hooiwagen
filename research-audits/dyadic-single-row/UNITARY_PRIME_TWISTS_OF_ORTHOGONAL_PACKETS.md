# Unitary prime twists of orthogonal packets

Alexander Kolpakov

Let \(K=\mathbf Q(\zeta_{2n})\), \(R=\mathbf Z[\zeta_{2n}]\), and \(E=\mathbf Q(\zeta_{2e})\), with \(2\le e\mid n\) dyadic. Write \(h=n/e\), \(q_\alpha(x)=\operatorname{Tr}_{K/\mathbf Q}(\alpha x\bar x)/n\), \(\mu\) for the first positive squared grade, and \(g=\det(G)^{1/n}\) for the squared determinant scale. Canonical unitary inputs have \(I\bar I=R,\alpha=1\) in some chart. Principal changes of chart transport the metric and ideal together.

For every sufficiently large dyadic \(n\) there are canonical unitary inputs with **trivial ordinary ideal-class stabilizer** and \(\mu/g=\Omega(\log^2 n)\) on which a deterministic algorithm returns an original shortest word and all ties in \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) time, for input bit length \(\beta\). Randomized construction supplies this growing minimum with high probability, and the solver computes its exact value. There is a deterministic construction at \(\mu/g=\Omega(\log^2 n/\log\log n)\). A separate linear-minimum version has polynomially many half-rank affine problems with explicit targets.

The transverse prime neighbor, the rotation count for its targets and the degree-128 example come from the acquisition and global-search dialogues, rounds 225–230. The earlier interval theorem already recovers nearby polarized extensions and transfers complete lists by short multiplication. The new family combines ordinary nonextension for polynomial-size split primes, direct recognition of all equal packets, and a complete physical search after twisting. [Descent between two ideal bounds](DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md#consequence-for-original-metric-shortest-vectors) · [Small-index tower lists](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md) · [Quadratic class obstruction](ACQUIRING_THE_QUADRATIC_EXTERIOR_CUT.md)

## Prime bank and physical transfer

Fix an integer \(L\) large enough that Linnik's bound supplies a prime \(p\le n^L,\ p\equiv1\bmod 2n\) at every sufficiently large \(n\). Scan the entire such bank if the prime is unknown. Trial division, scanning all residues of exact order \(2n\), and the \(n\) ideals \(U=(p,\zeta-u)\) per prime cost \(n^{O_L(1)}\) bit operations including misses. Finite initial degrees can be solved directly. [Xylouris, least prime in a progression](https://doi.org/10.4064/aa150-1-4)

Let \(B=cJ R\) for a fractional \(O_E\)-ideal \(J\), with \(\alpha c\bar c\in E\), and set \(I=(P/\bar P)B\) for one of the split prime ideals. In particular take \(c=\alpha=1,\ J\bar J=O_E\). The absolute norm of \(P/\bar P\) is one, so \(g(I)=g(B)\) and canonical unitarity is preserved. The \(h\) packets \(c\zeta^jJ\), \(0\le j<h\), are mutually orthogonal copies of \(cJ\) by the relative power basis and vanishing of \(\operatorname{Tr}_{K/E}\zeta^a\) for \(0<|a|<h\).

Fix \(k>L\). For large \(n\), \(\binom nk> n^L\). Evaluate \(p+1\) distinct sums of \(k\) different power-basis elements at the residue root for \(P\). A collision supplies nonzero \(s\in P\) with coefficient \(\ell_1\) norm at most \(H_0=2k\). Nonvanishing follows from rational linear independence. Thus the house of both \(s,\bar s\) is at most \(H_0\). Since \(sB\subset P B=\bar P I\subset I\) and \(\bar s I\subset\bar P I\subset B\),
\[
 H_0^{-2}\mu(B)\le\mu(I)\le H_0^2\mu(B),\qquad
 q_\alpha(\bar sx)\le H_0^4\mu(B)\quad\text{for every shortest }x\in I.       \tag{1}
\]

## Direct recognition and complete readout

Start in the written ideal chart or extract a temporary chart from a unary marked Gram. The orbit of any nonzero rational vector is a basis by irreducibility. The trace pairing recovers the transported weight by rational linear equations. Determinant bounds give polynomial bit height.

For each bank ideal \(U\), compute \(B_U=(\bar U/U)I\). Let \(\sigma(\zeta)=\zeta^{1+2e}\), a generator of \(\operatorname{Gal}(K/E)\) by \(v_2((1+2e)^{2^j}-1)=v_2(2e)+j\). For \(\mathfrak a=B_U/\sigma B_U,\ w=\sigma\alpha/\alpha\), check \(\mathfrak a\bar{\mathfrak a}=wR\), then decide and find a generator \((b)=\mathfrak a,\ b\bar b=w\). All solutions are the \(2n\) root multiples of one solution, since their ratios are units of house one. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

For each phase form \(V=\ker(b\sigma-1)\) and \(M=B_U\cap V\) by rational linear algebra and HNF. Require \(\dim_{\mathbf Q}V=e\), then check using the original Gram and lattice
\[
                       B_U=\mathop{\perp}_{j=0}^{h-1}\zeta^j M.                    \tag{2}
\]
For \(U=P\), \(b=c/\sigma c\) is among the trials, \(V=cE\), \(M=cJ\). Every accepted decomposition independently satisfies (2). All attempts have polynomial bit cost. Trying all allowed dyadic bottom degrees multiplies the cost by at most \(1+\log_2 n\).

For any passing \(B_U\), construct \(s\in U\) as above and verify both containments of (1) by HNF. Compute \(\mu(M)=\mu(B_U)\) by exact ordinary SVP. Set \(T=H_0^4\) and take an integer \(m>2\sqrt T\). In every class of \(M/mM\) find a closest representative to zero by ordinary affine CVP. Every point through \(T\mu(M)\) appears because two in one class would differ by a nonzero vector of length at least \(m\sqrt{\mu(M)}>2\sqrt{T\mu(M)}\). Filter the representatives by their actual grade. This costs \(2^{O_T(e)}\operatorname{poly}(\beta,n)\) including the \(m^e\) classes. [Micciancio–Voulgaris, deterministic exact SVP and CVP](https://doi.org/10.1137/100811970)

A word of \(B_U\) through \(T\mu(B_U)\) has at most \(\lfloor T\rfloor\) nonzero packets. Enumerate those supports and the corresponding tuples from the one computed packet list, paying \(n^{O_T(1)}2^{O_T(e)}\operatorname{poly}(\beta)\), and test the actual summed grades. For every nonzero surviving \(y\), test \(y/\bar s\in I\), minimize its original physical grade and retain every tie. Equation (1) proves coverage even if the recognized reference differs from the generating \(B\). At \(e=O(\log^2 n)\) this is strict quasipolynomial. On other inputs each accepted certificate is sound. Exhaustion reports failure of this specified recognition bank.

The existing interval theorem can instead be applied to \(\bar U I\subseteq I,B_U\subseteq U^{-1}I\), of width \(p^2\). Every polarized extension \(C\) it finds in this interval satisfies \(s C\subseteq I,\ \bar s I\subseteq C\) for \(s\in U\), so the same list transfer applies. On a true standard-half branch \(B_U/(\bar U\,\tau\bar U)\), with \(\tau\zeta=-\zeta\), is also a split overideal of \(I\) of index \(p^2\), since the two denominator primes together extend a half-field prime. These facts explain the overlap with the interval and small-defect solvers.

## Ordinary ideal class and its full stabilizer

Put \(F=K^+\), \(d=n/2\). The real unit \(1+\zeta+\zeta^{-1}=\zeta^{-1}(1-\zeta^3)/(1-\zeta)\) has negative signature at the odd angles in \((2\pi/3,\pi)\). Their number is the nearest integer to \(d/3\), odd for dyadic \(d\ge2\). The real Galois group is cyclic of order \(d\), and the orbit of an odd-weight vector spans the binary group ring \(\mathbf F_2[X]/(1+X)^d\), since its representing polynomial is a unit. Thus the signatures of units span all \(d\) signs. Real units modulo squares have dimension \(d\) by Dirichlet's theorem, so every totally positive real unit is a square of a real unit. In particular, if a fractional ideal \(A\) with \(A\bar A=R\) is ordinarily principal, a generator \(v\) has \(v\bar v\) such a unit. Dividing \(v\) by its real square root gives a generator \(b\) with \(b\bar b=1\).

For such \(b\), set \(D=\{z\in R:zb\in R\}\). When \(3\nmid ND\), Frobenius \(\sigma_3(\zeta)=\zeta^3\) gives \(\sigma_3 b=b^3\bmod3\) at all primes over three. If equality holds in \(K\), iteration makes \(b\) a root of unity. Otherwise \((\sigma_3 b-b^3)D^3\sigma_3D\) is a nonzero integral ideal contained in \(3R\). Each conjugate of \(\sigma_3 b-b^3\) has magnitude at most two. Consequently
\[
                                3^n\le 2^n(ND)^4.                      \tag{3}
\]
The general separation \((ND)^{2/n}>153/100\) for any nonroot norm-one element also suffices for polynomial primes. [Norm-one separation theorem](NEARBY_NORM_ONE_GENERATORS_AND_THE_RADIUS_TWO.md)

Write \(A=P/\bar P\). For every base class extended from the standard half field, \(I=AB\) cannot have \(\tau[I]=[I]\) if \(p^8<(3/2)^n\). Indeed \(A/\tau A\) has four distinct positions since \(P\) splits completely. Its reduced denominator is \(\bar P\,\tau P\), of norm \(p^2\). A principal generator normalized as above contradicts (3).

For the full stabilizer suppose \(h\ge4\) and choose \(\gamma\in\operatorname{Gal}(K/E)\) of order at least four. It fixes \([B]\) even after a principal change of chart. If some involution \(\delta\ne1\) fixed \([I]\), the fractional ideal with divisor
\[
                  (1-\gamma)(1-\delta)(1-\mathrm{conj})P              \tag{4}
\]
would be principal. The three involutions and identity form a Klein four group. On its positions \((1-\delta)(1-\mathrm{conj})P\) is nonzero, including the doubled difference at \(\delta=\mathrm{conj}\). The \(\gamma\)-translate lies in a disjoint coset, since \(\gamma\) is outside the Klein four and \(P\) splits completely. Thus (4) is nonzero, unitary, and the total negative multiplicity in absolute value is at most four. Its normalized generator would have nontrivial denominator of norm at most \(p^4\), impossible if \(p^{16}<(3/2)^n\). Every nontrivial subgroup of this finite 2-group contains an involution. The ordinary ideal-class stabilizer is therefore trivial. This excludes extension, even up to principal scaling, from every proper subfield. The comparison holds eventually for the entire polynomial prime bank.

## Acquisition and measurement of the family

At bottom degree \(e\) draw \(J=D/\bar D\) in a canonical unitary class. For all sufficiently large \(e\), a fraction \(1-\exp(-\Omega(e))\) of these classes satisfies \(\mu(J)\ge c_0 e\), for an absolute \(c_0>0\), and \(g(J)=1\). The split-prime class sampler supplies a written \(J\) in expected polynomial bit time with exponentially small statistical deviation from uniform. Its large numerical bottom prime has polynomial bit length and serves a different purpose from the polynomial-size top prime. Ordinary exact \(e\)-dimensional SVP certifies the attained grade. [Class minimum theorem](../../IDEAL_CLASS_MINIMUM.md) · [Unconditional canonical unitary sampler](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

Take dyadic \(e\asymp(\log n)^2\), \(B=JR\), and twist. Equations (1)–(2) give \(\mu(I)/g(I)\ge c_0 e/H_0^2\) on good draws. The original solver is deterministic on **every** draw and uses polynomial-bit input. Alternatively \(e=n/4\) yields a supply of canonical inputs with \(\mu(I)=\Omega(n)\) and trivial class stabilizer. Its one-cut search price is given below.

For fully deterministic generation take \(e\asymp(\log n)^2/\log\log n\) dyadic. Every \(O_E\)-ideal class has an integral representative \(D\) of norm at most \(X=\exp(O(e\log(2e)))\) by Minkowski and \(|\operatorname{disc} E|=e^e\). Enumerate rational primes up to \(X\), their prime ideals up to norm \(X\), and all sorted products up to norm \(X\), including \(O_E\). Deterministic polynomial-in-\(p,e\) finite-field factorization suffices at odd \(p\), and the dyadic prime is explicit. The number of such ideals is at most \(X^2\zeta_E(2)\le X^2\zeta(2)^e\). Even trying the full prime-ideal list at each product costs \(\exp(O(e\log(2e)))\). HNF entries have polynomial bit length in \(e,\log X\). Compute \(\mu(D/\bar D)\) for each \(D\) by exact ordinary SVP and retain the largest. Every canonical unitary class occurs, so the selected, individually measured minimum is at least \(c_0 e\) at large \(e\). This construction and the original-word solver both fit strict quasipolynomial time in \(n\).

## Exact one-cut price at a linear minimum

For any passing standard half split \(B_U=M_0\perp M_1\), put \(H=U B_U=\bar U I=I\cap B_U\). The equality follows by taking maximum valuations at \(U,\bar U\). Both indices equal \(p\). The mark has order \(2n\) on each nonzero element of \(I/H\), since its eigenvalue there is \(u^{-1}\). Choose \(1+(p-1)/(2n)\) outer targets \(z\in I\) representing the rotation orbits modulo \(H\), including \(z=0\). Let \(\phi:B_U\to B_U/H\simeq\mathbf F_p\) be the quotient map.

Decompose \(z=z_0+z_1\) in the two orthogonal physical spaces. For each \(a\in\mathbf F_p\), minimize the two physical affine grades on
\[
 z_0+\{v_0\in M_0:\phi(v_0)=a\},\qquad
 z_1+\{v_1\in M_1:\phi(v_1)=-a\}.
\]
HNF identifies empty fibers. Over \(a\) these compatible sums run through exactly \(z+H\), and the two minima add by orthogonality. For \(z=a=0\) take the cheaper nonzero axis SVP on \(M_i\cap H\). No other pair of targets admits zero. Thus at most \(2p(1+(p-1)/(2n))\) half-rank exact affine CVPs or axis SVPs return **one** original winner. Returning all ties this way requires all tied child answers and inverse rotations. Each child lattice is stable under \(\zeta^2\), and the shifts are genuine affine targets. The mark and prime-bank tests have polynomial bit cost. The remaining child cost is \(2^{O(n/2)}\operatorname{poly}(\beta)\) per call using ordinary exact CVP. The small-bottom complete list above gives the strict quasipolynomial search at its stated growing minimum.

For a concrete check take \(n=128,p=257,u=3,P=(257,\zeta-3)\), and the degree-64 base \(J=Q/\bar Q\) for \(Q=(257,\zeta^2-3^6)\). Then \(I=(P/\bar P)JR\) has exact grade five, attained by \(1+\zeta^2+\zeta^{10}+\zeta^{248}+\zeta^{216}\). The three permitted poles give, on each parity of coefficient indices \(j\), the centered residues of \(257x\) as \([A3^j+b\,3^{3j}]\), with \(b\) constant on that parity. These are the inverse-site geometric sequences of the negacyclic mark. The two sites with opposite roots combine into separate parity coefficients. Nonzero \(A\) normalizes to one by rotation. The exact squared sums minimized over \(b\) are \(241323,261112\) on the two parities for \(A=1\), and \(338212,338212\) for \(A=0,\ b\ne0\). If \(A=1\) both parity bounds add. If \(A=0\), a nonintegral word has at least one occupied parity. In either case the squared sum exceeds \(5\cdot257^2\). These bounds take at most \(4p\) scans of 64 coefficient readings.

An integral word of grade at most four is a sum of at most four signed monomials. Their evaluations \(t_i\) at 3 obey \(\sum t_i=\sum t_i^3=0\). Three nonzero terms would give \(3t_1t_2t_3=0\). For four terms the cube sum after eliminating the fourth is \(-3(t_1+t_2)(t_1+t_3)(t_2+t_3)\), forcing opposite pairs. Signed power-basis monomials map bijectively to \(\mathbf F_{257}^{\times}\), so the original coefficients cancel. The displayed five terms have distinct coefficient positions and vanish at \(3,3^3,-3^3\). The standard-half class obstruction applies since \(257^8<(3/2)^{128}\). The full-stabilizer theorem above has the additional hypothesis \(h\ge4\).
