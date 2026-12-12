# Recovering one tensor from its reduced norm and determinant

Let \(K=\mathbb Q(\zeta_{2n})\) for \(n\ge8\) a power of two. Use the half-field product \(P=C_FC_E\), its extension \(I=RP\) with \(I\bar I=R\), and the standard orientations of the two exterior squares. Put \(\eta=\zeta^2,\ s=\eta+\eta^{-1},\ u=\zeta-\zeta^{-1},\ \theta=\zeta+\zeta^{-1},\ \pi=1-\zeta\). The common real field is \(H=\mathbb Q(s)\) of degree \(d=n/4\), and \(\sigma(\zeta)=-\zeta\). For \(w\in P\) with coordinate matrix \(X\), the two measurements
\[
 b=\tfrac12(w\bar w+\sigma(w\bar w)), \qquad \delta=\det X
\]
determine the full Hermitian value \(h=b+u^2\theta\delta=w\bar w\). The same measurements of \(w\) apply when the physical word is \(\pi w\). [Half-field tensor identity and both branch metrics](HALF_FIELD_PRODUCT_ORDER.md)

**Fixed measurements.** Given \(I,P,b,\delta\), one can decide existence and return one realizing tensor in polynomial quantum preprocessing and
\[
  \operatorname{poly}(S)\left(1+\sum_{i=1}^k W_{i-1}W_i\right)
\]
additional work for any specified ordering of the \(k\) split conjugate pairs of \((h)\). Here \(S\) includes the supplied measurements, and the widths \(W_i\) below are computed from the actual ideal classes. If \(W_i\le n^{O(\log n)}\) throughout, this gives the requested quasipolynomial bound for this supplied pair. The subgroup intersection algorithm is the path case of the existing branch-tree solver. The extra tensor condition is resolved by one dyadic test, so backtracking to a different principal allocation is unnecessary. [Integral norm allocation and branch-width algorithms](ALLOCATION_BRANCH_WIDTH.md)

Reject \(h\) unless it is integral and totally positive. Each representing \(v\in I\) supplies an integral ideal \(A=(v)/I\) with \(A\bar A=(h)\). The valuations at conjugation-fixed primes must be even, and half of each is forced. For each split pair \(Q_i,\bar Q_i\) let the common valuation be \(e_i\). Start with the forced factors and all \(\bar Q_i^{e_i}\), and multiply this product by \(I\) to obtain \(J_0\). The possible ideals of a solution are exactly
\[
       J_0\prod_i (Q_i/\bar Q_i)^{a_i},
       \qquad 0\le a_i\le e_i ,
\]
subject to principality. Indeed the absolute square of any generator of a principal candidate differs from \(h\) by a totally positive real unit. Such a unit is a square in the maximal real dyadic field. The norm-prescribed generator algorithm therefore produces \(v\) with \(v\bar v=h\) on any successful candidate. [Unit signatures and the prescribed-generator test](ALLOCATION_BRANCH_WIDTH.md#the-finite-group-on-the-supplied-support)

Factor the supports of the written ideals and compute the valuation lattice of the corresponding \(S\)-unit group. The quotient of the integer valuation vectors by this lattice presents exactly the subgroup of the ordinary class group needed here. Write \(g_i=[Q_i/\bar Q_i]\) and \(t=-[J_0]\) in its Smith coordinates. Test \(t\in\langle g_1,\ldots,g_k\rangle\) first. At cut \(i\) put
\[
    U_i=\langle g_1,\ldots,g_i\rangle,\qquad
    V_i=\langle g_{i+1},\ldots,g_k\rangle,\qquad
    S_i=U_i\cap(t-V_i),\qquad W_i=|U_i\cap V_i|.
\]
Each \(S_i\) is a computable translate with exactly \(W_i\) elements, including \(S_0=\{0\}\) and \(S_k=\{t\}\). To construct it, lift both subgroups to full-rank integer lattices containing the diagonal relation lattice. An integer solution of \(Ux-Vy=t\) gives the offset. Its integer kernel maps onto the intersection lattice under \((x,y)\mapsto Ux\). Hermite form enumerates this intersection modulo the relation lattice in work polynomial in the input per output. No enumeration of the full class subgroup is needed. [Quantum computation on the supplied prime support](https://arxiv.org/html/2510.02280v2)

Join a reachable \(x\in S_{i-1}\) to \(y\in S_i\) if \(a g_i=y-x\) has a solution \(0\le a\le e_i\). Each Smith coordinate gives one elementary linear congruence. Their generalized Chinese remainder solution gives the least nonnegative exponent or detects inconsistency. Keep one predecessor and one such exponent. Every bounded solution gives a path through these cuts. Conversely a path ending at \(t\) gives the claimed principal ideal. For no orientation variables this is a single prescribed-generator test.

Every possible generator \(v\) with this \(h\) has the same dyadic valuation \(v_\pi(v)=v_\pi(h)/2\). The ideal \(I\) has dyadic valuation zero, since \(I\bar I=R\). Locally \(P\) is the product order times a unit, and it contains \(\pi^2 I\). At valuation zero one of \(v,\zeta v\) is in \(P\). At valuation one no scalar rotation is in \(P\). At valuation at least two \(v\) is already in \(P\), since \(P=I\) away from two. Test membership by the written bases. Multiplying by \(\zeta\) preserves \(h\), hence also both input measurements. A single valid class path suffices for either branch, even if its first generator needs this rotation.

## Large odd reduced norm and a unique commutative allocation

Take \(I=R,\ P=O_FO_E\) and \(w=\zeta(1+\zeta+\zeta^2)\). Its odd coefficients sum to two, so it is in the product order. The measurements are
\[
 h=(1+\theta)^2,\qquad b=3+s,\qquad \delta=2/u^2 .
\]
The ideal \((h)\) is the unit ideal because \(1+\zeta+\zeta^2=(1-\zeta^3)/(1-\zeta)\) is a unit. This gives a single allocation and a nonzero determinant. The norm of \(b\) is odd since \(s\) is zero modulo the dyadic prime. Pairing the conjugates \(s_i,-s_i\) gives \(N_H(b)=\prod(9-s_i^2)>5^{d/2}\). Thus even an odd reduced norm ideal of exponential size is compatible with immediate recovery once the two measurements are supplied.

Here \(\pi w=\zeta(1-\zeta^3)\) attains the canonical minimum two on \(\pi P\). Every word in \(\pi R\) has even coefficient sum modulo two, excluding coefficient squared length one. The full canonical parent has minimum one. There is also a legal metric for which these are winning parent data. Give \(R\) the integral squared norm \(q(v)=4\|v/(1-\zeta^3)\|_c^2\), where \(\|\cdot\|_c\) is the coefficient norm. Integrality follows from \(2/(1-\zeta^3)\in R\). The noninteger coset of \((1-\zeta^3)^{-1}R=\pi^{-1}R\) has half-integers in every coefficient, so its squared length is at least \(n/4>1\). The parent minimum is four with precisely the root-of-unity multiples of \(1-\zeta^3\) as minimizers. Their valuation is one, so the \(\pi P\) branch is required. Every winning \(w\) there has the displayed \(h,b,\delta\).

This metric family can also be recognized in field coordinates. On \(I=R\) compute \(c=N_K(\alpha\pi\bar\pi)^{1/n}>0\). Check \(c\) is rational and \((c/\alpha)=(\pi\bar\pi)\), then seek a prescribed generator \(\xi\) of \(\pi R\) with \(\xi\bar\xi=c/\alpha\). Success gives \(q(v)=c\|v/\xi\|_c^2\), so the same coset proof returns all shortest words and their measured values. For the displayed metric \(c=4\). This acquisition applies to the family directly from its weight. The general two-measurement algorithm still requires a source for those values.

## Lower bound for additive covers at the odd primes

Suppose the quaternion lattice has the local description \(M_2(O_{H,\mathfrak p})\) with reduced norm a unit times the determinant at every odd prime \(\mathfrak p\mid b\). The other odd primes have integral norm pairing. These hypotheses hold on the odd maximal-order part of the canonical product construction with locally unit norm ideals. Write \(\mathfrak b\) for the odd part of \((b)\) and \(B=N_H(\mathfrak b)\). Any list of additive sublattices integral for \(x\mapsto d^{-1}\operatorname{Tr}_{H/\mathbb Q}(\mathrm{nrd}(x)/b)\) that covers **all locally primitive feasible residues** modulo \(\mathfrak b\) contains at least \(B\) sublattices. This conclusion allows arbitrary abelian sublattices.

Indeed the finite group \(V=M_2(O_H/\mathfrak b)\) has order \(B^4\). It carries the determinant polarization divided by \(b\), paired by the normalized rational trace and taking the odd-primary part of the character in \(\mathbb Q/\mathbb Z\). The local determinant polar form is perfect, the different of \(H\) is supported at two, and \(d\) is a dyadic power. Hence this pairing on \(V\) is perfect. The image of any such integral lattice is isotropic because its polarized trace values are integers. This assertion uses the joint trace character on all primes over a rational prime, so it also permits cancellations across them. An isotropic subgroup has cardinality at most \(B^2\).

For \(\mathfrak p^a\Vert\mathfrak b\) put \(q=N_H\mathfrak p\). A primitive matrix with determinant zero modulo \(\mathfrak p^a\) has image a free rank-one direct summand. There are \(q^a+q^{a-1}\) such images and \(q^{2a}-q^{2a-2}\) ordered pairs of columns generating each. Every one of these matrices lifts to a solution of the exact local reduced-norm equation by adjusting the entry opposite a unit entry. The count is at least \(q^{3a}\), yielding at least \(B^3\) locally feasible residues by Chinese remaindering. Division by \(B^2\) proves the lower bound. It concerns covers of every locally feasible residue. The globally admissible words can occupy far fewer of them, as the unit example shows.

## Exact replay

Run \(\texttt{python3 experiments/tensor_norm_allocation.py}\) with SymPy 1.14 or later and PARI/GP. In degree 32 set \(P_a=(193,\zeta-a)\) and \(I=(P_{94}/P_{154})/(P_{99}/P_{39})\). This is extended from \(E\) because the numerator pair and the denominator pair are \(\rho=\sigma\bar{\phantom{x}}\)-orbits above the unramified prime. Use \(C_E=I\cap E,\ C_F=O_F\). Locally at two \(P=O_F C_E\) equals the product order. Take \(h=31(1+\theta)^2\), hence \(b=31(3+s)\) and \(\delta=62/u^2\). Its eight orientation pairs above 31 have residue degree two. The replay verifies the group labels by principal ideal identities and ties their order to the independently certified order-17 class. An exhaustive binary check finds 15 feasible allocations among 256. The largest cut group has order 17. The path computation returns one allocation and verifies the resulting field element, product-lattice membership and both measurements. This is a fixed-profile check on a nonprincipal ideal. [Replay](../code/experiments/tensor_norm_allocation.py) · [Independent order-17 certificate](../code/experiments/nonfree_class.py)

In the separate free family the odd reduced norms in degrees \(8,16,32,64,128\) are \(7,47,2207,4870847,23725150497407\), respectively. Exact degree-eight triangular enumeration gives 48 canonical \(\pi P\) minimizers at two and 16 twisted parent minimizers at four. The script also checks all targets of a small noncyclic class presentation and a finite-group example with eight independent order-17 pairs of variables. Its full group order is \(17^8\), its box has \(4^8\) points, and its path has maximum width 17. This last group presentation illustrates the complexity parameter independently of its realization by any cyclotomic class group.
