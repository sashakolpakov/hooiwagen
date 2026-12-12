# Count joint dyadic quotient constraints at different precisions

Let \(n=2m\ge8\) be dyadic, \(R=\mathbb Z[\zeta]\) for \(\zeta\) of order \(2n\), and \(R_2=R\otimes\mathbb Z_2\). Put \(\pi=1+\zeta\) and \(\sigma(\zeta)=\zeta^5\). A quotient report at exponent \(d\) and precision \(q=2^k\) is \(u=\sigma^d(f)/f\bmod qR_2\), for some nonzero physical word \(f\). All reports below concern one common orientation of a word. The original odd-prime membership and energy checks are separate.

The exact size of the remaining congruence kernel can be computed before trying any physical words. A single quotient with larger fixed field has a closed formula, including ramified \(f\). For arbitrary combinations of exponents and bit depths there is an exact weighted-forest count on a unit chart.

## A quotient with any dyadic fixed field

Take \(d=2^c\mid m\), put \(\gamma=\sigma^d\), and let \(L=m/d\) be its order and \(e=2d\) the degree of its fixed field \(E\) over \(\mathbb Q_2\). At \(q=2^k\) with \(k\ge1\), write \(t=v_\pi(f)\). Then
\[
 \left|\{x\bmod qR_2:\gamma x=ux\}\right|
             =\frac{(q L)^e}{2^{\mathbf1_{L\nmid t}}}.                 \tag{1}
\]
This extends the Gaussian quotient formula to all the lower dyadic fields. The same size holds if the exponent is multiplied by an odd integer, since it generates the same cyclic subgroup. The cost of enumerating the indicated residues depends on \(e\), so one large fixed field generally calls for another cut. [Gaussian quotient case](COARSE_QUOTIENT_KERNEL.md)

Here is the exact torsion calculation. The basis of \(R_2\) over \(O_E=\mathbb Z_2[\zeta^L]\) is \(1,\zeta,\ldots,\zeta^{L-1}\). On its indices, \(\gamma\) multiplies by \(5^d\bmod L\), with a root-of-unity twist in each move. The fixed monomial is the first. For indices of order \(2^h\) modulo \(L\), \(h>0\), the permutation cycles have length \(2^{\max(0,h-2-c)}\) and their number is \(2^{\min(h-1,1+c)}\). At the end of a cycle of length \(\ell\), the exponent of \(\zeta^L\) in its twist has 2-order
\[
 v_2\!\left(j(5^{d\ell}-1)/L\right)=\max(0,2+c-h).
\]
The corresponding twist is never one. Eliminating the unit pivots of \(\gamma-1\) on a cycle leaves the one relation twist minus one. Its index in \(O_E\) is \(2^{2^{\max(0,2+c-h)}}\), and its quotient is killed by 2. Multiplying across all cycles of any one order \(2^h\) gives \(2^e\). Hence for \(H=\ker\operatorname{Tr}_{K_2/E}\) and \(C=R_2\cap H\),
\[
 [C:(\gamma-1)R_2]=L^e,\qquad 2C\subseteq(\gamma-1)R_2.
\]
The trace divided by \(L\) is projection onto the constant coefficient of this relative basis, since all other cycles have nontrivial terminal twists.

Dividing \(x\) by \(f\) changes the kernel calculation to that of \(\gamma-1\) on \(\Gamma/q\Gamma\), with \(\Gamma=\pi^{-t}R_2\). Scaling \(f\) by a rational power of two leaves the reports unchanged, so take \(0\le t<n\). We have \([\Gamma\cap E:O_E]=2^{\lfloor t/L\rfloor}\). The index of the relative constant-coefficient projection in \(E\) is \(2^{\lceil t/L\rceil}\). To see this without a trace-ideal formula, use \(2\Gamma=\pi^{n-t}R_2\). In characteristic two, write
\[
 (1+\zeta)^{n-t}=(1+\zeta^L)^{\lfloor(n-t)/L\rfloor}(1+\zeta)^b,
                  \qquad 0\le b<L .
\]
The remaining factor has constant relative coefficient 1, so its ideal has full projection onto \(O_E/2O_E\). This gives the stated projection index after dividing by 2. It follows that
\[
 [(\gamma-1)\Gamma:(\gamma-1)R_2]=2^{t-\lfloor t/L\rfloor},\qquad
 [\Gamma\cap H:C]=2^{t-\lceil t/L\rceil}.
\]
The fractional torsion inclusion gives \(2(\Gamma\cap H)\subseteq(\gamma-1)\Gamma\), so \(q(\Gamma\cap H)\) is contained in the image for every \(q\ge2\). Divide \(q^n\) by the image size \([(\gamma-1)\Gamma:q(\Gamma\cap H)]\) to obtain (1). [Fractional torsion inclusion](DYADIC_LOW_BIT_SCOPE_CUTS.md#fractional-relative-torsion)

## Mixed depths on a unit chart

If \(f\) is a dyadic unit, divide by \(f\) to make each report into a congruence \(\sigma^{d_j}z=z\bmod2^{k_j}\). This is a permutation of Gaussian monomials \(1,\zeta,\ldots,\zeta^{m-1}\) with twists in \(\{1,i,-1,-i\}\). Each condition is an edge
\[
                 z_v=\epsilon z_u\bmod\lambda^{a},
                 \qquad \lambda=1+i,\quad a=2k_j,
\]
on these monomials. The Gaussian coordinates each have \(T=2\max_j k_j\) bits in base \(\lambda\). The exponents need not be dyadic.

Take a maximum-weight spanning forest of the underlying graph, using precision \(a\) as edge weight. Change each vertex by a Gaussian unit to make all forest twists one. Every rejected edge has a forest path at least as precise as itself, by the greedy forest order. At its precision the forest already equates its two endpoints. Its sole extra condition is that the endpoint coefficient be divisible by \(\lambda^{\max(0,a-v_\lambda(1-\epsilon'))}\), with \(\epsilon'\) the remaining twist and with no condition for \(\epsilon'=1\). The two nontrivial valuation cases are \(1\) for \(\pm i\) and \(2\) for \(-1\).

At bit depth \(h\), retain forest edges of precision at least \(h\). One coefficient bit is shared per component. A component is forced to zero when any of its vertices has required divisibility at least \(h\). The number of assignments is therefore
\[
                        2^{\sum_{h=1}^{T} b_h},
\]
where \(b_h\) is the number of unforced components at that depth. After untwisting there are only coefficient equalities and divisibility by powers of \(\lambda\), so the bit choices at distinct depths are independent. This gives exact counts and a description of all reference assignments using only the requested exponents and bit depths.

## List a next quotient from the already supplied reports

For a compatible unit chart, let \(K_U\) be the additive reference kernel of the existing reports at a common final modulus. This ring contains \(1\). Exactly half of its elements are units, because reduction modulo \(\pi\) maps this additive kernel onto \(\mathbb F_2\). If \(f_0\) is any unit witness of the existing report congruences, all their unit solutions are \(f_0 K_U^\times\). The next quotient is the translate by \(\gamma(f_0)/f_0\) of the image of the homomorphism \(g\mapsto\gamma(g)/g\) on \(K_U^\times\). Its image size is exactly the ratio of the old and joint additive kernel sizes, since both unit subgroups have half their respective additive populations. This number is known before the next report is supplied. It can be used to select a refinement with an affordable number of potential values.

There is an explicit list procedure when that image size is affordable. For each nonzero uniformizer depth below the common modulus, HNF tests whether the reference kernel contains an element of exactly that order. Whenever it does, choose \(v_j\) of that order. The units \(1+v_j\) generate: divide a current unit by the generator matching the leading digit of its difference from one, increasing the depth each time. The common residue field is binary, so only one generator is required at each depth. Compute their next-quotient images and close the resulting finite group, then apply the one known translate. This work is polynomial in the data and the exact image size. It lists all compatible values before a new physical reading is available. Selecting the physically relevant value or pricing enough branches is still required.

## Reject inconsistent reports before pricing physical lifts

Form the actual linear congruence matrix \(\sigma^{d_j}-u_j\) on the original coefficients, adjoining the appropriate modulus columns before HNF. It gives the kernel size at the largest modulus and an ordinary integral basis for its preimage. At a prescribed ramified order \(t\), the kernel must have the same size as the reference with \(f=\pi^t\), even in the mixed nonunit case. Indeed multiplying \(x\) by the inverse of the unit \(f/\pi^t\) identifies the two congruence kernels. A different size rules out that order. A stronger test intersects the actual preimage with \(\pi^tR_2\) and checks for a basis element of order exactly \(t\). If none exists, the reports are not realized by any word of that order. If one exists, it is a local untwisting witness even if it is too long to be a physical answer.

These tests are polynomial in the written report data. Small mixed kernel size pays the physical residue enumeration, followed by centering or short affine lifts and the original lattice test. Consistency at the dyadic place alone gives no promise of an affordable native word. The first-shell restriction \(t<m\) leaves only \(m\) possible ramified orders. The cost of acquiring a covering collection of reports remains separate.

## Exact controls

Run with python-flint.

    python3 experiments/dyadic_quotient_tower.py

The replay verifies 162 single-angle cases at one to three bits with ramified orders up to \(n-1\), and 96 mixed cases against literal integer HNF in degrees 8 to 32. On \(n=8,p=881,\omega=767\), an independently audited minimum supplies the two reports \((d,k)=(1,2),(2,3)\). At their common final modulus, either one permits 65,536 residues, while their joint kernel has exactly 16,384. Original centering and membership checks return four words at the verified minimum of seven. From the first report alone the finite group procedure lists exactly four compatible next-report values, including the independently audited second report. Multiplying the second report by \(i\) gives a false tuple with only 16 residues and no dyadic unit in its preimage. The reports for this control are supplied, so the replay measures the joint cut and rejection price.
