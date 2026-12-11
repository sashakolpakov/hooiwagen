# Original unit arms from Galois symmetry of the physical profile

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), \(F=K^+\) real degree \(d=n/2\), and \(O=O_F\). Write \(\sigma=\sigma_5\) on the dyadic tower; its restriction generates \(\operatorname{Gal}(F/\mathbb Q)\), including the trivial case \(d=1\). Use a chart of the marked source \(L\) with its original Hermitian form. For a nonzero acquired anchor \(a\in L\), set \(h=H(a,a)>0\), so its physical energy is the mean of \(h\) over real embeddings. Choose an explicitly computed totally positive reference \(g\in F\), for example \(1\) or another positive Gram diagonal. For an unknown scalar unit \(u\) consider the physical profile divided by this reference,
\[
                         z=(h/g)u\bar u\in F_{>0}.
\]
The following algorithm applies even if the rank and generators of the unit group containing \(u\) are unavailable. All field and lattice tests use the original anchor and reference. An ordinary real rank bound on the centered circulant matrix of the conjugate logarithms of \(z\) suffices. A second criterion uses a measured energy gap.

## From a bound on log rank to an exact field section

Let \(e=[\mathbb Q(z):\mathbb Q]\). If \(e>1\), the real linear span of the cyclic translates of \((\log z_\nu-\operatorname{av}_\rho\log z_\rho)_\nu\) has dimension at least \(e/2\). It is enough to work in one period of length \(e\), a power of two. Every primitive order-\(e\) discrete Fourier coefficient is nonzero. Indeed for a primitive root \(\omega\) its vanishing, after removing a common repetition factor, says that
\[
             \sum_{j<e/2}\omega^j
               \log\!\left(\frac{\sigma^j z}{\sigma^{j+e/2}z}\right)=0
\]
at a fixed real embedding. Choose a rational basis among these real logarithms. It is linearly independent over the algebraic numbers by Baker's linear independence theorem for logarithms of algebraic numbers. Realness supplies independence from \(2\pi i\) in the original theorem. Expand the displayed relation in this basis. Since \(1,\omega,\ldots,\omega^{e/2-1}\) are rationally independent, every rational coefficient in every logarithm is zero. This would give \(\sigma^{e/2}z=z\), contrary to degree \(e\). The \(\varphi(e)=e/2\) nonzero modes give the real rank bound by diagonalizing the circulant. This qualitative use of transcendence requires no numerical logarithm decisions. For a bound just on the rational span of the cyclic translates, the same degree inequality follows elementarily from the rational representations of a cyclic dyadic group. [Baker, statement of the linear independence theorem](https://www.cambridge.org/core/journals/mathematika/article/linear-forms-in-the-logarithms-of-algebraic-numbers-ii/123780AC339E1DAD5460D936F2C863CE)

For a rank budget \(\ell\), take \(b\) to be the largest dyadic divisor of \(d\) at most \(\max(1,2\ell)\). Put \(\tau=\sigma^b\), \(E=F^\tau\), so \([E:\mathbb Q]=b\). On the protected branch \(e\mid b\) and \(\tau z=z\). Write \(u=\zeta^j v\) with \(v\) a real unit. This representation follows since \(u/\bar u\) is a root of unity, and an odd root exponent would express \(u\) as a rotation times \(1+\zeta\) times a real element, contrary to the parity of its dyadic valuation. [Unit phases and dyadic ramification](EXACT_ENERGY_MINIMIZATION_ON_SIGNED_UNIT_ORBITS.md#several-arms-with-nonnegative-cross-coefficients)

Set \(k=h/g\). Compute all field roots \(w\in F\) of \(w^2=k/\tau k\) and the two possible rational kernels
\[
                   V_w=\{v\in F:\tau v=wv\}.
\]
For each nonzero kernel, division by any nonzero member shows \(V_w\) is one-dimensional over \(E\). A protected \(v\) is in one of these kernels, since \(z=kv^2\). Thus every protected \(au\) belongs to one of the explicitly acquired subspaces \(\zeta^j aV_w\) of ordinary dimension \(b\). The computation uses polynomial-bit number-field factorization, rational nullspaces and multiplication matrices; it never tests whether a new section member is a unit. Intersect each subspace with \(L\) by integer normal forms and minimize the actual positive Gram on each nonzero intersection. If any protected orbit member is a global first, the least returned original word is one too. At one arm all rotations give equal minima by marking. This extends the fixed-ray square-root construction by allowing an unknown multiplier anywhere in the degree-\(b\) real subfield. [Fixed-ray kernel construction](real-square-profile-ray/README.md)

For \(s\) anchors with individually specified references and budgets, take the sum of the selected subspaces before intersecting with the original \(L\). A protected sum may have arbitrary cancellation. The section dimension is at most \(\sum_i b_i\) and at most \((4n)^s\) trials are needed, including all relative rotations. Exact ordinary SVP on each nonzero section and comparison in \(L\) recover a global first whenever one admits this representation. The cost after the charged anchor acquisition is \((4n)^s2^{O(\sum_i b_i)}\operatorname{poly}(n,\beta)\). A polynomial-size dictionary of possible anchors and references may be searched at an additional \(n^{O(s)}\) factor. Thus \(s=O(\log n)\), \(\sum_i b_i=O(\log^2 n)\) give strict quasipolynomial time independently of the binary height of the original coefficients. Taking \(g=h\) searches for low-conductor unit magnitudes; taking \(g\) of full conductor allows the actual physical profile \(hu\bar u\) to have full conductor even when the quotient \(z\) is rational.

## An energy threshold from the actual profile ideal

For fixed \(b,\tau,a,g\) put \(J=kO+(\tau k)O\), \(\delta=N_F(J)^{1/d}\), and \(\gamma=\operatorname{GM}(k)\). If \(z\ne\tau z\), then \(0\ne z-\tau z\in J\), since \(u\bar u\) is a real unit. Therefore \(\operatorname{GM}|z-\tau z|\ge\delta\). The identity \(((z+\tau z)/2)^2=z\tau z+(z-\tau z)^2/4\) and superadditivity of the geometric mean on positive vectors imply
\[
            \operatorname{GM}\big((z+\tau z)/2\big)
                   \ \ge\ \sqrt{\gamma^2+\delta^2/4}.
\]
For superadditivity, apply the scalar weighted AM–GM inequality at every coordinate to the two vectors divided by their respective geometric means, with weights proportional to those means. Set \(g_{*,\nu}=\min(g_\nu,(\tau g)_\nu)\). The coordinate inequality \(gz+(\tau g)(\tau z)\ge g_*(z+\tau z)\) and ordinary AM–GM give
\[
                q(au)\ \ge\ \operatorname{GM}(g_*)\,
                              \sqrt{\gamma^2+\delta^2/4}
                       \qquad\text{if }\tau z\ne z .
\]
Consequently a strict cap below this threshold forces the exact subfield condition on **every** orbit word through the cap. The norm of the fractional ideal and the real embedding comparisons for \(g_*\) use only the input. The product defining \(\operatorname{GM}(g_*)^d\) is an element at a chosen embedding of the normal field \(F\), computable by at most \(d\) conjugations and multiplications; rational powers and strict comparisons have polynomial bit cost since the numbers of factors and root degrees here are polynomial. At \(g=1\) the threshold squared is \(\operatorname{GM}(h)^2+N_F(hO+(\tau h)O)^{2/d}/4\). In particular \((h)=(\tau h)\) gives the factor \(\sqrt{5}/2\) above \(\operatorname{GM}(h)\). This criterion requires an orbit containing a global first for a global optimum conclusion. It can also be applied per arm with proved individual arm caps.

## A relative unit subgroup with arbitrary units in its kernel

One can allow a nontrivial correction to exact \(\tau\)-invariance by searching only the possible ratios \(\tau u/u\). Now let \(\tau=\sigma_5^b\) act on \(K\), so its fixed field has degree \(2b\). Let \(D\le O_K^\times\) be any written subgroup. For example, from a list of units \(w_j\) take \(D=\langle\tau w_j/w_j\rangle\); this covers all \(u\in\langle w_j\rangle\,O_{K^\tau}^\times\) without having the fundamental units of the latter field. Ratios of Gram entries can also be included when their unit ideals are verified by exact arithmetic. These dictionaries are formed from the written data and have a measured log rank \(l_D\).

Let \(c_\nu=\tfrac12\log(h_\nu/\operatorname{GM}(h))\), and let \(p\) denote mean absolute value on the real log coordinates. For \(q(au)\le\kappa\operatorname{GM}(h)\), the physical mean-log inequality gives \(p(v(u)+c)\le\log(1+\kappa)\), where \(v(u)_\nu=\log|\nu u|\). Subtract its \(\tau\)-translate. The ratio \(\psi=\tau u/u\) satisfies
\[
              p(v(\psi)+\tau c-c)\le2\log(1+\kappa).
\]
List the elements of \(D\) within this bound by the [actual signed-unit log algorithm](ALL_SIGNED_POWERS_IN_A_SMALL_RANK_SUBGROUP_OF_SCALAR_UNITS.md), including its exact torsion. For each candidate solve \(\tau w=\psi w\) on \(K\). Its rational kernel is zero or one-dimensional over \(K^\tau\). The corresponding original sections have rank at most \(2b\); they simultaneously retain all feasible choices of the fixed-field factor. Intersect and optimize as above. If \(au\) is itself a global first then \(\kappa=n\) suffices by the elementary determinant bound on \(aO_K\). For sums use separately proved arm caps, for example those of the [transverse two-arm bound](TWO_UNIT_ARM_SEARCH.md). The search cost per ratio list is \((2+l_D(1+\log(1+\kappa)))^{O(l_D+1)}\) times the fixed polynomial and center-height terms of the cited theorem. Products of lists and the sum of the section ranks must be charged for several arms.

On canonical unary ideals with \(g=1\), every small-rank one-arm profile lies in a proper real subfield when \(2\ell<d\). The existing class theorem puts **every** Hermitian value of a nonzero word through grade \(n\) outside all such subfields on all but an exponentially small fraction of these classes. Therefore a one-arm subfield profile cannot supply general coverage, even with an adaptively chosen anchor. This conclusion does not address a full-conductor reference \(g\) or a correlated sum of several arms. [Canonical class distance from proper CM subfields](../../IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield)
