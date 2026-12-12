# Shared same-characteristic slope probes have few selective places on a broad sign chart

Fix a physical sign cube on \(s\) unit positions of an original coefficient word. All other digits are fixed. Let \(\ell\) be an odd split auxiliary prime, with a root \(\alpha\) of order \(2n\). A common raw guard is a written additive map to \(\mathbb F_\ell^t\), with arbitrary rows that can depend on the native input. Condition on one attained value of that guard with mass \(\delta>0\) under uniform signs. At each auxiliary place \(\beta\), use

\[
           V_\beta(x)=(x(\beta),x(\beta^5),x(\beta^{-3})).
\]

The question is whether common raw rows in the **same characteristic** allow a large fraction of the local slope menus \([V_1^2:V_2V_3]\) to shrink. This setting does not meet the coprimality assumption of the earlier saturation theorem. [Coprime raw saturation](SATURATED_BINOMIAL_SLOPE_MENUS.md) · [Local binomial interpolation](LOCAL_BINOMIAL_RATIO_LISTS.md)

## Missing triples imply short joint frequencies

Put \(H_*^2=(\log(1/\delta)+3\log\ell)/2\). At a place whose conditional joint triple is missing a value, some joint frequency \((u_\beta,v_\beta)\in\mathbb F_\ell^t\times\mathbb F_\ell^3\), \(v_\beta\ne0\), obeys

\[
       \sum_{j\text{ free}}\left\|\frac{2\big(u_\beta R_j+
                    v_\beta(\beta^j,\beta^{5j},\beta^{-3j})\big)}{\ell}\right\|_{\mathbb R/\mathbb Z}^2
                 \le H_*^2.                                                     \tag{1}
\]

Here \(R_j\) is the written raw column and a residue represents any integer lift. Indeed the frequencies with zero auxiliary part give \(\delta/\ell^3\) at the missing triple by Fourier inversion. Thus at least one other coefficient has absolute value at least that much. On the sign cube a joint Fourier coefficient is a unit phase times a product of cosines. The bound \(|\cos(2\pi x)|\le\exp(-2\|2x\|_{\mathbb R/\mathbb Z}^2)\) gives (1). Every missing projective slope is a missing triple too. Positions fixed outside the cube only affect constant phases.

This is a finite input diagnostic if the written cube and raw target are available. Price \(\delta\) by an additive raw tape, then inspect the \(\ell^t(\ell^3-1)\) joint frequencies by their rational squared lengths. If none meets (1), the menu is full, with no three-evaluation physical transfer. The test is sufficient, since a short frequency alone does not certify a missing value. Under the uniform sign measure, at least \(1-\epsilon\) of the signs lie in raw bins with mass \(\delta\ge\epsilon/\ell^t\). This is a statement about the sign measure and does not assert the bound for a particular optimizer.

## One raw chart can explain only a few places in each multiplicative window

For odd \(a\bmod 2n\), take the window \(\beta=\alpha^{ak}\), \(k=1,3,\ldots,2w-1\), with \(w\le n\). The three tap exponents of the site indexed by \(k\) are \(\{k,5k,-3k\}\) modulo \(2n\). Each site shares a tap with at most nine sites including itself: any equality determines the other \(k\) from one of nine ratios of the three multipliers. Among \(9r\) sites with missing triples one can therefore select \(r\) disjoint tap sets. Take one short frequency per selected site.

Choose \(1\le M<\ell\) with \((M+1)^r>\ell^t\). Compare all \((M+1)^r\) bounded linear combinations of their raw vectors \(u_\beta\) in \(\mathbb F_\ell^t\). A collision gives a nonzero relation \(z\in[-M,M]^r\) cancelling the common raw part. This is an existence proof and the box need not be enumerated. After cancellation the combined auxiliary sequence is the evaluation at \(Z=(\alpha^a)^j\) of a Laurent polynomial \(F(Z)\) with exponents in \([-3(2w-1),5(2w-1)]\). It is nonzero and nonconstant since the tap sets are disjoint and the nonzero bounded multipliers are units modulo \(\ell\). The distance to the integer lattice satisfies the triangle inequality, so (1) gives

\[
               \left(\sum_{j\text{ free}} \|2F((\alpha^a)^j)/\ell\|_{\mathbb R/\mathbb Z}^2\right)^{1/2}
                     \le rM H_* .                                                  \tag{2}
\]

An elementary finite lower bound is available. Clearing the negative exponents from \(2F-u\) gives a nonzero polynomial of degree at most \(D=16w\), so each residue has at most \(D\) occurrences. If \(s\ge4D\), at least \(s/2\) of the free sites have centered residue of magnitude at least \(s/(8D)\). The left side of (2) is at least \(s^{3/2}/(\sqrt{128}D\ell)\). If this lower bound is larger than \(rM H_*\), each window has fewer than \(9r\) sites with missing triples. Each place occurs in exactly \(w\) windows as \(a\) varies over the odd exponents. Double counting gives strictly fewer than \(9rn/w\) such places in total.

The same argument improves when \(s\ge\gamma n\) for a fixed \(\gamma>0\). In the full multiplicative subgroup of order \(2n\), the number of values of \(2F\) in the centered interval of fractional radius \(\gamma/32\) is at most

\[
                2n(\gamma/16+1/\ell)+O(w\sqrt\ell\log\ell).
\]

Indeed expand the subgroup indicator by multiplicative characters and the interval by additive Fourier coefficients. The mixed Weil bound for each nonconstant additive phase is \(O(w\sqrt\ell)\): the poles at zero and infinity, when present, have orders at most \(6w\) and \(10w\), and for \(10w<\ell\) at least one of these orders is prime to \(\ell\). A multiplicative twist by a character on \(Z\) changes the bound only by an absolute constant in its linear dependence on \(w\). The interval's Fourier \(\ell^1\) norm is \(O(\log\ell)\). If \(w\sqrt\ell\log\ell=o(n)\), the estimate ensures that at least \(s/2\) of the actual free sites lie outside the interval. This bounds the left side of (2) below by \((\gamma/32)\sqrt{s/2}\). [Cochrane and Pinner, mixed and pure additive bounds, Theorem 1.1](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

For example, with \(\ell\le n^{2-\eta}\), \(w=\lfloor n^{\eta/4}\rfloor\), \(t\) polylogarithmic, and \(\log(1/\delta)\le n^{1/2-\epsilon}\), choose \(r=16t+1\) and \(M=\lfloor\ell^{t/r}\rfloor\). Then \(M<\ell\), the collision box is large enough, and \(rM H_*=o(\sqrt n)\). The fraction of places with any missing triple is \(O((1+t)n^{-\eta/4})\). Thus only that fraction can contribute a selective local slope list. The earlier dense-native unit bound applies after few literal pins on almost every hard input. For this same-characteristic statement, the mass condition is an additional hypothesis on the reached raw bin. [Unit count on the dense native shell](SATURATED_BINOMIAL_SLOPE_MENUS.md#dense-original-native-inputs)

This theorem allows arbitrary shared rows and arbitrary raw targets per rational auxiliary prime. It requires the same rows and sign cube within each such prime. A separate raw matrix per place can simply include that place's three additive evaluations and yield a singleton. Sparse informative sites can also accumulate across many different rational primes. The result bounds their supply per common raw chart and does not rule out such accumulation.

The bound gives a screen on an entire panel before interpolation. A full menu at a degree-\(d<\ell\) place of chosen multiplicity \(m_Q\) puts every row coefficient in \(Q^{m_Q}\), by the unit Vandermonde minor. Thus all full places contribute at least their normalized norm factor to the length of any interpolating row. Only the selective places can pay the remaining strict norm gap. If \(9r_\ell n/w_\ell\) is the bound for each common chart, the total available log norm divided by \(n\) is at most \(\sum_\ell 9r_\ell d\log(\ell)/w_\ell\), since \(m_Q\le d\). A value below \(d\log(2B)\) rules out the measured gap even before paying for the interpolation lattice. A panel with sufficiently many primes can exceed this screen.

## Small exact correction lists when alignment is real

There is a direct algorithm on the opposite measured case. At a written place, let \(V_j=(\beta^j,\beta^{5j},\beta^{-3j})\) for each free coordinate. If the same raw matrix admits \(D R_j=V_j\) except on at most \(k\) unknown columns, acquire a valid \(D\) and exception set with at most \((t+1)^{k+1}\) linear solves. On the current candidate columns, solve the three row systems. In any inconsistent row system there is an inconsistent subsystem on at most \(t+1\) columns, by a basis of augmented constraints. At least one column in that set must be exceptional, so branch on removing it. Stop at depth \(k\). This is parameterized by the measured residual support and uses no supplied physical signs. A stated \(k\)-cap that fails incurs only the same bounded work.

At raw target \(r_0\), the full auxiliary triple belongs to the list

\[
   V_{\mathrm{fixed}}+D(r_0-R_{\mathrm{fixed}})+
                   \sum_{j\text{ exceptional}}(V_j-D R_j)\varepsilon_j .
\]

The list costs \(2^k\) sign choices and is a safe overmenu after projecting to slopes. It can be smaller if correction columns repeat: if there are \(a_i\) copies of a written correction vector up to sign, replace their contribution by its \(a_i+1\) attainable signed sums. For an ordinary bounded-digit chart the correction cost is the product of the exceptional alphabet sizes. When the complementary raw matrix is square invertible, each correction assignment also gives the exact remaining digits by linear solve at the same cost, and the physical alphabet and all original guards can be checked. With p-dependent centered native rows one need not store an \(\ell^t\) raw counter: if row \(j\) is a multiple of the native evaluation modulo \(p\), its raw integer value is \(p c_j\), with \(|c_j|\le\lfloor \sqrt{Bq(R_j)}/p\rfloor\). Try the product of these small **integer** carry ranges or use separately priced raw targets. The product and the exceptional alphabets are both charged. A small correction table alone does not select the correct carries on a general input.

## Exact finite diagnostics

On the certified \(n=16,p=1339595329,\omega=883076943\) minimum of energy 15, use the same 14 free unit signs as the coprime-menu audit. A same-characteristic raw row equal to the first auxiliary reading at a place above 97 and conditioned at that reading's actual nonzero value leaves 168 signs. Its menu has 80 of 98 projective slopes and excludes zero, which was attained on the unconditioned cube. This is a constructed alignment and a known target, distinct from a supplier for unknown targets.

A second check uses only centered rows of the original native evaluation. Greedy rank gives scales \(1,2,3,4,5,6,7,8,10,11\), with rank ten on the free signs at both 97 and 193. At the named raw carries of the reference word, four exceptional signs give 16 trials per field. The 32 local overmenus have sizes 13 through 16, and checking pivot signs recovers the single exact word on this bin in either field. The original minimum is independently certified by 77 exact lower-grade sphere nodes. The source-row schedule is computed from the input and the written envelope. The replay supplies that envelope and its raw targets; the independent integer carry box has 1,559,543,139 tuples, so the demonstration does not establish a cheap blind carry choice. [Exact named-bin replay](../code/experiments/shared_characteristic_slope_probes.py)
