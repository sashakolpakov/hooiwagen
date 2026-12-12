# Recovering a common subfield completion from a dyadic window

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(P=(p,\zeta_{2n}-\omega)\) for a split odd prime. Write \(q(x)=\sum_i x_i^2=n^{-1}\operatorname{Tr}_{K/\mathbb Q}(x\bar x)\) in the integral power basis. Fix an integer energy cap \(B\ge1\). At the first cut take \(E=K^+\). At later cuts take a smaller maximal real dyadic cyclotomic subfield, including \(\mathbb Q\). In each case \(E(i)\) is a dyadic cyclotomic field. All physical words stay in the original \(K\).

For one known column \(s\in R/MR\), leave its entire scalar unspecified and require \(x\bmod MR\in O_Es\). For \(M>128nB\), one bounded-rank quantum module-lattice call recovers an \(E\)-line containing **all** nonzero words satisfying the window through \(B\), or certifies that the window is empty through \(B\). The operation can also return a line on an empty window. At the first cut this reduces the rational dimension from \(n\) to \(n/2\). The bound applies even to nonunits and to words whose scalar vanishes at some residue places.

## One column

Let \(V\subset K\) be the known parent \(E\)-space, \(e=[E:\mathbb Q]\), \(d=\dim_E V\). Compute the integral lattice

$$
                 L_s=P\cap V\cap (sO_E+MR).
$$

Use any integral representative of \(s\), an integral basis of \(O_E\), and lattice sum and intersection by Hermite normal form. This module contains \(M(P\cap V)\) and has \(E\)-rank \(d\). The running time of the approximation call below depends on this parent rank.

Complexify formally to \(C=O_{E(i)}L_s\subset V\otimes_E E(i)\). Use \(q_C(u+i v)=q(u)+q(v)\) for \(u,v\in V\). The \(i\) in this expression is formal, including when the physical parent already lies in a CM field. Multiplication by every \(e_0\in E\) is self-adjoint for the physical metric. Thus multiplication by a complexified root of unity preserves \(q_C\), by expanding the real and imaginary parts and using \(\eta\bar\eta=1\). Generate the full integral \(O_{E(i)}\)-module by applying a power basis to generators of \(L_s\); clear a common denominator of the rational Gram for the approximation call. For every \(w\in C\), both \(2\Re w,2\Im w\) lie in \(L_s\). Indeed the coefficients are relative traces of integral scalars and of their multiples by \(-i\). The rational rank of \(C\) is \(D=2ed\le 2n\).

Theorem B(b) returns \(D\) rationally independent vectors with the \(j\)-th length at most \(F\lambda_j(C)\), where \(F=16D\) suffices. This is the published approximate quantum subroutine; its rank parameter here is \(d\). Its resource bound is quasipolynomial for dyadic degree and polylogarithmic module rank. Scale lengths back after the call. [Theorem statement and scope](PUBLISHED_BOUNDARY.md) · [Pinned statement](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean:426)

If any nonzero affordable \(f\) is in \(L_s\), then \(\lambda_1(C)\le\sqrt B\). Use a nonzero \(y\) from the two doubled parts of the first returned vector. It has \(q(y)\le (64n)^2 B\) whenever such an \(f\) exists. A larger output excludes an affordable word on a successful call. For each \(\sigma\in\operatorname{Gal}(K/E)\),

$$
          d_\sigma=y\,\sigma(f)-f\,\sigma(y)\ \in MR .
$$

The two reductions are multiples of the same \(s\) with scalars fixed by \(\sigma\). AM–GM over all embeddings followed by Cauchy–Schwarz gives \(|N d_\sigma|^{1/n}\le 2\sqrt{q(y)q(f)}\). A nonzero element of \(MR\) has absolute norm at least \(M^n\). Consequently the test \(M^2>4q(y)B\) makes \(y/f\) fixed by every \(\sigma\). Return \(Ey\). This same test works with **any** nonzero certified member \(y\in L_s\) and can be run using classical LLL whenever its actual output is short enough.

## Several columns and one approximation call

Fix \(r\ge1\) jointly allowed columns \(s_1,\ldots,s_r\). Replace \(sO_E\) in the integral intersection by \(\sum_l s_lO_E\). Define

$$
   T_j=(2F)^j\sqrt B,\qquad
   U_j=\operatorname{span}_E\{2\Re w_l,2\Im w_l:
                         \|w_l\|\le FT_j\},\quad 0\le j\le r ,
$$

using the **same list** from B(b) at every threshold. If \(k\) independent \(E\)-vectors of the window have length at most \(T_j\), their complexified root orbits contain \(2ek\) rationally independent vectors of that length. The first \(2ek\) outputs then meet the threshold, and belong to \(U_j\otimes_E E(i)\). Hence \(\dim_E U_j\ge k\). If an affordable \(f\) lies outside \(U_j\), a basis taken from the displayed physical generators together with \(f\) has length at most \(2FT_j=T_{j+1}\). It forces \(\dim_E U_{j+1}>\dim_E U_j\).

Take a power of two satisfying

$$
                    M>(r+1)!\,(\sqrt n\,2FT_r)^{r+1}.             \tag{1}
$$

For any \(r+1\) final physical generators \(y_j\), the matrix \((\sigma y_j)_{\sigma\in\operatorname{Gal}(K/E),j}\) factors modulo \(MR\) through the \(r\) columns \((\sigma s_l)_\sigma\), with the same coefficient matrix over \(O_E\) for every row. Each \((r+1)\)-minor therefore lies in \(MR\). Every conjugate of the determinant has magnitude at most the right side of (1), since every physical embedding satisfies \(|\rho y_j|\le\sqrt{nq(y_j)}\). All those minors vanish. The embedding matrix tests \(E\)-independence, by the separable splitting of \(K\otimes_E K\). Thus \(\dim_E U_r\le r\).

If an affordable nonzero \(f\) were outside \(U_r\), then \(\dim_E U_0\ge1\), and the preceding argument would force \(r\) further strict increases. This contradiction proves that \(U_r\) contains every affordable word of the window. It also handles cases where the first few short outputs span only a proper part of the required space. A directly observed violation of the rank bound indicates an error in the window, metric or arithmetic. The precision cost is \(\log M=O((r+1)^2\log(2nB(r+1)))\).

## Affine windows without paying for the offset in energy

The same construction applies to a known parent affine space \(c+V\) over \(E\) and a window \(x\equiv s_0+\sum_{j=1}^r u_js_j\bmod MR\), with arbitrary \(u_j\in O_E\). Work in \(K\oplus E\). Impose

$$
    x\in P,\quad t\in O_E,\quad x-tc\in V,\quad
    x\equiv ts_0+\sum_j u_j s_j\bmod MR .
$$

These are one homogeneous integral lattice computation with rational linear equations and integer auxiliary coefficients. The module has rank at most \(d+1\). Give it the physical metric \(q(x)+q(t)\), embedding \(t\) back into \(K\). A desired \((f,1)\) has cost at most \(B+1\) regardless of the size of \(c\). On the lifted module use the preceding proof with the actual rational rank after complexification, cap \(B+1\), and column count \(r+1\). For the minor step the embedding matrix has rows \(\sigma x\) and one additional row \(t\). Modulo \(M\) it factors through \(((\sigma s_0)_\sigma,1)\) and \(((\sigma s_j)_\sigma,0)\). These rows jointly test independence over \(E\). A rational basis for the returned space is obtained from its short integral generators. Slice it by \(t=1\); the result is empty or an \(E\)-affine space of dimension at most \(r\) containing every matching word through \(B\). Thus a single unknown real multiplier can be left free *in addition to* an affine offset.

## One filtration for constraints at different primes

The canonical filtration gives a smaller precision requirement. It also lets different moduli contribute to the same cut even when their permitted columns differ. Use the physical ambient lattice \(A=R\), or \(A=R\oplus O_E\) for the affine construction. Let \(\mathfrak a_j\subset O_E\) be pairwise coprime integral ideals. At place \(j\), require the reduction of the signal in \(A/\mathfrak a_j A\) to belong to a supplied module with at most \(r_j\) generators. Intersect these conditions, the parent equations and the original native check to obtain \(L\). In an affine application each \(r_j\) counts the homogenizing column. Write \(B_0=B\) in the homogeneous case and \(B_0=B+1\) in the affine case.

For any \(E\)-space \(U\subseteq EL\) of dimension \(k\), put \(A_U=A\cap U\). The quotient \(A/A_U\) is torsion-free and projective over the Dedekind ring \(O_E\); hence \(A_U/\mathfrak a_j A_U\) injects into the ambient quotient. Its order is \((N\mathfrak a_j)^k\). The permitted local image in it has order at most \((N\mathfrak a_j)^{\min(k,r_j)}\). CRT on \(A_U\) makes the separate index lower bounds multiply. Since the ambient physical Gram is integral, \(\operatorname{covol}(A_U)\ge1\), so

$$
        \operatorname{covol}(L\cap U)\ \ge\
                \prod_j(N\mathfrak a_j)^{(k-r_j)_+}.             \tag{2}
$$

To see the metric normalization exactly, write \(C=O_{E(i)}L\) and \(U_C=U\otimes_E E(i)\). The lattice \(L\cap U\) is a direct summand of \(L\) over \(O_E\), so \(C\cap U_C=O_{E(i)}(L\cap U)\). The index of \((L\cap U)\oplus i(L\cap U)\) in this extension is \([O_{E(i)}:O_E[i]]^k\). This follows locally by freeness of the rank-\(k\) module. For the maximal real dyadic field of degree \(e\), the index equals \(2^{e-1}\). Indeed \(O_{E(i)}\) has an orthonormal integral power basis for normalized trace, while \(O_E\) has the orthogonal integral basis \(1,\eta^j+\eta^{-j}\) for \(1\le j<e\), with squared lengths \(1,2,\ldots,2\), where \(\eta\) is primitive of order \(4e\). The real and imaginary copies are orthogonal. With normalized determinant defined as covolume to the reciprocal rational rank, (2) now gives

$$
  \operatorname{nd}(C\cap U_C)\ \ge\
   2^{-(e-1)/(2e)}
    \exp\!\left({1\over e}\sum_j(1-r_j/k)_+\log N\mathfrak a_j\right).
                                                                    \tag{3}
$$

Compute the canonical filtration of \(C\) and retain the prefix with slopes at most \(\sqrt{B_0}\). This prefix contains every point through that length: the projected tail has minimum normalized determinant strictly larger than the cutoff. The prefix, if nonzero, has normalized determinant at most the cutoff. By uniqueness it is stable under the complexified cyclotomic roots and under formal conjugation, both isometries of \(C\). Its rational span is therefore \(U_C\) for an \(E\)-space \(U\). The prefix is saturated. Apply (3) to that \(U\). Since the right side increases with \(k\), a strict lower bound greater than \(\sqrt{B_0}\) at \(k=r+1\) proves that \(\dim_E U\le r\). This is one quasipolynomial quantum call at polylogarithmic parent rank. The homogeneous real part gives the required containing subspace. In the affine construction take the slice \(t=1\) and subtract one from the retained dimension. [Canonical filtration and its cost](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean:390) · [Single-slope native determinant and its prefix-search limitation](REAL_SLOPE_FILTRATION.md)

For a single rational modulus \(M\) and at most \(r\) homogeneous columns, the sufficient precision becomes

$$
                      M>\left(2^{(e-1)/(2e)}\sqrt B\right)^{r+1}.
$$

At rank one this is less than \(2B\). For an offset and \(r\) free columns, use exponent \(r+2\) and \(B+1\). The original native index can strengthen (2) whenever it imposes an additional independent congruence on \(A_U\). For example the first full homogeneous parent has \(A_U=R\), so a native prime coprime to the selected moduli contributes an additional factor \(p\) at \(k=2\). For a general subspace one must first check its native image. Repeated congruences at the same prime cannot be charged as independent indices.

This filtration argument only uses integrality of the ambient Gram and self-adjointness of the \(E\)-action. Under an arbitrary such positive integral metric, formula (3) still holds, since scalar extension changes covolume through the indicated module index. The native coefficient bound in the leaf algorithm below is stated for the original coefficient metric. For a filtration child, its saturated physical basis also has controlled height: (3)'s exact index calculation and the upper bound on the prefix give \(\operatorname{covol}(A_U)\le(2^{(e-1)/(2e)}\sqrt{B_0})^{ek}\). In the physical coefficient metric its integral Plücker coordinates are bounded by this covolume. For an arbitrary Gram \(G\) insert the factor \(\lambda_{\min}(G)^{-ek/2}\) when converting metric covolume to ordinary coordinate volume. Ratios of the resulting minors provide rational equations of polynomial bit height, including in homogeneous coordinates for an affine slice.

## Pricing all local choices without enumerating their Cartesian product

At the first cut write \(f=a+\zeta b\) with \(a,b\in O_E\), \(E=K^+\). At \(\mathfrak a_j\) allow any of \(h_j\) written pairs \((u,v)\) times any integral local scalar. The pairs can vary between places. For a positive degree \(l\), put \(k=l+1\) and \(D_*=\prod_j(N\mathfrak a_j)^{h_j}\). Construct the \(O_E\)-module of rows \(c\in O_E^k\) whose homogeneous form \(C(S,T)=\sum_{i=0}^l c_i S^iT^{l-i}\) vanishes at each listed pair modulo its stated ideal. These are linear congruences and give index at most \(D_*\). The following test can price the entire list even if only some of its congruences hold for the desired pair \((a,b)\).

Extend the row lattice to \(R^k=O_{E(i)}^k\), where the ambient normalized coefficient metric has covolume one. Scalar extension squares the rational index here, by local freeness of \(R\) of rank two over \(O_E\). The first-vector bound in Theorem B(b), using minimum normalized determinant at most the full normalized determinant, gives a nonzero extended row of length at most \(16nkD_*^{1/(ek)}\). One of its doubled real or imaginary parts supplies a nonzero original coefficient row of length at most \(32nkD_*^{1/(ek)}\).

For each \(j\), let \(\mathfrak g_j\) be a divisor of \(\mathfrak a_j\) through which \((a,b)\) agrees with *some* allowed pair times a scalar. A complete miss contributes the unit ideal. The algorithm needs neither the matching pair nor \(\mathfrak g_j\). Its value \(C(a,b)\) belongs to \(\prod_j\mathfrak g_j\). On the other hand

$$
 |N_E C(a,b)|^{1/e}
   \le \sqrt{k}\,\|c\|\,
    \left(\prod_{\tau:E\hookrightarrow\mathbb R}
          \max(|\tau a|,|\tau b|)^{1/e}\right)^l
   \le \sqrt{k}\,\|c\|\,(2\sqrt B)^l .
$$

For the last inequality solve \(f=a+\zeta b\) and its conjugate for \(a,b\). At each place their absolute values are at most \(2|f|/|\zeta-\bar\zeta|\). The geometric mean of the denominators is at least one by integrality; the geometric mean of \(|f|\) is at most \(\sqrt B\). It follows that whenever

$$
 \prod_j N\mathfrak g_j >
       D_*^{1/k}\left(32n k^{3/2}(2\sqrt B)^l\right)^e,          \tag{4}
$$

the computed \(C\) vanishes identically at the physical projective point \([a:b]\). Factor \(C(S,1)\) over \(E\), keeping its linear factors and testing \([1:0]\) separately. This gives at most \(l\) actual real-field lines covering every such word. The finite certificate can substitute the measured length of any nonzero integral row, including a classical LLL output. One set of answers covers all choices and all agreeing subsets. Input list construction and subsequent descent on those lines remain part of the cost. This is the real-field, mixed-ideal version of the [dense projective interpolation test](DENSE_PROJECTIVE_PRICING.md).

A limitation can be checked before running mixed interpolation. Suppose all local pairs come from the same pool of \(s\) nonzero global native words \(g_i=u_i+\zeta v_i\), with \(\mathfrak a_j\) coprime to the real prime \(\mathfrak p=P\cap O_E\). If \(f\) lies on none of the source lines, each \(d_i=av_i-bu_i\) is nonzero. Every \(d_i\in\mathfrak p\) since \(f,g_i\in P\). The identity \((\zeta-\bar\zeta)d_i=\bar f g_i-f\bar g_i\) up to sign yields
\(|N_E d_i|\le 2^{e-1}(Bq(g_i))^{e/2}\), since \(|N_K(\zeta-\bar\zeta)|=4\). Each matched \(\mathfrak g_j\) divides one \(d_i\). Consequently a newly oriented line can match only

$$
          \prod_j N\mathfrak g_j
              \ \le\ \prod_{i=1}^s
                       {2^{e-1}(Bq(g_i))^{e/2}\over p}.          \tag{5}
$$

With match precision beyond (5), direct pricing of the source lines covers every qualifying word. This applies even to prime-dependent pools and to choices that change at every auxiliary place. It helps distinguish a genuine mixed acquisition at moderate precision from reidentifying a known global line at very high precision. Neither (4) nor (5) gives a lower bound for agreement at an unknown minimum.

## Total search and the remaining coverage requirement

For the actual split prime \(p\) there is an explicit bound on the **total number of correct local readings required along one path**. At a node of real-field degree \(e\), suppose the input supplies a menu of possible local spaces of dimension at most \(r\) at each available place over \(p\). Use the homogenized dimension for affine data. The locations of the correct readings can be unknown. Try all subsets of

$$
    h_e=1+\left\lfloor
          {e(r+1)\log(2^{(e-1)/(2e)}\sqrt{B_0})\over\log p}
                     \right\rfloor
$$

distinct places, and all menu choices there. The integer \(h_e\) can be computed by comparing integer powers. Each branch passes (3) at \(k=r+1\). Thus if one affine or homogeneous signal matches the menus at \(h_e\) sites, some computed child contains that signal. At the first real cut one local homogeneous line can be specified by the ratio of evaluations at a reciprocal root pair. A zero pair lies on every line. At subsequent cuts the local space acts jointly on the whole block above the real place. Knowing one unrelated scalar per block does not automatically specify that space.

On the successive real dyadic fields \(\sum e<n\). For \(p\ge 2^{n/4}\), \(L\) levels, cap \(B_0\le B+1\) and uniform bound \(r\) on the supplied local ranks, this gives

$$
            \sum_e h_e\le L+2(r+1)\log_2(2(B+1)).                \tag{6}
$$

In particular, for fixed \(r\) and polynomial \(B\), only \(O(\log n)\) correct readings are required **over the entire descent**, distributed according to the per-level thresholds. If each menu has at most \(H\) entries, the total branching for choosing their sites and values is at most \((n\max(1,H))^{\sum_e h_e}\). All failed subsets are included. This is a conditional minimum-covering theorem: a path for a common minimum must have the stipulated number of correct readings at each level. The number of available sites must also reach \(h_e\) on the levels charged this way. Direct bounded-dimensional leaves can be used once the remaining physical dimension is polylogarithmic.

There is a converse for covering an entire presented torus by literal projective readings. At the first cut, fix the zero mask and let \(G\) be the finite parameter group of a known torus coset. On mixed pairs the projective ratios have the form \(c_i\chi_i(v)\) for \(v\in G\). Include free scales in \(G\) and regard one-sided zero pairs as fixed lines. For any permissible set of sites \(S\), let \(I(S)=|\operatorname{im}(\chi_i)_{i\in S}|\). Each attainable joint reading covers exactly \(|G|/I(S)\) parameters. Therefore the **least number of fibers** needed to cover all of \(G\), even allowing different permissible site sets for different fibers, equals \(\min_S I(S)\). The lower bound is counting and the upper bound lists the image for a minimizing \(S\). If only coverage of a fraction \(\delta\) is required, the same counting gives the lower bound \(\delta\min_S I(S)\). For site sets of size \(h_e=O(\operatorname{polylog} n)\), the optimal set can itself be found in quasipolynomial time from generator logarithms by scanning the site sets and computing their joint image orders by integer Smith form. The preorder computation does not enumerate the large group. Without supplied logs, computing logs in the prime field can be charged to the quantum runtime. [Input torus operations](JOINT_TORUS_WINDOWS.md)

The unconditional torus that leaves every nonzero evaluation free shows the limit of this full-coverage requirement on an **actual minimum shell**. Take the true zero mask of a minimum \(f\); a scalar quotient between two nonzero reciprocal sites then ranges over all \(p-1\) values. Readings at one-sided zero pairs and vacuous constraints at two-sided zeros retain every \(\zeta^j f\). Those rotations span \(K\) over \(\mathbb Q\), and their affine span contains zero by negation. No proper real affine flat can contain all of them. Hence any successful fixed-reading branch returning one proper containing flat must use a genuinely mixed pair. Every such fiber covers at most a \(1/(p-1)\) fraction of the unrestricted parameters. Covering the whole torus by these proper cuts takes at least \(p-1\) fibers, exponential in the dense input family. This argument already gives the algorithm the correct zero mask.

More generally, consider terminal windows defined solely by positive polynomial equalities in the ordinary evaluations at this split prime. Allow coefficients chosen from the input or along an adaptive path. Let the degrees after substituting the zero mask be at most \(D<p-1\). If all equations on one leaf are identically zero on the torus, that leaf still contains the whole rotation orbit and cannot put its affordable physical words in one proper affine flat. Otherwise a nonzero restricted polynomial cuts out at most a \(D/(p-1)\) fraction of the formal parameter torus by the grid Schwartz–Zippel bound. This proves a lower bound \((p-1)/D\) on the number of these leaves in any cover of the **entire** torus by proper containing flats. In particular allowing affine offsets or several equations in one window does not remove the bound at \(D=1\). It gives no lower bound for covering the physically realizable short part alone, for negative branch tests, or for leaves that also impose arithmetic restrictions away from \(p\).

At a quadratic real-field descent, a child of dimension at most \(r\) has dimension at most \(2r\) over the next real field. Rebuild the next intersection in the original physical lattice. In the affine case retain the rational equations of the slice or recompute them from the short integral lifted vectors. Those physical generators have coefficient bit size \(O(\log(2FT_r)+\log(B+2))\), with the lifted parameters used for an affine node. Multiplying by an integral basis of the dyadic real subfield and rational elimination gives polynomial-height equations in the original coordinates. This resets the height at each cut, even if incoming offsets had large coefficients. Keep earlier congruences when an exact price for a specified branch is desired. For a search for any original word, it is safe to enlarge to the whole affine child while verifying final candidates in \(P\).

At the rational leaf, choose independent physical coordinate projections on the direction space. Enumerate the integer values in \([-\sqrt B,\sqrt B]\) of these at most \(r\) coordinates, reconstruct each entire word by affine linear equations and check energy, nonzeroness and the original evaluation. There are at most \((2\lfloor\sqrt B\rfloor+1)^r\) trials. If each node constructs and processes at most quasipolynomially many joint column families of polylogarithmic rank and controlled bit height, then the tree of depth at most \(\log_2 n+1\) has quasipolynomial **total** cost, including unsuccessful nodes. Use the confidence parameter of B(b) so the failure budget covers the whole tree. For native \(B=\operatorname{poly}(n)\) the leaf cost and the required precision fit that bound.

A Gaussian digit path in the ambient ring can supply one column \(s=\sum_{j<2a}(1+i)^j u_j g_j\bmod 2^aR\), at the path enumeration cost already established. The free \(O_E\) scalar is shared across this whole column. Independent scalars require distinct columns or a proved dependence between them. Construct such digit paths in the original \(i\)-stable ambient ring; a real child need only be stable over its stated real field. [Digit construction and costs](GAUSSIAN_DIGIT_COMPLETIONS.md)

To deduce worst-case exact SVP this still requires an input algorithm whose families cover a minimum at successive cuts, or another payable cut after a miss. For example, at the first half-field cut \(R\) is free of rank two over \(O_E\). The finite local ring \(A=O_E/2^aO_E\) has order \(2^{ae}\) and residue field \(\mathbb F_2\). Its primitive projective directions in \(A^2\) number \(3|A|/2\), by counting primitive pairs and dividing by \(|A^\times|\). This counts all primitive directions. A worst-case minimum-hitting bound would have to use further information from \(P\), the energy or the input guides.

## Classical checks

The replay uses HNF and exact-Gram LLL in each modular window, verifies \(4q(y)B<M^2\), then prices the saturated original real line by classical exact enumeration. An independent bounded-energy join afterward checks every match. The table reports squared energies. [Executable replay](../code/experiments/projective_dyadic_window.py)

| \(n,p,\omega\) | \(M\) | LLL incumbent | Minimum | Minima in tested windows | Minimum-producing saturated lines |
|---|---:|---:|---:|---:|---:|
| \(8,241,111\) | 8192 | 5 | 5 | 4 of 16 | 2 of 3 tested |
| \(16,99713,43978\) | 32768 | 10 | 8 | 6 of 32 | 7 of 16 tested |

At degree 16 the window LLL itself returns energy eight on three inputs, and all sixteen rank-eight line prices together take 288 enumeration nodes. Each source is an input LLL row above the cap, multiplied by a real modular unit and centered. The centered representatives lie off the recovered exact lines. The original rows already determine the same lines directly, so direct real-line pricing also attains the minimum on these fixtures. The theorem covers arbitrary supplied modular representatives; the finite runs establish neither uniform source selection nor a speed advantage over that baseline.

Two further classical tests separate joint acquisition from an individual source line.

* In degree sixteen the six ordered pairs from the first three native LLL rows give six affine windows. HNF in rank 24 and two independent short vectors with nonrational real last coordinates certify the winning affine line. Checking 480 coefficient tuples across all six windows gives the energy-eight word \(1+X+X^2+X^6+X^8-X^{10}-X^{13}-X^{15}\), outside all sixteen literal homogeneous source lines. Its fourth rotation lies on a homogeneous source line. Another row of the homogenized LLL also returns the word directly. The fixture and three-row cutoff were chosen retrospectively. [Affine replay](../code/experiments/affine_projective_dyadic_window.py)
* In degree eight at \(p=241\), use the eight systematic native basis rows and the four distinct real places over 17. After removing tuples realized by a single source, the search prices 3,128 mixed local assignments. The winning four directions have unique suppliers, respectively rows \(7,1,2,0\). The recovered energy-five word lies outside every systematic source real line even after all root rotations. Its window contains two of the sixteen minima. The exact classical test \(17>2\sqrt{5\cdot5}\) certifies the line; ordinary LLL already attains five by another word. This run pays for every tested allocation. [Mixed-place replay](../code/experiments/mixed_real_prime_windows.py)

The same input admits a cheaper choice directly from the menus. The two smallest local lists have seven entries each; the native place and those two places already give \(2p\cdot17^2>(2B)^4\). The early search runs precisely 49 full-rank HNF/LLL calls. Exact Gram–Schmidt bounds exclude 46 branches. The three remaining certified real lines require 27 integer tuples, after which the actual bounded words can be checked at both omitted sites. The resulting two matches are exactly those of the full 3,128-call comparison. Run the mixed-place replay with \(\texttt{--mode early}\) or \(\texttt{--mode compare}\). This is a classical example of selecting enough sites to make the rest of the cycle unnecessary.

## From a failed native menu to two complete degree-128 paths

At \(n=128,\ p=5233184513,\ \omega=3567123032,\ B=7\), the first real cut has \(e=64\). The fixed-site threshold is exactly eight, including the native site, since \(p^7\le 2^{63}7^{64}<p^8\). Generate all 128 ordinary exact-Gram \(0.99\)-LLL rows from the systematic native basis; their energies are 8 through 21. At each of the 64 reciprocal pairs use the local directions of **all** signed rotations of every row. This allows a different rotation and a different source at every site. The native root is the one place guaranteed by the original prime. Taking \(n\)-th powers of the nonzero ratios compares full rotation classes exactly. A zero source pair supplies no projective direction.

These menus contain 1,032,193 distinct readings summed over sites. Adding all 128 systematic basis rows and their rotations brings the sum to 1,523,776. For both pools, every one of the ten minimum orbits agrees at **exactly one** site, the native site. Rotational closure makes one representative per orbit sufficient for this audit. The menus are constructed before comparison with the reference shell. This excludes first-cut coverage by either of these individual-row rules on an actual native optimum. The same input has other successful source constructions, including LLL after reordering the root. [Coverage replay, \(\texttt{--audit128}\)](../code/experiments/mixed_real_prime_windows.py) · [Independent first-shell enumeration](IDEAL_CLASS_WINDOWS.md) · [Reordered-root witness](../code/experiments/reordered_prime_witness.py)

Allow each local supplier to be a difference of **two independently rotated rows**. There are polynomially many such words, and they can be generated from the input. To audit agreement efficiently after the menus are fixed, let \((F,\bar F)\) denote the two target evaluations at this site; the bar denotes the reciprocal site. For a rotated source with evaluations \((z,\bar z)\), hash \(z\bar F-\bar z F\). Two equal hashes on distinct evaluated pairs supply a difference with a nonzero pair on the target line. This tests occurrence for the reference target; the blind search in (6) instead branches over its input-generated readings.

The LLL rows alone give between one and seven matching places on each orbit. The combined LLL and systematic pool gives, in the saved orbit order,

$$
                 14,\ 11,\ 11,\ 15,\ 13,\ 13,\ 6,\ 19,\ 17,\ 9 .
$$

Thus nine of ten orbits meet the required eight first-cut readings after this renewal. The check used 4,194,304 rotated-pair evaluations and 38,536,689 reference defect tests, without materializing all pair differences. Presence at those sites is verified against known minimum representatives. The degree-128 blind search over unknown site/value assignments was not run.

The same original rows also supply the lower windows. Suppose a successful cut has returned the exact \(F\)-line \(V\), with \(F\) a real dyadic field. Compute \(A_V=V\cap R\) and reduce it at the split places over \(p\). At each \(F\)-place \(u\), its image \(U_u\) is a nonzero line in the block of evaluations above \(u\). Indeed the saturated rank-one module injects on reduction and the original ring is split. On this block use the reciprocal pairing

$$
           [z,w]_u=\sum_{\rho\mid u} z(\rho)w(\rho^{-1}).
$$

When \([w,w]_u\ne0\) for a generator \(w\) of \(U_u\), the map \(\Pi_u z=w[z,w]_u/[w,w]_u\) depends only on the already computed line. For a child \(E\)-place with two such parent places \(u,v\), any rotated-row difference \(g\) supplies the combined local reading spanned by \((\Pi_u g,\Pi_v g)\). Discard a zero pair or a place whose required projection is undefined. The site menu has at most the square of the number of rotated rows, hence polynomial size for these sources. Its full tuple lives in one \(E\)-block of the original coordinates. This construction uses no generator supplied by a minimum. In the reference audit, \(V=fF\) and both blocks of \(f\) are nonzero; a match can therefore be verified by computing \([g,f]_u/[f,f]_u\) and \([g,f]_v/[f,f]_v\) and requiring the two values to agree and be nonzero. The same difference-of-defects test handles both summands.

For any nonzero \(f\) of energy at most \(B\), the number of discarded parent places along its true tower has an unconditional bound. The totally positive integer \(H_F=\operatorname{Tr}_{K/F}(f\bar f)\) has mean \([K:F]q(f)\). Whenever the block of \(f\) vanishes, or its nonzero line is isotropic, its place divides \(H_F\). Hence at most \([F:\mathbb Q]\log([K:F]B)/\log p\) places over \(p\) can be bad. Summing over the dyadic real tower uses \(\sum_{j\ge1}n/2^j=n\) and \(\sum_{j\ge1}jn/2^j=2n\). At \(p\ge2^{n/4}\) at most \(4\log_2 B+8\) bad parent places occur in total. Good places still require a matching projected difference; merely spanning the two blocks supplies no equality of the two scalar readings.

The following table uses zero-based indices in the saved list of ten signed orbits. The parent at each lower test is the exact output line required on the preceding successful branch: a rank-at-most-one \(E\)-space containing \(f\) can only be \(fE\).

| Real degree after the cut | 64 | 32 | 16 | 8 |
|---|---:|---:|---:|---:|
| Required matching places \(h_e\) | 8 | 4 | 2 | 1 |
| Matching places on orbit 2 | 11 | 9 | 4 | 8 |
| Matching places on orbit 8 | 17 | 6 | 6 | 3 |

These are the two orbits that pass all four levels. Each needs only \(8+4+2+1=15\) correct local choices. Both saturated rank-eight leaves \(P\cap fE\) gave minimum energy seven in eleven exact enumeration nodes each. For each positive inherited reading the audit checks the two physical source terms directly on the original roots; it charges 8,388,608 rotated-term/root entries and 51,707,904 reference sort entries on the lower tests. One isotropic pair per orbit was skipped at the first inherited cut. The other two levels had no such exclusions.

This verifies that the stated blind, input-generated menu tree contains complete winning paths on this input, including its residual leaf search. The measured audit used the previously certified minima to find those paths. It does not time the blind quantum tree, and the cheaper reordered-root LLL method already recovers a minimum here. The remaining general question is whether these menus or a costed replacement always yield the per-level counts on one common minimizing orbit. [Full tower audit](../code/experiments/mixed_real_prime_windows.py)

## Blind signed completion on the degree-128 input

One ordinary LLL reduction at the original root suffices to discover a minimum on this input. Its shortest row has energy eight, so the search tests for an improvement through seven. Its **first** row has energy twelve and twelve nonzero sites. Take four of those sites in lexicographic order and copy their signs as unit coefficients. For a template of residue \(u\), try each signed monomial of residue \(v\) on an unused site. Look up \(-u-v\bmod p\) in a table of all signed pairs on distinct sites. Keep seven distinct sites and verify the resulting word in \(P\) with its original energy. The table has \(4\binom{128}{2}=32{,}512\) entries, all with distinct keys in this run.

The fifteenth template and 3,618th lookup give
\[
          -X^2-X^3+X^7+X^{18}-X^{76}-X^{94}+X^{113}.
\]
Its energy is seven. The independent exclusion through energy six certifies optimality. Two controls tested fifteen templates apiece with positive signs, using the same twelve sites or the initial twelve sites. Each exhausted 3,720 lookups without a hit. This completion covers a ternary energy-seven minimum whenever four correctly signed sites occur in the row menu. General inputs still require a bound on that overlap or a different acquisition rule. [Independent lower-shell certificate](../code/experiments/reordered_prime_witness.py)

Exhausting the first row's \(\binom{12}{4}=495\) templates took 122,760 lookups and discovered three signed rotation orbits without consulting the reference shell. Using these words to identify their parent lines, the subsequent projective audit recovered both complete paths in the preceding table. Each rank-eight leaf again had price seven in eleven nodes. This audit used 4,194,304 rotated-pair evaluations and 11,345,530 defect tests at the first cut, then 8,388,608 original-root/term entries and 15,040,512 sort entries at the lower cuts. These counts measure path verification after physical discovery. The cost of branching over unknown site assignments in (6) remains separate. Run `python3 experiments/blind_signed_completion.py --tower-rows 1` for discovery and verification together. [Signed-completion replay](../code/experiments/blind_signed_completion.py)
