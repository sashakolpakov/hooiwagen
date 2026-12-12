# Decoding and pruning the cyclic labels of a canonical unitary ideal

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n=2m\), \(R=O_K\), \(i=\zeta^m\), and \(q_0(w)=\operatorname{Tr}(w\bar w)/n\). In the power basis \(q_0\) is ordinary Euclidean squared length. For each canonical unitary input \(I\bar I=R\), the cubic real-arm construction computes a marked isometry to \(\Lambda=B/\bar B\), where \(B\subset R\) has \(R/B=\mathbb Z/q\) with \(q\) odd. This note prices a joint search over its actual reflection labels. An integral unimodular unary marked Gram has an effective canonical model. [Cubic graph and transport](CUBIC_REAL_ARM_GLUE.md) · [Canonical conversion](DETERMINISTIC_HALF_FIELD_FACTORS.md)

## The label is one coset of \(B\)

The original ideal is \(D/\bar D\), \(D=I\cap R\). The pencil gives \(B=bD\), \(b=x+ty\), \(y\ne0\), and the isometry is multiplication by \(b/\bar b\). At each \(p^e\Vert q\), \(B\) is \(P^e\) at one split place \(P\) and trivial at the others. The relaxed reflection graph in the native physical coordinates of \(\Lambda\) is \(\bar B^{-1}=R+\Lambda\). Its outer label \(h\) gives its class modulo \(R\). On true words this is exactly the \(h=\ell(X)\) of the cubic graph, with its specified unit normalization. Indeed, at the exceptional real site the relaxed equation is \(Y=\gamma(X-2h)\). Evaluating \(X+iY\) on the side \(P\) where \(i=-\gamma\) gives \(2(X-h)\bmod p^e\). On the opposite side it gives \(2h\bmod p^e\). The polarization divides by a unit at \(P\) and by an element of valuation \(e\) on the opposite side. The inner row enforces \(v_P(w)\ge e\), and \(h=0\) removes the opposite pole. Thus
\[
 \Lambda\cap R=B,\qquad \Lambda/B\simeq\bar B^{-1}/R\simeq\mathbb Z/q .
\]
The identity \(\Lambda+R=\bar B^{-1}\) follows also from \(B+\bar B=R\). Compute the label row on the supplied \(\Lambda\) basis using the real projection and evaluation in the cubic graph. Integer linear algebra gives \(u\in\Lambda\) with label one. The entire true fiber at \(h\) is \(hu+B\), including at nonunit \(h\). The case \(q=1\) directly gives the cube.

The exceptional-prime progression of the additive-cyclic pencil permits every sufficiently large \(t\) in the same progression. Fix a cap \(E_{\max}\), taking \(n\) for exact SVP. In a fixed ordinary basis of \(D\) write \(X_0,Y_0\) for its power-coordinate matrices after multiplication by \(x,y\). These matrices, and the progression, precede the choice of \(t\). Put
\[
 a=\|X_0\|_F,\qquad s=(\operatorname{tr}((Y_0^{\mathsf T}Y_0)^{-1}))^{-1/2}>0,
 \qquad K_t=X_0+tY_0 .
\]
Choose \(t>0\) with \(ts-a>2\sqrt{E_{\max}}\). Squared rational comparisons or conservative integer bounds suffice, and the progression and threshold have polynomial binary length. The basis \(K_t\) of \(B\) has least singular value at least \(ts-a\). For a given label put \(v=hu\), form \(z=-\operatorname{round}(K_t^{-1}v)\) componentwise, and test \(v+K_tz\) in the physical metric. Any lift through the cap has \(\|K_t^{-1}v+z\|_2<1/2\). This proves uniqueness and exact recovery, including exact rejection of empty fibers. Only the zero word passes at \(h=0\). Multiply an accepted word by \(\bar b/b\) to return an original word. Checking the Gram inequality \(K_t^{\mathsf T}K_t\succ4E_{\max}I_n\) also certifies any fixed chart that already has this property. [Integral pencil and previously known supplied-coset rounding](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md#use-in-a-marked-search)

This gives \(q\,\operatorname{poly}(\mathrm{bits})\) deterministic time or \(\sqrt q\,\operatorname{poly}(\mathrm{bits})\) bounded-error quantum gates for one exact winner. The coherent cost oracle has polynomial-size rational arithmetic, sends empty or zero-only fibers to a sentinel, and can be uncomputed. Here \(q=|\det K_t|\) belongs to the chosen sufficiently large pencil. The original \(q^2\) dynamic program remains valid on the initial chart, whose modulus can be substantially smaller. All candidates and failures are charged at their respective moduli. [Quantum minimum finding](https://arxiv.org/abs/quant-ph/9607014)

## Exact joint projection test on arbitrary label intervals

Let \(U\subseteq\mathbb R^n\) be a rational \(k\)-plane with orthogonal projector \(\pi\), \(1\le k\le n\). Compute \(K_U=\pi B\), \(P_U=\pi\Lambda\) by rational projection, denominator clearing and column HNF. Both are full lattices in \(U\). Given a closed squared cap \(E\ge0\), a label is admissible when at least one point of \(h\pi u+K_U\) has squared length at most \(E\). This requires one common projected lift in all \(k\) dimensions. Distinct labels with the same projection coset each qualify. In particular, a zero projected value may belong to a nonzero outer label.

For a closed integer interval \([l,r]\subset[0,q-1]\), let \(C\) be a rational \(n\times k\) basis matrix of \(K_U\) and \(v=\pi u\). An admissible label occurs precisely when
\[
 l\le h\le r,\qquad (h,z)\in\mathbb Z^{k+1},\qquad
                  \|hv+Cz\|_2^2\le E .                                \tag{1}
\]
Each feasible \(z\) has length at most \(\|C^+\|_F(\sqrt E+q\|v\|_2)\), with \(C^+=(C^{\mathsf T}C)^{-1}C^{\mathsf T}\). Add the corresponding integer box using an upper bound of polynomial bit length. Linear interval and box violations have coordinate separators. For a point \(x_0=(h,z)\) violating the quadratic constraint \(F(x)=\|[v,C]x\|^2-E\le0\), the rational halfspace \(\nabla F(x_0)^{\mathsf T}(x-x_0)\le-F(x_0)\) contains every feasible point and excludes \(x_0\). Clear denominators and apply bounded integer feasibility for quasiconvex polynomials of degree at most two. Strict-input formulations can relax each integer-valued right side by \(1/2\). At \(l=r\) substitute \(h\) first. At \(E=0\) the equation is the rational linear system \(hv+Cz=0\), also decidable directly by integer linear algebra. All bit bounds are polynomial in the chart, plane and cutoff. [Hildebrand and Köppe, bounded quasiconvex integer optimization](https://arxiv.org/abs/1006.4661)

Bisect the label interval, discarding each empty subinterval by (1). If \(L_U(E)\) labels are admissible, there are \(O(1+L_U(E)\log(2q))\) node tests, including failed tests. At a singleton apply the exact full-dimensional coefficient decoder above. A projected witness on its own can exceed the physical cutoff when lifted. If a shortest vector is the objective, choose the pencil once at \(E_{\max}=n\) and scan the integral grades \(E=1,\ldots,n\), stopping on the first nonzero physical answer. The total is
\[
 (1+L_U(\mu))\,2^{O(k\log(2+k))}\operatorname{poly}(\mathrm{bits}),\qquad
                       \mu=\min_{0\ne w\in I}q_0(w).
\]
The factor of at most \(n\) grades is included. Without a sufficiently large pencil, (1) still enumerates exactly the projected labels but the full fiber completion must be priced separately.

Write \(\kappa_k\) for the volume of the Euclidean unit ball of dimension \(k\). For any \(k\) independent vectors \(a_j\in B^\#\) spanning \(U\), the number of surviving outer labels satisfies
\[
 L_U(E)\le \min\!\left(q,\;q\kappa_k
          \left(\sqrt E+\frac{k}{2\sqrt\mu}\right)^k
          \prod_{j=1}^k\|a_j\|_2\right).                              \tag{2}
\]
Indeed, \(P_U^\#=\Lambda\cap U\) by selfduality of \(\Lambda\). Its nonzero lengths are at least \(\sqrt\mu\), giving covering radius \(\rho(P_U)\le k/(2\sqrt\mu)\). Each occupied projected coset contributes at least one point of \(P_U\) in the closed ball. The Voronoi cells of those points have disjoint interiors and lie in its enlargement by \(\rho(P_U)\). Each such coset has exactly \(q/[P_U:K_U]\) outer-label preimages, and \([P_U:K_U]\det P_U=\det K_U\), with \(\det\) denoting covolume here. Finally \(K_U^\#=B^\#\cap U\) contains the lattice spanned by the \(a_j\), so \(1/\det K_U\le\prod_j\|a_j\|_2\). This proves (2), including the preimages of zero. [Banaszczyk, Euclidean covering transference](https://doi.org/10.1007/BF01445125)

There is a uniform choice of probes on the enlarged pencil. Take any \(k\) distinct columns of \(K_t^{-\mathsf T}\), and require \(t\ge2a/s\), \(t\ge1\). Their lengths are at most \(2/(ts)\). The answer obeys \(q\le[t(a+\|Y_0\|_F)]^n\), and \(q\ge(ts/2)^n\). For fixed pencil data, dimension and cap, (2) is \(O(t^{n-k})\). More explicitly it is bounded by \(q^{1-k/n}C_0^k\), where
\[
            C_0=\frac{4(a+\|Y_0\|_F)}s(\sqrt{E_{\max}}+n/2).
\]
Here \(\mu\ge1\) and \(\kappa_k^{1/k}\le2\). Increasing \(t\) further so that \(ts/2\ge\max(1,C_0)^2\) makes this at most \(q^{1-k/(2n)}\) simultaneously for all \(k\). The constants can be large numerically, and their bit lengths and that of the extra threshold are polynomial. The preprocessing changes the modulus.

There is a complementary lower bound for every rational \(U\), including ones selected from the full input. A nonzero \(w\in B^\#=\bar B^{-1}\) has \(|N_K(w)|\ge1/q\), hence \(q_0(w)\ge q^{-2/n}\). Therefore \(\rho(K_U)\le kq^{1/n}/2\). In the torus \(U/K_U\) scale a Voronoi cell about zero by \(c=\min(1,\sqrt E/(kq^{1/n}))\). Its points have distance at most \(\sqrt E/2\) from zero. Some translate contains at least \(q c^k\) outer labels by Haar averaging, counting the equal multiplicities if projection has a kernel. Subtract the label of one hit from all hits to obtain distinct admissible labels. Thus
\[
                   L_U(E)\ \ge\ q\min\!\left(1,
                        \frac{\sqrt E}{kq^{1/n}}\right)^k .             \tag{3}
\]
For \(k=0\) every label survives. The two estimates price explicit projected-label searches. They allow an algorithm that directly finds a winning lift without listing all projected labels. [Torus averaging for projected label sets](NEGACYCLIC_PATH_INTERVAL_AUDIT.md#few-common-readings-still-leave-many-actual-labels)

## Partial prime tests and Gaussian cancellation rows

Impose the true inner row only modulo \(d\mid q\). With \(B_d=B+dR\), of norm \(d\), the resulting native physical lattice is precisely \(V=B_d/\bar B\). At \(P\mid p\) this imposes valuation at least \(v_p(d)\), by the factor \(2(X-h)\) above. Every other condition is already incorporated. We have \(V\cap R=B_d\) and \([V:B_d]=q\), so \(V/B_d\) indexes the same outer addresses. Fix \(0<c<1\), cap \(cn\). In \(\mathbb R^n/B_d\) a half-open cube of side \(\sqrt c\) embeds since \(B_d\subseteq\mathbb Z^n\). Its Haar measure is \(c^{n/2}/d\). A translate contains at least \(q c^{n/2}/d\) labels. Subtract one hit from all of them using their representatives in that translated cube. The differences are actual \(V\)-words of squared length at most \(cn\) in distinct outer labels. One can drop zero at the price of one label. This applies to any selected prime powers, even with the exact cutoff and all the chosen tests imposed jointly.

There is also an arithmetic price for eliminating the exceptional Gaussian coordinate before searching. Retain \(r,\gamma,d_j\) from the cubic graph, and put \(\delta=(q,i-\gamma)\) in \(\mathbb Z[i]\). For \(u\in\mathbb Z[i]^m\) set \(T(u)=\sum_j u_j(\zeta^j+\zeta^{1-j})\). Then
\[
  \sum_j d_j u_j=0\bmod\delta\ \Longleftrightarrow\ T(u)\in\bar B,\qquad
                         q_0(T(u))=2\sum_j|u_j|^2.                     \tag{4}
\]
Indeed at \(\zeta=r^{-1}\) the image of \(i\) is \(\gamma\) and that of each \(\zeta^j+\zeta^{1-j}\) is \((1+r^{-1})d_j\). The real columns \(\zeta^j+\zeta^{1-j}\) and their \(i\)-multiples are pairwise orthogonal of squared length two. A nonzero cancelling row thus supplies the genuine source word \((\bar b/b)\overline{T(u)}\). Every such row has squared size at least \(\mu/2\), even after choosing its support and coefficients from the input.

There is a stronger bound uniform over all cyclic pencils of almost every unitary class. Fix \(T_0=c_0 n^{3/2}\) with a sufficiently small absolute \(c_0>0\). If \(f\in B\subset R\) is nonzero with \(q_0(f)\le T_0\), the ideal \(B\) divides \((f)\). Its prime sites all have norm at least \(2n+1\), as they lie over completely split odd primes. The number of such integral ideal divisors of one \((f)\) is at most
\[
       2^{\log |N_K f|/\log(2n+1)}\le 2^{n\log T_0/(2\log(2n+1))}
       =e^{O(n)}.
\]
Each divisor yields just the class of \(B/\bar B\). Surround the integer vectors \(f\) by unit cubes to bound their number by \([C(1+\sqrt{T_0/n})]^n\). Compare with the at least \(n^{n/4}e^{-O(n)}\) classes in \(\operatorname{im}(1-\mathrm{conjugation})\). Choosing \(c_0\) sufficiently small leaves an exponentially small exceptional fraction. On every other class, simultaneously for every cyclic presentation, \(\min q_0(B)>c_0 n^{3/2}\), hence every row in (4) has squared size \(>c_0 n^{3/2}/2\). Minkowski gives \(\min q_0(B)\le nq^{2/n}\), so every such \(q\) is at least \(n^{n/4}e^{-O(n)}\). Intersect with the previously established overwhelming fraction with \(\mu\ge c n\). On these classes partial congruence tests with \(d\le e^{O(n)}\) and small-rank common projections each leave superquasipolynomially many labels at the true cap. This class count uses the established size and high-minimum distribution of the unitary ensemble. [Class count and related integral reading bounds](../../IDEAL_CLASS_MINIMUM.md)

For a degree-four verification use \(b=6+\zeta\), \(D=R\), \(q=1297\), and \(E_{\max}=4\). The replay checks the strict singular-value certificate, computes the reflection address independently and tests every label. It returns precisely the 89 cube words through four, including zero and eight shortest words, and rejects the other 1,208 labels. The joint projected counts at ranks one through four are 877, 403, 181 and 89. Applying the two rank-one inequalities independently leaves 597 labels. A separate source-axis projection has zero as a projected representative for all 1,297 labels. The replay computes these counts by checking every label in exact rational arithmetic. The interval feasibility running time above is a theorem. The degree-32 example checks that \(u_{13}=1,u_1=-i\) and all remaining coefficients zero give a cancelling row whose physical image has squared length four. [Reproducible PARI replay](../../../code/research-audits/dyadic-single-row/check_cubic_real_arm_glue.gp)
