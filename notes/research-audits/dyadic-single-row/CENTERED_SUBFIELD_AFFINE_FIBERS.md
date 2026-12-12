# Centered rotations and homogeneous children of a subfield reading

Alexander Kolpakov

A named nonzero field reading ordinarily gives an affine closest-vector problem. Its projected target has an additive order \(q\) computable in polynomial bit time. Orders two and three permit a single homogeneous shortest-vector call in the ordinary dimension reduced by the full field degree. A transitivity test retains the field mark on that child. There is also a test using all completion costs on a small quotient. The cost of solving the lower-dimensional homogeneous lattice is explicit below.

## Projection and its annihilator

Let \(L\) have positive rational Gram and dyadic isometry \(J\), of ring rank \(r\) in degree \(n\) and ordinary rank \(D=rn\). Fix a dyadic divisor \(m\ge2\) of \(n\), set \(\xi=J^{n/m}\), and write \(E=\mathbb Q(\xi), O=\mathbb Z[\xi]\). For a nonzero integral metric dual word \(y\) form the \(O\)-linear reading
\[
                  f_y(x)=\sum_{j=0}^{m-1}\langle x,\xi^j y\rangle\xi^j.
\]
Fix an attained target \(d\in O\setminus\{0\}\). Let \(S=Ey\) denote its rational span in the physical space, let \(p\in S\) be the unique real minimum-norm lift of \(d\), and set \(A=L\cap S,\ T=L\cap S^\perp\). Rational Gram projection gives \(p\). A particular integral lift \(z\) is obtained by normal form. Then the centered fiber is \(b+T\), where \(b=z-p\in S^\perp\); write \([b]\) for its class. The sign of the coupling is fixed by \(p+b\in L\). Multiplication by any element of \(O\) commutes with both projections. Consequently
\[
   \mathfrak a=\{a\in O:ab\in T\}=\{a\in O:ap\in A\},\qquad
   H=O[b]\simeq O/\mathfrak a,\qquad q=\operatorname{ord}([b]).       \tag{1}
\]
The ideal, the two projections and the order follow by integer normal forms on rational input. Equivalently \(q\) is the least positive denominator making \(qp\in L\). All representatives and matrices have polynomial bit length. In the following tests a *winning branch* means that a source shortest word \(w\) lies in this particular fiber. Nonzero source candidates on every branch are verified and repriced in \(L\). The preceding catalogue supplies a winning scalar branch and bounds its acquisition cost by \(D^{O(m)}\operatorname{poly}(S_{\rm in})\) after bounded-width basis preparation. For \(m=4\) a smaller list uses only surjections and includes a winning unit target. [Quartic and growing-degree catalogues](QUARTIC_UNIT_READING.md)

Set \(\Delta=\lambda_1(L)\lambda_1(L^\#)\), using lengths, and let \(\gamma_m\) denote the ordinary Hermite constant. One has
\[
                    |N_{E/\mathbb Q}d|\,N\mathfrak a
                        \ \ge\ (\Delta/\gamma_m)^m.                 \tag{2}
\]
Indeed the cross Gram of the power bases of \(Oy\) and \(Op\) is the matrix of the coefficient map \(a\mapsto f_y(ap)=ad\), up to transposition. Its absolute determinant is \(|N d|\). Both lattices span the same physical \(m\)-space, so the absolute determinant is their covolume product. Replacing \(Op\) by \(\mathfrak a p\subset L\) multiplies it by \(N\mathfrak a\). The other lattice \(Oy\) lies in \(L^\#\), and the Hermite inequality applied to each proves (2). Since \((q)\subseteq\mathfrak a\), a positive integer target satisfies \(qd\ge\Delta/\gamma_m\).

## When a centered rotation actually preserves the affine fiber

For \(u\in\langle\xi\rangle\), physical rotation around the minimum continuous lift acts by \(p+v\mapsto p+uv\). It preserves the integral fiber precisely when \(u-1\in\mathfrak a\). The stabilizer is determined by testing its \(2m\) roots. For nonidentity \(u\) of dyadic order \(2e\) one has \((1-u)(1+u+\cdots+u^{e-1})=2\). Thus some nonidentity centered root preserves the fiber if and only if \(q\le2\): the converse uses \(u=-1\). More generally, a nonidentity integral field scalar \(a\) mapping the centered fiber into itself has \(a-1\in\mathfrak a\), so
\[
        1+\max_\sigma|\sigma(a)|\ \ge\ (N\mathfrak a)^{1/m}
                         \ \ge\ \Delta/(\gamma_m|Nd|^{1/m}).
\]
This describes the scalar action on one fixed physical fiber centered at \(p\). Scalar rotations can also exchange different fibers. On canonical selfdual sources of squared minimum at least \(c n\), all unit targets have \(q\ge cn/\gamma_m\). In particular every such fiber loses all its nonidentity centered rotations for \(m=o(n)\). [Typical minimum bound](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#a-typical-minimum-bound-and-common-split-sites)

If \(q=1\), return \(p\in L\). On a winning branch any nonzero \(w-p\in T\) would have strictly smaller norm than \(w\). Thus \(p=w\) on that branch. If \(q=2\) or \(3\), take the homogeneous lattice \(T'=T+\mathbb Z b\) in \(S^\perp\). On a winning branch \(0<\|w-p\|^2=\mu(L)-\|p\|^2<\mu(T)\), with \(\mu\) denoting squared minimum. Each nonzero class in \(T'/T\) is \([b]\) or \(-[b]\). Change the sign of a returned shortest vector of \(T'\) if its class is \(-[b]\), then add \(p\). On the winning branch the result is a source minimum by the displayed strict inequality and the minimality of \(w\). A returned zero-class vector on another branch can be repriced directly in \(T\). The additive child has ordinary rank \(D-m\), and is preserved by every root acting on \(\mathbb Z[b]\) by a unit of that cyclic subgroup. In particular the order-three test exchanges inverse target classes even though neither admits a centered nonidentity root. When \(D=m\) the original projection is the identity and the attained fiber is already a singleton.

For a field-stable child use \(T_O=T+Ob\). Check whether all nonzero elements of \(H\) occur among the \(2m\) classes \(u[b]\), by comparing the number of distinct classes to \(N\mathfrak a-1\). On success the same argument applies: rotate any nonzero-class minimizer into \([b]\) before adding \(p\). The child now has \(O\)-rank \(D/m-1\). Nontrivial transitivity is equivalent to \(O/\mathfrak a\) being a field whose multiplicative group is generated by the image of \(\xi\), since every nonzero residue must be a root unit. At the dyadic prime the field has size two. At any odd prime the reduction of \(\xi\) has order \(2m\) (its \(m\)-th power is \(-1\)), so the residue field must have size \(2m+1\). These conditions and the test include nonprime residue-field orders.

There is a separate finite recovery when a winning branch has more centered stabilizer elements than there are native \(J\)-orbits of source minima. Handle \(p=w\) directly. Otherwise the words \(p+u(w-p)\) for stabilizing roots \(u\) are distinct minima: \(u-v\ne0\) acts invertibly when \(u\ne v\). Two then differ by some \(J^k\), giving
\[
            (u-J^k v)(w-p)=(J^k-1)p.
\]
Here the denominator is nonzero, since its vanishing would force \((J^k-1)p=0\), hence \(J^k=1\) and \(u=v\). Try every \(u\ne v,k\), solve each nonsingular rational system and test the candidates. The cost is polynomial and requires no advice about the number of actual orbits. The orbit bound guarantees coverage on the indicated branches. In particular if the source has one native first-shell orbit and \(q=2\), it suffices to try \((1+J^k)^{-1}2p\) at the nonsingular exponents.

## A test using the finite table of complementary costs

For \(h\in H\), write \(c(h)\) for the least squared norm of its compatible projection on \(S\). Concretely, for \(h=a[b]\), minimize on \(ap+A\) by exact \(m\)-dimensional CVP. Formula (1) proves independence of the representative. Let \(\delta>0\) be any source grade grid, for example the reciprocal of a common integral Gram denominator. Reject the branch if \(c([b])<\|p\|^2\); replacing \(p\) by a cheaper compatible projection would refute source minimality. When \(q>1\), the following computable condition suffices:
\[
                        \max_{h\in H}c(h)<\|p\|^2+\delta.             \tag{3}
\]
Solve homogeneous SVP on \(T_O\). For the returned minimum residual \(v\), lift it back with a minimum-cost complementary representative of its class, using the stored table. On a winning branch the squared cost is at most \(\|w-p\|^2+\max c(h)<\mu(L)+\delta\), and the reconstructed source word is nonzero. The grade grid forces equality. This argument also works with any smaller subgroup containing \([b]\), including \(\mathbb Z[b]\) if its reduced marking suffices. Normal forms, a table of \(|H|\) exact CVPs and one homogeneous child SVP price a successful test at \((|H|2^{O(m)}+2^{O(D-m)})\operatorname{poly}(S_{\rm in})\) using ordinary deterministic solvers. The SVP term is replaced by any available proved solver for the actual child. Testing (3) alone costs \(|H|2^{O(m)}\operatorname{poly}(S_{\rm in})\). [Micciancio and Voulgaris, exact Euclidean CVP and SVP](https://doi.org/10.1137/100811970)

For integral unimodular \(L\) the actual table has the upper bound
\[
               |H|\le[\pi_S L:A]=\det\operatorname{Gram}(A)
                            \le\det\operatorname{Gram}(Oy)\le\|y\|^{2m}.
\]
Indeed \(\pi_S L=A^\#\), since integral functionals on the primitive subgroup \(A\) extend to \(L=L^\#\). Also \(Oy\subseteq A\) by selfduality, and each rotation has length \(\|y\|\). If \(f_y\) is surjective, \(Oy\) itself is primitive in the dual by the Smith invariants of its rotation rows. Thus \(A=Oy\), and the unit target generates all of \(\pi_S L/A\) as an \(O\)-module. In that case \(\mathfrak a=f_y(y)O\) and \(|H|=|N f_y(y)|\). On every accepted quartic catalogue row the coefficients in the bounded-width dual basis are numerically polynomial in \(D\), and \(B\ge\mu(L)\ge1\). Hence \(\|y\|\le D^{O(1)}\), and every table above costs polynomial time after frame preparation. This prices the test even on failing rows. Neither the size bound nor a unit reading forces (3) to pass. The remaining homogeneous solver is on the actual dimension \(D-m\); when \(m=O(\log D)\), its field rank can grow with \(D\). [Earlier homogeneous marked sections from guessed readings](SHORT_ORTHOGONAL_SUBFIELD_ROOTS.md)

There is an additional restriction on field transitivity under these unimodularity and surjectivity hypotheses. Put \(h=f_y(y)\). The isometry of the rotations makes \(h=\bar h\), and \(p=(d/h)y\). Hence \(\mathfrak a=(h/d)O\cap O\). For any nonzero real target \(d\) this ideal is fixed by conjugation and its valuation at the unique dyadic prime is even: \(E/E^+\) has ramification index two there, and intersecting with \(O\) replaces the valuation by its positive part. It cannot be the prime of norm two. An odd transitive prime of residue size \(p_0^f=2m+1\) also cannot occur. If conjugation fixed that prime it would induce a residue-field automorphism, hence a power of Frobenius. Since the reduction of \(\xi\) has order \(2m\), this would require \(p_0^j\equiv-1\pmod{2m}\) for some \(0\le j<f\), whereas \(1\le p_0^j\le(2m+1)/p_0<2m-1\). Thus the nontrivial field-transitive branch is unavailable under these specific hypotheses. The tests on a smaller additive subgroup and the completion-cost test retain their stated scope.

Two controls distinguish the cases. In the integral unimodular quartic coefficient cube \(L=O^3\) take \(y=(1,1,1)\), \(d=1\), and the minimum \(w=(1,0,0)\). Here \(p=(1,1,1)/3\), \(q=3\), \(H=O/(3)\) has order \(81\), and the winning residual has squared norm \(2/3\). Thus a single ordinary child recovers a minimum even though the full orbit subgroup has eighty nonzero classes. For full field transitivity beyond order three take the Gaussian coefficient lattice \(L=\{(a,b)\in\mathbb Z[i]^2:a\equiv b\pmod{2+i}\}\), \(y=(1,0)\), \(d=1\). Both nonzero arms cost at least one and a nonzero pure arm costs at least five, so \(w=(1,1)\) attains the source minimum two. The projected subgroup is the field of order five, its four nonzero classes are the four Gaussian roots, and the Gaussian-marked child is \(\mathbb Z[i]\) with minimum one. These calculations use the physical coefficient metrics throughout.

The cost table can also certify a field-marked child when both transitivity and the order-three argument fail. In the unimodular Gaussian cube take \(y=(2,1)\), \(d=2\), and \(w=(1,0)\). Then \(p=(4,2)/5\), \(\|p\|^2=4/5\), and \(\mathfrak a=(5)\) gives \(q=5\) and \(|H|=25\). The complementary lattice is \(A=Oy\) and its projection is \((1/5)Oy\), so its twenty-five coset costs are \((j^2+k^2)/5\) with \(-2\le j,k\le2\). Their maximum \(8/5\) is strictly below \(4/5+1\), the threshold in (3). The Gaussian child is \((1/5)O(1,-2)\), of squared minimum \(1/5\). A closest complementary representative lifts each returned child minimum to a source minimum. This example uses a specified nonunit reading of an ordinarily primitive word.
