# Frobenius interpolation for shortest words in unary and binary modules

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), and \(F=K^+\), with dyadic \(n\ge2\). All physical norms are squared, and
\[
                 g(L)=\operatorname{covol}(L)^{2/\dim_{\mathbb R}L}.
\]
For a marked module \(L\), let \(s_1=\operatorname{nd}_{\min}(L)^2\) be the least squared normalized determinant among its nonzero ordinary sublattices. The canonical filtration computes \(s_1\). The input may be a projective module with a positive invariant metric or an integral Gram and its cyclotomic marking.

**Unary theorem.** For every fractional ideal \(I\) and positive invariant metric the entire nonzero ball through \(\tfrac52 g(I)\) can be listed in bounded-error quantum time \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\).

**Binary theorem.** For every \(R\)-module \(L\) of ring rank two and positive invariant metric the entire nonzero ball through \(\tfrac94 s_1\) can be listed in the same time. Here \(\beta\) is the written input length. Both theorems give an exact shortest vector and all ties whenever the stated ball is nonempty. They also work with any smaller supplied cap. For integral grades the decision cap can be rounded down using integer powers and root comparisons.

The unary theorem combines acquisition of a phase, acquisition of a positive Hermitian value, and completion at that value. The new scalar step interpolates several conjugates in their original value ideals. The binary theorem acquires saturated complex field lines by applying the same finite-place construction to homogeneous forms with the Bombieri metric. [Univariate Laguerre evaluation](../../TRACE_BOUND_EXACT_SVP.md#recovering-positive-values-from-a-fractional-ideal) · [Intrinsic Bombieri form](../../BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example) · [Projective forms on real metric circles](REAL_PROJECTIVE_FROBENIUS_CIRCLE_DESCENT.md)

## A fixed Frobenius gain

Write \(\sigma\zeta=\zeta^3\), and use a chain of \(s=32\) arguments indexed by \(\sigma^j\), \(0\le j<s\). For a fixed degree \(k\), let
\[
 N=(k+1)^s,\qquad
 A_k=(k+1)^{-2}\sum_{i,j=0}^k\min(\lfloor i/3\rfloor,k-j),\qquad
 G=3^{8(s-1)/(27s)}=3^{31/108}.
\]
One has \(A_k/k\to4/27\), the integral of \(\min(x/3,1-y)\) over the unit square. In each construction the squared normalized determinant of the tensor form module acquires the factor \(3^{-2(s-1)A_k}\).

For affine polynomials this follows by replacing a box monomial locally above three. At edge \(j\), replace \(3h_j\) factors of \(X_j\) by \(((X_j^3-X_{j+1})/3)^{h_j}\), where \(h_j=\min(\lfloor i_j/3\rfloor,k-i_{j+1})\) for box exponents \(i_j\). Every resulting exponent stays in the box. For homogeneous binary polynomials replace \((X_j^3Y_{j+1})^{h_j}\) by \(((X_j^3Y_{j+1}-Y_j^3X_{j+1})/3)^{h_j}\), with \(i_j\) the exponent of \(X_j\) in its degree-\(k\) factor. The consumed variables on adjacent edges are disjoint. In both cases the coefficient matrix is triangular in lexicographic order with diagonal \(3^{-\sum h_j}\). After clearing these denominators columnwise it is integral unipotent. The mean of \(\sum h_j\) is \((s-1)A_k\). These bases enlarge the ordinary module at all primes above three, and leave it unchanged elsewhere. HNF in \(3^{-(s-1)k}M_0/M_0\), with \(M_0\) the original tensor module, assembles the enlargement using polynomially many bits at fixed \(s,k\). [Affine construction](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md#a-fixed-chain-raises-the-phase-radius) · [Homogeneous construction](REAL_PROJECTIVE_FROBENIUS_CIRCLE_DESCENT.md#tower-cost-and-a-fixed-sequence-of-conjugates)

To read one nonzero joint polynomial, choose a prime \(\ell>k\) congruent to three modulo \(2n\). It can also exceed any other specified constant. Choose a dyadic \(M\ge\max(2n,k+1,\text{required lower bound}+1)\) within a factor two of this maximum, and scan \(\ell\equiv M+3\bmod 2M\). Linnik's theorem bounds the numerical size by \(\operatorname{poly}(n)\) for fixed constants. At any prime above \(\ell\), \(\sigma\) acts on the residue field by the \(\ell\)-th power. Express the polynomial in the specified local coordinates, divide by a coefficient of least valuation and reduce. Substitution \(X_j=X^{\ell^j}\), and \(Y_j=Y^{\ell^j}\) in the homogeneous case, gives a nonzero polynomial of degree at most \(k\sum_{j<s}\ell^j\). The exponents \(\sum i_j\ell^j\) have distinct base-\(\ell\) expansions. Finite-field factorization obtains the possible residues in polynomial time for fixed \(s,k\), including the test at infinity for a projective point. This cost depends polynomially on the numerical degree and the bit length of the residue field. [Least prime in a progression](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

## Recovering an unknown positive Hermitian value

Let \(\nu\) be a fractional ideal in the real field \(F\), \(d=[F:\mathbb Q]\), and \(\kappa=N_F(\nu)^{1/d}\). Seek every totally positive \(b\in\nu\) with \(\operatorname{av}_F(b)\le B\) and \(\operatorname{GM}(b)\ge T\kappa\). Use
\[
       C=5/2,\qquad B\le C\kappa,\qquad T=33/20,\qquad u=3/5 .
\]
At argument \(j\), start with the degree-\(k\) coefficient module for \(\sigma^j\nu O_K\) and the unshifted Laguerre metric with \(a=uk,\ m=k+a\), taking \(k\) a multiple of five. A polynomial written in \(L_i^{(a)}(mX/B)\) has local squared norm \(\sum_i |z_i|^2(i+a)!/i!\). The univariate squared determinant times the geometric mean of squared evaluation-norm bounds is at most
\[
       D_k=(k+1)\mathrm e^m(C/m)^{m} T^{-a}
                 \left(\prod_{i=0}^{k}i!(i+a)!\right)^{1/(k+1)} .
\]
This is the ordinary Laguerre calculation with the additional information \(\operatorname{GM}(b)/\kappa\ge T\). The same bound holds at each conjugate, which has the same trace and norm.

Take the tensor product over \(O_K\). At three choose a local generator \(v\) of \(\nu\) in \(F\), and use coordinates \(X_j=(\sigma^j b)/(\sigma^j v)\) for the finite-place enlargement. Then \(X_{j+1}\equiv X_j^3\bmod 3\), even when \(b\) has excess valuation at three or \(\nu\) is fractional. The archimedean Laguerre metric remains the one in the original variables \(\sigma^j b\). All evaluations are integral. The canonical evaluation lemma therefore gives one nonzero joint polynomial vanishing on every qualifying \(b\) when
\[
                        D_k^s 3^{-2(s-1)A_k}<1.                       \tag{1}
\]
Indeed a nonzero image of its first semistable term is an integral ideal. The geometric mean of evaluation norms and the determinant of the term would give it squared scale below one. [Evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

Put \(c(u)=\sqrt{\mathrm e}(1+u)^{(1-u)/2}u^{u^2/(2(1+u))}\). Stirling's formula for \(D_k\) shows that a fixed degree satisfying (1) exists whenever
\[
                   C<c(u)\,T^{u/(1+u)}\,G^{1/(1+u)}.                 \tag{2}
\]
The following strict comparisons certify the stated constants. Write \(e_0=\sum_{j=0}^{6}1/j!=1957/720\), \(g_0=137/100\). One has \(g_0^{108}<3^{31}\), so \(G>g_0\), and
\[
       C^{80}< e_0^{40}(8/5)^{16}(3/5)^9 T^{30}g_0^{50}.
\]
Only integer multiplication is needed after clearing denominators. The last expression is the lower bound for the eightieth power of the right side of (2). A fixed admissible \(k\) can be selected by testing (1) with rational enclosures of \(\mathrm e\) and integer powering.

At the reading prime use a local generator \(v_\ell\) of \(\nu\) and the consecutive conjugate generators. For \(n\ge8\), \(\ell\) is inert in the real field \(F\). Thus every reported affine residue fixes \(b\bmod\ell\nu\). Lift it by HNF to \(r\in\nu\). Recover the exact field value with the affine module
\[
                   O_K+(\ell\nu O_K)^{-1}(X-r).
\]
It evaluates integrally at any matching \(b\). Give it the **unshifted** degree-one Laguerre metric with \(a=0\). The translation of the coefficient basis has determinant one, and the squared evaluation determinant test is at most \(2\mathrm e B/(\ell\kappa)\). Choose \(\ell>2\mathrm e C\), making this strictly below one. A nonzero polynomial in the first term is constant or linear. A constant eliminates the residue, and a linear form yields its only possible \(b\). Verify the ideal, reality, positivity and trace in the original field. This gives a polynomial number of candidate field values at the stated fixed parameters.

## Completing every unary word

Write \(q(w)=\operatorname{av}_F(\alpha w\bar w)\) in ideal coordinates and use \(\nu=\alpha N_{K/F}(I)\), so \(\kappa=g(I)\). For \(b=\alpha w\bar w\) write \(t=\operatorname{GM}_F(b)/g(I)\). AM–GM gives \(t\le B/g(I)\le5/2\).

For \(t\le T\), the phase \(w/\bar w\) at the ideal center \(I/\bar I\) has normalized height at most \(t\). The length-\(s\) phase theorem applies because \(T^2<2g_0<2G\). Find its real line from \(x=(w/\bar w)\bar x\), intersect with \(I\), and list its words by the real projective circle theorem. The intrinsic real scale of the intersection is at least \(g(I)\) by the relative trace and integral content. Its whole-ball threshold includes \(5/2<2g_0<2G\). [Phase-list theorem](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md) · [Real projective theorem](REAL_PROJECTIVE_FROBENIUS_CIRCLE_DESCENT.md) · [Intrinsic real-line scale](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#the-actual-real-line-and-two-ways-to-find-its-phase)

For \(t>T\), (1) finds \(b\). Apply prescribed-value completion with \(h=b/\alpha\). Its midpoint reduction factors \((h)/(I\bar I)\), fixes the forced conjugation-invariant valuations, and obtains a rational field solution \(z\bar z=h\), or certifies emptiness. It supplies a fractional center at which each \(w/z\) has normalized phase height at most \(\sqrt t\). The same length-\(s\) phase theorem applies because \(t\le 5/2<2G\). Multiply the returned phases by \(z\), check \(w\in I,\ w\bar w=h\), and retain every word in the cap. This uses the full chain phase bound in the midpoint proof. No principal generator of \(I\) is an input. [Midpoint reduction and field realization](PRESCRIBED_NORM_FROM_MIDPOINT_PHASES.md#one-midpoint-for-every-solution)

## Acquiring the complex line in ring rank two

Let \(P\) be an arbitrary rank-two \(R\)-module. The new projective calculation lists every saturated \(K\)-line of scale at most \(c\,g(P)\) for each fixed \(c<\sqrt{\mathrm e}\,G\). In particular \(c=9/4\) works since \((9/4)^2<e_0 g_0^2\).

Start with the tensor of the degree-\(k\) homogeneous algebraic dual forms of \(P,\sigma P,\ldots,\sigma^{s-1}P\). Use the complex Bombieri metric at every factor. In Hermitian-orthonormal coordinates its monomial \(X^{k-i}Y^i\) has squared norm \(1/\binom k i\), and evaluation at a unit vector is a contraction. Put \(J_k=(\prod_{i=0}^k\binom k i)^{1/(k+1)}\). The squared determinant scale of one factor is \(g(P)^{-k}/J_k\). Apply the homogeneous enlargement above at each prime over three, choosing a local basis of \(P\) there and its successive \(\sigma\)-images. Those primes are fixed by \(\sigma\). For any \(w\) on a sought line, first divide by a local generator of its content ideal \(\mathfrak a=P^\vee(w)\). Primitive coordinates and their conjugates satisfy the projective Frobenius relations. Homogeneity restores the full evaluation ideal \(\prod_{j<s}(\sigma^j\mathfrak a)^k\). This argument covers every local valuation and arbitrary projective \(P\).

For \(S=P\cap Kw=\mathfrak a^{-1}w\), the squared scale is \(g(S)=\operatorname{GM}(H(w))N_K(\mathfrak a)^{-2/n}\) for the local squared norm \(H(w)\). Including the content ideal in the canonical evaluation lemma gives the sufficient test
\[
                (c^k/J_k)^s3^{-2(s-1)A_k}<1 .                        \tag{3}
\]
Since \(J_k^{1/k}\to\sqrt{\mathrm e}\) by the binomial entropy integral, (3) holds at some fixed \(k\) in the claimed range. All symmetric forms use the algebraic \(R\)-dual, so the argument applies without an integral free basis. [Bombieri determinant and intrinsic line identity](../../BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

At one prime \(\mathfrak p\mid\ell\) use a local basis of \(P\) and its consecutive conjugates. Take \(\ell>\max(k,c^2)\) with the stated Frobenius. For \(n\ge8\) its residue degree is \(n/2\). The specialized polynomial gives the projective residues of every locally primitive sought line. For such a point \(v\), form the inverse image \(P_v\) of its one-dimensional subspace in \(P/\mathfrak pP\). The index is \(N\mathfrak p=\ell^{n/2}\), whence \(g(P_v)=\sqrt\ell\,g(P)\). The matching saturated line survives in full, since its local primitive generator has residue \(v\). Its scale is strictly less than \(g(P_v)\). Two independent saturated lines cannot both have scale below \(g(P_v)\), by their exterior volume and integral index. The canonical filtration therefore returns the unique destabilizing line when one is present. Intersect it with the original \(P\), check the original determinant cutoff, and deduplicate.

Now take \(P=L,\ B\le(9/4)s_1\). Every affordable \(w\ne0\) spans a line \(S\) with \(g(S)\le q(w)\le B\le(9/4)g(L)\). Also \(g(S)\ge s_1\), so its entire required ball fits within the unary theorem. List that ball on every recovered line, using the restricted physical metric, and verify outputs in \(L\). This includes every minimum and every tie in the binary cap.

## Small degrees, time and scope

The physical small-degree cases \(n\le4\) have fixed ordinary dimension. In either stated ball the radius is a fixed multiple of a lower bound on the ordinary minimum length, namely \(\sqrt{g(I)}\) for unary ideals and \(\sqrt{s_1}\) in ring rank two. Fixed-dimensional lattice point listing with positive rational Gram takes polynomial bit time here by packing and fixed-dimensional ellipsoid feasibility. For the stand-alone projective task in these degrees one can first compute \(s_1\). If \(s_1<g(P)/c\), exterior volume leaves at most one line in the requested range. Return the first canonical line if present and passing the cutoff, and otherwise return the empty list. Otherwise every desired line has by Hermite's bound a representative of squared length at most \(\gamma_n c\,g(P)\), a fixed multiple of \(s_1\). The same listing and line deduplication apply. The scalar task in fixed real degree has \(0<\sigma b\le dB\) at every embedding and the element separation of \(\nu\) is at least \(\kappa\) in normalized Euclidean length. Its positive box has bounded packing for fixed \(d,C\).

All polynomial degrees, chain lengths and auxiliary ring ranks are constants independent of \(n,\beta\). The residue root bound is polynomial in \(n\), even though the residue field can be exponentially large. Local generators and module preimages use integer normal forms and finite-field linear algebra. Circle, Laguerre and Bombieri metrics have exactly computable rational Grams. Verified factoring and canonical filtration calls retain their quasipolynomial expected cost. Physical recursive intersections may be refreshed by reduced bases in the original lattice, discarding determinants too large for the cap, as in the linked descent proofs. The logarithmic depth and polynomial branching permit amplification to a fixed bound on the overall completeness error. Direct membership and grade tests certify the reported words. Canonical unary ideals and binary graphs can have growing \(\mu/g\) and \(\mu/s_1\), respectively, so the two caps do not settle unrestricted exact SVP. [Large unary minimum](../../IDEAL_CLASS_MINIMUM.md) · [Large binary minimum](NATIVE_GRAPH_HALF_PROJECTIONS.md)
