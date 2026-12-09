# Affine ideal balls and polynomial interpolation at several Frobenius primes

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), \(R=O_K\). Use normalized trace \(\operatorname{av}_K=\operatorname{Tr}_{K/\mathbb Q}/n\) and squared determinant scale \(g(L)=\operatorname{covol}(L)^{2/\dim_{\mathbb R}L}\). For a fractional ideal \(I\) with physical metric \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), \(\alpha\in K^+\) totally positive, \(g(I)=(NI)^{2/n}\operatorname{GM}(\alpha)\). A rational target \(t\in K\) is given in the physical coordinates. Translation also covers an affine lattice with a given rational offset. The binary input length \(\beta\) includes the lattice, metric, target when present, and any supplied cap. Here and below “binary module” means ring rank two.

1. **Affine unary ball in quasipolynomial time.** For every \(I,\alpha,t\), the complete list of \(x\in I\) with \(q(x-t)\le 3g(I)/2\) can be obtained in bounded-error expected quantum time \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\).
2. **Affine unary ball at every fixed multiple.** For each fixed rational \(C>0\) there is an \(\epsilon_C>0\) such that the entire ball \(q(x-t)\le Cg(I)\) can be listed in bounded-error expected quantum time \(2^{O_C(n^{1-\epsilon_C})}\operatorname{poly}(\beta)\).
3. **Homogeneous binary ball at every fixed multiple.** For a marked rank-two module \(L\) with any positive invariant metric, write \(s_1\) for the smallest squared normalized determinant in its canonical filtration. For each fixed rational \(C>0\), all nonzero words of grade at most \(Cs_1\) can be listed in bounded-error expected quantum time \(2^{O_C(n^{1-\epsilon_C})}\operatorname{poly}(\beta)\), for some \(\epsilon_C>0\).

Each list includes all ties and allows any smaller cap. A nonempty binary list delivers a global shortest vector. The affine lists also give all nearest points when nonempty. The unary proofs interpolate the physical coordinate itself, so the target need not have a known phase or Hermitian value. The rates are asymptotic in the degree with \(C\) fixed. [Earlier homogeneous unary and binary bounds](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md) · [Two-prime interpolation and residue extraction](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

## A scalar Gaussian metric for an arbitrary translate

For a single variable \(Z\), use \(M_1=\bigoplus_{j=0}^k I^{-j}Z^j\), with the ordinary powers of the physical coordinate. Its value at any \(x\in I\) is integral. At a complex embedding give the shifted basis \(1,(Z-t),\ldots,(Z-t)^k\) orthogonal squared lengths
\[
                 j!(\rho/\alpha)^j,\qquad 0\le j\le k .
\]
All entries here are understood at the given embedding. This is the monomial metric of the complex Gaussian centered at \(t\); expanding by the binomial formula and taking normalized trace computes its rational Gram exactly for rational \(\rho>0\). At \(x\), the squared evaluation norm at that place is at most \(\exp(\alpha|x-t|^2/\rho)\), by the truncated exponential sum. Its geometric mean is therefore at most \(\exp(B/\rho)\) when \(q(x-t)\le B\). The shift changes the coefficient basis by a unitriangular matrix. Consequently
\[
             g(M_1)=\left(\prod_{j=0}^k j!\right)^{1/(k+1)}
                            (\rho/g(I))^{k/2}.                       \tag{1}
\]
Tensor \(s\) conjugate copies, each with its conjugate ideal, target and metric, and evaluate at the corresponding conjugates of the same \(x\). The unmodified squared determinant scale is \(g(M_1)^s\). The geometric mean of the squared evaluation norms is at most \(\exp(sB/\rho)\), even when the target or the weight is very uneven across embeddings.

Use a rational upper bound for the cap \(B>0\) with the fixed slack in the tests below and take \(\rho=2B/k\). Stirling's estimate, summed from 1 to \(k\), gives
\[
 \frac1k\log\bigl(g(M_1)e^{B/\rho}\bigr)
             =\tfrac12\log(2B/g(I))-\tfrac14+O(\log(k+1)/k).
                                                                    \tag{2}
\]
Indeed \(\sum_{j=0}^k\log(j!)/(k+1)=(k/2)\log k-3k/4+O(\log(k+1))\). The squared determinant scale is algebraic with polynomial-bit defining powers. With positive fixed slack one may find a rational upper approximation of polynomial bit length and filter final words against the original cap by exact powers. For \(B=0\), test membership of \(t\).

Suppose the finite-place modifications divide the tensor determinant by \(\exp(sk\log G+O_s(1))\) while retaining integral evaluations. For
\[
                           B/g(I)<\sqrt{\mathrm e}\,G^2/2             \tag{3}
\]
a fixed large enough \(k\) makes the modified determinant times \(\exp(sB/\rho)\) strictly smaller than one. Compute the first canonical filtration term. If evaluation there is nonzero, its image is a nonzero ideal contained in \(R\), of squared scale at least one in the normalized coefficient metric. The quotient by the evaluation kernel has squared scale at most that of the semistable first term, itself at most the ambient squared scale. The local evaluation factors compare this quotient metric to the output metric by their geometric mean. This contradicts the strict bound. Hence any nonzero polynomial in the first term vanishes at all sought conjugate tuples. The auxiliary field rank is \((k+1)^s\), a constant for fixed parameters. [Filtration evaluation lemma](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

## Integral interpolation at several odd primes

First take a fixed finite set \(\mathcal P\) of distinct rational primes \(p\equiv1\bmod4\). Use \(s=2^{|\mathcal P|}\) variables indexed by subsets \(A\subseteq\mathcal P\), with \(g_A\) the automorphism of \(K\) raising \(\zeta_{2n}\) to the power \(\prod_{p\in A}p\). The variable at \(A\) evaluates at \(g_A x\), using the ideal \(g_A I\) and the corresponding conjugated target and weight. For sufficiently large \(n\) these fixed integer products are distinct modulo \(2n\). The finitely many smaller degrees may use fixed-dimensional lattice enumeration. For a fixed cap multiple in a fixed degree, the unary minimum is at least \(g(I)\) by the field norm and AM–GM, so ordinary ball packing bounds the output uniformly also at affine targets.

At a given \(p\), pair the nodes \(A\) omitting \(p\) with \(A\cup\{p\}\). The \(s/2\) pairs are disjoint. At any prime \(\mathfrak p\mid p\), choose a local generator \(b_A\) of \(g_A I\) for the first node of each pair and the generator \(\sigma_p b_A\) for the second, where \(\sigma_p\zeta=\zeta^p\). Frobenius fixes \(\mathfrak p\), and the extension is unramified there. In the two normalized variables \(X,Y\), obtained by dividing the original coordinates by these generators, the values at every \(x\in I\) satisfy
\[
                              X^p-Y\equiv0\bmod\mathfrak p .
\]
This uses local integrality alone, including when \(x\) has excess valuation, \(I\) is fractional or \(p\) divides its written numerator or denominator. The translate \(t\) was used only in the archimedean metric; the local congruence always concerns physical points of \(I\).

Replace the local monomial \(X^iY^j\) by
\[
  X^{i-pv}Y^j\big((X^p-Y)/p\big)^v,\qquad
  v=\min(\lfloor i/p\rfloor,k-j),\qquad 0\le i,j\le k .
\]
Every term stays in the degree box. Its leading term in descending \(X\)-degree is \(X^iY^j/p^v\); induction on \(i\) using the numerators shows the modified local lattice contains the original one. Its values are integral. Tensor these changes on the disjoint pairs. Leave all other local lattices unchanged, including at odd primes outside \(\mathcal P\). For fixed \(k,s,\mathcal P\) this gives a global module by HNF in a finite quotient between the original tensor module and its multiple by \(\prod_{p\in\mathcal P}p^{-sk}\). Local generators are obtained from the input ideal by elementary ideal arithmetic, and local basis changes need only the precision of this quotient. The squared determinant gain at \(p\) uses the full rational prime because the triangular change is made at every \(\mathfrak p\mid p\).

More precisely let \(A_{p,k}=(k+1)^{-2}\sum_{i,j}\min(\lfloor i/p\rfloor,k-j)\). The factor multiplying the original squared determinant scale at \(p\) is \(p^{-s A_{p,k}}\). The Riemann sum has
\[
 A_{p,k}=k u_p+O_p(1),\qquad
 u_p=\int_0^1\int_0^1\min(x/p,1-y)\,dx\,dy
      =\frac1{2p}-\frac1{6p^2}.
\]
Thus (3) applies with \(G=G_{\mathcal P}=\prod_{p\in\mathcal P}p^{u_p}\). The sum of \(\log p/p\) over \(p\equiv1\bmod4\) diverges, by the prime number theorem in this fixed progression. Consequently \(G_{\mathcal P}\) can exceed any fixed constant, with \(\mathcal P\), tensor rank and interpolation degree all selected independently of \(n,\beta\). The numerical degree needed to read the resulting polynomial over a finite field is a separate cost.

## A single chain for the affine \(3g(I)/2\) ball

Take \(\sigma=\sigma_3\) and the \(s=32\) arguments \(x,\sigma x,\ldots,\sigma^{s-1}x\). At each prime above 3 choose a generator of \(I\) locally and its consecutive Frobenius conjugates at successive nodes. In the normalized variables attach to a monomial of indices \(j_u\) the integers \(v_u=\min(\lfloor j_u/3\rfloor,k-j_{u+1})\), with \(v_{s-1}=0\). Replace the monomial by
\[
 \left(\prod_{u=0}^{s-1}X_u^{j_u-3v_u}\right)
 \prod_{u=0}^{s-2}\left((X_u^3-X_{u+1})/3\right)^{v_u}.
\]
Every exponent at \(u\) is at most \(j_u+v_{u-1}\le k\), with \(v_{-1}=0\). The leading monomial is the original one, with coefficient \(3^{-\sum v_u}\) in lexicographic order. This gives integral evaluations as before and multiplies the squared determinant by \(3^{-2(s-1)A_{3,k}}\). Thus \(G=3^{8(s-1)/(27s)}=3^{31/108}\) in (3). The radius \(\sqrt{\mathrm e}\,G^2/2>1.548\) strictly covers \(3/2\). For example \(\mathrm e>27/10\) and \((27/10)^{27s}3^{32(s-1)}>9^{27s}\) certify the needed strict inequality by integer powers.

Choose a prime \(\ell>k\) congruent to \(3\bmod 2n\), different from 3 and larger than \(2\mathrm e B/g(I)\), by scanning a lifted progression as in the phase calculation. Linnik's theorem gives polynomial numerical size in \(n\) at fixed parameters. At \(\mathfrak l\mid\ell\) use a local generator of \(I\) and its consecutive conjugates. Normalize a nonzero annihilator by a coefficient of minimal local valuation. Over the residue field substitute \(X_u=X^{\ell^u}\); base-\(\ell\) digits keep its monomials distinct. Its at most \(k(1+\ell+\cdots+\ell^{s-1})\) residue roots are recovered by finite-field factoring. For \(n\ge4\) the residue degree is \(n/2\). Each residue means \(x\in r+\mathfrak l I\) for a computed HNF lift \(r\in I\). This coset has underlying squared determinant scale \(\ell g(I)\). Reapply (1) at degree one on \(\mathfrak l I\), translate the target to \(t-r\), and take \(\rho=2B\). The product of the squared determinant and the evaluation bound is at most \(\sqrt{2\mathrm e B/(\ell g(I))}<1\). The first filtration term therefore supplies a linear equation for every true point in that residue. A nonzero constant rejects the residue; a nonconstant equation gives exactly one candidate, to be checked in the original ideal and metric. This pays for false residues and uses polynomially many fixed-rank filtration calls. The case \(n=2\) uses planar Gaussian ideal arithmetic. [Complete single-chain readout](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md#a-fixed-chain-raises-the-phase-radius)

## A common prime for reading all the conjugates

Let \(n\ge4\) be dyadic, put \(m=n/2\), and fix distinct rational primes \(\mathcal P=\{p_1,\dots,p_t\}\) congruent to one modulo four. Fix the box side \(s_0\ge2\) (the subset construction uses \(s_0=2\)) and the individual degree bound \(k\). All constants in this section may depend on these fixed data. The subgroup generated by 5 modulo \(2n\) consists of the classes congruent to one modulo four and has order \(m\), by \(v_2(5^{2^j}-1)=j+2\). Compute \(a_i\bmod m\) from \(p_i=5^{a_i}\bmod 2n\) by listing its \(m\) powers. The box automorphisms with labels \(\prod_i p_i^{v_i}\), \(0\le v_i<s_0\), are distinct once \(2n>\prod_i p_i^{s_0-1}\), by unique factorization. The finitely many smaller degrees can be handled by the fixed-dimensional base case of the relevant theorem.

There is a computable \(c_{\mathcal P}\ge2\) such that, for every nonzero integer vector \(b\),
\[
  \left|\prod_i p_i^{b_i}-1\right|_2
   \ \ge\ (\mathrm e\max_i|b_i|)^{-c_{\mathcal P}}.
\]
This is Yu's bound for rational 2-adic units. The difference is nonzero by multiplicative independence, also for signed exponents. In the primary theorem discard zero coordinates, use the elementary lifting-the-exponent bound on a singleton, and maximize over the finitely many supports. The stated rational formulation permits zero coordinates directly. [Yu, *Linear forms in p-adic logarithms II*, §0.1](https://www.numdam.org/item/CM_1990__74_1_15_0.pdf#page=2) · [Evertse, Theorem 5.16](https://pub.math.leidenuniv.nl/~evertsejh/dio12-5.pdf#page=18)

Put \(a=(a_i)_i\) and \(\Lambda=m\mathbb Z^t+2\mathbb Za\). Its dual satisfies
\[
 m\Lambda^\#=\{b\in\mathbb Z^t:2a\cdot b=0\pmod m\}.
\]
For any nonzero \(b\) on the right, \(\prod_i p_i^{2b_i}=1\bmod 2n\). Yu's bound gives \(\|b\|_\infty\ge(2n)^{1/c_{\mathcal P}}/(2\mathrm e)\). Thus \(\lambda_1(\Lambda^\#)\ge(2n)^{1/c_{\mathcal P}}/(2\mathrm e m)\). For clarity, an LLL basis of \(\Lambda\), with Gram–Schmidt lengths \(g_j\), satisfies \(g_j^2\le 2^{t-j}g_t^2\). The last dual basis vector has length \(1/g_t\). Successive nearest-plane rounding consequently gives
\[
 \rho(\Lambda)\le\tfrac12\sqrt{\sum_jg_j^2}
 \le\frac{\sqrt{2^t-1}}{2\lambda_1(\Lambda^\#)}.
\]
Applying this to the translate \(a+\Lambda\) gives an odd \(u\bmod m\) with centered representatives \(e_i=[u a_i]_m\) of magnitude \(O_{\mathcal P}(n^{1-1/c_{\mathcal P}})\). Scanning all the odd \(u\) and minimizing \(\sum_i|e_i|\) attains this bound for their sum in \(O_{\mathcal P}(n\operatorname{polylog}n)\) bit operations. The algorithm does not need a numerical approximation to any 2-adic logarithm.

Let \(g=5^{u^{-1}}\bmod 2n\), with the inverse taken modulo \(m\). Choose a rational prime \(\ell\equiv g\bmod 2n\) above \(k\), all the \(p_i\), and any fixed scale required by the subsequent lift. One can ensure this lower bound by choosing a dyadic \(M\) at least \(2n\) and the fixed thresholds and searching the class \(M+[g]_{[1,2n)}\bmod 2M\). Linnik's theorem gives \(\ell=n^{O(1)}\) for large \(n\), so deterministic search and primality testing take polynomial time. Its residue degree in \(K=\mathbb Q(\zeta_{2n})\) is \(m\). Its image generates the Galois group of \(K^+\) as well. [Xylouris, *On the least prime in an arithmetic progression and estimates for the zeros of Dirichlet L-functions*](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1)

At any \(\mathfrak l\mid\ell\) all box automorphisms are powers of its Frobenius, with integral positions \(j_v=\sum_i v_i e_i\). Put \(j_* = \min_v j_v\). The distinct positions \(j_v-j_*\) lie between zero and
\[
 H=(s_0-1)\sum_i|e_i|=O_{\mathcal P,s_0}(n^{1-1/c_{\mathcal P}}).
\]
Use a local generator or basis for the original unknown at \(\mathfrak l\) and its conjugates for the box variables. Normalize a nonzero returned form locally by a coefficient of minimum valuation. Its reduction over \(\mathbb F_{\ell^m}\) is then nonzero. Substitute \(Z^{\ell^{j_v-j_*}}\) for each affine variable. For a homogeneous pair use \([X^{\ell^{j_v-j_*}}:Y^{\ell^{j_v-j_*}}]\). The new unknown is the \(j_*\)-th Frobenius conjugate of the original residue. Inverse Frobenius recovers it, including when \(j_*<0\). Distinct monomials stay distinct since their individual exponents are digits \(0,\ldots,k<\ell\) at distinct base-\(\ell\) positions. In the projective case each variable pair has a fixed homogeneous degree, so its \(X\)-exponent determines its \(Y\)-exponent. Dehomogenize to find finite roots and separately test infinity. The dense degree and the number of candidate residues are at most \(k s_0^t\ell^H+1\).

Construct the residue field by factoring \(X^n+1\bmod\ell\) and choosing a factor. The linear factors of the specialized polynomial can be obtained in verified expected time polynomial in its dense degree and \(m\log\ell\), including repeated roots. For example, first take the gcd with \(Z^{\ell^m}-Z\) by modular powering and split the resulting square-free product. Finding local bases, normalizing coefficients and undoing Frobenius take polynomial time in the field and coefficient representations. Hence the entire residue list costs \(2^{O_{\mathcal P,s_0,k}(n^{1-1/c_{\mathcal P}}\log n)}\operatorname{poly}(\beta)\). Equivalently use the effective exponent \(\epsilon_{\mathcal P}=1/(2c_{\mathcal P})\) and write \(2^{O_{\mathcal P,s_0,k}(n^{1-\epsilon_{\mathcal P}})}\operatorname{poly}(\beta)\). Each subsequent fixed-rank canonical-filtration computation can be charged separately per returned residue. In the standard halving recursion the sum of the exponents at successive degrees is a geometric sum. Local factoring may use verified random splitting. The quantum filtration calls can be amplified over the resulting work bound. [Cantor and Zassenhaus, *A new algorithm for factoring polynomials over finite fields*](https://doi.org/10.1090/S0025-5718-1981-0606517-5)

For the affine theorem choose also \(\ell>2eC\). For each returned residue take its lift \(r\in I\), apply the single-chain degree-one recovery on \(\mathfrak l I\) with target \(t-r\), and test the actual lift against the original cap. Each such call has polynomial-bit input and quasipolynomial expected cost. Multiplication by the subexponential number of calls preserves the stated exponent saving. This completes the affine proof at every fixed \(C\).

### A width lower bound with two fixed primes

Consider any change of Frobenius generator giving a common univariate reading of the three positions for \(1,p_i,p_j\), for distinct fixed rational primes. If their integral positions have span \(W\), subtract the position of the identity to obtain \(f_i,f_j\) of magnitude at most \(W\). Then \(p_i^{f_j}p_j^{-f_i}=1\bmod 2n\). For sufficiently large \(n\) the exponents are not both zero. Unique factorization makes this rational product different from one, and Yu's bound for the two primes forces \(W\ge (2n)^{1/c_{ij}}/\mathrm e\) for an effective constant \(c_{ij}\). If the powers are identified only up to sign in the real field, double both exponents and use the same bound with the extra factor two in the denominator. The *full dense substitution range* for a box containing those positions therefore reaches exponent at least \(\ell^W\ge2^{\Omega(n^{1/c_{ij}})}\). Materializing that range costs more than quasipolynomial time for all sufficiently large dyadic degrees. A particular returned form can have smaller support, and the estimate does not bound the complexity of sparse root extraction or of other exact algorithms. Invertible binomials and certain positive-dimensional power-sum equations admit direct global recovery. [Binomial recovery](BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md) · [Power-sum recovery](POWER_SUM_READOUT_OF_CONJUGATE_WORDS.md)

## Recovering complex lines in a binary module

Write \(P\) for a rank-two projective \(R\)-module with positive invariant physical metric. To find every saturated \(K\)-line of scale at most \(c\,g(P)\), form the tensor product of the homogeneous degree-\(k\) algebraic dual forms on the \(s\) conjugated copies \(g_A P\). Use the complex Bombieri metric on each copy. In Hermitian-orthonormal coordinates, \(X^iY^{k-i}\) has squared norm \(1/\binom{k}{i}\), and evaluation at a unit vector is a contraction by the binomial formula. Put \(J_k=(\prod_{i=0}^k\binom{k}{i})^{1/(k+1)}\). The single-copy squared determinant scale is \(g(P)^{-k}/J_k\). This follows by the determinant character of the symmetric power in a local basis and holds for a projective module by multiplying its local determinant ideals. Also \(J_k^{1/k}\longrightarrow\sqrt{\mathrm e}\), by integrating the binary entropy over \([0,1]\). [Intrinsic Bombieri determinant](../../BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

Use the same disjoint pairs at every \(p\in\mathcal P\). In conjugate local frames with coordinates \(X,Y\) and \(U,V\), replace \(X^iY^{k-i}U^jV^{k-j}\) by
\[
 X^{i-pv}Y^{k-i}U^jV^{k-j-v}
                  \big((X^p V-Y^p U)/p\big)^v,\qquad
              v=\min(\lfloor i/p\rfloor,k-j).
\]
The bidegree remains \((k,k)\), and lexicographic triangularity gives exactly the affine gain \(p^{-s A_{p,k}}\) in squared determinant. HNF glues the local changes in the same finite quotient as before. For any nonzero \(w\in P\), set \(\mathfrak a=P^\vee(w)\), the ideal generated by all algebraic dual readings of \(w\). At every prime above \(p\), divide \(w\) by a local generator of \(\mathfrak a\) and use the Frobenius conjugate generator for its partner. The normalized coordinates are integral and primitive, so \(X^pV-Y^pU\) vanishes modulo \(p\) locally. Bihomogeneity restores the evaluation ideal \(\prod_A(g_A\mathfrak a)^k\) for the full tensor. This checks all prime allocations even when no global free basis exists.

Let \(S=P\cap Kw=\mathfrak a^{-1}w\) and write \(H(w)\) for the squared length at a complex embedding. Then \(g(S)=\operatorname{GM}(H(w))(N\mathfrak a)^{-2/n}\). On a line with \(g(S)\le c\,g(P)\), the determinant bound times the squared evaluation bound, divided by the squared scale of the evaluation ideal, is at most
\[
                     (c^k/J_k)^s \prod_{p\in\mathcal P}p^{-sA_{p,k}}.
\]
If this is below one, every form in the first canonical term vanishes at the conjugate tuple of the sought line. It suffices that \(c<\sqrt{\mathrm e}\,G_{\mathcal P}\) and \(k\) is sufficiently large. The unbounded supply of \(G_{\mathcal P}\) therefore handles every fixed \(c\).

Choose the common prime \(\ell>c^2\) from the preceding section and choose a prime \(\mathfrak l\mid\ell\) of residue degree \(n/2\). Its homogeneous readout gives all candidate projective residues, including infinity. For each residue let \(P_v\subset P\) be the inverse image of its one-dimensional subspace in \(P/\mathfrak lP\). Since \([P:P_v]=N\mathfrak l=\ell^{n/2}\), we have \(g(P_v)=\sqrt\ell\,g(P)\). The matching saturated line remains there in full and has scale strictly below \(g(P_v)\). Two independent lines have a product of scales at least \(g(P_v)^2\) by exterior volume and integral index, so the first canonical term of \(P_v\) returns the matching line. Intersect with the original \(P\), test the original scale, and remove duplicates. This charges one fixed-rank call per candidate.

For the homogeneous ball in \(P=L\) take \(B\le C s_1\), using any fixed \(c\ge C\) in the line search. Each sought word spans a line with \(s_1\le g(S)\le q(w)\le B\le Cg(L)\), where the middle inequality follows from the integral content and AM–GM. On each acquired line the affine unary theorem at target zero now lists the whole required ball, because \(B\le Cg(S)\). Verify all words in \(L\) and exclude zero. The product of the two subexponential costs retains the stated form after taking the smaller of the fixed positive exponents. For the finitely many small degrees, fixed-dimensional ellipsoid listing has polynomial binary cost at this cap by \(\mu(L)\ge s_1\) and packing; infeasible branches can be counted or discarded by fixed-dimensional integer programming. This proves the binary theorem without a supplied line or incumbent. [Earlier binary ball through \(9s_1/4\)](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md#acquiring-the-complex-line-in-ring-rank-two)

## Unary flags, a rank-three seed and exact affine ties

Suppose a fixed-rank marked lattice \(L\) has a supplied saturated \(K\)-flag
\[
         0=L_0\subset L_1\subset\cdots\subset L_r=L,\qquad
         a_i=g(L_i/L_{i-1}),
\]
with all quotients unary, in their orthogonal quotient metrics. The affine ball of \(L\) at **any** rational target is computable in expected quantum quasipolynomial time through \(B\le(3/2)\min_i a_i\). For every fixed \(C>0\) the corresponding subexponential bound holds through \(B\le C\min_i a_i\). Starting with the last quotient, list all its projected words through the residual cap. For each result take a lift by HNF, subtract the lift from the current target, project it to the lower flag space, and subtract from the cap the squared length of the perpendicular residual. The Pythagorean identity shows that this lists every physical point at that node with its original cost. Repeat down the flag. The residual cap never increases. Fixed depth bounds the product of the call counts, and exact rational projectors and lifts have polynomial bit size at fixed rank. This also applies whenever the canonical filtration has only unary steps. A flag may be measured by its individual scales; the conclusion does not assert such a flag at the desired scale on every input. [Earlier flag and shifted-fiber analysis](UNARY_FLAGS_AND_SHIFTED_FIBERS.md)

On the same flag, the *homogeneous* cap improves to \(B\le(5/2)\min_i a_i\) in quasipolynomial time. Follow the zero projection through the flag and use the homogeneous unary \(5/2\) theorem to list each possible first nonzero projection. A nonzero coordinate in its unary quotient costs at least \(a_i\) by AM–GM. The remaining target is affine and its budget is at most \((3/2)\min_i a_i\), so the affine flag recursion just proved lists every lift. There are at most \(r\) possible indices for the first nonzero coordinate. In particular a canonically computed fully unary filtration gives this cap with \(\min_i a_i=s_1(L)\). [Homogeneous unary bound](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

For rank three a **single** nonzero seed \(w\) of grade \(B=q(w)\le3s_1(L)/2\) already suffices for an exact quasipolynomial search through its grade. Let \(U=L\cap Kw\) and let \(T=L/U\) have the orthogonal quotient metric. The seed gives \(s_1(L)\le g(U)\le B\). For each saturated marked sublattice \(M\subseteq T\) of ring rank \(j=1,2\), its full preimage \(\widetilde M\) satisfies
\[
        g(U)g(M)^j=g(\widetilde M)^{j+1}\ge s_1(L)^{j+1}.
\]
Thus \(g(M)\ge s_1(L)(2/3)^{1/j}\ge2s_1(L)/3\). The first canonical term of \(T\) is marked, so \(s_1(T)\ge2s_1(L)/3\). The quotient cap fits \(B\le9s_1(T)/4\). Obtain the complete homogeneous rank-two list there with the earlier quasipolynomial theorem, include zero explicitly, and solve each remaining affine unary fiber using \(B\le3g(U)/2\). This gives every point of the original ball, including the winner even if it has no component on the seed line. Intersections, quotient bases and rational targets here come from the written seed and Gram.

An affine tie can persist at arbitrarily high dyadic precision. In \(R\) with the standard coefficient metric, \(g(R)=1\). For dyadic \(n\ge8\) take \(M=2^b\ge8\) and
\[
                    t=(1+X+X^2+X^3+X^4)/2+X^5/M .
\]
Each of the five half-integral coordinates has two choices, and every remaining coordinate has the unique nearest integer zero. Exactly \(32\) points attain squared distance \(5/4+1/M^2<3/2\), including zero. They are the entire list through \(3/2\). Any change at the sixth coordinate adds at least \(1-2/M\ge3/4\), a change in an unoccupied coordinate adds at least one, and an additional displacement from one of the half-integral coordinates adds at least two. The target has exact additive order \(M\) modulo \(R\). Thus the list bound pays for all ties independently of the numerical denominator, while the written target still contributes its binary length to \(\beta\).

The binary theorem allows arbitrary numerical moduli on inputs whose induced marked Gram meets its cap. On native graphs the ratio \(\mu/s_1\) can increase with the degree. Taking \(C\) to grow changes the number of primes, the auxiliary field rank and the exponent saving. The proof gives no unrestricted \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) bound. [Native large-minimum family](NATIVE_GRAPH_HALF_PROJECTIONS.md)
