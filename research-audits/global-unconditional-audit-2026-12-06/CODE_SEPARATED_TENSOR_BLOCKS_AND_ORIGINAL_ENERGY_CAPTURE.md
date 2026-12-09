# Code-separated tensor blocks and original-energy capture

Analytical note, 9 December 2026. No mathematical program is used. The partition, metric identities and named-point readers below are positive processing operations. The counterexamples concern specified independent-block selection rules, not general tensors, cap inequalities or input-dependent joint selection. Root proposed the code partition; proof auditor independently supplied the parity-ideal example, cross-monomial test and joint dyadic repair. All-four FULL private saved-copy analytical reviews: PASS. All-four FULL final repository-copy and exact README reviews: PASS.

## 1. Three different tensor metrics

Start with a unary reciprocal orbit chart E=Rx containing the actual source L, as in [RECIPROCAL_DUAL_ORBIT_PROBES_AND_FOURIER_CAPTURE.md](RECIPROCAL_DUAL_ORBIT_PROBES_AND_FOURIER_CAPTURE.md). In its basis b_i=J^i x, write L=X A with an actual full-rank sublattice A of Z^n. Normalize the metric by c=q(x)>0, so K=X^T G X/c has diagonal one, is positive rational and commutes with the signed cyclic mark. Original WORD energies are c times the normalized word energies below. All subsequent inner products and tensor norms use q/c; original m-fold squared tensor norms therefore scale by c^m. Put a=max_(i!=j)|K_ij|<1. All original membership conditions A, denominators and written heights remain part of the input.

For m>=1, the ordered tensor basis b_u=b_(u_1) tensor ... tensor b_(u_m), u in [n]^m, has Gram H=K^(tensor m). If w=Xz, its full coefficient tensor is t=z^(tensor m). For a subset C of indices, set H_C=H[C,C]. These are three different operations:

    supported tensor energy:       t_C^T H_C t_C;
    coefficient-quotient energy:   t_C^T Q_C t_C,
             Q_C=((H^(-1))[C,C])^(-1);
    physical projection energy:    g_C^T H_C^(-1)g_C,
             g_C=(Ht)_C, (g_C)_u=product_j (Kz)_(u_j).       (1)

The second is the least energy among ALL real tensors with prescribed coefficient restriction t_C, by the Schur complement. The third is the energy of the orthogonal projection of w^(tensor m) onto span{b_u:u in C}; its coefficients are H_C^(-1)g_C. In particular the coordinate-feature quotient metric is NOT H_C. Although Q_C<=H_C, small off-diagonal entries of H_C alone give neither an original-cap bound for coordinate truncation nor a lower bound for physical projection mass. All three matrices are exactly computable from products of entries of K or K^(-1), without expanding the tensor ambient space for a named C.

## 2. Code conditioning and a geometric test

If C has Hamming distance d and P=|C|, then H_C has diagonal one and off-diagonal magnitude at most a^d. With rho=(P-1)a^d, the quadratic-form row-sum bound gives

    (1-rho)Id <= H_C <= (1+rho)Id.                           (2)

Only when rho<1 is the resulting inverse bound useful. This conditions the frame but says nothing about how much of a particular pure tensor it captures.

For example, take K=Id and a unit vector w flat on a coordinate support S of size s>=2. Its physical projected squared mass is |C intersect S^m|/s^m. Deleting any d-1 positions is injective on C intersect S^m: two words with the same remaining positions would be at distance at most d-1. Hence

    ||Proj_C(w^(tensor m))||^2 <= s^(1-d).                   (3)

This elementary Singleton argument tests geometric mass, not lattice minimum coverage. Jointly using many codes can retain every tensor coordinate. Small mass also need not prevent exact nonlinear readout, as Section 3 shows. No general acquisition lower bound follows from (3).

## 3. Complete unary block partition and exact readout

Identify the coordinate alphabet with Z/nZ. For each shift tuple a_vec=(a_2,...,a_m), let C_a consist of (t,t+a_2,...,t+a_m), t in Z/nZ. These n^(m-1) disjoint sets partition all n^m ordered indices. Each contains n words and has distance m. This cyclic partition needs no finite-field construction; it is enough to price the distance-m endpoint of the code proposal.

For odd m, choose the signed orbit basis g_t=J^t x tensor J^(t+a_2)x tensor ... tensor J^(t+a_m)x, using actual powers before reducing indices. It differs from the unsigned indexed basis only by known signs. Simultaneously shifting both vectors in each factor shows that every block Gram in this basis is K^(entrywise m). The operator J^(tensor m) sends g_t to g_(t+1), with wrap sign -1. Each block has ordinary dimension n and native ring rank one, with off-diagonal bound a^m. The index cover is acquired from the input alone at total n^m times polynomial written cost.

In the repetition block C_0, let Z be a supplied rational tensor in that block. Compute its inner products g=H_C coeff(Z). If Z=Proj_C0(w^(tensor m)), then g_i=<b_i,w>^m, with the pairing in the normalized inner product q/c. At odd m each entry has a unique real root. Test rationality by exact integer m-th-root tests on reduced numerators and denominators, rejecting a failure. The recovered readings r_i give z=K^(-1)r and w=Xz. Test actual source membership, nonzero status, original energy cap and the supplied projection equations. Every genuine projection has a unique polynomial-bit original reader; all false tuples are charged. The coordinate repetition tag (z_i^m)_i has the analogous simpler reader. Neither reader acquires its tuple.

The repetition projection also has a priced exact arithmetic module. In the ORIGINAL integer coordinates of L, its coordinate map Phi_m is a rational polynomial map of total degree m into Q^n. Its ordinary value lattice M_m=span_Z{Phi_m(w):w in L} is generated by values on the nonnegative integer Newton nodes u with |u|_1<=m. Multivariate finite differences express its binomial-basis coefficients as integer combinations of these values; binom(u,alpha) is integral for every u in Z^n. The node count is binom(n+m,m). Clear a common denominator and use ordinary HNF to acquire this lattice and its actual projected Gram. This is whole-source arithmetic, not a capped value module.

The lattice has full rank n: after an invertible rational linear change, the feature polynomials are the independent pure powers r_i^m, and the original lattice is Zariski dense. It is stable under the block mark because Phi_m(Jw)=J_C Phi_m(w) for odd m. The same Newton construction applies to every cyclic block; its nonzero rational value span is mark-stable and hence full rank by irreducibility of X^n+1. Integer combinations of values need not themselves be values, so readout rejection remains essential. Node evaluation, normal forms, inverse Grams and root tests have fixed polynomial dependence on original bit height. At m=O(log n), acquisition, even over all blocks, costs exp(O(log^2 n)) poly(beta).

A native-rank-one quasipolynomial routine on EACH n-dimensional block, if applicable to its actual arithmetic input, can be paid over n^(m-1) blocks within exp(O(log^2 n)) poly(beta). This does not license a generic quasipolynomial solver on dimension n^m: exp(O(log^2(n^m))) can be exp(O(log^4 n)). Polynomial linear algebra in n^m is affordable; that stronger solver cost is a different budget.

## 4. Actual first-shell failure of independent nonzero block minima

Let n>=8 be dyadic, R=Z[zeta_(2n)], f=sum_(j=0)^(n-1)zeta^j, and

    L=I=2R+Z f=(1-zeta)^(n-1)R,       q=q_0.                (4)

The ideal equality follows modulo 2R from (1+X)^(n-1)=sum_j X^j over F_2. Its coefficient vectors are exactly those with all entries even or all entries odd. This is a written unary marked ideal. The vector y=1 is a valid metric-dual seed, whose reciprocal overchart is R with K=Id. The complete original first shell is {+/-2zeta^j}, of energy four: a nonzero even vector costs at least four, whereas any odd vector costs at least n.

Choose the least odd m with 4^m>n. Then m=O(log n), m>=3 and 4^m<=16n. In EVERY cyclic-shift block, an odd source word has n odd monomial coordinates, so its projected squared norm is at least n, attained by f. Every even word has all monomial coordinates divisible by 2^m; its NONZERO block image has squared norm at least 4^m>n. Thus every optimum of every nonzero PURE-IMAGE block problem lifts only to original words of energy at least n. Independent exact minimization of those nonzero images misses the original first shell, even if nonlinear pure-image optimization is supplied for free. Each original minimum has repetition-block energy 4^m and zero image in every nonconstant block. Completing zero fibers or coupling original energy is outside this counterexample.

The repetition arithmetic is also exact: Phi_m(z)=(z_i^m)_i has ordinary value lattice M_m=I. Parity gives M_m subset I. Conversely Phi_m(f)=f, Phi_m(2e_i)=2^m e_i and Phi_m(f+2e_i)-Phi_m(f)=(3^m-1)e_i. Since odd m gives 3^m-1=2 mod4, gcd(2^m,3^m-1)=2; integer combinations supply every 2e_i. Its shortest lattice tags +/-2e_i are false m-th-power images. Every true image of an original minimum has squared norm 4^m. A literal complete list through that radius contains the signed 2-vectors on n/4 coordinates, at least 2^(n/4) binom(n,n/4) distinct vectors of energy n<4^m. The output is exponential. This excludes that full-ball listing rule, not succinct filtering or another original-energy reader.

## 5. Exact original energy needs more than separate block quadratics

For K=Id, summing coefficient squared norms over the complete partition gives sum_u (product_j z_(u_j))^2=(sum_i z_i^2)^m exactly. Full joint energy therefore restores the original objective in (4); the previous failure is a selection error, not a lost index. At odd m, a supplied full tuple is checked for pure-power consistency through its repetition entries in polynomial time in n^m, followed by original membership and energy tests. Searching for a compatible tuple is a separate operation.

There is a precise limitation for one attempted extension of this identity. Let m>=2 and permit ANY collection of codes of minimum Hamming distance at least two. A sum of arbitrary quadratic forms supported separately on their coefficient-feature vectors has zero coefficient on z_i^(2m-1)z_j for i!=j. One degree-m factor would have to be the all-i word and the other would have exactly one j; their ordered tensor indices differ in one position, so they share no such code. But

    [z_i^(2m-1)z_j] (z^T K z)^m = 2m K_ii^(m-1)K_ij.       (5)

Whenever K_ij!=0, exact equality with original powered energy is impossible using only these separate block quadratic forms, even with overlapping codes and arbitrary signed weights. Cross-block terms or different features are required for an exact identity. This says nothing against inequalities valid on a cap, nonlinear coupling, joint divisibility or a different representation. Summing Euclidean coefficient block norms gives q_0(z)^m. Its universal spectral comparison to q_K(z)^m retains lambda_min(K)^m and lambda_max(K)^m; taking m-th roots does not improve the original condition-number loss.

## 6. A genuinely passing joint relation on the control family

The preceding control is repaired by a low-degree joint arithmetic relation. For dyadic n>=16 and the same source I, define

    F(z)=(1/8) sum_(i<j) z_i^2 z_j^2
        =(q_0(z)^2-sum_i z_i^4)/16.                        (6)

This is integer-valued on the ENTIRE source. If all coordinates are even, each product is divisible by 16. If all are odd, their squares are 1 modulo 8; binom(n,2) is divisible by 8, so the numerator in the first expression is divisible by 8. On the real original cap q_0(z)<=4, Cauchy--Schwarz gives sum_i z_i^4>=q_0(z)^2/n and therefore 0<=F(z)<=1-1/n<1. Every original word in that cap must have F(z)=0. Nonnegativity of its summands forces support at most one. Actual source membership then gives precisely zero and +/-2e_i, recovering the complete original first shell.

This is directly a code-block aggregate: at m=2, F=(1/16) sum_(a!=0)||z^(tensor2)|C_a||_2^2, because directed off-diagonal pairs count each unordered pair twice. Individual blocks do not suffice; the global division is justified by the joint parity source. The degree is four, the expression has O(n^2) displayed monomials or an O(n)-size circuit, and its exact cap proof does not require expanding a high tensor power. The cap is acquired from the written word 2e_0, not from an unknown minimum.

The operation can be applied whenever an acquired reciprocal chart is verified to have K=Id and actual coordinate lattice A=2Z^n+Z(1,...,1). These equalities are tested by rational Gram arithmetic and integer normal forms. Restore the scale c in the cap 4c and in all reported energies. Axis membership and output in original coordinates are polynomial-time; a failed shape test is charged and makes no assertion. A hidden integral coordinate change preserves the verification and outputs once this chart is acquired. This gives unconditional capture on this recognized input family after its explicit chart interface, not a new suitable-seed theorem or arbitrary-source guarantee. It demonstrates that original-cap inequalities plus joint integer-valuedness can repair the exact independent-block failure.

## 7. A sufficient contraction interface and the remaining target

For a separately acquired rational ordinary linear reading ell and a known nonzero value b=ell(w), contract a named physical projection Z=Proj_C(w^(tensor m)) in m-1 slots by ell/b. It gives a rational center w_hat satisfying

    ||w-w_hat||^2 <= ((q(w)/c)^m-||Z||^2)
                       (||ell||_*^2/|b|^2)^(m-1).          (7)

The true tensor contracts exactly to w, and the tensor-product functional has the displayed operator norm. All norms in (7), including the dual norm, use q/c. Multiplying the normalized squared-error bound by c gives the original squared-error bound. If this c-scaled bound meets a separately priced original squared completion radius delta, that completion operation applies. The anchor, value branches, tensor acquisition and every failed completion are charged; enumerating a binary-large interval for b is not automatically quasipolynomial. This is only a sufficient interface. Exact repetition readout shows it is not a necessary condition for all useful tensor methods.

The remaining general target is joint ORIGINAL-energy capture, not index coverage: acquire a compatible tuple or a sound relation whose priced original completion includes a minimum, with every empty and false branch within budget. Code conditioning, the complete partition, the whole-source value lattice and odd-power injectivity alone do not establish this. Section 6 supplies a concrete positive instance; nothing here excludes input-dependent correlations, a different passing cap inequality or another tensor bank.

## 8. Prior credit and review scope

[SPARSE_RECURSIVE_TENSOR_JL.md](SPARSE_RECURSIVE_TENSOR_JL.md), SHA256 b3ad3c19ec126e2fefeb74e42d2d17198a1d63dcb1b5f1ddab29fff6c191e97b, already prices fixed sparse tensor dictionaries and separates norm preservation from certificate capture. [SPARSE_LEAF_TENSOR_FIRST_SHELL.md](SPARSE_LEAF_TENSOR_FIRST_SHELL.md), SHA256 322c5fbd50c33fe57cc3ca4e370e58d9b4ff65d3217de959fcf0f340cdc46838, gives a positive full-support product on an acquired grid and distinguishes small representation width from acquired acceptance. Both were fully read for scope. The reciprocal overchart and cofactor membership interface are inherited from [RECIPROCAL_DUAL_ORBIT_PROBES_AND_FOURIER_CAPTURE.md](RECIPROCAL_DUAL_ORBIT_PROBES_AND_FOURIER_CAPTURE.md), SHA256 7bf2da0e75940c0a6403ac2957ffaffecffbd6093059fc61f934b50c76fd2821. Standard tensor Gram, Schur complement, code deletion and Newton interpolation arguments are reproduced above. The dyadic control relation is proved directly; no novelty for general tensoring, polarization or integer-valued-polynomial search is asserted.

Full analytical coverage through (7), Sections 1–8. All-four FULL private saved-copy analytical reviews: PASS; all-four FULL final repository-copy and exact README reviews: PASS.
