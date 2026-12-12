# Boolean multipliers for one split residue of a sign word

The compact single-place sign problem supplies a prime \(p\), a marked evaluation point \(a\), and \(t=\sum_{i=1}^m c_i\epsilon_i\) in \(\mathbb F_p\), where each \(\epsilon_i=\pm1\). In the half-interval example \(m=n/2-1\), \(c_i=a^{i-1}\), and the input slope is multiplied by the known \(M\) to obtain \(t\). The common good-prime exclusion there ensures that the \(2^m\) sign sums are distinct. Recovering the signs then recovers the full first shell in the named cube. The following results apply to any such injective evaluation, with \(c_i\ne0\) and \(p>m\) odd. [Compact one-place inversion and the extra ternary reading](A_SPLIT_PRIME_AND_ONE_TERNARY_PLACE_RECOVER_HIDDEN_SIGN_WORDS.md)

Work in \(A=\mathbb F_p[X_1,\ldots,X_m]/(X_i^2-1:1\le i\le m)\) and put \(L=\sum_i c_iX_i\). Write \(X_S=\prod_{i\in S}X_i\). The squarefree monomials are a basis of all functions on the sign cube, by the invertible two-point evaluation matrix in each variable. Degree in \(A\) means the degree of the unique multilinear representative. For an occupied \(t\), the ideal \((L-t)\) is exactly the set of functions vanishing at the unique signed preimage. Indeed one can divide pointwise by \(L-t\) at every other point. We study certificates of the form
\[
                 Q_t((X_i)_{i\in S})=(L-t)H_t\quad\text{in }A,          \tag{1}
\]
where \(Q_t\) is a nonzero function on the signs in \(S\). Both the relation and its support may be chosen after seeing \(t\). Its zero set excludes at least one assignment to \(S\).

## Degree of a certificate on an actual input

For every occupied \(t\) and every nonzero relation (1),
\[
                  \deg_A H_t\ \ge\ \lceil(m-|S|)/2\rceil .              \tag{2}
\]
To prove this, fix an assignment to \(S\) on which \(Q_t\) is nonzero. On the remaining \(l=m-|S|\) signs the product of a shifted linear form by the restricted \(H_t\) is a nonzero constant. For \(l=0\) the claim is immediate.

The associated graded algebra in these remaining variables is the squarefree algebra with \(X_i^2=0\). A repeated index in a Boolean product lowers its degree by two, which gives this multiplication on leading terms. Rescale the nonzero coefficients so that multiplication by the leading linear form is the operator \(U\) adding every missing index with coefficient one. Let \(D\) remove every present index with coefficient one. On homogeneous degree \(k\),
\[
                    (DU-UD)v=(l-2k)v .
\]
The terms that exchange two different indices cancel, leaving the stated diagonal. If \(Uv=0\), induction on \(j\) gives
\[
           U D^jv=-j(l-2k+j-1)D^{j-1}v,\qquad 1\le j\le k+1 .
\]
For \(k<l/2\) the two factors on the right are positive and at most \(l<p\). Starting with \(D^{k+1}v=0\) and descending gives \(v=0\). Thus for any nonzero multiplier of degree \(k<l/2\), multiplication by the shifted linear form has degree exactly \(k+1\), even with coefficients chosen using \(t\). The required constant product is impossible in this range. Specializing some variables to signs cannot increase the multiplier degree, proving (2).

For \(3|S|<m+2\) the stronger conclusion is \(\deg_A H_t\ge\lceil m/2\rceil\). Indeed a lower degree on the full cube would force \(\deg_A H_t=\deg_A Q_t-1\le |S|-1<(m-|S|)/2\), contrary to (2). This includes deriving even one coordinate bit when \(m\ge2\). A complete squarefree basis through the cutoff has exponentially many monomials. This statement concerns full degree truncations. A single high-degree monomial can be written with only \(m\) indices.

## Tensor rank for every occupied target

There is also a size bound for target-dependent multipliers. On the same assignment where \(Q_t\ne0\), split the \(l\) remaining signs into blocks of sizes \(u,v\), \(u+v=l\). Each block's partial sums are distinct by injectivity on the full cube. Index the rows by the first sums \(y\) and the columns by the second sums \(z\). The restricted multiplier is the matrix \(c/(y+z-t')\) for some fixed \(c\ne0,t'\); no denominator vanishes because the fixed assignment excludes the unique solution. Every square minor is nonsingular. Indeed, a dependence among its columns would make a sum of their distinct simple fractions vanish on at least as many different \(y\)'s as there are terms. Clearing denominators gives a zero polynomial by its degree, and evaluation at the distinct poles kills each coefficient. The matrix rank is therefore exactly \(2^{\min(u,v)}\). Every squarefree monomial, and every product of one function from each block, has rank at most one on this restriction. At a balanced split any multiplier for (1) consequently requires at least \(2^{\lfloor l/2\rfloor}\) such products, even when the expansion is chosen for this one \(t\).

For a parity relation \(Q=X_T-\sigma\) with \(T\ne\varnothing\), the same bound uses nearly **all** \(m\) signs regardless of \(|T|\). Partition them into two nonempty blocks of sizes \(\lfloor m/2\rfloor,\lceil m/2\rceil\). In each block fix the product of the signs on its intersection with \(T\), using \(+1\) for an empty intersection. Choose the two products to multiply to \(-\sigma\). Each block retains at least half its assignments, independently, and \(Q=-2\sigma\ne0\) throughout their rectangle. The restricted multiplier matrix has rank at least \(2^{\lfloor m/2\rfloor-1}\) by the same minor argument. This bound holds for every occupied input and every such balanced split when \(m\ge2\).

## Arbitrary degrees in a fixed bank

Fix a space \(V\subset A\) of dimension \(D_0\) after \(p,a,c_i\) are known and before \(t\) is chosen. The number of actual sign targets \(t\) admitting (1) for any \(H_t\in V\) and any \(S\) of size at most \(r\) is at most
\[
                 D_0\sum_{j=1}^r {m\choose j}2^j(2^j-1).               \tag{3}
\]
There is no height or degree bound on the fixed functions in \(V\). To prove (3), fix \(S\), its true pattern \(\eta\), and a different pattern \(\eta'\) on which \(Q_t\) is nonzero. Let \(T_\eta\) be all sums on the first fiber and \(Z_{\eta'}\) all sums on the second fiber. Injectivity gives disjoint sets of the same size \(2^{m-|S|}\), with exactly one sign tuple for each sum. On the second fiber the restriction of \(H_t\) is the vector with entries \(Q_t(\eta')/(z-t)\), indexed by \(z\in Z_{\eta'}\). As \(t\) ranges over \(T_\eta\), the vectors \((1/(z-t))_z\) are linearly independent over \(\mathbb F_p\). Indeed, multiply a vanishing linear combination by the product of its distinct denominators. The numerator has degree smaller than the number of terms and vanishes at every \(z\in Z_{\eta'}\). It is zero, and evaluating the cleared identity at each pole forces its coefficient to vanish. This proves independence for these specific finite-field values, including when the nonzero numerators \(Q_t(\eta')\) are target-dependent.

The restriction of \(V\) has dimension at most \(D_0\), so it contains at most \(D_0\) of the required vectors up to nonzero scalars. Summing over the named patterns and supports gives (3). The same argument sums the dimensions for a bank of spaces. For total dimension \(\exp(o(m))\) and \(r=o(m)\), the exceptional fraction among the actual \(2^m\) sign targets is \(\exp(-\Omega(m))\). In particular even high-degree, quasipolynomial-width common banks cannot certify a nonzero relation on an adaptively chosen polylogarithmic number of sign coordinates for most of these inputs.

A written bank of powers \((L-t)^{e_i}\Phi_i\), \(e_i\ge1\), has all its linear combinations in \((L-t)V\) for the common multiplier span generated by \(L^j\Phi_i\), \(0\le j<e_i\), for fixed \(\Phi_i\). Thus its dimension costs at most \(\sum_i e_i\) here. Scalar combinations may depend arbitrarily on \(t\). An integral identity modulo \(p^b\) implies one modulo \(p\) when its desired local relation survives reduction. Equations known only on a finite cap, divisions that erase the desired relation modulo \(p\), and new evidence from other places require separate arguments.

## Exact extraction when many parity predictions are available

There is a constructive test on the same algebra. Suppose a multiplier bank is supplied by explicit sparse expansions in the \(X_S\), together with a menu of supports \(T\). For both \(\sigma=\pm1\), test whether \(X_T-\sigma\in(L-t)V\) by solving an \(\mathbb F_p\)-linear system. Multiplication uses \(X_iX_S=X_{S\mathbin{\triangle}\{i\}}\). There are at most \(m+1\) resulting coefficient positions per written monomial, before deduplication. Equating coefficients on their union and the target support suffices. All tests cost polynomially many bit operations in the total written bank and menu sizes, \(m\), and \(\log p\). This procedure also accepts previously certified parity predictions directly.

On an occupied input every passing equation gives \(\prod_{i\in T}\epsilon_i=\sigma\). Write \(\epsilon_i=(-1)^{b_i}\) and reduce all these equations over \(\mathbb F_2\). If the resulting system has nullity \(u\), enumerate its \(2^u\) solutions and check the original split evaluation. Injectivity returns the unique original sign word. In the compact graph, its rotations give all original firsts. Thus at nullity \(O(\log^2 n)\) the full readout is quasipolynomial, including all candidate assignments and failed tests in the written bank when its size and the menu size are quasipolynomial. Independent parity information can supply the required rank. A bank whose combined expansions use fewer than \(2^{\lfloor m/2\rfloor-1}\) monomials certifies no nontrivial parity through (1), since all its multipliers share that support bound.

The degree and fixed-span results concern certificates (1). For example the indicator \(1-(L-t)^{p-1}\) has an arithmetic circuit using \(O(\log p)\) multiplications once \(L\) is evaluated. At an occupied target it is exactly \(2^{-m}\prod_i(1+\epsilon_iX_i)\), with all \(2^m\) squarefree coefficients nonzero. Bounds on a degree truncation or a written multiplier span therefore leave succinct arithmetic circuits, implicit evaluation of coefficient sums, and other word-recovery algorithms open.
