# Recovering the physical first shell from scalar integrality tests

Let \(L\) be a nonzero lattice with a written integral basis and positive rational Gram, \(D=\operatorname{rank}_{\mathbb Z}L\), and \(S=\operatorname{Min}(L)/\{\pm1\}\) its \(M\) antipodal pairs of shortest vectors. Coordinates below are integers in that basis. Consider the following one-bit question on the **unchanged source** for a written integer polynomial \(P\) and a written exponent \(a\):
\[
                    2^a\mid P(x)\quad\text{for every physical shortest word }x?
                    \tag{1}
\]
There is a deterministic, output-sensitive search reduction reconstructing **all** the shortest words from (1). Its polynomials have degree \(O(\log(2DM))\), independent of coefficient height. It uses \(\operatorname{poly}(D,M,\beta)\) queries and further bit work with the explicitly factored polynomials below, where \(\beta\) is the original input length. Writing the queries as dense coefficient lists costs \(D^{O(\log(2DM))}\operatorname{poly}(M,\beta)\) for \(D\ge2\). Thus a polynomial number of first pairs gives a strict quasipolynomial reduction, including on unary canonical ideals. With the circuit interface the reduction itself stays strict quasipolynomial also for \(M\le 2^{O(\log^2(2D))}\). A denominator \(2^a\) is presented by its actual binary digits; the exponents needed are polynomial in these same parameters.

Earlier flat-moment algorithms reconstructed finite Boolean supports and shortest rays from numerical moments, including one independent rotation orbit from second and fourth moments. Here each reply is just an integrality verdict, with no numerical moment or evaluation span. Combining binary injectivity on the first shell with successive divisibility tests recovers the necessary multiplication matrix at arbitrary precision without raising the raw degree. [Boolean support from moments](../../AFFINE_EXCEPTION_JOIN.md) · [Earlier first-orbit reconstruction](../../ROOT_ORBIT_MOMENT_READOUT.md) · [Multiplication matrices from physical moments](../../CENTERED_DUAL_SHELL_RECOVERY.md)

## The projective Hilbert rank

Distinct pairs in \(S\) have distinct **nonzero** labels modulo \(2L\). Every shortest word is primitive. If \(x,y\) are distinct up to sign with the same parity, \((x+y)/2,(x-y)/2\) are both nonzero lattice words and their squared grades sum to the first grade, which is impossible. This is the first-shell hypothesis used below.

For each \(j\) let \(H(j)\) be the rank over \(\mathbb Q\) of evaluations of the homogeneous degree-\(j\) monomials at one representative from each pair. Representative signs do not affect this rank. Then
\[
              H(j)=M \quad\text{for all }j\ge \lfloor\log_2(M+1)\rfloor.
\]
To see this, add the origin to the distinct binary labels. A degree-compatible standard-monomial basis of its affine coordinate algebra over \(\mathbb F_2\) is a downward closed set of \(M+1\) squarefree monomials: the ideal contains \(X_i^2-X_i\), and evaluation onto all functions on those points is surjective. A monomial of degree \(j\) requires its \(2^j\) divisors. For each nonzero label its indicator on this set has a representative of degree at most \(\lfloor\log_2(M+1)\rfloor\) with zero constant. Raise each nonconstant monomial to a common total degree by repeating one of its own variables. Its values on binary points are unchanged. The resulting integral coefficient polynomials give an identity evaluation matrix modulo two, proving the rational rank claim.

Two other bounds can be smaller. If the pairs are the union of \(k\) projective bases in a rational space of dimension \(D\), then \(H(2k-1)=M\). For a point of one basis, select the linear coordinate vanishing on its basis-mates. In each other basis containing that same point, again use its dual-coordinate separator. In a basis omitting the point it has at least two nonzero coordinates; their product vanishes on that basis and is nonzero at the point. The product of the \(k\) separators has degree at most \(2k-1\) and isolates the point. A linear factor nonzero there can raise the product to the stated common degree. In a unary dyadic cyclotomic lattice each signed-root orbit is such a basis by irreducibility of \(X^n+1\). If instead the Gram is integral and the first grade is \(c\), take any shortest word \(y\). Every other projective first \(x\) has \(\lvert\langle x,y\rangle\rvert\le c/2\), since \(x\pm y\ne0\) have grade at least \(c\). Hence the homogeneous polynomial
\[
   \langle X,y\rangle\prod_{j=1}^{\lfloor c/2\rfloor}
          \left(\langle X,y\rangle^2-j^2q(X)/c\right)
\]
isolates the projective point of \(y\). This proves \(H(2\lfloor c/2\rfloor+1)=M\) in all ranks. In both cases full rank persists at larger degrees by multiplying by a rational linear form nonzero on the finite set.

If the **actual rational evaluation kernels** are supplied in consecutive homogeneous degrees, stable rank \(H(j)=H(j+1)\) is a certificate of full rank. Pick a linear form \(\ell\) nonzero at every representative, then dehomogenize at \(\ell=1\). The resulting evaluation spaces are nested; equality makes the smaller space closed under every coordinate multiplier. It contains the constants and the dehomogenized coordinates separate the points, so it is all functions on the finite set. The two kernels then give the multiplication matrices by \(X_i/\ell\), whose joint eigenvalues recover the projective points. Use the primitive generators of their lattice intersections to recover their firsts. One suitable \(\ell\) is the explicit signed radix below, so this test need not know a point in advance. The degree bounds here concern the rational span. The next procedure only has access to (1).

## Finding every binary label

For increasing \(s\ge1\), work in \(\mathbb F_{2^s}\) with a written binary basis. The indeterminate \(t\) indexes linear hashes on the binary labels,
\[
                        h_t(x)=\sum_{i=0}^{D-1}(x_i\bmod2)t^i.
\]
Once \(2^s>(D-1)\binom M2\), some field element is injective on the \(M\) labels. Each nonzero difference polynomial has at most \(D-1\) roots. The field can be constructed deterministically by scanning monic polynomials and testing irreducibility, in time polynomial in its numerical size. Try all seeds \(t\) and buckets \(u\). Let \(h_{t,j,i}\in\{0,1\}\) be the \(j\)-th bit of \(t^i\), and \(u_j\) the \(j\)-th bit of \(u\). The integer polynomial
\[
                  B_u(X)=\prod_{j=1}^s
                      \left(1+u_j+\sum_i h_{t,j,i}X_i^2\right)
\]
is exactly sign-invariant and is odd precisely on that bucket. A test (1) with \(a=1\) detects an empty bucket. For each occupied bucket, the polynomials \(B_u X_i\) and \(B_u(X_i+1)\) separately detect the presence of either bit at coordinate \(i\). If any occupied bucket contains both values of a coordinate, discard this seed. Otherwise every occupied bucket determines one unique label. Upon success retain its polynomials as \(B_1,\ldots,B_M\), indexed by the resulting labels. The cyclic marking, if present, has not changed. The terminal field size and all earlier scans cost only \(\operatorname{poly}(D,M)\).

Choose any representatives \(w_1,\ldots,w_M\) in this label order. Their integer evaluation matrix \(V_{ij}=B_j(w_i)\) satisfies \(V\equiv1_M\bmod2\), with \(1_M\) the identity. It is invertible over \(\mathbb Z_2\), independently of how large the actual evaluations are.

## Lifting a single multiplication matrix one bit at a time

Compute an integer \(H\ge1\) bounding all coordinates in absolute value at the first shell. For example use \(U=\min_iG_{ii}\) as an incumbent and \(x_i^2\le U(G^{-1})_{ii}\). Exact rational arithmetic gives \(H\) with polynomial bit length. Put \(A=2H+1\),
\[
         L_0(X)=\sum_{i=0}^{D-1} A^iX_i,\qquad T(X)=L_0(X)^2 .
\]
The signed radix is injective in the coordinate box, and its nonzero squares distinguish the antipodal pairs.

For each \(j\) let \(Q_j=T B_j\). Seek its evaluation coordinates in the basis of columns of \(V\). Start with all integer coefficients \(c_{ij}=0\). At stage \(a\) the polynomial
\[
                  R_j=Q_j-\sum_i c_{ij}B_i
\]
is divisible by \(2^a\) on every first word. This holds initially at \(a=0\). Test (1) on \(B_i R_j\) at exponent \(a+1\), using the same uncorrected \(R_j\) for every \(i\). At every other label \(B_i\) is even, so the test fails exactly when \(R_j(w_i)/2^a\) is odd. Add \(2^a\) to \(c_{ij}\) on every failed row. This corrects all next bits simultaneously by \(V\equiv1_M\bmod2\). Iteration computes the matrix \(C=(c_{ij})\) modulo \(2^P\), with
\[
              VC\equiv \operatorname{diag}(T(w_i))\,V\bmod 2^P .
\]
All tested polynomials have degree at most \(4s+2\). The precision is in their ordinary integer coefficients and the queried exponent, irrespective of the original basis conditioning.

Use \(T_{\max}=(H\sum_{i<D}A^i)^2\) and choose \(2^P>2(1+T_{\max})^M\). Similarity over the residue ring gives the characteristic polynomial \(\prod_i(Z-T(w_i))\bmod2^P\); use division-free modular determinant arithmetic or compute an integer characteristic polynomial and reduce. All coefficients of the true polynomial have absolute value at most \((1+T_{\max})^M\), so signed lifting recovers it exactly. Factor over \(\mathbb Q\), take the positive integer square root of each \(T(w_i)\), and decode its balanced base-\(A\) digits. This returns one physical word from every pair. Restore negatives and check the words in the written Gram. The \(M^2 P\) divisibility queries in this stage have polynomial input bit length in \(D,M,\beta\), as does rational polynomial factorization and all preceding preprocessing. The method needs only a specified first-shell oracle. If instead (1) is indexed by a named integer grade, the constant \(1\) tested at exponent one decides emptiness at that grade; scanning the known \(1,\ldots,D\) range suffices on integral unimodular sources.

## A shorter digitwise lift for the actual coordinates

The independent reviewer supplied a second reader after the matrix replay. It uses the same sign-invariant hash polynomials, \(O(MD\log(2H))\) further verdicts and exponents \(O(\log(2H))\). Fix \(F_j=B_j^2\) and \(V'_{ij}=F_j(w_i)\). The binary labels provide all coordinate squares of every \(w_i\) modulo two. Suppose these squares are known modulo \(2^a\) for \(a\ge1\). Each \(B_j\) is an explicit integer polynomial in the squares, so it is known at each point modulo \(2^a\). Its square is consequently known modulo \(2^{a+1}\). Thus all of \(V'\bmod2^{a+1}\) is known, and its reduction modulo two is the identity.

For each coordinate \(k\) take \(Q=X_k^2\) and choose integral \(c_j\) such that \(V'c\) agrees with the already known values of \(Q\bmod 2^a\). Test each \(B_i(Q-\sum_j c_jF_j)\) at exponent \(a+1\). The test fails exactly when \(Q(w_i)-(V'c)_i\) has next bit one. Since \(V'c\) is known modulo \(2^{a+1}\), this recovers the actual next bit of \(Q(w_i)\). Once the modulus exceeds \(H^2\), the coordinate magnitudes on all pairs and the integer matrix \(V'\) are known exactly.

The polynomial \(G_i=\sum_j\operatorname{adj}(V')_{ji}F_j\) vanishes at every other pair and takes the odd integer value \(\det V'\) on pair \(i\). Choose a coordinate \(t\) nonzero there and orient \(w_i\) by \((w_i)_t>0\). For every other nonzero coordinate \(k\), test
\[
          G_i\bigl(X_tX_k-| (w_i)_t(w_i)_k |\bigr)
\]
at exponent \(b\) with \(2^b>2H^2\). The test passes exactly for a positive relative sign: at the selected pair the alternative value is an odd factor times a nonzero integer of magnitude \(\le2H^2\). This reconstructs each \(w_i\) without factoring. All queried degrees are at most \(6s+2\); the adjugate and the products retain polynomial bit height in \(D,M,\beta\).

## What all affine-linear tests can see on one unary source

Take \(I\) a fractional ideal of \(R=\mathbb Z[\zeta_{2n}]\) with any shift-invariant metric, \(n\ge2\) dyadic, and \(\pi=1-\zeta_{2n}\). Let \(J_1=\sum_{w\in\operatorname{Min}(I)}Rw\) be the integral span of the first words as an ideal inside \(I\). The additive difference lattice \(T=\sum_{x,y\in\operatorname{Min}(I)}\mathbb Z(x-y)\) is stable under \(R\) because rotations permute the shell. For each first \(w\), \(w-\zeta w=\pi w\) is such a difference. Hence
\[
                        \pi J_1\subseteq T\subseteq J_1 .
\]
There are just two possibilities since \(J_1/\pi J_1=\mathbb F_2\) as an additive group. At least one first has nonzero image there. If every first has nonzero image then \(T=\pi J_1\) and the integral affine hull is \(J_1\setminus\pi J_1\), the single other coset. If some first has zero image then a cross difference has nonzero image, giving \(T=J_1\) and affine hull \(J_1\). Every rational affine-linear integer-valuedness test on the firsts is exactly a test on this hull. In particular there is no independent odd-prime affine offset. Neither \(J_1\) nor its spanning words are assumed source-computable.

At two let \(v=\min_w v_I(w)\). Then \((J_1)_2=\pi^vI_2\), and the two answers for the local hull are \(\pi^v I_2\) if some first has larger content, and its sole nonzero coset modulo \(\pi^{v+1}I_2\) otherwise. The known bound is \(v<\max(1,n/4)\). Thus **all** affine-linear tests of 2-adic integrality, at every binary precision, depend on just this integer and one additional bit. The earlier same-source rotation-span result gives the layer threshold for homogeneous odd-parity searches. [Sharp cost of a single ordinary parity](ROTATION_SPAN_AND_THE_COST_OF_ONE_ORDINARY_PARITY_TEST.md)

For canonical unitary charts \(I_2=R_2\), so multiplication by an actual norm-one scalar preserves the two data and the two possible ambient dyadic cosets. Entire physical shells in the fixed coefficient chart can nevertheless move. For instance the degree-256 model below has a known unitary transport with different first-word coefficient parities. To compare ordinary binary-divisibility tests in those two cubic presentations, first multiply the coordinates by a common **odd** integer clearing both ideals' denominators. Every written integral affine numerator in these coordinates then has no remaining odd integrality condition, and the common scaling is a dyadic unit. The linear-test verdicts coincide on the two physical first sets. This statement concerns a fixed source and a fixed chart comparison. Adding a cubic sponsor or changing the metric between queries can reveal a first-grade comparison with a single affine reading. [Exact changed parity support under transport](PHYSICAL_PARITY_FROM_TWO_INTEGRAL_NEIGHBOR_THETA_SERIES.md)

## What the local module contributes

On an integral unimodular lattice in the range of the local theorem, an affirmative all-local test at the true grade implies an affirmative answer to (1). Its negative response alone gives no physical verdict. Equivalently, after computing that local module from the source, a tester deciding whether a candidate outside it is nonetheless integral on the physical shell supplies exactly the remaining calls of this reduction. This comparison applies to the same written polynomial modulo \(q-c\); no global representation was needed to construct the local baseline. The theorem here prices the reduction and its precision, not a general implementation of the class-sensitive tester. [Local module and all-degree polynomial lifts](INTEGER_VALUED_POLYNOMIAL_LIFTS_FROM_A_QUADRATIC_SHELL.md)

For a concrete canonical family, the degree-256 ideal \(P/\bar P\) at \(p=67073\) has first grade three and one signed-root orbit. Its orthogonal \(e\)-fold field extensions have exactly \(256e\) projective firsts, all on single packets, since two nonzero packets already cost at least six. The same orbit, Hilbert, and lifting statements apply in arbitrary integral bases, uniformly in \(e\). The firsts on this family can also be obtained by the known packet solver, which provides actual physical tests and verifies this example independently. [Degree-256 firsts and their extensions](CANONICAL_SHORTER_ARMS_IN_THE_CORRECT_BINARY_CLASS.md)

## Finite check on an oblique basis

Take \(D_4\) with basis \(e_1-e_2,e_2-e_3,e_3-e_4,e_3+e_4\). Its 24 roots give 12 opposite pairs. For the replay, (1) was answered by exact enumeration of the roots. In the binary basis written least-significant-bit first, the 12 measured labels were \(1,2,3,4,6,7,8,10,11,13,14,15\). Over \(\mathbb F_2[t]/(t^6+t+1)\) the seed \(t\) separated them. The true basis coordinates have magnitude at most two. With signed radix five, the largest attained squared score was 25,921. The safe bound \((2(1+5+25+125))^2=97,344\) allowed precision \(P=205\). Every one of the \(12^2\cdot205=29,520\) entry verdicts was implemented by the stated divisibility law on all points. The lifted characteristic polynomial agreed in every coefficient with the separately computed product over the 12 actual squared scores.
