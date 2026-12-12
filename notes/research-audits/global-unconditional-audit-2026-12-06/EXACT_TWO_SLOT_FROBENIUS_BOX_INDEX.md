# The exact two-slot Frobenius box index without Smith execution

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. In two consecutive Frobenius variables, the ordinary first-carry columns already acquire the complete ghost coefficient module. There is no additional two-slot saturation gain. The proof uses an explicit saturated basis and a weighted Pascal matrix, without executing Smith normal form.

## 1. The formal module and its actual-source scope

Let \(A=\mathbb Z_{(3)}\), and write
\[
 \mathcal B_{k_0,k_1}
   =\operatorname{span}_{\mathbb Q}
       \{X^a Z^b:0\le a\le k_0,\ 0\le b\le k_1\},
 \qquad k_0,k_1\in\mathbb Z_{\ge0}.
 \tag{1}
\]
The formal ghost-integrality module is
\[
 \mathcal C^{\rm gh}_{k_0,k_1}
   =\{F\in\mathcal B_{k_0,k_1}:F(U,U^3-3V)\in A[U,V]\}.
 \tag{2}
\]
The same definition and proof work over the semilocal ring
\(R_{(3)}=R\otimes\mathbb Z_{(3)}\), for
\(R=\mathbb Z[\zeta_{2n}]\), with field coefficients in \(K\).

For the actual unrestricted quotient source \(u=x/\tau x\), \(0\ne x\in I\), let \(n\ge8\) be dyadic, \(\sigma(\zeta)=\zeta^3\), and \(\tau(\zeta)=-\zeta\). The fully proved norm-one jet theorem at [NORM_ONE_FROBENIUS_JET_TREES_AND_EXACT_COEFFICIENT_ACQUISITION.md](NORM_ONE_FROBENIUS_JET_TREES_AND_EXACT_COEFFICIENT_ACQUISITION.md), frozen analytical source SHA256 cae537334bac1b37e2ddae1a5e15015f1aa082f0fe6f0e5b90611d0f9c586c64, identifies (2), after extension to \(R_{(3)}\), with the complete coefficient module integral on all tuples \((u,\sigma u)\), provided
\[
                    k_0+3k_1< Q:=3^{n/4}.
 \tag{3}
\]
Indeed the ghost substitution has total degree at most \(k_0+3k_1\). The local norm-one jet tree has \(Q+1\) roots and \(Q\) children, so the minimum-coefficient-valuation argument applies exactly as in that source. Its actual fractional-ideal CRT proves that all unrestricted quotients are dense at both primes above three. No factorization or global generator of \(I\) is required.

Without (3), the formal result below still holds, but the equality with the actual norm-one coefficient module is not asserted. A fixed prescribed norm or original cap can have extra relations; the present module is only a valid arithmetic submodule for such a restricted target.

## 2. Weighted-degree blocks

Give \(X\) weight one and \(Z\) weight three. At weight \(w\), the allowed monomials are
\[
            X^{w-3b}Z^b,\qquad B_w\le b\le C_w,
 \tag{4}
\]
where
\[
 B_w=\max\!\left(0,\left\lceil\frac{w-k_0}{3}\right\rceil\right),
 \qquad
 C_w=\min\!\left(k_1,\left\lfloor\frac w3\right\rfloor\right).
 \tag{5}
\]
Empty intervals are omitted, and put \(m_w=C_w-B_w+1\) otherwise. The weights range from zero to \(k_0+3k_1\).

The ghost substitution preserves this grading if \(U\) has weight one and \(V\) weight three. Distinct weights use disjoint coefficient rows \(U^{w-3l}V^l\). Consequently integrality and its coefficient index split as direct sums over the nonempty blocks.

## 3. An explicit saturated basis in each block

Abbreviate \(B=B_w\), \(C=C_w\), and \(m=m_w\). For \(0\le j<m\), define
\[
 G_{w,j}
   =X^{w-3(B+j)}Z^B
          \left(\frac{Z-X^3}{3}\right)^j.
 \tag{6}
\]
The outside exponent is nonnegative because \(B+j\le C\le\lfloor w/3\rfloor\). Expanding (6) gives only raw monomials with \(Z\)-exponents \(B,\ldots,B+j\). Their \(X\)-exponents lie between zero and \(w-3B\le k_0\), and their \(Z\)-exponents are at most \(C\le k_1\). Thus every \(G_{w,j}\) lies in the actual original rectangle.

Relative to the increasing raw basis \(X^{w-3(B+l)}Z^{B+l}\), \(0\le l<m\), its coefficient matrix is triangular with diagonal \(3^{-j}\). After multiplying column \(j\) by \(3^j\), it is integer triangular with diagonal one. Its span therefore contains the raw monomial lattice, with index
\[
                              3^{m(m-1)/2}.
 \tag{7}
\]

After ghost substitution,
\[
 G_{w,j}(U,U^3-3V)
    =(-1)^j U^{w-3(B+j)}(U^3-3V)^B V^j.
 \tag{8}
\]
This polynomial is integral. Its least \(V\)-degree is \(j\); the coefficient of \(U^{w-3j}V^j\) is \((-1)^j\). The coefficient rows with \(V\)-degrees \(0,\ldots,m-1\) therefore form a triangular matrix with unit diagonal.

Every rational polynomial in the block has a unique expansion \(\sum_j t_jG_{w,j}\). If its ghost coefficients are integral, the selected rows in (8) determine all \(t_j\) integrally by triangular inversion. Conversely integral \(t_j\) plainly give integral ghost coefficients. Hence (6) is a basis of the COMPLETE ghost-integrality module in that block, not merely a family of valid columns.

All statements remain valid over \(R_{(3)}\): the diagonal entries in (8) are actual units, and the triangular inverse is integral.

## 4. The Smith invariants without computing Smith form

For completeness, the raw ghost block has coefficient matrix
\[
          A_{l,j}=(-3)^l\binom{B+j}{l},
 \qquad 0\le j<m,\quad 0\le l\le C.
 \tag{9}
\]
Consecutive column differences are an integer unimodular change. Its \(j\)-th new column has entries
\[
          (-3)^l\binom B{l-j},
 \tag{10}
\]
where a negative lower binomial index gives zero. Thus this column is divisible by \(3^j\), and division by \(3^j\) leaves a matrix whose first \(m\) rows are integer triangular with diagonal \((-1)^j\). Integer row elimination reduces that matrix to an identity block and zero remaining rows.

It follows directly that the Smith invariants of this weight block are
\[
                           1,3,\ldots,3^{m-1}.
 \tag{11}
\]
Equivalently, every maximal minor in (9) is divisible by \(3^{m(m-1)/2}\), while its first \(m\) rows have determinant exactly that power up to sign: consecutive-binomial columns have determinant one. No Smith execution, modular enumeration or numerical experiment is used in either proof.

## 5. Equality with the chronological first-carry basis

The ordinary first-carry column at raw index \((a,b)\) is
\[
 H_{a,b}=X^{a-3h}Z^b
                 \left(\frac{X^3-Z}{3}\right)^h,
 \qquad
 h=\min\!\left(\left\lfloor\frac a3\right\rfloor,k_1-b\right).
 \tag{12}
\]
It is in the rectangle and has integral ghost image. Its leading raw monomial is \(X^aZ^b/3^h\), with all other monomials lower in the usual \(X\)-first order. For \(k_0=k_1\), these are exactly the chronological grade-ten columns when the window has only two sites: no skipped step or higher continuation is available. For a rectangle, (12) is the same ordinary first-carry rule with its actual second-coordinate headroom.

For fixed weight \(w=a+3b\), formula (5) gives
\[
                         h=C_w-b.
 \tag{13}
\]
Summing over the allowed \(b\) gives \(\sum h=\binom{m_w}{2}\). The first-carry span lies in the complete module of Section 3 and has the same index over the raw monomial lattice. The finite quotient orders agree, so the two modules are equal. This equality uses actual containment and equal index, not a comparison of unrelated triangular bases.

The exact total exponent is therefore
\[
 E_{k_0,k_1}
    =\sum_{w:m_w>0}\binom{m_w}{2}
    =\sum_{a=0}^{k_0}\sum_{b=0}^{k_1}
             \min\!\left(\left\lfloor\frac a3\right\rfloor,k_1-b\right).
 \tag{14}
\]
Across both places above three, its ordinary coefficient index is \(3^{nE_{k_0,k_1}}\).

For the square box \(k_0=k_1=k\), denote this exponent by \(E_{2,k}\) in the slot-count notation of the ghost theorem, and write \(t_a=\lfloor a/3\rfloor\). Summing the inner arithmetic progression yields
\[
 E_{2,k}
   =\sum_{a=0}^k
       \left((k+1)t_a-\frac{t_a(t_a+1)}2\right).
 \tag{15}
\]
This formula is exact for every \(k\), including small \(k\). Since \(t_a=a/3+O(1)\), elementary sums of \(a\) and \(a^2\) give
\[
 E_{2,k}=\frac4{27}k^3+O(k^2),\qquad
 \frac{E_{2,k}}{(k+1)^2k}\longrightarrow\frac4{27},
 \qquad
 \frac{E_{2,k}}{2(k+1)^2k}\longrightarrow\frac2{27}.
 \tag{16}
\]
Thus complete two-slot saturation has exactly the already proved first-carry asymptotic mass. This is a completeness statement for this rectangle, not a restriction on longer windows, other supports or metrics.

## 6. Acquisition and original-word cost

The basis (6), or equivalently the complete basis (12), is explicit. The number of written columns is \((k_0+1)(k_1+1)\); the coefficients of their numerators and the powers of three have polynomial bit length in \(k_0+k_1+1\). Acquiring the basis and its exact index has deterministic polynomial cost in these written parameters. Applying the semilocal construction to the actual coefficient ideals and gluing by HNF has polynomial cost in the field degree, the expanded module dimensions and the original ideal/metric height.

In the prescribed-norm source, the coordinate ideals are units at three. The local construction is therefore made in the raw chart and glued while retaining all distinct coefficient ideals outside three. No global change of variables is applied to mix those outside-prime ideals.

At fixed \(k\), the original consecutive-window reader, finite-field normalization, degree-one quotient recovery, saturated original intersection and height reset have their established fixed original-height exponent. The norm-one guard is \(4k<3^{n/4}\); its exceptional degrees are bounded at fixed \(k\) and use the inherited terminal procedure. A determinant pass is still required for original-word recovery. The present result gives no stronger two-slot cutoff and does not turn a source-wide coefficient module into the finite module of a prescribed shell.

The operative chronological source is [A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md](../dyadic-single-row/A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md), SHA256 c724a7584efa3760b027c2f7bba9a0097e38735fdbff51e834eb680b9a281a6d. The two-slot calculation was independently obtained in analytical review and in the norm-one jet development. The explicit saturated basis and weighted-binomial proof are elementary triangular interpolation arguments; no novelty for those general methods is claimed.

The previously frozen general-window ghost theorem and shared-landing gain remain unchanged. No mathematical program, experiment, test/build or repository/Git mutation was performed.
