# A uniform kernel bound for small numerical conjugate labels

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. The argument below was developed jointly during the audit. It treats arbitrary coefficients in the full dyadic local field. The formal skew-series module is used only in the proof: the resulting original affine fiber is acquired by ordinary exact rational linear algebra.

## 1. The statement

Let \(n\ge4\) be a power of two,
\[
 K_2=\mathbb Q_2(\zeta_{2n}),\qquad
 O=\mathbb Z_2[\zeta_{2n}],\qquad \pi=1-\zeta_{2n}.
\]
Normalize \(v_\pi(\pi)=1\), so \(v_\pi(2)=n\). Let
\[
 L(x)=\sum_{a\in A}c_a\sigma_a(x),\qquad
 \sigma_a(\zeta)=\zeta^a,\quad
 A\subseteq\{1,3,\ldots,D\},\quad c_a\in K_2.
 \tag{1}
\]
Combine identical automorphisms and cancel zero coefficients. Assume at least one term remains, and replace \(D\) by the largest remaining positive label if necessary; this can only strengthen the proposed bound. Thus \(D\) may be assumed odd. Then
\[
                  \dim_{\mathbb Q_2}\ker L<2D.
 \tag{2}
\]
The usual bound by \(n\) is also available. In particular, every \(\mathbb Q_2\)-subspace of dimension at least \(2D\) has linearly independent restrictions of these distinct automorphisms over \(K_2\).

For global coefficients \(c_a\in K=\mathbb Q(\zeta_{2n})\), the ordinary rational matrix has the same rank over \(\mathbb Q\) and \(\mathbb Q_2\). Thus (2) also bounds its global rational kernel. There is no coefficient-subfield hypothesis.

If \(n<2D\), (2) is immediate. Since \(n\) is a power of two and the largest active label can be taken odd, the equality \(n=2D\) can occur only at \(D=1,n=2\), outside the stated range. Alternatively one may retain the weak bound \(\dim\ker L\le\min(n,2D)\) in all conventions for \(D\). Hence the substantive case is
\[
                              2D<n.
 \tag{3}
\]

A zero operator is separate: \(L(x)=d\) has no solutions if \(d\ne0\), and yields no kernel reduction when \(d=0\).

## 2. A contracting skew-series action

Put
\[
             \sigma=\sigma_5,\qquad \delta=\sigma-1,\qquad
             E=K_2^{\langle\sigma\rangle}=\mathbb Q_2(i).
 \tag{4}
\]
Here \(\sigma\) has order \(n/2\). The elementary cyclotomic valuation gives
\[
                   v_\pi(\sigma(\pi)-\pi)=4.
\]
Indeed \(\sigma(\pi)-\pi=\zeta-\zeta^5\), whose valuation is that of \(1-\zeta^4\).

Every element of \(K_2\) has a unique expression
\(\sum_{j=0}^{n-1}u_j\pi^j\), \(u_j\in\mathbb Q_2\). The valuations of its nonzero terms are distinct modulo \(n\), so the smallest is the valuation of the sum. Since \(\sigma\) fixes every \(u_j\), the binomial identity gives
\[
              v_\pi(\delta z)\ge v_\pi(z)+3
                    \quad(z\in K_2),
 \tag{5}
\]
with \(v_\pi(0)=+\infty\). This includes the constant term, whose difference is zero.

Let
\[
                 S=O[[T;\sigma,\delta]],\qquad
                 Tc=\sigma(c)T+\delta(c).
 \tag{6}
\]
Its elements are bounded formal series \(\sum_{j\ge0}a_jT^j\), \(a_j\in O\). This is the usual skew-series ring; the hypotheses for its multiplication are \(\sigma(\pi O)=\pi O\), \(\delta(O)\subseteq\pi O\), and \(\delta(\pi O)\subseteq\pi^2O\), all stronger here by (5). For an explicit coefficient check, \(\sigma\) and \(\delta\) commute and
\[
 T^j c=\sum_{k=0}^j {j\choose k}
                 \sigma^k\delta^{j-k}(c)T^k.
 \tag{7}
\]
For any fixed output degree the infinite multiplication sums converge \(\pi\)-adically, because the excess input degree contributes corresponding powers of \(\delta\). This also gives continuity for the uniform coefficient valuation
\[
             v_S\!\left(\sum a_jT^j\right)=\inf_jv_\pi(a_j).
\]
The ring is complete for that valuation: a uniformly \(\pi\)-adic Cauchy sequence has coefficientwise limits with the same uniform bounds. Reduction is
\[
                              S/\pi S=\mathbb F_2[[T]].
 \tag{8}
\]
The ideal \(\pi S\) is two-sided. These elementary properties are also within the setup of Venjakob, *A noncommutative Weierstrass preparation theorem*, arXiv:math/0204358v1, Section 2. No matrix preparation theorem or noncommutative determinant is used below.

There is an actual operator action on \(K_2\):
\[
        \left(\sum a_jT^j\right)x
                         =\sum a_j\delta^j(x).
 \tag{9}
\]
It converges by (5), is continuous in the uniform coefficient topology, and respects multiplication by (7). Moreover
\[
       1+T\ \text{is a unit in }S,\qquad
       (1+T)^{-1}=\sum_{j\ge0}(-T)^j,
 \tag{10}
\]
and \((1+T)c=\sigma(c)(1+T)\).

## 3. Small labels give a nonzero low-order reduction

Let \(\iota=\sigma_{-1}\). For each active positive odd \(a\), choose \(\epsilon_a\in\{0,1\}\) so that
\(\widetilde a=(-1)^{\epsilon_a}a\in1+4\mathbb Z_2\). There is a unique \(b_a\in\mathbb Z_2\) with
\[
                   5^{b_a}=\widetilde a,\qquad
                   \sigma_a=\sigma^{b_a}\iota^{\epsilon_a}.
 \tag{11}
\]
The first assertion follows by compatible lifting of the cyclic groups generated by \(5\) modulo \(2^r\). The exponent in the second is read modulo \(n/2\).

For \(b\in\mathbb Z_2\), put
\[
                         B_b(T)=\sum_{j\ge0}{b\choose j}T^j.
\]
All coefficients are in \(\mathbb Z_2\). Its operator value is \(\sigma^b\): approximate \(b\) by ordinary nonnegative integers, use the binomial theorem, and pass to the limit using (5). Consequently (1) is represented by
\[
 L=L_0(T)+L_1(T)\iota,\qquad
 L_\epsilon(T)=\sum_{\epsilon_a=\epsilon}c_aB_{b_a}(T).
 \tag{12}
\]

Multiplying (1) on the left by a power of \(\pi\) does not change its kernel. Normalize so every \(c_a\) is integral and at least one is a unit, and use these normalized coefficients in (12) from now on. Hence the reductions \(\bar c_a\in\mathbb F_2\) are not all zero.

Let \(J\) be the least power of two strictly larger than \(D/2\). Then
\(J\le D\), and under (3) it divides \(n/2\). The signed integers \(\widetilde a\) are distinct and any two differ in absolute value by at most \(2D<4J\). Since
\[
                   5^b\equiv5^{b'}\pmod{4J}
                     \ \Longleftrightarrow\ b\equiv b'\pmod J,
\]
the residues \(b_a\bmod J\) are distinct.

For \(0\le j<J\), the parity of \({b\choose j}\) depends only on \(b\bmod J\). The full matrix \(({r\choose j})_{0\le r,j<J}\) is triangular with diagonal one over \(\mathbb F_2\). Its distinct rows are independent. It follows that
\[
 f(T):=\overline{L_0}(T)+\overline{L_1}(T)
       =\sum_a\bar c_a(1+T)^{b_a}
       \quad\text{is nonzero modulo }T^J.
\]
In particular its order satisfies
\[
                                d=\operatorname{ord}_T f<J.
 \tag{13}
\]
This step uses arbitrary normalized \(c_a\): no rational or small-field coefficient restriction survives in the reduction.

## 4. A two-row quotient of finite ordinary coefficient rank

The involution \(\iota\) commutes with \(\sigma\) and \(\delta\), and therefore acts on \(S\) by conjugating coefficients and fixing \(T\). Form the matrix
\[
 F=
 \begin{pmatrix}
 L_0&L_1\\
 \iota(L_1)&\iota(L_0)
 \end{pmatrix}.
 \tag{14}
\]
All its entries are in \(S\). Since the residue field is \(\mathbb F_2\), conjugation acts trivially on it. Thus the COMMUTATIVE reduced matrix satisfies
\[
                    \det\bar F=f(T)^2,\qquad
                    \operatorname{ord}_T\det\bar F=2d.
 \tag{15}
\]
This determinant is taken only in \(\mathbb F_2[[T]]\).

Regard \(S^2\) as row vectors, a left \(S\)-module, and let
\[
                  M=S^2/(S^2F).
 \tag{16}
\]
Right multiplication by \(F\) is a left-module map. Its reduction is injective over \(\mathbb F_2[[T]]\), by (15). Therefore
\[
                          v_S(qF)=v_S(q)\quad(q\in S^2).
 \tag{17}
\]
Indeed, divide a nonzero row \(q\) on the left by its largest common power of \(\pi\), then use injectivity of the nonzero reduced row. It follows that the image \(S^2F\) is closed in the uniform \(\pi\)-adic topology. Also \(\pi y=qF\) implies \(q=\pi q_1\), then \(y=q_1F\); hence \(M\) is \(\pi\)-torsionfree.

The commutative DVR Smith theorem over \(\mathbb F_2[[T]]\) says that
\[
                 \dim_{\mathbb F_2}(M/\pi M)=2d.
 \tag{18}
\]
Here the elementary-divisor lengths sum to the determinant order in (15).

For clarity, finite generation over \(O\) follows by an explicit complete lifting, rather than an unverified quotient-topology assertion. Choose \(2d\) rows \(e_i\in S^2\) lifting a basis in (18). For any \(z_0\in S^2\), reduction gives
\[
 z_0=\sum_i a_{0i}e_i+q_0F+\pi z_1,
\]
where \(a_{0i}\in\{0,1\}\) and \(q_0,z_1\in S^2\). Repeat on \(z_1,z_2,\ldots\). All rows remain integral. The sums
\(\sum_{t\ge0}\pi^tq_t\) converge uniformly in \(S^2\), and the scalar sums
\(\sum_t\pi^ta_{ti}\) converge in \(O\). The remainder \(\pi^tz_t\) tends to zero. Hence every class is an \(O\)-linear combination of the \(e_i\). Since \(M\) is torsionfree over the DVR \(O\), it is free, and (18) gives
\[
                          \operatorname{rank}_O M=2d.
 \tag{19}
\]
Only the rank bound is needed below.

## 5. Horizontal solutions and conjugation descent

Localize coefficients to obtain
\(V=K_2\otimes_O M\), of dimension \(2d\) over \(K_2\). The action of \(1+T\) is an invertible \(\sigma\)-semilinear operator \(\Phi\), by (10).

For any finite-dimensional such difference module, the space of \(K_2\)-linear maps
\(\varphi:V\to K_2\) satisfying
\[
                         \varphi(\Phi v)=\sigma(\varphi(v))
 \tag{20}
\]
has dimension at most \(\dim_{K_2}V\) over \(E=\operatorname{Fix}\sigma\).
Here is the elementary proof. If \(E\)-independent compatible maps had a nontrivial \(K_2\)-linear relation, choose one with the least number of terms and normalize its first coefficient to one. Apply \(\sigma\) and use \(\Phi^{-1}\). Subtracting gives a shorter relation unless every coefficient is fixed by \(\sigma\); in that case the original relation was already over \(E\), also impossible.

Let \(\mathcal S\subseteq K_2^2\) be the solution space of \(F(x,y)^t=0\), with entries evaluated as in (9). A solution defines a left-\(S\)-linear map \(M\to K_2\) by sending the two standard generators to \(x,y\). This extends after localization and satisfies (20). The map from solutions is injective, so
\[
                              \dim_E\mathcal S\le2d.
 \tag{21}
\]
This verifies the left-row-module/right-matrix orientation directly.

The space \(\mathcal S\) is stable under
\[
                          J_0(x,y)=(\iota y,\iota x).
\]
This is a semilinear involution for the nontrivial automorphism of
\(E=\mathbb Q_2(i)\). Its fixed points are exactly
\((x,\iota x)\) with \(L(x)=0\). Every vector \(v\in\mathcal S\) decomposes as
\[
        v=(v+J_0v)/2+i\,\bigl((v-J_0v)/(2i)\bigr),
\]
with both displayed components fixed by \(J_0\). Independence follows by applying \(J_0\) to any relation. Therefore
\[
             \dim_{\mathbb Q_2}\ker L
                 =\dim_E\mathcal S\le2d<2J\le2D.
 \tag{22}
\]
This proves (2). The argument also covers \(d=0\): the quotient and solution space are zero.

## 6. Exact acquisition and original affine fibers

For a globally written nonzero row (1), form its ordinary rational \(n\times n\) matrix by exact multiplication and automorphism matrices. Rational Gaussian elimination finds its actual kernel and decides \(L(x)=b\), with polynomial bit height and fixed polynomial exponent. No \(\pi\)-adic series, matrix preparation, or infinite coefficient is calculated by this algorithm.

Intersect any resulting affine solution space with the ACTUAL original source by rational equations and HNF/SNF. A nonempty attained fiber has ordinary rank
\[
                           k\le\min(n,2D-1).
 \tag{23}
\]
Retain the exact original positive quadratic objective. The existing ordinary rank-\(k\) CVP/SVP reader finds its minimum and all minimizing ties in
\[
                           2^{O(D)}\operatorname{poly}(n,\beta).
 \tag{24}
\]
Every empty intersection and every rejected original candidate has the same finite rational preprocessing clock. Rank zero is an exact point test. The original zero is excluded explicitly. For a general affine objective, if zero is a minimizing point, the nonzero cosets modulo twice the attained fiber lattice suffice: any other candidate in the zero coset has a strictly better midpoint. This is the established nonzero-aware affine CVP interface, not an assertion that exact filtering certifies a probabilistic incomplete list.

Consequently a source-acquired affine additive equation that contains an original first has a complete original first readout at (24). For \(D=O(\log^2 n)\) this is strict quasipolynomial, with a fixed exponent on original bit height. The statement does not enumerate every word under an arbitrary binary-large cap.

The same Jacobian bound applies at any \(K_2\)-valued point where an evaluated slot gradient is nonzero, for a formal polynomial in the slots \(\sigma_a x\), \(a\le D\). This is a rank statement. A complete nonlinear original-word solver must still pay for residue acquisition, all singular branches and original reconstruction; those costs do not follow merely from the kernel bound. In particular, this note does not silently replace a distant-slot finite-field problem by a short consecutive Frobenius window.

## 7. Predecessors and scope

The scalar skew-division context is standard: [Venjakob, arXiv:math/0204358v1](https://arxiv.org/pdf/math/0204358), Sections 2–3. The finite two-row coefficient module and its complete lifting are proved here, so no noncommutative determinant or matrix Smith theorem over \(S\) is imported.

The prior small-coefficient-field route is [Folded Frobenius readout](../dyadic-single-row/FOLDED_FROBENIUS_READOUT_BY_NONSINGULAR_LIFTING.md), especially its distant-slot section. The exact original-fiber interface is [Small physical conjugate fibers](../dyadic-single-row/SMALL_PHYSICAL_FIBERS_OF_LAST_QUOTIENTS_OF_CONJUGATE_READINGS.md), with nonzero-aware affine handling in [Bounded conjugate scalar menus](BOUNDED_CONJUGATE_SCALAR_MENUS_AND_INPUT_AFFINE_MOVE_BANKS.md).

First displacement orders alone would be insufficient: \(\sigma_{2^t-1}-1\) has displacement valuation two but a \(2^{t-1}\)-dimensional fixed space at sufficiently large dyadic degree. The proof instead uses all Mahler coefficients up to a numerical-label-controlled order.
