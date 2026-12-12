# Exact coefficient acquisition from norm-one Frobenius jet trees

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. The construction below acquires the complete coefficient module at \(3\) for a bounded consecutive Frobenius box evaluated on all local norm-one units, equivalently on all unrestricted quotients \(x/\tau x\) from any written nonzero fractional ideal. For a fixed prescribed Hermitian norm or a finite original cap it is a valid arithmetic submodule, not a claim to have acquired the larger finite-target value module. The earlier shared-landing proof is unchanged.

## 1. Statement and the actual local source

Let
\[
 K=\mathbb Q(\zeta_{2n}),\quad R=\mathbb Z[\zeta_{2n}],
 \quad \sigma(\zeta)=\zeta^3,\quad\tau(\zeta)=-\zeta,
 \qquad n\ge8\ \text{dyadic}.                            \tag{1}
\]
There are two primes \(P\) over \(3\). Each completion \(L=K_P\) is unramified of degree \(f=n/2\), with residue field \(k_P=\mathbb F_q\), \(q=3^{n/2}\). The automorphism \(\sigma\) fixes each prime and is its Frobenius lift. Moreover
\[
 \tau=\sigma^{n/4},\qquad
 L_0=L^\tau,\qquad [L:L_0]=2,\qquad
 Q=|k_{L_0}|=3^{n/4},\quad q=Q^2.                       \tag{2}
\]
For completeness, \(3^{n/4}\equiv1+n\pmod{2n}\) follows from the case \(n=8\) by squaring when \(n\) doubles. This also proves that \(3\) has order \(n/2\). Thus (2) concerns the actual decomposition fields, not an arbitrary involution.

Fix \(s\ge1\), \(k\ge1\), and the formal box space
\[
 \mathcal P_{s,k}
 =\left\{\sum_{0\le b_i\le k}c_b X_0^{b_0}\cdots X_{s-1}^{b_{s-1}}
               :c_b\in K\right\},\qquad \nu=(k+1)^s.
\]
Put
\[
                   D=k(3^s-1)/2,\qquad D<Q.              \tag{3}
\]
The inequality is the only large-degree guard used below.

Write \(R_{(3)}=R\otimes_{\mathbb Z}\mathbb Z_{(3)}\), so membership means integrality at every prime above \(3\). For any nonzero fractional ideal \(I\), define
\[
 \mathcal C_{s,k}(I)=
 \{c\in K^\nu:
 P_c(x/\tau x,\sigma(x/\tau x),\ldots,\sigma^{s-1}(x/\tau x))
 \in R_{(3)}\ \text{for every }0\ne x\in I\}.             \tag{4}
\]
There is an explicitly constructed integer matrix \(A_{s,k}\), independent of \(n\) and \(I\), such that
\[
             \mathcal C_{s,k}(I)
       =\{c\in K^\nu:A_{s,k}c\in R_{(3)}^M\}.             \tag{5}
\]
It has full column rank, and all of its nonzero Smith invariants are powers of \(3\). Thus its full local coefficient index and basis are exactly acquired by integer Smith/Hermite normal forms. The matrix and the proof follow.

## 2. Norm-one units and the successive digit fibers

Let \(O=O_L\), \(\bar\tau\) denote the residue involution, and
\[
                 \mathcal T=\{u\in O^\times:u\tau u=1\}.
\]
Reduction maps \(\mathcal T\) onto the norm-one group in \(k_P^\times\), of order \(Q+1\). Indeed the finite-field map \(v\mapsto v/\bar\tau v\) has kernel \(k_{L_0}^\times\), hence image of order \(Q+1\), equal to the norm-one group. Lifting \(v\) to a unit of \(O\) and taking \(v/\tau v\) gives an exact lift in \(\mathcal T\).

For every \(j\ge1\), the first nontrivial digit of
\(\mathcal T\cap(1+3^jO)\) is exactly
\[
 \{a\in k_P:a+\bar\tau a=0\}=\ker\operatorname{Tr}_{k_P/k_{L_0}},
                                                               \tag{6}
\]
which has \(Q\) elements. Necessity follows by multiplying \(1+3^ja\) by its conjugate modulo \(3^{j+1}\). For sufficiency choose \(b\) with \(b-\bar\tau b=a\), possible by taking \(b=a/2\) in the trace-zero line. Lift \(b\) to \(O\); then
\[
             \frac{1+3^jb}{1+3^j\tau b}
                 \equiv1+3^ja\pmod{3^{j+1}}
\]
is an exact norm-one unit. There is no unpriced local lifting oracle.

Define
\[
                       \delta z=(z^3-\sigma z)/3.
\]
This maps \(O\) to \(O\) and commutes with \(\sigma\). Direct binomial expansion gives, for \(t\ge1\),
\[
 \delta(z+3^ta)-\delta z
       \equiv-3^{t-1}\sigma a\pmod{3^t}.                 \tag{7}
\]
Iterating (7) shows that the first \(j\) residues
\(\delta^i z\bmod3\), \(0\le i<j\), determine and are determined by \(z\bmod3^j\). The reverse implication follows by taking the first nonzero digit \(3^ta\) of a difference: its \(t\)-th delta digit is \((-\sigma)^t a\ne0\).

Now fix any realized prefix of \(j\) norm-one jet digits and a representative \(u_0\in\mathcal T\). For \(j\ge1\), every other representative has \(u/u_0\in\mathcal T\cap(1+3^jO)\). Equations (6)--(7) show that its possible next digit is the affine set
\[
 \delta^j u_0+
       (-\sigma)^j\bigl(\bar u_0\,
                \ker\operatorname{Tr}_{k_P/k_{L_0}}\bigr)
       \quad\text{in }k_P,                               \tag{8}
\]
with exactly \(Q\) elements. Here \(\bar u_0\) means residue reduction, not CM conjugation. The direction is an actual trace-zero line transported by a unit and a Frobenius power. Formula (6) supplies every child by an exact norm-one unit.

Consequently the jet set
\[
 \{(u,\delta u,\ldots,\delta^{s-1}u)\bmod3:u\in\mathcal T\}
                                                               \tag{9}
\]
is a fibered tree: \(Q+1\) possible root digits and exactly \(Q\) children at every subsequent level. It need not be a Cartesian product.

## 3. The polynomial interpolation consequence

If a polynomial over \(k_P\) has degree less than \(Q\) in each of \(Y_0,\ldots,Y_{s-1}\) and vanishes on (9), it is the zero polynomial.

To prove this, fix a realized prefix of length \(s-1\) and regard the polynomial as univariate in \(Y_{s-1}\). It vanishes at \(Q\) distinct children, so every coefficient vanishes on that prefix. Apply the same argument to each coefficient and descend through the tree. At the root there are \(Q+1\) points, still more than its degree. This proof neither assumes independent jet digits nor replaces their actual conditional fibers by an ambient affine space.

Introduce abstract variables \(Y_0,Y_1,\ldots\) and the integer polynomial endomorphism
\[
 \varphi(Y_j)=Y_j^3-3Y_{j+1},\qquad
                      P_i=\varphi^i(Y_0).                \tag{10}
\]
It fixes integer coefficients. On the actual substitution \(Y_j=\delta^j u\) one has \(P_i(Y)=\sigma^i u\). Also
\[
 P_i=(-3)^iY_i+\text{a polynomial in }Y_0,\ldots,Y_{i-1},
 \qquad \deg P_i\le3^i.                                  \tag{11}
\]
Both claims follow inductively from (10). In particular this is a triangular polynomial change of variables over \(\mathbb Q\), with no formal kernel.

For \(F\in\mathcal P_{s,k}\), define its ghost substitution
\[
                         \widehat F(Y)=F(P_0(Y),\ldots,P_{s-1}(Y)).
\]
Its total degree, hence every individual degree, is at most \(D\) in (3). At a given \(P\mid3\), the exact equivalence is
\[
 F(u,\sigma u,\ldots,\sigma^{s-1}u)\in O
       \text{ for all }u\in\mathcal T
 \quad\Longleftrightarrow\quad
             \text{every coefficient of }\widehat F\text{ lies in }O.
                                                               \tag{12}
\]
The reverse implication is immediate. For the forward direction, if some coefficient is nonintegral, multiply by the smallest \(3^a\), \(a\ge1\), making every coefficient integral. At least one coefficient is a unit. Integrality of all original values says that the nonzero reduced polynomial \(3^a\widehat F\bmod3\) vanishes on (9), contradicting the root-count result and (3). Unramifiedness ensures that coefficient valuations are integral powers of \(3\).

## 4. Density of quotients from the written fractional ideal

Every quotient \(x/\tau x\) from \(0\ne x\in I\) is a unit at \(P\): \(\tau\) fixes \(P\), so \(v_P(x)=v_P(\tau x)\). It is norm one under \(\tau\).

Conversely, these unrestricted global quotients are dense in the product of the two local norm-one groups. Here are the actual ideal details. Write \(I_P=3^{a_P}O\); this is valid even when \(a_P<0\), since \(3\) is an unramified local uniformizer. Every \(u\in\mathcal T\) is \(v/\tau v\) for a local unit \(v\). If \(u\ne-1\), take \(v=1+u\) and divide by its power of \(3\), which is fixed by \(\tau\). If \(u=-1\), take \(v=\zeta\), since \(\tau\zeta=-\zeta\). These give unit representatives without choosing a global generator of \(I\).

For any chosen pair of local target units \(v_P\) and any precision \(N\), CRT for the written ideal \(I/3^N I\) supplies \(x\in I\) approximating \(3^{a_P}v_P\) to relative precision \(3^N\) at both primes. Such an \(x\) is nonzero because its local leading unit is nonzero. Since \(\tau\) fixes each prime, its quotient approximates \(v_P/\tau v_P\) to the same relative precision. This proves density simultaneously at the two places.

Polynomial evaluation is continuous, and \(O\) is closed. Hence integrality on all unrestricted global quotients is equivalent to integrality on all local norm-one units at both primes. Combining this with (12) proves (5). In particular the local module is independent of \(I\).

This density argument does not assert that a fixed equation \(x\bar x=h\), a bounded original cap, or its shortest shell is locally dense. Such target sets may have additional vanishing relations and additional integer-valued divisions. Module (5) protects every one of them, but is not advertised as their complete finite value module.

## 5. The exact integer matrix, its index, and acquisition

Index the columns by box monomials \(X^b\), and the rows by \(Y^\alpha\) with \(|\alpha|\le D\). Let \(A_{s,k}\) be the integer coefficient matrix of
\[
                        \prod_{i=0}^{s-1}P_i(Y)^{b_i}.
\]
It has
\[
                \nu=(k+1)^s,\qquad M=\binom{D+s}{s}       \tag{13}
\]
columns and rows respectively. Zero rows may be omitted.

Use lexicographic order in which \(Y_{s-1}\) is the largest variable. By (11), the leading term in column \(b\) is
\[
                     (-3)^{\sum_i i b_i}Y^b.
\]
The rows \(Y^b\) from the original box therefore give a triangular full-rank minor of determinant a signed power of \(3\). Consequently every nonzero Smith invariant is itself a power of \(3\). Write
\[
 U A_{s,k} V=
 \begin{pmatrix}\operatorname{diag}(3^{e_1},\ldots,3^{e_\nu})\\0\end{pmatrix},
 \qquad U,V\text{ integer unimodular},\quad e_j\ge0.       \tag{14}
\]
Then the exact local basis and index are
\[
 \mathcal C_{s,k}(I)
     =V\operatorname{diag}(3^{-e_j})R_{(3)}^\nu,\qquad
 E_{s,k}=\sum_j e_j,\qquad
 [\mathcal C_{s,k}(I):R_{(3)}^\nu]=3^{nE_{s,k}}.           \tag{15}
\]
The final index is the cardinality of the finite quotient over both places. The integers \(e_j\) and \(E_{s,k}\) depend on \(s,k\) alone, once (3) holds. A sufficient finite denominator bound is
\[
 E_{s,k}\le \sum_b\sum_i i b_i
                     =\nu k s(s-1)/4.                   \tag{16}
\]
The right side is an integer, being the displayed sum.

Thus the complete \(3\)-local box module is acquired from one fixed integer matrix, not by enumerating unknown physical values. If the baseline global coefficient module has different coordinate ideals away from \(3\), keep those ideals unchanged and impose (14) only at \(3\), using HNF in the finite quotient \(3^{-B}M_0/M_0\), with \(B\) any bound from (16). In the operative prescribed-norm box all baseline coefficient ideals are units at \(3\): \(I/\tau I\) is a unit ideal there and the divisor support above \(2,3\) has already been removed. Hence the raw local chart is exactly \(R_{(3)}^\nu\). Integer \(V\) is not silently applied to mix distinct outside-prime ideals; the local replacement is glued in the finite quotient.

This acquires the actual coefficient module and exact index, but does not assert any new determinant gate from the mere existence of the matrix. The old carry columns and the separately frozen shared-landing columns lie inside (15), so their proved lower bounds are available without executing a Smith computation.

## 6. Heights, small degrees, and original readout

The integer matrix formation has a direct structural height bound. From (10),
\(\|P_{i+1}\|_1\le\|P_i\|_1\,4^{3^i}\), so
\(\log_2\|P_i\|_1\le3^i-1\). Each column of \(A_{s,k}\) therefore has coefficient bit length at most \(D+1\), up to an absolute encoding constant. Formation, Smith/Hermite normal forms, and transformations have polynomial bit cost in the expanded dimensions (13) and \(D\). At fixed \(s,k\) these are constants independent of the input field or its original heights.

The subsequent coefficient-ideal gluing has polynomial cost in \(n\nu\), the original written ideal/metric height, and the structural matrix/transformation lengths. No factorization of \(I\), no enumeration of the residue field, and no global ideal generator are required. In particular at fixed \(s,k\) this is deterministic classical polynomial-bit acquisition, with a fixed original-height exponent.

If \(n\ge8\) but \(D\ge3^{n/4}\), the equality (12) is not asserted. The coefficient-integrality condition still gives a valid submodule, but may miss additional local divisions. Degrees \(n<8\) are handled only by the terminal procedure, without applying the norm-one local assertion above. In the original fixed-cutoff prescribed-norm algorithm all these exceptions are finitely many bounded degrees depending only on \(s,k\); enlarge the existing terminal-degree threshold and use its already paid exact norm-cofactor allocation and prescribed-generator procedure. No large-degree complexity is hidden in this bottom case.

For large degrees, replacing the old local module by (15) changes neither the consecutive stencil nor its degree box. The established coefficient/evaluation metric, actual outside-\(3\) evaluation ideals, single-prime quotient reader, original line intersection and height-reset recursion therefore apply with the newly acquired determinant. All false readout branches and bounded-error canonical completeness calls retain their existing budgets. Any original-word success claim still requires the actual strict coefficient/evaluation gate. The theorem supplies complete source-wide arithmetic acquisition at \(3\); it does not identify a finite first shell or prove an all-input passing radius.

## 7. Provenance

The operative quotient ideal chart, support removal at \(2,3\), degree-box evaluation ideals and complete original readout are from [PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md](../dyadic-single-row/PRESCRIBED_NORMS_FROM_CONJUGATE_QUOTIENT_BOXES.md) and [THE_COMPLETE_BALL_THROUGH_GRADE_NINE_ON_INTEGRAL_UNARY_LATTICES.md](../dyadic-single-row/THE_COMPLETE_BALL_THROUGH_GRADE_NINE_ON_INTEGRAL_UNARY_LATTICES.md) in research-audits/dyadic-single-row, followed by [A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md](../dyadic-single-row/A_SKIPPED_FROBENIUS_STEP_AND_THE_COMPLETE_UNARY_BALL_THROUGH_TEN.md) (c724a7584efa3760b027c2f7bba9a0097e38735fdbff51e834eb680b9a281a6d).

The integral iterated Fermat coordinates and their denominator recurrence already occur in [SECOND_FROBENIUS_CARRY_INTERPOLATION.md](SECOND_FROBENIUS_CARRY_INTERPOLATION.md) (17d5d96357c3f463c0b4ffdc229a7a59254eba8d4f6ad8f5d7fc34704772d830). Complete value/coefficient acquisition by finite differences and actual local gluing are established predecessors, including [TERNARY_FROBENIUS_MINOR_FIXED_PRIME_GAIN.md](TERNARY_FROBENIUS_MINOR_FIXED_PRIME_GAIN.md) (b4337e6596ba21011a894186c576456e0cf8e5af5dd5af9e2cbdffb073cbfdb1). The additional proof here is the norm-one conditional jet tree, its bounded-degree faithfulness, and the resulting source-independent integer substitution matrix for the complete local box module.

The separate shared-landing source remains frozen as [SHARED_LANDING_FROBENIUS_DIVISIONS_AND_A_POSITIVE_DENSITY_COEFFICIENT_GAIN.md](SHARED_LANDING_FROBENIUS_DIVISIONS_AND_A_POSITIVE_DENSITY_COEFFICIENT_GAIN.md), frozen analytical source SHA256 92fd91330f57c9cecd31a499c51dd8b30cccb2453c3ef68b1ea59a47b3137cbd. No mathematical execution, experiments, tests/builds or repository/Git mutation were used for this note.

