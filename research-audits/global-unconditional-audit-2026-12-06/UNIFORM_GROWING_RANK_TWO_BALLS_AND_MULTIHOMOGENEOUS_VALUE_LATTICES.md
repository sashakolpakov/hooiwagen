# Uniform growing homogeneous balls in native rank two

Alexander Kolpakov — Advent 2026

Analytical extension, 11 December 2026. This note extends the finite-menu growing-radius theorem to homogeneous marked modules of native rank two. The additional arithmetic point is that the FULL multihomogeneous integer-valued coefficient lattice still has the content-ideal evaluation property needed to protect saturated lines. Ordinary Newton acquisition makes all height exponents uniform. The two projective charts then use the already proved singular mixed-conjugate reader.

## 1. Statement and the common finite menu

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\). Let \(P\) be any projective \(R\)-module of rank two with its written positive invariant rational metric \(q\). No free global basis is assumed. Use squared determinant scale
\[
                   g(M)=\operatorname{covol}(M)^{2/\operatorname{rank}_{\mathbb Z}M}
\]
with the inherited metric. Let \(s_1(P)>0\) be the first squared canonical slope.

There is an input-independent computable nondecreasing integer function \(C_2(n)\to\infty\) and a single bounded-error quantum algorithm returning the complete closed homogeneous ball
\[
             \{w\in P:q(w)\le B\},\qquad 0\le B\le C_2(n)s_1(P),
 \tag{1}
\]
in
\[
             2^{O(L^2\log(2+L))}\operatorname{poly}(\beta),
             \qquad L=\lceil\log_2(2n)\rceil.
 \tag{2}
\]
All constants, including the exponent of the original input length \(\beta\), are absolute. The same cutoff works for every affine unary ideal ball through \(C_2(n)g(I)\). Zero and every boundary tie are included. The growth here is an explicit finite-menu growth; no useful large numerical lower bound at moderate \(n\) is asserted.

Define \(T\ge1\) to be the largest positive integer with \(2^{T^4}\le2+L\), using \(T=1\) if necessary. For each integer \(1\le C\le T\), enumerate prefixes \(\mathcal P\) of the rational primes congruent to one modulo four, starting at five, with product \(U\le T\), and integers \(1\le k\le T\). Put
\[
 s=2^{|\mathcal P|},\quad m=(k+1)^s,\quad d=sk,\quad
 A_*=\left(\binom{s+d}{d}+3\right)d.
 \tag{3}
\]
Keep only parameters with
\[
       m,d,A_*\le T,\qquad U<2n,\qquad n\ge2A_*.
 \tag{4}
\]
For \(p\in\mathcal P\), set
\[
 A_{p,k}=(k+1)^{-2}\sum_{i,j=0}^{k}
                   \min(\lfloor i/p\rfloor,k-j),\qquad
 J_k=\left(\prod_{i=0}^{k}\binom{k}{i}\right)^{1/(k+1)},
\]
\[
                  G_{\mathcal P}
                   =\prod_{p\in\mathcal P}p^{1/(2p)-1/(6p^2)} .
 \tag{5}
\]
Require the following THREE strict tests:
\[
 G_{\mathcal P}>2(1+C),
\]
\[
 \left(\prod_{j=0}^{k}j!\right)^{1/(k+1)}
       (6C/k)^{k/2}\prod_p p^{-A_{p,k}}<1,\qquad
 C^kJ_k^{-1}\prod_p p^{-A_{p,k}}<1.
 \tag{6}
\]
All are decidable by rational powers after clearing the explicitly written rational exponents. Finally let \(a\ge1\) be least with
\[
                  2^a>2(1+C),\qquad 4^a>8C,
                  \quad\text{and require }a\le T.
 \tag{7}
\]
Let \(C_2(n)\) be the largest passing \(C\), or one if none passes. In that last case use the established fixed-multiple-one unary and binary algorithms.

This is a finite, polynomial-in-\(L\) menu lookup. Stop dimension-counting powers and binomial counts once their bound \(T\) is exceeded; the factorial and rational-power tests themselves have polynomial written bit length in \(T\). For every fixed integer \(C\), the prior multiprime construction proves that a finite prefix and sufficiently large \(k\) satisfy (6). Its limiting \(k\)-th roots are \(\sqrt{6C}\,\mathrm e^{-3/4}/G_{\mathcal P}\) and \(C/(\sqrt{\mathrm e}G_{\mathcal P})\), respectively. Both are below one after the first test. A finite \(a\) then satisfies (7). As \(T\to\infty\), these fixed parameters eventually enter the menu and remain there. This proves monotonicity and unboundedness. Requiring BOTH determinant tests at the same \(C\) is essential to the subsequent line decoder.

## 2. The full multihomogeneous value lattice

Choose a written \(K\)-coordinate chart \(KP\simeq K^2\) by exact linear algebra. For each subset \(A\subseteq\mathcal P\), let \(u_A=\prod_{p\in A}p\), and use a formal pair \((X_A,Y_A)\) for the corresponding conjugate copy of \(K^2\). The labels are distinct by (4).

Let \(V\) be the \(K\)-space of forms homogeneous of degree \(k\) in EACH pair. Thus
\[
 V=\bigotimes_A\operatorname{Sym}^k((\sigma_{u_A}K^2)^*),
                  \qquad \dim_KV=m.
\]
Its ordinary total physical degree is \(d=sk\). Define the actual coefficient lattice
\[
 \Lambda_P=\{F\in V:
       F((\sigma_{u_A}w)_A)\in R\ \text{for every }w\in P\}.
 \tag{8}
\]
Here a pair receives the two coordinates of the same conjugated original word. Independent pair inputs are not substituted into (8).

Take an ordinary \(\mathbb Z\)-basis \(b_1,\ldots,b_{2n}\) of \(P\). Evaluate every formal basis monomial at
\[
       w(z)=\sum_{j=1}^{2n}z_jb_j,\qquad
       z\in\mathbb Z_{\ge0}^{2n},\quad \sum_jz_j\le d.
 \tag{9}
\]
For each evaluation impose its \(n\) rational power-basis coordinates to be integers. These FINITELY many conditions characterize (8). Indeed the composed polynomial in \(z\) has total degree at most \(d\). Its multivariate forward differences at zero through degree \(d\) are integer combinations of the values (9). The resulting Newton expansion is a sum of \(R\)-coefficients times products \(\prod_j\binom{z_j}{\gamma_j}\), which are integer-valued for every integer \(z_j\), including negative values.

The evaluation matrix has full \(K\)-column rank. For each of the two tracks, distinct field automorphisms are \(K\)-linearly independent as functions on \(K\) by Artin independence. The \(2s\) conjugate coordinate forms are therefore independent on the scalar extension of the full \(2n\)-dimensional original rational space. Substitution into those linear forms is injective on their formal polynomial ring, hence on \(V\). A substituted polynomial vanishing on (9) is zero by the same Newton expansion. Consequently the ordinary rational evaluation matrix has rank \(nm\).

The integral preimage of this matrix is a full ordinary lattice: clear one rational denominator for a contained lattice, and use any nonsingular ordinary square submatrix for discreteness. Rational HNF, or dual row-lattice HNF, acquires its full basis. Multiplication of coefficient forms by \(R\) preserves all their integral values; hence \(\Lambda_P\) is a torsion-free finite \(R\)-module of native rank \(m\), therefore projective. This is full-source acquisition, not a list or oracle for short source words.

## 3. Content ideals survive the enlargement

For \(0\ne w\in P\), let
\[
 \mathfrak a=P^\vee(w)=\{f(w):f\in\operatorname{Hom}_R(P,R)\}
                     \subset R,\qquad
 \mathfrak J(w)=\prod_A\sigma_{u_A}(\mathfrak a)^k.
 \tag{10}
\]
Then EVERY \(F\in\Lambda_P\) satisfies
\[
                       F((\sigma_{u_A}w)_A)\in\mathfrak J(w).
 \tag{11}
\]
This conclusion is stronger than its defining integral value. It uses exact multihomogeneity.

Fix a rational prime \(p\); in this paragraph \(P_{\mathfrak q}\) denotes the completed local module. Choose \(\lambda\in K^\times\) with
\(v_{\mathfrak q}(\lambda)=-v_{\mathfrak q}(\mathfrak a)\) simultaneously at all \(\mathfrak q\mid p\). Weak approximation, equivalently ideal CRT after clearing a denominator, provides such an element. In a local basis of \(P_{\mathfrak q}\), the content valuation is the minimum coordinate valuation. Thus \(\lambda w\in P_{\mathfrak q}\) for every \(\mathfrak q\mid p\).

Global \(P\) is dense in \(P\otimes\mathbb Z_p=\prod_{\mathfrak q\mid p}P_{\mathfrak q}\). Polynomial evaluation is continuous there even when the written coefficients have \(p\)-denominators. Since integral values lie in the closed ring \(R\otimes\mathbb Z_p\), definition (8) implies
\[
                  F((\sigma_{u_A}(\lambda w))_A)
                         \in R\otimes\mathbb Z_p.
\]
The simultaneous choice at ALL primes over \(p\) matters: conjugation permutes these places. Multihomogeneity gives the exact identity
\[
 F((\sigma_{u_A}(\lambda w))_A)
     =\left(\prod_A\sigma_{u_A}(\lambda)^k\right)
                       F((\sigma_{u_A}w)_A).
 \tag{12}
\]
At each \(\mathfrak q\mid p\) its scalar factor has valuation
\(-k\sum_Av_{\sigma_{u_A}^{-1}\mathfrak q}(\mathfrak a)\). Integrality of the left side proves the corresponding valuation of (11). Vary \(p\) to prove the global ideal inclusion.

The element \(\lambda\) is only a proof device for the evaluation property. The algorithm does not acquire it from an unknown word and does not assume that \(\mathfrak a\), \(P\), or the protected line is globally principal.

## 4. Determinant contraction and the acquired equation

Use the same tensor Bombieri metric as the binary predecessor. On one Hermitian-orthonormal pair, \(X^iY^{k-i}\) has squared norm \(\binom{k}{i}^{-1}\); its evaluation squared norm is the \(k\)-th power of the vector's local squared norm. The unmodified native-rank-\(m\) module has squared determinant scale \(g(P)^{-sk}J_k^{-s}\).

The prior disjoint Frobenius-pair construction gives a coefficient module \(M_{\mathcal P,k}\) whose forms have integral values on \(P\), so
\[
                  M_{\mathcal P,k}\subseteq\Lambda_P .
\]
It multiplies the squared determinant scale by
\(\prod_{p\in\mathcal P}p^{-sA_{p,k}}\). In the SAME metric,
\[
       g(\Lambda_P)\le
           g(P)^{-sk}J_k^{-s}\prod_p p^{-sA_{p,k}}.
 \tag{13}
\]
No estimate for a numerically computed index is needed.

Let \(S=P\cap Kw=\mathfrak a^{-1}w\) be a saturated line. If \(H(w)\) is the vector's squared Hermitian norm at each embedding, then
\[
             g(S)=\operatorname{GM}(H(w))(N\mathfrak a)^{-2/n}.
\]
Equation (11) makes evaluation an integral map into \(\mathfrak J(w)\). Its squared evaluation factors, divided by the squared scale of that ideal, have geometric mean \(g(S)^{sk}\). Thus for every line with \(g(S)\le Cg(P)\), (13) gives
\[
 \frac{g(\Lambda_P)\operatorname{GM}\|\operatorname{ev}_w\|^2}
                         {(N\mathfrak J(w))^{2/n}}
       \le\left(C^k/J_k\right)^s\prod_p p^{-sA_{p,k}}<1.
 \tag{14}
\]
The canonical-filtration evaluation lemma therefore annihilates ALL such lines throughout the same nonzero first term. Compute that term and take any nonzero form \(F\). This equation is acquired from the original input, with no chosen line or supplied first.

The exact Bombieri metric is written without algebraic orthonormal bases: in the chosen \(K^2\) coordinates use the inverse original Hermitian matrix on dual forms, its symmetric powers of degree \(k\), their tensor product, and normalized trace on the acquired ordinary lattice basis. Binomial expansion computes the entries rationally. The temporary orthonormal coordinates justify (13)--(14) only.

## 5. The two actual projective charts and complete lines

Write \(O=\mathbb Z_2[\zeta_{2n}]\) and \(\pi=1-\zeta_{2n}\). Select two actual global generators \(e_1,e_2\in P\) whose images form a basis of \(P/\pi P\) over \(\mathbb F_2\). HNF and binary linear algebra do this. They form an \(O\)-basis of \(PO\) and a \(K\)-basis of \(KP\), although their global \(R\)-span may have odd index in \(P\). Use the conjugate basis at every slot.

Dehomogenize \(F\) in each of the two charts
\[
                (\sigma_{u_A}x,\sigma_{u_A}y)
                    =(1,\sigma_{u_A}z)
       \quad\text{or}\quad(\sigma_{u_A}z,1).
 \tag{15}
\]
For fixed multidegree \((k,\ldots,k)\), either substitution is injective on the formal coefficient space: the surviving exponent in each pair determines its other exponent. Thus the resulting formal polynomial is nonzero, of degree at most \(k\) per variable and total degree at most \(d\). A nonzero constant rejects that chart. Otherwise divide its nonconstant coefficients by their common dyadic content; a nonintegral resulting constant also rejects it.

Every saturated line has primitive coordinates in \(O^2\). At least one is a unit, so its ratio \(z\in O\) occurs in one chart. Multihomogeneity and (14) make that ratio an exact root of the chart equation. The singular mixed-conjugate reader, at \(N=na\) with (7), lists residues in \(O/2^aO\) covering every such ratio, without a derivative-unit assumption or a bound on the Archimedean size of \(z\).

Each residue specifies a free rank-one direct summand of \(P/2^aP\) in the actual local basis. Let \(P_v\subset P\) be its preimage. Ordinary congruence HNF acquires this module, and
\[
                [P:P_v]=2^{an},\qquad
                         g(P_v)=2^ag(P)>Cg(P).
 \tag{16}
\]
A matching saturated line \(S\) is contained wholly in \(P_v\), with \(g(S)<g(P_v)\). Its first canonical term is therefore rank one, of scale at most \(g(S)\). It has the same field line as \(S\): otherwise the two independent contained lines would have product of squared scales at least \(g(P_v)^2\), by exterior volume and their integral index, contradicting both scales being less than \(g(P_v)\).

For every candidate residue, compute the first term; retain rank-one outputs only, saturate in the ORIGINAL \(P\), and check \(g(S)\le Cg(P)\) exactly. Deduplicate. This recovers every protected line. False residues and additional lines are processed and paid; a returned line is not declared first-bearing without the subsequent original ball test.

## 6. Complete original words and uniform costs

A nonzero word \(w\in P\) of grade at most \(B\le Cs_1(P)\) spans a saturated line satisfying
\[
             s_1(P)\le g(S)\le q(w)\le B\le Cg(P).
 \tag{17}
\]
The first inequality is the least canonical-slope bound. For the second, use \(\mathfrak a\subset R\) in (10), its norm at least one, and AM--GM on \(H(w)\). Thus its line is among those acquired above.

For EVERY retained line, including false candidates, \(g(S)\ge s_1(P)\). Consequently the remaining homogeneous unary cap satisfies
\[
                             B\le Cg(S).
 \tag{18}
\]
The common menu includes the unary determinant test in (6), so its full integer-valued unary construction and singular residue decoder are available at this SAME \(C\). Apply them on each acquired line, with its inherited original metric and target zero. Check every returned word in \(P\) and against the closed original cap. Add zero exactly once and deduplicate. This returns all of (1), including all minimum ties.

There are at most \((2n+d+1)^d\) Newton nodes (9). Each field monomial uses at most \(d\) factors. Clearing the input-coordinate denominators once gives a \(d\)-th-power denominator bound; coefficient bit lengths grow polynomially in \(n,d,m,\beta\), with fixed exponent on \(\beta\). HNF and lattice duality are polynomial in the written matrix length. Symmetric powers, tensor products in the explicit \(m\)-dimensional space and rational trace have the same uniform height property. Formation time and its output length are therefore at most
\[
                        2^{O(TL)}\operatorname{poly}(\beta).
 \tag{19}
\]
The quantum filtration at native rank \(m\le T\) has logarithmic time overhead
\[
                 O((m^2L+m^4)^2)=O(T^4L^2),
 \tag{20}
\]
since \(T^2=O(L)\). Its output heights are charged to this clock.

In either chart the singular reader has at most \((dna+n+2)^d\) valuation-profile trials. Each schedule has
\(O((d+1)^2A_*(a+\log(2na)))=O(T^3L)\) starts. Each start has at most \(2^{O(TL)}\) branches, including every failed Hasse and affine solve. Coefficient arithmetic at each node is polynomial in the written dimensions and current heights. The original equation is reused at each prefix, so original-height exponents do not multiply along the tree. Total chart work is
\[
                         2^{O(T^4L^2)}\operatorname{poly}(\beta).
 \tag{21}
\]
Local frames, projective congruence lifts and each native-rank-two filtration use polynomial-height data relative to the preceding outputs. Each retained line's unary formation and full residue tree have the same uniform bound, applied to that written line input. Multiplication by the number of candidate lines and composition of this FIXED number of algorithmic layers preserve (21) and an absolute original-height exponent. They do not form a depth depending on \(\beta\) or on the number of lines.

Allocate a fixed total failure budget over the explicit worst-case number of all quantum calls: initial formation, both chart trees' candidate filtrations, and every retained line's complete unary decoder. Bounded repetitions, and the inherited bounded truncation of expected-time subroutines when needed, pay polynomially in the logarithm of that count. Exact membership checks certify positive words, not the absence of omitted words. The complete-list assertion holds on the charged joint completeness event. Since \(T^4=O(\log(2+L))\), (21) gives (2). No infinite retry or unspecified fixed-parameter height exponent is used.

The fixed-multiple-one fallback covers rejected small-degree menus with its existing absolute clock. No \(T\)-dependent fixed-dimensional exception is hidden in the asymptotic constants.

## 7. Exact endpoints and an all-input rank-two approximation

The original canonical filtration is acquired at native rank two. If its first term has rank \(r_1\in\{1,2\}\), then \(s_1(P)^{nr_1}\) is the rational determinant of its inherited ordinary Gram. Thus a supplied \(B\le Cs_1(P)\) is compared exactly by integer powers. To realize the entire endpoint, clear the original homogeneous grade denominator \(D_0\) and use
\[
                         B_0=\lfloor D_0Cs_1(P)\rfloor/D_0 .
 \tag{22}
\]
Exact rational power comparisons find the floor with polynomial bit work. This includes every original boundary grade. At \(B=0\) the positive-definite homogeneous ball is just \(\{0\}\).

Primary Theorem B(b) applied to \(P\) gives a nonzero original vector of length at most
\[
                    \Phi_{2n}\sqrt{s_1(P)},\qquad
                    \Phi_{2n}=\frac{(\sqrt{2n}+7)^2}{2\pi}.
 \tag{23}
\]
Indeed its first successive normalized determinant is \(\sqrt{s_1(P)}\), whether or not \(P\) is semistable. Run the complete ball through \(C_2(n)s_1(P)\). If a nonzero word occurs, the least returned original grade is the global minimum. Otherwise, on the completeness event, \(\lambda_1(P)>\sqrt{C_2(n)s_1(P)}\), and (23) supplies the length approximation factor
\[
                 \max\left(1,\Phi_{2n}/\sqrt{C_2(n)}\right)=o(n).
 \tag{24}
\]
The fallback's reported-failure repetitions have their own bounded confidence allocation. As before, exact membership filtering alone does not certify the empty-list branch. The extra fixed-rank call fits (2). This is an all-input approximation, not an exact claim when the cutoff list has no nonzero word.

An arbitrary affine target in native rank two is NOT covered by this argument. Homogeneous saturation lets an original word be protected through its content ideal and its line scale in (17); translating an arbitrary target does not preserve that projective condition. A supplied unary flag gives separate affine reductions, but no such flag is inferred here. The note makes no unrestricted exact rank-two or higher-rank SVP claim.

## 8. Operative sources and the increment

- Peer finite-menu unary theorem: [A uniform growing affine ideal radius](../dyadic-single-row/A_UNIFORM_GROWING_AFFINE_IDEAL_RADIUS_IN_QUASIPOLYNOMIAL_TIME.md), reviewed antecedent SHA256 72ae055859d10003fe64bb5bb12c5eeb563c11a69f983284d5f838c5ffa085b9, with published continuation 07727e53c109727127cd3d77177e9a02338d8f0c78db3f35b8a24b983e40c651. This supplies the uniform menu/ordinary Newton strategy and the complete affine unary endpoint used on each line.
- [Quasipolynomial balls at every fixed determinant multiple](../dyadic-single-row/QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md), SHA256 4e7994057c858ba457c13ebdb79f07a1f4139cca5d42e977cfbccf5f6c41f829: both strict parameter tests, the existing fixed-\(C\) binary construction, dyadic projective lifting, and the actual original line decoder.
- [Multiprime affine balls and Frobenius readout](../dyadic-single-row/MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md), SHA256 5131195792071ef008b6d86997e0c1d09ba1644f33b24cab2c3300106bd9c346: Bombieri determinant, explicit multiprime coefficient submodule and content-normalized projective evaluation.
- [Singular mixed-conjugate equations](../dyadic-single-row/SINGULAR_MIXED_CONJUGATE_EQUATIONS_AT_BOUNDED_ORIGINAL_SCORE_PRECISION.md), SHA256 7b1e3bb02792acf3b8c33c25fcb53cc588a803ea8ee6ba484b58cda500f1f721: complete local root-covering tree, including singular occupied disks and all false branches.
- Primary [PartTwo](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean) and [Notions](https://raw.githubusercontent.com/anthropics/formal-math/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Notions.lean), revision 487d55985d80f85f6b749248c513ec43eae38336: uniform canonical-filtration clock, exact first-slope meaning and B(b)'s independent-vector guarantee.

The fixed-\(C\) rank-two line method is inherited. The additional proof is the content-ideal inclusion (11) for the FULL actual-source multihomogeneous lattice, together with uniform Newton formation and a shared growing unary/binary menu. The semilocal scaling argument was proposed by the root reviewer and independently checked here; it uses neither a global principal content generator nor an acquired unknown word. The all-input approximation is the direct primary B(b) corollary.

The analytical derivation used no mathematical execution, numerical experiment, test/build, repository edit or Git mutation. All historical sources are preserved. The full independent reviews have passed and the peer dependencies were released in checkpoint 900c3b70aa597632df5cab188ac0f6dce3f8f5db. This publication version changes only source links and status from the reviewed analytical source e5823530d494c990f4e77463b36a1cd70a403aa517eef00580cc2aa7321b0657.
