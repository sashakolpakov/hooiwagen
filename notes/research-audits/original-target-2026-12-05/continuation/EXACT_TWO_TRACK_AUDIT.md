# Independent audit of exact two-track transport

For \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) dyadic, the deterministic compiler takes any rank-one marked positive rational Gram, including a nonfree ideal, and a binary squared cutoff \(B\). It constructs an \(R\)-linear injection into the standard free module \(R^2\). The entire ambient target ball through \(A^2B\) consists of the images of the source words through \(B\), with every squared length multiplied by \(A^2\). The target has a positive Hermitian update of rank one at each complex place, and only one conjugate pair can have eigenvalue excess greater than \(2^{-k}\). This gives an exact reduction to a restricted family whose shortest-vector problem still has to be solved. [Compiler statement](../../../EXACT_TWO_TRACK_METRIC.md)

## Integral graph domain

A cyclic vector and its \(n\) rotations give a rational field chart. Clearing coordinate denominators gives an integral ideal \(I\) with the transported form \(q_\alpha(x)=\operatorname{av}(\alpha x\bar x)\), where \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\) and \(\alpha\in K^+\) is totally positive.

One can compute \(e\) with \(R+Re=I^{-1}\) without factoring \(I\). Take an integral basis \(e_j\) of \(I^{-1}\), and put \(\mathfrak b_j=I(R+Re_j)\). Each \(\mathfrak p\mid I\) has some \(j\) with \(v_{\mathfrak p}(e_j)=-v_{\mathfrak p}(I)\), so \(\mathfrak b_j\) is a unit at that prime. For the unassigned divisor \(D\) of \(I\), \(D+\mathfrak b_j^{\lceil\log_2 NI\rceil}\) retains exactly the prime powers of \(D\) where \(\mathfrak b_j\) is a nonunit. Assign the complementary divisor to \(j\) and iterate. CRT idempotents modulo \(I\) combine the \(e_j\) to one \(e\), agreeing locally with the chosen \(e_j\) modulo \(R_{\mathfrak p}\), since \(I I^{-1}=R\). All the auxiliary ideal powers contain \((NI)^{\lceil\log_2 NI\rceil}R\), which bounds their representation size. For \(I=R\) take \(e=0\). Thus for any \(F\in e+R\), an integral pair \((x,Fx)\) belongs to \(R^2\) exactly when \(x\in I\). [Membership construction](../../../EXACT_TWO_TRACK_METRIC.md#put-the-source-in-an-integral-ideal)

## Realizing the metric and forcing full-degree slope

Set \(\tau_\sigma=A\sqrt{\sigma\alpha}\ge 2^{k+10}n\) as in the compiler. For a version with full-degree slope, round the inverse Fourier coefficients of \(\tau_\sigma-8n-\sigma e\), then add \(e\), obtaining \(F_0\). Absolute approximation error \(1/4\) before nearest-integer rounding gives embedding error at most \(n\) from \(\tau_\sigma-8n\). Try
\[
 F_j=F_0+j(1+\zeta),\qquad 0\le j\le3n.
\]
Every candidate stays in \(e+R\) and obeys \(\tau_\sigma-15n\le|\sigma F_j|\le\tau_\sigma-n\). This enlarged rounding window pays for all \(3n\) possible increments.

Every \(b_t=\zeta^t(1+\zeta)\) generates \(K\). Its absolute square \(2+\zeta+\bar\zeta\) generates \(K^+\). Any automorphism fixing \(b_t\) fixes that square since conjugation is central. Conjugation itself cannot fix \(b_t\), since \(b_t/\bar b_t=\zeta^{2t+1}\ne1\). Every nontrivial subgroup of the dyadic Galois group contains an involution, and the group has at most three. For each involution \(s\) and each \(t\bmod n\), the equation \(s(\zeta^tF_j)=\zeta^tF_j\) excludes at most one \(j\), because \(s(b_t)-b_t\ne0\). The remaining twists differ only by sign. Testing these exact field equalities therefore finds \(F\) with \(\mathbb Q(\zeta^tF)=K\) for every \(t\).

Set \(\Delta=A^2\alpha-1-F\bar F\) and \(w=\Delta/(F\bar F)\). The enlarged window gives \(\sigma\Delta\ge1\) and
\[
 0<\sigma w<\frac{30n\tau_\sigma}{(\tau_\sigma-15n)^2}
 <\frac{32n}{\tau_\sigma}\le2^{-k-5}.
\]
For the rational row \(a=(-UF,1+U)\) and metric \(H=1+w a^*a\), its reading on \((x,Fx)\) is exactly \(Fx\), and the squared graph energy is \(A^2q_\alpha(x)\). Clearing the row by a positive integer divides \(w\) by its square and leaves \(H\) unchanged. [Graph metric construction](../../../EXACT_TWO_TRACK_METRIC.md#represent-the-desired-weight-on-a-graph)

## Every target word through the cutoff lies on the graph

Let \(dF\in R\) for a positive integer \(d\), \(T=A^2B\), and \(H_0\ge\max_\sigma A^2\sigma\alpha\). The explicit totally positive \(U\) is at least \(2^\ell\) at the hot pair and at most \(1/\max(1,\max_\sigma|\sigma F|)\) elsewhere. On cold embeddings \(\det H_\sigma-1\le5\sigma w<2^{-k}\). On the hot pair \(\det H_\sigma\ge\sigma\Delta\,(\sigma U)^2\ge2^{2\ell}\).

Write \(z=y-Fx\). The substitution \((x,z)\mapsto(x,Fx+z)\) has determinant one, and the first diagonal entry of the transformed Gram is \(A^2\sigma\alpha\). Its Schur complement bounds the embedding energy below by \(|\sigma z|^2\det H_\sigma/(A^2\sigma\alpha)\). When \(z\ne0\), \(|N(dz)|\ge1\). AM–GM over all \(n\) embeddings counts the hot conjugate pair twice and gives \(q_H(x,y)\ge 2^{4\ell/n}/(d^2H_0)>T\) upon choosing \(2^{4\ell}>(d^2H_0T)^n\). The strict inequality preserves all boundary ties. The source construction prices \(A,\ell\), its rational Fourier rounding, and the powered one-place weight in polynomial bit time in the input and the requested precision values. Taking \(B\) at least a basis-word cost transfers the full shortest shell. [One-place weight and separation](../../../EXACT_TWO_TRACK_METRIC.md#separate-the-graph-at-one-place)

## Two different costs on an original-row residual

In the original rational row normalization, pushing **the restricted graph metric** forward by \(u=Fx\) gives the ideal \(FI\) the scalar weight
\[
 \frac{A^2\alpha}{F\bar F}=w+1+\frac1{F\bar F}.
\]
This is precisely the scaled source metric in the residual coordinate. For graph residuals through \(T\) it also equals the least *integral lift* cost, by the strict exclusion of every off-graph word and injectivity of \(x\mapsto Fx\). Thus one can use nonzero residuals as labels, but optimizing their actual affordable lifts already contains the original optimization.

The real quotient obtained by minimizing on the entire real fiber of \(a\) has weight \(w+(U^2F\bar F+(1+U)^2)^{-1}\), strictly smaller at every embedding. A low quotient cost alone does not supply an affordable integral lift. The compiler separately treats the ordering of integral row images and their primitive representatives. [Real fiber cost and row-image results](../../../EXACT_TWO_TRACK_METRIC.md#primitive-cheaper-values-in-the-true-row-image)

## Scope and finite verification

For any proper subfield \(E\subsetneq K\), full-degree slope excludes every line spanned by a nonzero pair in \(E^2\) from containing a nonzero graph word in the supplied tracks, even after independent root rotations, track reversal or Galois relabeling. Inversion preserves the generated field. An arbitrary \(GL_2(R)\) shear can subtract the chosen integral perturbation. Also the graph slope is \(F\), whereas the specified row kernel has slope \(UF/(1+U)\). Earlier results treat split-prime membership rows in standard subfields and the separate question of phases between two shortest orbits. [Auxiliary-line tests](../../../ONE_HOT_AUXILIARY_LINE.md#recovering-and-pricing-the-line) · [Distinct shortest-orbit phases](../../../FULL_DEGREE_PHASE_PAIR.md)

One free target track cannot give such a uniform same-conductor \(R\)-linear exact-ball bijection at a common scale. Choose a nonprincipal \(I\) with basis \(b_i\), put \(m=\max q_\alpha(b_i)\), and take \(B\ge(n+2)^2m\). Any injection into \(R\) is \(x\mapsto gx\). The ball contains the basis and its pair sums, so polarization fixes the pullback target metric on the whole real span. Nonprincipality makes \(g^{-1}R/I\) nontrivial. Center any nonzero coset representative in the basis parallelepiped to get \(u\notin I\) of length at most \(n\sqrt m/2\). Then \(gu\) falls within the scaled target cutoff and has no source preimage. Shortest-witness-only and nonlinear reductions have different hypotheses. [Optimality statement](../../../EXACT_TWO_TRACK_METRIC.md#bit-costs-and-the-number-of-tracks) · [Degree-32 nonprincipal ideal](../../../IDEAL_CLASS_WINDOWS.md)

I reran the supplied PARI/GP script. The two unrestricted eight-dimensional target balls reproduced respectively 145 words with 24 minima and 33 words with 8 minima, preserving every source grade at scale \(131072^2\). A separate degree-four fixture checked all four root twists modulo sign and recovered the eight minimizing words using LLL with a certified line after scrambling the target basis. That fixture uses a larger rounding offset and scale than the sufficient constants above. These are finite checks on a classical computer. [Exact replay](../../../../code/experiments/exact_two_track_metric.gp)
