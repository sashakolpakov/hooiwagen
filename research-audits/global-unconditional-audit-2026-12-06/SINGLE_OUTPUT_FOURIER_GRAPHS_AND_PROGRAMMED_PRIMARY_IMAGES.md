# Programmed primary images and an uncancelled Fourier affine graph

Analytical audit, 11 December 2026.

This note checks the two new compact-frame formation arguments and then studies one concrete proposed readout: project a captured original submodule to the programmed primary symbol. It also retains the common Fourier phase instead of taking a difference of samples, and prices the resulting homogeneous and affine graph lattices. The conclusions concern these operations. They do not exclude cap-dependent or nonlinear selectors.

## 1. Frozen formation sources and audit

The following published-checkout sources were read completely:

1. COMPACT_FRAMES_WITH_ANY_PRESCRIBED_CYCLIC_QUOTIENT.md, SHA256 e6d7a985e383fcc0d0496280001ed9d531ce45b8555dddc940f2b77b3d647515, 37 lines.
2. ONE_SHORT_RADIX_READING_IN_A_SAME_RANK_COMPACT_FRAME.md, SHA256 6e43784b3b2c3dcca809194c755fd05d7635e1eeafa2ffdbf222cde358d291c3, 38 lines.
3. Their operative kernel dependency COMPACT_CYCLIC_FRAMES_WITH_A_PRESCRIBED_PRIME_POWER_READING.md, SHA256 9e33d4c5975cbfaf1c699145e536bbf8e16f5e4133c4de43928fa81c4b546b4a, 31 lines.

All three lie under research-audits/dyadic-single-row/. The underlying compact-frame proof a4436747 and its complete Chapter 39 development were previously fully read.

No mathematical correction was found in the formation arguments. The relevant checks are recorded here so that formation is not confused with selection.

Let \(M\) have ordinary dimension \(N=dn\), fixed native rank \(d\), determinant length scale \(s\), and canonical scales between \(s/A_0\) and \(A_0s\), with \(A_0\) polynomial in \(n\). For an onto equivariant additive reading
\[
 \chi:M\longrightarrow \mathbb Z/m,\qquad T=\ker\chi,
 \tag{1}
\]
the index is \([M:T]=m\). Every canonical scale of \(T\) is at least \(s/A_0\). Its last canonical block has ordinary dimension at least \(n\), because it is stable under the irreducible cyclotomic mark. The product of its ordinary scales is \(ms^N\). Consequently its last scale is at most
\[
                         m^{1/n} A_0^{d-1}s.
 \tag{2}
\]
Thus \(\log m=O(n\log n)\) gives a polynomial-physical full basis of the entire kernel, after the charged independent-vector and primitive-basis algorithms. There is no multiplication of the scale by the numerical index \(m\).

Every odd \(p\mid m\) splits completely: the action \(\theta\) obeys \(\theta^n=-1\bmod p\), and \(n\) is a power of two. In \(T/pT\to M/pM\) the kernel is one line at the \(\theta\)-site. The map from \((M/T)[p]\) to this kernel sends a class of \(x\) to \(px\bmod pT\), and respects the mark. Invertibility in \(T/pT\), together with a dense inverse image of that one line, gives precisely the extra local tests in the arbitrary-modulus construction.

The small-prime joint estimate genuinely needs more than marginal uniformity. Its odd-order Bonferroni truncation supplies that step. With \(\lambda=\sum b_p=O(\log n)\), the independent product is at least \(n^{-C_2}\); a truncation of order \(j=O(\log n)\) loses at most \(\lambda^{j+1}/(j+1)!\). For any set of \(i\le j\) primes below \(K_0\), the true box distribution differs from the CRT-uniform model by at most \(dNK_0^i/H\). Summing all truncated terms costs at most
\[
                     (j+1)dN(K_0+1)^{2j}/H.
\]
The prescribed \(H=\exp(O(\log^2 n))\) pays this. No algorithm enumerates the subsets in this proof.

The characteristic-zero determinant and replacement-resultant tests remain nonzero after translating or scaling the boxes. Their physical Hadamard bounds are taken relative to \(\operatorname{covol}(T)=ms^N\). At designated large primes, the determinant and the native column replacements by the inclusion-kernel vector are nonzero finite-field polynomials. The ordinary interval zero bound applies before conditioning on small-prime success. Taking the exponent in \(K_0\) larger than \(C_2+10\) pays the final union bounds. The exact Smith and gcd tests certify the output and all its coprimality assertions without factoring \(m\).

For the radix source, write
\[
 B=(16N_0)^2,\quad h=2B+1,\quad
 Y(x)=\sum_{j<d}h^j W_j(x),\quad L=(h^d-1)/2.
 \tag{3}
\]
The selected \(K\)-rows are independent; each of their coefficients is bounded by \(B\) on the original incumbent ball. Balanced base-\(h\) expansion is unique in this range. If \(b=2^s>2L+2\) and \(Q=b^n+1\), then
\[
       |Y(x)(b)|\le L(b^n-1)/(b-1)<Q/2.
 \tag{4}
\]
Repeated centered division therefore recovers all coefficients and rows, followed by the original inverse, membership and norm tests. False values are rejected at polynomial bit cost. The attained image \(g\mathbb Z/Q\) and \(m=Q/g\) are obtained by gcd on a true basis.

Since \(s,n\) are powers of two, every \(p\mid Q\) has \(\operatorname{ord}_p(2)=2sn\), including when its exponent in \(Q\) is larger than one. Thus \(p_i\ge2sn\,i+1\), and
\[
                 n\sum_{p\mid m}p^{-1}
                    \le \frac{1+\log(sn+1)}{2s}.
 \tag{5}
\]
Increasing the fixed coefficient in \(s=O(\log n)\) makes this smaller than the constant trial-success margin. This justifies polynomial rather than quasipolynomial physical scale for this particular prescribed modulus.

The constants \(16\) in these peer sources refer to primary B(b). If the acquisition is assembled solely from developed Chapter 35, replacing each \(16N_0\) by \(2000N_0\), and increasing the fixed scalar prefactor as in Chapter 39, preserves all conclusions and costs. Neither version chooses an attained cap value.

## 2. Exact image and index identities

Let \(\chi\) be (1). For any additive submodule \(C\subseteq M\), compute
\[
       d_C=\gcd\bigl(m,\chi(c_1),\ldots,\chi(c_t)\bigr)
 \tag{6}
\]
from a basis of \(C\). Then
\[
        \chi(C)=d_C\mathbb Z/m,\qquad
        |\chi(C)|=m/d_C,\qquad
        [M:C+T]=d_C.
 \tag{7}
\]
These statements apply also when \(C\) has smaller rank. If \(C\) has full rank, the index factorization is
\[
             [M:C]=d_C[T:C\cap T].
 \tag{8}
\]
Indeed \(C/(C\cap T)\cong(C+T)/T\), and the latter is the image subgroup. Applying multiplicativity of finite indices proves (8). In particular
\[
                       |\chi(C)|\ge m/[M:C].
 \tag{9}
\]
For every retained word \(x\in C\),
\[
 d_C\mid\gcd(m,\chi(x)),\qquad
 |\chi(C)|\ge \frac{m}{\gcd(m,\chi(x))}.
 \tag{10}
\]
This is an exact statement for nonunit labels. If \(\chi(x)\) is a unit, then \(d_C=1\): the captured submodule leaves every primary value in its global image. Properness of \(C\) alone gives no positive reduction of that image.

For a unary weighted ideal \(I\), put
\[
 g(I,\alpha)=\operatorname{GM}_\sigma(\alpha_\sigma)(NI)^{2/n}.
\]
If an ideal \(C\subset I\) retains a first \(x\) of squared norm \(\mu\), AM--GM and \((x)\subseteq C\) give
\[
       \mu\ge g(I,\alpha)[I:C]^{2/n},\qquad
       [I:C]\le(\mu/g(I,\alpha))^{n/2}\le n^{n/2}.
 \tag{11}
\]
The last inequality is the ordinary Minkowski bound in dimension \(n\). No coefficient height enters. Thus an ideal cut can remove at most a factor \(n^{n/2}\) from the entire image of an arbitrary programmed reading, even when capture is known.

If \(x\) generates \(I\) as an \(R\)-ideal, every ideal \(C\subseteq I\) containing \(x\) equals \(I\). Therefore any randomized ideal-output operation with
\[
                         \Pr[x\in C]\ge1-\delta
\]
satisfies \(\Pr[C\ne I]\le\delta\), apart from its explicitly charged implementation errors. A constant capture lower bound does not by itself make properness negligible; the quantitative statement is the displayed implication.

## 3. A stronger bound for the actual radix reading

The radix source gives a useful height bound on the order of every nonzero cap value. It does not require a unit label, unary rank, or full rank of \(C\).

For a nonzero cap word \(x\), the element \(u=Y(x)\in R\) is nonzero. Otherwise uniqueness of its balanced base-\(h\) coefficients would make every \(W_j(x)\) zero, contradicting invertibility of the row matrix. Its coefficients have absolute value at most \(L\), so
\[
                        |Nu|\le(nL^2)^{n/2}.
 \tag{12}
\]
There is an integral element \(u^\#\in R\) with \(u u^\#=Nu\): use the adjugate of integral multiplication by \(u\), or its characteristic polynomial. Evaluating at \(b\bmod Q\) shows
\[
                      \gcd(Q,Y(x)(b))\mid Nu.
 \tag{13}
\]
This includes every prime power, without factoring either integer.

Write \(z(x)=Y(x)(b)\), with its exact centered representative from (4). Since \(g\mid z(x)\), the order of \(\chi(x)\in\mathbb Z/m\) is
\[
 \frac{m}{\gcd(m,\chi(x))}
   =\frac{Q}{\gcd(Q,z(x))}
   \ge \frac{Q}{(\sqrt n L)^n}.
 \tag{14}
\]
Every submodule retaining that word has an image at least this large. The free constant in the radix base may be increased, with no complexity change, to ensure \(b\ge n^2L\). Then the right side is greater than \(n^{3n/2}\). This is compatible with a compact \(O(n\log n)\)-bit description.

The elementary scalar bound (4) does not repair the image-enumeration mechanism. Put \(W=L(b^n-1)/(b-1)\). The centered lifts of the image subgroup are the multiples of \(gd_C\), so the number remaining after just this scalar bound is exactly
\[
             1+2\left\lfloor W/(gd_C)\right\rfloor.
 \tag{15}
\]
By (10) and (13), \(gd_C\le(\sqrt nL)^n\), and \(W\ge Lb^{n-1}\). Hence
\[
          W/(gd_C)\ge
          \frac1{\sqrt n}
             \left(\frac b{\sqrt nL}\right)^{n-1}.
 \tag{16}
\]
For the above larger base this is at least \(n^{(3n-4)/2}\).

Equations (14)--(16) rule out a small list obtained merely by enumerating the global image subgroup, even after imposing the displayed scalar magnitude bound. They do **not** lower-bound the number of actual cap words in \(C\). The balanced digit tests, original membership and original norm can reject almost all these values. Computing a short set from those additional conditions is precisely an additional cap-sensitive selection operation.

There is a concrete compatibility check with the published proper-capture control. Its original first is \(\pi_b=1-\theta\) in a real-packet weighted copy of \(R\); \(N\pi_b\) is a power of two. Any onto odd equivariant reading of \(R\) is a unit times evaluation at its root. Since \(\pi_b\) has odd-modulus inverse, every such reading sends the first to a unit. Thus every proper ideal captured by that example still has the **full** programmed odd primary image. The proved proper-capture event is genuine, but it is not a small-image event.

## 4. Keeping the common phase: one sample, one homogeneous graph

We now use the actual finite-abelian law, not a dephased mixture. Let \(\mathfrak A\) be an integral ideal with \(\mathfrak A+\bar{\mathfrak A}=R\), let
\[
 V=\mathfrak A^{-1},\quad D=N\mathfrak A,\quad Q=D^{1/n},
 \quad W=\bar{\mathfrak A}\mathfrak A^{-1}.
\]
Choose the CRT element \(a_0\in\mathfrak A\), \(a_0=1\bmod\bar{\mathfrak A}\). For the uniform phase parameter \(b\in H=V/R\), choose a lift \(\widetilde b\) and put
\[
                      \gamma=\bar a_0\widetilde b\in W.
\]
The prepared phase is \(\exp(-2\pi i\langle\gamma,x(h)\rangle)\). Let one plus-sign Fourier sample have an integral character lift \(d\in R\). Define
\[
           a=\overline{d-\gamma}\in R+\bar W=\bar V.
 \tag{17}
\]
Changing the lift of \(d\) by \(\bar{\mathfrak A}\), or the lift of \(b\) in \(V\), changes \(a\) by an element of \(\mathfrak A\). Thus the tag modulo \(R\), the shear lattice below and its projected ideal are independent of those choices. All lifts, CRT elements, graph bases and metrics have polynomial written height by exact ideal and integer normal-form arithmetic.

The exact one-output characteristic estimate is
\[
 \Pr\bigl(\operatorname{dist}(
          \langle\zeta^j x,d-\gamma\rangle,\mathbb Z)>t\bigr)
                  \le4\|x\|_1/t.
 \tag{18}
\]
It holds for each fixed \(b\), every rotation and \(0<t\le1/2\). This is equation (18) of the finite-abelian proof; no subtraction of samples is needed.

Let \(x\) be a protected centered word with \(q_0(x)\le U=n\eta^2\). Coefficientwise centering gives the actual tag
\[
                     y=[a x]_R\in J:=V\bar V.
 \tag{19}
\]
The orthonormal power-basis identity shows that its coefficients, with the appropriate reversed powers, are exactly the centered readings in (18).

For any random variables satisfying (18), no independence of coordinates is needed for
\[
 \Pr[q_0(y)>B]
 \le \sum_j\mathbb E\min(1,y_j^2/B)
 =\sum_j\int_0^1\Pr(|y_j|>\sqrt{Bu})\,du
 \le 8n\|x\|_1/\sqrt B.
 \tag{20}
\]
Use zero tail above \(1/2\) if necessary. Since \(\|x\|_1\le n\eta\), the choice
\[
 B=16384n^4\eta^2,\qquad
 \rho=U/B=1/(16384n^3),\qquad E=2U
 \tag{21}
\]
gives failure at most \(1/16\), uniformly in \(b\). The retention statement is pointwise in the phase: any fixed input-computable \(\gamma\in W\), or any source-computed distribution of such phases, has the same bound. Its class supplies \(b\), and differences in \(V^*\) do not change the phase. Uniform \(b\) is required for the exact \(1/m\) offset probability in Section 6, not for this retention theorem.

The actual lattice is
\[
 G_a=\{(x,y):x\in V,\ y-a x\in R\},
 \qquad q_\rho(x,y)=q_0(x)+\rho q_0(y).
 \tag{22}
\]
It is the determinant-one shear of \(V\oplus R\), so its native rank is two, its unweighted covolume is \(D^{-1}\), and its squared normalized determinant is
\[
                            g(G_a)=\sqrt\rho/Q.
 \tag{23}
\]
The larger codomain \(J\) in (19) causes no extra determinant loss: membership in (22) already forces \(y\in J\).

Require \(E<g(G_a)\), or equivalently the rational inequality
\[
                            D^2(4UB)^n<1.
 \tag{24}
\]
The complete canonical prefix through squared cutoff \(E\) is proper of native rank at most one. On the event (20), it contains the actual pair with nonzero first coordinate, even if \(y=0\). Therefore it is a graph \(K(1,T)\), whose exact original projection is
\[
                       C=V\cap(T-a)^{-1}R.
 \tag{25}
\]
Here inverse image is meant, including \(T=a\), when \(C=V\). A zero or vertical prefix on a false trial is recorded as a miss; every such trial has the same bounded formation and canonical-processing cost. A proper-output event below means an actual nonzero ideal strictly contained in \(V\), and excludes those misses.

All operations use actual bases, rational metrics and HNF. This is a fully acquired one-sample candidate ideal, with capture at least \(15/16\) in the ideal law and more than \(9/10\) after total statistical and recognized-readout error at most \(1/50\).

If \(\eta\le2/Q\), a sufficient gate is
\[
                            Q>1024n^{5/2}.
 \tag{26}
\]
It also supplies the needed strict coefficient centering. For general data the separately checked cap and rational gate (24) are the operative hypotheses. The stronger LLL implementation requires the separate inequality \(2^{2n+1}E<g(G_a)\); measured classical simulation still has its own dual-separation hypothesis.

There is no nonzeroness of the second coordinate or useful-progress assertion here. Exactly
\[
                       C=V\quad\Longleftrightarrow\quad T-a\in\mathfrak A.
 \tag{27}
\]
If the protected \(x\) generates \(V\), capture forces this equality. More generally choosing quantile failure \(\delta\) replaces \(B\) by \(64n^4\eta^2/\delta^2\); the sufficient scale is \(Q>64n^{5/2}/\delta\). Thus the operation can have arbitrarily high retention while its proper rate is at most \(\delta\) on a generating-first input. That statement is about the actual homogeneous output, not a general limitation on affine cuts.

## 5. An affine graph has fixed rank, but a translated bound includes zero

For a known field offset \(z\), one can form the exact affine homogenization
\[
 \Lambda_{a,z}=
 \{(x,y,h):x\in V,\ h\in R,\ y-a x+zh\in R\},
\]
\[
                 q(x,y,h)=q_0(x)+\rho q_0(y)+\kappa q_0(h).
 \tag{28}
\]
This is a shear of \(V\oplus R\oplus R\), of native rank three. Its squared normalized determinant is
\[
                      g(\Lambda_{a,z})
                         =(\rho\kappa)^{1/3}Q^{-2/3}.
 \tag{29}
\]
A protected point with \(h=1\), \(q_0(x)\le U\), and \(q_0(y)\le B'\) is retained by the canonical prefix at \(E'=U+\rho B'+\kappa\). Properness follows from
\[
                     (U+\rho B'+\kappa)^3<\rho\kappa/Q^2.
 \tag{30}
\]
For example choose \(\rho=U/B'\), \(\kappa=(U+\rho B')/2=U\). Then (30) is exactly
\[
                              27UB'<Q^{-2}.
 \tag{31}
\]
The exact prefix, its intersection with \(h=1\), and its original projection have fixed-native-rank quasipolynomial cost and polynomial original height. The rank increase is paid. Properness of the prefix alone gives no smaller native rank for its affine original projection.

There is a precise failure when one tries to obtain a nonzero affine offset solely by translating (20). Put \(z_0=[z]_R\), \(B_0=q_0(z_0)\). The available triangle bound is
\[
       q_0([a x-z]_R)
             \le(\sqrt B+\sqrt{B_0})^2=:B'.
 \tag{32}
\]
Use a rational upper bound if square roots are inconvenient. But the same graph contains the known zero-original-word anchor
\[
                          (0,-z_0,1),
\]
of squared cost \(\rho B_0+\kappa\le E'\), because \(B'\ge B_0\). It is therefore in the same complete canonical prefix on every trial. Subtracting this anchor identifies the \(h=1\) fiber with the \(h=0\) fiber without changing its original \(x\)-projection. The projected affine set is consequently a homogeneous submodule containing zero.

To escape this particular translated-tail argument, a necessary budget condition is
\[
              \rho\,\operatorname{dist}(z,R)^2
                         > U+\rho B'.
 \tag{33}
\]
This only puts the cheapest zero-original-word anchor outside the retained cap; it does not by itself exclude it from the canonical prefix or prove capture. A nonzero-target correlation is required: the sampled \(a x\) must approach the known nonzero offset much better than the offset approaches the zero coset. The homogeneous tail (18) does not provide that correlation.

## 6. The direct physical residual gives a uniform primary offset

There is another natural affine target supplied without guessing:
\[
                             \xi=\gamma-d\in V.
 \tag{34}
\]
Since \(\bar a_0=1\bmod\mathfrak A\), one has \(\gamma\equiv\widetilde b\bmod R\); subtracting \(d\in R\) changes no label. Thus
\[
                              \ell(\xi)=b
 \tag{35}
\]
exactly, for every Fourier outcome.

When this unary presentation carries the programmed cyclic reading \(\chi\), the primary value of the corresponding original word is therefore uniform modulo \(m\). The fixed kernel coset query defined by this target captures any fixed original cap word with **exact probability \(1/m\)**. Conditional Fourier outputs cannot change that primary offset. The known polynomial inverse for a supplied value prices the trial, but not its probability.

In the original unary dimension \(n\), there are at most \(3^n\) first words, by disjoint radius-half-minimum balls. Hence the chance that this direct offset names any first is at most \(3^n/m\). To distinguish the radix notation from the physical determinant scale in (23), write \(Q_{\rm rad}=b_{\rm rad}^n+1\). The radix lower bound (14), applied to an incumbent, gives \(m\ge Q_{\rm rad}/(\sqrt nL)^n\). At \(b_{\rm rad}\ge n^2L\) this makes the displayed bound \(\exp(-\Omega(n\log n))\). A fixed polynomial bank of unit-scalar/root transforms of this offset only multiplies the bound by its bank size.

This statement concerns the literal residual target (34) and fixed prescribed-kernel queries. It does not assume independence for a submodule chosen adaptively from \(b,d\), and it says nothing about an unproved nonlinear rule for choosing another primary value from the same registers. Nor does it classify coherent continuations that retain those registers.

## 7. Exact scope and the next quantitative challenge

The formation proof supplies a fully acquired injective cap reading and exact polynomial inverse. Its primary group remains exponentially large in the relevant dimension. A homogeneous captured ideal need not reduce that image at all, and formulas (7)--(16) quantify exactly what it can reduce without using additional cap information.

Retaining the common phase gives the genuine one-sample graph (22) at the old determinant scale, with a stronger retention constant. It remains homogeneous. Affine homogenization is computationally affordable at native rank three, but translating the known near-zero bound automatically includes the zero-word anchor. The directly available physical residual has a uniform primary symbol and the exact \(1/m\) first-hit cost.

There is a useful exact calibration identity to coordinate with a measured proper-rate test. If the omission probability is at most \(\beta\), and the actual proper-output probability is \(\pi>0\), then for each fixed protected first
\[
           \Pr[x\notin C\mid C\ne V]\le\beta/\pi.
 \tag{36}
\]
For the one-output graph one may take \(B=64n^3U/\beta^2\). Its determinant gate requires
\[
                         \beta>16n^{3/2}UQ.
 \tag{37}
\]
Thus the measurement \(\pi\ge\kappa\beta\), if certified for this same metric and implementation, gives conditional retention at least \(1-1/\kappa\). It does not guarantee that some admissible scale has such a proper rate.

In particular the existing Gaussian-seam lower bound alone is too small for this calibration: its explicit event is of order \(Q^{-4b}\) at packet degree \(b\), whereas the feasible omission floor has order \(Q^{-1}\) on that family. Increasing \(Q\) does not make that particular lower bound exceed the floor. This is a comparison of a proved lower bound with the gate, not an upper bound on the actual proper rate; other outcomes could supply a stronger rate.

The concrete remaining challenge is to produce, from the actual common-\(b\) law, a known offset \(z(b,d)\) and a residual cap \(B'\) with a proved nonzero-target event for a fixed unknown first, while satisfying (30) and avoiding the automatic-anchor condition opposite to (33). Alternatively one could certify the proper-rate condition (36) at a feasible scale (37). Neither a supplied value nor a named successful offset would answer that question.

The operative Fourier formulas are the published FINITE_ABELIAN_FOURIER_CARRIES_AND_PAIRED_IDEALS.md, especially equations (13), (18), (27)--(34); Chapter 31 supplies exact canonical prefixes and Chapter 35 the affine embedding convention. The proper-capture compatibility example uses the corrected PROPER_FOURIER_PAIR_CAPTURE_FROM_A_GAUSSIAN_CARRY_SEAM.md, whose first is dyadically supported. No mathematical programs, numerical experiments, tests, builds, repository edits or Git mutations were used in this audit.
