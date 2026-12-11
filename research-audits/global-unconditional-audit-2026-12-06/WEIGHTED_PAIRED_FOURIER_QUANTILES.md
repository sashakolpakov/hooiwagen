# Weighted paired Fourier quantiles at an intermediate scale

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This derives a smaller sufficient scale for capturing an actual first-word pair. It supplies no lower bound for proper original capture. All arguments are analytic; no mathematical programs, numerical experiments, tests or builds are used.

## 1. Actual source and fixed-first contract

Use the unary cyclic ideal and zero-offset Fourier law of Chapters 36–37. Thus
\[
 K=\mathbb Q(\zeta_{2n}),\quad R=\mathbb Z[\zeta],\quad
 V=R+\mathbb Z u/q,\quad u_j=a_*t^j\pmod q,
\]
where \(n\ge2\) is dyadic, \(q>1\) is odd, \(t^n=-1\pmod q\), and \(a_*\) is a unit. Write \(Q=q^{1/n}\). The squared coefficient metric is \(q_0\), and \(\det V=1/q\).

Let \(w\) be any fixed first of \(V\), and assume a rational bound \(U<1\) for its squared norm. It is then its centered representative \(x(l)\), with nonzero label \(l\). Write \(\epsilon=\|w\|_1\). The analysis may use a rational bound \(\bar\epsilon\ge\epsilon\), without knowing \(w\).

Take uniform \(b\bmod q\) and two conditionally independent samples \(a_0,a_1\) from the actual Fourier law \(p_b\). No third sample is needed for this paired construction. Put
\[
 A=a_1-a_0\pmod q,\qquad
 r_j=\frac{[A t^{-j}l]_q}{q},\qquad
 v=\sum_{j<n}r_j\zeta^{-j}.
 \tag{1}
\]
Then \(v\in V\) and \(v-cw\in R\), where \(c=A/a_*\pmod q\). These are exact statements even when the first label \(l\) is a nonunit.

The nonzero-event proof uses the source dual gap \(\lambda_1(V^*)>2\sqrt n\). This is cheaply certified by \(\lambda_1(V^*)\ge Q\) whenever \(Q>2\sqrt n\). It is much weaker than the finite-Fejér separation gate.

## 2. A direct weak tail for a difference reading

For each rotation \(\zeta^j w\), the source wrap proof gives, uniformly in the fixed \(b\),
\[
 1-\operatorname{Re}\mathbb E e^{2\pi ihZ_j}
       \le 2h\epsilon\qquad(h\in\mathbb Z_{>0}),
 \tag{2}
\]
where
\[
 Z_j=\frac{a t^{-j}l+b t^j d(w)}q\pmod{\mathbb Z}
\]
is one sample's phase reading. The rotation preserves the coefficient \(\ell^1\)-norm.

Let \(\varphi_h=\mathbb E e^{2\pi ihZ_j}\). The difference of two independent readings, conditional on the same \(b\), has characteristic function \(|\varphi_h|^2\). Since
\[
 1-|\varphi_h|^2\le2(1-\operatorname{Re}\varphi_h),
\]
we get
\[
 1-\mathbb E\cos(2\pi h r_j)\le4h\epsilon.
 \tag{3}
\]
This avoids the extra loss from a triangle union on the two original readings.

For \(0<t\le1/2\), let \(H=\lceil1/t\rceil\). At a circle point at distance at least \(t\) from zero, the average of \(1-\cos(2\pi h z)\), \(1\le h\le H\), is at least \(1/2\). Indeed, the modulus of the average exponential is at most
\[
 \frac1{H|\sin\pi z|}\le\frac1{2Ht}\le\frac12.
\]
Average (3), then divide by this lower bound. Since \(H+1\le1/t+2\le2/t\),
\[
 \Pr[|r_j|\ge t\mid b]
   \le4\epsilon(H+1)\le\frac{8\epsilon}{t}.
 \tag{4}
\]
For \(t>1/2\) the left side is zero, so the displayed upper bound can still be used. No independence between different rotations is asserted or needed.

## 3. A vector-norm quantile without a coordinate union

For every deterministic real vector \(r\) and every \(B>0\),
\[
 {\bf1}_{\sum_j r_j^2>B}
    \le\sum_j\min(1,r_j^2/B).
 \tag{5}
\]
If one coordinate exceeds \(\sqrt B\), the right side is already at least one; otherwise it equals \(\sum_jr_j^2/B\) on the indicated event.

For a nonnegative random variable bounded by one, integrate its tail. Equations (4)–(5) imply
\[
 \begin{split}
 \Pr[q_0(v)>B\mid b]
 &\le\sum_{j<n}\int_0^1
       \Pr[|r_j|>\sqrt{Bs}\mid b]\,ds\\
 &\le\sum_{j<n}\int_0^1
       \frac{8\epsilon}{\sqrt{Bs}}\,ds
 \le\frac{16n\epsilon}{\sqrt B}.
 \end{split}
 \tag{6}
\]
The integral is finite at zero. Replacing a probability bound larger than one by one would only improve it. This proof is uniform in \(b\) and uses no dependence assumptions on the vector coordinates.

Thus, for a rational \(0<\beta<8/25\), the rational squared cap
\[
                   B_v=\left(\frac{16n\bar\epsilon}{\beta}\right)^2
 \tag{7}
\]
has failure probability at most \(\beta\).

The collision proof of Chapter 36 gives
\[
                  \Pr[A l\ne0]\ge\frac8{25}.
 \tag{8}
\]
It applies to these same two samples and to a nonunit first label. Consequently
\[
        \Pr[v\ne0\text{ and }q_0(v)\le B_v]
                 \ge\frac8{25}-\beta.
 \tag{9}
\]
No independence between the nonzero and norm events is assumed.

## 4. The rational weighted paired metric

Construct the actual rank-two module
\[
 L_c=\{(x,y)\in V^2:y-cx\in R\}.
 \tag{10}
\]
Its ordinary length covolume in the unweighted coefficient metric is \(q^{-1}\). Give it the rational positive metric
\[
          q_\rho(x,y)=q_0(x)+\rho q_0(y),\qquad
          \rho=U/B_v>0.
 \tag{11}
\]
There is no field square-root input: \(\rho\) is an ordinary positive rational, and the written Gram is rational. The mark remains an isometry.

On the event in (9), the actual pair \((w,v)\) has squared norm at most
\[
                          E=U+\rho B_v=2U.
 \tag{12}
\]
Scaling the second ordinary \(n\)-dimensional block multiplies length covolume by \(\rho^{n/2}\). Thus the squared normalized determinant of the weighted paired module is
\[
                      g_\rho(L_c)=\frac{\sqrt\rho}{Q}.
 \tag{13}
\]
The complete canonical prefix through squared cutoff \(E\) is proper if
\[
 2U<\frac{\sqrt\rho}{Q}
 \quad\Longleftrightarrow\quad
 2\sqrt{U B_v}<\frac1Q.
 \tag{14}
\]
This is tested entirely rationally by
\[
                         q^2(4U B_v)^n<1.
 \tag{15}
\]
The module has native rank two, so its proper prefix has rank at most one. Complete-prefix retention puts every \(E\)-short pair in it. On (9), it is a nonzero graph \(K(1,T)\) with \(T\ne0\).

The exact original projection is unchanged by the auxiliary weight:
\[
             C=\{x\in V:Tx\in V,\ (T-c)x\in R\}.
 \tag{16}
\]
It is computed by exact saturation and ideal intersections, and is equipped with the original metric \(q_0\), not \(q_\rho\). On capture, \(\mu(C)=\mu(V)\). All miss and vertical branches are paid. Properness of \(C\) alone does not certify capture, and (14) concerns the paired lattice rather than original progress.

## 5. Explicit source-only parameters

Choose a positive dyadic rational \(\eta\) satisfying
\[
 Q^{-1}\le\eta<2Q^{-1}.
\]
Minkowski gives \(\mu(V)\le n/Q^2\), so set
\[
 U=n\eta^2,\qquad \bar\epsilon=n\eta,
 \qquad \beta=1/16.
\]
Then
\[
 B_v=65536n^4\eta^2,\qquad
 \rho=\frac1{65536n^3},\qquad E=2n\eta^2.
 \tag{17}
\]
The exact weighted gate is
\[
                    512n^{5/2}\eta^2<\frac1Q,
 \tag{18}
\]
interpreted through the rational test (15), not through approximate irrational comparisons. A simple sufficient scale is
\[
                              Q>2048n^{5/2}.
 \tag{19}
\]
This also implies \(U<1\) and \(Q>2\sqrt n\), so the centered-first and nonzero-event premises are covered.

The ideal-law nonzero-capture probability is
\[
                          \frac8{25}-\frac1{16}
                            =\frac{103}{400}.
 \tag{20}
\]
Allocate joint Fourier total-variation error \(1/100\), including the common \(b\), and canonical-algorithm recognized failure \(1/100\). The paid probability is at least \(95/400>1/5\). Only two conditional samples are used. The probability that (16) is both proper and first-retaining is not bounded below here.

For comparison, weighting the older coordinate-union cap alone already helps. Its \(B_{\rm old}=294912n^5\eta^2\) gives \(\rho_{\rm old}=1/(294912n^4)\), and gate
\[
                  768\sqrt2\,n^3\eta^2<1/Q.
\]
Its sufficient scale is \(Q>3072\sqrt2\,n^3\). The vector-norm quantile improves this exponent from three to five-halves. It is not merely a change of a hidden constant in the old unweighted threshold.

## 6. Classical line extraction and total costs

The canonical-prefix method at (15) retains the priced fixed-native-rank quantum algorithm. All other exact ideal and matrix operations are classical polynomial bit operations. The metric weight (17) adds only \(O(\log n)\) bits.

Ordinary LLL can replace that canonical computation if the separate stronger gate
\[
                  2^{2n+1}E<g_\rho(L_c)
 \tag{21}
\]
is imposed. In squared form its exact rational test is
\[
           q^2\bigl(2^{4n+2}\,4U B_v\bigr)^n<1.
\]
The last Gram–Schmidt prefix through \(E\) retains all \(E\)-short pairs; each prefix basis vector has squared norm at most \(2^{2n+1}E\). If its marked closure were full rank two, two independent vectors and their rotations would contradict (21) by Hadamard. Saturation therefore gives the same type of original graph candidate (16). No assertion that this line equals the canonical prefix is needed.

A sufficient scale for (21) is
\[
                       Q>2^{2n+1}\,2048n^{5/2}.
 \tag{22}
\]
The binary height remains polynomial in \(n\); no numerical scan up to \(q\) is made. For an entirely classical implementation also impose the Chapter 37 separation certificate. It is automatic from (22) for dyadic n at least eight, and may be added at the two smaller fixed degrees. The one-step candidate algorithm is then fully classical with bounded polynomial cost. At (15) alone, classical Fourier simulation requires its own actual separation certificate; otherwise the original bounded quantum sampler is used. The fixed-rank canonical computation remains separately priced.

All running-time assertions have a fixed polynomial exponent in the original written input height. They do not assume that an arbitrary compiler progression has a member in a desired short interval of \(Q\). The deterministic compiler can exceed a prescribed lower bound; this does not supply a matching upper bound on the resulting scale.

## 7. What is, and is not, an interference window

For the two-sample operation, the bounded classical sampler may use \(\varepsilon=1/200\) and
\[
                         L=1920000n^2.
\]
Its two conditional errors total \(3/400\), and the common \(b\) receives \(1/400\). The universal unary AM–GM dual certificate therefore suffices for classical sampling if
\[
                           Q>3840000n^{5/2}.
 \tag{23}
\]
There is a nonempty numerical interval between the sufficient bounds (19) and (23). This says that the weighted capture theorem does not imply this particular universal separation certificate. It does not prove that a supplied source in that interval actually has interfering aliases.

The exact finite-window alias condition is stronger evidence: there must be a nonzero
\[
              z\in V^*\cap[-2L,2L]^n.
 \tag{24}
\]
A written such \(z\) is an elementary certificate that two frequency tuples collide. Conversely, absence of all such \(z\) is exactly injectivity. The Euclidean gap \(\lambda_1(V^*)>2L\sqrt n\) is only a sufficient way to establish absence. Its failure does not establish (24).

For unary unit taps and \(b\ne0\), each residual \(\delta_i\) in Chapter 37 is nonzero, so every scalar coefficient in the Fejér window is nonzero. A witness (24) then gives an actual collision of nonzero product amplitudes. This is a statement about coherent amplitude collisions, not a proof of a quantitative difference between two output laws after all cross terms are summed.

There is also a significant canonical-source qualification. Suppose the compiler is a scalar map
\[
                V=F^{-1}I,
\]
where \(I\bar I=R\), so the normalized-trace lattice \(I\) is selfdual. Suppose
\[
       a\le |\sigma F|^2\le b\quad\text{at every embedding},
       \qquad \kappa=b/a.
\]
Then \(Q^2=|N(F)|^{2/n}\) and \(V^*=\bar F I\). Hence
\[
                  \lambda_1(V^*)\ge Q\sqrt{\mu(I)/\kappa}.
 \tag{25}
\]
In particular, at the sufficient scale (19), condition
\[
                         \mu(I)/\kappa\ge1875^2
 \tag{26}
\]
already forces the classical separation \(\lambda_1(V^*)>3840000n^{5/2}\). Thus a near-flat scalar compiler on a family with growing linear normalized minimum eventually lies in the classically simulable regime even at the improved weighted scale. This qualification is about that actual scalar presentation. It is not asserted for an arbitrary cyclic ideal, and it does not assert that a measured classical law can never produce useful nonlinear centering.

## 8. The remaining original-progress question

The new norm cap is an attained forward capture bound on the same physical pairs. It improves the sufficient scale and preserves the exact original projection, including nonunit first labels. It gives neither a proper-capture lower bound nor an occupied example with such a lower bound.

At the weighted LLL scale, the earlier actual-pair neutrality theorem remains informative. Since (21) and \(\eta\ge Q^{-1}\) imply
\[
                  Q>2^{2n+1}\,512n^{5/2},
\]
its ideal-law upper bound becomes
\[
 \Pr[\text{proper actual-pair capture}]
       <\frac{\sqrt3}{2}\,n^{1/4}2^{-n}.
 \tag{27}
\]
As before, this concerns one fixed sample pair and actual centered-tag capture. It does not bound accidental first retention with a different second coordinate, nor a different observable. Finite implementation and readout errors are added separately.

At the weaker canonical weighted scale, that old neutrality estimate is generally vacuous. A useful intermediate operation therefore remains possible, but the missing statement is precise: acquire a cyclic source in the required scale range and prove a quantitative probability for a short pair whose exact candidate (16) is proper. Merely showing that a Euclidean separation certificate fails, or merely computing a proper candidate on an unrecognized miss branch, does not establish it.

A concrete next challenge is to give either (i) a written nonzero dual-box relation (24), at a source satisfying (15), together with a lower bound for proper captured pairs under its actual law, or (ii) a proof that nonlinear centering in the classically sampled product law gives such pairs. The latter would not require coherent alias interference at all.

Dependencies: the exact conditional law, nonzero-event estimate and paired projection are in Chapters 36–37 and the reviewed paired-ideal source dff28d2c50d100129ed5059895f03517fdf161c455ebed52baca519857c72a08. The Fejér comparison and bounded classical sampler use reviewed source ee8a2ea58f08efd047f6d8a11f12e4c5880b091419a45edc1bab652844bac3f6. The direct difference tail, vector quantile, weighting and scale comparisons above are derived explicitly here.
