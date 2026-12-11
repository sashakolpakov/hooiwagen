# Weighted Fourier pairs and the original shortest-word problem

Alexander Kolpakov — Advent 2026

Working Chapter 38, 11 December 2026.

[Chapter 36](FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md) constructs an actual pair consisting of an unknown original shortest word and a Fourier-derived tag. A short pair lies in an acquired field line, and that line projects to a computable subideal of the original source. The source word and its tag need not have comparable norms. Giving both coordinates the same weight therefore imposes a stronger determinant condition than necessary.

This chapter balances the two coordinates. It also estimates the squared norm of the entire tag directly, instead of requiring a simultaneous small bound on every coordinate. The resulting sufficient scale is \(q^{1/n}>2048n^{5/2}\). All constants are explicit, the metric is rational, and neither the shortest word nor its label is supplied to the algorithm.

The conclusion remains a one-step acquisition theorem. With a paid constant probability, the output contains a fixed unknown original first. The acquired subideal may be the whole source. A probability of obtaining a **proper** subideal while retaining a first is a further requirement, and is not proved here. [Chapter 37](CLASSICAL_SIMULATION_OF_FOURIER_CARRY_SAMPLING.md) also shows that the measured Fourier distribution can be classical at appropriate scales. We keep that implementation issue separate from original-lattice progress.

## 1. The actual unary source and Fourier pair

Let \(n\ge2\) be dyadic, let \(K=\mathbb Q(\zeta_{2n})\), and put \(R=\mathbb Z[\zeta]\). The coefficient metric is
\[
 q_0(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(x\bar x).
 \tag{38.1}
\]
In the standard power basis this is the ordinary sum of squared coefficients.

The written source is the fractional ideal
\[
 V=R+\mathbb Z\,u/q,\qquad
 u_j\equiv a_*t^j\pmod q,\qquad
 t^n=-1\pmod q,
 \tag{38.2}
\]
where \(q>1\) is odd and \(a_*\) is a unit modulo \(q\). Its length covolume is \(1/q\), and \(V/R\) is cyclic of order \(q\). Write \(\ell:V\to\mathbb Z/q\) for the label relative to the generator \(u/q\), and set
\[
                         Q=q^{1/n}.
\]
This last quantity is convenient for analysis; the algorithm will test its gates by rational arithmetic.

For an integer \(z\), let \([z]_q\) be its representative between \(-(q-1)/2\) and \((q-1)/2\). The centered source word of label \(k\) is \(x(k)=[ku]_q/q\). The geometric residue strings imply that \(S=\|u\|^2/q\) is integral. If
\[
 R(k)=\sum_i u_i\,\operatorname{round}(ku_i/q),
 \qquad D(k)=R(k)-Sk/2\pmod q,
\]
the half in \(D(k)\) means multiplication by \(2^{-1}\bmod q\). The actual conditional law is
\[
 p_b(a)=\left|\frac1q\sum_{k\bmod q}
              \exp\!\left(\frac{2\pi i}{q}(ak+bD(k))\right)\right|^2.
 \tag{38.3}
\]
It is the normalized zero-offset Fourier law already constructed in Chapter 36. We do not replace it by a random-offset mixture.

Fix any shortest nonzero word \(w\in V\). Suppose that a positive rational \(U<1\) bounds \(q_0(w)\). Then \(w\notin R\), since every nonzero integral coefficient word has squared norm at least one. Moreover, each coefficient of \(w\) is centered: subtracting an integral coordinate vector would otherwise shorten it. Thus \(w=x(l)\) for a nonzero label \(l=\ell(w)\). This label can be a nonunit.

Choose uniform \(b\bmod q\), then take two independent conditional samples \(a_0,a_1\) from \(p_b\). Put
\[
 A=a_1-a_0\pmod q,\qquad
 r_j=\frac{[At^{-j}l]_q}{q},\qquad
 v=\sum_{j<n}r_j\zeta^{-j}.
 \tag{38.4}
\]
The algorithm does not know \(l,w\), or \(v\). It knows the sample difference \(A\), which is enough to construct the paired lattice below.

The exact residue identity is
\[
                v\in V,\qquad v-cw\in R,\qquad
                c\equiv A a_*^{-1}\pmod q.
 \tag{38.5}
\]
To see the normalization, rewrite the negative powers in \(qv\) in the ordinary power basis. Its \(i\)-th coefficient modulo \(q\) is \(Al\,t^i\), using \(t^n=-1\) at the signed seam. The corresponding coefficient of \(qw\) is \(l a_*t^i\). Their difference after multiplication by \(c\) is zero modulo \(q\). This proves (38.5) without cancelling \(l\).

In particular, the construction never divides by an unknown first label. The only inverse in \(c\) is that of the supplied unit \(a_*\).

## 2. A weak tail for one difference reading

Write \(\epsilon=\|w\|_1\), and let \(\bar\epsilon\ge\epsilon\) be a known rational bound. The wrap estimate of Chapter 36 says the following. For each rotation \(\zeta^j w\), each fixed \(b\), and every positive integer \(h\), the phase reading
\[
 Z_j=\frac{a t^{-j}l+b t^j d(w)}q\pmod{\mathbb Z}
\]
from one sample satisfies
\[
 1-\operatorname{Re}\mathbb E e^{2\pi i h Z_j}
                         \le2h\epsilon.
 \tag{38.6}
\]
Here \(d(w)=D(l)\), with the same discriminant convention as Chapter 36. The bound comes from telescoping a translation by the centered word; the exceptional wrap fraction is at most its coefficient \(\ell^1\)-norm. Rotation preserves that norm.

Let \(\varphi_h=\mathbb E e^{2\pi i h Z_j}\). Conditional independence of \(a_0,a_1\) gives characteristic function \(|\varphi_h|^2\) for their difference. The common \(b\)-term cancels, leaving \(r_j\) modulo one. Since \(|\varphi_h|\le1\),
\[
 1-|\varphi_h|^2
       \le2(1-\operatorname{Re}\varphi_h),
\]
and therefore
\[
              1-\mathbb E\cos(2\pi h r_j)\le4h\epsilon.
 \tag{38.7}
\]
This is a direct estimate for the difference. It avoids a union bound on two separately centered phase readings.

We turn (38.7) into a tail bound. Let \(0<t\le1/2\), and choose \(H=\lceil1/t\rceil\). If a circle point \(z\) has distance at least \(t\) from zero, the finite geometric sum gives
\[
 \left|\frac1H\sum_{h=1}^H e^{2\pi i h z}\right|
 \le\frac1{H|\sin\pi z|}
 \le\frac1{2Ht}\le\frac12.
\]
Hence the average of \(1-\cos(2\pi h z)\) over these \(h\) is at least \(1/2\). Averaging (38.7) and applying this lower bound yields
\[
 \Pr[|r_j|\ge t\mid b]
     \le4\epsilon(H+1)
     \le\frac{8\epsilon}{t}.
 \tag{38.8}
\]
The last inequality uses \(H+1\le1/t+2\le2/t\). For \(t>1/2\) the left side vanishes, so the same upper bound remains valid. Nothing in this argument assumes independence between different rotations.

## 3. From coordinate tails to the whole tag norm

A simultaneous coordinate bound would pay for the worst coordinate at every rotation. We instead estimate the squared norm directly. For any deterministic real vector \(r\) and \(B>0\),
\[
 {\bf1}_{\sum_j r_j^2>B}
                  \le\sum_j\min(1,r_j^2/B).
 \tag{38.9}
\]
If one coordinate exceeds \(\sqrt B\), one summand on the right is already one. Otherwise the right side equals \(\sum_jr_j^2/B\), which exceeds one on the indicated event.

For a random variable between zero and one, its expectation is the integral of its tail probability. Since the powers \(\zeta^{-j}\) are an orthonormal coefficient basis, \(q_0(v)=\sum_jr_j^2\). Thus (38.8) and (38.9) give
\[
 \begin{aligned}
 \Pr[q_0(v)>B\mid b]
 &\le\sum_{j<n}\int_0^1
       \Pr[|r_j|>\sqrt{Bs}\mid b]\,ds\\
 &\le\sum_{j<n}\int_0^1
                \frac{8\epsilon}{\sqrt{Bs}}\,ds
 \le\frac{16n\epsilon}{\sqrt B}.
 \end{aligned}
 \tag{38.10}
\]
The integrand is integrable at zero. Where the displayed probability estimate exceeds one, replacing it by one would only improve the result. This calculation uses linearity of expectation, not independence of the coordinates.

Choose a rational \(0<\beta<8/25\), and define the rational squared cap
\[
                   B_v=\left(\frac{16n\bar\epsilon}{\beta}\right)^2.
 \tag{38.11}
\]
Then \(q_0(v)\le B_v\) except with probability at most \(\beta\), uniformly in \(b\).

The nonzero-event theorem of Chapter 36, under \(\lambda_1(V^*)>2\sqrt n\), gives
\[
                         \Pr[Al\ne0]\ge8/25.
 \tag{38.12}
\]
It applies to these same two samples, including when \(l\) is a nonunit. The event \(Al\ne0\) is exactly \(v\ne0\). Subtracting the norm-failure event, without any independence assumption, gives
\[
             \Pr[v\ne0,\ q_0(v)\le B_v]\ge8/25-\beta.
 \tag{38.13}
\]

## 4. The actual paired lattice and its balanced metric

From the known sample difference compute \(c\) in (38.5), and construct
\[
                L_c=\{(x,y)\in V^2:y-cx\in R\}.
 \tag{38.14}
\]
This is a written \(R\)-module of native rank two. The map \(V^2\to V/R\), \((x,y)\mapsto y-cx+R\), is onto, regardless of whether \(c\) is a unit. Consequently \(L_c\) has index \(q\) in \(V^2\). Since \(V\) has length covolume \(q^{-1}\), the unweighted length covolume of \(L_c\) is \(q^{-1}\).

Give it the rational metric
\[
 q_\rho(x,y)=q_0(x)+\rho q_0(y),\qquad
                         \rho=U/B_v.
 \tag{38.15}
\]
The weight makes the two known contributions to the pair cap equal:
\[
                q_\rho(w,v)\le U+\rho B_v=2U=:E
 \tag{38.16}
\]
on (38.13). This is balancing of supplied bounds, not optimization using the unknown word.

For clarity, length covolume is the square root of the determinant of a Gram matrix. In an ordinary \(D\)-dimensional lattice its squared normalized determinant is the \(2/D\)-th power of that length covolume. Here \(D=2n\). Weighting the second \(n\)-dimensional block by \(\rho\) multiplies length covolume by \(\rho^{n/2}\). Therefore
\[
            g_\rho(L_c)=\bigl(q^{-1}\rho^{n/2}\bigr)^{1/n}
                        =\frac{\sqrt\rho}{Q}.
 \tag{38.17}
\]
The square root is only a way of expressing the determinant. The actual written Gram is rational; no field square-root input is required.

Use the complete-prefix algorithm proved in [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), with the retention interface of Chapter 36. A complete canonical prefix through squared cutoff \(E\) contains every pair of squared norm at most \(E\). If \(E<g_\rho(L_c)\), that prefix is proper: if all its canonical slopes lay below the cutoff, their determinant average could not exceed it. In native rank two a proper prefix has rank at most one.

The required gate is
\[
 2U<\frac{\sqrt{U/B_v}}Q
 \quad\Longleftrightarrow\quad
                   2\sqrt{UB_v}<Q^{-1}.
 \tag{38.18}
\]
Its exact rational test is
\[
                         q^2(4UB_v)^n<1.
 \tag{38.19}
\]
Thus neither the \(n\)-th root \(Q\) nor an approximate comparison of real determinants is part of the input.

On (38.13), the proper prefix contains \((w,v)\) with both coordinates nonzero. Its span is therefore a graph \(K(1,T)\) with \(T\ne0\). The multiplier \(T\) is computed from a written direction of this line. Empty, vertical and other rejected branches are processed at the same bounded cost.

## 5. Returning to the original metric

Saturating the field line in the actual module \(L_c\) gives
\[
 L_c\cap K(1,T)=\{(x,Tx):x\in C\},\qquad
 C=\{x\in V:Tx\in V,\ (T-c)x\in R\}.
 \tag{38.20}
\]
The ideal \(C\) is computed by exact intersections or integer normal forms. Its metric is the original \(q_0\), not the weighted graph metric. On the capture event it contains \(w\), and since \(C\subseteq V\),
\[
                              \mu(C)=\mu(V).
 \tag{38.21}
\]

The following distinctions are essential. The algorithm can test membership, equality \(C=V\), and the index \(J=[V:C]\). It does not thereby test whether the unknown first was captured. A proper ideal obtained on a miss branch may omit every first. Conversely, a successfully captured pair can give \(C=V\).

As already proved in Chapter 36, the exact original determinant change is
\[
                         g(C)=g(V)J^{2/n}.
 \tag{38.22}
\]
On a genuine hit this improves the normalized original minimum by that measured factor. The bound \(J\le n^{n/2}\) also holds on every hit: ideal integrality and AM--GM give \(q_0(w)\ge g(C)\), whereas Minkowski gives \(\mu(V)\le n g(V)\). This is a bound on the index and its encoding, not permission to enumerate all its cosets.

No label-unit hypothesis was used in (38.20)--(38.22). In particular, we must not infer \(C=V\) from \(T\in R\) merely by cancelling the first label. The implication \(C=V\Rightarrow T\in R\) always holds; its converse on a captured pair needs the additional congruence on all of \(V\), or the unit-label argument supplied in Chapter 36.

Repeating trials gives more candidate ideals, each with exact membership data. It does not justify intersecting candidates from different trials: their capture events need not protect the same first. Nor does postselecting proper candidates preserve the unconditional capture probability. A recursive original solver needs a separately proved progress and retention argument.

## 6. Explicit parameters and success probability

Choose a positive dyadic rational \(\eta\) such that
\[
                       Q^{-1}\le\eta<2Q^{-1}.
\]
Integer powering comparisons find such a number at polynomial written cost. Minkowski and Cauchy--Schwarz give
\[
 \mu(V)\le n/Q^2,\qquad
 \|w\|_1\le\sqrt n\,\|w\|,
\]
so take
\[
 U=n\eta^2,\qquad \bar\epsilon=n\eta,\qquad \beta=1/16.
\]
The resulting values are
\[
 B_v=65536n^4\eta^2,\qquad
 \rho=\frac1{65536n^3},\qquad E=2n\eta^2.
 \tag{38.23}
\]
Equation (38.18) becomes
\[
                       512n^{5/2}\eta^2<Q^{-1}.
 \tag{38.24}
\]
It is still tested by (38.19). The simpler sufficient bound
\[
                             Q>2048n^{5/2}
 \tag{38.25}
\]
follows from \(\eta<2/Q\). It also gives \(U<1\) and \(Q>2\sqrt n\), covering the premises used above. In fact the exact gate alone covers them: \(\eta\ge Q^{-1}\) in (38.24) forces \(Q>512n^{5/2}\), and the same inequality gives \(U<1/(512n^{3/2}Q)<1\). The dual lower bound \(\lambda_1(V^*)\ge Q\) is the unary ideal AM--GM estimate proved in Chapter 37.

The ideal-law probability of nonzero capture is
\[
                       \frac8{25}-\frac1{16}=\frac{103}{400}.
\]
Allocate total variation at most \(1/100\) to the joint sampling of \(b,a_0,a_1\), and recognized canonical-algorithm failure at most \(1/100\). The paid capture probability is then at least
\[
                             \frac{95}{400}>\frac15.
 \tag{38.26}
\]
The statement holds for any fixed original first; it does not require the algorithm to name that first before sampling.

**One-step theorem.** On a written unary cyclic source satisfying the exact gate (38.19) with parameters (38.23), the bounded computation outputs exact original candidates such that, with probability at least (38.26), one candidate is obtained from a nonzero actual tag pair of the fixed first and retains that first. The native rank of the canonical query is two. No lower bound is asserted for the joint event that this capture occurs and \(C\ne V\).

For comparison, balancing the older coordinate-union bound \(B_{\mathrm{old}}=294912n^5\eta^2\) would give \(\rho_{\mathrm{old}}=1/(294912n^4)\) and sufficient scale \(Q>3072\sqrt2\,n^3\). The whole-vector quantile improves the sufficient power from three to five-halves.

## 7. Classical line extraction and written costs

A separate stronger gate lets ordinary LLL replace the canonical query:
\[
                    2^{2n+1}E<g_\rho(L_c).
 \tag{38.27}
\]
Its rational test is
\[
                    q^2\bigl(2^{4n+2}\,4UB_v\bigr)^n<1.
 \tag{38.28}
\]
Here is the relevant short-prefix argument. Compute an ordinary \(3/4\)-LLL basis of the rational weighted lattice in dimension \(2n\). Let \(k\) be the last Gram--Schmidt index whose squared length is at most \(E\). Every vector of squared norm at most \(E\) belongs to the span of the first \(k\) basis vectors: its last nonzero integral basis coefficient contributes at least the corresponding squared Gram--Schmidt length.

LLL's consecutive Gram--Schmidt inequality and size reduction bound the squared norm of every vector in this prefix basis by \(2^{2n+1}E\). If their \(K\)-span had rank two, two \(K\)-independent prefix vectors and their marked rotations would generate a full sublattice of \(L_c\). Hadamard would then give
\[
                            g_\rho(L_c)\le2^{2n+1}E,
\]
contrary to (38.27). The marked closure is therefore a line on every captured nonzero-pair event. Its saturation yields (38.20). It need not equal the canonical prefix; its retention and rank properties suffice.

A sufficient scale for this version is
\[
                       Q>2^{2n+1}\,2048n^{5/2}.
 \tag{38.29}
\]
The additional required binary height is polynomial in \(n\). No algorithm enumerates to the numerical value of \(q\).

All exact module construction, rational Gram arithmetic, saturation, ideal intersection, index computation and LLL work is classical polynomial in the written data. The weight in (38.23) adds only \(O(\log n)\) bits. At (38.19) the canonical computation retains its previously proved fixed-native-rank quasipolynomial cost, with a fixed polynomial exponent in original bit length. Every false or vertical trial is included.

The bounded quantum Fourier circuit of Chapter 36 implements the joint law when no classical certificate is used. For an entirely classical version, also require the actual separation certificate of Chapter 37. The sufficient scale (38.29) implies the numerical certificate below for dyadic \(n\ge8\); it can be imposed separately at the two smaller fixed degrees. The resulting one-step candidate computation is classical polynomial time.

These statements do not assume that a compiler can place \(Q\) in a specified short interval. The deterministic compiler can exceed a prescribed lower bound at polynomial written cost. That does not give a matching upper bound on its attained scale.

## 8. Classical sampling and actual frequency collisions

For the two-sample operation, use the Chapter 37 sampler with \(\varepsilon=1/200\) and
\[
                           L=1920000n^2.
\]
Its analytical error per conditional sample is at most \(\varepsilon/2\); take numerical error at most \(\varepsilon/4\). Two conditional samples then contribute \(3/400\). An additional \(1/400\) for the common \(b\) gives the joint \(1/100\) allowance used in (38.26).

The AM--GM dual certificate \(\lambda_1(V^*)\ge Q\) makes the required finite-frequency injection hold under
\[
                           Q>3840000n^{5/2}.
 \tag{38.30}
\]
The bounds (38.25) and (38.30) leave a nonempty numerical interval. This only says that weighted capture does not imply this particular universal separation certificate. It does not exhibit an attained source with interfering aliases in that interval.

The exact collision criterion is a nonzero vector
\[
                       z\in V^*\cap[-2L,2L]^n.
 \tag{38.31}
\]
Indeed, two frequency tuples in \([-L,L]^n\) give the same syndrome precisely when their difference belongs to \(V^*\). Every integral vector in the larger box is a difference of two such tuples. A written \(z\) is consequently a directly checkable collision certificate. Failure of the stronger Euclidean inequality \(\lambda_1(V^*)>2L\sqrt n\) is not itself such a certificate.

For unit taps and \(b\ne0\bmod q\), each residual \(\delta_i=bu_i/q-h_i\) in the Fejér construction is nonintegral. Thus every scalar coefficient in its retained window is nonzero. A witness (38.31) gives a collision of nonzero product amplitudes. Cross terms may still cancel after summation, so this does not by itself quantify a difference between two probability laws or yield a useful original pair.

There is an additional qualification for canonical sources. Suppose the actual scalar compiler has
\[
 V=F^{-1}I,\qquad I\bar I=R,\qquad
 a\le|\sigma F|^2\le b\ \text{at every embedding},\qquad
 \kappa=b/a.
\]
Then \(I\) is selfdual in the normalized trace metric, \(Q^2=|N(F)|^{2/n}\), and \(V^*=\bar F I\). Since \(a\ge Q^2/\kappa\),
\[
                      \lambda_1(V^*)\ge Q\sqrt{\mu(I)/\kappa}.
 \tag{38.32}
\]
At the sufficient scale (38.25), the condition
\[
                             \mu(I)/\kappa\ge1875^2
 \tag{38.33}
\]
already implies the classical separation bound \(3840000n^{5/2}\). This uses the exact ratio \(3840000/2048=1875\).

A near-flat scalar compiler on a family with growing linear normalized minimum therefore eventually lies in this classically simulable regime even at the improved sufficient scale. This conclusion concerns that actual scalar presentation. It neither applies automatically to every cyclic ideal nor excludes useful nonlinear centering in a classically sampled law.

## 9. The actual-pair neutrality bound and the remaining step

Chapter 37 proves, for the ideal zero-offset law and one fixed pair of conditional samples,
\[
 \Pr[\text{some first's actual pair is captured and }C\ne V]
 \le\min\!\left(1,\frac{16\sqrt3\,n^{3/2}}{\sqrt Q}\right).
 \tag{38.34}
\]
Its comparison model has an integral multiplier that agrees with the centered tag throughout the entire first ball. Consequently the bound is simultaneous over all firsts and needs no union bound on their number. It applies to either correct line reader used here.

The weighted LLL gate (38.27), together with \(\eta\ge Q^{-1}\), forces
\[
                         Q>2^{2n+1}\,512n^{5/2}.
\]
Substituting in (38.34) gives
\[
 \Pr[\text{proper actual-pair capture}]
                  <\frac{\sqrt3}{2}\,n^{1/4}2^{-n}.
 \tag{38.35}
\]
Declared implementation and readout errors are added separately. This estimate concerns actual centered-tag capture. A candidate may retain a first through a different second coordinate outside the protected graph cap; such accidental retention is not bounded by (38.35). Alternative observables and arbitrary coherent continuations are also outside this comparison.

At the weaker weighted canonical scale, the same upper bound is generally vacuous. A useful intermediate operation remains possible. The missing claim is precise: acquire an actual cyclic source at an appropriate scale and prove a sufficiently large probability that its short captured pair has a **proper** exact candidate (38.20). Neither failure of a Euclidean gap certificate nor properness on an unrecognized miss branch supplies that claim.

One possible next result would combine a written dual-box relation (38.31), a passing weighted gate, and a lower bound on proper captured pairs under the actual law. Another could prove such pairs arise from nonlinear centering even in the classically sampled product law. The latter would require no coherent alias interference.

The coefficient equation and the original ideal can both be computed. The unresolved step is useful original-minimum progress with a charged probability, not an uncertainty between acquiring coefficients and reading their consequences.

## 10. Provenance and dependencies

This chapter adapts the fully reviewed analytical note [Weighted paired Fourier quantiles at an intermediate scale](../../research-audits/global-unconditional-audit-2026-12-06/WEIGHTED_PAIRED_FOURIER_QUANTILES.md), source SHA256 453606f9912f29fe8355c5d076457beea5426a190b288390c1d36525ba30d4bb.

Chapter 36 supplies the exact conditional law, wrap and collision estimates, actual paired module, original projection and measured-index facts. Chapter 37 supplies the finite Fejér sampler and actual-pair neutrality theorem. Chapter 31 supplies the certified canonical algorithm; it is not an unproved shortest-vector oracle. The new estimates developed here are the direct difference tail, its whole-vector integration, the balanced metric and their resulting scale comparisons.

No mathematical program, numerical experiment, test or build was used in this derivation.
