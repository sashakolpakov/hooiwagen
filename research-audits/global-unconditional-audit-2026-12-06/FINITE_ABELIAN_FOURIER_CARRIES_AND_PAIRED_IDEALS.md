# Fourier carries on a finite abelian ideal quotient

Alexander Kolpakov — Advent 2026

Analytical proof note · 11 December 2026

The cyclic additive quotient in Chapters 36–37 is unnecessary for the unary paired construction. The input below has an arbitrary finite abelian group of labels. Smith normal form supplies its Fourier circuit, an explicit integral selfdual ideal supplies the carry phase, and every sampled label difference supplies a rank-two pair lattice of the same determinant. No first label is assumed to be a unit. The general nonzero-tag constant is \(8/27\), rather than \(8/25\): an odd residue characteristic can be \(3\) even when the corresponding residue-field size is large.

This is a forward operation on a supplied ideal presentation and a measured physical cap. Acquisition of a presentation retaining an original minimum is a separate interface, made explicit in Section 7. No probability of a proper original cut, recursive descent, or exact-SVP conclusion is asserted.

## 1. Actual ideals and the split discriminant module

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta]\), with the orthonormal coefficient metric
\[
 \langle x,y\rangle=\frac1n\operatorname{Tr}(x\bar y),\qquad
 q_0(x)=\langle x,x\rangle .
\]
Let \(\mathfrak A\) be a written nonzero integral ideal satisfying
\[
 \mathfrak A+\overline{\mathfrak A}=R,\qquad
 D=N\mathfrak A>1.
 \tag{1}
\]
Define the actual fractional ideals
\[
 V=\mathfrak A^{-1},\qquad
 V^*=\overline{\mathfrak A},\qquad
 W=\overline{\mathfrak A}\mathfrak A^{-1}.
 \tag{2}
\]
The formula for \(V^*\) uses the normalized trace pairing, for which \(R\) is selfdual. The power-basis covolumes are
\[
 \det V=D^{-1},\qquad \det W=1.
 \tag{3}
\]
Moreover \(W\bar W=R\), so \(W\) is an actual integral selfdual lattice in this metric. The coprimality in (1) gives
\[
 R+W=V,\qquad R\cap W=\overline{\mathfrak A}.
 \tag{4}
\]
For example, multiply the sum and intersection by \(\mathfrak A\), and use
\(\mathfrak A\cap\overline{\mathfrak A}=\mathfrak A\overline{\mathfrak A}\).

The prime over \(2\) is fixed by conjugation. It cannot divide \(\mathfrak A\), by (1); hence \(D\) is odd. Put
\[
 H=V/R,\qquad B=R/\overline{\mathfrak A}.
 \tag{5}
\]
Both groups have order \(D\). The pairing
\[
 \lambda:H\times B\longrightarrow\mathbb Q/\mathbb Z,\qquad
 \lambda(h,c)=\langle \widetilde h,\widetilde c\rangle\bmod\mathbb Z
 \tag{6}
\]
is well defined and perfect. Here \(\widetilde h\in V\) and
\(\widetilde c\in R\) are arbitrary lifts. Its perfection follows from
\(V^*=\overline{\mathfrak A}\) and \(R^*=R\). Thus \(B\) is the character group of \(H\), with character \(h\mapsto e^{2\pi i\lambda(h,c)}\).

One need not trivialize \(H\) as a cyclic \(R/\mathfrak A\)-module. Its ordinary additive group may have many invariant factors; all constructions below use its actual Smith coordinates and the perfect pairing (6).

## 2. A source-computable carry phase

Compute \(a\in\mathfrak A\) with \(a\equiv1\bmod\overline{\mathfrak A}\), using an exact ideal sum decomposition. For \(v\in V\), define
\[
 \ell(v)=v\bmod R,\qquad
 d(v)=-av\bmod\overline{\mathfrak A}\in B .
 \tag{7}
\]
This is well defined because \(aV\subset R\). The map \(d\) is additive and \(R\)-linear, and on \(R\) it is simply minus reduction modulo \(\overline{\mathfrak A}\).

Equations (4) give the split discriminant coordinates
\[
 V/\overline{\mathfrak A}\simeq H\oplus B,\qquad
 v\longmapsto(\ell(v),d(v)).
 \tag{8}
\]
Its kernel is \(\overline{\mathfrak A}\). To see the split directly, write
\(v=av+(1-a)v\), with the first term in \(R\) and the second in \(W\). The sign in (7) makes
\[
 q_0(v)\equiv-2\lambda(\ell(v),d(v))\pmod{\mathbb Z}.
 \tag{9}
\]
Indeed the two summands belong to integral isotropic axes modulo the common dual lattice. The corresponding bilinear congruence is
\[
 \langle v,v'\rangle\equiv
  -\lambda(\ell(v),d(v'))-\lambda(\ell(v'),d(v))
                                                   \pmod{\mathbb Z}.
 \tag{10}
\]
It can also be checked by directly expanding the two summands; no division of a quadratic congruence by \(2\) is needed. Multiplication by \(\zeta\) acts on both coordinates by multiplication by \(\zeta\). The pairing obeys
\(\lambda(\zeta h,c)=\lambda(h,\zeta^{-1}c)\).

Let \(x(h)\) be the coefficientwise centered representative of \(h\in H\). All denominators are odd, so there are no half-integer ties. Define
\[
                         \mathcal D(h)=d(x(h)).
 \tag{11}
\]
For a known \(b\in H\), prepare the normalized state
\[
 |f_b\rangle=D^{-1/2}\sum_{h\in H}
           e^{2\pi i\lambda(b,\mathcal D(h))}|h\rangle .
 \tag{12}
\]
This is a direct preparation of a phase on a known finite group, not postselection of a prescribed \(b\).

The phase also has the useful physical formula
\[
 e^{2\pi i\lambda(b,\mathcal D(h))}
       =\exp\!\left(-2\pi i\langle\bar a\,\widetilde b,x(h)\rangle\right),
 \qquad \widetilde b\in V.
 \tag{13}
\]
The vector \(\bar a\,\widetilde b\) belongs to \(W\): \(\bar a\in\overline{\mathfrak A}\). Changing the lift \(\widetilde b\) changes that vector by an element of \(V^*\), so the phase is unchanged. Formula (13) follows from (7) and the normalized Hermitian pairing.

Apply the plus-sign Fourier transform of \(H\), using (6) to name its output by \(c\in B\). The actual conditional law is
\[
 p_b(c)=D^{-2}\left|
    \sum_{h\in H}
      e^{2\pi i(\lambda(h,c)+\lambda(b,\mathcal D(h)))}
                         \right|^2 .
 \tag{14}
\]
Its total mass is one. Choose \(b\) uniformly in \(H\), and take two samples
\(c_0,c_1\) independently conditional on this same \(b\). Put
\(\Delta=c_1-c_0\in B\), choose an integral lift \(d_\Delta\in R\), and set
\[
                         c=\overline{d_\Delta}\bmod\mathfrak A.
 \tag{15}
\]
All later constructions are independent of the chosen lift.

## 3. Fixed-word smallness without unit labels

Let a protected nonzero word \(x\in V\) obey
\[
                q_0(x)\le n\eta^2<1
 \tag{16}
\]
for a supplied positive rational \(\eta\). We use the gate (19) below throughout this argument. It implies the stronger bound \(n\eta^2<1/4\), so every protected word is coefficientwise centered and equals \(x(h_0)\). Also \(h_0=\ell(x)\ne0\), since a nonzero word of \(R\) has norm at least one. This centering assertion therefore applies to the original-word cap in Section 7, without assuming that its words are coefficient-metric minima.

For a coordinate \(i\), the image of \(H\) under the \(i\)-th coefficient modulo \(\mathbb Z\) is a cyclic grid of some odd order \(q_i\). A uniform \(h\in H\) gives the uniform marginal on this grid. The increment \(x_i(h_0)\) belongs to the same grid, so adding it wraps with probability exactly \(|x_i(h_0)|\). No independence of coordinates is required.

If no coordinate wraps when adding \(h_0\), then
\[
 x(h+h_0)=x(h)+x,\qquad
 \mathcal D(h+h_0)-\mathcal D(h)=d(x).
 \tag{17}
\]
More generally the difference is \(d(x)+e(h,h_0)\), where \(e(h,h_0)\in R\) is the signed coefficient-wrap vector. This sign follows from \(d(e)=-e\).

Fourier orthogonality gives the same characteristic-function identity as in the cyclic case. Telescoping \(j\) additions and averaging \(1-\cos(2\pi jz)\) for
\(1\le j\le\lceil1/\tau\rceil\) proves, for every fixed \(b\),
\[
 \Pr_{c_s\sim p_b}
 \left[\operatorname{dist}\big(
     \lambda(h_0,c_s)+\lambda(b,d(x)),\mathbb Z\big)
                         \ge\tau\right]
                  \le4\|x\|_1/\tau.
 \tag{18}
\]
Apply this to both samples and to all \(n\) rotations \(\zeta^j x\). Since
\(\|x\|_1\le n\eta\), choose
\[
             \tau=128n^2\eta,\qquad \tau<1/4.
 \tag{19}
\]
The union failure probability is at most \(1/16\). Subtracting the two sampled readings cancels their common \(b\)-term.

For any \(x\in V\), define the actual centered field tag
\[
 y_\Delta(x)=\sum_{j=0}^{n-1}
       \left[\lambda(\zeta^j\ell(x),\Delta)\right]_{\mathbb R/\mathbb Z}
                                      \zeta^{-j},
 \tag{20}
\]
where the scalar representative is in \((-1/2,1/2)\). These are rational coefficients of odd denominator. The orthonormal power-basis identity gives
\[
                     y_\Delta(x)\equiv cx\pmod R.
 \tag{21}
\]
For example, before centering, the sum of the coefficients
\(\langle \zeta^j x,d_\Delta\rangle\zeta^{-j}\) is \(x\overline{d_\Delta}\).
Thus \(y_\Delta(x)\in V\) exactly. On the successful event from (18),
\[
                       q_0(y_\Delta(x))\le4n\tau^2.
 \tag{22}
\]
The tag commutes with root rotation because coefficientwise centering commutes with the signed cyclic shift.

## 4. Nonzeroness and the general constant

Suppose the written input certifies
\[
                       \lambda_1(V^*)>2\sqrt n.
 \tag{23}
\]
For ideals (2), a sufficient certificate is \(D^{1/n}>2\sqrt n\):
every nonzero \(z\in\overline{\mathfrak A}\) has
\(|N_{K/\mathbb Q}(z)|\ge D\), and AM–GM gives
\(q_0(z)\ge D^{2/n}\).

Let \(d_0\) be the additive order of the nonzero label \(h_0\). Parseval on its cyclic subgroup shows that the collision probability of
\(\lambda(h_0,c_s)\), conditional on \(b\), is
\[
 d_0^{-1}\sum_{j<d_0}
 \left|\mathbb E_{h\in H}
 e^{2\pi i\lambda(b,\mathcal D(h)-\mathcal D(h+jh_0))}\right|^2 .
 \tag{24}
\]
Averaging the uniform \(b\in H\) forces equality of the two carry increments in \(B\), by the perfect pairing. Their wrap-pattern difference belongs to
\(\overline{\mathfrak A}=V^*\) and has norm at most \(\sqrt n\). Condition (23) therefore forces equality of the literal wrap patterns.

Some coefficient of \(h_0\) is nonzero modulo \(\mathbb Z\). Its additive order \(d_i\) is an odd divisor of \(d_0\), and hence \(d_i\ge3\). As \(j\) ranges modulo \(d_0\), this coordinate of \(x(jh_0)\) repeats the centered \(d_i\)-grid. Its Bernoulli wrap-indicator collision average is
\[
 \frac23+\frac1{3d_i^2}.
 \]
Consequently
\[
 \Pr[\lambda(h_0,\Delta)\ne0]\ge
            \frac{1-d_i^{-2}}3\ge\frac8{27}.
 \tag{25}
\]
The chosen nonzero coordinate is used only in the proof. Neither it nor any unit generator of the unknown first label is guessed.

The event in (25) already makes the zeroth coefficient of (20) nonzero. Subtracting the smallness failure \(1/16\) proves
\[
 \Pr[0\ne y_\Delta(x),\ q_0(y_\Delta(x))\le4n\tau^2]
                      \ge\frac{101}{432}.
 \tag{26}
\]
If one separately knows that every rational prime below \(\mathfrak A\) is at least \(2n+1\), the stronger \(8/25\) and \(103/400\) constants return. The norm bound on prime ideals alone does not justify that stronger statement.

## 5. An actual paired module and its original projection

For the sampled \(c\in R/\mathfrak A\), form
\[
 \mathcal L_c=\{(x,y)\in V^2:y-cx\in R\}.
 \tag{27}
\]
The map \(V^2\to V/R\), \((x,y)\mapsto y-cx\bmod R\), is onto through its second coordinate, for every \(c\). Thus
\[
 [V^2:\mathcal L_c]=D,\qquad
 \det\mathcal L_c=D^{-1},\qquad
 g(\mathcal L_c)=D^{-1/n}.
 \tag{28}
\]
Here the last quantity is squared normalized determinant in ordinary dimension \(2n\). No label or sampled multiplier is inverted.

Give this actual rank-two module the coefficient sum metric and let
\[
                 E=n\eta^2+4n\tau^2.
 \]
Require the strict, exactly checkable gate
\[
                       DE^n<1.
 \tag{29}
\]
The complete canonical prefix through squared cutoff \(E\) is proper, of native rank at most one, and contains every vector of squared norm at most \(E\). This is the complete-prefix retention theorem of Chapters 31 and 36, applied to the actual lattice (27). On (26), it contains the actual nonzero pair
\((x,y_\Delta(x))\), with both coordinates nonzero.

If the returned prefix is zero or vertical, record a miss. Otherwise its field span is \(K(1,T)\), and exact saturation and projection give
\[
 C=\{x\in V:Tx\in V,\ (T-c)x\in R\}.
 \tag{30}
\]
This is a computed fractional ideal contained in \(V\), with the unchanged original coefficient metric. On a capture it contains the protected word. All intersections, indices and field-line extractions are exact HNF and field arithmetic.

An overall total-variation allowance \(1/100\) for the common \(b\) and conditional Fourier samples, and a recognized canonical failure allowance \(1/100\), retain a capture probability greater than \(1/5\), since
\[
                       101/432-1/50>1/5.
 \tag{31}
\]
Every successful prefix is correct for its actual sampled module; capture is not recognized. Under the stronger gate
\[
                         2^{2n+1}E<D^{-1/n},
 \tag{32}
\]
the ordinary LLL short-prefix lemma supplies the field line classically. This gate is distinct from (29).

The unit-label issue affects only further properness interpretations. Always
\[
 C=V\quad\Longleftrightarrow\quad T\in R
                       \ \hbox{and}\ T-c\in\mathfrak A.
 \tag{33}
\]
Indeed \(\operatorname{End}_R(V)=R\) and \((R:V)=\mathfrak A\).
For a single \(x\in V\), put \(\mathfrak C_x=(x)\mathfrak A\), an integral ideal. Its actual label annihilator is
\[
 \operatorname{Ann}_R(\ell(x))
       =(R:x)\cap R
       =\mathfrak A/(\mathfrak A+\mathfrak C_x).
 \tag{34}
\]
This follows prime by prime from the valuation
\(\max(v_{\mathfrak p}\mathfrak A-v_{\mathfrak p}\mathfrak C_x,0)\).
If a captured \(T\) is integral, the single pair only forces \(T-c\) into (34). To infer \(T-c\in\mathfrak A\) from that membership alone, the annihilator must equal \(\mathfrak A\), equivalently the additional generator-label condition
\(\mathfrak A+\mathfrak C_x=R\). A particular multiplier may satisfy the stronger congruence even when the label is not a generator. None of (18), (26), (28), or retention in (30) uses the generator-label condition.

There is no lower bound here on the probability that \(C\) is proper. Nor is iteration automatically paid: capture is unrecognized, and a tree of candidate ideals may grow.

## 6. Classical measured-law sampling at a separately certified scale

Chapter 37 extends directly to (13), without a cyclic additive label. For a fixed \(b\), put
\(\gamma=\bar a\,\widetilde b\in K\), and write its coefficient coordinates as
\(\gamma_i=h_i+\delta_i\), with \(h_i\in\mathbb Z\) and
\(|\delta_i|\le1/2\). The phase in (13) is the exact character of \(-h\in R\), times
\[
                   \prod_i\exp(-2\pi i\delta_i x_i(h')),\qquad h'\in H.
 \]
The \(i\)-th coordinate of a uniform \(h'\) is uniform on a cyclic grid of order \(q_i\). Its Fejér coefficients are exactly the finite Dirichlet coefficients from Chapter 37 on that grid. The vector \(q_i e_i\) belongs to \(V^*=\overline{\mathfrak A}\).

Under the separate certificate
\[
                        \lambda_1(V^*)>2L\sqrt n,
 \tag{35}
\]
the map from frequency tuples \(e\in[-L,L]^n\cap\mathbb Z^n\) to their class in
\(R/\overline{\mathfrak A}\) is injective. The phase-vector error is at most
\(\sqrt3 n/\sqrt L\), and normalized measurement error at most
\(2\sqrt3 n/\sqrt L\), exactly as in Chapter 37. The normalized approximate law therefore consists of independent scalar draws, followed by the output class
\[
                           c_{\rm out}=h-e
                                      \pmod{\overline{\mathfrak A}}.
 \tag{36}
\]
For \(L\ge48n^2/\epsilon^2\), all the finite weight and common-parameter sampling budgets of that chapter apply. The cost is polynomial in \(n,L\), original written bits, and accuracy bits; it is not a numerical scan over \(D\).

This simulates the measured zero-offset law. It does not classically reproduce its pure state or an arbitrary coherent continuation. The condition (35) is not silently inferred from an unrelated cutoff. The ideal bound
\(\lambda_1(V^*)\ge D^{1/n}\) is a directly usable sufficient certificate.

The same analysis-only comparison also describes the earlier neutrality mechanism for general \(H\). Two comparison outputs differ by an ordinary integral coefficient vector \(z=e_0-e_1\); their multiplier is \(\bar z\in R\) and has exactly the congruence \(c\) in (15). If
\(2L\sqrt n\,\sqrt U<1/2\), their centered tags equal \(\bar z x\) on the entire coefficient cap \(q_0(x)\le U\). Thus a captured actual pair in that comparison model has \(C=V\), without any unit-label hypothesis. This is an analysis consequence at its stated window and cap, not an additional source of a proper cut.

## 7. Original minima, acquisition, and all written costs

For the original-input interface, let \(I\) be a fractional ideal and \(\alpha\in K^+\) be totally positive, with
\[
                         \alpha I\bar I=R.
 \]
A supplied \(F\in I\setminus\{0\}\) gives
\[
 \mathfrak A=(F)I^{-1},\qquad
 V=F^{-1}I,\qquad
 \beta=\alpha F\bar F,\qquad
 q_\alpha(Fx)=q_\beta(x).
 \tag{37}
\]
Require and check (1). Multiplication by an arbitrary \(F\) need not preserve coefficient minima. Instead protect the preimages of the actual original minima: the original integral unimodular metric has minimum at most \(n\). If a certified rational lower bound on every embedding of \(\beta\) gives
\[
                          \min_\sigma\beta_\sigma\ge\eta^{-2},
 \tag{38}
\]
then every such preimage has \(q_0(x)\le n\eta^2\), exactly the cap used above. The gates (19), (23), and (29) are checked on these actual data. In particular (19) makes the protected words coefficientwise centered. On a capture the computed ideal \(FC\subset I\), equipped with the original weight \(\alpha\), retains an original first.

One has
\[
 \operatorname{GM}_\sigma(\beta_\sigma)=D^{2/n}.
 \]
Thus an input-derived nearly flat \(\sqrt\alpha F\), if acquired, makes (38) quantitatively comparable to the determinant scale. The existence and cost of such a supplier, while maintaining (1), is not proved in this note. In particular no minimum-retention conclusion is obtained merely by identifying \(V\) with \(F^{-1}I\) and forgetting its transported weight.

All ideal inverses, sums, intersections, conjugates and CRT decomposition \(a\) use actual HNF presentations. The groups \(H\) and \(B\), their perfect pairing, their root action, and the coordinate grid orders are computed by integer linear algebra and Smith normal form. One may use at most \(n\) cyclic invariant factors. Their total logarithmic size is \(\log D\). A Fourier transform on \(H\) is a tensor product of the known finite cyclic Fourier transforms, followed by the exact pairing-based relabeling to \(B\). Direct uniform preparation and phase evaluation have polynomial cost in original written bits and requested accuracy; factoring \(D\) is unnecessary.

The canonical call has native rank two, so its proved quantum cost is strict quasipolynomial in \(n\) times a polynomial of fixed exponent in the original height. Under (32), that readout is classical polynomial bit time. Under (35), measured Fourier sampling is classical as well. Every false sampled branch has the same bounded cost. There is no search over \(D\) labels or over a source index.

Measured candidate indices can be checked without enumerating quotient classes. If \(C\) contains a protected word of coefficient squared norm at most \(U\), AM–GM gives
\[
                         [V:C]\le D\,U^{n/2}.
 \tag{39}
\]
For a retained original first in the weighted unimodular interface (37), the sharper original-metric bound is \([V:C]\le n^{n/2}\). These are safe rejection bounds, not progress lower bounds.

## 8. Provenance and exact scope

The two operative published chapters were read directly:

* [Chapter 36, Fourier carry sampling and equations on an original minimum](../../manuscript/advent-2026-working/FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md).
* [Chapter 37, Classical sampling of Fourier carry laws](../../manuscript/advent-2026-working/CLASSICAL_SIMULATION_OF_FOURIER_CARRY_SAMPLING.md), publication SHA-256 72a9e61697f80226ea40613c419b27cd23ca2577137ae6d70e1c7d45673cc6d5.

The new points are the actual split ideal discriminant module, its source-computable finite-abelian carry phase, the general \(8/27\) collision bound, the paired determinant independent of nonunit labels, and the exact annihilator qualification. The normalized forward operation retains any protected original minimum with the stated paid probability. It does not select a useful proper original ideal or solve exact SVP. The separate deterministic acquisition of suitable \(F\) and cap certificates is not assumed for free.

No mathematical program, numerical experiment, test or build was used in this derivation.
