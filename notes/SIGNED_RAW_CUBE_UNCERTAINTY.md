# Signed guards on rounded block cubes

On a genuine block-sign chart write the raw linear reading as \(X=\sum_i b_i\epsilon_i\) on \(\epsilon_i\in\{-1,1\}\). Its affine shift is arbitrary. The \(b_i\) may be normalized by any common positive scale. Put \(S=\sum_i b_i^2\) and \(M=\max_i b_i^2\), and assume \(S>0\). An amplitude \(F\) can be any complex physical polynomial of degree at most \(d\), restricted to this cube. The probability law \(\Pr_F\) is proportional to \(|F|^2\) on its actual paths. Several squared amplitudes or a positive semidefinite spectral fit give mixtures of these laws. Low Boolean degree is the only constraint on the amplitudes. [Attained charts](SCHUR_DIFFERENCE_CUBE_LIMIT.md) · [Earlier physical residual bound](ENRICHED_SCHUR_CUBE_LIMIT.md)

## A uniform lower bound on signed quadratic penalties

With normalized uniform inner product on the cube, let \(U,D\) be the raising and lowering parts of multiplication by \(X\) on squarefree Walsh monomials. Then \(D=U^*\) and \(X=U+D\). The skew-adjoint operator \(Y=U-D\) obeys
\[
                 [X,Y]=2[D,U],\qquad
 [D,U]\chi_T=\left(S-2\sum_{i\in T}b_i^2\right)\chi_T .
\]
Terms that add and remove distinct indices cancel in the commutator. On order \(k\), Cauchy–Schwarz in each output of \(U\) gives \(\|U\|\le\sqrt{(k+1)S}\), since each input coefficient can be charged the sum of the squared \(b_i\). Taking adjoints gives \(\|D\|\le\sqrt{kS}\) on order \(k\). It follows that \(\|YF\|\le\sqrt S(\sqrt d+\sqrt{d+1})\|F\|\).

For any center \(\delta\in\mathbb R\), the commutator with \(X-\delta\) is the same. If \(S>2dM\), its quadratic form is at least \(2(S-2dM)\|F\|^2\), and its absolute value is at most \(2\|(X-\delta)F\|\|YF\|\). Thus
\[
\mathbb E_F (X-\delta)^2\ \ge\
\frac{(S-2dM)^2}{S(\sqrt d+\sqrt{d+1})^2}
\ \ge\ \frac{(S-2dM)^2}{4S(d+1)}.                         \tag{1}
\]

If a signed guard obeys \(g(\epsilon)\le A-\kappa(X-\delta)^2\) everywhere on this source, with \(\kappa>0\), its signed Gram is negative semidefinite whenever \(\kappa\) times the right side of (1) is at least \(A\). This rules out success even when there are genuine positive records. The same argument with Jensen handles a bound \(A-\kappa|X-\delta|^{2j}\). For a dense band of comparable coefficients and \(d\ll S/M\), (1) is of order \(S/(d+1)\); it does not lose an inverse exponential in \(d\). Affine recentering and refitting the coefficients of \(F\) leave the bound unchanged. [Signed extraction from a positive Gram](HALF_BALL_VARIANCE_GUARD.md)

## Arbitrary clipped guard and a union of contact intervals

For a finite union \(A\) of raw intervals, let \(A^+=A+[-2\sqrt M,2\sqrt M]\) and write \(|A^+|\) for its length. The intervals and their centers can be chosen from the input and earlier tests. Then every amplitude has
\[
 \Pr_F(X\in A)\ \le\
    \frac{2dM}{S}
    +\frac{|A^+|(\sqrt d+\sqrt{d+1})}{2\sqrt S}.                      \tag{2}
\]

To prove this, let \(Z_i\) multiply by \(\epsilon_i\) and \(R_i\) flip the \(i\)-th sign. In physical coordinates \(Y=\sum_i b_i Z_iR_i\). Choose a monotone bounded function \(H\) with derivative \(1_{A^+}\) almost everywhere and center its range, so \(\|H\|_\infty\le |A^+|/2\). The commutator is
\[
                    [H(X),Y]=2\sum_i b_i^2 k_i R_i ,
\]
where \(k_i\in[0,1]\) is the average of \(1_{A^+}\) along the segment swept out by that flip. It is invariant under \(R_i\), and \(k_i=1\) whenever \(X\in A\). Terms with \(b_i=0\) can be omitted. Polarization gives
\[
 \operatorname{Re}\langle F,k_iR_iF\rangle
     =\mathbb E[k_i|F|^2]-\tfrac12\mathbb E[k_i|F-R_iF|^2] .
\]
The weighted sum of the latter squared changes is at most \(4dM\|F\|^2\) by Walsh orthogonality. Bounding the commutator above using \(2\|H\|_\infty\|YF\|\|F\|\) proves (2). The proof uses only the location of the intervals. Values of a guard within them can have arbitrary signs and shape.

In particular, when \((d+1)M\le S/256\), one interval with half-width at most \(\sqrt{S/(d+1)}/32\) contains less than half of the normalized mass, at every center. More generally a union of short intervals has the same guarantee if the right side of (2) is at most \(1/2\). If a guard is at most \(A_+>0\) on its genuinely positive records, nonpositive at all other records, and at most \(-\gamma<0\) outside those intervals, then its normalized signed expectation is at most
\[
        A_+\frac{D\,N}{2^s}
        -\gamma\left(1-\frac{2dM}{S}
                       -\frac{|A^+|(\sqrt d+\sqrt{d+1})}{2\sqrt S}\right).
                                                               \tag{3}
\]
Here \(D=\sum_{j\le d}\binom{s}{j}\) and \(N\) is the number of genuinely positive cube records. The first term is the elementary pointwise bound \(|F(\epsilon)|^2\le D\|F\|^2\). This obstruction allows an arbitrarily clipped guard in the contact region and a constant penalty outside it. It does not require a global quadratic envelope.

An occupied first-shell sign cube has \(N\le2\) whenever the sum of the squared energies of its disjoint switch directions is at most the true minimum \(\mu\). Any two genuine nonantipodal words would then have a nonzero native half-difference supported on a proper subset of the switches, contradicting \(\mu\). A fixed nonzero raw carry may keep only one antipode, and a proper literal pin can also leave only one. Therefore polynomially bounded positive spikes cannot compensate an inverse-quasipolynomial negative margin outside sufficiently short contact intervals on these occupied cubes. The empty cube has the same obstruction with \(N=0\).

## Conditional tests

After arbitrary literal pins or freezing all coordinates outside one band, apply the same results to the remaining signs. The frozen entries only shift the center of a raw interval. If all slices meet the same estimate, sum their unnormalized inequalities. This permits independently chosen amplitude coefficients on each slice. The weighted moment and clipped bounds also hold for an actual larger ambient source's **contribution from the cube**. A positive contribution on paths outside the cube is still possible.

A different conditional test is a joint auxiliary label. Suppose the auxiliary mixing certificate gives \((1\pm\eta)\) bounds on the conditional Gram after rescaling by the reference probability, at Boolean degree \(d+2\), with \(\eta\le1/2\). Then (1) transfers to the conditioned law with factor at least \((1-\eta)/(1+\eta)\), for every newly fitted degree-\(d\) amplitude, since \(F\) and \((X-\delta)F\) have the required degrees. The same certificate also transfers the fourth moment of \(X-\delta\) by applying it to \((X-\delta)^2F\).

When \(dM\le S/4\), these two moment transfers yield an inverse-polynomial clipped penalty on any named affine center even without (2) in the conditioned law. For \(|\delta|\le8\sqrt{(d+2)S}\), the bounds above give conditioned second moment \(\Omega(S/(d+1))\) and fourth moment \(O((d+2)^2 S^2)\). Paley–Zygmund gives \(\Omega((d+2)^{-4})\) mass at \(|X-\delta|\ge c\sqrt{S/(d+1)}\). If \(|\delta|>8\sqrt{(d+2)S}\), the second moment upper bound on \(X\) and Markov give constant mass at that distance. Hence (3) also has a conditioned version for a single short interval, replacing the outside-mass term with this weaker estimate and the pointwise term with \(D N|G|/((1-\eta)2^s|B|)\) for a retained subset \(B\) of auxiliary labels. This proof does not require single physical flips to preserve the modular label. [Auxiliary label Gram test](AUXILIARY_INVARIANT_CUBE_FIBERS.md)

Stronger mixing gives a constant outside-mass bound. Use \(E_*\) from the auxiliary Gram test at degree \(d\). Replacing each auxiliary phase \(\theta_i\) with \(\theta_i+t b_i\) for a real raw frequency \(t\) leaves the square root of the trimmed energy at least \(\sqrt{E_*}-2|t|\sqrt S\), by the triangle inequality on every possible remaining set. Thus at \(|t|\le\sqrt{E_*}/(4\sqrt S)\) each nontrivial mixed character has Walsh entry at most \(e^{-E_*/2}\). Let \(\varphi(X)=\exp(-(X-\delta)^2/(2R^2))\). Its Fourier representation has absolute mass one and tail outside this frequency interval at most \(2\exp(-\pi^2R^2E_*/(8S))\). Consequently every conditional Gaussian Gram, divided by its uniform-reference label probability, differs from the unconditioned Gaussian Gram in operator norm by at most
\[
  (|G|-1)D\left(e^{-E_*/2}+2e^{-\pi^2R^2E_*/(8S)}\right).             \tag{4}
\]
This holds for any label subset by summing its singleton bounds. On the unconditioned cube, integrate (2) over the level sets of \(\varphi\), which are centered intervals of radii \(R\sqrt{-2\log v}\), \(0<v<1\). Its expected mass under any degree-\(d\) law is at most
\[
 \frac{2dM}{S}
 +\frac{(2\sqrt M+R\sqrt{\pi/2})(\sqrt d+\sqrt{d+1})}{\sqrt S}.
\]
The interval \(|X-\delta|\le R\) is bounded pointwise by \(e^{1/2}\varphi(X)\). With \((d+1)M\le S/1024\), \(R=\sqrt{S/(d+1)}/128\), error in (4) at most \(1/32\), and auxiliary Gram error at most \(1/8\), every independently fitted conditional law still puts less than half its mass inside that interval. The necessary mixing condition has order \(E_*\gg(d+1)\log(|G|D)\), and holds for the polynomial-order auxiliary places in the dense geometric families that meet the earlier \(n^{3/2-\delta}\) modulus bound.

One can also inspect shifted characters directly. Over a written bounded frequency interval \([-T,T]\), first partition at every crossing of \(2\theta_i+2t b_i\) with a half-integer. On each resulting interval the centered coefficients \(c_i(t)\) are affine. Partition further where \(c_i(t)=\pm c_j(t)\), ignoring identically equal functions. The largest \(2d\) magnitudes can now be discarded once per interval and the attained minimum of the remaining quadratic found exactly. This costs a polynomial in \(s\), \(1+T\max_i|b_i|\), and the input bit length per character. At a low attained energy \(E_\chi(t)\), fix the at most \(2d\) exceptional signs. Write \(K_i=2\theta_i+2t b_i-c_i(t)\in\mathbb Z\) on the remaining sites. At a named auxiliary label, \(\sum_i(K_i-2\theta_i)\epsilon_i\) lies in one known coset of \(\mathbb Z\). Inside the raw interval of radius \(R\), it lies in an interval of radius \(2|t|R+\sqrt{sE_\chi(t)}\) about a known center, by the equality \(K_i-2\theta_i=2t b_i-c_i(t)\). Each of its at most \(1+2\lceil 2|t|R+\sqrt{sE_\chi(t)}\rceil\) levels gives an exact rational affine row. The levels give a useful cut only if the row is nonconstant and the list is affordable.

## When an exact-sheet or difference test pays

For exact integer lifts \(b_i\), any two different corners with equal raw reading give a genuine nonzero native half-difference when the raw row is the original prime evaluation. Its energy is at most the total switch energy. An input-written tail with affordable normalized integer carry range can be priced before either corner is chosen. Fix the other signs. Divide the unfixed nonzero weights by their integer gcd \(g\); the tail interval has length \(2\sum_{\mathrm{tail}}|b_i|/g\). An ordinary integer subset-sum transfer with counts capped at two either names an exact row and a lift, or recovers an equal-reading pair and its actual native difference. One needs an affordable range for this statement, or an oracle that prices those exact integers. A small fitted angular cost by itself gives no such bound.

There is a direct input test for exposed small tails. Sort the squared weights from large to small. At each step with \(S_{\mathrm{tail}}<C(d+1)M_{\mathrm{tail}}\), removing its largest coordinate shrinks \(S_{\mathrm{tail}}\) by at least a factor \(1-1/(C(d+1))\). Thus before \(O((d+1)\log(S/T))\) pins either a diffuse tail is exposed or its variance drops below a written \(T\). This costs quasipolynomial enumeration when the logarithm and \(d\) are polylogarithmic. The resulting variance bound certifies a carry range if measured in the actual tail gcd units. The dense equal-band charts give the diffuse outcome. Neither formulation claims that a failed angular fit forces a small integer range.

## Finite checks on both occupied and empty charts

At \((n,p,\omega)=(8,113,35)\) the five monomial sites \((1,3,5,6,7)\) give 32 physical sign paths at the actual \(Q=1\) first overflow and fixed raw carry 113. The original minimum is five by a separate enumeration of all words through that grade. In this cube the clipped guard is \(1\) at its one exact hit, \(0\) on its 12 nonzero mismatches with \(|\Delta|\le80\), and \(-1\) on the other 19 paths. Its full degree-one signed Gram is strictly negative definite by exact rational elimination. The least pivot of the negated Gram in the written order is \(235/16\). Thus the finite failure genuinely occurs inside a chart with an original shortest word.

On the empty degree-64 scale-one chart with 24 monomial signs, the exact rational bound in (1), normalized with \(X\) equal to the original reading divided by \(p\), exceeds \(0.0412682\) at degree four. It holds at all centers despite the normalization by the large original prime. [Finite replay](../code/experiments/signed_raw_cube_uncertainty.py)
