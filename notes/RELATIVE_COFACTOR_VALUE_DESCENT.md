# Recovering Hermitian values by descent on relative ideal cofactors

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\) a power of two, and use the normalized trace in the coefficient metric. A marked rank-one input has a fractional ideal chart \(I\) and a totally positive multiplier \(\alpha\in K^+\). Its squared norm is \(q(x)=\operatorname{av}(\alpha x\bar x)\). The Hermitian pairing ideal \(V=\alpha I\bar I\) and the scale \(g=N(V)^{1/n}=(\det G)^{1/n}\) are computable from the chart. Here \(\operatorname{av}\) and \(\mathrm{GM}\) average over all complex embeddings, and \(N\) on fractional ideals is the positive absolute norm. The pairing-ideal computation and all the value searches below use only rational ideal and linear algebra once a chart has been extracted.

Fix a shortest \(x\), write \(b=\alpha x\bar x\), and set \(B=(b)/V\). Thus \(B=((x)/I)\overline{((x)/I)}\) is integral. By AM–GM and the dimension-\(n\) Hermite bound,
\[
  N(B)^{1/n}=\mathrm{GM}(b)/g\le \mu/g\le n,\qquad \mu=q(x).
\]
We give a quasipolynomial search under a promise on asymmetry at the successive quadratic extensions. The promise can hold with large absolute cofactor. Both the value and phase conditions refer to one and the same shortest word.

## The tower and the algorithmic promise

At a degree-\(m\) stage let \(K_i\) be the current field, \(\tau(\zeta_{2m})=-\zeta_{2m}\), and \(E=K_i^\tau\). Start at \((V,b,B)\); throughout \((b_i)=V_i B_i\), with \(b_i\) totally positive and \(B_i\) integral. Define
\[
 y_i=b_i/\tau b_i,\qquad D_i=(\tau B_i)/\gcd(B_i,\tau B_i),\qquad
 \delta_i=N(D_i)^{1/m}.
\]
The gcd of integral ideals takes the componentwise minimum of valuations. Pass to
\[
 b_{i+1}=(b_i+\tau b_i)/2,\quad
 V_{i+1}=\big((1+1/y_i)V_i/2\big)\cap E,\quad
 B_{i+1}=(B_i^{-1}\cap E)^{-1}.
\]
Only \(V_i\) and a trial \(y_i\) are used to compute \(V_{i+1}\). The ideal \(D_i\) is odd because the dyadic prime is fixed by \(\tau\).

**Value-list theorem.** If one path satisfies \(\mathrm{GM}(1+y_i)\delta_i\le 2\sqrt2-\eta\) at every nontrivial value step, for fixed \(\eta>0\), its initial \(b\) is on a list obtainable in bounded-error quantum quasipolynomial time in the marked input length. In degree two a real value is already rational, so this final averaging step requires no gate. The number of value candidates is polynomial in \(n\) for fixed slack. A fixed interpolation degree satisfying the explicit inequality below can replace the slack assumption. To obtain exact search SVP, suppose in addition that the same shortest word satisfies the per-level phase conditions in [Asymmetric cofactor phase completion](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md), or that an exact realization algorithm of the stated cost is available for every value candidate. Apply realization and retain a verified word of smallest energy. Covering every minimizing phase path gives the whole shortest shell, up to the output cost and the success probability for covering all required calls.

## Forcing a polynomial relation for the ratio

Suppress \(i\). The known ideal \(A=V/(\tau V)\) has absolute norm one, and \((y)\subset A D^{-1}\). There are two computable possibilities for the residue of \(y\) at 2. Take \(\pi=1-\zeta_{2m}\), choose a local generator \(v\) of \(V\) at \(\pi\) by taking a basis element of least dyadic valuation, and write locally \(b=v\pi^t s\) with \(s\) a unit and \(t=v_\pi(B)\). The map \(\tau\) acts trivially modulo 2 on the local ring, so \(s/\tau s\equiv1\bmod2\). Also \(v_\pi(\pi/\tau\pi-1)=m-1\), hence \((\pi/\tau\pi)^2\equiv1\bmod2\) for \(m\ge2\). Lift each of the two local residue classes \((v/\tau v)(\pi/\tau\pi)^j\), \(j=0,1\), to \(r\in A/2A\), represented by an element of \(A\). Localization induces an isomorphism here since 2 has just one prime divisor. In the correct class,
\[
                 (y-r)/2 \in A D^{-1}.
\]
Away from 2 this follows from \(y,r\in A D^{-1}\); at 2 it is the congruence just proved.

Put \(d=k+1\), with \(k\ge1\), and \(Z=y/2\). Use the rank-\(d\) module of polynomials
\[
 \mathcal M=\bigoplus_{j=0}^{k} A^{-j}(T-r/2)^j.
\]
Evaluation at \(Z\) sends it into \(D^{-k}\). For the coefficient metric, form the matrix \(C\) whose rows are the ordinary monomial coefficients of
\[
 P_j(T)=(1+2T)^k T_j\big((2T-1)/(2T+1)\big),\quad 0\le j\le k,
\]
where \(T_j\) is the Chebyshev polynomial of the first kind. Give monomial coefficient columns the real Gram matrix \((C^\top C)^{-1}\) at every embedding. These polynomials are orthonormal in that metric. The homogeneous degree-\(k\) change of variables has determinant of absolute value \(4^{dk/2}\) on coefficients, by the determinant formula for the symmetric power of a two-dimensional matrix. The Chebyshev leading coefficients contribute \(2^{k(k-1)/2}\). Thus
\[
 |\det C|=4^{dk/2}2^{k(k-1)/2}.
\]
Translation has determinant one, the powers of \(A\) have norm one, and the coefficient ring has covolume one in the normalized trace metric. Consequently \(\operatorname{nd}(\mathcal M)=|\det C|^{-1/d}\), with \(\operatorname{nd}\) the ordinary covolume to the inverse ordinary rank.

At \(\sigma\), the dual evaluation norm is \(U_\sigma=(\sum_j |P_j(Z^\sigma)|^2)^{1/2}\le\sqrt d(1+y^\sigma)^k\), since \(y^\sigma>0\). Evaluation to \(D^{-k}\) with embedding weights \(1/U_\sigma^2\) is contracting. Every sublattice there has normalized determinant at least \(\delta^{-k}/\mathrm{GM}(U)\): the ambient rank-one ideal lattice is semistable because its canonical first filtration term is invariant under the irreducible scalar action. The canonical first term of \(\mathcal M\) is semistable and has normalized determinant at most \(\operatorname{nd}(\mathcal M)\). Its nonzero image would have normalized determinant at most that of the term, by the saturated kernel determinant identity followed by contraction on the quotient. Therefore the entire first term evaluates to zero whenever
\[
       \sqrt d\,(\mathrm{GM}(1+y)\delta)^k
          <2^{k+k(k-1)/(2d)}.                            \tag{1}
\]
The \(k\)-th root of the right side divided by \(d^{1/(2k)}\) tends to \(2\sqrt2\), as required. Compute the canonical first term using the fixed-ring-rank [canonical filtration algorithm](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L385). Take a nonzero polynomial in it, factor over the current number field, and retain \(y=2Z\) from each root in the field that is totally positive, real, and satisfies \(y\tau y=1\). There are at most \(2k\) trials across the two residues. Neither the input to this algorithm nor verification of a root requires knowing \(D\).

## What the relative cofactor leaves at the next level

Since \(V=b B^{-1}\), the update gives \(V'=b'(B^{-1}\cap E)\). At a prime \(\mathfrak p\) of \(E\), the exponent of \(B'=(B^{-1}\cap E)^{-1}\) is the minimum over \(\mathfrak P\mid\mathfrak p\) of \(\lfloor v_{\mathfrak P}(B)/e(\mathfrak P/\mathfrak p)\rfloor\). In a split pair the common minimum descends while the excess contributes its norm once to \(D\). At an inert prime the exponent descends and its absolute norm squares on extension. Only the totally ramified dyadic prime can lose a residual factor, of norm 2. Thus, with \(\epsilon=v_\pi(B)\bmod2\),
\[
 N(B)=N(D)\,N_E(B')^2\,2^\epsilon,\qquad
 \frac{g'}{g}=\frac{\mathrm{GM}(1+y)}2\,\delta\,2^{\epsilon/m}.
\]
The second formula uses \(g'=\mathrm{GM}(b')/N_E(B')^{2/m}\), \(g=\mathrm{GM}(b)/N(B)^{1/m}\), and \(\mathrm{GM}(1+1/y)=\mathrm{GM}(1+y)\) since \(\tau y=1/y\). The cap in (1) charges the lost odd part at this step, independently of the common part carried into the child.

At the rational leaf \(V_*=v\mathbb Z\) has computable positive generator \(v\). The true \(b_*=\mu\) is \(jv\), where \(1\le j=N(B_*)\le N(B_0)^{1/n}\le n\). Try all such integers. On ascent the unique inverse for the chosen ratio is \(b_i=2b_{i+1}y_i/(1+y_i)\). Check reality, positivity, ideal membership and the means and ratios exactly. A ratio is a trial value on the entire tree; a value passing these checks can still fail realization as \(\alpha x\bar x\). Only an actual vector certified in the input lattice participates in the final comparison. The phase stage uses the word cofactor \((x)/I\), separate from its Hermitian product \(B_0\).

## Bit bounds and success probability

Choose \(d_0\ge1\) with \(d_0V_0\) integral and
\[
 U=\max(2,n^n,\lceil n^3 d_0 g_0\rceil).
\]
All tests involving the algebraic scale \(g_0\) can use its rational \(n\)-th power. For each true stage of degree \(m\), \(w_i=nd_0 b_i\) is integral since the averaging denominator divides \(n\). Positivity bounds every conjugate of \(b_0\) by \(n\mu\), and each later conjugate is an average of such terms. Hence \(0<w_i^\sigma\le U\). Dividing by the conjugate \(\tau w_i\) using its norm shows that \(y_i=w_i/\tau w_i\) has a common integral denominator at most \(U^m\); after clearing by that norm, each numerator embedding has size at most \(U^m\) (a product of \(m\) bounded factors). Coefficient Fourier inversion bounds each integral numerator coefficient by the same quantity. Prune larger reduced coordinates. The norm identity gives \(N(B_i)\le n^m\). With \(C_i=nd_0N(B_i)\), the ideal \(C_iV_i\) is integral, since \(N(B_i)B_i^{-1}\) is integral, and
\[
 [R_i:C_iV_i]=N(w_i)\,N(B_i)^{m-1}\le U^{2m}.
\]
Without knowing \(B_i\), find the least clearing denominator \(e_i\) of the trial ideal \(V_i\). Require \(e_i\le nd_0 n^m\) and \([R_i:e_iV_i]\le U^{2m}\). On the true path \(e_i\mid C_i\), so both cutoffs hold. Refresh each retained ideal in integral Hermite normal form divided by \(e_i\); this bounds false branches before the next oracle call. On ascent one may directly check the bounds for \(w_i\).

For fixed \(d\) all these representations have polynomial bit length, including the metric on \(\mathcal M\) and a reduced basis of its first term. For the last assertion, the Gram entries have a common denominator and a positive lower eigenvalue of inverse-exponential size in a polynomial of the input bits. The first term has covolume at most \(\operatorname{nd}(\mathcal M)\) to its rank. Its successive minima therefore have polynomial logarithms by Minkowski's theorem and the same lower eigenvalue bound; lattice reduction supplies a polynomial-height basis. The first term may equivalently be returned as its canonical rational span with its saturated intersection. The height, factoring and exact ideal operations do not increase the quasipolynomial bound for computing the filtration.

The tree has at most \((2k)^{\log_2 n}\) paths, and at most \(n\) rational leaf scales per path. On one true path there are \(O(\log n)\) calls for the canonical term. Repeat the bounded-error computation \(O(\log\log(n+2))\) times and take the majority canonical span at each call to keep that path with constant probability. Exact final verification prevents an erroneous trial from introducing an artificially short value. For simultaneous success on the whole polynomial tree, \(O_d(\log(n+2))\) repetitions per call suffice. Combine with the separately amplified phase search. For fixed slacks the resulting search remains quantum quasipolynomial.

## A trivial ideal cofactor can miss the gate

For \(I=R\), \(n\ge64\), let \(h=201+100(\zeta+\bar\zeta)\) be the multiplier. Then \(q_h(x)=\|x\|_0^2+100\|(1+\zeta)x\|_0^2\) in the integral power basis. Every nonzero \((1+\zeta)x\) is divisible by the dyadic prime, whereas every ordinary norm-one word is a signed monomial and is a unit. Thus \(q_h(x)\ge 201\); all signed axes attain this value and equality forces \(\|x\|_0^2=1\). Each has \(b=h\) and \(B=R\). For \(r=(201+\sqrt{401})/2\),
\[
 g=\mathrm{GM}(h)=r(1+(100/r)^n)^{2/n}<111\cdot2^{2/64}<114,
\]
by factoring \(h=r(1+(100/r)\zeta)(1+(100/r)\bar\zeta)\). But \(h+\tau h=402\), so \(\mathrm{GM}(1+h/\tau h)=402/g>\sqrt8\). This explicit instance separates the relative interpolation promise from having a trivial cofactor, even on the first step.
