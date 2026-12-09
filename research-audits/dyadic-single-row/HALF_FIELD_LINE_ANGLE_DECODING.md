# Recovering a half-field line by a canonical filtration

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge4\), \(F=\mathbb Q(\zeta_{2n}^2)\), \(m=[F:\mathbb Q]=n/2\), and \(l=m/2\). Let \(I\) be a rank-one \(O_K\)-lattice with a positive rational invariant squared norm \(q\). Write \(g(L)=(\det\operatorname{Gram} L)^{1/\mathrm{rank}_{\mathbb Z} L}\), using the metric indicated by a subscript when it varies. From the marked input \(I_{\mathbb Q}\) can be viewed as a two-dimensional \(F\)-space. At the \(l\) complex places of \(F\), one per conjugate pair, its metric is described by positive two-dimensional Hermitian forms. Write \(\operatorname{GM}\) for the geometric mean over those \(l\) places.

A change of metric commuting with the original scalar \(\zeta_{2n}\) always leaves the ordinary canonical filtration of \(I\) with one term. Its unique first rational subspace must be invariant under an irreducible operator. The following operation retains the smaller \(O_F\) marking and allows arbitrary positive Hermitian forms in its two local coordinates.

## An exact criterion and correction of an approximate line

For an \(F\)-line \(W\) put \(I_W=I\cap W\). In any positive \(F\)-invariant rational metric \(Q\),
\[
 W\text{ is the proper canonical filtration subspace}
       \quad\Longleftrightarrow\quad g_Q(I_W)<g_Q(I).            \tag{1}
\]
Indeed a proper nonzero first term must span an \(F\)-line, and its squared slope is strictly below the full slope. Conversely a line satisfying this strict inequality forces a proper first term. Two distinct such lines would generate a full-rank sublattice of \(I\) of covolume at most \(\det(I_W)\det(I_{W'})<\det I\), impossible. In this volume comparison \(\det\) denotes Euclidean covolume. Saturation gives the actual term \(I_W\). Equality can be part of a semistable lattice with trivial canonical filtration.

Represent \(Q\) relative to \(q\) at each complex place by a positive Hermitian operator \(H_\sigma\), in \(q\)-orthonormal local coordinates. If \(v_\sigma\) is a unit vector on the local target line then
\[
 \frac{g_Q(I_W)}{g_Q(I)}
  =\frac{g_q(I_W)}{g_q(I)}
       \operatorname{GM}\frac{v_\sigma^*H_\sigma v_\sigma}
                                {\sqrt{\det H_\sigma}}.           \tag{2}
\]
Each complex line has two real dimensions. Each complex plane has four; these multiplicities give the square root in (2).

Suppose we are given local predicted axes with angular errors at most \(\varepsilon_\sigma\in(0,\pi/4]\) from the unknown \(W\). Angles are Hermitian projective angles in the original local metrics. Take local eigenvalues \(a_\sigma=\tan\varepsilon_\sigma\) on the predicted axis and \(1/a_\sigma\) on its perpendicular. For error angle \(\theta\le\varepsilon_\sigma\) the local factor in (2) is
\[
  a_\sigma\cos^2\theta+a_\sigma^{-1}\sin^2\theta
           \le\sin(2\varepsilon_\sigma).
\]
At a place with no directional information one may use the identity and factor one. Thus one rank-two filtration call recovers the **literal** \(I_W\) if
\[
 \frac{g_q(I_W)}{g_q(I)}
                \operatorname{GM}\sin(2\varepsilon_\sigma)<1.    \tag{3}
\]
For a word \(w\in W\) of original cost at most \(B\), \(g_q(I_W)\le B\): the \(m\) scalar basis rotations in \(O_F w\) have cost \(q(w)\), and saturation decreases the covolume. Therefore \(B/g_q(I)\) provides an accessible sufficient numerator for (3). The recovered rank-\(m\) lattice is equipped with its **original** squared norm for any subsequent search.

For the bit-cost assertion assume the directional predictions and their local operators are given with certified precision, a positive relative slack \(\eta\) in (3), and bounds on the bit lengths of their eigenvalue scales. A global rational \(F\)-Hermitian metric realizes the test. In any rational \(F\)-basis interpolate the desired Hermitian entries over the real embeddings of \(F^+\), taking real and imaginary parts separately (\(F=F^+(i)\)). Use the monic real cyclotomic basis \(1,\xi^j+\xi^{-j}\) with \(\xi=\zeta_{2n}^2\) and \(1\le j<l\); its embedding matrix has orthogonal columns of squared lengths \(l,2l,\ldots,2l\). Round its coefficients with sufficient dyadic precision to give relative Löwner error at most \(\eta/4\) at each place, taking exact conjugates for off-diagonal entries. The ratio in (2) changes by a factor at most \((1+\eta/4)/(1-\eta/4)\), preserving the strict inequality when the original bound is at most \(1-\eta\), \(0<\eta<1\).

The local minimum eigenvalue of each desired matrix gives a sufficient absolute entry-error budget. In the input field chart these bounds have polynomial bit length when the input Gram, supplied scales, precision costs and \(\log(1/\eta)\) do; the underlying embedding arithmetic is on a dyadic field of degree at most \(n\). One can use \(z,\zeta_{2n}z\) for any rational \(z\ne0\) as the \(F\)-basis, recovering field-valued Gram entries by trace pairing. The resulting exact rational ordinary Gram retains the lower marking. Computing the canonical filtration has expected quantum \(n^{O(\log n)}\operatorname{poly}(\beta)\) cost at ring rank two, with \(\beta\) including these written precision bounds. A list of \(M\) predictors costs \(M\) such calls, including unsuccessful attempts. If a returned line contains a source minimum, ordinary exact optimization in that line costs \(2^{O(m)}\operatorname{poly}(\beta)\); repeated halving needs another suitable predictor at each unresolved child. [Filtration and certification cost](HN_DECODING_INDEX.md) · [Exact ordinary SVP](https://doi.org/10.1137/100811970)

## Which lines can a fixed pair of axes reveal?

Fix a rational \(F\)-line \(U\) and put \(V=U^{\perp_q}\). The perpendicular is another rational \(F\)-line because the ordinary rational inner product is invariant under the lower scalar action. For a third rational \(F\)-line \(W\) define three finite positive integer indices
\[
 E=[I:I_U\oplus I_V],\qquad D_U=[I:I_W\oplus I_U],
 \qquad D_V=[I:I_W\oplus I_V].
\]
All can be computed by saturation and integer normal forms from bases for the named lines and the written marked lattice. Computing \(E\) alone needs only \(U\). Let the admissible metrics be the positive rational \(F\)-Hermitian forms for which \(U,V\) are perpendicular, with independent place-dependent scales on each line. Then
\[
 \inf_Q \frac{g_Q(I_W)}{g_Q(I)}
   =2\left(\frac{D_U D_V}{E}\right)^{1/m}.                       \tag{4}
\]
In particular a metric in this class exposes \(W\) precisely when \(2^m D_U D_V<E\). At \(E\le 2^m\), only the axes themselves can occur as proper canonical subspaces, regardless of the number of metrics tried. At larger \(E\) the inequality tests a candidate line. Finding a line that passes it is a distinct search.

For the proof set \(g=g_q(I)\), \(g_T=g_q(I_T)\), and let \(\theta_\sigma\) be the projective angle between \(W\) and \(U\) at \(\sigma\). It lies strictly between zero and \(\pi/2\). Coincidence at even one embedding implies that a field-valued determinant vanishes, hence \(W=U\). Orthogonality at one embedding likewise gives \(W=V\). In the real volume of the sum of the two lattices each complex angle occurs twice. Thus
\[
 D_U\operatorname{covol}(I)=
   \operatorname{covol}(I_W)\operatorname{covol}(I_U)
                \prod_\sigma\sin^2\theta_\sigma .
\]
Here \(I\) has rank \(2m\) and its lines rank \(m\). Raising this equality to power \(2/m=1/l\), and doing the same for the other pairs, gives
\[
 \operatorname{GM}\sin^2\theta_\sigma=\frac{D_U^{2/m}g^2}{g_Wg_U},
 \qquad
 \operatorname{GM}\cos^2\theta_\sigma=\frac{D_V^{2/m}g^2}{g_Wg_V},
 \qquad g_Ug_V=E^{2/m}g^2 .
\]
In (2) a normalized local metric on the two axes has diagonal \((a,a^{-1})\). The infimum of \(a\cos^2\theta+a^{-1}\sin^2\theta\) is \(2\cos\theta\sin\theta\), attained at \(a=\tan\theta\). The displayed volume formulas now give (4), including its factor of two. For rational metrics, the orthogonal projections onto \(U,V\) are rational \(F\)-linear maps. Totally positive elements of \(F^+\) approximate any positive vector of these \(l\) local scales, by basis interpolation. Consequently every strict success in (4) is realized by a rational metric. Conversely equality in (4) never gives the strict inequality in (1). For given algebraic lines all angles can be approximated at polynomial bit cost in the input and the requested precision. Even if \(2^mD_UD_V=E-1\), polynomially many precision bits in \(\log E+\log m\) suffice to resolve the relative margin. This prices production of a witnessing metric for a known passing line.

As a check take \(K=\mathbb Q(\zeta_8)\), \(F=\mathbb Q(i)\), and \(I=(17,\zeta_8-2)=(\zeta_8-2)O_K\) in the coefficient metric. Take \(U=F\), \(V=\zeta_8F\), and \(W=(\zeta_8-2)F\). Both coordinate-axis intersections have Gaussian index 17 in their native coordinate, since \(i\mapsto4\bmod17\). The two coordinates of a generator of \(I_W\) are \((-2,1)\), giving \((E,D_U,D_V)=(17,1,4)\). This just passes \(4D_UD_V<17\). The rational metric \(Q(a+\zeta_8 b)=|a|^2/2+2|b|^2\) achieves the ratio \(4/\sqrt{17}\) in (4). The original squared minimum is five with eight signed vectors, and the changed squared minimum is four with four signed vectors, all in \(W\). These counts follow by testing the integer quadruples \((c_0,c_1,c_2,c_3)\in[-3,3]^4\) satisfying \(\sum_i2^i c_i\equiv0\bmod17\), discarding zero. Outside this box both costs exceed the respective winning grade.

## Limits on condition numbers and independent random directions

Write \(R_W=g_q(I_W)/g_q(I)\) and let \(\kappa_\sigma\) be the ratio of the largest to smallest local eigenvalue of the new form relative to the old. Equation (2) gives \(g_Q(I_W)/g_Q(I)\ge R_W/(\operatorname{GM}\kappa_\sigma)^{1/2}\). This bound is attained by using the line itself as the small eigendirection everywhere. In particular, with unrestricted orientations the infimum of \(\operatorname{GM}\kappa_\sigma\) over metrics exposing a known \(W\) equals \(R_W^2\). Indeed \(R_W\ge1\) by semistability in the original unary marking, and one can choose any rational \(0<c<1/R_W\) with relative eigenvalues \(c,c^{-1}\) on \(W,W^{\perp_q}\), respectively.

Here are quantitative bounds on \(R_W\) for canonical unitary classes. Choose a class uniformly from \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\), take its unitary representative \(I=I_0/\bar I_0\), and use the normalized coefficient norm \(q(w)=\mathrm{Tr}(w\bar w)/n\). Then \(g_q(I)=1\). For all sufficiently large \(n\), outside an \(e^{-\Omega(n)}\) fraction of these classes there is an absolute \(c>0\) such that
\[
  R_W\ge c n^{1/4}\quad\hbox{for every }W,\qquad
  R_W\ge c\sqrt n\quad\hbox{if some }0\ne w\in I_W
                                     \hbox{ has } q(w)\le n.      \tag{5}
\]
Every minimum meets the second hypothesis by Minkowski's bound. Thus on these inputs, arbitrarily many metrics with \(\operatorname{GM}\kappa_\sigma\le c^2\sqrt n\) all yield a trivial filtration. Even \(\operatorname{GM}\kappa_\sigma\le c^2n\) cannot reveal a line containing a shortest word. These two assertions allow metrics computed adaptively from the full input.

For (5) let \(\tau\) fix \(F\) and send \(\zeta_{2n}\) to \(-\zeta_{2n}\). For \(0\ne w\in I_W\), define integral ideals
\[
 A=(w)I^{-1},\qquad B=(A^{-1}\cap F)^{-1}\subseteq O_F,
 \qquad A^\circ=A/(BO_K),\qquad S=A/(A+\tau A).
\]
In fact \(B^{-1}O_K\subseteq A^{-1}\) gives \(BO_K\mid A\), and the \(\tau\)-invariance of \(BO_K\) gives \(v_{\mathfrak p}(S)\le v_{\mathfrak p}(A^\circ)\) at every prime. Since \(I_W=wB^{-1}\) and \(O_K=O_F\oplus\zeta_{2n}O_F\),
\[
  [I:I_W\oplus\zeta_{2n}I_W]=N_K A^\circ .
\]
The two summands are isometric in the original metric. Bounding their joint covolume by the product of their individual covolumes therefore gives \(R_W\ge (N_KA^\circ)^{1/m}\ge(N_KS)^{2/n}\). The asymmetric cofactor class bound gives \(N_K S\ge n^{n/8}e^{-O(n)}\) simultaneously for every word of almost every class as above. This proves the first bound. [Asymmetric cofactor estimate, equation (5)](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

For the second put \(b=w\bar w\). Unitarity gives \((b)=A\bar A\), hence
\[
 (b/\tau b)=\frac{S\bar S}{\tau S\,\tau\bar S}.
\]
The reduced denominator has upstairs norm at most \((N_K S)^2\). For every word through cost \(n\) on all but an exponentially small fraction of the same classes, that norm is at least \(n^{n/2}e^{-O(n)}\). Combining with the covolume inequality proves (5), after taking the union of the two exceptional sets. [Uniform bounded-cost profile estimate](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md)

Finally, consider a trial whose axes are independently Haar-uniform in each original complex two-plane. For fixed \(W\), its squared overlap \(u_\sigma\) with the first axis is independent uniform on \([0,1]\) at each place. Even if the scales are chosen after observing all these directions, the local factor in (2) is at least \(2\sqrt{u_\sigma(1-u_\sigma)}\). Thus for \(0<t<2\), Markov's inequality gives
\[
 \Pr[W\text{ is exposed}]
 \le\left(\frac{2^{-t}\mathrm{B}(1-t/2,1-t/2)}{R_W^t}\right)^l. \tag{6}
\]
Taking \(t=2-1/\log n\) makes the numerator \(O(\log n)\). For a minimum-bearing line under (5), the result is \(n^{-n/4}\exp(O(n\log\log n))\). If the aspect at each place is fixed before the current directions are drawn, the identity \(\int_0^1(a u+(1-u)/a)^{-2}\,du=1\), valid for every \(a>0\), improves the bound to \(R_W^{-2l}\le n^{-n/4}\exp(O(n))\). There are at most \(3^n\) signed shortest words, by packing disjoint open balls of half the minimum length inside a ball of three times that radius. A union bound over all these words and any quasipolynomial number of trials preserves the respective exponents. The same holds with fresh conditionally independent Haar axes per trial. These probability estimates concern the specified proposal law. A method that predicts correlated axes from the input would have to price those predictions and the remaining lower-degree shortest-vector searches.
