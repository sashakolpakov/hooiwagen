# A split prime with a narrow archimedean shape

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(K=\mathbf Q(\zeta_{2n})\), \(R=O_K\), \(F=K^+\), and \(d=n/2\). Give a fractional ideal \(A\) the metric \(q_\alpha(z)=\operatorname{Tr}_{K/\mathbf Q}(\alpha z\bar z)/n\) with written totally positive \(\alpha\in F\). For \(0<\delta\le1/8\) a classical Las Vegas algorithm produces a degree-one prime \(P=xA\), its rational prime norm \(p\), its residue root, and the element \(x\), with

\[
  \frac{\max_{v} |x_v|^2/\alpha_v}
       {\min_{v} |x_v|^2/\alpha_v}\ \le\ 1+\delta .                 \tag{1}
\]

Here \(v\) ranges over one member of each pair of complex embeddings. Expected bit cost is polynomial in \(n\), the written data and \(\log(1/\delta)\). The rational prime has polynomial bit length. The shape may have exponentially small volume as a fraction of the log-unit torus. Opening the sampling region only around the specified shape cancels this small factor in the success probability.

Choosing \(\delta\) from the grade spacing reduces exact weighted unary SVP to **one** exact canonical coefficient-norm SVP on the integral prime ideal \((p,\zeta_{2n}-r)\). The output vector is an actual minimum of the source, including when the approximate metric orders its tied minima differently. The final section gives the grade cutoff that recovers all ties from a through-cap oracle.

The ordinary-class sampler supplies the log units, their effective conditioning, and uniform ordinary-class prime lower bounds. The method of counting primes in archimedean regions by Hecke characters is due to Mitsui. Here the smoothed estimate below keeps the field degree and the archimedean frequencies explicit, which is necessary when the field varies. [Prescribed ordinary ideal class](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md) · [Kai, *Notes on Mitsui’s Prime Number Theorem with Siegel zeros*](https://arxiv.org/abs/2209.11816)

## A smoothed estimate with explicit degree dependence

Fix an absolute \(C^\infty\) bump \(0\le W\le1\) supported in \((1,2)\), bounded below on \([5/4,7/4]\). One can use a fixed rescaled exponential bump. Let \(\chi\) be an unramified unitary Hecke character whose infinite components have only absolute-value factors \(|z_v|^{2ib_v}\), for a vector \(b\in\mathbf R^d\) with \(\sum b_v=0\) and \(b\ne0\). Either sign convention for \(b\) gives the same estimates. An arbitrary finite ideal-class character can be included in \(\chi\). Set \(\Delta=|D_K|=n^n\) and

\[
 L_t=\log(2\Delta)+n\log(3+\|b\|_\infty+|t|).
\]

For every \(D\ge1\) put \(H=\max(2,n,D,\log(2\Delta),\log(3+\|b\|_\infty))\). There is an effective absolute \(C\), depending only on the fixed bump, such that at \(\log X\ge C H^3\),

\[
 \left|\sum_{\substack{\mathfrak p\ {\rm prime}\\ f(\mathfrak p/\mathbf Q)=1}}
    \chi(\mathfrak p)\log N\mathfrak p\ W(N\mathfrak p/X)\right|
 \le X e^{-D}.                                                       \tag{2}
\]

The analytic ingredients are the completed Hecke functional equation, the order-one product, and Stirling's formula. For these unramified radial infinity types the completed factors are \(\Delta^{s/2}\prod_v\Gamma_{\mathbf C}(s+ib_v)\), up to factors constant in \(s\), where \(\Gamma_{\mathbf C}(s)=2(2\pi)^{-s}\Gamma(s)\). The nonzero centered \(b\) prevents either \(\chi\) or \(\chi^2\) from being a norm power, including after any imaginary translation. Their completed functions are entire of order one. [Illies, §10.1, equations (10.1)–(10.3)](https://www.impan.pl/shop/publication/transaction/download/product/82943#page=13) · [Hecke analytic continuation references in Kai, §2.2](https://arxiv.org/pdf/2209.11816#page=8)

For \(1<\sigma\le2\), logarithmically differentiate the product at \(s=\sigma+it\) and take real parts. The functional equation pairs \(\rho\) with \(1-\bar\rho\) for the same completed character. On \(\Re s=1/2\) this pairing cancels the real part of the logarithmic derivative away from zeros, removing the real additive constant in the order-one product. Stirling's estimate on \(\Re s\ge1\) now gives, with absolute implied constant,

\[
 -\Re\frac{L'}L(s,\chi)
 =-\sum_\rho \Re\frac1{s-\rho}+O(L_t).
\]

The same identity for \(\zeta_K\) has pole terms \(\Re(1/s+1/(s-1))\). All zero terms in the sum on the right are nonnegative before the minus sign. At \(\sigma=2\) the absolutely convergent Euler derivative is \(O(n)\), since its absolute prime-power coefficients over a rational prime are bounded by \(n\) times the rational von Mangoldt coefficient. Hence the number of zeros with \(|\Im\rho-t|\le1\) is \(O(L_t)\), including multiplicities.

At the ordinate \(t\) of a zero \(\beta+it\) of \(L(s,\chi)\), nonnegativity of \(3+4\cos u+\cos(2u)=2(1+\cos u)^2\) on the Euler products for \(\zeta_K(\sigma),L(\sigma+it,\chi),L(\sigma+2it,\chi^2)\) gives

\[
           0\ \le\ \frac{3}{\sigma-1}
                      -\frac{4}{\sigma-\beta}+C_1 L_t .
\]

The conductor logarithm for the squared character at \(2t\) is \(O(L_t)\). Take \(\sigma-1=c_1/L_t\) with a sufficiently small absolute \(c_1>0\). This gives \(1-\beta\ge c_2/L_t\) for an effective absolute \(c_2>0\). The argument only uses nonzero centered shape frequencies. The zero frequency in the counting problem will use the ordinary-class theorem.

Write \(\widehat W(s)=\int_0^\infty W(u)u^{s-1}\,du\); it is \(O_W((1+|\Im s|)^{-4})\) in \(-1/2\le\Re s\le2\). Apply Mellin inversion to the Euler logarithmic derivative, including all prime powers, and shift to \(-1/2\). The nontrivial zeros contribute \(-\sum_\rho X^\rho\widehat W(\rho)\). At most \(d\) trivial zeros, counted with multiplicity, are crossed at real part zero. The integral on the new line is \(O_W(X^{-1/2}L_0)\), by the functional equation, the distance \(1/2\) from the gamma poles there, and absolute Euler convergence at \(3/2\). Equivalently this is the smooth explicit formula. For the contour shift, take horizontal cutoffs tending to infinity away from zero ordinates: the unit-interval zero bound and the logarithmic derivative product after subtracting its value at \(2+it\) bound the horizontal integrals by a polynomial in \(L_t\) times the decay of \(\widehat W\). The \(O(n)\) trivial gamma ordinates can be avoided in the same choice. [Explicit formula for Hecke characters](https://arxiv.org/abs/math/0101068)

Splitting the nontrivial zero sum at \(T\ge3\), the normalized prime-power error is at most

\[
 C_W L_T\left(\exp(-c_2\log X/L_T)+T^{-2}\right)
             +O_W\!\left(n/X+X^{-3/2}L_0\right).
\]

The tail bound sums \(O(L_j)(1+j)^{-4}\) for \(j>T\). The contribution of rational residue degree greater than one or of higher prime powers is \(O(n\sqrt X\log^2(2X))\) before normalization. Choose \(T=\exp(C_2 H)\), so \(L_T=O(H^2)\). Increasing the absolute constants gives (2). This estimate is used to prove the number of good samples. The algorithm never computes the zeros, the analytic characters, or a list of frequencies.

## Counting core generators in the narrow box

Write \(k=d-1\). For \(k=0\) every centered shape is empty and the ordinary-class sampler already has (1). Otherwise use the explicit \(d\times k\) matrix \(L\) of doubled real-unit logarithms from the ordinary sampler. Its column sums vanish, \(\|L\|_{\infty\to\infty}=O(n\log(2n))\), and the inverse of the first \(k\) rows has norm \(\exp(O(n\log(2n)))\). Write \(\mathcal C\) for the corresponding subgroup of real units, \(i_0=[\log R^\times:\log\mathcal C]\), \(R_{\mathcal C}=i_0 R_K\) for its determinant after deleting the final row, and \(w_K=2n\) for the torsion order. The explicit units arise from the conjugates of \(1+\zeta+\zeta^{-1}\). The bounds follow from their short logs and the norm separation of global units. [Logarithmic basis and conditioning](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md#explicit-shapes)

For \(z\in(\mathbf C^\times)^d\) use coordinates

\[
       T=\prod_v|z_v|^2,\qquad
       (\log |z_v|^2)_v=(\log T)\mathbf1/d+L t(z).
\]

Given any center \(t_0\in\mathbf R^k\) and halfwidth \(0<w<1/8\), the core box is \(B=t_0+[-w,w]^k\). Its torus projection into \(\mathbf R^k/\mathbf Z^k\) has volume \(v_B=(2w)^k\), and each point of that projection has a unique lift in \(B\). For each prime of the ordinary class \([A]\), write \(P=xA\). Generator logs in the torus form a translate of the finite subgroup \(\log R^\times/\log\mathcal C\), in these coordinates. Each of its \(i_0\) entries in the projected box represents exactly \(w_K\) elements of \(A^{-1}\) in the actual lifted box. The norm interval and all complex arguments are included in this count.

Here is an explicit minorant that loses only an absolute fraction of \(v_B\). Give \(B'\) the same center and halfwidth \((1-1/(2k))w\). Convolve its torus indicator with the product of the one-dimensional Fejér kernels \(F_M(u)=M^{-1}|\sum_{j=0}^{M-1}e^{2\pi iju}|^2\). The result \(f\) lies in \([0,1]\) and uses only integer frequencies of maximum coordinate less than \(M\). For a point outside \(B\), at least one coordinate has distance at least \(w/(2k)\) from the corresponding interval of \(B'\). The bound \(F_M(u)\le 1/(4M\|u\|_{\mathbf R/\mathbf Z}^2)\) gives \(f\le C_3 k/(Mw)\) there by integration. Thus

\[
             F=f-C_3k/(Mw)\ \le\ \mathbf1_B .
\]

For \(M\ge C_4k/(w v_B)\), its zero coefficient is \(\ge c_3 v_B\), since \((1-1/(2k))^k\ge1/2\). All other coefficients have absolute value at most one. The sum of their absolute values is at most \((2M+1)^k\). Translation of the box only changes their phases. The logarithms of both \(M\) and the coefficient-sum bound are polynomial in \(n,\log(1/w)\) when \(M\) is chosen just above this threshold.

Summing a frequency \(a\in\mathbf Z^k\) over a prime's \(i_0\) generator logs gives zero unless the character is trivial on the finite subgroup. In the surviving case \(e^{2\pi i a\cdot t(x)}\) is independent of the unit multiple chosen for \(x\) and defines a unitary character on all principal fractional ideals \((x)\). It extends to the fractional ideal group since the unit circle is divisible. The extensions differ by the finite ordinary class characters and correspond to unramified Hecke characters. Its infinite radial shifts are, up to sign, the centered projection of \((2\pi L_{\rm del}^{-\mathsf T}a,0)\), where \(L_{\rm del}\) is the row-deleted log matrix. For \(a\ne0\) these shifts are nonzero and

\[
               \log(3+\|b\|_\infty)=O(n\log(2n)+\log(2M)).
\]

For primes \(P=xA\), the chosen extension contributes \(\chi(P)/\chi(A)\). Insert the projector onto \([A]\) by averaging the \(h_K\) ordinary class characters. Applying (2) to each twist bounds the total absolute contribution from this Fourier frequency by \(w_Ki_0 X e^{-D}\), times the absolute Fourier coefficient. No unit index or class-character averaging cost enters the normalized character bound.

At frequency zero the smoothed degree-one prime count in the specified class, weighted by \(\log NP\), is \(\gg X/h_K\) at the chosen heights. This follows by subtracting the uniform ordinary-class prime estimate at \(7X/4\) and \(5X/4\); \(W\) is bounded below throughout that interval. Its possible exceptional term has the same control used in the ordinary sampler. Choose \(D\) larger than

\[
             C_5\bigl(1+n\log(2n)+k\log(2M+1)+\log(1/v_B)\bigr).
\]

Here \(\log h_K=O(n\log(2n))\). Using (2) leaves a positive absolute fraction of the zero mode. Since \(W\le1\), the number of core elements \(x\in A^{-1}\) with \(P=xA\) a degree-one prime, \(X\le NP\le2X\), and \(t(x)\in B\) is consequently

\[
                       \gg \frac{w_K i_0\,v_B X}{h_K\log X}.         \tag{3}
\]

All analytic constants are independent of the translated center and the field degree; the displayed choice of \(\log X\) in (2) and the ordinary-class lower bound have polynomial cost in the stated parameters. The finite Fourier polynomial above can have exponentially many terms. It appears solely in the counting proof.

## Density of one chart for every mask

Choose a rational prime uniformly among the completely split primes in \([X,2X]\), taking \(X\to\infty\) for each fixed field first. Fix a standard subfield \(E\) of degree \(2a\ge2\), put \(b=n/2\), \(m=b/a>1\), and \(l=b-a\). The [shared chart](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md#all-masks-above-one-prepared-prime) requires \(P=(f)(JO_K)^{-1}\) over \(p\), an integral lower ideal \(J\) with \(N_EJ\le\exp(A[E:\mathbf Q])\), \(q_0(f)\le K_0p^{2/n}\), and within-fiber squared distortion at most \(C\) for every product of a subset of the conjugates of \(f\). Fix \(A>0\), \(C,K_0>1\). For \([E:\mathbf Q]=O(\log^2 n)\) this certificate has relative density \(n^{-n}\exp(O_C(n))\), with upper and lower bounds of this form. Each rational prime has \(n\) equivalent orientations.

Write \(h_F,R_F\) for class numbers and regulators, with doubled complex logarithms. Without the norm and shape restrictions the class condition has density \(h_E/h_K\) because norm after extension raises classes to the power \(m\), coprime to the odd dyadic class number. In each admissible class the centered vector \(x=(\log|\sigma f|^2)_\sigma-\operatorname{mean}\), on conjugate pairs, is Haar distributed modulo log units by the Hecke character argument above. [Ordinary classes and regulator estimates](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md#prime-density-and-the-regulator-cancellation)

For an upper bound subtract the mean in each embedding fiber to obtain \(z\). Changing \(J\) within its lower class adds only a fiber-constant vector to \(x\). For \(\delta\in\operatorname{Gal}(K/E)\) the maximizing mask selects the positive log differences. Counting conjugate pairs gives \(\|z-\delta z\|_1\le\log C\). Averaging gives \(\|z\|_1\le\log C\), of volume at most \((2\log C)^l/l!\) in coordinates deleting one slot per fiber. The projected unit lattice is discrete since \(m\) times the projection preserves log units. To get its deleted-coordinate covolume, divide \(\sqrt b R_K\) by the kernel covolume, then by \(m^{a/2}\) for coordinate deletion. The kernel contains the repeated lower units, of covolume \(m^{(a-1)/2}\sqrt a R_E\), giving a projected covolume at least \(m^{1-a}R_K/R_E\). Multiplying the resulting Haar bound by \(h_E/h_K\) allows every lower class.

For the lower bound take \(J=O_E\) and log range at most \(s=\log(C)/n\). Every subset passes and \(q_0(f)\le e^s p^{2/n}\). The range has deleted-coordinate volume \(s^{b-1}\) by partition at the minimum coordinate. For large \(n\) it injects modulo units because a nontorsion unit has coefficient grade at least two, geometric mean one and log range at least \(\log2>2s\). This gives density at least \(s^{b-1}/(h_KR_K)\). Stirling's formula and \(\log(h_KR_K)=\tfrac n2\log n+O(n)\) give the stated bounds. In the class number formula the split-prime tail in the preceding regulator estimate also bounds the zeta residue below by a constant times \(1/\log(2n)\), by Mertens' theorem.

## Finite-precision sampling and exact acceptance

Choose a rational \(M_0\ge1+\|L\|_{\infty\to\infty}\) of order \(O(n\log(2n))\) and \(w=\delta/(32M_0)\). Center the box at a rational approximation \(t_0\) to the unique \(t_\alpha\) with

\[
    L t_\alpha=(\log\alpha_v)_v-\frac1d\sum_v\log(\alpha_v)\,\mathbf1.
\]

Take \(\|t_0-t_\alpha\|_\infty<w/(8k)\). Bounds on \(\alpha\) and \(\alpha^{-1}\) in the written coefficient basis bound every \(|\log\alpha_v|\) by a polynomial in the input length. The inverse estimate for \(L_{\rm del}\) implies that \(\log(2+\|t_\alpha\|_\infty)\), and the precision needed for this linear system, are polynomial in \(n,\beta,\log(1/w)\). Here \(\beta\) is the written input length. Although \(t_0\) can be large, \(L t_0\) differs from the centered log weights by at most \(M_0w/(8k)\). In the box padded to halfwidth \((1+1/k)w\), each centered log-square differs from the target by at most \((2+1/8)M_0 w\). The oscillation of the differences is less than \(\delta/2\), and \(e^{\delta/2}<1+\delta\). In degree two there is no box or inverse to compute.

Draw \(NA\cdot T\) uniformly from \([X/2,3X]\), \(t\) uniformly from the padded box, and the \(d\) arguments independently uniformly from \([0,2\pi)\). Invert the log-square coordinates above to get \(z\in\mathbf C^d\). The Euclidean distribution is uniform on this region: polar coordinates give \(2^{-d}T\,dl\,d\theta\) for the log-square vector \(l\), and the Jacobian from \((\log T,t)\) to \(l\) is \(R_{\mathcal C}\). Its volume and the centered cell volume of the ordinary real embedding basis \(\mathcal B\) of \(A^{-1}\) are

\[
 V_{\rm pad}=(5/2)(1+1/k)^k\pi^d R_{\mathcal C}\frac{X}{NA}v_B,
 \qquad v_0=2^{-d}\frac{\sqrt\Delta}{NA}.
\]

Use the ordinary-class construction for the empty-box case. For \(k>0\), choose an integer \(W_0\) of polynomial numerical size so that \(2^{W_0}\) bounds the cell radius, \(\|\mathcal B^{-1}\|\), \(NA\), \(1/NA\) and \(n\). Rational matrix bounds suffice because the power-basis embedding is a scaled isometry. At every core point each complex radius is at least

\[
 r_{\min}=(X/NA)^{1/n}\exp[-(\|L t_\alpha\|_\infty+1)/2].
\]

Increasing \(X=2^j\) so that \(C n^2(1+\|L_{\rm del}^{-1}\|)2^{W_0}/r_{\min}<\min(w/(2k),1/(3n))\) places each full centered basis cell of a core generator inside the padded region. Indeed changing \(z\) by at most the cell radius perturbs each log-square by \(O(2^{W_0}/r_{\min})\). Summing bounds the change in \(\log T\), and applying the deleted-row inverse to the centered change bounds the change in \(t\). These inequalities leave room at both radial endpoints and all faces, including a center on the core boundary. In addition to (2) and the ordinary-class height, it suffices to take

\[
  j\ \ge\ C' n\bigl(W_0+n\log(2n)+|\log NA|
                  +\|L t_\alpha\|_\infty+\log(2k/w)+1\bigr).
\]

All thresholds have explicit effective polynomial upper bounds. Finite draws use the leading random binary digits of normalized interval variables. On the padded region the maximum radius is at most \((3X/NA)^{1/n}\exp[(\|L t_\alpha\|_\infty+1)/2]\). Differentiating the radial, angular and log-shape maps thus gives a bound \(\exp(\operatorname{poly}(n,\beta,j,\log(1/w)))\) on the Lipschitz constant of the normalized draw followed by \(\mathcal B^{-1}\). The same bounds and \(\log(2+\|t_0\|_\infty)\) price numerical evaluation of the elementary functions and matrix products. Choose enough bits to make the total error in each basis coordinate less than \(1/(10n)\). When the coupled continuous draw belongs to the centered cell scaled by \(1-1/(2n)\), nearest-integer rounding returns its center. These cells retain at least a constant fraction of their volume and have disjoint interiors.

Multiplying (3) by the resulting probability \(\gg v_0/V_{\rm pad}\) per core generator gives success probability

\[
     \gg \frac{w_K\sqrt\Delta}{(2\pi)^d h_K R_K\log X}
       =\frac1{\operatorname{Res}_{s=1}\zeta_K(s)\log X}
\]

up to an absolute factor, by \(R_{\mathcal C}=i_0R_K\) and the analytic class number formula. The dyadic fields have \(\operatorname{Res}_{s=1}\zeta_K(s)\le n^{O(1)}\). The proof compares the Euler sum for split rational primes with the rational prime sum uniformly at \(s\downarrow1\). Thus independent trials have expected polynomial total bit cost. [Dyadic residue bound](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md#prime-density-and-the-regulator-cancellation)

For a rounded \(x\) test \(P=xA\subseteq R\) by HNF, require \(NP=p\in[X,2X]\) to be a rational prime by exact primality testing, and recover \(r\) by reduction of \(\zeta_{2n}\) in the order of size \(p\). Verify \(P=(p,\zeta_{2n}-r)\) and \(r^n=-1\bmod p\). For the distortion test put \(b=x\bar x/\alpha\). For each \(\sigma\in\operatorname{Gal}(F/\mathbf Q)\) test that \((1+\delta)b-\sigma b\) is nonnegative at every real embedding. This is exact polynomial-bit algebra, for example by the positive semidefiniteness of its rational trace form on \(F\). Since \(b\) is totally positive these tests are precisely (1). The shrunken core cells recovered above pass with strict slack. All accepted outputs, including any from other cells, satisfy the requested contract.

## Returning an original shortest word

In a supplied integral basis of the lattice \(A\), clear the common denominator \(h\) of its rational grade form, so all \(q_\alpha\)-values lie in \(h^{-1}\mathbf Z\). Take \(B=q_\alpha(w_0)\) for any nonzero input basis element and set

\[
          \delta=\frac{1}{8(1+hB)}.
\]

Both \(\log(1/\delta)\) and the written height of \(B\) are polynomial. Write \(\mu=\min_{z\in A\setminus\{0\}}q_\alpha(z)\) and \(c=\min_v |x_v|^2/\alpha_v\). The exact acceptance test implies

\[
             c\,q_\alpha(z)\le q_0(xz)\le c(1+\delta)q_\alpha(z).
\]

A source nonminimum has grade at least \(\mu+1/h\). The rational inequality \((2\delta+\delta^2) B<1/h\) gives \(\mu+1/h>(1+\delta)^2\mu\). Hence an exact shortest word \(y\) of the canonical prime lattice \(P\) always gives an original shortest word \(y/x\). Its source grade is evaluated in the original rational form. More precisely, if \(\mu_0(P)\) is the canonical squared minimum, then

\[
   x\,\operatorname{Min}_{q_\alpha}(A)
       =\{\,y\in P\setminus\{0\}:q_0(y)\le(1+\delta)\mu_0(P)\,\}.
\]

Indeed \(\mu_0(P)\in[c\mu,c(1+\delta)\mu]\), and every source nonminimum lies above \(c(1+\delta)^2\mu\) after transfer. This accounts for a possible splitting of source ties under canonical grades. A single shortest-vector query suffices to return one original optimizer. The displayed slightly enlarged ball is the readout if all ties are requested.

For a rational Gram and a unary cyclotomic marking, an arbitrary nonzero cyclic vector and its rotations give the polynomial-bit ideal chart. Inverting the trace pairing gives its totally positive \(\alpha\). The reduction uses one **canonical integral prime ideal** instance of the same ring degree, of polynomial bit height. In particular an exact \(2^{O(\log^2 n)}\operatorname{poly}(\text{bit height})\) algorithm for all such prime inputs would give the same expected bound on all invariant weighted unary inputs. The construction permits a binary-large \(p\); it requires no bound polynomial in \(n\) on the numerical prime. Finding the shortest vector in that prime ideal is the remaining solver call. [Extracting the ideal and its metric](HIDDEN_UNIMODULAR_REDUCTION_TO_ONE_SPLIT_PRIME.md#extracting-the-ideal-and-its-metric)

## A prescribed complex direction up to one positive scale

Let \(\xi_v\ne0\) be given at each of the \(d\) chosen complex embeddings, with conjugate values at their paired embeddings. The sampler can also return a positive dyadic rational \(s\) for which

\[
                     \max_v\left|\frac{x_v}{s\,\xi_v}-1\right|
                            \le\delta .                              \tag{4}
\]

The expected cost remains polynomial in \(n,\beta,\log(1/\delta)\). One concrete input format encodes the real and imaginary parts of each \(\xi_v\) by integer polynomials and rational isolating intervals. Polynomial-time approximations suffice more generally if accompanied by certified enclosures and a supplied polynomial-sized numerical \(U\) with \(e^{-U}\le|\xi_v|\le e^U\). For the algebraic format a suitable \(U\) follows from the written degrees and heights of the nonzero parts. Formula (4) bounds the operator norm of \(s^{-1}M_x M_\xi^{-1}-1\) on \(K\otimes_{\mathbf Q}\mathbf R=\mathbf C^d\), where \(M_\xi\) acts by \(\xi_v\) on the \(v\)-th component.

Take the **squares** of the \(k\) explicit real units. They are positive at every real place and generate a torsion-free subgroup \(\mathcal C_+\). Its log matrix is \(L_+=2L\), its log index is \(i_+=2^k i_0\), and its row-deleted determinant is \(R_+=i_+R_K\). Use the preceding centered log coordinates \(t\) with \(L_+\), and append the \(d\) angular coordinates \(\varphi_v=\arg(z_v)/(2\pi)\) taken modulo one. The full torus has dimension \(b=k+d=n-1\). The combined image of the full unit group in this torus has cardinality \(w_K i_+\): a unit with integral \(t\) can be divided by an element of \(\mathcal C_+\) with those same logs. The quotient is a root of unity, and all its arguments vanish only for the identity. Thus the kernel is exactly \(\mathcal C_+\). For each prime \(P=xA\), a point of its translated finite subgroup in the projected box now gives exactly one actual generator after lifting the log coordinates to that box. The angular coordinates already specify the individual torsion multiple.

A frequency \((a,m)\in\mathbf Z^k\times\mathbf Z^d\) surviving this finite-group sum yields an unramified Hecke character with factors \(|z_v|^{2i b_v}(z_v/|z_v|)^{m_v}\), up to the uniform inverse convention. The \(b_v\) are the same centered shifts as above with \(L_+\) in place of \(L\). If \(m\ne0\), the doubled angular exponents prevent \(\chi^2\) from being a norm power. If \(m=0,\ a\ne0\), the nonzero centered \(b_v\) do so. The completed local factors at complex places are \(\Gamma_{\mathbf C}(s+|m_v|/2+ib_v)\). In the proof of (2) use

\[
 \log(2\Delta)+n\log(3+\|m\|_\infty+\|(b_v)\|_\infty+|t|)
\]

for the logarithmic conductor bound, and include \(\log(3+\|m\|_\infty)\) in \(H\). The same logarithmic-derivative calculation gives the zero-free region for every nonzero joint frequency. Shift the Mellin contour to \(\Re s=-1/4\). This line stays at least \(1/4\) from every integral or half-integral gamma-pole real part. At most \(d\) trivial zeros at real part zero are crossed. The reflected Euler derivative is bounded by \(O(n)\) at \(5/4\), and the new-line normalized error is \(O_W(X^{-5/4}L_0)\). The threshold \(C H^3\) in (2) still suffices. [Archimedean factors for general unitary Hecke characters, §10.1](https://www.impan.pl/shop/publication/transaction/download/product/82943#page=13)

Choose \(M_+\ge\max(8,1+\|L_+\|_{\infty\to\infty})\) of order \(O(n\log(2n))\), and \(w=\delta/(512 M_+)\). Center the \(k\) log coordinates at the solution for the centered vector \((\log|\xi_v|^2)_v\) and the \(d\) angular coordinates at \(\arg(\xi_v)/(2\pi)\). It suffices to approximate every center within \(w/(8b)\), using circle distance for the angles. Use the halfwidth \(w\) on each coordinate and pad all halfwidths by \(1+1/b\). Each padded coordinate differs from its true center by less than \(3w\), with angular distance taken modulo one. Fix any one place \(v_0\) and set \(s_0=|x_{v_0}|/|\xi_{v_0}|\) for a core generator. The log of \(|x_v|/(s_0|\xi_v|)\) has absolute value at most \(3M_+w\): subtracting the anchor log-square doubles the maximum centered error, then passing to ordinary moduli halves it. The difference in argument has a representative of absolute value at most \(6\pi w\). Thus

\[
        \max_v |x_v/(s_0\xi_v)-1|
             \le \exp((3M_++6\pi)w)-1 <\delta/8 .
\]

In degree two the log part is empty and only the angular interval is used.

Apply the finite Fejér minorant in all \(b\) coordinates. Its mean is \(\gg v_B=(2w)^b\) at bandwidth \(M\ge C b/(w v_B)\), and the sum of its absolute coefficients is at most \((2M+1)^b\). All the character parameters have polynomial logarithmic height. The ordinary-class main term and (2) give \(\gg w_K i_+ v_B X/(h_K\log X)\) core generators. The padded region has Euclidean volume

\[
       (5/2)(1+1/b)^b\pi^d R_+(X/NA)v_B .
\]

Indeed \(d\theta=(2\pi)^d\,d\varphi\) on angular boxes in normalized coordinates, and the radial and log-shape Jacobian now contains \(R_+\). Angles can be drawn on any real lift of each interval, even across its circle seam. Translating a core center by its lattice cell changes each normalized angle by \(O(2^{W_0}/r_{\min})\). The previous height and finite-precision argument, with \(b\) in the padding, ensures that each such cell fits in the expanded region and its uniform shrunken cell rounds correctly. Both the narrow angular volume and the enlarged unit index cancel from the success probability.

Compute a positive dyadic \(s\) within relative \(\delta/32\) of \(s_0\) using certified rounding. Its written bit length is polynomial. In fact for every nonzero rounded \(x\) with coefficient denominator \(D_x\), one has \(|N x|\ge D_x^{-n}\), hence \(\min_v|x_v|\ge D_x^{-n}/\max(1,\|x\|_1)^{n-1}\) in the power basis. Both this lower bound and the coefficient upper bound have polynomial logarithm. Test \(|x_v-s\xi_v|^2\le\delta^2s^2|\xi_v|^2\) separately at each place, in addition to the ideal and prime tests. For the algebraic inputs each comparison combines elements of \(K\) and only the two written real data at that place, so no field compositum across all input places is required. With certified approximation oracles accept only a certified strict comparison and discard unresolved tests at a fixed polynomial-bit precision. For example, compute \(|x_v/(s\xi_v)-1|\) within absolute error \(\delta/8\) using the lower bounds for \(s\) and \(|\xi_v|\), and require its certified upper endpoint to be below \(\delta\). The displayed core margin ensures every core generator passes. Therefore the expected trial bound for (4) is again polynomial and every returned scaling is certified.

## Prescribing the full generator residue at two

Let \(\pi=1-\zeta_{2n}\), \(t\ge1\), \(a=v_\pi(A)\), and let \(b_0\) be an arbitrary unit of \(R/\pi^tR\). The same expected classical polynomial-time algorithm can simultaneously impose (4) and

\[
                         \pi^a x\equiv b_0\bmod \pi^t .               \tag{5}
\]

The cost now includes \(\operatorname{poly}(t)\). For a rational dyadic modulus \(2^e R\) one takes \(t=ne\). The unit condition in (5) is necessary for \(xA\) to be prime away from two. The earlier dyadic sampler prescribed \(x/\bar x\); its class-count and affine-cell arguments apply here with the full ray group and a larger explicit unit subgroup. [Dyadic transport sampler](DYADIC_PHASE_CONTROL_ON_A_PRESCRIBED_SPLIT_PRIME.md)

Normalize by \(A'=\pi^{-a}A,\ x'=\pi^a x,\ \xi'_v=(\pi_v)^a\xi_v\). Then \(x'A'=xA\) and \(x'_v/\xi'_v=x_v/\xi_v\). The valuation \(a\) is obtained from the written ideal by dyadic ideal membership. Its absolute value is polynomial in the degree and the input length: if \(d_0 A\subseteq R\), the valuation of this integral ideal is at most \(\log_2 N(d_0 A)\), and \(v_\pi(d_0)=n v_2(d_0)\). This also prices the powers of \(\pi\) and all embedding bounds after normalization. Work with \(v_\pi(A')=0\) below.

Reduction of \(A'^{-1}\) modulo \(\pi^t\) is onto, with kernel \(\pi^t A'^{-1}\), by local invertibility. The ideal is dyadically integral and its basis denominators can be taken odd. Compute an offset \(y_0\in A'^{-1}\) reducing to \(b_0\) by normal forms. The lattice for rounding is now \(y_0+\pi^t A'^{-1}\); its cell volume is \(2^t v_0\) for the \(A'^{-1}\) cell volume \(v_0\). Norm and coordinate bounds for its offset, basis and inverse still have polynomial logarithm in \(n,t,\beta\).

Put \(G=(R/\pi^tR)^\times\), \(M_2=|G|=2^{t-1}\), and \(U_1=\ker(R^\times\to G)\). Write \(g=[R^\times:U_1]\). To keep the prescribed **element** residue, replace \(\mathcal C_+\) by \(\mathcal C_*=(\mathcal C_+)^{M_2}\). Its units are totally positive and congruent to one modulo \(\pi^t\). The log matrix is \(L_*=M_2 L_+\), its row-deleted determinant is \(R_*=M_2^k i_+ R_K\), and

\[
                     [U_1:\mathcal C_*]=w_K M_2^k i_+/g .
\]

Only binary scaling of the log matrix is required. Computing the algebraic coordinates of these high unit powers would be unnecessary. Set \(M_*\ge\max(8,1+\|L_*\|_{\infty\to\infty})\) of order \(O(M_2 n\log(2n))\) and take \(w=\delta/(512M_*)\) in the joint box. Then \(\log(1/w)=O(t+\log(2n)+\log(1/\delta))\). The log center for \(\xi'\) in this basis is divided by \(M_2\); the inverse bound for its row-deleted matrix is also divided by \(M_2\). Throughout the padded patch the physical centered log-squares remain within \(3M_*w\) of the given target. Thus the radii in the actual sampled region and the number of precision bits keep the preceding polynomial bounds, even if a full fundamental parallelotope would have very large radii.

Let \(\mathcal H\) be the full ray class group of \(K\) modulo \(\pi^t\). Its order is \(h_K M_2/g\) by the ray class exact sequence. A prime \(P\) away from two has a generator \(P=x'A'\) with the required residue precisely when its ray class is that of \(y_0 A'\). In that case the qualifying generators form a \(U_1\)-coset. Their joint angle and log torus images have cardinality \([U_1:\mathcal C_*]\), including at \(t=1\). The kernel on \(U_1\) is exactly \(\mathcal C_*\), by the modulus and angle argument above.

The zero-frequency estimate holds uniformly for **this specified ray class**. Its ray class field \(L/K\) is abelian and is normal over \(\mathbf Q\), because \(K/\mathbf Q\) is Galois and the full modulus \(\pi^tR\) is invariant. Only two ramifies over \(\mathbf Q\). Thorner–Zaman's Theorem 1.4 applied to \(L/K\) uses the full abelian subgroup, with logarithmic conductor parameter at most \(\log(\Delta\,2^t n^n)\). Their Theorem 3.1 makes a possible exceptional zero a real **simple zero of \(\zeta_L\)**. By Heilbronn's Theorem 1, every real simple zero for a finite normal \(L/\mathbf Q\) is a zero of the zeta function of the compositum of its quadratic subfields. Here this compositum is contained in \(\mathbf Q(\zeta_8)\), since the only possible fundamental discriminants of quadratic fields ramified solely at two are \(-4,8,-8\). [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6) · [Theorem 3.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=15) · [Heilbronn, Theorem 1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C5957B0EA95C11C03686CE62D407E1DC/S0008414X00050926a.pdf/on-real-zeros-of-dedekind-functions.pdf#page=1)

None of the resulting zeta factors has a real zero in \((0,1)\). The alternating eta series gives \(\zeta(u)<0\) for \(0<u<1\). For \(f(x)=x^{-u}\), \(u>0\), the primitive characters of discriminant \(-4\) and \(-8\) give strictly positive sums on every period by decrease of \(f\). For discriminant \(8\) the block at \(a=8j+1\) is \(f(a)-f(a+2)-f(a+4)+f(a+6)>0\) because \(f\) is strictly convex. These block series converge by periodic cancellation. The exceptional term is consequently absent. The remaining relative errors in Theorem 1.4 are \(O(\exp[-c\log X/\log(\Delta 2^t n^n)]+\exp[-c\sqrt{\log X/n}])\). Subtracting at \(5X/4\) and \(7X/4\) gives \(\gg X/(|\mathcal H|\log X)\) prime ideals in that interval for an effective polynomial lower bound on \(\log X\) in \(n,t\). Removing residue degrees above one costs \(O(n\sqrt{2X})\), negligible since \(\log|\mathcal H|\le O(n\log(2n)+t)\).

For a nonzero joint frequency sum first over \(U_1/\mathcal C_*\). A surviving archimedean character defines a character on the principal ideals generated by elements congruent to one modulo \(\pi^t\). Extend it to the prime-to-two ideals; its finite conductor divides \(\pi^t\). For \(P=x'A'\) in the specified ray class, evaluate on \(P/(y_0A')=(x'/y_0)\) and multiply by the fixed archimedean value at \(y_0\). The finite projector now averages over the characters of \(\mathcal H\). For every resulting twist the completed primitive conductor adds at most \(t\log 2\) to \(L_t\) in the analytic estimate (using the ordinate as the subscript there). This also holds for the square of the character. For the \(3+4\cos+\cos2\) inequality remove the Euler factors at \(\pi\) from all three functions; restoring a missing factor changes the logarithmic derivative by \(O(1)\) on \(\Re s>1\). Deleting that prime from the smooth primitive prime-power formula costs \(O(\log(2X))\). The nonzero angular or centered radial part still excludes a pole for the squared character. Thus all nonzero frequencies obey (2) with \(H\) enlarged to include \(t\log 2\). One can choose \(D\gg 1+\log|\mathcal H|+(n-1)\log(2M+1)+\log(1/v_B)\) at Fejér bandwidth \(M\). The resulting \(\log X\) is polynomial in \(n,t,\beta,\log(1/\delta)\).

The core-generator lower bound becomes

\[
      \gg \frac{X}{|\mathcal H|\log X}\,
              \frac{w_K M_2^k i_+}{g}\,v_B.
\]

In the padded volume the regulator \(R_+\) is replaced by \(R_*\). Rounding in the affine basis of the prescribed residue multiplies the cell volume by \(2^t\). Multiplying the count by its shrunken-cell probability therefore changes the preceding regulator-cancelled lower bound only by the absolute factor \(2^t/M_2=2\). Precision for the larger cell and offset is included when choosing the height of \(X\). After normalization, verify \(x'A'=P\), the residue \(x'\bmod\pi^t=b_0\), and (4) on \(x=\pi^{-a}x'\). Hence all accepted certificates satisfy both (4) and (5). No ray class group, residue-class table or high algebraic unit power is constructed.
