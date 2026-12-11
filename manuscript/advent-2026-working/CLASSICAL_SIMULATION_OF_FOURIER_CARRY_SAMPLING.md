# Classical sampling of Fourier carry laws

Alexander Kolpakov — Advent 2026

Working Chapter 37, 11 December 2026.

The Fourier circuit in [Chapter 36](FOURIER_CARRY_SAMPLING_AND_EQUATIONS_ON_AN_ORIGINAL_MINIMUM.md) prepares a phase on a cyclic group and then measures its Fourier transform. A direct evaluation of its probabilities would sum over a modulus that can be exponentially large. Nevertheless, at a separately certified scale, its measured distribution has a classical polynomial-time sampler. The sampler uses one short frequency list per physical coordinate. A dual-lattice bound makes the resulting frequency sums distinct, so no exponentially large product list is formed.

The argument concerns the original zero-offset phase. It does not randomize the physical coordinate offsets or assume that a coherent alias sum is already a mixture. A finite Fejér approximation gives a bound on the actual phase vector first. Only after proving that its frequency sums are distinct do we replace its measured law by independent scalar draws.

This has two consequences. At a scale satisfying both the dual-separation and LLL bounds, the all-input forward tag-section operation of Chapter 36 is entirely classical. In unary rank, even the earlier paired scale already suffices to simulate the Fourier samples classically, although that version still uses the canonical-filtration algorithm for its readout. The same approximation also gives an upper bound on the probability of a proper cut obtained by capturing an actual first-word tag pair. This is a limitation of that particular capture mechanism, not an exact shortest-vector algorithm or a general impossibility theorem.

## 1. The actual conditional distribution

Let \(n\ge2\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta]\). Use the standard power basis on each of \(r\) tracks. Its ordinary dimension is \(N=rn\), and the squared coefficient norm is
\[
 q_0(x)=\frac1n\operatorname{Tr}_{K/\mathbb Q}
                    \left(\sum_{\nu=1}^r x_\nu\bar x_\nu\right).
 \tag{37.1}
\]
Let \(q>1\) be odd. The written cyclic data consist of a root \(t^n=-1\bmod q\) and an integral vector \(u\), whose track coordinates are \(u_{\nu,j}=c_\nu t^j\bmod q\), with
\[
 \gcd(q,u_1,\ldots,u_N)=1,\qquad
 V=\mathbb Z^N+\mathbb Z\,u/q.
 \tag{37.2}
\]
Individual amplitudes \(c_\nu\) may be nonunits. The gcd condition says that \(u/q\) has order \(q\) modulo the coefficient cube. We keep fixed integer lifts of \(u\); all bit bounds include their written size.

For an integer \(z\), write \([z]_q\) for its representative in
\[
 \left[-\frac{q-1}{2},\frac{q-1}{2}\right].
\]
Center vectors coordinatewise and put \(x(k)=[ku]_q/q\). The geometric strings give
\[
 S=\frac{\|u\|^2}{q}\in\mathbb Z.
 \tag{37.3}
\]
Indeed, at every prime dividing \(q\), the order of \(t\) is exactly \(2n\). Thus \(t^2-1\) is a unit modulo \(q\), and each track's geometric sum \(\sum_{j<n}t^{2j}\) vanishes. This proof needs no unit amplitude.

The discriminant coordinate of the centered word is
\[
 D(k)=S k\,2^{-1}-u\cdot x(k)\pmod q.
\]
Here \(2^{-1}\) is the inverse modulo \(q\), while \(u\cdot x(k)\) is an integer: writing \(x(k)=ku/q-z\) gives \(u\cdot x(k)=kS-u\cdot z\).

For a fixed \(b\bmod q\), set \(\alpha=bS\,2^{-1}\bmod q\), and define \(e_q(z)=\exp(2\pi iz/q)\). The actual phase and its plus-sign Fourier law are
\[
 \begin{split}
 f_b(k)&=e_q(\alpha k)
       \exp\!\left(-\frac{2\pi i b\,u\cdot[ku]_q}{q^2}\right),\\
 \psi_b(a)&=\frac1q\sum_{k\bmod q}f_b(k)e_q(ak),\qquad
 p_b(a)=|\psi_b(a)|^2.
 \end{split}
 \tag{37.4}
\]
The phase in the second exponential uses ordinary rational division. Formula (37.4) is exactly \(e_q(bD(k))\), not an approximation or a changed offset convention.

The Euclidean dual is
\[
 V^*=\{z\in\mathbb Z^N:z\cdot u=0\bmod q\}.
 \tag{37.5}
\]
Let \(\lambda_1(V^*)\) denote its shortest nonzero length.

**Theorem 1 (classical simulation at separated dual scale).** Fix a rational \(0<\varepsilon\le1/4\) and an integer
\[
 L\ge\frac{48N^2}{\varepsilon^2}.
\]
Suppose a written certificate proves
\[
                 \lambda_1(V^*)>2L\sqrt N.
 \tag{37.6}
\]
There is a bounded classical randomized algorithm which, for every fixed \(b\), samples a distribution within total variation \(\varepsilon\) of \(p_b\), uniformly in \(b\). Its bit cost is polynomial in \(N,L,\log q\), the original written lifts, and \(\log(1/\varepsilon)\). It forms \(N\) lists of length \(2L+1\), not a list of \(q\) labels or \((2L+1)^N\) tuples.

The dependence on accuracy is polynomial in \(1/\varepsilon\) through \(L\). It is not asserted to be merely polynomial in \(\log(1/\varepsilon)\). The construction samples a measured law; it does not classically reproduce the pure phase state or an arbitrary coherent continuation.

We prove the theorem, with a small error reserve useful later, in Sections 2–5.

## 2. Separate an integer character from each coordinate

The \(i\)-th physical coordinate runs on the grid of order
\[
                      q_i=\frac q{\gcd(u_i,q)}.
 \tag{37.7}
\]
In fact \(q_i e_i\in V^*\), so (37.6) implies \(q_i>2L\). In particular no coordinate is zero modulo \(q\) at this scale. As \(k\) ranges uniformly modulo \(q\), the value \([ku_i]_q/q\) runs uniformly through the centered \(q_i\)-grid.

Write
\[
                  \frac{bu_i}{q}=h_i+\delta_i,
                  \qquad h_i\in\mathbb Z,\quad
                  |\delta_i|\le\frac12,
 \tag{37.8}
\]
using a nearest integer. The reduced denominator divides the odd number \(q_i\), so no half-integer ambiguity occurs. Since centering subtracts an integer, the \(i\)-th factor in (37.4) is exactly
\[
 e_q(-h_i u_i k)\,g_i(k),\qquad
 g_i(k)=\exp\!\left(-2\pi i\delta_i\frac{[ku_i]_q}{q}\right).
 \tag{37.9}
\]
The large integer part has become an exact character. The remaining parameter \(\delta_i\) lies in a fixed interval.

For an odd integer \(Q\), define the real Dirichlet quotient
\[
 D_Q(y)=\frac1Q\sum_{z=-(Q-1)/2}^{(Q-1)/2}e^{-2\pi i yz/Q}
       =\frac{\sin(\pi y)}{Q\sin(\pi y/Q)}.
 \tag{37.10}
\]
At a removable singularity use its continuous value. The equality follows by summing a finite geometric progression; pairing the positive and negative indices makes the sum real.

On the \(q_i\)-grid, the discrete Fourier coefficients of \(g_i\) are
\[
                    D_{q_i}(e+\delta_i),
 \tag{37.11}
\]
where \(e\) is represented between \(-(q_i-1)/2\) and \((q_i-1)/2\). The sign is worth recording. We expand in the positive characters \(e_q(eu_i k)\), so the coefficient is the average of \(g_i\) against the negative character; this adds \(e\) to \(\delta_i\).

## 3. A finite Fejér approximation with a uniform bound

A sharp frequency truncation need not remain bounded by one. Instead use the Fejér taper
\[
 w_L(e)=
 \begin{cases}
  1-|e|/(L+1),&|e|\le L,\\
  0,&|e|>L,
 \end{cases}
\]
and set
\[
 P_i(k)=\sum_{|e|\le L}a_i(e)e_q(eu_i k),\qquad
 a_i(e)=w_L(e)D_{q_i}(e+\delta_i).
 \tag{37.12}
\]
The corresponding kernel on the \(q_i\)-grid is
\[
 \sum_{|e|\le L}w_L(e)e^{2\pi i ez/q_i}
 =\frac1{L+1}\left|\sum_{j=0}^{L}e^{2\pi i jz/q_i}\right|^2.
 \tag{37.13}
\]
It is nonnegative. Its grid average is one because \(q_i>2L\), so its only constant character is the term \(e=0\). Convolution with this kernel is a convex average of values of \(g_i\). Therefore
\[
                         |P_i(k)|\le1
 \tag{37.14}
\]
at every grid point.

Discrete Parseval gives
\[
 \mathbb E_k|g_i(k)-P_i(k)|^2
 =\sum_e|1-w_L(e)|^2|D_{q_i}(e+\delta_i)|^2.
 \tag{37.15}
\]
The coordinate need not be independent of any other coordinate: its own marginal is the uniform grid, which is all this identity uses.

For \(1\le |e|<q_i/2\), we have
\[
 |e+\delta_i|\ge |e|-\frac12,\qquad
 |e+\delta_i|\le\frac{q_i}{2}.
\]
The inequality \(|\sin(\pi y/q_i)|\ge2|y|/q_i\) on this interval gives
\[
 |D_{q_i}(e+\delta_i)|^2
          \le\frac1{4(|e|-1/2)^2}.
 \tag{37.16}
\]
Inside the window, the factor \(1-w_L(e)\) is \(|e|/(L+1)\). Using \(|e|/(|e|-1/2)\le2\), both signs together contribute at most
\[
                     \frac{2L}{(L+1)^2}\le\frac2L.
\]
Outside the window the contribution is at most
\[
 \frac12\sum_{e=L+1}^{\infty}\frac1{(e-1/2)^2}
 \le\frac1{2(L-1/2)}\le\frac1L.
\]
The \(e=0\) error is zero. Hence the exact finite-grid estimate is
\[
                    \mathbb E_k|g_i-P_i|^2\le\frac3L.
 \tag{37.17}
\]

## 4. Why the product distribution becomes legitimate

Let \(|f\rangle=q^{-1/2}\sum_k f_b(k)|k\rangle\). Replace every \(g_i\) in (37.9) by \(P_i\), keeping the exact common character
\[
                   e_q\!\left((\alpha-\sum_i h_i u_i)k\right).
\]
Call the resulting, possibly unnormalized, vector \(|P\rangle\).

Telescoping the product gives a sum of \(N\) differences, each multiplied by factors of modulus at most one. Cauchy–Schwarz and (37.17) imply
\[
 \begin{split}
 d^2:=\||f\rangle-|P\rangle\|^2
 &\le N\sum_i\mathbb E_k|g_i(k)-P_i(k)|^2\\
 &\le\frac{3N^2}{L}.
 \end{split}
 \tag{37.18}
\]
There is still no independence assumption on the physical coordinates.

Now consider the map on integer frequency tuples
\[
 [-L,L]^N\cap\mathbb Z^N\longrightarrow\mathbb Z/q,
 \qquad e\longmapsto\sum_i e_i u_i.
 \tag{37.19}
\]
It is injective. If two tuples gave the same value, their nonzero difference would belong to \(V^*\), by (37.5), and would have length at most \(2L\sqrt N\), contrary to (37.6).

Expand the product in \(|P\rangle\), and apply the plus-sign Fourier transform. A tuple \(e\) contributes to precisely the output
\[
             a=-\alpha+\sum_i h_i u_i-\sum_i e_i u_i\pmod q
 \tag{37.20}
\]
with amplitude \(\prod_i a_i(e_i)\). Injectivity says that no other tuple contributes to that same output. This is the point where possible coherent collisions have actually been excluded.

Put
\[
                       Z_i=\sum_{|e|\le L}|a_i(e)|^2.
\]
Then
\[
               \||P\rangle\|^2=\prod_i Z_i.
 \tag{37.21}
\]
The central coefficient gives a uniform scalar lower bound:
\[
 D_{q_i}(\delta_i)\ge\frac{\sin(\pi|\delta_i|)}{\pi|\delta_i|}
                     \ge\frac2\pi,
 \qquad Z_i\ge\frac4{\pi^2}>\frac13.
 \tag{37.22}
\]
The continuous value is one when \(\delta_i=0\). In particular \(|P\rangle\ne0\).

The normalized Fourier law of \(|P\rangle\) is therefore obtained by independent draws
\[
          \Pr[e_i=e]=\frac{|a_i(e)|^2}{Z_i},
 \tag{37.23}
\]
followed by (37.20). This conclusion is derived from the actual phase-vector approximation and the exact injectivity argument. It is not an assumed physical-dual mixture.

Since \(\|f\|=1\), the triangle and reverse-triangle inequalities give
\[
 \left\||f\rangle-\frac{|P\rangle}{\|P\|}\right\|
 \le d+|1-\|P\||\le2d.
\]
Unitary Fourier transformation preserves that bound. Measurement cannot give total variation larger than the distance of the two pure-state vectors, so the exact product sampler differs from \(p_b\) by at most
\[
                  2\sqrt3\,\frac{N}{\sqrt L}
                       \le\frac{\varepsilon}{2}.
 \tag{37.24}
\]
The possibly enormous tuple space is relevant only to the proof. The algorithm samples its coordinates separately.

## 5. Finite arithmetic and a bounded random-bit implementation

Each array (37.23) has \(W=2L+1\) entries. Its parameters are rational numbers of polynomial bit length. The trigonometric evaluations can be certified to absolute error using rational interval arithmetic. Reduction by integer periods, a polynomial-bit approximation of \(\pi\), and the ordinary Taylor remainders on a bounded interval suffice.

There is no unpriced ill-conditioning in the sine quotient. A nonzero \(e+\delta_i\) is separated from zero by at least \(1/q_i\). Its denominator argument \((e+\delta_i)/q_i\) can be as small as \(1/q_i^2\), but this costs only \(O(\log q)\) additional precision bits. The zero case is decided exactly, and the continuous value is used. The same sine inequality as in (37.16) controls division. Thus a requested absolute error on \(a_i(e)\), and then on \(|a_i(e)|^2\), has polynomial bit cost in the displayed parameters.

For completeness, the following allocation leaves room for choosing a common \(b\) later. Approximate every weight to absolute error
\[
                    \eta_{\rm wt}=\frac{\varepsilon}{32NW},
 \tag{37.25}
\]
clipping negative approximations to zero. The total scalar-weight error is at most \(W\eta_{\rm wt}\). By (37.22), the approximate normalization remains at least \(1/4\). Normalization therefore changes the probability vector by total variation at most
\[
                    4W\eta_{\rm wt}
                      \le\frac{\varepsilon}{8N}.
\]
Choose a power of two \(M\ge8NW/\varepsilon\). Round the normalized probabilities down to integer counts out of \(M\), assigning the remaining counts to one entry. Their total variation changes by at most \(W/M\le\varepsilon/(8N)\). A single uniform binary integer in \(\{0,\ldots,M-1\}\), with a cumulative-count lookup, samples this dyadic law in bounded time. No rejection loop is needed.

The joint numerical error across \(N\) independent coordinate draws is at most \(\varepsilon/4\). Adding (37.24) proves the stronger per-\(b\) bound
\[
                   \operatorname{TV}(\widetilde p_b,p_b)
                         \le\frac{3\varepsilon}{4}
                         \le\varepsilon.
 \tag{37.26}
\]
Only \(N(2L+1)\) weights are stored. The product \(\prod_iZ_i\) is never formed or used as a rejection probability.

The common value \(b\) also has a bounded implementation. Given a power of two \(M_b\), draw \(U\) uniformly from \(\{0,\ldots,M_b-1\}\) and set \(b=\lfloor qU/M_b\rfloor\). Each output has either \(\lfloor M_b/q\rfloor\) or \(\lceil M_b/q\rceil\) preimages. Its total variation from uniform is at most \(q/M_b\). Choosing \(M_b\ge q/\delta_b\) therefore costs \(O(\log q+\log(1/\delta_b))\) bits and supplies any declared allowance \(\delta_b\).

Uniformity of (37.26) in \(b\) permits the same common \(b\) to be reused in several conditionally independent draws. If there are \(s\) samples, their joint variation is at most
\[
                         \delta_b+\frac{3s\varepsilon}{4}.
 \tag{37.27}
\]
This proves Theorem 1 with a bounded clock and an explicit joint error reserve.

## 6. A fully classical forward operation on every compiled input

Recall the deterministic same-rank cyclic compiler used in Chapter 36. After a coefficient-metric reduction with the original integer grade gap, it has an integral source \(L_0\subset R^r\) of index \(d_0\) and a near-scalar map
\[
 F=sI+W_0,\qquad V=F^{-1}L_0,\qquad
 \lambda_1(V^*)\ge\frac{s-\|W_0\|_{\rm op}}{d_0}.
 \tag{37.28}
\]
The admissible scalar parameter lies in an explicitly computed factor-free progression. The least member above any binary lower bound is obtained by integer division. Thus (37.6) can be enforced by polynomially many additional bits, together with any other proved cutoff gates. The original-word inverse and the assertion that a compiled first maps to an original first are retained. Different original ties may have different compiled costs.

For fixed native rank \(r\), put \(m=r+1\). The forward tag construction uses a dyadic \(\eta\) with \(q^{-1/N}\le\eta<2q^{-1/N}\), then
\[
 \tau=64(m+1)nN\eta,\qquad B=4mnq^2\tau^2.
\]
Its target is the actual module
\[
 \mathcal M=qR^m+Re_-(A_1,\ldots,A_m),\qquad
 g(\mathcal M)\ge q^{\,2-2/(nm)},
 \tag{37.29}
\]
where \(A_s=a_s-a_0\) and \(e_-\) is the idempotent at \(\zeta=t^{-1}\). Under the separate LLL gate
\[
                       2^{nm+1}B<q^{\,2-2/(nm)},
 \tag{37.30}
\]
the classical last-Gram–Schmidt-prefix reader gives a saturated proper marked section containing every \(B\)-short tag. Its proof and exact original-bit bounds are in Chapter 36.

Use Theorem 1 for each of the \(m+1\) conditional samples, with
\[
 \varepsilon=\frac1{100(m+1)},\qquad \delta_b=\frac1{400}.
\]
Equation (37.27) bounds the joint error by \(1/100\). The necessary \(L\) is polynomial in \(N\) for fixed \(r\). Deterministic compilation enforces both (37.6) and (37.30); LLL, field closure and HNF then have polynomial bit cost on every sampled branch. No integer factorization is used.

**Corollary 2 (classical all-input tag sections).** At fixed native rank, the stronger-scale forward operation of Chapter 36 has a bounded classical randomized polynomial-time implementation in the original written input length. For a fixed first of the compiled source, its nonzero tag is captured by the returned proper target section with probability at least
\[
                         \frac{103}{400}-\frac1{100}>\frac15.
 \tag{37.31}
\]
Every returned section is exact for its actual sampled target. The algorithm does not recognize useful capture.

This corollary does not say that the inverse image in the original source is proper. It also does not price a complete original-word reader, a useful paired-ideal cut, or an arbitrary coherent continuation. Repetition gives a bank whose chance of containing a capturing branch increases; it does not identify that branch. The original quantum implementation remains valid at its original scales, where the extra separation (37.6) may not have been checked.

## 7. In unary rank the paired scale already suffices

For the rest of the chapter take \(r=1\), and write
\[
                              Q=q^{1/n}.
\]
This real number is used in inequalities, not as an additional exact algebraic input. The corresponding comparisons can be made by integer powers.

The normalized trace pairing makes \(R\) selfdual. Thus the Euclidean dual of the fractional ideal \(V\) is \(\bar V^{-1}\), an ideal of norm \(q\). For every nonzero \(z\in V^*\), the inclusion \((z)\subset V^*\) gives \(|N_{K/\mathbb Q}(z)|\ge q\). Applying AM–GM to its conjugate squares yields
\[
                       q_0(z)\ge q^{2/n},
                       \qquad \lambda_1(V^*)\ge Q.
 \tag{37.32}
\]
No shortest-vector computation is used.

The paired construction of Chapter 36 takes \(m=2\), \(\eta\ge Q^{-1}\), \(\tau=192n^2\eta\), and squared cap
\[
 E=n\eta^2+8n\tau^2
       =(n+294912n^5)\eta^2<Q^{-1}.
 \tag{37.33}
\]
In particular
\[
                              Q>294912n^5.
 \tag{37.34}
\]
For dyadic \(n\ge4\), choose
\[
       \varepsilon=\frac1{300},\qquad
       L=48n^2\,300^2=4320000n^2.
\]
Then
\[
        2L\sqrt n=8640000n^{5/2}<294912n^5<Q.
 \tag{37.35}
\]
The strict comparison already holds at \(n=4\), and its ratio increases thereafter. Equations (37.32)–(37.35) prove the separation hypothesis of Theorem 1. There is no additional height condition.

Using the finite allocation of Section 5, each conditional draw has variation at most \(1/400\). All three unary samples together contribute at most \(3/400\), and a common \(b\) within variation \(1/400\) gives the complete \(1/100\) allowance. The same \(L\) and the constants in (37.35) are retained. Degree two is a fixed-dimensional ordinary terminal; no asymptotic assertion from (37.35) is needed there.

At the original paired scale (37.33), the Fourier part is therefore classical. The canonical-prefix readout is still the quantum quasipolynomial procedure in that version. At the stronger gate \(2^{2n+1}E<Q^{-1}\), the LLL reader is classical too. Neither statement supplies a positive probability of a proper original cut.

## 8. A comparison model that makes every actual first-pair neutral

We next use the approximation as a mathematical comparison, without claiming an efficient enumeration at its chosen window size. Suppose \(Q\ge16n\), and set
\[
                        L=\left\lfloor\frac{Q}{8n}\right\rfloor.
 \tag{37.36}
\]
Then \(L\ge Q/(16n)\), and
\[
                   2L\sqrt n\le\frac{Q}{4\sqrt n}<Q
                                      \le\lambda_1(V^*).
\]
The approximation and injectivity proofs of Sections 3–4 apply at this finite \(L\), even if its numerical size is too large for a polynomial-time implementation. Exact scalar weights define an exact comparison distribution.

Its single-sample variation from the true conditional Fourier law is at most \(2\sqrt3\,n/\sqrt L\), by the first inequality in (37.24). Two samples at the same \(b\) therefore have joint variation at most
\[
                  \frac{4\sqrt3\,n}{\sqrt L}
                         \le\frac{16\sqrt3\,n^{3/2}}{\sqrt Q}.
 \tag{37.37}
\]
The estimate is uniform in \(b\), so averaging over the actual common \(b\) does not change it.

In this comparison model, two exact sampled frequency tuples satisfy
\[
 A=a_1-a_0=\sum_{j<n}z_j u_j\pmod q,\qquad
 z_j=e_{0,j}-e_{1,j},\qquad |z_j|\le2L.
 \tag{37.38}
\]
The known character terms cancel because the samples share the same \(b\). Let \(a_*\) be the unit unary amplitude, \(u_j=a_*t^j\bmod q\), and put
\[
                          T_z=\sum_{j<n}z_j\zeta^{-j}\in R.
 \tag{37.39}
\]
Since the label action is evaluation at \(\zeta=t^{-1}\),
\[
 T_z(t^{-1})=\sum_jz_jt^j=A/a_*\pmod q.
\]
Consequently
\[
                 T_zV\subset V,\qquad
                 (T_z-A/a_*)V\subset R.
 \tag{37.40}
\]
The second inclusion means any integer lift of the displayed residue; changing that lift by a multiple of \(q\) does not change the inclusion. It holds for all of \(V\), including words with nonunit labels.

Minkowski's cube bound gives \(\|x\|\le\sqrt n/Q\) for every first \(x\) of \(V\). A coefficient of the negacyclic product \(T_zx\) is a signed scalar product of two coefficient vectors. Cauchy–Schwarz, rather than an \(\ell^1\) bound, gives
\[
 \left|\operatorname{coeff}_j(T_zx)\right|
 \le\|z\|_2\|x\|_2
 \le (2L\sqrt n)\frac{\sqrt n}{Q}
 =\frac{2nL}{Q}\le\frac14.
 \tag{37.41}
\]
The actual centered tag of Chapter 36 satisfies
\[
 Y(x)/q\equiv T_zx\pmod R.
\]
Both sides have coefficients on the \(q^{-1}\mathbb Z\) grid, and (37.41) places the right side strictly inside its centered interval. Hence
\[
                              Y(x)/q=T_zx
 \tag{37.42}
\]
simultaneously for every first \(x\). No union bound over a shortest shell is involved.

Recall the exact paired candidate. For \(c=A/a_*\bmod q\), the pair lattice is
\[
 L_c=\{(x,v)\in V^2:v-cx\in R\}.
\]
A rank-one saturated section with nonzero first projection has span \(K(1,T)\), and its original projection is
\[
                 C=\{x\in V:Tx\in V,\ (T-c)x\in R\}.
 \tag{37.43}
\]
If that line captures the actual pair \((x,Y(x)/q)\) of any nonzero first, (37.42) forces \(T=T_z\). Equations (37.40) then imply \(C=V\). This statement is deterministic for every frequency tuple drawn from the comparison model; it does not use a complete original basis or a cap-linearization test.

## 9. The scope and size of the neutrality estimate

For one fixed pair of conditional samples, the event that some first's actual tag pair is captured by a proper paired candidate has probability zero in the comparison model. Total variation bounds the probability of every event, whether or not the event can be recognized efficiently. Thus (37.37) gives the following statement for the ideal original zero-offset law:
\[
 \Pr\!\left[
 \begin{array}{c}
 \text{some first's actual pair is captured}\\
 \text{and the resulting }C\ne V
 \end{array}\right]
 \le
 \min\!\left(1,\frac{16\sqrt3\,n^{3/2}}{\sqrt Q}\right).
 \tag{37.44}
\]
Any declared implementation variation and readout-error allowance is added separately. The proof applies to either correct rank-one reader of Chapter 36.

This event is narrower than mere retention of a first in \(C\). A line could contain \((x,Tx)\) for a first \(x\), while its second coordinate differs from the particular tag \(Y(x)/q\) and its graph norm lies outside the protected pair cap. Such accidental retention is not bounded by (37.44).

At the original paired scale, (37.34) gives the concrete consequence
\[
 \Pr[\text{proper actual-pair capture}]
       <\frac{16\sqrt3}{\sqrt{294912}}\frac1n
        =\frac{\sqrt6}{48n}.
 \tag{37.45}
\]
This is an upper bound of inverse-polynomial order. It does not preclude a useful inverse-polynomial lower bound at an intermediate scale; no such lower bound has been proved here.

The stronger LLL paired gate is \(2^{2n+1}E<Q^{-1}\). Together with the lower bound on \(E\) in (37.33), it implies
\[
                  Q>2^{2n+1}\,294912n^5.
\]
Consequently the ideal-law bound becomes
\[
       \Pr[\text{proper actual-pair capture}]
          <\frac{\sqrt6}{48n}\,2^{-n-1/2}.
 \tag{37.46}
\]
At this scale the particular proved capture route cannot have an inverse-quasipolynomial success lower bound. The conclusion does not exclude another observable, another original-word reader, useful accidental retention, or coherent operations beyond the measured sample law. Nor does a finite total-variation allowance by itself turn the upper bound into an efficient exact search algorithm.

## 10. Dependencies and the remaining operation

The source of the cyclic presentation and its adjustable deterministic scale is the [same-rank cyclic-cube compiler](../../research-audits/dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md), reviewed SHA256 4f5ccf2a5666a23dc91a81eb742859828f41d7c49e625ebfc091b697b690c130. Chapter 36 proves the actual conditional Fourier law, the tag capture constant, both section readers, and the precise paired projection (37.43). The present chapter supplies a classical sampler for that measured law at the stated separation; the Fejér estimates and finite arithmetic are proved above.

The complete analytical source is [Classical simulation of zero-offset Fourier carries](../../research-audits/global-unconditional-audit-2026-12-06/CLASSICAL_SIMULATION_OF_ZERO_OFFSET_FOURIER_CARRIES.md). The manuscript review records the exact source version and the finite-clock clarification; publication metadata does not change the proof.

Classical replacement of the Fourier stage strengthens the implementation theorem but does not supply the missing useful original step. At a sufficient scale, one can sample a candidate target section, or a paired ideal, at bounded classical polynomial cost. One still needs a proved original minimum-preserving progress event with adequate probability, or another complete original-word reader. A quantum circuit can also retain coherence that a classical measured-law sampler does not reproduce; no claim about such a continuation follows from this chapter.

No mathematical program, numerical experiment, test or build was used in this derivation.
