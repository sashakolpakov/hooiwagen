# Exact shortest shells in the coefficient metric after doubling the conductor

Let \(K=\mathbf Q(\zeta)\), with \(\zeta\) of order \(2n\) and \(n\ge2\) dyadic. Write \(R=\mathbf Z[\zeta]\), \(F=K^+\), \(K'=\mathbf Q(\eta)\), \(\eta^2=\zeta\), and \(R'=\mathbf Z[\eta]=R\oplus\eta R\). Use the normalized trace \(\operatorname{av}_K=[K:\mathbf Q]^{-1}\operatorname{Tr}_{K/\mathbf Q}\). The scalar marking acts by \(\zeta\) on the source and by \(\eta^2\) on its image.

**Theorem.** Given a rational positive marked Gram of ring rank \(r\), and rational \(0<\delta<1\), one can construct a rank-\(r\) fractional submodule \(M'\subset K'^r\) with the standard squared coefficient metric. There are two explicit disjoint placements of every nonzero source vector, by maps \(S\) and \(\eta S\), both linear over \(K\) on the rational ambient spaces and exactly isometric on their respective copies. If \(\mu\) denotes the source squared minimum, the target through \((2-\delta)\mu\) consists exactly of the two isometric placements of the nonzero source ball through that radius, together with zero. In particular its squared minimum is \(\mu\) and its signed shortest shell has exactly twice the source multiplicity. Search, value, listing and the individual grades in that interval transport explicitly. In ring rank one \(M'\) is a single fractional ideal. If an integral coefficient ideal or module is requested, clear a known rational denominator \(D\) and multiply every asserted squared energy by \(D^2\).

Construction uses unconditional expected polynomial bit time in the written input and \(\log(1/\delta)\) at fixed rank. The expectation is due to exact four-square representation. The resulting identities and the strict lower bound used by the proof have exact polynomial-time verifiers. Arbitrarily large numerical minimum, arbitrarily narrow gaps and nonfree input modules are allowed. This target is a canonical coefficient module of unrestricted determinant. Even for a single minimizing orbit, a unimodular determinant constraint can force exponential ordinary dimension in this kind of transport. [Unimodular obstruction and the same-conductor obstruction](UNIMODULAR_SHORTEST_ORBIT_OBSTRUCTION.md)

## Concentrating an exact representation on one complex coordinate

Take a totally positive \(h\in F\). The constructive four-square theorem over the real dyadic tower gives a quaternion \(z\in F^4\) with Hamilton norm \(N(z)=h\), in unconditional expected polynomial bit time and with polynomial-bit coefficients. This theorem includes an explicit compression of intermediate isotropic vectors. Merely applying a rational four-square theorem separately at each embedding would not produce a field identity. [Four-square construction and bit bounds](SATURATED_COEFFICIENT_EMBEDDING.md#four-squares-in-the-real-dyadic-tower)

Fix \(0<\varepsilon<1/4\). For every real embedding \(\sigma\) consider the unit quaternion \(b_\sigma=\pm\overline{\sigma z}/\sqrt{\sigma h}\), with sign chosen so its real component is nonnegative. The bar in this expression is quaternion conjugation. Map it to the three stereographic parameters \(t_\sigma=(b_{\sigma,1},b_{\sigma,2},b_{\sigma,3})/(1+b_{\sigma,0})\), whose norm is at most one. The inverse stereographic parametrization
\[
       C(t)=\left(\frac{1-\|t\|^2}{1+\|t\|^2},
                    \frac{2t}{1+\|t\|^2}\right)
\]
is rational, has quaternion norm one, and is \(2\)-Lipschitz in Euclidean norm. In fact
\(\|C(t)-C(v)\|=2\|t-v\|/\sqrt{(1+\|t\|^2)(1+\|v\|^2)}\).

Approximate the three arrays \(t_\sigma\) by \(t\in F^3\) with error less than \(\varepsilon/4\) in Euclidean norm at every embedding. For an explicit bit bound, duplicate the real values at the conjugate embeddings of \(K\) and use the inverse power-basis Fourier transform, whose entries have absolute value \(1/n\). Real conjugation symmetries give real coefficients for the full inverse transform, with \(c_{n-j}=-c_j\) and \(c_{n/2}=0\) for a real-field element. Round the independent coefficients to a dyadic mesh \(<\varepsilon/(100n)\) and impose these symmetries exactly. This incurs at most \(n\) coefficient errors per embedding. Computing each desired bounded real coefficient to \(O(\varepsilon/n)\) absolute precision suffices. The nonzero conjugates of \(h\) and all nonzero coordinates of \(z\) have logarithmic height polynomial in their written data, including a polynomial bound on the negative logarithm of their smallest absolute nonzero conjugates, by denominators and the field norm. Thus certified evaluations, square roots, sign choices and the Fourier sums need only polynomially many extra bits in these data, \(\log n\) and \(\log(1/\varepsilon)\). A coordinate identically zero can be recognized algebraically. Equivalently one may choose a sign from a sufficiently accurate approximation to the real component, keeping \(1+b_{\sigma,0}\ge1/2\). [Simultaneous Fourier approximation and precision estimates](COEFFICIENT_REDUCTION.md)

Compute the quaternion \(w=zC(t)\) in exact field arithmetic. It still has norm \(h\). At every embedding, multiplication by \(\sigma z/\sqrt{\sigma h}\) is orthogonal, so \(\sigma w/\sqrt{\sigma h}\) is within \(\varepsilon\) of \(+1\) or \(-1\). With \(i=\zeta^{n/2}\), put
\[
     a=w_0+i w_1,\qquad b=w_2+i w_3,\qquad f=a+\eta b .
\]
Complex conjugation now gives \(a\bar a+b\bar b=h\) and \(b\bar b\le\varepsilon^2 h\) at every embedding. One can verify the identity exactly and, using the strict approximation slack, verify \(\varepsilon^2 h-b\bar b\) is totally positive using the rational trace Gram of multiplication by this element. No transcendental test is needed on output. All approximant parameters have polynomial bit length, and \(C(t)\) uses one nonzero denominator \(1+t_1^2+t_2^2+t_3^2\). Exact inversion by the multiplication matrix has polynomial bit cost. In \(K'\),
\[
  \operatorname{av}_{K'/K}(f\bar f)=h,\qquad
  (1-2\varepsilon)h\ \le f\bar f\ \le(1+2\varepsilon)h
  \quad\hbox{at every embedding}.                                  \tag{1}
\]
Indeed the two extensions of each embedding send \(\eta\) to opposite unit complex numbers; their cross terms have magnitude at most \(2|a||b|\le2\varepsilon h\). In particular \(f\ne0\). This relatively flat exact trace representation uses just one quadratic conductor extension.

## The physical module and the protected interval

From the Gram and the marking obtain a \(K^r\)-chart, fractional full submodule \(I\), and rational-over-\(K\) positive Hermitian matrix \(H\) such that \(q(x)=\operatorname{av}_K(x^*Hx)\). Take \(r\) independent scalar orbits and solve for the Hermitian entries using the trace pairing. Hermitian elimination gives \(H=P^*\operatorname{diag}(h_1,\ldots,h_r)P\) with \(P\in\operatorname{GL}_r(K)\) and all \(h_i\) totally positive in \(F\). Positivity at all embeddings guarantees all successive principal pivots. Minors and number-field arithmetic have polynomial bit length. Transport the entire module to \(M=PI\), with its actual fractional basis; neither replacing \(M\) by a free module nor applying an independent rounding to the lanes would be justified. [Marked chart and exact Hermitian elimination](COEFFICIENT_REDUCTION.md)

Apply (1) independently to each \(h_i\), taking \(\varepsilon=\delta/8\). With \(D_f=\operatorname{diag}(f_1,\ldots,f_r)\), the target is
\[
                 M'= D_f R'M,\qquad Sx=D_f P x .
\]
Its explicit rational ordinary basis consists of \(D_f\) times a basis of \(M\) and its \(\eta\)-multiple. This is the entire module because \(R'=R\oplus\eta R\), so every target vector is uniquely \(D_f(u+\eta v)\) with \(u,v\in M\). Both pure placements are exactly isometric by the relative trace identity. For arbitrary \(u,v\) the pointwise lower bound gives
\[
 \operatorname{av}_{K'}\sum_i |f_i|^2|u_i+\eta v_i|^2
 \ \ge\ (1-2\varepsilon)
 \left(\operatorname{av}_{K}\sum_i h_i|u_i|^2+
             \operatorname{av}_{K}\sum_i h_i|v_i|^2\right).
\]
If both \(u,v\) are nonzero the right side is at least \((2-4\varepsilon)\mu>(2-\delta)\mu\). This proves the theorem and prices all mixed words without enumerating them. Decoding divides out \(D_f\), reads the unique nonzero block and applies \(P^{-1}\). On an integral input with basis incumbent \(B\), one may choose \(\delta=1/(2B)\); then all grades through \(2\mu-1\) in particular transfer. A cap at \(2\mu\) cannot universally have only the two pure copies: by the parallelogram identity the mixed vectors \(Sx+\eta Sx\) and \(Sx-\eta Sx\) have average squared energy \(2\mu\) for every minimizing \(x\).

The previous deterministic same-conductor reduction uses an approximate square root and the integral gap. Every output minimizer decodes to an original minimizer; its guarantee does not require every source tie to remain a tie or individual energy values to remain exact. Here exact relative trace preserves the complete shell and near-first grades. The converse inclusion uses the identity presentation of any canonical coefficient ideal or fixed-rank coefficient module as a marked Hermitian input; its basis, Gram and root action are directly computable. Neither direction supplies a rank-one SVP algorithm on all canonical ideals. [Earlier deterministic search reduction](COEFFICIENT_REDUCTION.md)

The exact PARI replay supplies the initial four-square representations, constructs the concentrating quaternion, checks the field identity and strict total positivity, and enumerates both full ordinary ellipsoids independently. For the quartic ideal generated by \(1-\zeta\) the squared minimum is 2 with 24 signed words, giving 48 in degree eight. For a coupled fractional rank-two model the squared minimum is \(11/2\), with 8 signed words becoming 16. Its complete nonzero ball through \(77/8\) has 16 words becoming 32, with each transported word and rational squared energy checked. [Reproduce the finite tests](../code/experiments/exact_coefficient_shell_doubling.gp)

A third replay starts with \(R=\mathbf Z[\zeta_8]\), \(h=3+\sqrt2\), and the exact four squares \((1+\sqrt2/2,1,\sqrt2/2,0)\). Its conjugation-fixed primes over seven have unequal valuation parities in \(h\), since \(N_{\mathbf Q(\sqrt2)/\mathbf Q}(h)=7\). The same-conductor obstruction therefore already applies to every word in this input. The quadratic extension gives 8 signed minima becoming 16 at energy 3 and the complete nonzero ball through \(21/4\) has 24 words becoming 48.
