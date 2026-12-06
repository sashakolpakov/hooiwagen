# Locating a high-mass physical parent from its two marginal laws

At an omitted join let \(X,Y\) take values in bounded integral physical coordinates. Suppose the separate, input-priced proposal laws are \(\mu_L,\mu_R\). The actual coupling may be unknown. Assume its marginals are bounded above by \(d_L\mu_L,d_R\mu_R\) for specified constants. Exact agreement of the marginals is the case \(d_L=d_R=1\). The task here is to name or exclude high-mass translations of these physical records before querying a joint prime key.

### A center supplied by the two children

Let \(P\) be an orthogonal projection, \(S\) a known orthogonal signed permutation, and \(m_L,m_R\) two known centers. A minus sign in the child sum can be included in \(S\). Assume a particular coupling gives mass at least \(\beta>0\) to

\[
                        \|P(X+SY-c)\|\le t
\]

for some unknown integral center \(c\). For every unit \(u\) in the projected space suppose the two marginal laws obey directional bounds

\[
 (\mathbb E_{\mu_L}|\langle u,X-m_L\rangle|^{2k})^{1/(2k)}\le M_L,
 \qquad
 (\mathbb E_{\mu_R}|\langle u,S(Y-m_R)\rangle|^{2k})^{1/(2k)}\le M_R.
\]

The event's conditioned marginal densities against the two input laws are at most \(d_L/\beta,d_R/\beta\). Jensen's inequality and the triangle inequality give the **single input center**

\[
 \big\|P(c-m_L-Sm_R)\big\|\le
         t+(d_L/\beta)^{1/(2k)} M_L+(d_R/\beta)^{1/(2k)} M_R .       \tag{1}
\]

No child pair is used to compute it. The same calculation applies when only the event's conditional mean-square discrepancy is bounded by \(t^2\). Small \(2k\)-th moments on a legal window may be certified by computing the coefficients of each directional polynomial by additive feature transfers and checking a supplied sum-of-squares upper bound. The dimension, bit heights and search for a certificate must be charged. For sign-symmetric centered laws there is also a direct sufficient coefficient test: the directional moment is a polynomial in the squared coordinates of \(u\) with nonnegative coefficients, and these coefficients can be compared separately with those of \(M^{2k}(\sum u_i^2)^k\).

Alternatively suppose the centered marginal moment-generating functions along these directions are at most \(C_i\exp(v_i s^2/2)\) for all real \(s\). Jensen's inequality conditioned on the same event, followed by optimizing in \(s\), gives

\[
  \big\|P(c-m_L-Sm_R)\big\|\le
      t+\sqrt{2v_L\log(C_L d_L/\beta)}
       +\sqrt{2v_R\log(C_R d_R/\beta)} .                         \tag{2}
\]

For an exact shared parent word there is a second formulation using Hellinger affinity. If the parent sum is \(c\) with probability at least \(\beta\), its submeasure on \(X\) is bounded by both \(d_L\mu_L\) and \(d_R\mu_{c-SY}\), where the latter input law uses \(Y\sim\mu_R\). Hence

\[
 A(c)=\sum_x \sqrt{\mu_L(x)\mu_{c-SY}(x)}\ge\beta/\sqrt{d_Ld_R}.
\]

Conversely \(A(c)\ge\alpha\) suffices for localization even if no coupling with a stated atom has been supplied. For the normalized geometric mean \(q(x)=\sqrt{\mu_L(x)\mu_{c-SY}(x)}/A(c)\), the sum of its two relative entropies against these laws is \(-2\log A(c)\). The entropy variational inequality and the two moment-generating bounds then give

\[
     \big\|P(c-m_L-Sm_R)\big\|^2\le
       2(v_L+v_R)\left[2\log(1/A(c))+\log(C_L C_R)\right].       \tag{3}
\]

Indeed the displacement is a sum of the two changes of the means under the geometric-mean law. Each change is bounded by \(\sqrt{2v_i({\rm KL}_i+\log C_i)}\), and Cauchy–Schwarz combines them. In the finite-moment version Cauchy–Schwarz against the square roots of the two input densities gives \(\|P(c-m_L-Sm_R)\|\le A(c)^{-1/k}(M_L+M_R)\). These statements also hold for the projected marginals themselves. Unknown choices among finitely many \(S\)'s can be tried. If the choice can vary by record within the event, at least one orientation retains event mass \(\beta/\#\{S\}\).

### Turning the bound into every possible integral location

Suppose the squared right-hand radius in (1), (2), or (3) is \(D\), the unknown integral word has all coordinates bounded by \(H\), and \(\ker P\) has dimension \(r\) with written rational basis matrix \(V\). There exists a point on \(m_L+Sm_R+V z\) of squared distance at most \(D\) from the word. In \(r\) real variables arrange the hyperplanes on which one such coordinate crosses a half integer in \([-H-\sqrt D-1,H+\sqrt D+1]\), restricting to this box. Enumerate every attained coordinatewise rounding, including a deterministic tie rule on faces. There are \((1+n(H+\sqrt D+1))^{O(r)}\) faces, with ordinary rational feasibility tests when the centers are rational and a rational outer radius is used. For a rounding \(b\), any such integral word differs from it by a vector of squared norm at most \(4D\). The distance between an integer and the chosen nearest integer is at most twice its distance to the original real coordinate. Enumerate the small integer errors by an energy counter or by choosing their support, in \((1+n(1+\sqrt D))^{O(1+D)}\) operations. Clip to \(H\), and test the original parent relation, prime and budget on every proposed word whenever it is fully determined.

In particular this prices the entire bank when \(r,D\) are polylogarithmic and \(H\) is polynomial or quasipolynomial. If the original variable is a larger vector but only these observed coordinates are bounded, it supplies projected labels and the remaining original fiber has its own price. Failure of every original check rules out **every** eligible high-mass parent described above, for every coupling with the stated marginal domination. It gives no emptiness claim for a diffuse parent law. The contrapositive of (2) or (3) bounds the maximum mass or affinity of an unlisted shift.

For an input sign-invariant child with \(|X_i-m_i|\le L\) on all its records and independent uniform signs conditional on its magnitude pattern, the bound \(\cosh z\le e^{z^2/2}\) proves \(v=L^2,C=1\) in all directions. A written set of coordinates with larger bounds may be placed in \(\ker P\). A known window of probability \(\gamma\) on a source already satisfying the exponential moment bound increases its prefactor by at most \(1/\gamma\).

### The complete light coefficient shell has a dimension-free variance proxy

Let a child be a uniform full exact integer shell of positive energy \(b\le n/12\), possibly translated by a known vector. The unshifted law satisfies the exponential moment bound with \(v=O(1)\), \(C=O(\sqrt{b+1})\) simultaneously in every real unit direction. Thus for two such children and windows of inverse-quasipolynomial probability in their respective sources, every translation of inverse-quasipolynomial affinity is in the bank above in quasipolynomial time for bounded \(t^2,r\). The same holds for full balls of radius squared at most \(n/12\), since they are mixtures of these shells and the origin.

Here is one way to check the prefactor. Choose \(w\in(0,1)\) making an integer variable \(Z\) with probabilities proportional to \(w^{a^2}\) have \(\mathbb E Z^2=b/n=\rho\). Its mean energy strictly increases in \(w\) by the positive variance identity. For \(0<w\le1/12\), direct geometric tails give \(w\le \mathbb E Z^2\le3w\) and \(\mathbb E Z^4\le3w\). Indeed the normalization is at most \(1+2w+2w^4/(1-w^5)<2\), and the fourth-moment numerator is at most \(2w+2w^4\sum_{j\ge0}(j+2)^4 w^{5j}<3w\). Hence \(\rho/3\le w\le\rho\). For \(n\) independent copies put \(S_0=\sum Z_i^2\), and expose all positions and values with \(|Z_i|\ge2\). The residual energy given this exposure is binomial on the \(m\) unexposed coordinates with probability \(\vartheta=2w/(1+2w)\), plus the known large-digit energy.

The chance \(m<n/2\) is at most twice \(\Pr(|Z_i|\ge2)\le 4w^4/(1-w^5)\). The conditional mean of \(S_0\) has variance at most \({\rm Var}(S_0)\le3b\). With probability bounded below by an absolute constant, \(m\ge n/2\) and the desired integer residual energy is within \(4\sqrt b\) of \(m\vartheta\). Here \(m\vartheta\) is bounded above and below by constant multiples of \(b\), and \(\vartheta\le1/7\). For sufficiently large \(b\) Stirling's bounds on the binomial mass function give at least \(c/\sqrt b\) at every such integer. In fact the ratio to the mass at a mode is bounded below by an absolute constant in this fixed multiple of the standard deviation. For bounded \(b\), use the event of exactly \(b\) unit digits and the rest zero, of probability \(\binom nb (2w)^b/(\sum_a w^{a^2})^n\); \(n\ge12b\) and \(\rho/3\le w\le\rho\) bound this below by a positive constant over this finite range of \(b\). Consequently \(\Pr(S_0=b)\ge c'/\sqrt{b+1}\).

The iid product conditioned on this event is exactly uniform on the physical shell. Put \(s_0=-\log w\ge\log 12\). Completing squares and periodizing the Gaussian gives \(\mathbb E\exp(t\langle u,Z\rangle)\le\exp(t^2/(4s_0))\) for unit \(u\): the integer Gaussian sum shifted by any real amount is at most its unshifted sum since the Fourier coefficients of the periodized Gaussian are nonnegative. Conditioning divides the upper bound by at most \(1/\Pr(S_0=b)\). This proves the claimed shell bound and supplies a localization guarantee even for a diffuse full support. The shell result alone centers an unshifted law at zero. An input-specific nonzero center, a heavier descendant, or evidence that the useful parent has the requisite mass remains necessary to select a dense minimum by this route.
