# Learning a first line from one Gaussian secant endpoint per sample

Let \(L\) be an integral unimodular lattice of rank \(n\) in a known Euclidean space, with minimum squared length \(c\). Use a polynomial numerical bound for \(c\), and \(n\) independent integral dual readings of lengths at most \(b=\operatorname{poly}(n)\). For a canonical unitary ideal its power-basis coordinates are already Euclidean. The argument below is stated in that physical chart. Short independent vectors on a unimodular input can be acquired by the established short-frame preprocessing. [Short-frame calibration and fourth orbit moments](../../INVARIANT_METRIC_ORBIT_READOUT.md)

Assume **independent samples with the following law**. Choose an unoriented first line \(i\) with unknown probability \(p_i\), choose either first vector \(v\) on it by any conditional sign law, and return just \(Y=v+U\), where on \(\Lambda_v=L\cap v^\perp\) the probability of \(U\) is proportional to \(\exp(-\|U\|^2/(2\alpha))\). The common positive rational covariance parameter \(\alpha\) is known. Then \(q(Y)=q(Y-2v)\) exactly. The grade of the endpoint varies. One first line has \(p_i\ge p_0>0\) for a supplied lower bound. The remaining mass may be spread over all other first lines. Neither the sampled line nor any endpoint difference is observed.

At sufficiently broad width as specified below, a first word can be recovered with high probability. Put \(h=O(\log(2nb\sqrt c/p_0))\), chosen even. The numbers of samples and arithmetic operations are \((nbc h/p_0)^{O(h)}\operatorname{poly}(\beta,\log(2+\alpha),\log(1/\eta))\) at failure probability \(\eta\), where \(\beta\) is the original binary length. In particular polynomial reciprocal heavy mass suffices for strict quasipolynomial cost, and the numerical width contributes no factor to the sample bound. The sampler and its cost are a premise. The existing wide-shell isometry prepares two endpoints at a fixed grade conditional on a **supplied** shift. This theorem uses a different, occupied mixture as input. [Supplied-shift isometry](COHERENT_HIGH_SHELL_PAIRS_FOR_A_SUPERPOSITION_OF_SHORT_SHIFTS.md)

## Uniform control on a hyperplane Gaussian

Take any independent integral words of \(L\) of lengths at most \(B_0=\operatorname{poly}(n)\). At least one has nonzero pairing with \(v\). Calling it \(w_0\), the \(n-1\) vectors \(\langle w_0,v\rangle w_j-\langle w_j,v\rangle w_0\) are independent in \(\Lambda_v\) and have length at most \(B_H=2B_0^2\sqrt c\). Hence every nonzero dual vector of \(\Lambda_v\) has length at least \(1/B_H\) in its own plane. With \(s^2=2\pi\alpha\), packing in consecutive shells of thickness \(1/B_H\) gives

$$
 \sum_{0\ne\xi\in\Lambda_v^\#}e^{-\pi s^2\|\xi\|^2/2}\le\varepsilon
 \quad\hbox{if}\quad s\ge C B_H\sqrt{n+\log(2/\varepsilon)} .
$$

Indeed the shell with radii \(j/B_H,(j+1)/B_H\), \(j\ge1\), has at most \((2j+3)^{n-1}\) points by disjoint-ball packing. This estimate is uniform over hidden lines. Let \(P\) denote orthogonal projection on \(v^\perp\). For any real test vector \(a\) and complex \(t\), completing the square and Poisson summation (first for real \(t\), then by analyticity) give

$$
 \mathbb E e^{t\langle a,U\rangle}
  =e^{\alpha t^2\|Pa\|^2/2}
    \frac{\sum_{\xi\in\Lambda_v^\#} e^{-\pi s^2\|\xi\|^2}
                             e^{\pm i s^2 t\langle \xi,Pa\rangle}}
         {\sum_{\xi\in\Lambda_v^\#} e^{-\pi s^2\|\xi\|^2}} .
$$

The sign depends on the Fourier convention and both signs give the same sum. On the circle \(|t|=(s(1+\|a\|))^{-1}\) the last factor differs from one by \(O(\varepsilon)\), since \(e^{s\|\xi\|}\le e^{\pi s^2\|\xi\|^2/2}\) on nonzero dual vectors at the stated width. On the real axis the Gaussian is subgaussian with variance proxy \(\alpha\|a\|^2\) because translated mass is at most centered mass.

## One-view even moments

For even \(\ell=2d\), set \(\lambda=\alpha/c\), \(D_\ell(\lambda)=\ell![t^\ell]\exp(t-\lambda t^2/2)\). Use \(\lambda\ge8d\). Its leading term has magnitude \((2d-1)!!\lambda^d\); the term \(j\) steps below has relative magnitude at most \((2d/\lambda)^j/(2j)!\). Their sum over \(j\ge1\) is below \(1/2\). Thus the following observable is well defined:

$$
 Z_a(Y)=\frac{\ell![t^\ell]\exp(t\langle a,Y\rangle-\alpha t^2\|a\|^2/2)}
                   {c^{\ell/2}D_\ell(\alpha/c)} .
$$

In the continuous Gaussian on \(v^\perp\), its expectation is exactly \(\langle a,v/\sqrt c\rangle^\ell\). Indeed the remaining generating function is \(\exp(t\langle a,v\rangle-\alpha t^2\langle a,v\rangle^2/(2c))\). For the actual discrete law the preceding complex-circle estimate and Cauchy's bound give bias at most \(\varepsilon[C\ell(1+\|a\|)]^{O(\ell)}\). The second moment is at most \([C\ell(1+\|a\|)]^{O(\ell)}\), uniformly in the width. For the latter bound apply the same Cauchy circle pointwise to the numerator; after division the powers of \(s\) cancel those of \(\sqrt\alpha\) up to constants per degree. The remaining exponential in \(|\langle a,Y\rangle|/(s(1+\|a\|))\) has bounded second moment by the real subgaussian bound and \(\sqrt c\le s\). All observations can use rational arithmetic for rational \(a,\alpha\) and integer \(c\).

Set \(\ell=3h\) with even \(h\), \(u_i=v_i/\sqrt c\), \(w_i=u_i^{\otimes h}\), and \(D=n^h\). The signs disappear. By polarization and median-of-means obtain an approximation to the real tensor \(T=\sum_i p_i w_i^{\otimes3}\). In physical coordinate directions the polarization uses signed sums of at most \(\ell\) coordinate unit vectors and \(2^\ell\) evaluations per entry. To achieve absolute entry error \(\delta_{\rm ent}\), choose \(\varepsilon=\delta_{\rm ent}/[C(1+\ell)]^{O(\ell)}\) with a sufficiently large absolute exponent; use \([C(1+\ell)]^{O(\ell)}\delta_{\rm ent}^{-2}\log(2n^\ell/\eta)\) samples. All \(n^\ell\) entries may use the same samples. These bounds include the finite polarization coefficients and a union bound. Approximate arithmetic or truncation of unbounded sample bit lengths can be implemented by the real subgaussian tail on the physical coordinates and recording an explicit failure event. For polynomial input height the coordinate bits include only \(\log(2+\alpha)\) and the logarithm of the total sample count besides the input bits.

## One heavy line in an arbitrary first-line mixture

Two distinct unoriented first lines have \(|\langle u_i,u_j\rangle|\le1/2\), by the minimum bound on \(v_i\pm v_j\). Their lifts have coherence at most \(\delta_h=2^{-h}\). There are at most \(2^n\) unoriented lines: two shortest words equal modulo \(2L\) are opposite or equal, since otherwise their nonzero midpoint is shorter. Draw \(g\) a standard Gaussian in the \(D\)-dimensional tensor space, and contract \(T\) in its last index. The exact symmetric matrix is

$$
 M=\sum_i d_i w_iw_i^t,\qquad d_i=p_i\langle g,w_i\rangle.
$$

Put \(L_0=6\sqrt{n+1}\), \(a_0=p_0/(16L_0)\), \(H_0=\lceil1/a_0\rceil\), and \(\Delta=a_0/(1000H_0^2)\). With constant probability \(\|g\|\le4\sqrt D\), every \(|\langle g,w_i\rangle|\le L_0\), some line of mass at least \(p_0\) has \(|d_i|\ge p_0/2\), and the values \(|d_i|\) on the set \(H=\{i:p_i\ge a_0\}\) are pairwise separated by \(\Delta\). For the first three events use a Gaussian norm bound, a union bound over \(2^n\) standard normal tails, and \(\Pr(|N(0,1)|\ge1/2)>0.6\). For the fourth, each \(d_i\pm d_j\) on \(H\) has standard deviation at least \(a_0\) by coherence, so a union over at most \(2H_0^2\) small intervals has probability below \(0.01\). The algorithm does not require \(H\). Gaussian draws can be rounded to an inverse-polynomial-in-\(D,1/\Delta\) mesh with bounded Gaussian tails; using half the indicated slack preserves constant success. For example generate independent truncated one-dimensional normal quantiles from uniform binary fractions with polynomial bit precision using the one-dimensional Gaussian CDF. A coupling with a standard Gaussian gives the requisite small Euclidean error, after excluding a fixed small tail event over all coordinates.

Here are error bounds for the leading eigenvector. Let \(W_H\) be the heavy-column matrix and let \(Q_H=W_H(W_H^tW_H)^{-1/2}\). With \(H_0\delta_h<1/4\), \(\|W_H-Q_H\|\le 2H_0\delta_h\). The low-mass part \(M_L\) has norm at most \(L_0(a_0+\delta_h)\): in the Gram matrix of the low columns scaled by \(\sqrt{p_i}\), the off-diagonal entries are bounded by \(\delta_h\sqrt{p_ip_j}\), whose nonnegative majorant has operator norm at most \(\delta_h\). Each low column has projection onto the heavy span of norm at most \(2\sqrt{H_0}\delta_h\). For \(P_\perp=1-Q_HQ_H^t\) it follows by a sum of rank-one errors that

$$
 \|M-Q_H\operatorname{diag}(d_i)_{i\in H}Q_H^t-P_\perp M_LP_\perp\|
       \le C L_0 H_0\delta_h .
$$

Choose even \(h\) large enough that \(C L_0 H_0\delta_h\le\Delta/(1000(1+b\sqrt c))\), enlarging \(C\) to cover the estimates above. The low orthogonal block has norm below \(p_0/8\). The block matrix therefore has a largest absolute eigenvalue separated in magnitude from every other eigenvalue by at least \(\Delta\), and its eigenvector is one column of \(Q_H\). Choose \(\delta_{\rm ent}\le\Delta/[10^4D^2(1+b\sqrt c)]\). Contraction of the estimated tensor adds error at most \(4D^2\delta_{\rm ent}\) by its Frobenius norm and the norm of \(g\). Symmetrizing preserves this bound. An eigenvector of the resulting matrix of largest absolute eigenvalue is within \(1/[30(1+b\sqrt c)]\) of a signed \(w_i\), increasing the absolute error margins if necessary. To see stability, project its residual for the exact block matrix onto the other eigenspaces; each eigenvalue there differs from its computed eigenvalue by at least the gap minus the operator error. The difference between the \(Q_H\) and \(W_H\) columns is already within the same margin.

Reshape this vector into an \(n\times n^{h-1}\) matrix. The target has rank one, sole singular value one and left singular line \(\mathbb R u_i\). The same residual estimate on the symmetric matrix of left singular vectors recovers \(u_i\) up to sign with error less than \(1/[3(1+b\sqrt c)]\). Multiply by \(\sqrt c\), round the independent integral dual readings, invert their matrix and check membership, nonzero value and original grade. The candidate in a successful trial is an actual first. Rational approximations to the eigenvectors, Gaussian contractions and square roots need only the displayed inverse-polynomial-in-\(D,n,b,c,1/p_0\) additive errors. Independent contractions and the shared tensor estimate give total failure probability at most \(\eta\). If \(c\) was unknown, try its polynomial numerical range with the same data and retain the least verified nonzero grade. This uses the rotation-moment reader's original-coordinate verification principle with a different estimator and permits heavy lines amid arbitrary unknown weights. Neither this result nor its sample bound requires finding a root at high archimedean precision.

## Marginal secant probability does not give this sampler

Even the unrestricted broad Gaussian on \(L\) has, for each given first \(v\), the above secant Gaussian as its law conditional on \(\langle Y,v\rangle=c\). At polynomial broad \(s\), this event has inverse-polynomial probability. In fact \(v\) is primitive and \(\operatorname{covol}(\Lambda_v)=\sqrt c\), by unimodularity. Dividing the Gaussian normalizers gives probability \(e^{-c/(2\alpha)}(1+O(\varepsilon))/(s\sqrt c)\), using Poisson and the same short-dual bounds for \(L\) and \(\Lambda_v\). Yet the unrestricted centered Gaussian has all the displayed positive-degree Hermite expectations within the discrete Poisson error of zero, by using \(P=1\) and mean zero. The part off the chosen hyperplane can cancel its contribution. An input-only acquisition of the occupied mixture requires additional information.
