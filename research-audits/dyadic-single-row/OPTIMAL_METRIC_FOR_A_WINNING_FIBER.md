# The best full-mark ellipsoid for an affine fiber

Alexander Kolpakov

An affine reading fixes a rational center \(p\) and leaves a ball in a rational subspace. One can choose the best metric respecting the **original** dyadic mark for applying a determinant-radius list decoder to that whole ball. On unary inputs the choice has a polynomial-bit optimization algorithm, and a successful certificate recovers every affordable lattice word in the fiber. There are fibers on which reweighting makes this certificate succeed. For the shallow scalar readings of a shortest word on high-minimum unary inputs, a quantitative bound limits how much any such reweighting can gain.

## The optimum and how to use it

Write the rational positive definite Gram \(G[x]=x^{\mathsf T}Gx\) in an integral basis of \(L\), with \(J^{\mathsf T}GJ=G\), \(J^n=-I\), dyadic \(n\), and \(D=\operatorname{rank}_{\mathbb Z}L\). Let \(Fx=b\) be a named system of rational readings with kernel \(W\) of codimension \(m<n\). Drop dependent rows and test integral feasibility by normal form. With cap \(B\), the real fiber inside the \(G\)-ball is
\[
 p+\{u\in W:G[u]\le \rho^2\},\qquad
 p=G^{-1}F^{\mathsf T}(FG^{-1}F^{\mathsf T})^{-1}b,\qquad
 \rho^2=B-G[p].
\]
A negative remainder excludes the fiber. At zero it suffices to check \(p\) for integral membership. Assume \(\rho^2>0\) and \(W\ne0\).

For a positive definite Gram \(H\), let \(g_H=(\det H)^{1/D}\), in squared-length units. For any proposed center \(z\), averaging the two costs at \(p\pm u\) gives \(H[u]+H[p-z]\). Thus \(p\) is an optimal center for every \(H\), including when the two metrics give different orthogonal projections. By scaling \(H\), the least possible squared covering radius divided by \(g_H\) is exactly
\[
 \frac{\rho^2}{g_*},\qquad
 g_*=\max_H(\det H)^{1/D},\quad
 H\succ0,\quad J^{\mathsf T}HJ=H,\quad P^{\mathsf T}HP\preceq P^{\mathsf T}GP ,
 \tag{1}
\]
where \(P\) is a rational basis matrix of \(W\). Both the optimization and the final certificate use the full Gram. [Determinant maximization with linear matrix inequalities, Vandenberghe, Boyd and Wu](https://doi.org/10.1137/S0895479896303430)

There is a finite polynomial-bit outer bound in (1). Let \(\Pi\) be the \(G\)-orthogonal projector onto \(W\), and put \(A=(1/n)\sum_{j=0}^{n-1}J^{-j}\Pi J^j\). The \(J\)-span of \(W\) is full. Otherwise its rational dimension would have a positive deficit divisible by \(n\), although the deficit is at most \(m<n\). Thus \(A\) is rational positive definite in the \(G\)-inner product. For \(H\) feasible and \(C=G^{-1}H\), invariance gives
\[
    \operatorname{tr}(CA)=\operatorname{tr}(C\Pi)\le D-m,\qquad
    \lambda_{\max}(C)\le(D-m)/\lambda_{\min}(A).
\]
Rational inversion gives a bound of polynomial bit length for \(1/\lambda_{\min}(A)\). This bounds the feasible closure, and its maximum determinant is positive since \(G\) is feasible.

For clarity about precision, one can test a proposed rational lower bound \(h\) for \(g_*\) by the ellipsoid method in rational coordinates for the invariant symmetric matrices. For a prescribed fractional margin \(0<\varepsilon<1/2\), impose \(H\succeq\varepsilon G/8\). The remaining positive semidefinite constraints have rational separating vectors by elimination. At a positive trial \(H\) with \(\det H<h^D\), concavity of log determinant gives the valid separating direction \(H^{-1}\). A threshold \(h\le(1-\varepsilon)g_*\) has an interior ball of radius \(2^{-\operatorname{poly}(\text{written bits},\log(1/\varepsilon))}\) in these coordinates. Indeed mix a maximizer with \(G/2\) in proportion \(\varepsilon/2\). The mixture is at least \(\varepsilon G/4\), has at least \(\varepsilon G/4\) slack on \(W\), and has determinant root at least \((1-\varepsilon/2)g_*\). A sufficiently small relative perturbation preserves all three inequalities. The rational coordinate basis and the outer bound above cost polynomially many bits. These bounds give weak optimization in polynomial bit time and a rational feasible certificate for every threshold below the optimum with the stated margin. The boundary can be left undecided. The final restriction, symmetry and determinant inequalities on any proposed rational matrix can be checked exactly.

In the unary case the source's least normalized determinant in **length** units is \(\sqrt{g_H}\). The canonical filtration is \(J\)-stable and the rational representation is irreducible. Fix rational \(\gamma>1\). Whenever (1) gives a certificate \(\gamma^2\rho^2\le g_H\), call the published marked list decoder on \(L,H\) at \(p\) and filter by the original equality and \(G\)-cost. Its guaranteed list contains the entire integral fiber through \(B\). At fixed \(\gamma\) this has expected quantum quasipolynomial cost, with recognized failures retried as in the theorem. A minimum-bearing passing branch supplies an original winner. To certify exhaustion of a catalogue, every branch still needs a covering certificate, a separate exclusion, or an exact fallback. In higher ring rank (1) still optimizes the total determinant. The decoder requires the least normalized determinant, which must be checked separately there. [Determinant-radius decoder and success accounting](HN_DECODING_INDEX.md#searching-for-one-shortest-vector) · [Acquisition of a minimum-bearing reading](QUARTIC_UNIT_READING.md)

## A winning slice where reweighting succeeds

In the degree-four coefficient cube take \(E=\mathbb Q(i)\), \(\zeta=\zeta_8\), \(y=1+\zeta-\zeta^3=1+\sqrt2\) and \(f_y(x)=\langle x,y\rangle+i\langle x,iy\rangle\). The source minimum \(w=1\) has \(f_y(w)=1\). At \(B=2\) the center is \(p=y/3\), and \(\rho^2=5/3\). The original squared determinant root is one, so its guaranteed determinant radius misses this whole-slice cutoff for every \(\gamma>1\).

Instead take the rational marked metric \(H[x]=3\|yx\|^2\). The Gaussian kernel is the real span of \(v=-1+\zeta-\zeta^2\) and \(iv\). Its two displayed directions are perpendicular and have old squared length three, and \(yv=-\zeta\). Hence \(H=G\) on the kernel. The scalar \(y\) is a unit, so \(g_H=3\). The new ratio is \(5/9\), sufficient at \(\gamma=5/4\). All equalities use the written source with its original marking. Its first shell is also known directly from the cube.

## A quantitative bound for every metric in the unary case

Take \(D=n\), \(m\ge2\) a proper dyadic divisor, \(\xi=J^{n/m}\), \(E=\mathbb Q(\xi)\), and \(W=\ker f_y=(Ey)^\perp\) for nonzero \(y\in L^\#\). Let \(t=n/2\), \(p_0=m/2\), and \(s=n/m\). There are \(t\) real Fourier planes of \(J\). They form \(p_0\) bins of \(s\) planes according to their conjugate-paired restriction to \(E\). Orient each complex plane to use the same \(E\)-embedding within its bin. Write \(P_j\) for the \(G\)-orthogonal plane projection. A \(J\)-invariant metric has a positive relative weight \(r_j\) on each plane and \(g_H/g_G=(\prod_jr_j)^{1/t}\).

There is an exact dual description of (1). Let \(\mathcal D\) be the convex hull of \((\|P_ju\|_G^2)_j\) over \(G\)-unit vectors \(u\in W\). Equivalently use the plane traces of positive semidefinite, trace-one covariances supported on \(W\), in \(G\)-orthonormal coordinates. It contains a point positive in every coordinate because every full plane has a nonzero projection into \(W\). Take \(a^*\) maximizing \(\sum_j\log a_j\) over \(\mathcal D\). The first-order condition gives \(\sum_j a_j/a_j^*\le t\) throughout \(\mathcal D\). Weights \(r_j=1/(t a_j^*)\) therefore obey the restriction in (1). Conversely the arithmetic–geometric mean inequality applied to \(\sum_jr_ja_j^*\) gives the matching lower bound. With \(\operatorname{GM}\) denoting geometric mean,
\[
                 {\rho^2\over g_*}={\rho^2\over g_G}\,t\,\operatorname{GM}(a^*).
 \tag{2}
\]
For example, if in each bin the lengths \(\|P_jy\|_G\) satisfy the polygon inequalities, phases of vectors of equal modulus in all planes can be chosen so that their complex pairing with \(y\) vanishes in each bin. Then \(a_j^*=1/t\) and the original metric is already optimal. Formula (1) avoids numerical decisions about exact equality in these polygon comparisons.

Put \(b_j=t g_G\|P_jy\|_G^2\), \(M=\max(2,tg_G\|y\|_G^2)\), and in each bin put \(\theta_j=b_j/\sum_{k\ {\rm in\ bin}} b_k\). The orbit Gram of \(y,Jy,\ldots,J^{n-1}y\) has eigenvalues \(b_j/g_G\), each twice, by finite Fourier orthogonality. This orbit generates a full sublattice of \(L^\#\), so \(\operatorname{GM}(b_j)\ge1\) and \(0<b_j\le M\). The projection onto \(Ey\) has trace \(2\theta_j\) on plane \(j\), since it is a complex line inside the bin. Uniform spherical covariance on \(W\) consequently gives the candidate \(a_j=2(1-\theta_j)/(n-m)\) in (2). Hence every full marked metric and every center satisfy the lower bound
\[
 {\rho^2\over g_*}\ \ge\ {\rho^2\over g_G}{s\over s-1}
        \operatorname{GM}(1-\theta_j)
 \ \ge\ {\rho^2\over g_G}{s\over s-1}
        \exp\!\left[-{2+\log2\over s}-{\log M\over s-1}\right].                 \tag{3}
\]
For the second inequality the sites with \(\theta_j\le1/2\) contribute at most \(2p_0\) to \(\sum-\log(1-\theta_j)\). There is at most one other site per bin. For each such site, arithmetic–geometric mean on the remaining \(s-1\) entries bounds its contribution by \(\log(2M)-\sum_{\rm others}\log b_k/(s-1)\). The sets of other sites are disjoint. If there are \(h\) exceptional sites their combined contribution is at most \(h\log 2+t\log M/(s-1)\), using \(\sum\log b_j\ge0\) and \(\log b_j\le\log M\).

For the growing-degree catalogue with the unscaled index or exponent target, \(\sqrt B\|y\|_G\le n^{O(m)}\) by its correction bounds. Also \(g_G\le\mu\le B\), by Hadamard on a shortest orbit. Thus \(\log M=O(m\log n)\). For \(m=O(\log n)\), (3) and the feasible choice \(H=G\) put the certified optimum between \((1-O(m^2\log n/n))\rho^2/g_G\) and \(\rho^2/g_G\). Rescaling a reading and its target by the same positive integer does not change \(p\) or \(W\), so the same conclusion applies to their fixed-common-target versions.

## The residual on high-minimum winning branches

Let \(w\) be a shortest word, \(\mu=G[w]\), \(\mu^\#=\lambda_1(L^\#)^2\), \(a=[L\cap Ew:O_Ew]\), and \(\gamma_m\) the \(m\)-dimensional Hermite constant. Suppose \(f_y(w)=d\) with integer \(1\le d\le a\), as for the saturation index or its exponent. Write \(x_k=\|w_k\|_G^2\) for its squared energy in bin \(k\). Finite Fourier orthogonality on the \(m\) rotations of \(w\) gives
\[
 \prod_{k=1}^{p_0}(p_0x_k)=\operatorname{covol}(O_Ew)
   =a\,\operatorname{covol}(L\cap Ew)\ge a(\mu/\gamma_m)^{p_0}.
\]
Since \(\sum x_k=\mu\), using arithmetic–geometric mean on the other bins gives \(x_k\ge a\mu/(\mathrm e\,p_0\gamma_m^{p_0})\) for each \(k\). For \(p_0=1\) this also follows directly. Choose a bin with \(\|y_k\|_G^2\ge\mu^\#/p_0\). Fourier inversion of the scalar reading gives the complex pairing of \(w_k\) with \(y_k\) as \(d/p_0\) in each bin. Hence the normal component of \(w\) in the chosen bin has squared norm \(d^2/(p_0^2\|y_k\|_G^2)\). Even at the true cap \(B=\mu\) we obtain
\[
 \rho^2\ge {a\mu\over\mathrm e\,p_0\gamma_m^{p_0}}
                      -{d^2\over p_0\mu^\#}.                                    \tag{4}
\]
On the canonical selfdual unary classes with \(\mu=\mu^\#\ge c n\), \(g_G=1\), take \(m\log m\le(2-\varepsilon)\log n\) with fixed \(\varepsilon>0\). Here \(a\le\gamma_m^{p_0}\), \(d\le a\), and \(\gamma_m\le m\). The negative term in (4) is at most \(O(n^{-\varepsilon})\) times the positive one. Thus every such winning branch has \(\rho^2\ge n^{\varepsilon/2-o(1)}\). Combined with (3), this keeps the optimal full-mark **whole-real-slice** certificate outside the decoder's constant determinant radius on the stated catalogue. A solver using the positions of actual lattice points in the slice can exploit additional arithmetic information. [Canonical high-minimum ensemble](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#a-typical-minimum-bound-and-common-split-sites)

## A homogeneous option and its dimension cost

For global SVP, a named nonzero field reading can also be used without affine CVP. When \(D/m\ge2\), choose a bounded dual basis row whose \(E\)-linear map \(g\) is independent of \(f_y\) over \(E\). Such a row exists because \(v\mapsto f_v\) is a conjugate-linear isomorphism from the rational dual to the \(E\)-dual, by its zeroth coefficient and equality of dimensions. Independence is checked by rational elimination. Guess all \(m\) bounded coefficients of \(b=g(w)\), and form the integral kernel of \(d g-b f_y\). This is a genuine \(O_E\)-stable source sublattice of ordinary dimension \(D-m\), containing \(w\) on its correct branch. All nonzero child words belong to the source. Minimizing over these homogeneous children therefore returns a global source winner when applied to a covering catalogue. The winning child can have other minima with a different value under \(f_y\), so the construction serves global search.

The additional guesses cost \(D^{O(m)}\) after bounded-width frame acquisition. The homogeneous minimizations still have to be priced. For a proper dyadic divisor \(m\mid n\), the largest power of two dividing \(D-m\) is exactly \(m\). Even with a different marking, that section cannot carry a higher-degree dyadic action. Its ring rank is \(D/m-1\), growing for small \(m\). This is the same dimension trade encountered in earlier orthogonal sections. [Prior homogeneous subfield construction](SHORT_ORTHOGONAL_SUBFIELD_ROOTS.md#the-neighbor-and-the-source-section)
