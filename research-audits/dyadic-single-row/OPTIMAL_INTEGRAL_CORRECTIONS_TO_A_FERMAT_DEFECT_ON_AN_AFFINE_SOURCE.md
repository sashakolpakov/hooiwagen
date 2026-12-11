# Optimal integral corrections to a Fermat defect on an affine source

Fix \(p=3\) or \(5\), a dyadic field \(K=\mathbb Q(\zeta_{2n})\) with \(R=\mathbb Z[\zeta_{2n}]\), and \(\sigma\zeta=\zeta^p\). On a written integral ordinary affine source \(a+A\subset R\), take
\[
 F_\lambda(x)=D_p(x)+\sum_{j=1}^s\lambda_j P_j(x),\qquad
 D_p(x)=(x^p-\sigma x)/p,\qquad \lambda\in R^s.
\]
Use integral polynomials \(P_j\in R[X]\) of degree below \(p\). Every exact value of this corrected row has its integral preimages listed in deterministic polynomial bit time by the monic equation \(x^p+p\sum\lambda_jP_j(x)-\sigma x=p F_\lambda(x)\). Its ordinary Jacobian is unimodular modulo \(p\). The question here is how the source selects the correction itself. Define the actual difference ideal \(J_\lambda=\sum_{x\in a+A}R(F_\lambda(x)-F_\lambda(a))\); an affine label search uses the coset \(F_\lambda(a)+J_\lambda\). [Complex inverse](ONE_COMPLEX_FERMAT_DEFECT_HAS_A_DETERMINISTIC_POLYNOMIAL_INVERSE.md) · [Exact joint polynomial values and subsequent scalar rows](POLYNOMIAL_VALUE_IDEALS_ON_ORDINARY_AFFINE_SOURCES_AND_SCALAR_BALL_READOUT.md) · [Two Frobenius defects on the same source](THE_JOINT_MODULE_AND_LOCAL_DIGITS_OF_TWO_FERMAT_DEFECTS.md)

## A simultaneous optimum without ideal factoring

There is a computable ideal \(D\) with \(D\subseteq J_\lambda\) for every integral correction and \(D=J_{\lambda_*}\) for some correction. The entire set of maximizing corrections is one acquired affine lattice. For fixed \(p,s\) all computations of this paragraph and the next two are deterministic polynomial bit time. Handle \(A=0\) by inspecting the single word. Evaluate all joint differences on the ordinary Newton simplex of total degree at most \(p\) in the basis coordinates of \(A\). Integer finite differences prove these nodes generate the whole joint additive span, hence its \(R\)-span. In rows indexed by the nodes write \(u\) for the reference differences and \(G\) for the \(s\) columns of correction differences. Let \(r=\operatorname{rank}_K G\). Then \([G\mid u]\) has rank \(r+1\): on the multiples of a nonzero direction the top degree of the reference is \(p\), independent of the correction columns. A relation on all nodes extends to all integer multiples by interpolation.

At a prime \(P\), let \(c_j,c'_j\) be the ordered Smith exponents of \(G,[G\mid u]\) over the DVR, putting \(c_{r+1}=+\infty\). One has \(c'_j\le c_j\): for either image \(V\) the dimension of the reduction of \((P^{-k}V)\cap R_P^{N}\) is the number of its exponents at most \(k\), and the two images are nested. Their images modulo \(P^t\) have lengths \(\sum_j(t-c_j)_+\) and \(\sum_j(t-c'_j)_+\). They agree precisely when those lengths agree. This is exactly solvability of \(G\lambda+u=0\bmod P^t\). Consequently
\[
                         v_P(D)=\min_{j:c'_j<c_j}c'_j.                 \tag{1}
\]
It is finite since the rank increases. These local optima are simultaneously attained. Indeed \(u\in GR^s+D R^N\) can be checked after localizing at every prime; its sign does not affect membership. Integer HNF on this equation, expanded in the integral power basis, gives a solution and the full coefficient coset. Every returned solution has exactly the stated difference ideal, by local optimality.

For explicit factor-free computation let \(S_j,S'_j\) be the successive determinant-divisor quotients, the ideals of all \(j\)-minors divided by those of all \((j-1)\)-minors. These have valuations \(c_j,c'_j\). Start with \(D_0=S'_{r+1}\). For \(j\le r\) let \(B_j=S_j/S'_j\), an integral ideal. On its support lower the current depth to the minimum with \(v_P(S'_j)\), leaving the other depths unchanged. If \(D_c\) is the current ideal, replace it by
\[
  \bigl(D_c/\operatorname{part}_{B_j}(D_c)\bigr)
              \operatorname{part}_{B_j}(D_c+S'_j).
\]
Here \(\operatorname{part}_B(C)=C+B^h\) for an integer \(h>\log_2 NC\); at \(B=R\) this equals \(R\). This realizes (1) without prime factorization. All minor sizes are at most \(s+1\), so their enumeration costs \(N^{O(s+1)}\) for \(N\) actual rows at fixed column rank. Node evaluation, determinant ideals and ideal powers at these numerical exponents have polynomial binary height. More generally the same argument applies to an acquired integral bank of joint values with the indicated rank increase, regardless of how those values were obtained.

## The exact tame criterion

Suppose all lower polynomial coefficients are available. Let \(A\) have ordinary basis \(t_i\), let \(J=RA\), and put \(W=\sum_{i,k}(t_i\sigma t_k-t_k\sigma t_i)R\). At \(P\) of residue characteristic greater than \(p\) write \(j=v_PJ,\ j'=v_P(\sigma J),\ w=v_PW\), allowing \(w=+\infty\). The optimal depth is
\[
     j'\quad(j'<j),\qquad
     \min(pj,w-j)\quad(j'\ge j).                                    \tag{2}
\]
Indeed after translating by \(a\) the coefficients below the leading degree in \((a+y)^p-a^p-y^p\) are all divisible by \(p\). Lower integral corrections can cancel them and select the linear scalar freely in \(R_P\). At these primes interpolation on the integer multiples of each \(t_i\) separates the coefficient of \(y^p\) and the linear part \(b y-\sigma y\) from all intervening degrees. Thus the best possible depth cannot exceed \(pj\) and the best depth for the linear residual. If \(j'<j\), all \(b t_i\) have strictly higher order than some \(\sigma t_i\) of order \(j'\). Otherwise choose a pivot \(t_0\) of order \(j\) and \(b=\sigma t_0/t_0\in R_P\). Its residuals generate an ideal of valuation \(w-j\), since the pivot minors generate the full minor ideal locally. Any other \(b\) gives the same upper bound by expanding each minor using residuals. This attains (2) with no intervening terms. In particular an improvement on the projected order requires the stated arithmetic of the actual source directions.

## A continuous cap limitation

Let a single such corrected row and a center \(c\) in its value space satisfy \(q_d(F_\lambda(x)-c)\le 2g_d(J_\lambda)\) on the **entire real ellipsoid** \(q_\alpha(x-x_0)\le B\) in \(K\otimes\mathbb R\). Set \(q_\alpha=\operatorname{av}(\alpha |x|^2)\) and \(g_\alpha(J)=(NJ)^{2/n}\operatorname{GM}\alpha\). For the cap implication to some original affine search, its source affine real span is assumed full. Then necessarily
\[
                 (B/g_\alpha(J))^p
                      \le 2(p!)^2\bigl(4/(n/2)\bigr)^{p-1}.           \tag{3}
\]
In fact \((p-1)!J^p\subseteq J_\lambda\) follows by taking the \(p\)-th ordinary finite difference along each basis direction, then choosing a local generator of \(J\). At a chosen complex site put all the energy of a real segment direction \(v\) there, so \(|v_i|^2=(n/2)B/\alpha_i\). On \(x_0+tv\), \(-1\le t\le1\), the leading vector coefficient is \(v^p/p\). Project the output onto its unit direction in the real \(q_d\)-inner product. The monic Chebyshev minimum on \([-1,1]\) gives radius at least \(2^{1-p}\|v^p\|_d/p\). Choose a site maximizing \(d_i/\alpha_i^p\), at least \(\operatorname{GM}(d)/(\operatorname{GM}\alpha)^p\). Squaring the lower bound and using the ideal inclusion proves (3). The same proof permits arbitrary lower ordinary polynomial terms preserving integrality of the differences. At large \(n\) (3) already puts the original full affine cap within the direct scalar-ball radius on \(a+J\). It need not apply to a discrete original shell, a proper real slice or a union certified by disjoint row hits. [Degree-one affine ellipsoids](EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md)

## Growing normalized minima reached by the Gram and the correction congruence

Let \(t=\zeta_8+\zeta_8^3=\sqrt{-2}\), fix a rational prime \(\ell\ge7\), and take the marked lattice \(L=\ell tR\) with metric \(q_\alpha\). Write \(n=2^u\), \(\eta_j=\zeta^{n/2^j}\), and
\[
    \alpha=\prod_{j=2}^u \left(1+(\eta_j+\eta_j^{-1})/8\right).
\]
Its mean is one by relative traces. At each binary split \(x+\eta_j y\) the two diagonal energies equal their inherited energies, and the relative off-diagonal coefficient is \((1+\eta_j^2)/8\), of magnitude at most \(1/4\). Thus both occupied packets cost at least \(3/4\) times the sum of their energies, strictly above their common lower minimum. Recursion on the ordinary Gaussian base gives exactly the signed roots as the firsts of \((R,q_\alpha)\). For each factor, \(v=(\eta_j+\eta_j^{-1})/8\) has mean zero, mean square \(1/32\), and \(|v|\le1/4\). Taylor's upper bound for \(\log(1+v)\), using curvature at least \(1/(5/4)^2\) in magnitude, gives log-geometric mean at most \(-1/100\). Consequently the original firsts are precisely \(s\ell t\), \(s\in\mu_{2n}\), with squared minimum \(2\ell^2\) and \(\mu/g_\alpha(L)\ge\exp((u-1)/100)\). A common rational rescaling, including multiplication by \(8^u\) for integral bilinear Gram, preserves this ratio and the firsts. [Packet and Riesz metric antecedents](CAP_LOCAL_PACKET_ENERGY_DOWN_THE_FIELD_TOWER.md)

Acquire by ordinary congruences the slice
\[
 A=\{\ell z\in L:\sigma_3 z-z\in\ell^2R\}
\]
and all its signed-root rotations \(sA\). Each is full rank. Since \(\sigma_3t=t\), \(A\) contains \(\ell t\), and its spanned ideal is \(L\). The family of slices thus contains the full first shell. On each use just the correction \(F_b(x)=D_3(x)+b x\) with integral \(b\). At \(\ell\) formula (or direct evaluation) gives maximal tame ideal factor \(\ell^3R\): the monic cubic bounds its depth by three, and this depth is attained exactly when
\[
                             3b\equiv s^2\pmod {\ell^2R}.
\]
Necessity follows at \(s\ell t\) since \(t\) is a unit at every place over \(\ell\). Sufficiency follows from the defining congruence on every source word. No other tame prime can contribute since the spanned ideal is \(L\). Solve this congruence by the coefficient-coset procedure, or directly from \(sA\) by HNF. In the cube coefficient metric its nearest-to-zero member is \(b=s^2(1-\ell^2)/3\): a signed power basis vector times an integer of magnitude below \(\ell^2/2\), with all other digits zero. This selection uses no supplied minimum.

All corrected values on that slice lie in \(\ell^3R\). Its protected first \(s\ell t\) has label \(-s^3\ell^3t\) of squared cube norm \(2\ell^6\), inside the closed origin ball through \(2g_0(J_b)\). Here \(g_0\) denotes the squared determinant scale in the unweighted cube metric. Compute the actual ideal and decode that ball, run the polynomial inverse at each label, and verify in \(L\) and the original Gram. Across all rotated slices this recovers every tied original first. In contrast, on any rotated slice the uncorrected ideal has valuation exactly one at every place over \(\ell\) by evaluation at \(s\ell t\). At other places the leading difference gives \(2L^3\) inside the local ideal. Thus the uncorrected ideal globally contains \(2\ell t^3R\), giving \(2g_0\le64\ell^2\); the actual uncorrected squared label norm of every first is \(2((2\ell^3+\ell)/3)^2>64\ell^2\). It misses the complete origin-ball test on every one of these slices, and on their containing ideal as well. This comparison uses the same numerical radius in determinant units, not an exclusion for freely supplied nonzero centers.

All models and rotations have polynomial bit size, including the product weight in the integral power basis. From an arbitrary marked presentation of this family acquire a unary ideal and weight chart, and use the marked prescribed-norm isometry test against the fixed written model (including the chosen scale) to transport the original words and slices. The family already admits a pure-packet solver after this same recognition. The strict improvement is for forward recovery through the corrected defect, including all roots and the measured closed endpoint. The general coefficient optimizer guarantees optimal finite-prime divisibility. It does not guarantee an archimedean cap on an arbitrary first. [Marked model recognition](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#ordinary-class-and-acquisition-from-the-input) · [Arbitrary-center ideal balls](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md)
