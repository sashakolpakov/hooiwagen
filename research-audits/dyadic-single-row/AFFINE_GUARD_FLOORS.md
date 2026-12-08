# Lower bounds for certificates using a common affine lattice guard

Let \(L=L^*\subset\mathbb R^D\) be integral unimodular with squared minimum \(\mu\ge\alpha D\), for a fixed \(0<\alpha\le1\). Consider a cover certifying the empty nonzero ball through squared grade \(b=\mu-1\). On each leaf allow the following data.

* A real convex region \(C\) and a coset \(t+K\) of any finite-index subgroup \(K\le L\). Both may depend on the leaf. Covered points lie in their intersection.
* A real lower bound \(a\ge0\) for a positive semidefinite form \(H\) throughout \(C\). Each of any finite number of linear maps \(T_i\) of rank at most \(k\) and with \(L\)-rational kernel earns its true squared-norm minimum \(m_i\) on \(T_i(t+K)\). Zero may be excluded separately for each \(i\) if every covered point has nonzero \(T_i\)-image.
* Optionally, homogeneous measurement floors of ranks \(k_0\le \alpha^2D/2\) and scalar class-norm floors as in (6)–(8) of the convex certificate bound. The latter are for the stated canonical unary ideals with \(m_c^{2/D}\le(1-\delta)\mu\), for fixed \(\delta>0\). Omit the corresponding floor types if these assumptions are unavailable. [Definitions and class estimate](CONVEX_CERTIFICATE_COST.md#granting-class-norms-and-small-rank-integer-minima-on-each-branch)

All allocated forms together are bounded above by the physical identity in positive semidefinite order, including \(H\), \(Q_i=T_i^{\mathsf T}T_i\), and the forms used for the optional floors. The leaf's floors must sum to at least \(b\). The \(T_i\) can jointly have rank \(D\). Each measurement may also start with its own finite-index coset if every covered point satisfies all those guards. On a nonempty leaf their intersection is one coset of the intersection subgroup. Passing to this common coset can only raise each image minimum, with the same zero convention.

**Theorem.** For \(1\le k=o(D)\), any such cover of \(L\setminus\{0\}\) has at least
\[
                       \exp\!\big(\Omega_{\alpha,\delta}(D/(k+1))\big)
\]
leaves. It suffices to cover the nonzero points of norm at most \(8\sqrt{D/\alpha}\). The dependence on \(\delta\) disappears if class-norm floors are omitted. In particular the lower bound applies to arbitrary polylogarithmic \(k\), with no bound on the index of the common guard. The Gaussian argument below improves the \(D/(k+1)^2\) exponent obtained from the ordinary covering-radius estimate (10) in the [bounded-index argument](CONVEX_CERTIFICATE_COST.md#low-rank-measurements-conditioned-on-a-common-finite-index-coset).

## The mass of a guard with many short projected dual vectors

Use the centered discrete Gaussian \(X\) on \(L\) with weights \(e^{-\pi\|x\|^2/s^2}\), where \(s=8/\sqrt\alpha\). Put \(\lambda_*=\lambda_1(L^*)\ge\sqrt{\alpha D}\). For a \(j\)-dimensional subspace \(W\), its orthogonal projection \(\pi_W\), and \(y\in W\), we first show
\[
 \Pr[\pi_W X=y]\le e^{-\pi\|y\|^2/s^2}
       \left[\left(\frac{4\sqrt j}{s\lambda_*}\right)^j+e^{-cD}\right]       \tag{1}
\]
for an absolute \(c>0\). For any real \(h\), use weights \(e^{-\pi\|x-h\|^2/s^2}\) on \(L\) with the *original* centered normalizer. Their Fourier transform at \(\xi\) has modulus at most \(\sum_{w\in L^*}e^{-\pi s^2\|w-\xi\|^2}\) by Poisson summation. At \(\|\xi\|\le\lambda_*/4\) the term \(w=0\) is \(e^{-\pi s^2\|\xi\|^2}\). The other terms sum to at most \(e^{-cD}\). Indeed \(\|w-\xi\|\ge3\|w\|/4\), the shell at radii \([l\lambda_*,(l+1)\lambda_*)\) contains at most \((2l+3)^D\) points by packing, and \(s^2\lambda_*^2\ge64D\).

Let \(A,A'\) be independent and uniform in an orthonormal cube in \(W\) of side \(u=\lambda_*/(4\sqrt j)\). The function \(\left|\mathbb E_A e^{2\pi i\langle A,\pi_W x-y\rangle}\right|^2\) equals one on the specified fiber and is nonnegative everywhere. Apply the Fourier bound at \(A-A'\). The difference has norm at most \(\lambda_*/4\) and density at most \(u^{-j}\); the integral of \(e^{-\pi s^2\|\xi\|^2}\) over \(W\) is \(s^{-j}\). This bounds the fiber mass under the shifted weights by the bracket in (1), uniformly in \(h\). On the fiber, \(\|x\|^2=\|y\|^2+\|x-y\|^2\). Taking \(h=y\) proves (1).

Fix a dual length threshold \(\ell>0\). Starting with \(W=0\), whenever \(\pi_{W^\perp}K^*\) has a nonzero vector shorter than \(\ell\), adjoin the span of a lift in \(K^*\) to \(W\). These projections are lattices. Stop at \(j\) steps or when no such vector remains. If \(j\) steps succeed, let \(W_i\) denote the successive spans. The nested lattices \(K^*\cap W_i\) have primitive rank-one successive quotients. Each projected chosen lift is an integer multiple of the corresponding primitive generator. Thus \(K^*\cap W\) has a flag-adapted basis with every Gram–Schmidt length at most \(\ell\). Its reversed reciprocal basis for \(\pi_W K\) has lengths at least \(1/\ell\).

Sum (1) over \(\pi_W(t+K)\). Successive one-dimensional Gaussian sums in that basis bound the shifted theta mass by \((1+s\ell)^j\), since a centered one-dimensional Gaussian sum of width \(v\) is at most \(1+v\) and dominates every shift. Hence the entire guard has mass at most
\[
 (1+s\ell)^j\left[
        \left(\frac{4\sqrt j}{s\lambda_*}\right)^j+e^{-cD}\right].          \tag{2}
\]
This counts the projected translates with their Gaussian weights and is uniform in \(t\) and in the index.

## Floors when the dual flag stops

Put \(U=W^\perp\). Upon early termination \((K\cap U)^*=\pi_U K^*\) in \(U\) has minimum length at least \(\ell\). For one measurement \(T=T_i\), set \(Y=T(U)\), \(p=\dim Y\le k\), and \(D_i=\pi_{Y^\perp}T\). For every covered point \(x\),
\[
                 m_i\le\|D_ix\|^2+
                       \frac{64k}{\ell^2}\operatorname{tr}(Q_i).           \tag{3}
\]
If \(Y=0\), \(Tx=D_ix\) witnesses the inequality. Otherwise, let \(E\) be the row space of \(T|_U\) within \(U\), let \(A=T|_E:E\to Y\), and put \(\Gamma=\pi_E(K\cap U)\). The kernel of \(T|_U\) is rational for \(K\cap U\), so \(\Gamma\) is a full lattice in \(E\). The map \(A\) is invertible onto \(Y\), and \(\Gamma^*=(K\cap U)^*\cap E\) has minimum length at least \(\ell\). On the fiber \(x+(K\cap U)\) the \(Y^\perp\)-component of every image is \(D_i x\). Its \(Y\)-component runs over \(A(h+\Gamma)\) for \(h=A^{-1}\pi_Y Tx\).

Set \(\sigma=4\sqrt p/\ell\). On \(h+\Gamma\), draw \(V\) with weights \(e^{-\pi\|v\|^2/\sigma^2}\). Dual packing and Poisson summation bound the relative error of its normalizer from \(\sigma^p/\det\Gamma\) by
\[
              \sum_{l\ge1}(2l+3)^p e^{-16\pi p l^2}<1/4
\]
uniformly over the shift. For a unit \(u\), completing the square therefore gives \(\mathbb E e^{t\langle u,V\rangle}\le2e^{\sigma^2t^2/(4\pi)}\). Chernoff on both signs and integration give \(\mathbb E\langle u,V\rangle^2\le4\sigma^2/\pi\). Also, packing dual balls of radius \(\ell/2\), each containing a cube of side \(\ell/\sqrt p\), gives \(\det\Gamma\le(\sqrt p/\ell)^p\). The shift normalizer is at least \(3\cdot4^p/4>2\); exclusion of any one point increases the expectation of a nonnegative function by a factor at most two. Apply this to \(\|AV\|^2\), summing the directional estimates in a right singular basis. Even if a zero output must be removed, invertibility of \(A\) leaves at most one point to exclude, and an admissible output has squared \(Y\)-component at most
\[
     (8\sigma^2/\pi)\operatorname{tr}(A^{\mathsf T}A)
                  \le (64k/\ell^2)\operatorname{tr}(Q_i).
\]
Its full squared length adds the orthogonal fixed term \(\|D_ix\|^2\). The original guard contains the entire fiber, proving (3). The witness for this upper bound on the floor can differ between measurements.

## Combining the cases

Choose \(\ell=L_0\sqrt{k+1}\) with \(L_0^2\ge128/\alpha\). Set \(j=\lfloor c_0D/(k+1)\rfloor\), with \(c_0>0\) sufficiently small depending only on the fixed gaps. For sufficiently large \(D\), \(j\ge1\). If the flag reaches \(j\), (2) is \(e^{-\Omega(j)}\): take \(c_0\) so \(4(1+s\ell)\sqrt{j}/(s\lambda_*)\le1/2\), and \(j\log(1+s\ell)\le cD/2\). Both conditions hold uniformly since \(\log(1+sL_0\sqrt u)/u\) is bounded on \(u\ge1\).

When the flag stops earlier, \(S=\sum_iD_i^{\mathsf T}D_i\) vanishes on \(U\), is dominated by \(\sum_i Q_i\), and has rank less than \(j\). By (3), and the individual trace charges leading to (8) of the convex certificate bound, a certifying leaf satisfies
\[
       a+x^{\mathsf T}Sx\ge b-F,\qquad
       F=\max\{m_c^{2/D},\; Dk_0/\mu,\;64Dk/\ell^2\}.
\]
Omit unused terms. This is a maximum because the scalar error for each form is bounded by its own trace times \(F/D\), and the available traces sum to at most \(D\). Consequently \(b-F\ge\eta\alpha D/2\) for all sufficiently large \(D\), with \(\eta=\min\{\delta,1/2\}\) or \(1/2\) without the class floor. On \(C\), separation in the image under \(H^{1/2}\) supplies a single squared linear form dominated by \(H\) and at least \(a\); use zero when \(a=0\). Its sum with \(S\) is dominated by the identity and has trace at most \(j\). The quadratic exponential-moment estimate (9) therefore bounds the leaf mass by \(2^{j/2}\exp[-\pi(b-F)/(2s^2)]\), which is \(e^{-\Omega_{\alpha,\delta}(D)}\) upon reducing \(c_0\) if necessary. [Separation, trace accounting and quadratic moment](CONVEX_CERTIFICATE_COST.md#granting-class-norms-and-small-rank-integer-minima-on-each-branch)

Every leaf thus covers mass at most \(e^{-\Omega_{\alpha,\delta}(j)}\). Nonzero \(L\)-points of norm at most \(s\sqrt D\) have mass at least \(1-s^{-D}-e^{-(\pi-\log2)D/2}\), by Poisson summation and the finite-radius estimate in the same source. A union bound proves the theorem. The argument charges explicit leaves even when the local minima are furnished for free. It uses the full common coset image for each arithmetic floor; a joint minimum on an arbitrary further intersection, or sharing an unbounded number of leaves in a single computation, requires a separate analysis.

### Fixed integral coordinates

The same bound permits a guard \(t+K\) of any rank, including a nonempty intersection with exact linear equalities. For each \(T_i\) there are finitely many admissible image values \(y\in T_iL\) below its claimed floor, since the image is discrete. Each \(y-T_it\) represents a nonzero element of the finitely generated abelian group \(T_iL/T_iK\). Given these finitely many nonzero elements in finitely many groups, choose an integer \(M\) with none of them in \(M\) times its group. In a free-plus-torsion presentation, take a multiple of the torsion exponents larger than the absolute values of all free coordinates. The finite-index enlargement \(K+ML\) therefore introduces no admissible image below any claimed floor. Original covered points still satisfy the enlarged guard and their nonzero-image conditions. Apply the mass bound to these points using the enlarged guard. This argument about certificate size requires no computation of \(M\).
