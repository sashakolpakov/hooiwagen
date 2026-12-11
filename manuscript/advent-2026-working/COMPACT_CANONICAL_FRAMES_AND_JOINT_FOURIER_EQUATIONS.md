# Compact canonical frames and joint Fourier equations

Alexander Kolpakov — Advent 2026

Working Chapter 42, 11 December 2026.

A lattice may have canonical blocks at enormously different metric scales. This chapter constructs a compact free frame without paying their ratio. At each block we prepare the already developed module Gaussian near a rational approximation to its desired physical frame column. Uniform shifted normalization and a directional tail bound give a verified frame with geometric-mean index \(Q=O_r(n\sqrt{\log(2n)}/\varepsilon)\), at fixed native rank.

The proof keeps every original shortest word and its exact metric. Each frame column is normalized by its own canonical block scale, and the product of those scales cancels exactly from the index. We also give a simpler deterministic quadratic-rounding construction after short-vector preparation, at a larger scale. It is an alternative proof, not a claim of optimal classical rounding.

Several scalar Fourier outputs can then be tested in one actual joint lattice. Sparse fractional phases improve the joint retention estimate. At fixed native rank, every fixed \(\delta>0\) permits a sufficient determinant gate at geometric-mean index of order \(n^{1+\delta}\), with strict quasipolynomial cost. This gives a proper tag section containing a fixed original first outside the stated omissions. It does not supply a useful original projection or a minimizing label; scalar outputs may be zero. Those distinctions are kept explicit in the final scope statement and unary neutral theorem.

An ordinary rank counts integer coordinates; a native rank counts field coordinates, each containing \(n\) ordinary coordinates. The canonical quantities \(s_j\) are length scales, while \(g\) is squared normalized determinant. \(Q\) is the index raised to the reciprocal ordinary dimension. Exact membership, ordering and ties always use the original rational Gram. The construction requires no cyclic quotient, ideal factorization or supplied shortest word.

## 1. Deterministic rounding in an acquired short span

Let \(b_1,\ldots,b_N\) be ordinarily independent vectors in a rational positive quadratic space, with
\[
\|b_i\|\le C_0s.
\tag{42.1}
\]
They need not be a basis of the full lattice. Let a real target \(u\) have coefficient vector \(t\) in this basis. Compute rational, for example dyadic, approximations
\[
|t_i-t_i'|\le\frac1{4N}.
\tag{42.2}
\]
Write \(t_i'=\lfloor t_i'\rfloor+p_i\), \(0\le p_i<1\).

Consider, only as an analysis device, independent random integers \(X_i\) equal to the floor or ceiling, with mean \(t_i'\). For
\(u'=\sum_i t_i'b_i\), independence and zero mean give
\[
\mathbb E\left\|\sum_iX_ib_i-u'\right\|^2
=\sum_i p_i(1-p_i)\|b_i\|^2
\le\frac{NC_0^2s^2}{4}.
\tag{42.3}
\]
There is a deterministic algorithm attaining this bound.

Suppose the first \(j-1\) coefficients have been fixed, and let
\(v=\sum_{i<j}(X_i-t_i')b_i\).
The two conditional expected final costs are
\[
\|v-p_jb_j\|^2+\sum_{i>j}p_i(1-p_i)\|b_i\|^2
\]
and
\[
\|v+(1-p_j)b_j\|^2+\sum_{i>j}p_i(1-p_i)\|b_i\|^2.
\tag{42.4}
\]
Their weighted mean is the current conditional expected cost. Choose the smaller, breaking an exact tie in a fixed order. If \(p_j=0\), there is only one choice. All comparisons in (42.4) are exact rational comparisons in the original Gram. Inner-product updates require \(O(N^2)\) rational arithmetic operations for the whole target.

For the resulting lattice word \(F=\sum_iX_ib_i\), (42.2) and the triangle inequality imply
\[
\|u-u'\|\le C_0s/4,
\]
and hence
\[
\|F-u\|\le
\left(\frac12\sqrt N+\frac14\right)C_0s
\le\frac34\sqrt N\,C_0s.
\tag{42.5}
\]
No random rounding, high-probability branch, integer-factorization algorithm, true lattice basis or closest-vector algorithm is used. The only target approximation is (42.2), made before the exact rational conditional-expectation choices.

## 2. The proved preprocessing contract

Let \(L\) be a written marked module of native rank \(r\), ring degree \(n\), and ordinary rank \(N_0=rn\). Here \(n\ge2\) is dyadic, \(K=\mathbf Q(\zeta_{2n})\), and \(R=\mathbf Z[\zeta_{2n}]\). The degree-one fixed-dimensional lattice case is separate. The integral mark \(J\) is an isometry of the given rational positive Gram and satisfies \(J^n=-1\).

Write \(B_{\rm in}\) for the total original binary input length and \(\mu(L)\) for the least nonzero squared norm. The standard coefficient norm on \(K^r\) is \(q_0(x)=n^{-1}\operatorname{Tr}\sum_jx_j\bar x_j\). For an ordinary rank-\(d\) lattice, define
\[
\operatorname{nd}(M)=\operatorname{covol}(M)^{1/d},\qquad
 g(M)=\operatorname{covol}(M)^{2/d}.
\]
We also write \(\det M\) for this ordinary covolume, not the squared Gram determinant.

Use the developed [canonical-filtration algorithm](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) to acquire the full chain
\[
0=L_0\subset L_1\subset\cdots\subset L_t=L.
\tag{42.6}
\]
It is saturated, isometry invariant, and therefore \(R\)-stable. Let
\[
k_j=\operatorname{rk}_R(L_j/L_{j-1}),\qquad
N_j=n\sum_{i\le j}k_i,\qquad
s_j=\operatorname{covol}(L_j/L_{j-1})^{1/(nk_j)}.
\tag{42.7}
\]
Quotients use the original orthogonal quotient metric. The scales are nondecreasing, and
\[
\prod_{j=1}^t s_j^{nk_j}=\operatorname{covol}(L).
\tag{42.8}
\]
The powers \(s_j^{2nk_j}\) are positive rationals obtained from exact Gram determinants. Their logarithmic magnitudes have polynomial original bit length; the numbers themselves need not have polynomial numerical size.

[Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), Section 8, applied to each \(L_j\), supplies \(N_j\) ordinarily independent original words
\[
b_{j,1},\ldots,b_{j,N_j}\in L_j,\qquad
\|b_{j,i}\|\le2000N_j s_j.
\tag{42.9}
\]
The actual stated bound there is at most \(1200N_j s_j\); we keep the established safe constant \(2000\). The largest canonical scale of \(L_j\) is exactly \(s_j\), so this invocation does not pay the ratio \(s_j/s_1\). It uses the last-scale construction, not the successive-minimum inequality as a substitute.

There are at most \(r\) such calls. Membership, norm and independence are verified. Each call has a bounded clock and recognized failure; repeating within a specified finite clock makes their total failure probability at most any supplied \(\eta>0\). Every completed output is sound. At fixed \(r\), the cost is
\[
2^{O_r(\log^2(2n))}
\operatorname{poly}(B_{\rm in},\log(1/\eta)),
\tag{42.10}
\]
with an absolute polynomial exponent on original written height. This is the quantum preprocessing for the deterministic-rounding construction in Sections 3–6. The direct Gaussian construction in Section 7 uses the shifted sampler separately.

## 3. Physical target blocks without a field compositum

The mark gives a \(K\)-structure on \(L\otimes\mathbf Q\). Its rational invariant Gram corresponds to a positive Hermitian \(K\)-valued form. One reconstructs that form from its traces against the powers of \(\zeta\); this is rational linear algebra in the degree-\(n\) field.

Let \(W_j\) be the Hermitian orthogonal complement of \(K L_{j-1}\) in \(K L_j\). It is a \(K\)-subspace of dimension \(k_j\), computable by field linear algebra. At each complex embedding choose an orthonormal basis of each \(W_j\), using conjugate bases at conjugate embeddings. The collection specifies a physical orthonormal frame with \(r\) columns. Matrix square roots or Cholesky inverses at the embeddings are only numerical tools for defining targets; their entries need not lie in \(K\).

For a positive rational scale \(D\), multiply every column in block \(j\) by \(Ds_j\). Denote these target vectors by \(u_{j,\ell}\). They lie in the real span of \(L_j\), and hence have real coordinates in the independent list (42.9). Approximate those coordinates to (42.2), with \(N=N_j\), and apply the deterministic rounding of Section 1. The resulting
\[
F_{j,\ell}\in L_j
\tag{42.11}
\]
are actual original words.

At a fixed embedding, a vector's local Hermitian norm is at most \(\sqrt n\) times its global normalized-trace norm. Therefore (42.5) and (42.9) give
\[
\|(F_{j,\ell}-u_{j,\ell})_\sigma\|
\le1500\sqrt n\,N_j^{3/2}s_j.
\tag{42.12}
\]
Let \(S\) be the diagonal \(r\times r\) matrix with \(s_j\) repeated \(k_j\) times. In the physical orthonormal target frame write
\[
F_\sigma=(D I+E_\sigma S^{-1})S.
\tag{42.13}
\]
Combining (42.12) over all \(r\) columns gives
\[
\|E_\sigma S^{-1}\|_{\rm op}
\le
\left(\sum_j k_j\,1500^2 nN_j^3\right)^{1/2}
\le1500N_0^2.
\tag{42.14}
\]
The last inequality uses \(N_j\le N_0\) and \(rn=N_0\). Crucially, every column is divided by its own canonical scale. No ratio of distinct \(s_j\)'s occurs.

Choose rational \(0<\varepsilon\le1/4\) and an integer
\[
D\ge\frac{3000N_0^2}{\varepsilon}.
\tag{42.15}
\]
Then the normalized operator error in (42.13) is at most \(\varepsilon D/2\). In particular \(F\) is an invertible \(K\)-linear map, \(FR^r\subset L\), and the following looser inequalities hold at every embedding and hence globally:
\[
(1-\varepsilon)D\|Sx\|_0
\le\|Fx\|_L
\le(1+\varepsilon)D\|Sx\|_0.
\tag{42.16}
\]
This is a canonical-adapted frame, not an assertion that the original metric is nearly a scalar multiple of the unweighted coefficient metric.

## 4. Binary precision and certification

All target computations take place in written original coordinates. A nonzero rational determinant of an independent coordinate matrix, its adjugate, and a denominator-cleared positive Gram bound its inverse and its positive eigenvalues by exponentials of polynomials in the written input. The same bounds apply to the computed canonical subspaces and quotient Grams, whose heights are already paid by Chapter 31.

Consequently certified embedding approximations, positive real roots for \(s_j\), and fixed-size matrix calculations can achieve the absolute coefficient accuracy \(1/(4N_j)\) with polynomially many bits. No exact algebraic compositum or exact field square root is constructed. Integer parts of target coefficients may be numerically large, but their binary lengths are polynomial in the source height and \(\log D\).

For explicit certification one may work with the normalized Gram matrices of \(F_\sigma S^{-1}/D\). The proven singular-value interval is
\([1-\varepsilon/2,1+\varepsilon/2]\), strictly inside the desired interval
\([1-\varepsilon,1+\varepsilon]\).
Use rational interval enclosures with operator error at most \(\varepsilon/16\), then verify the resulting rational Loewner inequalities with the outer interval. The positive margin makes a fixed polynomial precision sufficient. One never refines indefinitely to decide an exact boundary equality.

The target-coordinate enclosures and the original rational comparisons in (42.4) already prove correctness of the output. The additional Gram enclosure is a checkable certificate, not a rejection step depending on an unknown first word. Conditional on successful preprocessing, this rounding construction is deterministic and succeeds for every input.

The whole classical postprocessing cost is polynomial in
\[
B_{\rm in},\ n,\ r,\ \log D,\ \log(1/\varepsilon).
\tag{42.17}
\]
It includes all \(r\) rounded columns, exact coordinate changes, HNF and the finite-precision certificates. There is no enumeration to the numerical index below.

## 5. Exact determinant cancellation and the original first shell

Define the actual free-frame overmodule
\[
V=F^{-1}L\supset R^r,\qquad
q=[L:FR^r]=[V:R^r],\qquad Q=q^{1/N_0}.
\tag{42.18}
\]
An ordinary HNF computes \(V\), the full finite abelian quotient and its index. The physical volume of the ideal target frame is
\[
D^{N_0}\prod_js_j^{nk_j}
=D^{N_0}\operatorname{covol}(L)
\]
by (42.8). Taking determinants of (42.13) therefore gives
\[
(1-\varepsilon)D\le Q\le(1+\varepsilon)D.
\tag{42.19}
\]
The entire spread of the canonical polygon cancels exactly from this index estimate.

The first prefix \(L_1\) has ordinary dimension \(N_1=nk_1\) and covolume \(s_1^{N_1}\). The elementary Hermite bound yields
\[
\mu(L)\le\mu(L_1)\le N_1s_1^2.
\tag{42.20}
\]
Since \(S\ge s_1 I\), every original shortest word \(w\), with \(x=F^{-1}w\), satisfies
\[
q_0(x)\le
U:=\frac{N_1}{(1-\varepsilon)^2D^2}
\le\frac{N_0}{(1-\varepsilon)^2D^2}.
\tag{42.21}
\]
This is simultaneous for all original firsts, including ties. At the scale (42.15), \(U<1/4\); thus every first is centered in the coefficient torus and has a nonzero class modulo \(R^r\).

The exact objective is
\[
q_{\rm orig}(x)=q_L(Fx).
\tag{42.22}
\]
Membership, comparison and ties use this exact rational Gram. Minimizing \(q_0\) has not been substituted for minimizing (42.22). No cyclicity, parity, factorization, local unit condition or minimum-bearing quotient label is supplied.

Taking \(D=\lceil3000N_0^2/\varepsilon\rceil\), or a fixed polynomial enlargement as below, for fixed \(r\) and polynomial numerical \(\varepsilon^{-1}\), (42.19) implies
\[
\log q=O_r(n\log n).
\tag{42.23}
\]
For arbitrary binary-written accuracy at the minimal scale, add \(O_r(n\log(1/\varepsilon))\). More generally, \(\log q=O(N_0\log(2D))\). This index bound is independent of the original metric's potentially enormous numerical spread.

## 6. Unary specialization and relation to earlier safe scales

For a unary input \(I\), the canonical flag has only its full \(K\)-line. Put
\(s=\operatorname{covol}(I)^{1/n}\).
Chapter 35 supplies \(n\) independent words of length at most \(2000ns\). Formula (42.5) gives global error at most \(1500n^{3/2}s\), and hence local error at most \(1500n^2s\). Thus
\[
D\ge3000n^2/\varepsilon
\tag{42.24}
\]
gives a nearly flat scalar \(F\in I\), with
\(Q=N((F)I^{-1})^{1/n}\) in the interval (42.19).

This replaces the larger deterministic triangle bound by conditional expectation in the original quadratic metric. It makes no claim that the cofactor is cyclic, coprime to its conjugate, or principal in any prescribed chart. Earlier constructions with larger scales remain valid.

A bounded-spread prefix with arbitrary short-list constant \(C_0\) also benefits directly from (42.5): its local frame error is at most \((3/4)NC_0s\), so \(D\ge(3/2)NC_0/\varepsilon\) suffices. The canonical-adapted construction above is stronger because it uses the last-scale lists on all prefixes and avoids paying a global spread parameter.

The earlier [orbit-frame rounding proof](../../research-audits/global-unconditional-audit-2026-12-06/ORBIT_FRAME_STOCHASTIC_ROUNDING.md) uses unbiased nearest-plane errors in orthogonal coordinates and controls all character blocks. It also gives a deterministic pessimistic-estimator version after the charged source preparation. Those sharper postprocessing bounds are not re-proved here. The quadratic conditional-expectation argument above is a simpler alternative, not a best-possible classical rounding claim. The next construction obtains a smaller scale by direct centered sampling.

## 7. Direct Gaussian sampling near canonical frame targets

The following sharper construction applies the shifted sampler already proved in Chapter 35. It does not posit a new oracle. We re-establish the normalization and directional estimates needed for this application, and certify every accepted output on a bounded clock.

### 7.1. Input, scales, and conclusion

Let \(R=\mathbb Z[\zeta_{2n}]\), with \(n\geq2\) dyadic, and let \(L\) be a positive rational marked lattice of native rank \(r\geq1\) and ordinary dimension \(N_0=nr\). Its ordinary basis and rational Gram are supplied, and the integral mark is an isometry representing multiplication by \(\zeta\). No free \(R\)-basis is assumed.

Compute the certified canonical chain
\[
 0=L_0<L_1<\cdots<L_t=L,
 \qquad h_i=\operatorname{rk}_R L_i,
 \qquad
 s_i=\operatorname{nd}(L_i/L_{i-1}).
                                                               \tag{42.25}
\]
Here normalized determinants are length scales, and quotients have their actual projection metrics. The scales strictly increase. Assign a scale \(a_j=s_i\) to each \(h_{i-1}<j\leq h_i\), and put \(S=\operatorname{diag}(a_1,\ldots,a_r)\).

The rational invariant metric is the normalized trace of a positive Hermitian form at the \(n/2\) complex places:
\[
       \|x\|^2=\frac2n\sum_{\sigma\ {\rm complex}}
                                      \|x_\sigma\|_\sigma^2.   \tag{42.26}
\]
For example the field-valued form is recovered from the original bilinear form by
\(h(u,v)=\sum_{j=0}^{n-1}b(u,J^jv)\zeta^j\).
This is ordinary finite Fourier coefficient recovery, not a hidden Hermitian chart.

Fix rational \(0<\varepsilon\leq1/4\). We construct \(f_1,\ldots,f_r\in L\), with \(f_j\in L_i\) when \(h_{i-1}<j\leq h_i\), and a positive integer power of two \(T\), such that at every complex place
\[
 (1-\varepsilon/4)T\|Sz\|
       \leq\|F_\sigma z\|_\sigma
       \leq(1+\varepsilon/4)T\|Sz\|,\qquad z\in\mathbb C^r,
                                                               \tag{42.27}
\]
where \(F e_j=f_j\). In particular \(F\) is invertible over \(K\), and its initial \(h_i\) columns span \(KL_i\).

The smallest scale \(T\) used below satisfies
\[
       T=O_r\!\left(\frac{n\sqrt{\log(2n)}}{\varepsilon}\right).
                                                               \tag{42.28}
\]
Larger written powers of two may also be used. If
\[
        I_F=[L:FR^r],\qquad Q=I_F^{1/N_0},
 \]
then the exact index obeys
\[
            (1-\varepsilon/4)T\leq Q
                            \leq(1+\varepsilon/4)T.             \tag{42.29}
\]
The failure probability can be made any supplied rational \(0<\eta_{\rm fail}\leq1/2\) by bounded repetitions, without increasing \(T\). The dependence on \(\eta_{\rm fail}\) is logarithmic.

### 7.2. The shifted sampler is already proved

For a marked lattice \(M\) of ordinary dimension \(d\), define
\[
 \eta_{\rm det}(M)=1/\operatorname{nd}_{\min}(M^*).
\]
For \(M=L_i\), this equals \(s_i\), the last scale of its canonical chain.

For \(w>0\), put \(\rho_w(v)=\exp(-\pi\|v\|^2/w^2)\) and \(\rho_w(M-c)=\sum_{u\in M}\rho_w(u-c)\). The normalized discrete Gaussian is
\[
D_{M,w,c}(u)=\frac{\rho_w(u-c)}{\rho_w(M-c)},\qquad u\in M.
\]
Its Gaussian amplitude state has amplitudes equal to the square roots of these probabilities.

[Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), Theorem 2, has the following explicit interface. Supply any rational center \(c\in\operatorname{span}_{\mathbb Q}M\), a bound \(\lambda\geq\eta_{\rm det}(M)\) with rational square, and a rational state accuracy \(0<\epsilon_{\rm st}\leq1/2\). If \(w^2\) is rational and
\[
       w\geq100\sqrt{d+\lceil\log_2(1/\epsilon_{\rm st})\rceil}
                                                       \lambda, \tag{42.30}
\]
its bounded circuit prepares \(D_{M,w,c}^{1/2}\), including clean reference ancillas, within vector norm \(\epsilon_{\rm st}\). Its measured output is within the same total variation distance. Its cost is
\[
  2^{O((h+1)^4\log^2(2n)+(h+1)^8)}
       \operatorname{poly}(\mathcal B_M,\log(1/\epsilon_{\rm st})),      \tag{42.31}
\]
where \(h\) is the native rank and \(\mathcal B_M\) is the written size of this sampler instance, including its actual center, metric and width. The polynomial exponent is absolute.

There is no centered-only restriction to extend. Chapter 35 applies the finite Fourier theorem to \(M^*\), in the scaled metric \(w^2b\), with center \(w^{-2}c\). The center is inserted by a unitary phase. The decoder's residual distribution and its bounded canonical clock do not depend on that phase. The dual-label transport gives exactly \(D_{M,w,c}\), rather than an unspecified translate. Chapter 6 includes the normalization and all decoder scratch in its full-state bound; no successful coset or unknown shifted Gaussian mass is postselected.

At the width (42.30), Chapter 35 also proves
\[
      \xi:=\rho_{1/w}(M^*\setminus\{0\})
                              \leq\epsilon_{\rm st}^2/256.      \tag{42.32}
\]
Poisson summation therefore gives, for every real center \(z\),
\[
 \rho_w(M-z)=\frac{w^d}{\det M}(1+e_z),
                    \qquad |e_z|\leq\xi.                       \tag{42.33}
\]
In particular the required shifted normalization is uniformly bounded away from zero. There is no factor depending on a numerical index, a target's distance from \(M\), or a useful-coset probability.

### 7.3. A uniform directional tail at every center

Let \(X\) have the exact mathematical distribution \(D_{M,w,c}\), and let \(\ell\) be any real linear functional on \(\operatorname{span}_{\mathbb R}M\). Write \(\ell^\#\) for its metric-dual vector and \(\|\ell\|_*\) for its dual norm. Completing the square gives
\[
 \mathbb E\exp(t\ell(X-c))
   =\exp\!\left(\frac{w^2t^2\|\ell\|_*^2}{4\pi}\right)
     \frac{\rho_w(M-c-w^2t\ell^\#/2\pi)}
          {\rho_w(M-c)}.
                                                               \tag{42.34}
\]
By (42.33) the ratio is at most \((1+\xi)/(1-\xi)\leq2\). Chernoff's inequality with \(t=2\pi u/(w^2\|\ell\|_*^2)\), and then the opposite sign, proves
\[
       \Pr(|\ell(X-c)|\geq u)
           \leq4\exp\!\left(-\frac{\pi u^2}
                                      {w^2\|\ell\|_*^2}\right). \tag{42.35}
\]
The zero functional is treated directly. The shifted argument of the numerator in (42.34) is used only in the mathematical identity and need not be a rational circuit input.

Choose an orthonormal complex coordinate at one place of \(KM\). By (42.26), either of its real component functionals has squared dual norm \(n/2\) in the full real metric. Splitting a complex absolute value into real and imaginary parts gives
\[
   \Pr\bigl(|(X-c)_{\sigma,j}|\geq u\bigr)
           \leq8\exp\!\left(-\frac{\pi u^2}{nw^2}\right).       \tag{42.36}
\]
This bound is uniform in the center, the source's anisotropy, and the chosen local orthonormal coordinate. No independence between places or coordinates is asserted or needed.

### 7.4. Actual rational approximations to the targets

Acquire a \(K\)-basis \(b_1,\ldots,b_r\) adapted to (42.25), by exact elimination on the written ordinary bases. At each complex place, Gram--Schmidt in the physical Hermitian metric gives an orthonormal basis \(e_{\sigma,1},\ldots,e_{\sigma,r}\) adapted to the same flag. For each column \(j\) in block \(i\), the desired target has local components
\[
                      t_{\sigma,j}=Ts_i e_{\sigma,j}.      \tag{42.37}
\]
The conjugate components are chosen conjugately. This defines a real vector in \(\operatorname{span}_{\mathbb R}L_i\); it need not be an algebraic vector with these components exactly.

We compute a rational center \(c_j\in\operatorname{span}_{\mathbb Q}L_i\) satisfying
\[
           \|c_j-t_j\|\leq\frac{s_i}{16\sqrt n}.            \tag{42.38}
\]
Consequently every local error is less than \(s_i\), by (42.26). This step does not assume a supplied orthonormal \(K\)-basis. Express the real target in the actual ordinary HNF basis of \(L_i\), approximate those real coefficients by rationals, and retain that rational linear combination.

All approximations here have polynomial original bit height. To see this without a numerical conditioning assumption, form the rational Gram of the \(n\) rotations of the adapted \(K\)-basis. Its determinant and trace give explicit lower and upper bounds \(2^{-\operatorname{poly}(B_{\rm in})}\) and \(2^{\operatorname{poly}(B_{\rm in})}\) for its eigenvalues. Under the normalized Fourier decomposition, these also bound all local positive Gram matrices. The same determinant argument bounds every nonzero Gram--Schmidt denominator. The \(s_i\) are positive roots of rational quotient Gram determinants and have logarithmic size polynomial in the original input.

Thus approximating the embeddings, positive square roots, \(s_i\), and the coordinate solution to a predetermined polynomial number of bits proves (42.38). An input-computable norm bound for the HNF basis converts coordinate errors into the required physical error. Only \(\log T\), rather than numerical \(T\), enters this precision. No equality comparison between independently approximated algebraic orthonormal vectors is required.

### 7.5. Parameters and one verified batch

Set
\[
 \epsilon_{\rm st}=\frac1{128r},\qquad
 \ell=\left\lceil\log_2(128r)\right\rceil.
 \]
Choose the least integer \(\ell_1\geq1\) with \(2^{\ell_1}\geq512rN_0\), and put
\[
                 W^2=10000\,n(N_0+\ell)\ell_1.                    \tag{42.39}
\]
For each canonical term choose \(\lambda_i^2\in\mathbb Q_{>0}\), using rational root comparisons, such that
\[
                  s_i\leq\lambda_i\leq2s_i.
\]
Choose any integer power of two \(T\) satisfying
\[
                         T^2\geq400r^2W^2/\varepsilon^2.         \tag{42.40}
\]
The least such power has \(T<40rW/\varepsilon\), proving (42.28).

For the column \(j\) in block \(i\), sample near its rational center (42.38) in the actual lattice \(L_i\), with
\[
               w_i^2=10000(nh_i+\ell)\lambda_i^2.               \tag{42.41}
\]
These inputs meet (42.30). Apply (42.36) with \(u=W\lambda_i\). There are \(nh_i/2\leq N_0/2\) complex coordinates across all places, so the exact Gaussian's probability that any one exceeds this threshold is at most
\[
          4N_0 e^{-\pi\ell_1}\leq4N_0 2^{-\ell_1}\leq\frac1{128r}.   \tag{42.42}
\]
On the complementary event every local vector error has squared norm at most \(rW^2\lambda_i^2\). The implemented sample's additional total variation error is \(1/(128r)\).

Now check the actual returned word for membership in \(L_i\). At every complex place compute a certified interval for
\(\|f_j-c_j\|_\sigma^2\),
of width at most \(rW^2\lambda_i^2\). Accept the column only if every interval's upper endpoint is at most
\[
                         4rW^2\lambda_i^2.                     \tag{42.43}
\]
Reject ambiguous or failing checks on a fixed clock. The good event in (42.42) passes these tests with a strict margin. Every accepted column satisfies (42.43) exactly, independently of the probability analysis.

The interval computation is polynomial-bit arithmetic on the actual field-valued Hermitian norm. Its comparison threshold is rational. The finite sampler's output coordinates have a uniform polynomial height by Chapter 35, so a single polynomial precision bound works for all its outputs. A correct interval never falsely accepts a norm above (42.43); equality or proximity to the outer threshold cannot force an unbounded refinement loop.

Sample and verify all \(r\) columns as one batch. Conditional on any earlier outcomes the same uniform estimate applies, and a union bound gives failure probability at most \(1/64\). No assumption of independence between the locally observed errors is used. Rejected batches are explicitly discarded as recognized construction failures, not conditioned upon an unknown first-bearing event.

### 7.6. From verified columns to a flag frame

For any accepted column \(j\) in block \(i\), (42.38), (42.43), and \(\lambda_i\leq2s_i\) give
\[
       \|f_{\sigma,j}-Ts_i e_{\sigma,j}\|_\sigma
            \leq(4\sqrt r\,W+1)s_i
            \leq5\sqrt r\,Ws_i.                          \tag{42.44}
\]
Thus the matrix of normalized column errors, after division of column \(j\) by \(a_j\), has operator norm at most its Frobenius norm:
\[
 \|(F_\sigma-T E_\sigma S)S^{-1}\|_{\rm op}
                                  \leq5rW\leq\varepsilon T/4. \tag{42.45}
\]
Here \(E_\sigma\) is the local orthonormal frame, an isometry. The singular-value bounds in (42.45) prove (42.27) for all complex vectors. In particular each \(F_\sigma\) is invertible and the actual \(f_j\) are \(K\)-independent. Their exact membership in the appropriate \(L_i\) makes the free frame flag-adapted.

The index computation is independent of original height because the canonical determinant factors cancel. In normalized-trace coordinates, the ordinary covolume of the free frame is the product of the local complex determinant absolute values squared. Equation (42.27) therefore gives
\[
 ((1-\varepsilon/4)T)^{N_0}\prod_{j=1}^r a_j^n
   \leq\det(FR^r)\leq
 ((1+\varepsilon/4)T)^{N_0}\prod_{j=1}^r a_j^n.
\]
On the other hand the determinant product along (42.25) says exactly
\[
                         \det L=\prod_{j=1}^r a_j^n.
\]
Dividing proves (42.29). The actual integer \(I_F\) is computed by HNF, with no ideal factorization. For the minimal choice (42.40),
\[
       \log I_F=O_r\bigl(n(\log(2n)+\log(1/\varepsilon))\bigr).  \tag{42.46}
\]
This does not assert that the finite quotient is cyclic, odd, or has unit coordinates.

### 7.7. Exact objective and simultaneous retention of all firsts

Compute the actual overmodule
\[
                  V=F^{-1}L\supset R^r.
\]
Keep the original pulled-back quadratic form \(q_F(z)=q_L(Fz)\), and write \(q_0(z)=n^{-1}\sum_j\operatorname{Tr}(z_j\bar z_j)\) for the coefficient norm. The original pulled-back Gram is rational and is computed exactly. No optimization is performed in a replacement flat objective.

Taking normalized traces in (42.27) gives
\[
 (1-\varepsilon/4)^2T^2\sum_j a_j^2q_0(z_j)
       \leq q_F(z)\leq
 (1+\varepsilon/4)^2T^2\sum_j a_j^2q_0(z_j).                    \tag{42.47}
\]
An ordinary Minkowski cube in the first canonical term gives
\(\mu(L)\leq nh_1s_1^2\leq N_0s_1^2\).
For completeness, the term's covolume is \(s_1^{nh_1}\); a cube of side just larger than \(2s_1\), in physical orthonormal coordinates, contains a nonzero word by Minkowski's theorem, of squared norm approaching \(nh_1s_1^2\).

Since every \(a_j\geq s_1\), every original first \(x=Fz\) satisfies the same deterministic coefficient bound
\[
             q_0(z)\leq
             U:=\frac{N_0}{(1-\varepsilon/4)^2T^2}.               \tag{42.48}
\]
The chosen \(T\) makes \(U<1/4\), so these words are coefficientwise centered. Equation (42.29) also bounds this cap by a constant times \(N_0/Q^2\). Every accepted frame has this property for every original first; no useful-frame probability is left uncharged. Any later solver must still use the exact original \(q_F\), and the inverse map \(z\mapsto Fz\) is exact.

### 7.8. Bounded clocks, confidence, and total cost

Compute (42.25) with Chapter 31's bounded certified algorithm and retries. If these attempts all fail, return recognized failure. All completed chains are correct. Given one such chain, center construction is deterministic, and each batch above has acceptance probability at least \(63/64\). Repeat batches a prescribed \(O(\log(1/\eta_{\rm fail}))\) times; if none passes, return recognized failure. Allocating half the failure budget to the filtration and half to batches proves overall failure at most \(\eta_{\rm fail}\).

The center coordinates, rational widths, actual term bases, local verification thresholds, and sampled output coordinates all have polynomial original height, with additional polynomial dependence on \(\log T\) and \(\log(1/\varepsilon)\). Every Gaussian circuit uses the already-proved native rank at most \(r+1\) decoder. With fixed \(r\), the total bounded cost is
\[
 2^{O((r+1)^4\log^2(2n)+(r+1)^8)}
     \operatorname{poly}\bigl(B_{\rm in},\log(1/\varepsilon),
                             \log T,\log(1/\eta_{\rm fail})\bigr),       \tag{42.49}
\]
after enlarging absolute exponents to include all \(r\) sample blocks and verifications. These exponents are fixed on original written height. Numerical \(T\), the quotient index, and a count of its cosets never appear as loops. The dependence on \(r\) is charged by the displayed rank budget, rather than hidden in a claimed uniform polynomial.

The success analysis is distributional, but correctness of every returned frame is deterministic from its certified chain, rational centers, and interval inequalities. The Gaussian circuits require no postselection and do not need to return a sample-probability certificate. Their state approximation only affects the probability of a batch passing the exact output tests.

## 8. Sparse phases and several scalar outputs

Let \(V\supset R^r\) be either verified frame overmodule, with geometric-mean index \(Q\) and a coefficient cap \(0<U<1/4\) containing every original first. The exact original objective is retained. We use the actual finite-abelian experiment of [Chapter 41](DETERMINISTIC_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md), on \(H=V/R^r\).

For a written rational row \(\gamma\in K^r\), prepare the unit-modulus phase
\[
f_\gamma(h)=\exp(-2\pi i\langle\gamma,z(h)\rangle)
\]
on the uniform state on \(H\). Its positive-sign Fourier output is represented by \(d\in R^r/V^*\), and the actual scalar tag of \(x\in V\) is
\[
a=\overline{d-\gamma},\qquad y=[a\cdot x]_R.
\]
The scalar has \(n\) ordinary coefficients. A different character lift changes its raw value by an element of \(R\), because dual integrality applies to every root rotation.

If \(h_0\in R^r\), adding \(h_0\) to \(\gamma\) multiplies the input phase by an integral character. It relabels the output by \(d\mapsto d+h_0\), leaving \(a\) and the tag law unchanged. Remove the integer parts of all phase coefficients. Let \(S_\gamma\) be the remaining support, with \(\nu_\ell\) supported positions on track \(\ell\), and write
\[
s_{\rm ph}=\sum_\ell \nu_\ell.
\]
Assume \(s_{\rm ph}\ge1\) in the positive metric formulas. For empty fractional support the scalar tag is identically zero.

Fix a protected original first \(x\), and for \(i=0,\ldots,n-1\) put
\[
\epsilon_i=\sum_{(\ell,j)\in S_\gamma}
                 |(\zeta^i x)_{\ell,j}|.
\]
Each coordinate image of \(H\) is a finite cyclic grid. Translation by its centered shift wraps exactly the absolute fraction of that grid, including even orders with a fixed half-open convention. Unsupported wraps contribute an integral phase and do not change the translation identity. Thus its characteristic error is at most \(2j\epsilon_i\) after \(j\) translations.
\[
\left|1-\mathbb E e^{2\pi i j\langle\zeta^ix,d-\gamma\rangle}\right|
\le2j\epsilon_i.
\]

Averaging the first \(\lceil1/t\rceil\) characters gives the same one-reading weak tail as before, now with the smaller loss:
\[
\Pr(|Z_i|>t)\le\min\{1,4\epsilon_i/t\},
\qquad 0<t\le\tfrac12,
\]
where \(Z_i=\langle\zeta^ix,d-\gamma\rangle\bmod\mathbf Z\). These readings are the coefficients of \(y\), up to order and signs. Every signed rotation visits every coefficient position on its track once, so
\[
\begin{aligned}
\sum_i\epsilon_i
 &=\sum_\ell \nu_\ell\|x_\ell\|_1\\
 &\le\sqrt n\sum_\ell \nu_\ell\|x_\ell\|_2
 \le\sqrt{nU}\left(\sum_\ell \nu_\ell^2\right)^{1/2}
 \le s_{\rm ph}\sqrt{nU}.
\end{aligned}
\]
The support count, rather than all \(rn\) coordinates at every reading, controls the total loss.

Take \(m\) actual outputs whose fractional supports have size at most \(s_{\rm ph}\). They may use a common phase, or phases chosen under the same conditional sampler contract. The following argument uses no independence. Layer-cake integration gives
\[
\mathbb E\min(|Z_{ji}|^2,B)\le8\epsilon_{ji}\sqrt B.
\]
The indicator of \(\sum_{j,i}|Z_{ji}|^2>B\) is at most
\(B^{-1}\sum_{j,i}\min(|Z_{ji}|^2,B)\).
Summing the preceding rotation bounds therefore proves
\[
\Pr\left(\sum_{j=1}^m q_0(y_j)>B\right)\le\beta,\qquad
B=\frac{64m^2s_{\rm ph}^2nU}{\beta^2},
\quad 0<\beta<1.
\tag{42.50}
\]
For independent outputs conditional on a common phase, their differences have the safe constant \(256\) in place of \(64\). The original common-phase law must be retained; a different physical-offset model cannot be substituted.

Form the actual shear lattice
\[
\Gamma_{\boldsymbol a}
=\{(u,v_1,\ldots,v_m):
u\in V,\ v_j-a_j\cdot u\in R\}.
\tag{42.51}
\]
Its ordinary covolume is \(q^{-1}\), where \(q=[V:R^r]\). In the invariant metric
\(q_0(u)+\rho\sum_jq_0(v_j)\), its squared normalized determinant is
\[
g(\Gamma)=
\left(\rho^mQ^{-2r}\right)^{1/(r+m)}.
\tag{42.52}
\]
All integral correction tracks are present in this actual lattice.

On (42.50), the tag has cost at most \(U+\rho B\). Minimizing
\((U+\rho B)^{r+m}/\rho^m\) gives
\[
\rho=\frac{mU}{rB},\qquad E=\frac{r+m}{r}U.
\]
Thus a sufficient strict gate is
\[
A_{r,m}U^rB^m<Q^{-2r},\qquad
A_{r,m}=\frac{(r+m)^{r+m}}{r^rm^m}.
\tag{42.53}
\]
Raising this inequality to the \(n\)-th power replaces the right side by \(q^{-2}\), so the test is exact rational arithmetic.

Compute the canonical prefix through squared scale \(E\). A full prefix would have every canonical squared scale at most \(E\), forcing their weighted geometric mean \(g(\Gamma)\le E\), contrary to the gate. The prefix therefore has native rank at most \(r+m-1\), not necessarily at most \(r\).

Every tag of cost at most \(E\) lies in this prefix. Otherwise its nonzero projection to the quotient generates, by its \(n\) root rotations, a native line of squared normalized determinant at most \(E\), by Hadamard's inequality. Saturating the line only lowers its covolume. This contradicts the quotient's first squared canonical scale being greater than \(E\). Exact HNF computes the saturated section and its original projection.

Total finite-sampler error and recognized canonical failure are added to the omission \(\beta\). This is a fixed-original-word retention theorem. It does not inherit the dense binary bank's nonzero-scalar probability: a sparse phase can miss the active coordinates of a word. The full tag remains nonzero through its first coordinate \(x\).

For comparison, without a support restriction the earlier bound is
\(B=64m^2r n^3U/\beta^2\), with the same exact determinant gate. Sparsity changes the retention estimate, not the lattice or the original objective.

## 9. The accessible scale and complete costs

Write \(D\) for the chosen enlargement in either frame construction. Both satisfy the looser inequalities \(Q\in[(1-\varepsilon)D,(1+\varepsilon)D]\) and the original-first coefficient bound. Consequently
\[
U\le c\,n/Q^2,\qquad
c=r\left(\frac{1+\varepsilon}{1-\varepsilon}\right)^2.
\tag{42.54}
\]
Substituting the sparse bound (42.50) into the exact gate (42.53) gives the sufficient scale
\[
Q>
\frac{8ms_{\rm ph}}{\beta}\,
A_{r,m}^{1/(2m)}
c^{(r+m)/(2m)}
n^{\,1+r/(2m)}.
\tag{42.55}
\]
All constants are known. The equivalent integer-power inequality selects and verifies a scale without an oracle for irrational powers.

Fix positive \(\varepsilon,\beta\), native rank \(r\), and support bound \(s_{\rm ph}\). For any fixed \(\delta>0\), choose a fixed integer \(m\ge r/(2\delta)\). The direct Gaussian base scale is \(O_r(n\sqrt{\log(2n)}/\varepsilon)\). A sufficiently large enlargement of order \(n^{1+\delta}\) satisfies both that base requirement and (42.55) for every original input. No source-specific favorable determinant or unknown word is used to choose it.

The native rank \(r+m\) remains fixed. Including frame construction, Fourier sampling, actual graph formation and the certified canonical prefix, the total bounded cost is
\[
2^{O_{r,m}(\log^2(2n))}
\operatorname{poly}(\mathcal B,\log(1/\eta)),
\tag{42.56}
\]
where \(\mathcal B\) includes the original written input, all externally supplied phase rows, retention and finite-accuracy lengths; \(\eta\) is the total recognized-failure allowance. The polynomial exponent on written height is absolute. For the all-input specialization, a single chosen half-integral coefficient phase is already source-computable and has bounded height.

Taking \(m=\lceil\log(2n)\rceil\), (42.55) is \(O_{r,s_{\rm ph},\beta}(n\log(2n))\), which also dominates the Gaussian base scale. The exact canonical call now has growing native rank. Chapter 31 uses
\[
M_*=(2n)^{O((r+m)^2)}2^{O((r+m)^4)}
\]
and a bounded clock \(2^{O(\log^2(2M_*))}\mathcal B^C\). Therefore the complete cost in this range is
\[
2^{O(\log^8(2n))}\operatorname{poly}(\mathcal B,\log(1/\eta)).
\tag{42.57}
\]
This is general quasipolynomial time, rather than the strict fixed-native-rank bound.

For dense phases, the unrestricted retention bound at the end of Section 8 instead gives the sufficient exponent \(2+r/(2m)\). Thus the same construction still has its earlier \(n^{2+\delta}\) range. The smaller exponent in (42.55) specifically uses fractional phase sparsity.

### A one-coordinate phase can be sampled classically

The [arbitrary-phase analytical proof](../../research-audits/global-unconditional-audit-2026-12-06/ARBITRARY_RATIONAL_PHASES_AND_ONE_OUTPUT_CARRY_GRAPHS.md), Section 5, gives an explicit sine-law sampler. Its cyclic argument extends directly to the present arbitrary finite group.

Choose one ordinary coefficient functional, represented in the coefficient metric by a power-basis vector \(e_i\) on one track, and set \(\gamma=e_i/2\). The phase factors through the cyclic image of that coordinate on \(H=V/R^r\). Let its order be \(a\), computed from a true basis by gcd and normal forms. Orthogonality on the kernel shows that the Fourier support consists precisely of the characters represented by \(d=j e_i\), \(j\bmod a\). The centered coordinate takes \(a\) consecutive values \(k/a\), so a geometric sum gives
\[
\Pr(d=j e_i)
=\left|\frac1a\sum_k
e^{2\pi i(j-1/2)k/a}\right|^2
=\frac1{a^2\sin^2(\pi(j-1/2)/a)}.
\]
For \(a=1\), this is the sole probability one.

Put \(r_j=\operatorname{dist}(j-\tfrac12,a\mathbf Z)\). Since \(0<r_j\le a/2\), the probability is at most \(1/(4r_j^2)\). At each positive half-integer distance there are at most two residues. Hence the total mass with \(r_j>K\), for an integer \(K\ge2\), is at most \(1/K\).

List only the at most \(2K+2\) residues with \(r_j\le K\), merging duplicates. Approximate and renormalize their probabilities by certified trigonometric evaluation and bounded finite sampling. Taking \(K\ge2/\nu\), and spending another \(\nu/2\) on finite arithmetic, gives total variation error at most \(\nu\), at cost polynomial in the written data, \(\log a\), and the numerical inverse accuracy \(\nu^{-1}\). No \(a\)-entry table or unbounded rejection is used.

For \(m\) copies allocate \(\nu\) so their total error is within the stated budget. At fixed error, or polynomial inverse accuracy, this removes the quantum Fourier-sampling primitive from this prescribed sparse-phase implementation. The canonical frame preparation and exact canonical readout still use the developed quantum algorithms. General rational phases retain the finite-QFT option of Chapter 6, whose accuracy cost is polynomial in \(\log(1/\nu)\).

All candidate paths have the same bounded formation and verification cost. Repetition can increase the probability that a bank contains a captured tag section, but it does not recognize that hit. A proper tag section can project to the whole original source; the next theorem records one exact instance of that phenomenon.

## 10. The shared-word neutral theorem

This theorem concerns unary \(V=\mathfrak A^{-1}\supset R\), including nonprincipal ideals. For each measured \(a_j\), suppose the individual rank-two reader has produced a line \(K(1,T_j)\) whose original projected ideal is all of \(V\). This is exactly
\[
(T_j-a_j)V\subseteq R,\qquad T_j-a_j\in\mathfrak A.
\tag{42.58}
\]
The scalar \(T_j\) is allowed to be zero.

Suppose all these individual lines capture the same nonzero protected word, so \(y_j=T_jx\). Its joint tag spans \(K(1,T_1,\ldots,T_m)\), and (42.58) places the full copy
\[
\{(u,T_1u,\ldots,T_mu):u\in V\}
\]
in the joint lattice. Every field-linear joint section containing the tag contains this whole copy. Therefore
\[
\operatorname{pr}_0(W\cap\Gamma_{\boldsymbol a})=V.
\tag{42.59}
\]
This uses no property of the joint metric and no bound on the rank of \(W\).

If the individual reader \(j\) has total omission probability at most \(\beta_j\) for this fixed \(x\), including implementation and recognized-failure errors, then
\[
\Pr\{\text{joint capture and proper original projection,
all individual projections equal }V\}
\le\sum_j\beta_j.
\tag{42.60}
\]
The event on the left forces at least one individual omission. This is an unconditional union bound, not a claim after conditioning on a rare neutral event. It does not apply when the joint gate passes but the individual readers are unavailable. For higher native rank, one word spans only one field line, so conclusion (42.59) is specifically unary.

There is a separate metric constraint on the neutral copy. Write an original unary metric as \(q_\alpha(u)=\operatorname{av}(\alpha u\bar u)\), with \(\alpha\) totally positive, and let the output weights \(\omega_j\) be positive. A diagonal joint metric restricts to
\[
q_\tau(u)=\operatorname{av}(\tau u\bar u),\qquad
\tau=\alpha+\sum_j\omega_jT_j\bar T_j.
\]
For every nonzero \(x\in V\), AM--GM yields
\[
\frac{q_\tau(x)}
{\operatorname{GM}(\tau)(NV)^{2/n}}
\ge N\bigl((x)V^{-1}\bigr)^{2/n}.
\tag{42.61}
\]
Here \(NV\) is fractional ideal norm, \(\operatorname{av}=n^{-1}\operatorname{Tr}\), and \(\operatorname{GM}\) is the geometric mean of the positive embedding values. The integral cofactor on the right is unchanged by scalar transport of the original lattice and word. Changing the scalar metric does not erase this lower bound. A measured favorable metric may still be useful; no uniformly favorable ratio follows from stacking.

## 11. Dependencies and the remaining original problem

The [shifted-Gaussian frame proof](../../research-audits/global-unconditional-audit-2026-12-06/SHIFTED_GAUSSIANS_AND_LOW_SCALE_CANONICAL_FRAMES.md) gives the direct-center construction and its complete constants. The [quadratic-rounding proof](../../research-audits/global-unconditional-audit-2026-12-06/DETERMINISTIC_QUADRATIC_ROUNDING_AND_CANONICAL_ADAPTED_FRAMES.md) gives the simpler deterministic alternative. Both use the developed [exact canonical-filtration algorithm](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) and [module Gaussian preparation](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), not a new oracle.

The [sparse fractional-phase proof](../../research-audits/global-unconditional-audit-2026-12-06/SPARSE_FRACTIONAL_PHASES_AND_JOINT_FOURIER_RETENTION.md) develops the peer-suggested support restriction together with the summed-rotation and joint-determinant refinement. The actual finite-group law is [Chapter 41](DETERMINISTIC_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md) and its [analytical companion](../../research-audits/global-unconditional-audit-2026-12-06/DETERMINISTIC_FIXED_RANK_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md). The [stacked-output proof](../../research-audits/global-unconditional-audit-2026-12-06/STACKED_SCALAR_FOURIER_OUTPUTS_AND_SHARED_WORD_NEUTRALITY.md) supplies the exact joint determinant, measured-content distinction and shared-word neutrality theorem.

Finite range preparation and Fourier transforms use [Chapter 6](DUAL_GAUSSIAN_BOOTSTRAP.md). Bounded coherent composition uses the operator-error convention explained in [Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md). Keeping sample registers coherent does not identify which section contains an original first and does not supply an additional postselection probability.

Every accepted frame preserves all original firsts and their exact objective. Every subsequent fixed-word capture probability is paid under the actual sampling law. A conversion from such a retained tag section to useful original progress is still required: neither a proper enlarged section, a sparse phase, nor a smaller quotient index establishes an unrestricted exact shortest-vector algorithm.
