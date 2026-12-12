# Recovering a shortest word from the profiles of two semilinear images

Let \(L\) have fixed ring rank over \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge4\) dyadic, and a positive invariant rational Gram matrix. Write \(K=\mathbb Q R\), \(\sigma(\zeta_{2n})=\zeta_{2n}^5\) and \(E=\mathbb Q(i)=\operatorname{Fix}\sigma\). A quasipolynomial search can use **two lists** of candidate Hermitian profiles. It succeeds if the first list contains the profile of \((1+T)x\) and the second contains the profile of \((1-T)x\) for the same shortest word \(x\). Here \(T\) is an integral semilinear operator constructed from the input, and both images have polynomially bounded grade relative to the first scale. Completion from the two lists takes no ideal-class allocation search.

## Two positive readings in a unary ideal

Write the source as \((I,\alpha)\), \(h(x)=\alpha x\bar x\) and \(g=(N(\alpha I\bar I))^{1/n}\). Acquire \(T=\beta\sigma\) with \(0\ne\beta\in I/(\sigma I)\) and physical operator norm \(O(n^{3/2})\). The short Hom lattice here has weight \(\alpha/(\sigma\alpha)\) and squared determinant scale one. Put \(w=\alpha\beta\bar\beta/(\sigma\alpha)\). Replace \(\beta\) by \(2\beta\) if necessary so that \(\prod_{j=0}^{[K:E]-1}\sigma^j w\ne1\), and recompute \(w\). There is at most one bad choice. This makes \(1+w\sigma\) invertible on \(K\), by iterating a putative kernel equation around the even orbit. It also makes \(1\pm T\) injective, since a nonzero vector in either kernel would have \(h=w\sigma h\). [Short integral semilinear maps](SHORT_INTEGRAL_SEMILINEAR_MAPS_FROM_THE_CANONICAL_FLAG.md)

For a pair of candidate profiles \(h_+,h_-\), solve
\[
       (1+w\sigma)h=(h_++h_-)/2
\]
by rational linear algebra. Reject zero or nonpositive \(h\). A true pair gives \(h=h(x)\). For \(u=Tx/x\) one then has
\[
       u+\bar u=(h_+-h_-)/(2h),\qquad u\bar u=w\sigma h/h .
\]
Factor the resulting quadratic over \(K\). Each nonzero root gives the section \(\beta\sigma x=ux\), whose nonzero solutions differ by scalars in \(E\). Intersect with the actual source by HNF and solve shortest vector there in ordinary dimension at most two. For finding one original minimum, keep the least verified original grade over all sections. Extra sections can be empty or can supply valid original candidates. A section containing an original minimum returns an original minimum, independently of how its other words transform.

All transformed profiles belong to the same ideal \(H=\alpha I\bar I\). If \(q(x)\le ng\), then \(q((1\pm T)x)\le (1+\|T\|)^2ng\). At this polynomial normalized cap one can use the positive near-ray search separately on both images. On a tried totally positive ray \(b\), let \(g_b=g/\operatorname{GM}b\). The sufficient test for a target \(v=h_\pm\) is
\[
       \big((\operatorname{av}(v/b))^2-(\operatorname{GM}(v/b))^2\big)/g_b^2
                  \le 1/4-\delta .
\]
Use the enlarged polynomial cap in the squared-mean grid. Its price follows from \(\operatorname{GM}v/g\le q((1\pm T)x)/g\), irrespective of the embedding condition number of \(b\). A fixed positive slack suffices. One may also search a whole input-derived span of positive rays of logarithmic dimension, independently on either arm. Exact affine profile spaces of logarithmic dimension give another source of lists. For example one can try spans of small subsets of physical profiles of written basis vectors. The pair search squares the number of candidate labels, preserving \(2^{O(\log^2(2n))}\operatorname{poly}(\beta_{\rm in})\) for quasipolynomial lists and fixed-height-exponent generation. No coordination of the randomness on the two sides is needed when each bounded-error list is amplified for completeness. [Positive near-ray acquisition](POSITIVE_PROFILE_LIFT_AT_THE_UNIQUENESS_THRESHOLD.md) · [Searching a span of positive rays](SEARCHING_SPANS_OF_POSITIVE_PROFILE_RAYS.md) · [Exact affine profile spaces](AFFINE_HERMITIAN_PROFILE_SEARCH.md)

## Rank-one tensors on any fixed-rank input

Use field coordinates and write \(Z(x)=xx^*\). Acquire a full-field-rank integral \(T_0=A\sigma\) of physical operator norm \(O_r(n^{3/2})\) as above. Let \(\mathcal B(Z)=A\sigma(Z)A^*\) on the rational space of Hermitian field matrices. Its rational dimension is \(d_0=nr^2/2\). Choose an integer \(m\) from \(1,\ldots,1+d_0\) for which neither \(1+m^2\mathcal B\) nor \(1-m^2\mathcal B\) is singular. Each bad positive \(m\) uses a distinct eigenvalue of \(\mathcal B\) with absolute value \(1/m^2\). Test the determinants exactly. Put \(T=mT_0\). Then \(1\pm T\) have no nonzero kernel by applying \(Z\) to a putative kernel word. Both still have polynomial physical norm.

Given candidate tensors \(Z_+,Z_-\), solve
\[
              (1+m^2\mathcal B)Z=(Z_++Z_-)/2 .
\]
Retain nonzero positive semidefinite Hermitian rank-one \(Z\), take a nonzero column \(v\), and write \(x=t v\) on its field line. Choose a \(K\)-linear row \(\ell\) nonzero on both \(v\) and \(Tv\), using coordinate rows and their small integer combinations. Set \(h=\ell Z\ell^*>0\), \(p_\pm=\ell Z_\pm\ell^*\). At a hit the ratio \(u=\ell(Tx)/\ell(x)\) has sum with its conjugate \((p_+-p_-)/(2h)\) and product \(m^2\ell\mathcal B(Z)\ell^*/h\). Solve the quadratic and
\[
                \ell(Tv)\,\sigma t = u\,\ell(v)\,t .
\]
The resulting original integral sections again have ordinary rank at most two. All matrix operations, including those on false pairs, have a fixed polynomial exponent on written height.

The tensor-tube search supplies exact candidate tensors near tried low-dimensional rational affine spaces. It applies to the transformed words by enlarging the cap. For \(s=s_1(L)\), \(q_L(x)\le nr s\) implies \(q_L((1\pm T)x)\le(1+\|T\|)^2nr s\). In the physical tensor metric the tensor length is at most \(\sqrt n\) times this latter squared grade, while the tensor's first length scale is at least \(s/\sqrt r\). The mesh count for dimension \(O_r(\log n)\) therefore stays strictly quasipolynomial. Each image can use a different space. The original cofactor of a first word can have arbitrary norm in this readout. [Tensor metrics, list radius and mesh](TENSOR_PROFILE_TUBES_IN_THE_ORIGINAL_METRIC.md)

Sometimes only the *directions* \(V_\pm=K(1\pm T)x\) are available. If they are distinct, write \(V=V_+\oplus V_-\) and let \(S\) act by \(+1,-1\) on these summands. Then \(x\in V\) and \(Tx=Sx\). Extend \(S\) to a \(K\)-linear invertible map of the ambient space. A maximal \(K\)-independent family of solutions in \(V\) has size at most two. Every coefficient expressing another solution in that family is fixed by \(\sigma\), by applying \(S^{-1}T\) to the expression. Hence the whole solution space has ordinary dimension at most four. Intersect and minimize as above. When the directions coincide, the direction alone yields only the common \(K\)-line.

This supplies a conditional search from original-Gram data at every fixed rank. Coverage by a pair of computed lists on the same minimum remains the open step. The scalar finite-place version can instead be expressed by one bounded real reading. [Bounded real residue and original-word completion](ONE_BOUNDED_REAL_READING_OF_THE_ORIGINAL_WORD.md)
