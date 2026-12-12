# Recovering two hidden cyclotomic lines by decoding trace-one projectors

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge2\) a power of two, and \(R=\mathcal O_K\). An input consists of an integral basis of a ring-rank-two lattice \(M\), a positive rational Gram matrix, and the isometric action of \(\zeta_{2n}\). The metric is \(q(v)=\operatorname{Tr}_{K/\mathbb Q}H(v,v)/n\) for the induced Hermitian form. Suppose \(M\) contains \(E=Re_1\oplus Re_2\) with \(H(e_i,e_j)=\delta_{ij}\), and write \(T=[M:E]\).

**Theorem.** Fix a rational \(\gamma>1\). If
\[
                          \gamma T^{1/n}<\sqrt2 ,
\]
the unordered pair of hidden \(K\)-lines can be recovered in bounded-error quantum time \(n^{O_\gamma(\log n)}\operatorname{poly}(\beta)\), where \(\beta\) is the written input length. The algorithm lists all the orthonormal frames in \(M\), including the possible phase choices on each line. The index and the frame need not be supplied. The same assertion holds when the input metric has an unknown positive rational scale. For \(T<2^{n/4}\) every valid choice generates the same signed unit orbits. For larger \(T\) the lines can remain unique while several choices of signed unit orbits fit the same input.

## What the other acquisition arguments give

The earlier binary-form construction already recovers the directions needed for this theorem. Apply its **first stage** directly to the rank-two input at the cap \(B=1\). The squared normalized determinant is \(g(M)=T^{-1/n}\). For every fixed \(c<\sqrt e\) with \(T^{1/n}\le c\), choose a fixed \(k\) with \(A_k^{1/k}>c\), where \(A_k=(\prod_{j=0}^k\binom{k}{j})^{1/(k+1)}\). The binary form lattice has squared normalized determinant \(g(M)^{-k}/A_k<1\). Evaluation at each cap-one vector therefore vanishes on its first canonical filtration term. Factoring one nonzero form in that term lists at most \(k\) lines covering every cap-one vector. This step uses the **total determinant** of \(M\). The stronger minimum-subdeterminant promise in the rank-two SVP theorem ensures coverage through the subsequent recursive descent. Even \(k=11\) suffices throughout the trace-one range, since \(\prod_{j=0}^{11}\binom{11}{j}>2^{66}\). [Binary-form determinant, canonical filtration and direction list](BINARY_FORM_DESCENT.md#why-such-a-form-can-be-found)

For a line belonging to any compatible orthonormal frame, its unary cofactor norm \(X\) is at most \(T\). Under the theorem's fixed slack, \(X^{2/n}\le T^{2/n}<2/\gamma^2\). Thus the existing unary completion on the binary-form lines also lists all compatible frames. A cap-one line cover extends to \(T^{1/n}\le c<\sqrt e\). The cofactor argument used here to complete all frames requires fixed slack below \(\sqrt2\). The example below gives two distinct line pairs already at \(T^{1/n}=\sqrt2\). [Unary completion](DYADIC_NORM_COMPLETION.md)

The centered trace-one projector and its known distance from \(\mathrm{Id}/2\) also occur in the earlier prescribed-value algorithm, where the lower determinant estimate uses the Hermitian value ideal and the auxiliary lattice consists of scaled endomorphisms. Here the tensor lattice \(M\otimes_R\bar M\) supplies a different estimate in terms of the hidden-frame index. The result gives an alternative proof across an acquisition range already covered by binary forms and unary completion. [Prescribed-value projectors and binary forms](PROJECTOR_NORM_RECOVERY.md#one-list-of-orthogonal-projectors) · [Earlier Frobenius construction for frames](FROBENIUS_BINARY_FRAME.md)

The canonical-filtration frame argument gives the same rank-two range by computing a destabilizing space when \(M\) is unstable and recovering the axes separately on that space and its perpendicular. It also handles rank three when \(T^{2/n}\le c<(3/2)^{3/2}\). The proof below uses a single affine trace-zero lattice of ring rank three for either type of rank-two input. Its unstable filtration enters only the proof of the determinant estimate. The sharp boundary example complements the coordinate-line criterion in the splitting argument. [Semistable frame splitting and coordinate-line criterion](SEMISTABLE_FRAME_SPLITTING.md#a-proper-destabilizing-space-must-be-a-coordinate-space)

## The public affine lattice

Choose a \(K\)-basis of \(V=M\otimes_R K\). In this basis write \(H(v,v)=v^*Gv\). The field coordinates and \(G\) are computable by rational linear algebra using the marked isometry and its powers. Form \(W=M\otimes_R\bar M\subset V\otimes_K\bar V\) with its Hilbert–Schmidt metric induced by \(H\) in both factors. The bar on the second module conjugates its scalar action. Identify a tensor of matrix \(B\) with the endomorphism of matrix \(BG\). Thus the identity corresponds to \(Q=G^{-1}\), and contraction is the \(K\)-linear map \(\operatorname{tr}(B)=\operatorname{Tr}_{\mathrm{mat}}(BG)\). In the true frame
\[
 P_i=e_i\otimes\bar e_i\in W,\qquad Q=P_1+P_2,\qquad
 \|P_i-Q/2\|^2=1/2 .
\]
The last equality holds in every complex embedding and hence in normalized trace metric.

Compute the ring-rank-three lattice \(W_0=W\cap\ker\operatorname{tr}\). Integer linear algebra on the coefficients of \(\operatorname{tr}\) finds \(B_0\in W\) with \(\operatorname{tr}(B_0)=1\), or certifies the affine lattice empty. For example, HNF applied to products of the given ordinary basis vectors produces \(W\); clearing rational denominators makes the contraction an integer matrix. The center \(Q/2-B_0\) belongs to \(W_0\otimes_\mathbb Z\mathbb Q\). Apply Galactic Theorem B(a) in \(W_0\) at this center and translate the resulting list by \(B_0\). Only the Gram, the restricted scalar action, and the rational center are needed. [Galactic, Theorem B(a), p. 63](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=63)

## The determinant estimate in trace zero

Write \(\operatorname{nd}(P)=\operatorname{covol}(P)^{1/\operatorname{rk}_{\mathbb Z}P}\) and \(\operatorname{nd}_{\min}(P)\) for the least such value among its nonzero sublattices. We claim
\[
             \operatorname{nd}_{\min}(W_0)
                 \ \ge\ \operatorname{nd}(M)^2=T^{-1/n}.             \tag{1}
\]
Here \(\operatorname{covol}(E)=1\) in coefficient norm, so \(\operatorname{covol}(M)=1/T\).

To compare Arakelov and ordinary determinants, write a projective \(R\)-lattice \(P\) of rank \(k\) as \(\bigoplus_{j=1}^k I_j v_j\) in a field basis, where the \(I_j\) are fractional ideals. In normalized trace metric its ordinary covolume is
\[
     \left(\prod_j NI_j\right)\prod_{\sigma\,\mathrm{mod}\,\mathrm{conj}}\det G_\sigma ,
\]
where \(G_\sigma\) is the Hermitian Gram matrix on the \(v_j\) at \(\sigma\). Indeed \(R\) in the coefficient metric has covolume one. In each complex space the real volume factor of the Hermitian metric change is \(\det G_\sigma\). Consequently the normalized Arakelov slope is \(-\log\operatorname{nd}(P)\). This also holds for the induced and quotient metrics. The ordinary canonical first filtration term is fixed by every lattice isometry. In particular it is stable under \(\zeta_{2n}\), hence is an \(R\)-submodule. The ordinary minimum normalized determinant is therefore detected on an \(R\)-submodule. These facts identify semistability in the two conventions. [Galactic, Lemma 11.5](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=62) · [Bost–Chen, normalized degrees and slopes](https://arxiv.org/abs/1203.0216)

If \(M\) is semistable then so is \(\bar M\). Bost–Chen's Theorem B proves semistability of their Hermitian tensor product since the product of their ranks is \(4\le9\). Its normalized determinant is \(\operatorname{nd}(M)^2\), by additivity of slopes under tensor product. This lower bound holds on the sublattice \(W_0\). [Bost–Chen, Theorem B](https://arxiv.org/pdf/1203.0216#page=20)

If \(M\) is unstable, let \(A\) be its saturated first filtration term and \(B=M/A\) with quotient metric. Both have ring rank one. Put \(a=\operatorname{nd}(A)\), \(b=\operatorname{nd}(B)\). Then \(a\le b\) and \(ab=T^{-1/n}\) by the covolume identity for orthogonal projection. Set
\[
 F_1=A\otimes\bar A,\qquad F_2=A\otimes\bar M+M\otimes\bar A .
\]
The filtration \(F_1\subset F_2\subset W\) has \(F_2/F_1=(A\otimes\bar B)\oplus(B\otimes\bar A)\), and \(W/F_2=B\otimes\bar B\). These are exact lattice quotients, as can be checked in a splitting of the sequence of projective \(R\)-modules. Their quotient metrics have the indicated tensor form and the two middle summands are orthogonal, by using an orthogonal splitting *at each embedding*.

Every rank-one cyclotomic module is semistable by irreducibility of the scalar action. The middle summands have normalized determinant \(ab\) and the last has \(b^2\ge ab\). For a sublattice of \(W/F_1\), intersect with the middle term and project onto the last. Its covolume is at least the product of the intersection and projected covolumes, since the projection is contractive on the quotient by the intersection. The ranks add, so its normalized determinant is at least \(ab\). For a sublattice in the orthogonal middle sum use the same argument on the two summands. All projections in these arguments lie in the stated quotient lattices. Contraction is injective on the \(K\)-line of \(F_1\), since it sends \(u\otimes\bar u\) to \(H(u,u)\ne0\). Orthogonal projection to \(W/F_1\) therefore injects the rational span of \(W_0\) and can only decrease the volume of each sublattice. This proves (1) in the unstable case as well.

## Extracting the lines, phases and scale

The published list radius is at least \(\operatorname{nd}_{\min}(W_0)/\gamma>1/\sqrt2\). It includes \(P_1,P_2\). For each candidate \(B\), test whether \(BG\) is self-adjoint for \(H\), idempotent and of field rank one. Its image and kernel then give orthogonal lines. Intersect both lines with \(M\) using rational linear algebra. On a line with field coordinate \(z\) the resulting lattice is a fractional ideal \(I\) with Hermitian weight \(\alpha\). For a true unit vector \(z\) one has \(z\bar z=1/\alpha\). Its cofactor norm \(X=N_{K^+/\mathbb Q}((1/\alpha)/N_{K/K^+}(I))\) is \([I:Rz]\le T\), since the line index injects into \(M/E\) for any realizing frame. Discard nonintegral cofactors and those with \(X^{2/n}>2/\gamma^2\). The remaining trials are covered by the unary algorithm for any fixed \(c<2\) with \(2/\gamma^2\le c\). Test all returned pairs for membership and orthonormality, grouping signed root rotations if desired. Each valid pair gives a rank-two submodule of covolume one and hence the same index \(T\). If \(\gamma\ge\sqrt2\) the initial promise is empty. [Unary norm completion](DYADIC_NORM_COMPLETION.md)

Uniqueness of the lines has a separate elementary proof. The denominator of any \(v\in M\) in true frame coordinates is the annihilator of the cyclic module generated by its class in \(M/E\), of norm at most \(T\). A nonzero scalar component then has squared coefficient norm at least \(T^{-2/n}\) by AM–GM on its embeddings. A vector supported on both lines has energy at least \(2T^{-2/n}>1\) for \(T<2^{n/2}\). Thus any orthonormal frame in that range uses precisely the two original lines. The promise supplies fixed slack below this bound. At \(T=2^{n/2}\), with \(i=\zeta_{2n}^{n/2}\), take
\[
 M=E+R(e_1+e_2)/(1+i).
\]
The denominator ideal \((1+i)\) has norm \(2^{n/2}\), and \((e_1+e_2)/(1+i),(e_1-e_2)/(1+i)\) are an orthonormal frame in \(M\). Their lines differ from those of \(E\). Thus even unlimited computation cannot identify the original line pair for every input at the boundary.

When \(T<2^{n/4}\), the denominator energy bound forces every energy-one vector to belong to \(E\), whose unit vectors are its signed rotations. At larger index distinct phase orbits may occur already on the same line. For example in degree 32 take \(f=X^3-X-1\), \(f^*=1-X^2-X^3\), and \(u=f^*(\zeta)/f(\zeta)\). Its absolute square is one, and its denominator ideal has norm \(7937<2^{16}\). In \(M=(R+uR)e_1\oplus Re_2\) both \((e_1,e_2)\) and \((ue_1,e_2)\) are frames. Their signed unit orbits differ because \(u\) is nonintegral. [Denominator energy theorem](SHARP_DENOMINATOR_ENERGY_GAP.md) · [Exact denominator certificate](../code/experiments/odd_denominator_obstruction.py)

For an unknown rational scale \(c>0\), form the determinant line of \(M\) using the given Hermitian form \(cH\). If its coordinate ideal is \(I\) and its metric weight is \(\beta'\), the ideal \(\nu=\beta'N_{K/K^+}(I)\) is independent of the chosen field coordinate. In the true coordinate \(e_1\wedge e_2\), \(I\supset R\), \(NI=1/T\), and \(\nu=c^2N_{K/K^+}(I)\). Thus \(c^2\in\nu\), and \(g=(N_{K^+/\mathbb Q}\nu)^{2/n}=c^2T^{-2/n}\). The positive generator \(g_0\) of \(\nu\cap\mathbb Q\) satisfies \(g\le g_0\), since \(g_0O_{K^+}\subseteq\nu\), and \(c^2/g_0\) is a positive integer at most \(T^{2/n}<2\). Hence \(c^2=g_0\). Take the rational square root and rescale before decoding. All tensor lattices here have fixed ring rank, and their matrices and the affine center have polynomial written size by tensor arithmetic and HNF. The Galactic list length is constant at fixed \(\gamma\); the unary solver has polynomially many outputs. Amplify the quantum calls to bounded total error.

## A determinant obstruction for high-gap quaternary graphs

Let \(L=\tfrac12\{(u,v)\in R^2:v=fu\bmod 4R\}\) with \(f\bar f=-1\bmod4R\), in the physical coefficient metric. Here \(2R^2\) is the hidden frame. The normalized model is \(M=L/2\supset E=R^2\), of index \(T=4^n\). The original Hermitian form on \(L\) is integral and unimodular: the \(R\)-basis \((1,f)/2,(0,2)\) has integral Gram of determinant one. Thus the ideal generated by its Hermitian pairings is \(R\) (locally the Gram cannot vanish modulo a prime). It follows that \(\operatorname{tr}(W)=\tfrac14R\) for \(M\). Also \(\operatorname{covol}W=T^{-4}=4^{-4n}\). The orthogonal quotient by trace zero has squared metric \(q_0/2\) on the trace coordinate, because its representative is \((\operatorname{tr}/2)\operatorname{Id}\). Its covolume is \((4\sqrt2)^{-n}\). Therefore
\[
  \operatorname{nd}_{\min}(W_0)\le\operatorname{nd}(W_0)
     =\left(\frac{4^{-4n}}{(4\sqrt2)^{-n}}\right)^{1/(3n)}
     =\frac{2^{1/6}}4 .
\]
This is below the required distance \(1/\sqrt2\) for every graph slope. Sharpening the lower estimate (1) on this same lattice cannot certify recovery using the guaranteed Galactic radius. The calculation gives no computational hardness lower bound. Recovery from a single sufficiently short vector of the original graph remains a separate theorem. [One-call reduction](HIDDEN_FRAME_ONE_CALL.md)

In the physical graph lattice \(L\), before passing to \(L/2\), the corresponding trace-zero determinant is \(2^{1/6}\). Quadratic tensor lengths scale by \(1/4\) on passing to \(L/2\), agreeing with the calculation above. The splitting note proves stronger radius obstructions for affine scalar markers with scalar-ideal twists, for self-adjoint tensors, and for the exact pure-axis pencil in the odd-prime Frobenius construction. Those obstructions concern the indicated targets and guaranteed radii. [Quaternary graph determinant and Frobenius bounds](SEMISTABLE_FRAME_SPLITTING.md#exact-limits-on-the-quaternary-graphs)
