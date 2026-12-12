# Exact lifting from a known saturated span

Exact decision for the last successive minimum is NP-complete on explicit free rank-two submodules of \(R^2\) in the ordinary coefficient norm, with \(R=\mathbb Z[X]/(X^n+1)\) and \(n\) dyadic. On the family below the entire shortest shell generates the kernel of a known projection. The quotient is a known scaled cube. Lifting any signed shortest quotient vector at least cost solves an NP-complete closest-vector problem. Both the primal and dual first shells are known without solving that problem.

Liu, Feng and Pan already proved exact Euclidean SIVP NP-complete on free rank-two modules over this same dyadic ring. Their §5 embeds principal-ideal CVP by adjoining a tag, obtaining the identity \(\lambda_{2n}^2=C^2+\operatorname{dist}(T,gR)^2\) before common scaling. Below we specialize that identity to a trinomial family with explicit primal and dual shortest shells, derive an inverse-linear relative decision gap, and prove rigidity for metrics preserving the affine ordering. The underlying ordinary-lattice CVP-to-SIVP reduction goes back to Blömer and Seifert. The hardness statement concerns the last successive minimum; the first minimum on these examples is given explicitly. [Liu–Feng–Pan, Theorem 1.2 and §5](https://arxiv.org/html/2608.23828v2#S5) · [Blömer and Seifert](https://doi.org/10.1145/301250.301441) · [Micciancio, §1](https://cseweb.ucsd.edu/~daniele/papers/SIVP-CVP.pdf#page=3)

## The two successive minima

Fix \(M\ge9\), let \(n=L^2\) for dyadic \(L\ge4\), and take \(g=M+X+X^{L+1}\). Write \(G\) for its coefficient multiplication matrix, \(D=M^2+2\), and \(Q=8n(M+2)\). Exact CVP on \(gR\) is NP-hard on targets \(T\in Q^{-1}R\) with \(\|T\|_\infty\le (D+1)/(2(M-2))+1\). Its shortest shell consists of the \(2n\) signed rotations of \(g\). The bound \(\|G\|_{\rm op}\le M+2\) and the lower bound \(\|Gv\|\ge(M-2)\|v\|\) follow by the triangle inequality. [Trinomial CVP theorem and proof](../../manuscript/src/dyadic-decoding/three-shifts.tex)

Choose the integer \(C=(M+3)L\), independent of \(T\). In particular \(C^2>\max\{\|T\|^2,n(M+2)^2\}\). The coefficient vectors
\[
       (Qgx-QTy,\; QC y),\qquad x,y\in R ,
\]
form an explicitly based free integral submodule of \(R^2\). The written basis entries and the hardness thresholds are bounded by polynomials in \(n\). Divide all squared lengths by \(Q^2\) for the following calculation and put \(d_T=\operatorname{dist}(T,gR)\). Then
\[
  \lambda_1^2=\cdots=\lambda_n^2=D,\qquad
  \lambda_{n+1}^2=\cdots=\lambda_{2n}^2=C^2+d_T^2 .
\]

Indeed the tag-zero submodule has the known basis of shortest rotations. Every one of the \(2^n\) binary coordinate words in that submodule costs at most \(n(M+2)^2<C^2\), including zero. Every nonzero tag costs at least \(C^2\). A tag other than a signed monomial costs at least \(2C^2\), strictly more than \(C^2+d_T^2\) since \(d_T\le\|T\|<C\). For a signed monomial \(y\), the map \(x\mapsto x/y\) preserves \(R\) and the rotation preserves lengths. Thus the first word outside the kernel costs exactly \(C^2+d_T^2\). Its \(n\) rotations project to a basis of the quotient. Together with the kernel basis they give \(2n\) independent words through this cost.

The threshold mapping sends \(d_T^2\le b\) to \(\lambda_{2n}^2\le Q^2(C^2+b)\) in the actual integral module. A certificate consists of \(2n\) independent lattice words through the threshold. In the displayed basis their coefficients have polynomial bit length by invertibility and the determinant bound on the inverse. Any exact SIVP solution must contain a nonzero tag, and dividing its first source coefficient \(x\) by the tag returns a closest preimage for \(T\).

The rounded hardness construction has squared YES and NO costs separated by at least \(3/4\) before multiplying by \(Q^2\). In fact the optimum is within \(1/8\) of \(\|T\|^2-\alpha(S)\), where \(\alpha(S)\) is the integer optimum of the source independent-set instance. Since \(C^2+\|T\|^2=O_M(n)\), a \(1+c_M/n\) approximation to the last minimum in length still distinguishes the two cases for some fixed \(c_M>0\).

The kernel is saturated, since the tag projection has free image \(R\) in source coordinates. Even one signed shortest word generates its entire module. Its internal coordinates therefore have unit content. In physical coordinates, projection perpendicular to the kernel gives \(QCR\); its first shell is completely explicit. All instances at a fixed degree have the same kernel and the same quotient. The binding information is the attachment \(y\mapsto -Ty\bmod gR\).

Before common scaling, the dual quadratic form at \((u,v)\in\mathbb Z^{2n}\) is
\[
 \|G^{-\mathsf T}u\|^2+C^{-2}\|v+T_{\rm mul}^{\mathsf T}G^{-\mathsf T}u\|^2 ,
\]
where \(T_{\rm mul}\) is multiplication by \(T\). If \(u\ne0\), the first summand is at least \(1/(M+2)^2>1/C^2\). Hence its entire first shell consists of the signed tag-dual axes. Uniform scaling by \(Q\) divides dual squared lengths by \(Q^2\).

## Reweighting the known kernel and tag

Suppose a positive invariant quadratic form on the same written \((x,y)\) preserves every strict comparison of the source costs \(\|gx-T\|^2\) in its \(y=1\) slice. Ties may be broken in the premise. Then the whole form must have the shape
\[
                  c\|gx-Ty\|^2+q_{\rm tag}(y),\qquad
                         c>0,\quad q_{\rm tag}>0 .
\]
In particular if \(d_T^2>D\), no such form has any root-tagged shortest vector. This holds for any number of adaptively chosen forms satisfying the comparison condition.

To see the rigidity of the slice, let \(F,F'\) be affine quadratic polynomials on \(\mathbb Z^n\), \(n\ge2\), with positive quadratic parts, the first rational. Suppose \(F(u)<F(v)\) implies \(F'(u)\le F'(v)\). For any nonzero \(u,v\), compare \(F(Nku)\) with \(F(Nlv)\) as \(N\) tends to infinity, and vary the positive rational \(k/l\) on each side of the crossing of their quadratic terms. This forces the two quadratic parts to be proportional on every \(u,v\). Rescale and clear denominators so the common matrix is a positive integral \(H\). Write \(\delta\) for the difference of the remaining linear forms. For a primitive integer vector \(v\), as \(x\) varies the differences \(F(x+v)-F(x)\) run over a translate of \(2\gcd(Hv)\mathbb Z\). The corresponding differences for \(F'\) are shifted by \(\delta(v)\). If \(|\delta(v)|>2\gcd(Hv)\), some two strict signs would be opposite. By the adjugate identity, \(\gcd(Hv)\) divides \(|\det H|\). It follows that \(\delta\) is bounded on primitive vectors. Taking \(v=k e_i+e_j\) with \(j\ne i\) forces each \(\delta(e_i)=0\).

The slice thus fixes the \(x\)-block and the cross column for \(y=1\) up to the same scale \(c\). Simultaneous rotation fixes every other cross column. Completing the square leaves a form on \(y\) alone, strictly positive by the Schur complement. The kernel contains words of cost \(cD\) whereas every signed root tag costs at least \(c d_T^2\).

The hard family contains arbitrarily large instances with \(d_T^2>D\). For the unrounded independent-set target on a site set \(S\), the trinomial proof gives \(2G^{\mathsf T}T_0=(D+1)\mathbf1_S\) and \(d_{T_0}^2=\|T_0\|^2-\alpha(S)\). Hence
\[
 d_{T_0}^2\ \ge\
 \left(\frac{(D+1)^2}{4(M+2)^2}-1\right)|S|.
\]
Rounding changes the distance by at most \(\sqrt n/(2Q)\). Site sets below any fixed size can be solved directly, so discarding them preserves hardness.

This excludes a readout that requires a correct root-tagged minimum while preserving the full affine ordering. A different ordering that preserves only an optimal answer, an algorithm interpreting nonroot outputs, and a separate theorem for narrower auxiliary ideals remain possible.
