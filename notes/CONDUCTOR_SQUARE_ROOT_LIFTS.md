# Recovering a conductor residue map and using it for exact SVP

Let \(m\ge2\) be a power of two and \(L\) a module lattice over \(\mathbb Z[\zeta_{4m}]\). Multiplication by \(\zeta_{4m}\) is an isometry \(J\). Suppose a supplied integral isometry \(T\) satisfies \(T^2=1\) and \(TJ=-JT\). Put \(C=L^T,\ \eta=J^2,\ S=\mathbb Z[\eta]\), and \(F=\mathbb Q(\eta)\) of degree \(m\). All minima below are squared lengths. The traces \(a=(1+T)v,\ b=J^{-1}(1-T)v\) lie in \(C\), satisfy \(4q(v)=q(a)+q(b)\), and determine \(v=(a+Jb)/2\). We consider the case in which all residues in \(C/2C\) occur. Trace pairs are then exactly those with \(b\equiv\phi a\bmod 2C\), where \(\phi^2=\eta^{-1}\). Integer normal form computes this graph and tests full projection. [Trace-coordinate proof](INDECOMPOSABLE_CONDUCTOR_DOUBLING.md#the-remaining-search-is-a-match-between-two-child-residues)

**Theorem.** Suppose \(C\) has ring rank two. From its rational Gram matrix \(G\), scalar action, and \(\phi\), a quantum quasipolynomial-time algorithm finds every integral \(S\)-linear lift \(A\) with
\[
     A^2=\eta^{-1}I,\qquad A\bmod 2C=\phi,\qquad A^{\mathsf T}GA\preceq3G .
\]
There is at most one such lift up to sign. If one exists, a single exact SVP call on \(C\) with \(h(x)=(q(x)+q(Ax))/4\) solves the parent. This halves the rational dimension. At fixed success probability the acquisition cost is \(\exp(O(\log^2(2m)))\operatorname{poly}(\beta)\), where \(\beta\) is the input bit length. The smaller exact SVP call has its own cost.

## Finding the operator

Use the lattice of integral trace-free endomorphisms
\[
     E=\operatorname{End}_S(C)\cap\mathfrak{sl}_2(F),\qquad
     f(X)=\frac1m\operatorname{Tr}_{\mathbb Q}(G^{-1}X^{\mathsf T}GX).
\]
Here \(\operatorname{Tr}_{\mathbb Q}\) is ordinary trace on \(C_{\mathbb Q}\). The lattice has rational dimension \(3m\), ring rank three, and scalar isometry \(X\mapsto\eta X\). Compute it as an integer kernel in the given basis of \(C\). Impose commutation with \(\eta\) and \(\operatorname{Tr}_{\mathbb Q}(\eta^j X)=0\) for \(0\le j<m\). The latter equations impose field trace zero by the nondegenerate field-trace pairing. This works for nonfree \(C\).

The form \(f\) averages the squared Hilbert–Schmidt norm in the Hermitian metric at each field embedding. The polynomial \(Z^2-\eta^{-1}\) is irreducible over \(F\), since either root generates the next dyadic field. Every square root has field trace zero and determinant \(-\eta^{-1}\). At each embedding its two singular values are reciprocal. Thus the squared distortion \(\kappa=\sup_{x\ne0}q(Ax)/q(x)\) gives
\[
      \kappa^{-1}G\preceq A^{\mathsf T}GA\preceq\kappa G,\qquad
      f(A)\le\kappa+\kappa^{-1}.
\]
In particular \(f(A)\le10/3\) for the required lifts.

In fact we can recover every such square root of \(f(A)\le R^2\) for any fixed bound \(R^2<4\). Compute the canonical filtration of \(E\) and take the saturated prefix \(U\) with all successive normalized covolumes strictly below one, allowing the empty prefix. Its rational span \(V\) is an \(F\)-subspace by uniqueness of the filtration and scalar invariance. [Canonical filtration algorithm, Corollary 9.9](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L388)

Every positive-rank Euclidean quotient of \(U\) by a saturated sublattice has normalized covolume strictly below one. Indeed a rank-\(j\) sublattice has covolume at least the product of the \(j\) smallest filtration slopes, repeated by rational dimension. Intersect the sublattice with the filtration, project the pieces, and apply semistability of each quotient to obtain the bound. Dividing the covolume of \(U\) by it gives the product of the remaining slopes. By duality, every positive-rank sublattice of \(U^*\) has normalized covolume strictly above one.

The rational bilinear form \(B(X,Y)=m^{-1}\operatorname{Tr}_{\mathbb Q}(XY)\) is integral on \(E\). The two-by-two matrix trace \(\operatorname{tr}_F(XY)\) lies in \(S\), as seen in a free local basis at every prime. The normalized trace from \(F\) to \(\mathbb Q\) extracts the constant power-basis coefficient. Also \(B(X,Y)\) is the Frobenius inner product of \(X^\dagger=G^{-1}X^{\mathsf T}G\) with \(Y\) in the specified normalization. Hence \(U\to U^*\) defined by \(B\) is integral and contractive, since adjoint is an isometry and orthogonal projection is contractive. A nonzero image would have covolume at most that of the quotient by its kernel, contradicting the two strict bounds. Thus \(B(V,V)=0\).

Replacing \(X\) by its field multiples shows that \(\operatorname{tr}_F(XY)\) vanishes identically on \(V\). The trace form on \(\mathfrak{sl}_2(F)\) is nondegenerate of dimension three, so a totally isotropic subspace has dimension at most one. Consequently \(V=0\) or \(V=FN\) with \(N\ne0,\ N^2=0\), by trace zero, \(\operatorname{tr}_F(N^2)=0\), and Cayley–Hamilton.

Solve for one trace-free integral lift \(A_0\) of the residue by integer normal form. Failure certifies an empty list. All candidates belong to \(A_0+2E\). With \(P\) the orthogonal projection off \(V\), the quotient lattice \(2P E\) has minimum normalized determinant at least two by the filtration. Apply the published list decoder to \(2P E\) at \(-P A_0\) with a fixed rational \(\gamma>1\) such that \(2/\gamma>R\). It lists every projection of interest, with a constant list bound depending on \(\gamma\). For \(R^2=10/3\) take \(\gamma=21/20\). Compute quotient coordinates and the Gram by normal form and a rational Schur complement. [List-decoding algorithm, Theorem B(a)](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean#L414)

Lift each decoded projection to an affine representative \(A_1\in A_0+2E\). When \(V=0\) this specifies the point to test. For \(V=FN\), every possible root in that fiber has the form \(A_1+tN,\ t\in F\), with
\[
       \det_F(A_1+tN)=\det_F(A_1)-t\operatorname{tr}_F(A_1N).
\]
If the coefficient is nonzero, equating the determinant to \(-\eta^{-1}\) determines \(t\). If it vanishes, the fiber has no root. Indeed any such root would have zero trace pairing with \(N\), hence anticommute with \(N\) by the trace-free two-by-two identity. It would preserve the proper field line \(\ker N\), contradicting irreducibility. Check integrality, the original residue, square, Frobenius bound, and any requested distortion inequality by exact rational arithmetic.

There is one rank-three filtration and one list-decoding call of ring rank at most three. The integer kernels, initial lift, and Hermitian or rational Gram data have polynomial-bit presentations by minor bounds. A saturated prefix of covolume at most one also has a polynomial-bit presentation. For a rank-\(d\) prefix with ambient Gram \(H\), each integer basis minor is bounded by \(\lambda_{\min}(H)^{-d/2}\) using exterior powers. This bounds the size of a saturated normal form. Discard out-of-radius projections before lifting. The remaining quotient coordinates have polynomial bit length by the smallest-eigenvalue bound for the rational quotient Gram and the size of the target.

**Uniqueness.** Suppose \(A,B\) are roots of the same residue with \(f(A),f(B)<4\). Write \(X=(A+B)/2,\ Y=(A-B)/2\). They are integral, trace-free, and anticommute. If either is nonzero and singular, it is nilpotent and \(A=X+Y\) preserves its kernel, contradicting irreducibility. If \(B\ne\pm A\), both are nonsingular. Each then has \(f\ge2\), since the squared Hilbert–Schmidt norm at an embedding is at least twice the absolute determinant, and a nonzero integral determinant has absolute algebraic norm at least one. This contradicts \(f(X)+f(Y)=(f(A)+f(B))/2<4\).

## One exact call on a smaller lattice

The lift is invertible over \(C\), with \(A^{-1}=\eta A\). Set \(p=(a+A^{-1}b)/2,\ z=(a-A^{-1}b)/2\). These run independently over \(C\) by the full residue graph. The parent energy is
\[
       \tfrac14\big(q(p+z)+q(A(p-z))\big).
\]
Let \(H=G+A^{\mathsf T}GA,\ D=G-A^{\mathsf T}GA\), and \(\theta=(\kappa-1)/(\kappa+1)\). Then \(-\theta H\preceq D\preceq\theta H\), so the absolute cross term is at most \(2\theta\sqrt{h(p)h(z)}\). For \(p,z\ne0\) the energy is at least
\[
       (1-\theta)(h(p)+h(z))\ \ge\ \frac{4}{\kappa+1}\,\mu_h(C).
\]
For \(\kappa\le3\) this is at least \(\mu_h(C)\). Set \(z=0\) and take a shortest \(x=p\) for \(h\) to attain the bound \(\mu_h(C)\) in the parent. The output vector is \((x+JAx)/2\). The new form is invariant under \(A^{-1}\), whose square is \(\eta\), so the child can also be presented at ring rank one over the original field.

The constant three is sharp for using \(h\) alone. Take \(P=S^2\), \(Q(u,v)=\|u\|^2+k\|v\|^2\), and the graph \(\{(x,y)\in P^2:y\equiv Ax\bmod 2P\}\) with \(A(u,v)=(\eta^{-1}v,u)\). Use the sum of the two \(Q\) metrics. Then \(C=2P\), the lift has squared distortion \(k\ge1\), and the changed child minimum is \(1+k\). The parent minimum is \(\min(4,1+k)\). A pair of nonzero residues forces a nonzero entry on each of the two differently weighted tracks, while an even pair has minimum four. Both bounds are attained. Choosing rational \(k>3\) arbitrarily close to three gives the strict gap.

In the doubling reduction on an arbitrary rank-one input with scalar \(J_0\), the fixed child in its planted chart is \(x\mapsto(x,x)\). Its compatible lift is \(A=J_0^{-1}\), of distortion at most \((1+\delta)/(1-\delta)\) when the doubling metric differs from the scaled original metric by relative error at most \(\delta\). The algorithm recovers precisely this operator and its negative from the child data. With \(A=J_0^{-1}\) the displayed witness in the doubling chart is \((x,0)\). The remaining exact call has the original input's rational dimension. A way to reduce that call is still needed for arbitrary inputs. [Arbitrary-input doubling construction](INDECOMPOSABLE_CONDUCTOR_DOUBLING.md#encoding-the-input-into-the-symmetric-parent)

The small replay receives a sheared child Gram and the residue. It finds the nilpotent space by exact short-vector enumeration, enumerates the projected list, and solves the linear equation on each fiber. For lower-field degrees two and four it recovers exactly the two signs at squared distortions two and three. Independent searches of the changed child and the original graph give squared minima three and four, respectively. [Operator and graph replay](../code/experiments/conductor_operator_lift.py)

## Finding a near-isometric involution on a rank-one input

There is also a direct acquisition algorithm on an original rank-one input \(I\) of degree \(n=2m\ge4\). Write \(K=\mathbb Q(\zeta_{2n}),\ R=\mathbb Z[\zeta_{2n}],\ \sigma(\zeta)=-\zeta\), and \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\). Here \(I\) is a fractional ideal and \(\alpha\) is totally positive. From the original input alone, the algorithm finds every integral \(\sigma\)-semilinear \(T\) with \(T^2=1\) and normalized squared Frobenius norm at most any fixed \(R_0^2<4\). This includes all such involutions of squared distortion at most any fixed \(\kappa<4+\sqrt{15}\).

The integral semilinear maps \(x\mapsto b\sigma x\) form the fractional ideal \(I(\sigma I)^{-1}\) on \(b\). Its normalized squared Frobenius norm is
\[
       f_1(b)=n^{-1}\sum_{\tau:K\hookrightarrow\mathbb C}
                 |\tau b|^2\,\frac{\tau\alpha}{\tau(\sigma\alpha)} .
\]
This lattice has covolume one. The ideal has absolute norm one, the weights multiply to one, and the power basis is orthonormal in the unweighted normalized trace metric. Its minimum normalized determinant is also one, since the scalar isometry \(b\mapsto\zeta b\) is irreducible over \(\mathbb Q\) and preserves the canonical filtration. In input coordinates use the integer kernel of \(TJ=-JT\) with the rational Frobenius Gram.

Every integral involution induces one of two explicit scalars on \(I/2I\). Write \(T=b\sigma\) and choose \(v\) with \(b=v/\sigma v\), possible since \(b\,\sigma b=1\). The \(\sigma\)-stable ideal \(v^{-1}I\) has the form \(\pi^s\mathfrak a R\), where \(\pi=1-\zeta,\ s\in\{0,1\}\), and \(\mathfrak a\) is a fractional ideal of the lower field. At odd primes the valuations descend in the unramified extension. At the unique prime above two, the relative ramification index is two and \(s\) accounts for its parity. For \(y\in\mathfrak a R\), \(\sigma y-y\in 2\mathfrak a R\), as follows by expanding over the basis \(1,\zeta\). For \(x=v\pi^s y\) it follows that
\[
        Tx\equiv w^s x \pmod {2I},\qquad
        w=\frac{1+\zeta}{1-\zeta}=\sum_{j=1}^{n-1}\zeta^j\in R^\times .
\]
Both reductions are computable from the input scalar matrix, including on nonfree ideals. [Two ideal charts](CONDUCTOR_FOLD.md#why-the-fixed-child-contains-a-minimum)

For each scalar reduction solve the integral affine congruence, whose direction is \(2\operatorname{Hom}_\sigma(I,I)\) with minimum normalized determinant two. Decode each resulting coset at zero, choosing a fixed rational \(\gamma>1\) with \(2/\gamma>R_0\), then check the square and any specified distortion. For an involution the squared singular values at the embeddings paired by \(\sigma\) are reciprocal, so \(f_1(T)\le(\kappa+\kappa^{-1})/2\). This proves the claimed distortion range using two fixed-rank calls. In particular \(f_1(T)\le5/3\) for \(\kappa\le3\). At degree eight the replay also recovers an involution of distortion strictly between three and five.

**Rank-one uniqueness at distortion three.** At \(n\ge8\) there is at most one involution up to sign with \(\kappa\le3\). Let \(T,U\) be two and write \(U=uT\). Since \(I\) is an invertible fractional ideal, \(u\in R^\times\). In \(R/2R=\mathbb F_2[t]/(t^n)\) with \(t=1+\bar\zeta\), the element \(\bar w=1+t^{n-1}\) has square one. Thus \(u\bmod2R\) is either \(1\) or \(\bar w\) by the two reductions. In the expression for \(f_1(U)\), each \(|\tau u|^2\) is weighted by a squared singular value of \(T\) in \([1/3,3]\). Some weight exceeds \(1/3\) by reciprocity, and all \(\tau u\) are nonzero. Consequently
\[
       \tfrac13\|u\|_{\rm coeff}^2<f_1(U)\le5/3.
\]
The coefficient weight of \(\bar w\) is \(n-1>4\), excluding that residue. With \(u\equiv1\bmod2R\), the constant coefficient is odd and all remaining coefficients are even. Squared norm below five leaves only \(u=\pm1\).

For a returned \(T\) of squared distortion \(\kappa\le3\), compute \(C=I^T\). If \(I=C\oplus JC\), the averaged metric \(q_T=(q+q\circ T)/2\) makes these summands orthogonal and agrees with \(q\) on each. A vector with two nonzero components has \(q_T\ge2\mu(C)\), hence \(q\ge2q_T/(1+\kappa)\ge\mu(C)\). A shortest fixed vector attains equality. This gives an exact half-degree child. For the standard signed shift \(J\) and Gram \(5I+J+J^{\mathsf T}\), the sign substitution has squared distortion at most \(7/3\) and changes the Gram. The replay recovers it and its negative at degrees four and eight and verifies minimum five on the fixed child and parent. [Rank-one acquisition replay](../code/experiments/conductor_operator_lift.py)

There is a further test in the ramified case \(C\oplus JC\subsetneq I\). Write \(T=b\sigma\) and choose \(v\) with \(b=v/\sigma v\). Then \(v^{-1}I\) is \(\sigma\)-stable. Here \(v^{-1}I=(1-\zeta)\mathfrak a R\) for a lower-field ideal \(\mathfrak a\). In coordinates \(v(a+\zeta d)\), this means \(a,d\in\mathfrak a\) and \(a+d\in N=(1-\eta)\mathfrak a\). The fixed child is \(vN\), and the averaged energy is \(Q(a)+Q(d)\) for a computable rational form \(Q\) on \(\mathfrak a\). [Ideal classification and coordinates](CONDUCTOR_FOLD.md#why-the-fixed-child-contains-a-minimum)

Put \(c=\mu_Q(N)\), choose a rational \(g>0\) with \(Q(\mathfrak a)\subseteq g\mathbb Z\), and set \(\theta=(\kappa-1)/(\kappa+1)\). If \(\theta\le g/(c+g)\), exact search reduces to \(vN\) and the at most \(2m\) sublattices \(v(u+\zeta)\mathfrak a\) with \(u\) a lower-field root of unity. Indeed for a pair with \(a,d\ne0\) outside these lines, each \(a\pm\eta^j d\) is a nonzero element of \(N\). Some inner product \(\langle a,\eta^j d\rangle_Q\) is nonzero since the rotations of \(d\) span \(F\). Evaluating the smaller of the two squared lengths at that \(j\) gives \(Q(a)+Q(d)>c\). Discreteness gives \(Q(a)+Q(d)\ge c+g\), and hence \(q\ge(1-\theta)(c+g)\ge c\). A pure vector admits a fixed representative of identical length. All the line children have half the degree and retain the original metric. An explicit upper bound for \(c\) can replace \(c\) in this sufficient test.

The distortion bound three alone does not ensure this cover in a ramified lattice. At degree \(32\), take \(I=(1-\zeta)R\) with the invariant integral Gram given by the two rows in the replay. The sign substitution has distortion strictly below three, certified by positive rational pivots in \(3G-T^{\mathsf T}GT\). The parent has 128 shortest vectors of squared length \(508\). One is \(a=1,\ d=-\eta^3+\eta^4-\eta^{15}\). The fixed child has minimum \(512\), and the least energy on all 32 root lines is \(516\). Rank-one uniqueness excludes another pair of near-isometric involutions at this distortion. Replacing \(T\) by \(-T\) exchanges the two axes by \(J\) and permutes the same root slopes. [Degree-32 input and exact enumeration](../code/experiments/ramified_conductor_distortion.py)

A separate search recovers all 128 minima from degree-16 data on this example. Since \(q>q_T/2\) on nonzero vectors, every improvement over \(512\) has \(Q(a)+Q(d)<1024\). The two components must be in the odd coset of \(N\), since a nonzero even component costs at least \(512\) and a pure vector has cost at least \(512\). The projected lattice has minimum \(368\). After a scalar rotation the first component therefore costs strictly less than \(512\), and the second costs at most \(655\). Exact half-degree enumeration finds six possible first-component orbits and 1312 possible partner words. Checking original energies and restoring the scalar orbits agrees with independent full-parent enumeration. A uniform quasipolynomial bound on acquiring and searching such lists remains open.

## Cost through a covered tower

These results give a quasipolynomial exact algorithm on inputs where the reductions cover every required node down to degree two. One can start with the rank-two lift test and present its single child at rank one, or start directly at rank one. At a rank-one node recover the involutions from the input. Use a successful split or ramified test, solve its children, and return the least original energy with its witness. The ramified test can use the fixed child's exact answer, or an upper bound from a basis vector before recursively solving any child. If no test applies, the algorithm reports that it did not certify an answer. Each successful node produces \(O(n)\) children and the degree halves at every rank-one edge. The optional initial rank-two step halves rational dimension. The tree therefore has \(\exp(O(\log^2(2n)))\) nodes. Amplify the published quantum routines to a fixed total success probability over this tree. At the leaves use fixed-dimensional exact SVP.

For input-size control, refresh each integral child basis by exact LLL. In rational dimension \(d\), \(2L\subseteq C\oplus JC\subseteq L\), with the axes orthogonal in \(H=(G+T^{\mathsf T}GT)/2\) and identical restricted Gram \(G_C\). Hence
\[
      \det G_C=[L:C\oplus JC]\sqrt{\det H}
                \ \le\ 2^{3d/2}\sqrt{\det G}.
\]
This uses \(H\preceq2G\) for the rank-one near-isometry test. In the rank-two step \(H=G\) and the changed child Gram is at most \(G_C\), since \(\kappa\le3\). It is integral as the pullback of the original Gram along \(x\mapsto(x+JAx)/2\). On a ramified line the original energy is at most \(2q_T=4Q(d')\) on the coordinate \(d'\in\mathfrak a\). Its Gram determinant is therefore at most \(4^m\det G_C\), since \(N\) has index two in \(\mathfrak a\). These inequalities bound every child log determinant by \(O(d)+\tfrac12\log\det G\). Integrality and the LLL inequalities then bound reduced Gram and inverse entries in polynomially many bits. Matrices of recovered maps have the same bit bound by the distortion constraint. The ramified lines can be computed directly as integer kernels of \((1+T)-uJ^{-1}(1-T)\), and the projected ideal with its \(Q\) is represented by the lattice \(\tfrac12(1+T)L\) with the restricted form. All normal forms and witness transport on these bases have polynomial bit cost along a logarithmic-depth branch.

## How late the first compatible pair can occur

Here a **child grade** is a distinct positive squared length in \(C\). For every dyadic \(m\ge4\) and dyadic \(2\le h\le m/2\), there is a rank-two parent with full residue graph where every minimizing pair uses the \(h\)-th child grade on both sides. On the same parent every integral \(S\)-linear lift of \(\phi\) has \(f\ge8(m-1)/5\), even without a square constraint. The ratio of fixed to parent minima tends to two for \(h=m/2\).

Take \(P=S^2\), coefficient Euclidean norm \(\|\cdot\|\), and \(\epsilon=m^{-2}\). Use
\[
      Q(x_1,x_2)=\|(1-\eta)x_1\|^2+\|(1+\eta)x_2\|^2+
                  \epsilon(\|x_1\|^2+\|x_2\|^2).
\]
Put \(L=\{(x,y)\in P^2:\bar y=F_h\bar x\}\) with \(q_L=Q(x)+Q(y)\), scalar \(J(x,y)=(\eta y,x)\), and \(T(x,y)=(x,-y)\). Bars denote reduction modulo two. Set \(t=1+\bar\eta,\ s=t^{m-h+1}\), and
\[
      F_h=\begin{pmatrix}s&\bar\eta^{-1}\\1&s\end{pmatrix}.
\]
Here \(S/2S=\mathbb F_2[t]/(t^m),\ s^2=0\), and \(F_h^2=\bar\eta^{-1}I\), proving scalar stability. Identify \(C\) with \(2P\) on the first coordinate. The traces are \(2x,2y\) in this chart. Multiplying \(q_L\) by \(m^2\) gives an integral Gram.

Each nonzero entry of \(x,y\) costs at least \(2+\epsilon\). The derivative \((1\pm\eta)u\) has even coefficient sum and even squared length. At parent energy below six, a pure vector is impossible since its nonzero side would belong to \(2P\). Thus exactly one entry on either side is nonzero, and its derivative has squared norm two. For \(1-\eta\), the two nonzero derivative sites bound a signed negacyclic interval of length \(1\le\ell<m\). The two choices of arc and their negatives give all four endpoint sign choices, and the derivative is injective. For \(1+\eta\), substitution \(\eta\mapsto-\eta\) gives alternating-sign intervals with the same binary residues. Each such entry costs \(2+\epsilon\ell\).

The interval residue is a rotation of \(1+\bar\eta+\cdots+\bar\eta^{\ell-1}\). Its \(t\)-valuation is \(2^{v_2(\ell)}-1\) by expanding \(((1+t)^\ell-1)/t\). A one-entry word maps to a one-entry word under \(F_h\) exactly when \(s\) annihilates its residue, equivalently \(h\mid\ell\). The other entry is a rotation of the same residue, so the lengths agree. Constant and alternating intervals of length \(h\) give an admissible pair. Hence
\[
      \mu(L)=4+2\epsilon h,\qquad
      \mu(C)=4(2+\epsilon),\qquad
      q(2x)=q(2y)=4(2+\epsilon h)\quad\text{at every minimum}.
\]
The smaller child grades are exactly \(4(2+\epsilon\ell)\) for \(1\le\ell<h\). Multiple nonzero entries or a derivative energy at least four already exceed the winning grade.

To bound the lift energy, use \(u=(1+\eta)/(1-\eta)=\sum_{j=1}^{m-1}\eta^j\in S^\times\). The quantities \(\alpha_0=|1-\eta|^2,\ \beta_0=|1+\eta|^2\) are at least \(4/m^2\) at every embedding, since the inverses of \(1\pm\eta\) are half a sum of \(m\) signed roots. Thus \((\beta_0+\epsilon)/(\alpha_0+\epsilon)\ge(4/5)\beta_0/\alpha_0\) and the reverse ratio satisfies the analogous inequality. Keeping the two off-diagonal terms in the Frobenius energy of any lift \(B\) gives
\[
        f(B)\ \ge\ \tfrac45\big(\|u B_{21}\|^2+
                                   \|u^{-1}B_{12}\|^2\big)
               \ \ge\ \tfrac85(m-1).
\]
Indeed \(B_{21}\equiv1,\ B_{12}\equiv\eta^{-1}\), and both \(u,u^{-1}\) reduce to \(1+t^{m-1}\), of binary coefficient weight \(m-1\). Multiplication by \(\eta^{-1}\) preserves that weight. The factor four on the fixed metric cancels out of \(f\).

At \(m=16,\ h=8\) the integral replay gives parent minimum \(1040\), fixed minimum \(2052\), eighth grade \(2080\), and the bound \(f(B)\ge24\). The family itself has a polynomial-time solution by the intervals above. It rules out a fixed bound on the number of grades or on the energy of a global lift for the general selection step. [Exact grade and lift-bound replay](../code/experiments/conductor_partner_depth.py)

A recovery algorithm now finds a hidden integral Gram on this whole family after dense metric perturbations and changes of basis. Enumeration in that Gram solves arbitrary residue maps in the same metric neighborhood. [Hidden metric and compatible words](INVARIANT_GRAM_RECOVERY.md#dense-perturbations-of-a-delayed-residue-match)

## Pricing one specified residue

If a child word \(a\) and fixed minimum \(c=\mu(C)\) are known, one homogeneous SVP call over \(S\) finds a cheapest partner of energy below \(2c\), or certifies none exists. Put \(d=\phi(\bar a)\ne0\) and take
\[
       M_d=\{(x,z)\in C\oplus S:\bar x=\bar z\,d\},\qquad
       q_d(x,z)=q(x)+2c\|z\|^2 .
\]
An output of energy below \(4c\) must have \(z\) a signed monomial. For \(z=0\), a nonzero \(x\) belongs to \(2C\) and costs at least \(4c\). A \(z\) of squared coefficient length at least two already costs \(4c\). Multiplying by the inverse monomial gives a cheapest representative of \(d\). Every representative below \(2c\) gives such a candidate using \(z=1\). This call costs one extra unit of ring rank at the lower field degree. Choosing a starting residue that participates in a global optimum remains open in general.
