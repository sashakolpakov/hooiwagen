# Learning a bilinear certificate for two key weights

Two physical children are joined by equality of their integer keys. Give the left child rational features \(a(r)\in\mathbb Q^d\) and the right child features \(b(r)\in\mathbb Q^e\). Both feature banks contain the constant one. Suppose the two marginal second-moment matrices \(G_L,G_R\) are available after physical pins. Each child's feature bank and transfer can be different.

Learn a cross matrix \(K\) along with the quadratic weight matrices, using
\[
     \begin{pmatrix}M&K\\K^{\mathsf T}&N\end{pmatrix}\succeq0,\qquad
                         a(r)^{\mathsf T}K b(r)\ge1
                  \quad\text{on a known superset of the common keys}.
\]
The block inequality makes the weights \(a(r)^{\mathsf T}M a(r)\) and \(b(r)^{\mathsf T}N b(r)\) nonnegative. Its two-dimensional compression at an actual common key makes their product at least one. Thus the pair weights preserve the exact prefix pruning and one-sided sampling bounds for shared features. [Quadratic weights](QUADRATIC_KEY_TILTS.md)

Minimize \(U=(\operatorname{Tr}(M G_L)+\operatorname{Tr}(N G_R))/2\). For a fixed \(K\), the infimum is
\[
                       \|G_L^{1/2}K G_R^{1/2}\|_* .
\]
For positive definite moment matrices, conjugate the block by the two square roots and write \(D=G_L^{1/2}K G_R^{1/2}\). Compress the conjugated block to each pair of left and right singular vectors of \(D\). Each pair contributes at least twice the corresponding singular value to the diagonal traces. Equality is attained by choosing the conjugated diagonal blocks \((DD^{\mathsf T})^{1/2}\) and \((D^{\mathsf T}D)^{1/2}\). Their joint block with \(D\) is positive semidefinite by the singular-value decomposition. Singular moment matrices follow by adding a positive ridge and taking a limit. The variable-\(K\) program learns which cross similarities can be suppressed while certifying the diagonal condition at genuine pairs.

## Exact separation without a key list

Suppose the known superset is an interval of integer keys and both feature banks are univariate rational polynomials of bounded written degree in that key. At a candidate rational \(K\), form \(f(r)=a(r)^{\mathsf T}K b(r)-1\). Locate the derivative's real roots in isolating intervals of length less than one. Check the integer endpoints and the finitely many integers within one unit of each isolating interval, restricted to the domain. Between successive root neighborhoods \(f\) is monotone, so the minimum at an integer is among the tested values. In a constant case check an endpoint. A negative value is an exact linear separating inequality on \(K\). This runs in polynomial bit time in the degrees, coefficient heights and the logarithm of the interval endpoints. A written union of intervals or arithmetic progressions works by applying the same test separately, substituting the progression variable. Piecewise features use the common refinement of the two written sets of pieces. [Real-root separation](https://arxiv.org/abs/1308.4088)

## A bounded rational optimization

Add \(\delta I\) to each moment matrix for rational \(\delta>0\), and use a written spectral bound \(\|K\|_{\rm op}\le B_0\) with rational \(B_0>2\). This bound is a block positivity constraint with off-diagonal block \(K\) and diagonal blocks \(B_0 I\). Let \(V\) bound \(\|a(r)\|_1\|b(r)\|_1\) on the written key domain, obtained from the input coefficients and the absolute endpoint bound. Its logarithm is polynomial in the written bits and degrees.

The center \(K_{00}=2\), all other cross entries zero, \(M=3I_d\), \(N=3I_e\) has key and first block slack at least one. Its spectral-bound slack is \(B_0-2\). Let \(U_0\) exceed the center's ridged objective by one. Restrict the ridged objective to at most \(U_0\). A Frobenius ball about the center of radius
\[
                \frac{\min(1,B_0-2)}{16(1+V+U_0)}
\]
lies in all four constraints. This follows from the norm bound \(V\) for each key inequality, the block norm bounds and the trace bound on the ridged objective gradient. The ridge gives \(\operatorname{Tr}M+\operatorname{Tr}N\le2U_0/\delta\). Block positivity gives \(|K_{ij}|\le\sqrt{M_{ii}N_{jj}}\), so the enclosing radius is polynomial in \(d,e,U_0/\delta\). Both radii have controlled logarithms. Exact rational elimination separates the PSD blocks, and the derivative test separates the key constraints. Rational weak optimization with those radii has polynomial bit cost in the written data and the logarithm of the requested inverse accuracy.

For an explicit repair, if an output point is within distance \(\eta\) of the feasible body, mix it towards the strict center with a coefficient at least \(\eta/(r_0+\eta)\), where \(r_0\) is the interior radius. Express the mixture using the nearby feasible point and a point inside the center ball. This proves exact feasibility. The objective perturbation is controlled by the enclosing radius and the objective norm. Request sufficient accuracy before mixing and check every final rational constraint exactly.

For \(\|K\|_{\rm op}\le B_0\), adding ridges changes the nuclear objective of the fixed-\(K\) subproblem by at most
\[
 B_0\left(\sqrt{d\delta}\sqrt{\operatorname{Tr}(G_R)+e\delta}
             +\sqrt{e\delta}\sqrt{\operatorname{Tr}(G_L)}\right).
\]
This follows by expanding the difference of the products of square roots and bounding each resulting nuclear norm by the product of two Frobenius norms. Pick a positive dyadic \(\delta\le1\) making the displayed bound smaller than the optimization tolerance. The necessary number of dyadic bits is polynomial in the other written logarithmic bounds. This supplies a certified feasible rational upper bound close to the best unregularized objective **over the written spectral cap**. It also supplies valid weights even if the measured objective is too high to help the native search.

## Why the cross variable can matter

Take integer keys of the form \(r=5z+c\) with \(z\in\{1,\ldots,L\}\). The left regular records use \(c=-1,1\), and the right regular records use \(c=-2,2\). Include the single key zero on each side. Write \(x\) for the centered residue of \(r\) modulo five, and give both sides the monomial features \(1,x,\ldots,x^4\). Their full key sets are diffuse as \(L\) grows. The choice \(K=I\) has objective at least \(31L\). The cross evaluation at \(x=1\) and \(x=2\) is 31, and there are \(L\) records at each of these values on their respective sides.

Let \(\ell_c\) be the five degree-four Lagrange polynomials for \(c=-2,-1,0,1,2\). In the original monomial basis choose \(K\) to represent the cross evaluation \(\sum_c\ell_c(x)\ell_c(y)\). Its diagonal is exactly one on every possible \(x\). All left-to-right cross evaluations vanish except between the two key-zero records. This is an objective of infimum one. For explicit rational weights, change to the Lagrange basis, give the left-exclusive classes weight \(1/(2L)\), the right-exclusive classes weight \(2L\), and the common class weight one. Use the inverse weights on the right and conjugate back to the monomial basis. Both actual partition sums equal two. A spectral cap larger than the norm of this fixed \(K\) retains the certificate. The exact replay computes these matrices and checks the block inequality by the Schur complement at \(L=2^{50}\). It verifies the resulting certificate for two prescribed feature banks. The native coverage question remains open. [Exact comparison](../code/experiments/bilinear_key_weight_certificate.py)
