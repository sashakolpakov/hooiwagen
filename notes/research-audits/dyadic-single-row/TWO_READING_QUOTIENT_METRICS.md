# Which metric recovers a shortest word from two readings?

Alexander Kolpakov

Two integral readings can retain the scalar divisibility of every shortest word and still change which words minimize the norm. The examples below use the ordinary coefficient cube, so both the original winners and the actual image lattice are known exactly. The final proposition gives a finite search over a natural family of image metrics. The original marking and the construction of decodable readings are described in [Half-degree readings](ORBIT_ORTHOGONALITY_AND_HALF_DEGREE_READINGS.md).

## Four lanes with a rank-two cyclotomic marking

Let \(m\ge2\) be a power of two, \(E=\mathbb Q(\omega)\) with \(\omega=\zeta_{2m}\), and \(K=E(X)\) with \(X^2=\omega\) a primitive \(4m\)-th root. On \(L=\mathcal O_K^2\) take the coefficient metric and the mark given by multiplication by \(X\). Over \(E\) this is \(\mathcal O_E^4\), with two lanes per original coordinate since \(\mathcal O_K=\mathcal O_E\oplus X\mathcal O_E\). Write \(q_0(z)=\operatorname{Tr}_{E/\mathbb Q}(z\bar z)/m\). The source cost is \(\sum_{j=1}^4q_0(x_j)\). Its \(8m\) shortest words are precisely the signed coefficient axes, with squared norm one.

Fix an integer \(B\ge4\). The first reading \(a=x_1+Bx_2+B^2x_3+B^3x_4\) distinguishes the entire closed unit ball, including zero. For an integral second reading \(b\), let \(\Psi x=(a,b)\) and \(Y=\Psi L\). For each winning image column \(c\), saturation means \(Y\cap Ec=\mathcal O_E c\). This preserves exactly the admissible scalars along the corresponding source axis. Multiplying a column by a signed power of \(\omega\) preserves this assertion and its line.

**The real quotient metric.** Take \(b=\sum_jx_j\). The columns \((1,1)\) and \((B,1)\) generate
\[
Y=\{(a,b):a-b\in(B-1)\mathcal O_E\}.
\]
Every winning column has second coordinate one, so every winning line is saturated. In the quotient metric \(q_S(y)=\min_{\Psi x=y}q_0(x)\), where the minimization uses real lifts and \(q_0(x)\) denotes the sum of the four lane costs, every winning image has cost at least \(1/4\) by Cauchy's inequality on \(b\). The actual image word \((B-1,0)\) admits the real lift \((B-1)(e_4-e_1)/(B^3-1)\) and thus costs at most \(2/(B^2+B+1)^2\). Consequently every metric between \(\lambda q_S\) and \(\Lambda q_S\) with \(\Lambda/\lambda<(B^2+B+1)^2/8\) also misses all the winners. The input nevertheless supplies a successful metric for this example. For \(q_0(a)+q_0(b)\) the only minima have \(a=b\) a signed monomial. Indeed a single nonzero lane costs at least \((B-1)^2\), and two signed monomials congruent modulo \(B-1\ge3\) must agree.

**A necessary cross term.** Taking \(b=Bx_1+(B^2+1)x_2+x_3+x_4\) gives \(Y=\mathcal O_E^2\) by the unit determinant of the first two columns. Every column has coefficient ideal \(\mathcal O_E\), hence a saturated line. Each column has rational integer entries \((s,t)\) with \(s^2+t^2\ge B^2+1\). For any positive metric given by Hermitian matrices at the places of \(E\), write \(U,V\) for the diagonal entries of their mean and put \(\rho=|\operatorname{Re}\overline H_{12}|/\sqrt{UV}\), where \(\overline H\) denotes that mean. Every source-winning column or rotation then costs at least \((1-\rho)(B^2+1)\min(U,V)\). A pure unit of the image costs \(\min(U,V)\). Success therefore requires \(\rho\ge1-1/(B^2+1)\). The explicit metric \(q_0(a)+2q_0(b-Ba)\) recovers the first column and its rotations.

**Every proper standard subfield at once.** Assume \(m\ge4\) and take
\[
b=\omega x_1+(B\omega+1)x_2+\omega x_3+\omega x_4.
\]
The first two columns again have determinant one. Each of the four columns is unimodular, including \((B,B\omega+1)\), so every winning line is saturated in \(Y=\mathcal O_E^2\). Let \(F=\mathbb Q(\omega^e)\) be any proper standard dyadic subfield, with \(e=[E:F]>1\). Give \(Y\) any positive Hermitian metric descended from \(F\), allowing arbitrary matrices at the archimedean places of \(F\). The decomposition \(\mathcal O_E^2=\bigoplus_{j=0}^{e-1}\omega^j\mathcal O_F^2\) is orthogonal since the relative trace kills the nontrivial differences of the exponents. Every winning column has nonzero components in the two distinct blocks indexed by zero and one. A signed rotation permutes these blocks. Retaining just one component produces a nonzero word of the actual image with strictly lower cost. Thus even the union over all these metrics and subfields misses every winning label. The full-field metric \(q_0(a)+2q_0(b-\omega a)\) has exactly the rotations of \((1,\omega)\) as its minima and uses only the displayed receiver. This example leaves open the choice of a full-field metric on an arbitrary receiver.

## A finite search over constant Hermitian metrics

Let \(Y\subset\mathcal O_E^2\) be a given full lattice, \(m\ge2\), and \(H\ge1\) an integer cap on \(q_0(a)+q_0(b)\) for the labels of interest. View \(E\) over \(\mathbb Q(i)\). Expand \((a,b)\) in \(1,\omega,\ldots,\omega^{m/2-1}\) with columns \(z_j\in\mathbb Z[i]^2\). Its covariance \(P_y=\sum_jz_jz_j^\dagger\) has integral real and imaginary entries. By relative trace, the cost for every constant complex Hermitian matrix \(M>0\) is \(\operatorname{tr}(M P_y)\), and the coefficient cost is \(\operatorname{tr}P_y\).

**Proposition.** One can construct a bank of rational Hermitian metrics that covers every capped label attaining the minimum of some constant positive Hermitian metric on \(Y\). Construction and output size are polynomial in the *numerical* parameters \(m,H,\lceil g\rceil\) and in the written input length, where \(g=[\mathcal O_E^2:Y]^{1/m}\). Cover means that the label is a minimizer for at least one metric in the bank.

Suppose first that \(P_y\) has rank two. Its determinant is a positive integer, hence \(\lambda_{\min}(P_y)\ge1/H\). Normalizing \(\operatorname{tr}M=1\), the Minkowski bound in real dimension \(2m\) gives
\[
\frac{\operatorname{tr} M}{H}\le\operatorname{tr}(M P_y)
=\mu(Y,M)\le 2m g\sqrt{\det M}.
\]
Here the change of the real Gram determinant under \(M\) is \((\det M)^m\). In particular \(\operatorname{cond}(M)\le K=(2m\lceil g\rceil H)^2\), so \(\lambda_{\min}(M)\ge1/(K+1)\). Throughout the region \(\lambda_{\min}>1/[2(K+1)]\), every competitor of cost at most \(H\) has covariance trace at most \(2H(K+1)\).

In the three real coordinates of trace-one matrices, enumerate the hyperplanes \(\operatorname{tr}(M A)=0\) for Gaussian-integral Hermitian differences \(A\) with each real and imaginary entry bounded by \(4H(K+1)\). Add a rational coordinate mesh of width \(1/[100(K+1)]\) on the box \([-1,1]^3\), including its boundary. Intersect every independent triple of planes. Take barycenters of all affinely independent subsets of one to four resulting vertices, retaining the trace-one matrices with \(\lambda_{\min}>1/[2(K+1)]\). The bounded arrangement face containing the exposing matrix in its relative interior has a full-dimensional simplex of vertices relative to that face. The barycenter is still in that relative interior and in the same mesh box. Thus it preserves all comparisons, including ties, among the finite covariance list and passes the eigenvalue test by the mesh diameter. A remaining competitor has cost greater than \(H\), whereas \(y\) costs at most \(H\). All computations have the asserted polynomial bound by the fixed dimension.

If \(P_y\) has rank one, its nonzero \(z_j\) lie on a common primitive Gaussian line generated by \((u,v)\) of squared norm at most \(H\). Enumerate these generators and include \(q_0(a)+q_0(b)+(H+1)q_0(va-ub)\). Off that line the penalty is at least \(H+1\). On the line every constant positive matrix orders words by their coefficient cost. This covers rank-one labels, including tied minima.

Both \(g\) and a receiver operator bound yielding \(H\) can be checked from the written matrices. When the numerical parameters are polynomial, this prices the entire search for an exposing *constant* metric. Computing the child minima and decoding the successful labels have their own costs. In rank two over \(E\), an injective receiver of full rational rank also permits direct transport of the source metric, preserving all minima in the same real dimension. In higher rank the proper-subfield example prevents a universal coverage conclusion for the constant-metric bank.
