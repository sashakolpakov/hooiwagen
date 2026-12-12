# A deterministic variational search using the full written Gram matrix

Alexander Kolpakov

For an integral positive definite Gram matrix \(G\) of ordinary rank \(D\), write \(q(x)=x^tGx\) and let \(\mu\) be its nonzero integer minimum. The following operation accepts every such input, including arbitrary fixed-ring-rank marked inputs. For \(k=O(\log D)\) it optimizes over all odd polynomial amplitudes of degree at most \(k\), and returns an actual nonzero word within the resulting energy bound, in \(D^{O(\log D)}\operatorname{poly}(\beta)\) bit operations. Here \(\beta\) is the written bit length. The bound can exceed twice the minimum. The last section checks the word itself on a marked example.

## Optimizing and extracting a word

The degree-one implementation can miss any prescribed energy cutoff after a change of written basis in every marked isometry class. The proof also covers ordinary gcd normalization of the returned word. [Adverse presentations and exact replay](ALL_CLASS_RITZ_PRESENTATIONS.md)

The failure can also persist at logarithmic degree on strictly \(0.99\)-LLL-reduced inputs. The search now accepts exact per-coordinate radii. These can remove a costly track outright, while a second family keeps every radius positive and exhibits a growing extraction loss. [LLL-reduced source transfer](REDUCED_RITZ_SOURCE_TRANSFER.md) · [Rectangular search and verification](RECTANGULAR_RITZ_SEARCH.md)

The generalized eigenvalue method is Lasserre's upper hierarchy using polynomial-square densities. Restricting to odd amplitudes removes the zero word. The calculations below specialize it to a growing-dimensional integer box of binary side length and give an exact threshold and deterministic word extraction. A related extraction by box bisection appears in the fixed-dimensional lattice-point optimization algorithm of De Loera, Hemmecke, Köppe and Weismantel. [Lasserre, Theorem 4.1 and Section 4.1](https://arxiv.org/pdf/1009.0125#page=12) · [De Loera et al., proof of part (ii)](https://arxiv.org/pdf/math/0410111#page=5)

Take an incumbent of energy \(B\), for instance the cheapest written column. Set \(R=\max_i\lfloor\sqrt{B(G^{-1})_{ii}}\rfloor\) and \(m=2R+1\). Every word through \(B\) is in \([-R,R]^D\) by Cauchy–Schwarz, and \(m\ge3\). Use uniform expectation on the integer points in this cube. Take all monomials \(x^\alpha\) of odd total degree at most \(k\ge1\), with each exponent below \(m\). They are independent by successive univariate interpolation. Reduction by the degree-\(m\) monic odd polynomial vanishing on the one-dimensional grid preserves parity and never increases degree, so this spans all the trial amplitudes. Each vanishes at zero.

Define the matrices and their least generalized eigenvalue by
\[
 A_{\alpha\gamma}=\mathbb E[x^{\alpha+\gamma}],\qquad
 C_{\alpha\gamma}=\mathbb E[q(x)x^{\alpha+\gamma}],\qquad
 \lambda_k=\min_{c\ne0}c^tCc/(c^tAc).
\]
Each entry of \(A\) is a product of one-variable power sums. For \(C\), use the \(D^2\) terms of the written Gram and the same products. Power sums through degree \(2k+2\) over any binary-specified integer interval follow by telescoping \((x+1)^{j+1}-x^{j+1}\) successively in \(j\). The matrix size is at most \(\binom{D+k}{k}\). After multiplication by \(m^D\), entries are integers of bit size \(O((D+2k+2)\log m+\log(2D^2\max|G_{ij}|))\). Determinant bit bounds give \(\log m=\operatorname{poly}(\beta)\).

Binary search for the least integer \(U\) such that \(C-UA\) fails positive definiteness, up to \(D^2R^2\max|G_{ij}|\). Since \(A\) is positive definite, \(U=\lceil\lambda_k\rceil\). If there is a negative direction, exact rational symmetric elimination gives a rational polynomial \(p\) with \(\mathbb E[(q-U)p^2]<0\). Otherwise take a nonzero rational kernel vector. These operations have polynomial bit cost in the expanded matrices.

Fix the coordinates successively. For each candidate next coordinate \(j\), the conditional numerator \(\mathbb E[qp^2\mid j,\mathrm{prefix}]\) and denominator \(\mathbb E[p^2\mid j,\mathrm{prefix}]\) are rational polynomials in \(j\). Minimize their ratio \(N(j)/V(j)\) over the integers in \([-R,R]\) with \(V(j)>0\). Test the endpoints and the integer neighbors on both sides of every real root of \(V\) or of the derivative numerator \(N'V-NV'\). For an integral event, test the root itself and both adjacent integers, retaining only eligible values. Between events the ratio is monotone. For identically zero derivative, choose any integer with positive mass by interval splitting. Rational root isolation and comparisons with integers cost polynomial in the coefficient bits and \(k\). Each conditional computation can use the original polynomial coefficients and the fixed prefix directly to retain the stated bit bound. A simpler extraction bisects the interval and keeps a positive-mass half with nonpositive conditional sum of \((q-U)p^2\), keeping it strictly negative whenever it was negative before.

Conditional ratio minimization keeps a positive mass and a ratio no larger than the preceding one, its weighted mean. The final word is nonzero with integral energy at most \(\lfloor\lambda_k\rfloor\), also for the bisection rule. Divide by the ordinary coordinate gcd and retain the better of the resulting word and the incumbent. The arithmetic uses the binary length of the side of the cube.

One may also use an exact minimizing amplitude. Isolate the least root of \(\det(C-zA)\) and solve its kernel over the corresponding real algebraic number field. Its degree is at most the matrix size. Rational coefficients in an integral power basis for field arithmetic are unnecessary: the defining irreducible rational polynomial and an isolating interval specify the element. For conditional ratio minimization, take field norms of the nonzero derivative numerator and denominator as polynomials before isolating event points. Including extra conjugate events is harmless. Their degrees and bit sizes, and the field arithmetic for exact ratio comparisons, are polynomial in the expanded input matrices and \(k\).

## A limit for the energy bound on every input

On \((\mathbb Z/m)^D\), allow \(a_D=\exp(o(D))\) invertible modular coordinate changes with translations, chosen after reading the input. For each change allow **every** function of at most \(j\) coordinates, and take the full complex linear span. Its Fourier support has size at most
\[
 s=a_D\sum_{i=0}^j\binom Di(m-1)^i .
\]
Indeed an individual native function is constant in omitted coordinates, an invertible change permutes dual labels, and translation changes their phases. Every normalized amplitude in this entire span has point probability at most \(s/m^D\) by Cauchy–Schwarz. Ordinary degree-\(j\) polynomials belong to the native span. This larger-span statement does not require an algorithm for optimizing over the combined coordinate changes.

For \(T=17/8\), the number of lattice points of energy at most \(T\mu\), including zero, is at most \(\pi D(2\sqrt T)^D\). Lift their Euclidean Gram realizations vertically to the sphere of radius \(\sqrt{T\mu}\) in dimension \(D+1\). The chord distances are at least \(\sqrt\mu\). The disjoint open caps of angular radius \(\theta=\arcsin(1/(2\sqrt T))\) have relative area at least \((\sin\theta)^D/(\pi D)\), by integrating \(\sin^{D-1}(t)\cos(t)\) over \([0,\theta]\) and bounding the normalization integral by \(\pi\).

For \(j\le D/1000\), the squared-amplitude probability through \(T\mu\) is therefore \(\exp(-\Omega(D))\) on **every** Gram, uniformly for all odd \(m\ge3\). With \(\delta=1/1000\) and binary entropy \(H\) in natural logarithms, the bound is \(\pi D a_D\) times the \(D\)th power of
\[
 2\sqrt{17/8}\,e^{H(\delta)}(m-1)^\delta/m
 \ \le\ 2\sqrt{17/8}\,e^{H(\delta)}2^\delta/3 <0.99 .
\]
Consequently the polynomial trial spaces have \(\lambda_k\ge(17/8)(1-e^{-\Omega(D)})\mu>2\mu\) for sufficiently large \(D\) and \(k=O(\log D)\). This concerns the variational guarantee and squared-amplitude sampling. A deterministic word extraction can beat the expectation.

## An exact failure of conditional ratio minimization

Take two free \(R_n=\mathbb Z[X]/(X^n+1)\) tracks with invariant integral energy
\[
 q(x,y)=\sum_{i=1}^n[x_i^2+y_i^2+(a-1)(x_i-y_i)^2],\qquad a=64 .
\]
Every unequal integer pair costs at least \(a\). The minimum is two and its only words are signed placements of \((1,1)\). The written incumbent has energy \(a\), giving \(R=\lfloor a/\sqrt{2a-1}\rfloor=5\).

At degree one a Ritz-optimal amplitude is \(p=x_1+y_1\). Indeed, with \(s=\mathbb EX^2,\ t=\mathbb EX^4\), the matrices are \(A=sI\) and \(C/s=s\operatorname{tr}(G)I+2sG+(t/s-3s)\operatorname{diag}(G)\), where the last diagonal is viewed as a matrix. The diagonal is constant and a least eigenvector of \(G\) is the equal pair on the first site. Use that tie choice and process \(x_1\) first. Apart from the fixed mean energy of the untouched sites, the conditional ratio at \(x_1^2=z\) is
\[
 az+(a-4(a-1))s+
 \frac{a(t-s^2)+4(a-1)s^2}{z+s}.
\]
This follows by expanding \(p^2q\) and averaging over \(y_1\). Here \(s=10,\ t=178\), and the numerator in the fraction is \(30192\). The ratio strictly decreases for \(0\le z\le4\) since \(64(10+4)^2<30192\). Hence every minimizing first choice has \(|x_1|\ge2\). No original minimum extends that prefix. The completed word in the degree-two replay is a triple of a minimum, so ordinary gcd normalization repairs it. Replacing the first pair's written basis by the columns \((2,1),(1,0)\) gives its Gram block \(\left(\begin{smallmatrix}68&65\\65&64\end{smallmatrix}\right)\), leaving the other sites unchanged and transporting the mark. Now the unique degree-one minimizing amplitude up to scalar is \(x_1-dy_1\), where \(125d^2-3d-125=0,\ d>0\). The block pencil has off-diagonal \(1300\) and diagonals \(7.8(68),7.8(64)\) after the common scalar shift. Its least eigenvalue is below the least eigenvalue \(7.8(64)-1260\) of each remaining block by testing \((1,-1)\). The replay gives the same gcd repair here.

### A missed minimum after gcd normalization

Use four free tracks in the native power basis, arranged into two orthogonal pairs. On the first pair use the site cost \(h(x^2+y^2)+(a-h)(x-y)^2\), and on the second use \(z^2+w^2+(b-1)(z-w)^2\), with \(h\ge2,\ b=4h,\ a=8h\). The respective nonzero minima are \(2h\) and 2. The best written column costs \(b\). For every dyadic \(n\ge2\), **all** degree-one minimizing amplitudes depend only on the first pair of tracks. Indeed their linear variational matrix, after removal of the common scalar shift, has least per-site eigenvalues
\[
 (t/s-3s)a+2sh,\qquad (t/s-3s)b+2s .
\]
On the signed integer grid \(t/s-3s=-(6s+1)/5\). The first eigenvalue is strictly smaller since \(a-b=4h\). The first pair's equal directions span its least eigenspace.

In any order of coordinate fixing, every coordinate of the second pair is set to zero by conditional ratio minimization. Its amplitude weight is independent of that entire pair. If earlier coordinates from it are zero, the contribution to the conditional mean at the next choice \(j\) is a constant plus \(b j^2\), since unfixed neighbors have uniform mean zero. Thus induction gives a nonzero final word entirely in the first pair. Gcd normalization, rotations, or even exact optimization in its entire ring-linear span keep every surviving word at energy at least \(2h\). Keeping the written incumbent also costs at least \(2h\). The resulting approximation ratio is at least \(h\), arbitrarily large even at fixed degree. A two-column sum in the second pair attains the true minimum directly. This is a failure of the exact linear-amplitude greedy rule with arbitrary eigenspace ties and coordinate order in the indicated basis. Adaptive rebasing and higher-degree deterministic extraction are distinct operations.

When \(15\mid h\), the rational threshold implementation also fails here for every kernel witness and extraction order. Its least Ritz value is \(s h(24n+2)-(8h/5)(6s+1)\), an integer because \(3s\) is an integer. Thus \(C-UA\) has no negative directions; all witnesses are exact least amplitudes. Every point with positive \(p^2\) has a nonzero projection on the first pair. Bisection, conditional ratios, or sampling from this law all give energy at least \(2h\), including after gcd normalization and selection of the incumbent. This also holds for every nonzero integral source word in the single returned field line. Optimizing jointly over independently returned lines is a different operation.

The [generic implementation](../../../code/research-audits/dyadic-single-row/polynomial_ritz_word.py) builds the moment matrices from an arbitrary written integral Gram, computes the exact Ritz floor and ceiling, and extracts by binary conditional splitting before gcd normalization. The [finite check](../../../code/research-audits/dyadic-single-row/check_physical_ritz_search.py) verifies both presentations of the first calculation in ordinary dimension four, and checks the four-track example separately. The [unary analysis](UNARY_RITZ_EXTRACTION.md) gives a loss of the exact degree-one greedy rule even on a single free ring generator. A [free-sector Fourier calculation](FREE_SECTOR_SPECTRAL_BIT.md) exhibits a different observable using a high frequency written in binary. The [twisted-trace calculation](TWISTED_SHELL_AND_QUADRATIC_WALKS.md) prices a physical cutoff inside a product of operations.
