# Acquiring several unknown additive steps for one physical histogram

Let \(C:\mathbb F_p\to\mathbb Z\) be a physical count histogram, possibly signed. Write \(\tau_h C(x)=C(x-h)\) and \(\Delta_h=1-\tau_h\). Suppose that, for some \(r\) nonzero steps supplied by neither child nor target,

\[
            B=\Delta_{h_1}\cdots\Delta_{h_r} C
            \quad\hbox{has at most }K\hbox{ occupied sites.}
\]

Repeated steps are allowed. Under the numerical conditions below, the algorithm acquires a verified tuple with at most \(2^r K\) final sites. The tuples tried at different children and grades may be unrelated. For fixed \(r\), acquisition costs polynomially many field and bit operations in \(K,\log p\) and the cost of the input histogram queries. It works even when the equations on the unknown steps have a positive-dimensional set of solutions. Acquiring the physical word or a state on compatible pairs then uses the separately charged child-join and readout algorithms. [Exact joins, histogram queries and verification](MIXED_JUMP_PIVOT_STATE.md)

Assume \(K,r\ge1\), a known bound \(A\ge\|C\|_\infty\), and access to modular moments of the histogram, its augmentation, an absolute mass bound and the Fourier identity tests in the linked note. One sufficient set of inequalities is

\[
\begin{split}
L&=2^{r+1}(K+1),\\
p&>\max\{L+K+1,\ (2r+2)^r,\ K+r+1,\
                    (r-1)(2^{r+1}A+1)+K,\ 2^{r+1}A\}.
\end{split}
\]

The first bounds permit finite-field interpolation and separation of subsets. For moduli small in \(K,r\), direct enumeration can also be charged. The bounds involving \(A\) control lifting and exclude a nonconstant background polynomial. At the native orthant join the physical counts and coordinate-marked counts through the first shell have polynomial pointwise bounds. The theorem makes no step-sparsity assertion about those inputs. [Native bounds at the pivot](MIXED_JUMP_PIVOT_STATE.md)

## A polynomial-size system for all possible steps

At a recursive call \(j\) steps have been fixed. Put \(k=r-j\) and let \(c\) be the resulting signed intermediate histogram. Then \(\|c\|_\infty\le2^j A\). First try filling all remaining \(k\) slots with step one, allowing \(2^kK\) sites, and verify the actual integer result by the global identity test. At \(k=0\) this just tests the constructed tuple. A successful test finishes the search.

For \(k>0\) introduce independent indeterminates \(Y_1,\ldots,Y_k\). The moment
\[
 M_d(Y)=\sum_{S\subseteq[k]}(-1)^{|S|}
             \sum_{x\in\mathbb F_p} c(x)
                      \Big(x+\sum_{i\in S}Y_i\Big)^d
\]
is computed by the binomial theorem up to \(d=L+K\). Form the rectangular matrix \(H_{a,b}=M_{a+b}\) with \(0\le a\le L\), \(0\le b\le K\). At any true tuple its rank is at most \(K\) by the Vandermonde factorization of the moments of the sparse difference.

Represent column \(b\) by \(P_b(W)=\sum_{a=0}^L H_{a,b}W^a\). The defining equations for the rank locus \(V\) are the coefficients in \(W\) of \(\det(P_b^{(i)}(W))_{0\le i,b\le K}\). Over every extension field, linearly independent polynomials of degree \(<p\) can be reduced by scalar column operations to distinct leading degrees. The leading coefficient of their Wronskian is a nonzero product of leading coefficients times the Vandermonde of those degrees. Thus these equations give exactly the rank locus. There are \(O((K+1)(L+1))\) equations of degree at most \(D=(K+1)(L+K)\) in the step coordinates. All explicit coefficient tables, including a determinant evaluated by polynomial matrix arithmetic or interpolation, cost \(D^{O(k+1)}\) field operations. If interpolation requires a larger field, use a finite extension and descend the resulting coefficients.

## What a component with no constant coordinate implies

Take any irreducible component of \(V\) over \(\overline{\mathbb F}_p\) with all coordinate functions nonconstant, and work over an algebraic closure of its function field. The rank bound gives a nonzero recurrence polynomial \(Q\) of actual degree \(a\le K\), normalised to be monic at degree \(a\). A degree-zero relation makes the entire moment segment \(M_0,\ldots,M_L\) zero. Otherwise the values \(M_0,\ldots,M_{a-1}\) define a functional on the univariate quotient by \(Q\). The recurrence for rows \(0,\ldots,L\) gives agreement with the measured moments through at least degree \(L\), including when \(a<K\). Factoring \(Q\) in the proof and applying the Chinese remainder theorem represents this functional \(U\) by point evaluations and Hasse derivatives of total multiplicity at most \(K\). The algorithm uses neither the function field computation nor the generic roots.

Suppose the intermediate histogram \(c\) has a true remaining tuple \(\mathbf h\) with \(B=\prod_i\Delta_{h_i}c\) supported on at most \(K\) sites. Commutativity of translations gives
\[
          \prod_i\Delta_{h_i}U=\prod_i\Delta_{Y_i}B .
\]
Indeed the two sides have equal moments through \(L\), since translation preserves polynomial degree. Their difference has total jet multiplicity at most \(2^{k+1}K\), and the first that many moments determine it by interpolation of Taylor coefficients at distinct sites. Thus this is an identity of functionals.

The classes \(y_i=Y_i+\mathbb F_p\) in the additive quotient are all nonzero. At least one subset sum of the \(y_i\) occurs only once. To see this, choose an \(\mathbb F_p\)-linear functional on their finite-dimensional span whose value on every \(y_i\) is nonzero. The union of the \(k\) excluded hyperplanes is proper. Partition the canonical residues into at most \(2k+2\) consecutive boxes of width at most \(\lceil p/(2k+2)\rceil\). Place the \(p\) scalar multiples of the vector of these readings into the product boxes. Two multiples share a box, so some nonzero multiplier gives nonzero signed lifts \(t_i\) with \(\sum_i|t_i|<p\). The subset of positive lifts uniquely maximizes the integer sum and the total range of sums is less than \(p\). Its sum remains unique modulo \(p\), and hence in the original additive quotient. This is only an existence argument inside the proof.

Restrict the functional identity to that singleton coset, translate back to \(\mathbb F_p\) and absorb its sign. The restriction \(U_0\) then satisfies \(\prod_i\Delta_{h_i}U_0=B\). Translation preserves each Hasse derivative order separately. For weights on the additive \(p\)-cycle, the kernel of the difference product consists exactly of polynomial sequences of degree \(<k\). Indeed in the cyclic group algebra in characteristic \(p\), each \(1-\tau_{h_i}\) for \(h_i\ne0\) is \(1-\tau_1\) times a unit. The kernel of \((1-\tau_1)^k\) is the \(k\)-dimensional span of the binomial polynomials of degrees \(0,\ldots,k-1\). This holds over the function field as well. A nonzero sequence in that kernel has at least \(p-k+1\) occupied points. Positive-order derivative components of \(U_0\) lie in this kernel and have at most \(K\) sites, so they vanish.

Consequently \(c\bmod p\) is a polynomial of degree \(<k\) plus at most \(K\) exceptional values. A nonconstant polynomial of this degree can take the at most \(2^{j+1}A+1\) possible nonexceptional integer readings on at most \((k-1)(2^{j+1}A+1)\) sites. The bound on \(p\) rules this out. The background polynomial is constant. Reduction modulo \(p\) is injective on the possible signed integer values of \(c\), so its integer histogram is constant outside those same exceptional sites. Applying \(k\) copies of \(\Delta_1\) gives at most \(2^kK\) sites, which the default test at this call would already have recovered. This deduction requires a true tuple at the current call. The default test itself is applicable to every call.

## Acquiring the pinned coordinates without decomposing the variety

If the default test failed on a true branch, every geometric component of \(V\) pins some coordinate. In particular a component containing the true tuple pins one coordinate at an actual nonzero element of \(\mathbb F_p\). For each \(i\) the following univariate exceptional polynomial captures all such pins. The variety can have other components of any dimension.

Let \(t=Y_i\) and take the listed rank equations as the ideal generators in the other \(k-1\) variables over \(\mathbb F_p(t)\). Compute a Gröbner basis monic in those variables, with expressions giving its elements in the original ideal. Let \(E_i(t)\ne0\) clear all denominators in these expressions and in the basis. Over the localized base \(R=\mathbb F_p[t,1/E_i]\) the basis is still monic and generates the input ideal. In detail, division of the original generators by the monic basis has zero remainder over the fraction field, hence over \(R\). The expressions give the converse inclusion. Division of S-polynomials works over \(R\) for the same reason. Standard monomials therefore form a free \(R\)-basis of the quotient, also when there are infinitely many standard monomials. If the generic ideal is the unit ideal, include a representation of one.

Freeness persists on extending the coefficient constants to \(\overline{\mathbb F}_p\). If a component with \(t=c_0\) survived the localization, its associated minimal prime would contain \(t-c_0\), making this element a zero divisor. Multiplication by \(t-c_0\) is injective on the free module whenever \(E_i(c_0)\ne0\). Hence every pinned coordinate satisfies \(E_i(c_0)=0\). Factor \(E_i\) over \(\mathbb F_p\), try all of its nonzero field roots, take the corresponding actual integer difference of the current histogram and recurse with \(k-1\) steps. Trying every coordinate retains a true branch whenever one exists. An unverified candidate tuple is discarded. This procedure needs only finite-field univariate factorization.

## Bounding the denominator and search costs

For clarity, \(E_i\) can be computed with bounded Macaulay matrices. Use a degree-compatible term order in the \(m=k-1\) remaining variables. There is a bound \(G=(2+D)^{2^{O(m+1)}}\) on the degree of the reduced basis over the field \(\mathbb F_p(t)\). For any ideal element of degree at most \(G\), the field version of Hermann's ideal membership theorem bounds the multiplier degrees in a representation using the input generators by \((2\max(D,G))^{2^{O(m+1)}}\). Together these are still \(B=(2+D)^{2^{O(m+1)}}\) after increasing the absolute constant. This second bound accounts for representations, including cancellations of high-degree terms in inhomogeneous systems. [Gröbner degree bounds](https://portal.fis.tum.de/de/publications/degree-bounds-for-gr%C3%B6bner-bases-of-low-dimensional-polynomial-ide/) · [Field ideal membership bound in the introduction](https://www.mat.univie.ac.at/~maschenbrenner/pdf/ideal2.pdf)

Form the matrix of monomial multiples of every generator with multiplier degree at most \(B\), retaining output columns through \(B+D\). Order columns by descending graded term order. Row-reduction over \(\mathbb F_p(t)\) gives both row expressions and pivots. The rows with no entries above degree \(G\) span exactly the ideal elements of degree at most \(G\). Their leading monomials include those of the reduced basis, so these rows themselves comprise a monic Gröbner basis, with possibly redundant elements. Each selected row and its representation can be obtained by taking independent original rows and inverting their square restriction to independent pivot columns. Pivot numerators and the coefficients in these expressions are ratios of minors of the original matrix, whose entries have \(t\)-degree at most \(D\). The matrix dimensions and the degrees of these minors are at most \((2+D)^{2^{O(k)}}\). Clearing their denominators keeps the same bound. This construction controls the bit cost in the parameter instead of assuming unit-cost arithmetic in its rational function field. For \(m=0\) the field ideal and a representation are obtained directly.

There are at most \(k(2+D)^{2^{O(k)}}\) descendants per call. Multiplying the actual bounds down the \(r\) levels gives \((2+D)^{2^{O(r)}}\) total algebraic operations with this conservative estimate. Finite-field arithmetic and randomized univariate factorization add polynomial dependence on \(\log p\) and the selected failure budget. The moment order for sparse verification of the default tuple can be as large as \(2^{r+1}K\). A known shift acts on a queried Fourier value by multiplication by \(1-\exp(2\pi i jh/p)\), so testing an intermediate histogram does not require enumerating its support. Charge the precision and independent repetitions for every proposed integer identity as in the linked verifier. This establishes a fixed-\(r\) acquisition bound and also a quasipolynomial algebraic bound for \(r=O(\log\log n)\) and quasipolynomial \(K\). Any subsequent growing-dimensional lattice sums for using the learned tuple need their own complexity bound.
