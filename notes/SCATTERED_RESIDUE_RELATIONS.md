# Recovering a word from a common unknown residue relation

A modular hyperplane can select a native minimum even when its coefficients and agreeing roots are both unknown. The input specifies a short list of affine functions of the word and its Galois conjugates. If their evaluations at sufficiently many roots lie on the **same** modular hyperplane, an exact algorithm finds the least-energy qualifying word. At fixed list size and inverse-polylogarithmic agreement density the search is quasipolynomial under the height and energy bounds below. [Folded residue windows](FOLDED_RESIDUE_WINDOWS.md)

## Data and a finite test

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), and \(\sigma(\zeta)=\zeta^5\). Its order is \(m=n/2\) and its fixed field is \(F=\mathbb Q(i)\). Let \(p\) be a supplied split prime, \(\omega\) an order-\(2n\) element modulo \(p\), and \(P=(p,\zeta-\omega)\). Write \(q\) for squared coefficient norm. Supply an integer cap \(B\ge1\), a requested agreement count \(1\le t\le n\), and a set of distinct permitted evaluation roots. At each permitted root every form below uses ordinary evaluation in \(R/\mathfrak p_\rho\). For a predictor using native module symbols, omit any window with a component at the exceptional root unless ordinary agreement there has been separately justified.

The inputs to the selector include the integral coefficients of \(k\ge2\) affine forms of width \(1\le b\le m\),
\[
 H_i(x)=c_{i*}+\sum_{j=0}^{b-1}c_{ij}\sigma^jx.
\]
A qualifying word has \(0<q(x)\le B\), \(x\in P\), and some \(\beta\in\mathbb F_p^k\setminus\{0\}\) satisfying \(\sum_i\beta_i H_i(x)(\rho)=0\) at at least \(t\) permitted roots. Put \(\alpha=t/n\) and form the bounds
\[
 U_i=n(1+bB)\left(q(c_{i*})+\sum_jq(c_{ij})\right),\qquad
 L=\max\{s\ge0:p^{2s}\le(k^k\prod_i U_i)^n\}.
\]
Assume the coefficient rows are linearly independent over \(K\). A weaker sufficient assumption is independence over each fixed field actually tried below, checkable by rational linear algebra. These conditions concern the full coefficient rows, including the constant. A tautological zero combination would allow every word on that specialization.

The finite density test and index budget are
\[
           m(\alpha/2)^k>L,\qquad I_{\max}=(4/\alpha)^{2^{k-2}}.       \tag{1}
\]
Only dyadic indices \(I\mid m\) up to \(I_{\max}\) enter the search. Integer powers and rational comparisons suffice. Independence over \(K\) can be replaced by the stated finite list of smaller-field tests even when the number of rows exceeds \(b+1\). A failed hypothesis leaves the coverage assertion open.

## Scattered agreements give a small fixed field

Fix a qualifying \(f\), write \(v=(H_1(f),\ldots,H_k(f))\), and first suppose \(v\ne0\). At least one of the two \(\sigma\)-cycles of roots has an agreement set \(S\subset\mathbb Z/m\) of size at least \(\alpha m\). The orbit vectors \(v_j=\sigma^j v\) are all nonzero. At an embedding, Cauchy–Schwarz bounds \(|H_i(f)|^2\) by the product of squared coefficient-row and signal-column lengths. The former is at most \(n(q(c_{i*})+\sum_j q(c_{ij}))\). The mean of the latter over the embeddings is \(1+bq(f)\) by Parseval. Hence \(q(H_i(f))\le U_i\).

For any ordered pattern \((0,d_2,\ldots,d_k)\), let \(D\) be the determinant of the corresponding \(k\) orbit rows. Column Hadamard followed by arithmetic–geometric mean over embeddings gives
\[
                    |N_{K/\mathbb Q}D|^2\le(k^k\prod_i U_i)^n.
\]
Every translate of this pattern contained in \(S\) makes the same determinant vanish at a distinct prime above \(p\): at that base each of its rows annihilates the common modular column \(\beta\). If \(D\ne0\), there are at most \(L\) such translates. Each ordered independent tuple of indices in \(S\) is a translate of one of at most \(m^{k-1}\) normalized patterns. Thus there are at most \(Lm^{k-1}\) independent tuples. If every proper characteristic-zero hyperplane contained fewer than \(\alpha m/2\) of the indexed vectors from \(S\), each step extending an independent tuple would have at least \(\alpha m/2\) choices. Equation (1) contradicts this count.

Take a proper \(K\)-space \(H\) containing a fraction \(\delta\ge\alpha/2\) of the full indexed orbit. For \(A=\{j:v_j\in H\}\), the mean of \(|A\cap(A+d)|\) over \(d\) equals \(\delta^2m\). If the stabilizer of \(H\) in \(\langle\sigma\rangle\) has index \(I>2/\delta\), stabilizing shifts contribute less than half this mean. Some nonstabilizing shift therefore gives a proper intersection \(H\cap\sigma^d H\) containing at least \(\delta^2m/2\) indexed vectors. Dimension drops at each replacement, and the zero subspace meets none of this orbit. After at most \(k-2\) replacements the stabilizer index satisfies \(I\le I_{\max}\), by iterating \(\delta\mapsto\delta^2/2\).

Rotate one contained orbit point back to \(v\). The resulting proper space still has stabilizer \(\langle\sigma^I\rangle\), since the group is abelian. Its reduced row echelon basis is fixed by this subgroup. Its perpendicular therefore supplies a nonzero \(\theta\in E_I^k\), \(E_I=\operatorname{Fix}(\sigma^I)=\mathbb Q(\zeta_{4I})\), with \(\sum_i\theta_iH_i(f)=0\). When \(v=0\) this holds already at \(I=1\). The characteristic-zero relation suffices for enumeration. The proof uses neither a lift of \(\beta\) nor any prescribed consecutive run.

## Enumerating the unknown pencil

For each eligible \(I\), try each projective normalization \(\theta_i=1\). The other coefficients have \(2I(k-1)\) rational coordinates in the power basis of \(E_I\), generated inside \(K\) by \(\zeta^{n/(2I)}\). In physical coefficient coordinates the equation \(\sum_i\theta_i H_i(x)=0\) becomes \(A(\theta)x=d(\theta)\), with entries affine-linear in these parameters. For any fixed nonzero \(\theta\) its affine operator is nonzero by the independence hypothesis. A nonzero constant has no solution. Otherwise the homogeneous kernel has Gaussian dimension at most \(b-1\) by Moore independence for the consecutive powers of \(\sigma\). This kernel bound uses \(F=\operatorname{Fix}(\sigma)\) even when the fixed coefficients \(\theta_i\) belong to a larger field.

Guess the deficiency \(s\le2(b-1)\) of the specialized matrix and the omitted \(s\) rows and columns of a maximal nonsingular minor. Guess the physical digits in those \(s\) columns from \([-\lfloor\sqrt B\rfloor,\lfloor\sqrt B\rfloor]\). Cramer's rule supplies the other digits as rational functions of degree at most \(n\). At the sought specialization at least one enumerated minor is nonsingular. Ignore identically zero denominators; all other branches may retain spurious candidates.

Use the coefficient-span construction over \(\mathbb Q\). For a rational digit \(N/D\) and label \(a\) multiply the original prefix indicator by \(\prod_{a'\ne a}(N-a'D)\), with \(a'\) ranging over the digit alphabet. At each length retain a basis consisting of original indicators and their prefixes. At a valid specialization only its true prefix indicator is nonzero, so that prefix survives every compression. Final degree is \(O(n^2\sqrt B)\), and the monomial space has dimension at most \((1+O(n^2\sqrt B))^{2I(k-1)}\). Determinant expansion bounds the coefficient bit lengths of the Cramer polynomials by a polynomial in the expanded input. Multiplication through the digit indicators adds at most polynomially many such bits for polynomial native \(B\); exact row elimination uses polynomial bit cost in the resulting monomial dimension and bit lengths. No bound on the height of the unknown \(\theta\) is needed. [Algebraic chart search](ALGEBRAIC_CHART_SEARCH.md) · [Original-indicator replay](../code/experiments/chart_candidate_basis.py)

Verify each retained word in the original metric and prime lattice. To test its agreement count, enumerate at most \(k-1\) independent normals from the modular rows \((H_i(x)(\rho))_i\), including the empty set. Count all permitted rows in their span. Any qualifying \(\beta\) annihilates a span with a basis of this size, and conversely every such span has a nonzero perpendicular column. Thus the original threshold is tested exactly, including repeated and zero rows. Keeping the best accepted word prices the entire qualifying set.

For native \(B=\operatorname{poly}(n)\) the deterministic bit cost is \((n(1+\sqrt B))^{O(b+kI_{\max})}\) times a polynomial in the expanded input, using \(\min(I_{\max},m)\) in the actual enumeration. With \(p\ge2^{n/4}\), polynomial coefficient magnitudes, fixed \(k\), and inverse-polylogarithmic density, \(L=O(k\log(nkbB))\) and (1) holds for all sufficiently large degrees. The total is quasipolynomial for polylogarithmic \(b\); it is polynomial for fixed \(k,b\) and fixed positive density. Small degrees can use direct enumeration at the native cap. These bounds include finding the characteristic-zero candidates and verifying the unknown modular relation. Producing input forms with the required agreement on an unrestricted global minimum remains open.

## Equal projective values at unknown pairs of roots

There is a sharper finite test when two outputs have repeated projective values. It combines counts from different values. Let \(z=(H_1(f),H_2(f))\ne0\), take an input upper bound \(Q\ge\max_i q(H_i(f))\), and put \(h=\max\{j\ge0:p^j\le(2Q)^n\}\). Among \(t\) distinct permitted roots with nonzero reduction of \(z\), let \(m_y\) count the occurrences of \(y=[z_1(\rho):z_2(\rho)]\) in the projective line over \(\mathbb F_p\). Write \(C=\sum_y m_y^2\), including ordered pairs of a root with itself. The roots and their labels can both be unknown. Zero reductions carry no projective label.

Let \(G=\operatorname{Gal}(K/\mathbb Q)\) and \(s=|\operatorname{Stab}_G([z_1:z_2])|\) in characteristic zero. For each \(\gamma\in G\) outside this stabilizer the algebraic integer
\[
                D_\gamma=z_1\gamma(z_2)-z_2\gamma(z_1)
\]
is nonzero. Cauchy–Schwarz on the embeddings bounds the mean of \(|\tau D_\gamma|\) by \(2\sqrt{q(z_1)q(z_2)}\le2Q\). Consequently \(|N D_\gamma|\le(2Q)^n\). Each equal-label pair from a root to its \(\gamma\)-translate makes \(D_\gamma\) vanish at the prime corresponding to the first root. These primes are distinct for fixed \(\gamma\), so at most \(h\) pairs can occur. A stabilizer element accounts for at most \(t\) pairs. The action of \(G\) on the split roots is regular, giving
\[
       C\le st+(n-s)h,\qquad
       [G:\operatorname{Stab}_G([z])]=n/s
         \le \frac{n(t-h)}{C-nh}\quad(t>h,\ C>nh).                 \tag{2}
\]
The index is exactly the degree over \(\mathbb Q\) of the field of definition of this projective point. If at most \(a\) labels occur, \(C\ge t^2/a\). Thus \(t^2\ge2anh\), together with \(t>h,\ C>nh\), gives degree at most \(2na/t\).

To apply (2) before knowing \(f\), fix a required \(t\) and a collision threshold \(C_0>nh\). The stabilizer intersected with \(\langle\sigma\rangle\) has index in \(\langle\sigma\rangle\) at most \(n(t-h)/(C_0-nh)\). Enumerate the dyadic indices up to this bound as above. The pencil search recovers the qualifying words even when the projective coordinate is unknown. To verify a candidate, sort its nonzero projective bins by size and fill the largest first until \(t\) entries are used. If fewer than \(t\) entries exist, reject. This gives the maximum collision sum on any subset of size \(t\), since transferring an entry to a larger bin with unused capacity increases the sum of squares.

On the degree-32 replay the native inputs are \(p=4294981441\) and \(\omega=1806468881\). Before inspecting any recovered word, the signed search sets \(B=11\) from the shortest input LLL row, \(t=31\) and \(C_0=961\). It tries both signs of every row \(g\) in the pair \((\pm g-f,X^d f)\) for the input dictionary of steps. The prospective cap \(Q=2(q(g)+B)\) follows from \(q(\pm g-f)\le2(q(g)+q(f))\). Equation (2) gives degree at most one for all 32 rows. Thus every qualifying ratio is rational. For each step the implementation factors the univariate polynomials obtained by prescribing just the ratio of two bounded physical coordinates of \((1+vX^d)^{-1}g\). It also checks their common zeros, where both coordinates vanish. This recovers the possible rational \(v\) without scanning its height. For the signed equation it rescales each primitive native ray to the required numerator and checks the original cap and collision count.

The 129th row-and-step choice yields \((1+X^{12})f=-g\). The row has squared norm 12 and the recovered word has squared norm 11. Here \(Q=46\), \(h=6\), and all 31 nonzero reductions have equal projective values. The free rational-scalar binomial search in the replay returns the same word. A separate search in the original lattice through squared norm 10 exhausts 644,983 nodes. LLL at \(\delta=0.99\) also finds squared norm 11. This example checks acquisition and optimality on one input. It supplies no density bound on other first shells. [Executable replay](../code/experiments/scattered_residue_replay.py)

### Composing hidden multipliers

Start with a nonzero input reference \(g\) and allow products of ratios of sparse factors \(\sum_j a_j\zeta^{e_j}\), with amplitudes in a known power-basis subfield \(E_I\) of rational degree \(d\). Give a total budget of \(s\ge1\) monomial occurrences across numerators and denominators. The positions, grouping, amplitudes and every intermediate word may be unknown.

Group numerators into \(N\) and denominators into \(D\). Enumerate ordered positions, breaks and numerator/denominator choices in \((4n)^{O(s)}\) possibilities. For each choice there are at most \(ds\) rational parameters. In the power basis, the multiplication matrix of \(D\) and the vector \(Ng\) have entries of degree at most \(s\). Whenever \(D\ne0\) in \(K\), this matrix is invertible. Cramer's rule therefore expresses the endpoint \(f=Ng/D\) in rational coordinate functions of degree at most \(ns\). Construct the determinant polynomials, for instance, by exact interpolation on an integer grid of side \(ns+1\). At each grid point the products and integer determinants have polynomial bit length in \(s,n\) and the bit length of \(g\). The prefix procedure above retains every represented bounded integral endpoint.

At a native polynomial cap \(B\) the cost per reference is \((n(B+1)(s+1))^{O(1+s+ds)}\operatorname{poly}(S)\), writing \(S\) for input length. An empty verified list excludes every such path to a nonzero native word through \(B\). A nonempty list supplies verified original words and contains every represented endpoint. It can include words with no preimage in the parametrization. Minimizing over it is exact for the original lattice if the paths cover a global minimum. This charges the whole path once and needs no bound on intermediate energies or hidden scalar heights. A uniform bound on the slot budget from an input-selected reference remains missing.
