# Exact signed-site search under a positive spectral band on the dyadic grid

Alexander Kolpakov

Let \(R_n=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\). Consider a shift-invariant positive quadratic form on \(R_n\) specified by its rational coefficient Gram matrix. Suppose its spectral weight, on the actual roots of \(X^n+1\), is a Laurent polynomial of degree \(h\) in named phases \(X^{c_i}\) that satisfy the additive condition below. Every word on distinct named sites with coefficients \(\pm1\) and energy at most the one-site energy has fewer than \(2048(h+1)\) sites. All potentially first-bearing words of this type can be found deterministically in polynomial time in the written degree. Positivity is needed only on the actual finite grid.

## Hypotheses and conclusion

Write \(\zeta=\exp(\pi i/n)\), and let \(c_1,\dots,c_s\in\mathbb Z/n\) be distinct, with fixed representatives in \([0,n)\). Say these sites are \(B_t\) if their multisets of exactly \(t\) indices have distinct sums modulo \(n\). This implies \(B_j\) for every \(1\le j\le t\) by padding with a common index.

Let \(H\) be a Laurent polynomial in \(s\) circle variables. Its support satisfies
\[
       \|\alpha\|_1\le h,\qquad \sum_i\alpha_i=0 .
\]
The second condition makes \(H\) invariant under a common phase rotation. Suppose that at \(z_i=\zeta^{(2a+1)c_i}\), \(0\le a<n\), its values are real and nonnegative, with positive mean \(\lambda\). In the lattice application the values are positive, conjugation symmetric, and
\[
 q(w)=\frac1n\sum_{a=0}^{n-1}
 H\big((\zeta^{(2a+1)c_i})_i\big)\,|w(\zeta^{2a+1})|^2 .
\]
Thus \(\lambda=q(1)\) is the energy of every signed coordinate axis.

**Theorem.** Set \(T=2^{18}(h+1)\) and assume \(B_t\) for \(t=T+h\). For every \(U\subseteq[s]\) of size \(k\ge2048(h+1)\) and any unit complex phases \(\epsilon_i\),
\[
   \frac{q(\sum_{i\in U}\epsilon_iX^{c_i})}{\lambda}
       \ \ge\ \frac{3k}{4096(h+1)}\ >1 .                            \tag{1}
\]
For complex coefficients use the displayed spectral expression. Ordinary lattice words use real signs. Consequently the full minimum and all ties **within the signed-site family**
\(\{\,\sum_i b_iX^{c_i}:b_i\in\{-1,0,1\},\ b\ne0\,\}\) are computable in polynomial bit time under a verified chart. If the original lattice has a shortest vector in this family, the returned word is also an original shortest vector. Words elsewhere in the lattice may cost less. The absolute constants are chosen to keep the estimates below explicit.

## Matching finite and independent phases

Let \(\mathbb E_{\rm g}\) select a grid point uniformly and then multiply all its \(s\) phases by a common independent uniform circle phase. Let \(\mathbb E_{\rm H}\) denote independent Haar circle phases. The extra common phase leaves the given weight, the one-site cost and every energy in (1) unchanged.

The two expectations agree on each Laurent monomial having at most \(t\) positive factors and at most \(t\) negative factors, with repetition. Unequal counts give zero by common rotation. For equal counts the grid expectation before this rotation is zero unless the two sums of residues agree modulo \(n\). The \(B_t\) condition then forces the same multisets. The exponent difference is literally zero, so no negacyclic sign remains. Haar integration gives the same answer. In particular the second and fourth absolute moments of \(H\) match. Divide the weight by \(\lambda\) in the proof, so \(\mathbb E_{\rm g}H=1\).

We need a dimension-free norm estimate. On one circle the Poisson operator with parameter \(r=1/8\) has Fourier multiplier \(r^{|j|}\) and norm at most one from \(L^2\) to \(L^4\). To check this directly, write its output as \(a+g\), where \(a\) is the constant input coefficient, \(g\) has mean zero, and \(b\) is the input \(L^2\) norm of the nonconstant coefficients. Cauchy–Schwarz gives \(\|g\|_\infty\le\delta b\) for \(\delta=\sqrt{2r^2/(1-r^2)}<1/4\). Expansion of the fourth power and \(2|a|b\le |a|^2+b^2\) give
\[
 \mathbb E|a+g|^4\le |a|^4+
       (6\delta^2+2\delta^3)|a|^2b^2+(2\delta^3+\delta^4)b^4
       \le (|a|^2+b^2)^2 .
\]
The contraction tensorizes by Minkowski's inequality. When applying successive one-coordinate operators, \(L^4_x(L^2_y)\) is bounded by \(L^2_y(L^4_x)\). Inverting their multipliers on the support of \(H\) yields \(\|H\|_{4,{\rm H}}\le8^h\|H\|_{2,{\rm H}}\). The matched moments transfer this inequality to the grid. There \(H\ge0\), so interpolation with its known \(L^1\) norm gives
\[
 \|H\|_{2,{\rm H}}=\|H\|_{2,{\rm g}}
 \le \|H\|_{1,{\rm g}}^{1/3}\|H\|_{4,{\rm g}}^{2/3}
 \le 8^{2h/3}\|H\|_{2,{\rm g}}^{2/3},
 \qquad \|H\|_{2,{\rm H}}\le64^h.                                   \tag{2}
\]
The polynomial may take negative values between finite grid points.

## A characteristic-function test at the physical cap

Write \(S(z)=\sum_{i\in U}\epsilon_i z_i\) and choose \(\theta^2=2048(h+1)/k\le1\). The Haar function \(V(z)=\exp(i\theta\operatorname{Re}S(z))\) is the product of \(k\) one-coordinate functions of modulus one. Each one's squared Fourier coefficients form a probability distribution. Its mass at a nonzero Fourier index equals
\[
        p=1-\left|\mathbb E_{|z|=1}\exp(i\theta\operatorname{Re}z)\right|^2
           \ge\theta^2/8 .
\]
Indeed the real expectation of the cosine lies in \([1-\theta^2/4,\ 1-\theta^2/4+\theta^4/24]\), using the second circle moment and the Taylor bounds. Each unit phase \(\epsilon_i\) preserves these masses. The total squared Fourier mass of \(V\) at indices involving at most \(h\) coordinates is consequently \(\Pr[\operatorname{Bin}(k,p)\le h]\). The mean is at least \(256(h+1)\), so the usual lower-tail Chernoff bound makes the square root of this probability at most \(\exp[-16(h+1)]\). Every frequency of \(H\) has at most \(h\) nonzero coordinates. Plancherel and (2) imply
\[
            |\mathbb E_{\rm H} H V|
                \le64^h\exp[-16(h+1)] .                               \tag{3}
\]

For transfer to the finite grid let \(V_0\) consist of the Taylor terms through order \(T-1\) in \(i\theta\operatorname{Re}S\). Every term of \(HV_0\) has the positive and negative factor counts required by \(B_t\). Both measures also have
\[
       \mathbb E|S|^{2T}
        =\sum_{\substack{\alpha_i\ge0,\ i\in U\\ \sum\alpha_i=T}}
           \binom{T}{(\alpha_i)}^2
        \le T!\,k^T .
\]
Here the unrestricted ordered \(T\)-tuples have \(k^T\) choices, and a matching tuple has at most \(T!\) orders. For either measure, the integral Taylor remainder of the exponential on the imaginary axis and \(T!\ge(T/e)^T\) therefore give
\[
     \|V-V_0\|_2\le
        \frac{\theta^T\sqrt{T!k^T}}{T!}
        \le (e\,2048(h+1)/T)^{T/2}\le 32^{-T/2}.
\]
By (2), (3), and \(\mathbb E_{\rm g} HV_0=\mathbb E_{\rm H}HV_0\),
\[
       |\mathbb E_{\rm g} H V|
         \le64^h\big(e^{-16(h+1)}+2\cdot32^{-T/2}\big)<1/4 .
\]
On the actual grid \(H\ge0\). The inequality \(\cos v\ge1-v^2/2\) now gives
\[
       1-\theta^2\,\mathbb E_{\rm g}(H|S|^2)/2
           \le\operatorname{Re}\mathbb E_{\rm g} H V <1/4 .
\]
Restoring the original normalization proves (1).

## Input checks and the cost of the search

A certificate may give the sites and a sparse rational Laurent table for \(H\). The degree and charge tests are exact integer operations. Substitute \(z_i=X^{c_i}\) and reduce modulo \(X^n+1\), tracking the quotient sign also for negative exponents. Compare the resulting cyclic multiplication matrix with the written Gram in the named coefficient chart. This verifies equality at every primitive dyadic root. Rational symmetric positive definiteness can be verified by exact elimination. A supplied change of lattice basis is checked on the mark, the Gram and the underlying integral lattice. These operations have polynomial bit cost in the written data and the certificate. The algorithm requires the named chart and spectral description.

For \(s\ge2\), first compare \(\binom{s+t-1}{t}\) with \(n\), stopping the computation as soon as the bound is exceeded. In particular \(t+1>n\) already excludes \(B_t\). If the count fits, enumerate its at most \(n\) multisets and sort their residues to detect a collision. All work, including a negative certificate check, costs polynomial time in \(n\) and the written bits. A single named site is immediate.

The same count pays for the search. Write \(K=\min(s,2048(h+1))\). For each \(0\le j\le K\le t\), the \(j\)-element subsets have distinct residues, hence there are at most \(n\). Generate the positive and negative supports separately and combine only disjoint supports of total size at most \(K\). This tests at most \((s+1)^2 n^2\) support pairs, including rejected pairs. Reprice each accepted nonzero word with the written Gram and keep the least cost and its ties. A single signed coordinate has cost \(\lambda\), so (1) covers every winner of the signed-site search. The calculation makes no degree-dependent numerical rounding decisions.

For example one can construct sets with the required size in \(s^{O(t)}\) time for \(s\ge2\). Build nonnegative integer sites greedily, starting at zero. If adjoining \(c\) first creates two equal \(t\)-sums, their different multiplicities of \(c\) determine at most one forbidden value for each pair of old multisets of sizes at most \(t\) and each pair of multiplicities. Equal multiplicities cancel and cannot give a new collision. There are at most \((t+1)^2(s+1)^{2t}\) forbidden values. Scan beyond this count if necessary, checking the finite \(t\)-sums, and take the dyadic \(n\) greater than \(t\) times the final largest site. With \(t=O(\log s)\) this has quasipolynomial cost and size.

Unique-sum embeddings have an established use for preserving the clique number of a circulant graph. Here the scalar metric may also price differences outside the source pair lags. The theorem uses a short Laurent expansion and verified uniqueness far enough to price that extension on the actual finite grid. The coupled-track extension below handles matrix-valued spectral weights on the same sites. Unrestricted high-degree correlations and lattices whose one-site axes are unavailable require separate analysis. [Codenotti, Gerace and Vigna, Theorem 1](https://citeseerx.ist.psu.edu/document?doi=d659c76ee15557cd6ab7adbcaa6639d70e0733f0&repid=rep1&type=pdf#page=3) · [Godsil and Rooney](https://arxiv.org/abs/1502.00965)

## Coupled tracks on the same named sites

Fix a track rank \(r\). At each dyadic grid point let \(H(z)\) be an \(r\)-by-\(r\) positive definite Hermitian matrix. Assume the symbol has the conjugate symmetry of a real coefficient Gram, so that conjugate grid points have conjugate matrices. Assume its written coefficient Gram is rational and every entry has a Laurent representation with the same charge-zero and degree bounds as above. For this section it suffices to verify \(B_t\) with \(t=2h+2\). Write
\[
 B_0=\mathbb E_{\rm g}H,\qquad D=I_s\otimes B_0,\qquad
 B_* = \min_{0\ne a\in\mathbb Z^r} a^{\mathsf T}B_0a .
\]
Here \(B_0\) is the rational one-site Gram, real by conjugate symmetry of the physical symbol. For a real coefficient array \(b=(b_i)_{i=1}^s\), the named word has track vector \(\sum_i z_i b_i\). Its rational \(rs\)-by-\(rs\) Gram \(G\) includes every cross-track term of the metric.

**Theorem.** There is a rational subspace \(W\) of dimension \(v=O(r^4(h+1))\), computable in deterministic polynomial bit time from \(G,D\), with the following property. For any fixed written tag or translate with physical objective
\[
 q(b)=b^{\mathsf T}Gb+2l^{\mathsf T}b+c,\qquad b_0=-G^{-1}l ,
\]
every \(b\) with \(q(b)\le\kappa B_*\) is within squared \(D\)-distance \(2\kappa B_*\) of \(b_0+W\). The objective must be nonnegative on the entire real affine space, as holds for a physical squared norm.

Suppose the allowed symbols at site \(i\) form an explicitly listed finite set \(\mathcal A_i\subset\mathbb Z^r\). Put \(L=\max_i|\mathcal A_i|\), \(N=\sum_i\binom{|\mathcal A_i|}{2}\), \(e=\min(s,\lfloor8\kappa\rfloor)\). All permitted words through this cap can be listed, including ties, in at most
\[
 \operatorname{poly}(\text{written bits},n)
 \left(\sum_{j=0}^{\min(v,N)}\binom Nj\right)
 \left(\sum_{j=0}^e \binom sj L^j\right)                              \tag{4}
\]
bit operations, with an additional \(2^{O(r^2)}\operatorname{poly}(\text{written bits})\) cost to obtain \(B_*\). For fixed \(r,L,\kappa\) the entire cost is polynomial in the written degree and input bits. For \(L\le n^{O(1)}\), fixed \(r,\kappa\), and \(h=O(\log n)\), it is \(\exp(O(\log^2 n))\operatorname{poly}(\text{written bits})\). The bit lengths of the symbol coordinates and Grams enter through ordinary binary arithmetic.

In the homogeneous free module \(R_n^r\), the vector \(X^{c_i}a\) for any minimizer of \(B_0\) is an actual source word at energy \(B_*\). Thus (4) with \(\kappa=1\) reaches the original first-minimum cutoff for any winner contained in the known menus. For the minimum restricted to the menus themselves, this cap suffices if they admit such a pure word or supply another admissible word of cost at most \(B_*\). An affine or ideal constraint that removes these incumbents needs its own justified cap. The candidates can be checked for extra constraints, zero exclusion and exact energy in the written chart.

### Bounding the dimension from the finite grid

For the proof only, replace \(H\) by \(\widetilde H=B_0^{-1/2}HB_0^{-1/2}\), so its mean is the identity. Positivity and Cauchy–Schwarz give \(\mathbb E_{\rm g}|\widetilde H_{ab}|\le1\). The second and fourth absolute moments of each complex entry agree with Haar moments since its fourth absolute power uses at most \(2h\) positive factors and at most \(2h\) negative factors after expansion. The Poisson bound preceding (2) applies also to complex entries. Interpolating first between \(L^1,L^4\) as in (2), then between \(L^1,L^2\), gives, with \(p=2h+2\) and \(p'=p/(p-1)\),
\[
 \|\widetilde H_{ab}\|_{2,{\rm g}}\le64^h,\qquad
 \|\widetilde H_{ab}\|_{p',{\rm g}}\le64^{2h/p}\le64 .                \tag{5}
\]

For any complex \(s\)-by-\(s\) matrix \(M\),
\[
 \|z^*Mz-\operatorname{tr}M\|_{p,{\rm g}}
 \le C\bigl(\sqrt p\,\|M\|_{\rm F}+p\|M\|_{\rm op}\bigr).            \tag{6}
\]
Indeed the two measures give equal \(p\)-th absolute moments, since \(p\) is even and each monomial in that moment uses at most \(p\) positive and negative factors. Here is a proof on independent Haar phases. The diagonal cancels exactly. Retain pairs with the first index in a random subset and the second outside, including each index independently with probability one half. Four times the expectation over subsets equals the full off-diagonal sum. For a fixed subset, condition on the outside phases. The inside linear form has \(L^p\) norm at most \(C\sqrt p\) times its coefficient Euclidean norm by the real and imaginary Hoeffding bounds. Its coefficient vector is \(Az\) for the rectangular cross block \(A\) of \(M\). For standard independent complex Gaussians \(g_j\) normalized by \(\mathbb E|g_j|^2=1\), the conditional mean given their phases is \((\mathbb E|g_1|)z\). Jensen bounds \(\|Az\|_{L^p(\ell_2)}\) by a constant times \(\|Ag\|_{L^p(\ell_2)}\). The squared norm of this Gaussian vector has distribution \(\sum_j\sigma_j(A)^2 E_j\) for independent mean-one exponentials. Its exponential moment at \(1/(2\|A\|_{\rm op}^2)\) is at most \(\exp(\|A\|_{\rm F}^2/\|A\|_{\rm op}^2)\), from \(-\log(1-u)\le2u\) for \(0\le u\le1/2\). Integrating the resulting tail bounds \(\|Ag\|_{L^p(\ell_2)}\) by \(C(\|A\|_{\rm F}+\sqrt p\,\|A\|_{\rm op})\). The zero block contributes zero. Minkowski over subsets and the inherited block norms prove (6).

Write \(G'=D^{-1/2}GD^{-1/2}\). Regroup coordinates by track, so \(G'_{ai,bj}=\mathbb E_{\rm g}\bar z_i z_j\widetilde H_{ab}\). Let \(P\) be the orthogonal projection onto its eigenvectors of eigenvalue below \(3/4\), and \(v'\) its rank. For \(M_{ab}[i,j]=P_{bj,ai}\), every such block has Frobenius norm at most \(\sqrt{v'}\) and operator norm at most one. The trace identity and Hölder give
\[
 \begin{split}
 v'/4 &\le |\operatorname{tr}P(G'-I)|\\
 &=\left|\sum_{a,b}\mathbb E_{\rm g}\widetilde H_{ab}
       (z^*M_{ab}z-\operatorname{tr}M_{ab})\right|
 \le C r^2(\sqrt{p v'}+p).
 \end{split}
\]
The subtraction uses \(\mathbb E_{\rm g}\widetilde H_{ab}=\delta_{ab}\). Absorbing the square-root term yields \(v'=O(r^4p)\). This bounds the weak directions collectively, including cross-track alignments.

### Exact subspace and enumeration

Diagonalize the rational symmetric form \(G-D/2\) by congruence. Retain the span \(U\) of its nonnegative diagonal coordinates, in the original space. Its codimension \(v\) is the negative inertia, at most \(v'\). Compute \(W=U^{\perp_G}\) by rational nullspace. For an explicit bit bound use a nonzero diagonal pivot whenever possible. If the active diagonal is zero, any nonzero off-diagonal entry supplies an invertible two-coordinate block diagonalized locally by a sum and difference. Stop at an all-zero remainder. After each collection of pivots, eliminate that original principal block all at once to express the active Schur entries and corrected coordinate vectors as ratios of minors of the cleared input. Hadamard's inequality bounds their bit lengths polynomially. This construction works at an exact threshold eigenvalue and requires no numerical eigenspace.

Write \(b-b_0=w+u\) with \(w\in W,u\in U\). The completed-square residue \(c-l^{\mathsf T}G^{-1}l\) is nonnegative by physical realizability. Orthogonality gives \(u^{\mathsf T}Du\le2u^{\mathsf T}Gu\le2q(b)\), proving the distance assertion. For \(B_*\), Gram-LLL reduce the ordinary integral basis with Gram \(B_0\) and parameter \(3/4\). Its first vector gives the cap. Each Gram–Schmidt length is at least \(2^{-(r-1)/2}\) times the length of this vector. Sphere enumeration within the cap therefore visits \(2^{O(r^2)}\) nodes, with rational cost checks, and gives a shortest one-site coefficient.

For every site compare all pairs of allowed symbols by their squared \(B_0\)-distances to the local coordinates of a point on \(b_0+W\). Each difference is affine rational in the \(v\) plane coordinates. Ignore constant comparisons, consistently resolving permanent ties. Insert the remaining hyperplanes one at a time and keep the full-dimensional cells. On each side of a new cut an interior is detected by rational linear programming with a common positive slack bounded above by one. The input coefficients and sample interior points have polynomial bit length by the rational LP bounds. Induction on inserted hyperplanes gives the first sum in (4) as an upper bound on the number of cells at every step. For each final cell take its nearest symbol at every site. On a boundary, any incident open cell retains a nearest symbol at that point by continuity.

Distinct local symbols are separated by at least \(\sqrt{B_*}\) in the \(B_0\)-norm. If a rounded symbol differs from the true one, the true one is at least \(\sqrt{B_*}/2\) from the projected point there. At most \(e\) symbols therefore differ for any candidate through the cap. Enumerate all these exceptions, including failed choices, and reprice. The second factor in (4) counts the choices per cell. Duplicates can be removed by sorting.

For bounded \(r,L,\kappa\), assign the pair comparisons at each site to at most \(\binom L2\) slots. Any set of at most \(v\) comparisons can be described, slot by slot, by splitting its participating sites into at most \(\lceil v/t\rceil\) subsets of size at most \(t\). Each such subset has at most \((s+1)n\) choices by \(B_t\), counting sizes separately. The exponent \(\binom L2\lceil v/t\rceil\) is bounded in terms of \(r,L\). Empty slots and \(v=0\) need no description. The remaining repairs use at most \(8\kappa\) sites. The earlier certificate check applies entrywise to a named matrix-valued table, and charges failed checks as well. Without the table, rational inertia and subspace computation still give (4) for the observed \(v\).

This operation prices a coupled low-band score on a supplied physical dictionary. A fixed affine tag changes the center without affecting the proof. Additional free sites, an unbounded menu, or an unknown representation of a winning payload require separate acquisition and running-time arguments. Earlier few-dimensional rounding algorithms start with a supplied or detected plane. [Periodic spectral rounding](../dyadic-single-row/PERIODIC_SPECTRAL_ROUNDING.md)

For an explicit mixed first shell, take \(r=2,n=8\), sites \(0,1\), and \(0<\epsilon<1/2\) rational. The form
\[
 q(x,y)=\|Xx-y\|_2^2+\epsilon(\|x\|_2^2+\|y\|_2^2)
\]
has balanced band \(h=2\), with off-diagonal symbol \(-z_1\bar z_2\) and its conjugate. The two sites satisfy \(B_6\). Its one-site Gram is \((1+\epsilon)I_2\). The actual minimum is \(2\epsilon\), attained precisely at \(y=Xx\) with \(x\) a signed monomial, since any nonzero integral \(Xx-y\) already costs at least one. Thus the local menus containing the standard basis vectors in the two named positions capture an actual mixed winner. With unrestricted symbols, the multiples \(k(1,X)\) for \(2\epsilon k^2\le1+\epsilon\) all lie through the one-site cap. Their number grows exponentially in the bit length of \(\epsilon=2^{-2b}\). This gives an explicit output cost for listing the whole cap when the local menu is omitted.
