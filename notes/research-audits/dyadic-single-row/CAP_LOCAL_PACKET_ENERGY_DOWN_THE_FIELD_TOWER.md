# Summed packet energy through the full dyadic tower

A local comparison on a binary tree of rational packet spaces can certify the complete original ball even when multiplying the individual comparison factors would give a polynomial loss. It applies to an actual lattice with arbitrary gluing between packets. On one family of primitive rank-one sections of the ordinary two-track coefficient cube, it computes every first in polynomial time from the written row. Every first occupies all positions on one track, and the normalized minimum grows as a positive power of the degree. A quasipolynomial model bank covers arbitrary marked presentations of this family.

## A cap and a sum over the leaves

Let the rational space of a lattice \(L\) with positive rational squared norm \(q\) be given as a binary tree of direct sums. At an internal vertex restrict the original form to its space by setting outside coordinates to zero. On its two children write
\[
                q_v(a,b)=A+B+2C,
       \qquad A=q_l(a),\quad B=q_r(b),\quad |C|\le\rho\sqrt{AB}.
\]
For a rational \(0\le\rho\le1/2\), this bound is tested by positive semidefiniteness of the block matrix with diagonal blocks \(\rho q_l,\rho q_r\) and off-diagonal block the original pairing. Use the actual projected lattice at every leaf. Let \(m>0\) be a certified lower bound for every nonzero projected leaf energy. All nonzero attainable internal packets then have energy at least \(m\): a singleton has the exact child energy, and two nonzero children cost at least \((1-\rho)(A+B)\ge m\). The induction permits nontrivial projection indices.

For a cap \(U\ge m\), suppose
\[
        \delta=1-2\rho\sqrt{U/[m(1-\rho^2)]}>0.
\]
For **every real** \(p\ge1/\delta\), every original word of energy through \(U\) satisfies
\[
                \sum_{i\ \mathrm{leaf}}(q_i(z_i)/m)^p
                  \le (q(z)/m)^p.                              \tag{1}
\]
Indeed \(q_v\ge(1-\rho^2)\max(A,B)\) by completing a square. If \(q_v\le U\) and \(A\ge B>0\), then \(A/B\le U/[m(1-\rho^2)]\), so \(q_v\ge A+\delta B\). Bernoulli's inequality gives \((A+\delta B)^p\ge A^p+p\delta A^{p-1}B\ge A^p+B^p\). A child of a capped parent is consequently capped at the same \(U\); the induction runs through every level, including singleton and zero nodes. Equation (1) incurs no factor per level. Contrast the [recursive row bound](CERTIFYING_RECURSIVE_SECTION_SEARCH_DOWN_THE_DYADIC_TOWER.md), which searches lower-dimensional zero sections, and the [common lower-floor packet enumeration](THREE_NECESSARY_PACKETS_IN_A_HIDDEN_WEIGHTED_HIGH_MINIMUM_IDEAL.md), which uses a comparison on the entire space at once.

Here is an exact finite optimizer. Use a tested rational \(p\) (small fixed numerator and denominator suffice in the example), and take an integer \(K\ge (U/m)^p\), checked by rational powers. The cost of integer powers includes their exponents. If a leaf is occupied then \(q_i/m\ge1\); hence at most \(K\) leaves occur and their integer budgets \(t_i=\lceil q_i/m\rceil\) sum to at most \(2K\). Enumerate these supports, budgets, and the nonzero points of the actual leaf balls through \(t_i m\). For each tuple test membership in the original lattice by its integer normal form, and evaluate the exact original objective. Deduplicate tuples to count or list every word through the cap. Any nonzero hit therefore gives the true minimum and all its ties by taking the smallest attained positive energy. The cap may be a known original incumbent or a trial multiple of \(m\); a failed capped search proves emptiness through that cap. Increasing trial caps are allowed while passing the tests.

For \(M\) leaves of rank at most \(b\), exact ordinary SVP on each attained leaf computes the optimal common \(m\). The closed leaf ball through \(tm\) is listed by CVP in each residue class modulo \(j\) times that leaf lattice, for \(j=1+\lfloor2\sqrt t\rfloor\). Two points of the ball in one such class would be closer than \(j\sqrt m\), the separation of the class. If the ball meets the class its closest point to zero is thus the unique member. The cost is \((1+\sqrt t)^{O(b)}2^{O(b)}\) times a fixed polynomial in the bit length. Logarithms of list sizes add over the support and \(\sum_i\log(1+t_i)\le 2K\), giving total deterministic cost \(\exp(O(K[b+\log(2M)]))\) times a fixed polynomial in the tree and original basis lengths. Duplicate counting can instead be avoided by inspecting the actual \(\lceil q_i/m\rceil\) of each leaf word. A large-rank leaf with its own certified minimum and a smaller complete-ball algorithm can be used at that algorithm's measured cost. [Exact ordinary SVP and CVP](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

The theorem is an input test. For an arbitrary fixed-rank marked input, choose field-independent orbit columns of the written basis, express every word in this rational field chart, then split the power coordinates into their even and odd blocks down the dyadic tower. This gives a polynomial-size tree with rational inclusion and projection matrices of polynomial bit length: powers of the given mark through the degree and a single rational inverse suffice. The restricted Grams, projected leaf bases, and membership test follow directly from the input. Other written charts or polynomial-size banks can be tried with their cost. There is no universal guarantee on their tests. In particular a promise about an unreported good chart alone does not find it.

## A primitive one-row cubic section

Let \(n=2^l\) be sufficiently large, \(R=\mathbb Z[\zeta]\), \(\zeta=e^{\pi i/n}\), \(\pi=1-\zeta\). For \(0\le j<l\), choose a prime \(p_j\) strictly between \(64\cdot2^{3j}\) and \(128\cdot2^{3j}\), and put
\[
    e_j=2^{3j}/p_j,\qquad F=\prod_{j=0}^{l-1}(1-e_j\zeta^{2^j}),
       \qquad D=2n^{10}\prod_j p_j,\qquad S=\prod_j(1+e_j^2).
\]
The disjoint intervals contain primes by Bertrand's theorem. They all lie below \(128n^3\). In the standard cubic metric on \(R^2\) impose the single written row
\[
                      \pi Y=(1+D\pi F)X.                         \tag{2}
\]
It defines a saturated section, being the full kernel of an integral map to a torsion-free lattice. Indeed the row even generates the unit ideal. The possible first coordinates are exactly \(X\in\pi R\), the even-coefficient-sum lattice, since \(DF\in R\) and \(Y=DFX+X/\pi\). Thus the first coordinate is an acquired rational chart, with the original form pulled back along that graph. The same coordinate test runs on any written unary graph whose first projection is injective. It uses the measured graph metric, projections, and parity test rather than recovery of the factors of \(F\).

In this chart the physical weight divided by \(D^2 S\) is
\[
     \widehat\gamma=\frac{D^{-2}+|F+(D\pi)^{-1}|^2}{S},\qquad
     \gamma=\frac{|F|^2}{S}=\prod_j (1-\rho_j\cos(2^j\theta)),
          \qquad \rho_j=2e_j/(1+e_j^2)<1/32,
\]
where \(\theta\) ranges over the embedding angles of \(\zeta\). In every embedding \(|\pi|\ge2/n\) and \(|F|\ge(1-1/64)^l\ge1/n\). Thus \(|\widehat\gamma/\gamma-1|=O(n^{-7})\) uniformly, by expanding the square and \(D\ge2n^{10}\).

To see the exact tree bound for \(\gamma\), split at every level by even and odd powers of the current root. The top factor changes from \(1-u\) to \(1+u\) between paired sites, where \(|u|<1/32\); all remaining factors are shared. The normalized relative trace of this factor is one. Consequently each restricted child form is precisely the same lower product, since multiplication by a power of the root has unit absolute square. In each pair the cross term is bounded by \((1/32)\) times the product of the two child magnitudes in their common weighted norm; summing uses Cauchy–Schwarz. Induction gives the same coupling bound at every split and scalar leaf energy one. If two positive forms have relative error \(\eta\), their difference pairing is bounded by \(\eta\sqrt{AB}\) in the reference restrictions. Thus all actual couplings are at most \((1/32+\eta)/(1-\eta)<1/16\) for large \(n\). Divide the pulled-back physical form by its exactly evaluated energy on the rational coordinate \(X=1\), giving every scalar leaf norm one. This scaling preserves the coupling. Every projected leaf lattice is \(\mathbb Z\); the true normalized value of \(m\) is one.

Both \(1+\zeta\) and \(1-\zeta\) are feasible first coordinates. Their average squared energy in this last scale is two by the parallelogram identity, so the smaller value supplies \(U\le2\). Using the upper cap two and \(\rho=1/16\) gives \(\delta>2/3\), hence (1) at \(p=3/2\) yields \(\sum_i|X_i|^3\le2\sqrt2<3\). In the even-sum lattice every nonzero word in the cap is consequently a signed pair in two different positions. Enumerate the \(O(n^2)\) signed pairs and evaluate (2) in the physical metric to obtain every first. No assumption about an unknown first's support is needed.

The coefficients of \(F\) are nonzero and have pairwise distinct magnitudes: each exponent uses its unique binary subset, and valuation at \(p_j\) records membership in that subset. Multiplying by a signed pair subtracts or adds distinct such magnitudes at every coefficient position, including across the negacyclic seam. All coefficients of \(DFX\) are therefore nonzero even integers. Since \(1/\pi=(1+\zeta+\cdots+\zeta^{n-1})/2\), every coefficient of \(X/\pi\) is at most one in magnitude. Thus \(Y\) has **all \(n\) coefficients nonzero for every first**. The two tracks together do not satisfy a small physical support promise.

For completeness the determinant gain uses no independence of the embedding angles. Their geometric mean is multiplicative pointwise across the factors of \(\gamma\). For every factor except the last the average cosine is zero and the average squared cosine is \(1/2\); for the last the cosine is identically zero. For \(|x|\le1/32\), Taylor's inequality gives \(\log(1-x)\le-x-x^2/[2(1+1/32)^2]\). Since \(\rho_j\ge1/128\), each nonconstant factor has mean logarithm at most a fixed negative constant. Hence \(\operatorname{GM}(\gamma)\le \exp[-c(l-1)]\). Also at the defining embedding every cosine except a bounded number is at least \(1/2\), so the global minimum of the weight is at most \(n^{-c'}\). The index-two ideal \(\pi R\) has squared determinant scale \(2^{2/n}\) in the coefficient cube; a normalized trace weight multiplies this by its embedding geometric mean. The tiny relative perturbation and normalization by \(\operatorname{av}\widehat\gamma=1+O(n^{-7})\) preserve both declines. The physical minimum in leaf units is at least one by the induction, so the ratio of the true squared minimum to the squared determinant scale grows at least as \(n^{c''}\). A single comparison to the bottom coefficient norm on the whole real ball would need a polynomial factor.

The elementary data in (2) have polynomial height: \(\log D=O(\log^2(2n))\), and the integral coefficients are formed by one binary-subset product per position. For an arbitrary **bare marked presentation of this particular family**, enumerate the allowed primes per level by trial division. Even all the independent choices give at most \((128n^3)^l=\exp(O(\log^2(2n)))\) models. Compute each physical reference form without any shell oracle. Extract a fractional ideal and its normalized trace weight from the given mark and Gram; deterministic prescribed generation tests for a marked isometry to each unary reference by checking the ideal quotient and prescribed absolute square. Apply a returned isometry to the reference shell and verify the original metric. This additional bank is what prices arbitrary marked bases for (2). For other input graphs the measured chart test still applies, and an unrecovered good chart has no such automatic guarantee. [Marked transport and prescribed generator](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#ordinary-class-and-acquisition-from-the-input)
