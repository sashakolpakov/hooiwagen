# Joint dyadic separators from an acquired finite difference

Let a physical trial word choose one of finitely many digits at each site, and let \(A(x),B(x)\) be two nonnegative integral additive readings. They may depend on the same choice at each site. Work at a fixed exact physical grade and any specified physical pins. Let \(H\) bound both readings, let \(M=4H+1\), and write \(z=A+MB\). Ordinary additive moment transfer gives the sums \(\mu_j=\sum_x z(x)^j\) without retaining live bits or indexing the output interval. Include the numerical energy cap and the actual word alphabet in that transfer's cost.

Write \(F(X,Y)=\sum_x X^{A(x)}Y^{B(x)}\). Suppose either \(F\) is sparse or, for some unknown nonzero integral vector \(v=(u,w)\), the signed difference
\[
                  N=(1-X^uY^w)F
\]
has at most \(K\) monomials. The acquisition below finds and verifies such a model at a cost polynomial in \(K,\log(2H)\), the log bound on the number of physical words, and the moment transfer cost. It then prices all strict dyadic separator levels by bounded-dimensional counting. Individual \(A,B\) contributions need not have separate low-rank representations. Failure of the tests at a specified \(K\) leaves the grade unresolved.

## Blind acquisition of one joint step

If the positive moment matrix \((\mu_{i+j})_{0\le i,j\le K}\) has rank at most \(K\), recover the original sparse histogram. Its rank is the minimum of \(K+1\) and the support size, by the Vandermonde factorization and positivity. Otherwise any valid difference step must make at least one original pair \((A,B)\) coincide with a translated pair. Indeed disjoint supports would give two copies of the whole support in \(N\). Hence \(|u|,|w|\le H\). Both original and translated supports have coordinates in \([-H,2H]\), where the scalar packing is injective. Distinct candidate steps in the bounded box also have distinct packed steps \(t=u+Mw\).

For an indeterminate \(t\), form the scalar signed moments
\[
       m_j(t)=\mu_j-\sum_{i=0}^j\binom ji t^{j-i}\mu_i .
\]
The determinant
\[
      D(t)=\det\!\big(t\,m_{i+j}(t)-2m_{i+j+1}(t)\big)_{0\le i,j\le K}
\]
has degree at most \((K+1)^2\), since each entry has degree at most \(i+j+1\). A \(K\)-sparse difference makes it vanish because multiplication by \(t-2z\) cannot increase support. It is a nonzero polynomial. For real \(t>2\max_x z(x)\), the two supports are disjoint. Each positive atom of the original sum lies below \(t/2\), and each atom subtracted from its translate lies above \(t/2\). Thus multiplication by \(t-2z\) makes both weights strictly positive. Their moment matrix is positive definite, so its determinant at this \(t\) is positive.

Compute \(D\) by exact polynomial arithmetic or interpolation and determinant evaluations. Factor it and inspect its nonzero integer roots. Decode each to the unique candidate pair with \(|u|,|w|\le H\) if there is one. Equivalently try only positive packed shifts, since reversing a successful shift translates and negates its numerator and preserves its support size. Work through moments of order \(2K+1\). Coefficients and determinant entries have polynomial bit lengths in the stated parameters.

For a candidate step, recover its signed numerator by ordinary Prony elimination. On a truly \(r\)-sparse signed support with nonzero masses, the \(r\)-square moment matrix is a square Vandermonde sandwich with a nonsingular diagonal, even if the masses have different signs. The larger \(K\)-square matrix has rank \(r\). Solve for the monic recurrence and its integer support roots, then the weights in a Vandermonde system. Discard inconsistent candidates, including nonintegral weights or roots not decoding to the support box. This step does not rely on a converse for a truncated signed moment test.

An independent identity test guards against a spurious short signed fit. Choose an auxiliary prime larger than the degree bound of the packed Laurent polynomial after multiplying by a suitable monomial and larger than twice every possible absolute coefficient after acquisition. Both bounds have polynomial bit length. At independent uniform nonzero field elements compare the candidate numerator with \((1-Z^t)F(Z,Z^M)\). A nonzero polynomial of this degree has the usual field root-count bound, so the prime can be chosen to give failure probability at most \(1/2\) per comparison. The coefficient bound prevents the exact integer discrepancy from reducing to zero. The actual transfer at one field element uses modular powering at each local exponent and the original grade states. Charge the confidence budget over all candidate models, grades and physical prefixes tried. The auxiliary prime is only for verification and leaves the original native congruence unchanged.

## Pricing one level without a shared-prefix table

Orient the acquired vector so \(u+Mw>0\). In the formal expansion along that direction, each numerator monomial \((a,b)\) contributes one signed ray
\[
               (A,B)=(a,b)+\ell(u,w),\qquad\ell\in\mathbb Z_{\ge0}.
\]
Keep the actual reading bounds in both coordinates. They imply a finite bound on \(\ell\) since \(A+MB\) increases strictly. The ray combination is exactly \(F\) on every pair by the geometric series identity. Sparse original histograms use points instead of rays. Individual ray counts may cancel, but their sum is the original nonnegative physical histogram.

At binary level \(j\), put \(L=2^{j+1}\) and \(D=2^j\). In the orientation whose \(A\) bit is one and \(B\) bit zero, impose
\[
       Lh+D\le A\le Lh+L-1,\qquad
       Lh\le B\le Lh+D-1 ,\qquad h\in\mathbb Z_{\ge0}.
\]
The opposite orientation exchanges \(A\) and \(B\). This is a bounded integer polytope in \(\ell,h\), with exactly one shared prefix \(h\) for each admitted ray entry. The two recentered distances \(A-(Lh+D)\) and \((Lh+D)-B\), and the raw score \(A-B\), are affine forms on it. Apply fixed-dimensional weighted lattice counting to any of their written polynomial weights. At the original native prime, a condition \(A-B\equiv0\bmod p\) is the single equation \(A-B=pq\) in one more bounded integer variable \(q\), unique on accepted entries. The equation \(A=B\) can also be counted directly. The moments of strict windows can be used in a residual subtraction. [Fixed-dimensional weighted sums](https://arxiv.org/abs/math/0410111) · [Residual moment subtraction](MERGED_DYADIC_SEPARATOR.md)

All window counts take time polynomial in the reading bit lengths, \(K\), the number of levels and the polynomial weight order. This avoids tracking live input sites and also the high prefix range. For several supplied difference directions, learn the sparse signed numerator by the same moment and identity steps, orient the directions by a common linear functional after avoiding finitely many perpendicular lines, and attach a nonnegative ray parameter for each direction. Fixed-dimensional costing then applies for a fixed number of directions. Polynomial rank equations also give a bounded search over several unknown directions. [Several unknown directions](MULTISTEP_JOINT_CARRY_ACQUISITION.md)

### An elementary one-ray contraction

With one ray there is no need to construct a polyhedral generating function. After substituting \(A=a+\ell u,\ B=b+\ell w\), the native congruence reduces to at most one arithmetic progression of \(\ell\)'s. If its slope is zero modulo \(p\), retain either all \(\ell\)'s or none according to the constant. Substitute that progression before imposing the separator. Its integer \(h\) lies between the ceiling of
\[
 \max\{0,(A-L+1)/L,(B-D+1)/L\}
\]
and the floor of \(\min\{(A-D)/L,B/L\}\). Split the interval of \(\ell\) at crossings of these finitely many affine functions, retaining only parts with the real lower bound at most the upper bound. On each part two written affine functions determine all integer \(h\)'s. An integer fiber can be empty, in which case its lower integer bound is exactly one greater than its upper bound. Faulhaber polynomials sum any written polynomial in \(\ell,h\) over those fibers. The resulting expressions require only mixed floor moments
\[
      \sum_{i=0}^{N-1} i^r\left\lfloor\frac{\alpha i+\beta}{m}\right\rfloor^s
\]
after translating the interval of \(\ell\) to start at zero. Here \(m>0\), and signed \(\alpha,\beta\) are permitted.

Compute the entire table through total degree \(d\) by Euclidean recursion. Divide \(\alpha,\beta\) by \(m\), using residues in \([0,m)\), and restore their quotients by binomial expansion. For the reduced \(f(i)=\lfloor(\alpha i+\beta)/m\rfloor\), the case \(\alpha=0\) or \(f(N-1)=0\) is immediate. Otherwise set \(Y=f(N-1)\). For \(s\ge1\), expand \(f(i)^s\) as a sum of the increments \(y^s-(y-1)^s\) for \(1\le y\le f(i)\). At fixed \(y\), the allowed \(i\)'s start at \(\lceil(my-\beta)/\alpha\rceil\), so their \(r\)-th power sum is a Faulhaber polynomial evaluated at \(N-1\) minus its value at \(\lfloor(my-\beta-1)/\alpha\rfloor\). The new floor table has length \(Y\), modulus \(\alpha<m\), and total degree at most \(d\), because the increment polynomial has degree \(s-1\) and the inner sum has degree \(r+1\). Compute that single table once for every \(r,s\). The moduli decrease as in Euclid, giving polynomial bit cost in \(d\) and the heights, independent of \(N\) and the shared prefix range. This also gives a direct exact price for weighted moments on every strict level when the joint step was acquired by the determinant test.

If all physical prefixes visited by exact self-reduction admit the same step with an affordable numerator bound, re-fit their numerators using the same step, without solving the determinant again. The same statement works by re-acquisition when the step changes. Prefix decisions retain the original grade, physical restrictions and native congruence together. A root model alone does not promise a cheap physical witness when the necessary prefix models fail.

## Attained targets and physical selection from unmarked grades

The root model can name an attained pair of integer readings at the native target. After a positive count, binary search on \(A\) and then on \(B\), keeping a positive interval. The bounds are linear on the ray polytope. This costs \(O(\log(2H))\) model prices. For two separated physical child scores, the resulting pair supplies both original child residues and certifies an integral lift at the prescribed energies. For one direction with \(u\ne w\), the whole list can be priced when \(|A-B|\le Cp\): each signed ray meets each wrap \(A-B=kp\) at at most one parameter. Sum the signed ray multiplicities at every one of the \(O(K(1+C))\) candidate pairs, retaining those of positive total multiplicity. Centered native scores with a fixed physical pivot have \(C=O(1+B_{\rm cap})\).

On a cell of bounded multiplicity, physical readout also works from unmarked models on lower grades, with no long-prefix assumption. After factoring out fixed offsets and fixed digits, require every remaining site to allow zero, with zero cost and zero reading. Digits have unit multiplicity and squared cost \(d^2\). Let \(F(Z;X,Y)=\prod_i L_i(Z;X,Y)\), with \(Z\) marking energy. Pinning sites \(i\) to digits \(d_i\) multiplies the unmarked transfer, through the cap, by
\[
  \prod_{i\ {\rm pinned}}
       Z^{d_i^2}X^{A_i(d_i)}Y^{B_i(d_i)}\,L_i(Z;X,Y)^{-1}.
\]
Each denominator has constant term one. For linear separated scores or sign-split readings linear in the magnitude on each sign, the grade-\(e\) part of \(L_i^{-1}\) has at most \((e+1)^2\) locations. Each product contributing to the reciprocal's grade \(e\) has total positive and negative digit magnitudes at most \(e\) since \(|d|\le d^2\). The two aggregates determine both reading coordinates. Compute the coefficients by the recurrence for formal series inversion, tracking those two aggregates, or the resulting Laurent exponents. For \(k\) pins the truncated multiplier has \((1+B_{\rm cap})^{O(k)}\) terms. Evaluate its signed sum of shifted, lower-grade unmarked model prices at the named target. Steps may differ between grades. A separated child-grade restriction uses two energy marks, with each local factor in its own mark. The input requires unmarked models for the lower grade pairs used on that pivot arm, including zero counts where applicable.

If the cell has \(U>1\) distinct physical words, some site takes two distinct digits. Scan all single extra pins and choose a nonempty choice of count at most \(U/2\). Repeat until one word remains, using at most \(\lfloor\log_2 U\rfloor\) retained pins. Read each remaining digit by one extra pin and verify the original conditions. Work is quasipolynomial for polynomial \(U\) and cap and quasipolynomial unmarked prices.

At the true native first grade \(\mu\), try each crossing pivot, pin its nonzero digit, and name the two remaining grades immediately before and after its first crossing of \(\mu/2\). Both grades are at most \(\mu/2\). For separated child scores, two distinct words in the same child score fiber differ by a nonzero native word after zero padding. Their inner product is nonpositive because their squared norms are equal and their squared separation is at least \(\mu\). The Gram rank bound gives at most \(2n\) nonzero words at a fixed positive child grade and a zero grade has one. Thus a named root pair has \(U\le(2n+1)^2\). This provides a physical first-shell lift when the required unmarked pivot grade models can be priced. Away from the true first grade, the actual cell multiplicity remains directly measurable. Unpriced arms are inconclusive.

## A wide native sign chart

Take \(n=128\), \(p=59649589127497217\mid 2^{128}+1\), and \(\omega=2\). Prescribe magnitudes \(2,1,\ldots,1\), so this chart is at energy \(131\). Multiply the raw powers-of-two weights by \(T=2^{128}-1\), a unit modulo \(p\), and use the positive and negative sums of the signed contributions as the two readings. The common factor makes all 128 sites live across one bit cut in this raw encoding.

Every signing has \(A+B=T2^{128}\). Across its \(2^{128}\) physical words the histogram has four signed jumps in direction \((2T,-2T)\). The replay fits the direction from packed moments, tests the model against independent product evaluations, and prices every strict level by arithmetic progression sums on this line. It verifies the signed totals and native wrap count against the elementary binary progression formula. It fixes the higher binary weights first, which preserves the sparse numerator at each prefix, and recovers a physical native signing at the prescribed grade. The experiment uses a constructed chart at energy 131. [Replay](../code/experiments/joint_dyadic_difference_model.py)

There is no proved uniform bound on the sparse joint difference support, on the number of unknown directions needed, or on the prefixes of a general first shell. The construction supplies an input-testable window price under a concrete joint arithmetic condition.

The replay also checks the elementary weighted floor recursion against 80 direct signed floor tables and small ray windows. The synthetic ray \(A=2^{19}+\ell,\ B=\ell,\ 0\le\ell<2^{128}\) has \(2^{108}\) attained shared prefixes at bit 19. The exact merged count and recentered first moments match the closed form.

If full joint models overflow, separate child moments or cumulative counts can still certify a small weighted product. [Quadratic weights](QUADRATIC_KEY_TILTS.md) · [Monotone weights](MONOTONE_SHARED_KEY_TILTS.md)
