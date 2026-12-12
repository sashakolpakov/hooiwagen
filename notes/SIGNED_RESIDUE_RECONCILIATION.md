# Selecting common tower labels from sparse signed relations

At a conductor node fix a parent residue \(s\) and child grades \(e_L,e_R\).
A left word of residue \(r\) and a right word of residue \(s-r\) have a
common key \(r\in\mathbb F_p\). A node can have a single successful key
among exponentially many distinct child keys. The following operation reads
a list of at most \(dK\) candidates from \(d\) input moment columns. It pays
for all linear combinations of the columns, with coefficients allowed to
vary from one node or grade to another.

## A reference that distinguishes a common label

For illustration let the child histograms \(C_L,C_R\) be indicators of
their supports and suppose a third input computation supplies the moments
of an indicator \(H=1_U\) for \(U\supseteq \operatorname{supp}(C_L)\cup
\operatorname{supp}(C_R)\). The signed histogram \(C_L+C_R-H\) has value
\(+1\) at common keys, \(-1\) at holes of the union inside \(U\), and zero
elsewhere. If overlaps and holes together number at most \(K\), its first
\(2K\) moments give all of them by a univariate recurrence. This allows a
single common key between two large sets. The input must actually price
the reference moments. Computing \(H\) by taking the exact union of the
unknown child supports would itself require a join. Likewise, converting
a general fiber-count histogram to its support indicator has a separate
cost. [Sparse residue readout](MIXED_JUMP_PIVOT_STATE.md)

The general test works with raw multiplicities, signed references and
unknown linear combinations. A key \(r\) is guaranteed to appear if some
combination has at most \(K\) nonzero residues in \(\mathbb F_p\) and has
a nonzero coefficient at \(r\). This condition concerns the value of the
particular combination in the working characteristic. Counts divisible
by \(p\) can disappear. The guarantee below also applies when only the
selected finite moments admit such an atomic representation.

## All sparse directions in an input moment space

Take a list of \(d\ge1\) moment columns of length \(L=(d+1)K\), \(K\ge1\),
and let \(U\) be their span over the algebraic closure of \(\mathbb F_p\).
The entries of the input columns lie in \(\mathbb F_p\). Define
\[
            v(t)=(1,t,\ldots,t^{L-1})^{\mathsf T}.
\]
Compute exactly the prime-field sites \(t\) occurring in **any** vector in
\(U\) with a representation \(\sum_{j=1}^k b_jv(t_j)\), where \(1\le
k\le K\), the \(t_j\) are distinct and all \(b_j\ne0\). The coefficients,
other sites and linear combinations are allowed over the algebraic
closure. This costs
\[
  ((d+1)(K+1))^{O((d+1)^2)}\,\mathrm{poly}(\log p)
\]
expected bit operations in addition to pricing the moments. The random
step is univariate finite-field factoring, which has a Las Vegas
implementation.

**Bound on the union.** Choose a basis for the span of all such short
representations from among those vectors. There are at most \(d\) basis
vectors. Their chosen representations have a combined site set \(A\) of
size at most \(dK\). Any other short representation equals a combination
of the basis vectors. Subtracting gives a relation on at most
\(|A|+K\le L\) distinct Vandermonde columns. Each coefficient is zero.
Every site of the other representation therefore belongs to \(A\).
This argument remains valid over every algebraically closed extension and
includes \(t=0\).

**Recovering the sites.** Remove dependent input columns and write
\(m_j(\theta)\) for the \(j\)-th entry of their general linear combination.
For each \(k=1,\ldots,K\) form the leading Hankel matrix
\(H=(m_{a+b})_{0\le a,b<k}\) and \(D=\det H\). If \(D\) is identically
zero, skip this \(k\). Define
\[
 Q_\theta(T)=D T^k+\sum_{j=0}^{k-1}q_jT^j,\qquad
      H(q_0,\ldots,q_{k-1})^{\mathsf T}
        =-D(m_k,\ldots,m_{2k-1})^{\mathsf T}
\]
using the Cramer numerators. Put \(q_k=D\). Impose
\[
 \sum_{j=0}^k q_jm_{a+j}=0\quad(0\le a<L-k),\qquad
 Q_\theta(T)=0,\qquad
 uD\,\operatorname{Res}_T(Q_\theta,Q_\theta')=1 .
\]
In the resultant, use the usual polynomial discriminant times the
appropriate power of \(D\) (or the Sylvester resultant at formal degrees
\(k,k-1\)). With \(D\ne0\), its nonvanishing characterizes squarefreeness
also in positive characteristic.

For a true \(k\)-atom vector, \(H=V\operatorname{diag}(b_j)V^{\mathsf T}\)
with \(V\) the square Vandermonde matrix. Its determinant is nonzero, and
the monic recurrence polynomial is \(\prod_j(T-t_j)\). Conversely, for a
solution of the equations, \(Q_\theta/D\) has \(k\) distinct roots. The
first \(k\) moments fix their weights by the Vandermonde system, and the
recurrence supplies each remaining moment. A vanishing weight would force
\(\det H=0\). Thus the projection of the system onto \(T\) consists
exactly of sites from the specified short representations.

Here are bit costs for the projection. The number of unknowns other than
\(T\) is at most \(d+1\). The equations have degree \(O((k+1)^2)\) in
them, and degree at most \(k\) in \(T\). Polynomial determinant and
resultant arithmetic expands them within the displayed cost. There is no
solution over \(\overline{\mathbb F_p(T)}\) with \(T\) the indeterminate:
a generic solution would specialize to infinitely many first coordinates
over \(\overline{\mathbb F_p}\). Equivalently, the finite projection just
proved has zero-dimensional closure, so it cannot contain the generic
point of the line.

The effective weak Nullstellensatz over \(\mathbb F_p(T)\) supplies an
identity representing \(1\) by multiples of the equations with degrees in
the other variables bounded by \(((d+1)(K+1))^{O(d+1)}\). Build the
corresponding coefficient matrix, expressing \(1\) in its column span.
Select independent columns spanning \(1\) and independent rows on these
columns. Clearing the denominator of that linear solve gives a nonzero
pivot determinant \(P_k(T)\in\mathbb F_p[T]\) in the ideal of the original
system. In particular every possible site at this \(k\) is a root. The
matrix has \(((d+1)(K+1))^{O((d+1)^2)}\) rows and columns. Coefficient
degrees of its entries in \(T\) are at most \(k\), so the determinant
degree is at most \(k\) times the matrix rank. Univariate polynomial linear
algebra and factoring meet the stated bound. For each prime-field root of
\(P_k\), test feasibility over the algebraic closure after specialization
using the same bounded-degree linear identity test. Deduplicate the
surviving roots across \(k\). This last check removes extraneous roots of
the chosen determinants and gives the \(dK\) list bound even on an
unsuccessful input. [Effective Nullstellensatz over arbitrary fields,
§2](https://mate.dm.uba.ar/~krick/SLP2.pdf)

## Input sources, grades and physical lifts

A child histogram can charge its \(j\)-th moment without listing labels.
When a digit with additive key \(a\) is appended, translate moments using
\((r+a)^j=\sum_i\binom ji a^{j-i}r^i\), updating the physical grade at
the same time. An affine translation or dilation to express a common key
uses the same formula. With ordinary integer coefficients, cap \(B=O(n)\)
and \(L\) transferred moments, the direct grade DP has polynomial cost in
\(n,B,L,\log p\). Input-chosen masks, additional states and references
require their actual transfer costs. One concrete menu consists of
translated or rescaled copies of physical lane histograms at specified
grades, optionally with local digit markings.

Unknown reference coefficients can be polynomials of the residue of
degree at most \(a\). Include the columns for \(r^j C_i(r)\),
\(0\le j\le a\), obtained by shifting the moment order by \(j\).
The new column count is charged. Rational-function relations with a
common bounded-degree denominator are included by clearing it, provided
the resulting polynomial relation still has a nonzero atom at the wanted
key. Sparse combinations in moment space can return true prime-field
keys without any physical completion. The physical tree checks them.

Specifically, at a node with target \(s\) and grade \(e\), try the
\(e+1\) splits and compute the candidate set for each. For each candidate
\(r\), solve the two original child nodes at targets \(r,s-r\) and their
respective grades. An offset or signed right label is undone before this
call. At a one-digit leaf the residue and energy can be checked directly.
Include all physical constraints in these leaves and their combination
rules. For the native coefficient metric this uses the even/odd split
and ordinary additive energies. Store exact counts of the retained
completions. For one split and label the contribution is the product of
the two counts. Distinct grade splits or keys describe disjoint physical
words.

If the node oracle, including its moment sources, costs at most \(C\),
and all nodes have the same caps \(B,d,K\), the uncached work through
all root grades \(1,\ldots,B\) is bounded by
\[
       \mathrm{poly}(n,B,\log p)\,C\,
             [\,2(B+1)(1+dK)\,]^{\log_2 n+1}.
\]
This includes empty branches and all the menus at visited nodes. The cost
is quasipolynomial for the native cap when \(C\) is quasipolynomial and
\(\log(dK)\) is polylogarithmic in the input size. For example the
algebraic cost above has that property for polylogarithmic \(d\) and
quasipolynomial \(K\).

On the least retained nonempty root grade, reversibly unrank a uniform
integer below the root count, using the stored products and disjoint
choices. Recompute the rank from the output digits to erase the index.
This prepares the normalized pure state on the retained original words
at that grade. If the lists contain the keys down **one full decomposition
of one original minimizer**, the grade is the true minimum and every
outcome has that energy. If all minimum decompositions survive, it prepares
the complete uniform minimum shell. These are conditions on the input
moment spaces, independent of any witness supplied to the algorithm.

The test can join sets much larger than the number of extracted sites when
a sparse signed relation exists. For an arbitrary input, a large child
support or a cheap individual hash-bucket operation alone supplies no such
relation. Finding covering source spaces at all required nodes remains
open. [Shared-bucket preparation and its full-shell cost](SHARED_BUCKET_STATE.md)

## A large coefficient of an unknown signed histogram

The support assumption can be replaced by a concentration test, using
ordinary complex Fourier samples of the separate sources. Let
\(H_1,\ldots,H_d:\mathbb F_p\to\mathbb Z\) be the input histograms and
\(|H_i(r)|\le H\) a known bound, \(H\ge1\). Rationals with a known common
denominator can be cleared. Suppose the input prices any desired precision
of
\[
                \widehat H_i(a)=\sum_r H_i(r)\exp(2\pi i ar/p).
\]
The usual digit and energy transfer computes these samples for weighted
child histograms with local markings. For \(0<\eta\le1\), there is an
input-only randomized list containing every \(r\) for which some real
combination \(f=\sum c_iH_i\ne0\) satisfies
\[
                          |f(r)|^2\ge\eta\sum_x |f(x)|^2 .       \tag{1}
\]
With failure probability at most \(\delta\), the list contains all those
sites simultaneously. Its length and bit work are polynomial in the
per-sample cost, \(\log H,\log(1/\delta),1/\eta,\log p\), with the
factor from enumerating unknown directions bounded by
\((1+\log p)^{O(1+d^2)}\). The list can include extra labels, all of which
are charged and physically checked in the tower. Neither the Gram of the
histograms nor a concentrating direction is an input.

The quantity on the left of (1) divided by \(\|f\|_2^2\), maximized over
\(c\), is the diagonal of the orthogonal projector onto the histogram
span at \(r\). The sum of these diagonals is the dimension of that span.
Thus at most \(d/\eta\) sites actually satisfy (1). A dense signed
residual with one sufficiently large exceptional site is eligible.

**Measurements.** Write \(e_p(v)=\exp(2\pi i v/p)\),
\(J=\lceil\log_2(2p)\rceil\), and
\(M=\lceil 2\cdot10^6(J+2)/\eta\rceil\). If \(p\le32M\), list all
labels within the allowed cost. Otherwise take \(8M\) equally spaced bin
centers \(v_b=\lfloor bp/(8M)\rfloor\). Choose independently a uniform
\(h\in\mathbb F_p^\times\), a uniform translation \(u\), and a uniform
modulation \(\ell\in\mathbb F_p\). For \(a=\ell,\ell+1,\ell+2,\ldots,
\ell+2^J\) (the shifts are the powers of two), compute
\[
 \begin{split}
 K_M(t)&=\frac1M\sum_{j=0}^{M-1}e_p(jt),\\
 S_{b,i}(a)&=\frac1M\sum_{j=0}^{M-1}
                  e_p(j(u-v_b))\,\widehat H_i(a+jh)\\
     &=\sum_x H_i(x)K_M(hx+u-v_b)e_p(ax).
 \end{split}
\]
For a site \(r\) and a fixed witnessing \(c\), use the bin nearest
\(hr+u\) on the circle. Then \(\|hr+u-v_b\|_p\le p/(8M)\) and
\(|K_M(hr+u-v_b)|\ge 1/\sqrt2\), by taking real parts. Conditional on
\(hr+u\), every other \(hx+u\) is uniform off that site. Orthogonality
gives \(\sum_t|K_M(t)|^2=p/M\). At any of the chosen offsets, averaging
over \(\ell\) also kills the cross terms between different \(x\ne r\).
Consequently, the expected squared error of \(c^{\mathsf T}S_b(a)\)
from the single contribution \(f(r)K_M(hr+u-v_b)e_p(ar)\) is at most
\(2\|f\|_2^2/M\). By (1), Markov's inequality and a union bound over all
offsets, with probability at least \(3/4\) every error has magnitude at
most \(|f(r)|/100\). No independence of the offsets is used.

**Extracting phases without \(c\).** At each bin and each shift \(2^j\),
choose the nearest of sixteen equally spaced directions on the unit circle
to the phase of
\[
        (c^{\mathsf T}S_b(\ell+2^j))
                       \overline{(c^{\mathsf T}S_b(\ell))}.
\]
One can do this by maximizing its real scalar product with the directions.
On the preceding event the selected angle \(\beta_j\), measured in turns,
satisfies \(\|\beta_j-2^j r/p\|_{\mathbb R/\mathbb Z}<1/8\), with slack.
For each bin, all pairwise comparisons are quadratic in real \(c\).
Treat \(c_i c_{i'}\), \(i\le i'\), as independent coordinates in a real
space of dimension \(d(d+1)/2\). Enumerate the faces of the arrangement
of the \(O(J+1)\) rational comparison hyperplanes described below. Each
face yields one sequence of angles after deterministic tie-breaking.
The number of faces and the linear feasibility work for face enumeration
are \((J+2)^{O(1+d^2)}\) times polynomial bit overhead (one can also
enumerate independent supporting hyperplanes and use standard incremental
cell splitting in their intersections). Enlarging the quadratic parameter
space only adds candidates.

Starting at the largest \(j\), interpret \(\beta_J\) as an estimate
of \(2^Jr/p\) modulo one. Halve this estimate and add either zero or one
half, choosing the nearer branch to \(\beta_{J-1}\). The correct branch
is at distance at most \(1/8+1/16<1/4\); the two branches are separated
by one half. The estimation error therefore halves. Continue to zero
and round \(p\) times the final angle to the nearest residue. At the
successful face this gives \(r\) exactly. All these operations use
dyadic rationals. Include the result for every face and every bin.

**Precision and total cost.** A witness \(c\) with bounded integral
entries exists for each site in (1). On any independent subfamily of
the histogram columns, let \(G_{ij}=\sum_x H_i(x)H_j(x)\) and
\(v_i=H_i(r)\). Take a maximal independent subfamily and use
\(c=\operatorname{adj}(G)v\), extended by zeros. This maximizes the
ratio in (1), since \(G\) is positive definite on the independent
columns. It has \(|c_i|\le C=(1+d)!(1+pH^2)^d(1+H)\), and for a heavy
site \(|f(r)|\ge1\) by integrality. This bound merely sets the required
precision. Approximate the real and imaginary parts of each vector entry
\(S_{b,i}(a)\) by rationals with absolute error at most
\(1/(10^5(d+1)C)\), using \(|\widehat H_i(a)|\le pH\) to budget errors
in the filter coefficients. Approximate each of the sixteen unit
directions to absolute error at most \(10^{-4}\) in each component.
The extra error in the two measured complex numbers is less than
\(|f(r)|/1000\). Each measured phase therefore differs from its true
single-atom phase by less than \(0.02\) radians. Quantizing to sixteen
directions contributes at most \(\pi/16\) radians; the fixed direction
approximations permit at most an additional \(0.01\) radians, as follows
by comparing their real projections on a unit vector. Their sum is less
than \(\pi/4\), the \(1/8\)-turn tolerance above. All hyperplanes can
therefore use these rational data on every input, including singular or
nearly dependent original columns.

There are \(O(dM(J+2))\) separate Fourier queries in a trial; the same
samples are reused across bins. Direct computation of their filtered
sums costs \(O(dM^2(J+2))\) arithmetic operations at the stated precision.
Repeat the whole trial \(O(\log(p/\delta))\) times and take the union of
the lists. For each of the at most \(p\) heavy sites, fix its maximizing
witness before sampling; the probability of missing it in all trials is
at most \((1/4)^{\#\mathrm{trials}}\). This proves the simultaneous guarantee.

The candidates enter the preceding physical recursion exactly as the
algebraic list does, with their full output-length bound in place of
\(dK\). For deterministic source menus indexed by a node, a parent
residue and a grade split, at most \(O(np(B+1)^2)\) distinct queries
are possible in the native tree. Allocate confidence over this number
using its logarithm. One can also allocate confidence over the charged
maximum number of adaptively executed calls using fresh private coins.
On the resulting event, every decomposition in which each required key
satisfies (1) at its own node survives. The original energy and
congruence checks at the leaves are exact regardless of the coins.
The test prices every signed direction in each supplied source span,
including directions that suppress most of two large raw histograms.
A proof that a low-cost source span always concentrates on some
minimum decomposition is still missing.
