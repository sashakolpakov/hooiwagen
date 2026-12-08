# Polynomial Ritz search: priced output and the limits of the guarantee

Alexander Kolpakov

The positive operation in
[PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md)
passes independent audit. On every written integral positive definite
Gram, it returns an actual nonzero word in strict quasipolynomial time
at logarithmic trial degree. Its guarantee is an optimal integer
threshold for a polynomial-density variational problem. It does not
assert that the returned word is shortest.

The initial pricing proof was checked at SHA-256
3789568e636b0234422928d795039533140ea28d50a3f299e5e09a77c9cb385e.
The sheared and four-track additions were read at
f7fbf6c94a8f52d97fa5b9984e4a67626bd078c61e282071908f39fba79b0608.
No replay was duplicated.

## Prior

The generalized moment pencil and normalized sum-of-squares density
formulation are Lasserre's measure-based upper-bound hierarchy,
restricted here to odd polynomial amplitudes. A sum of odd squares
has a weighted-average Rayleigh quotient, so a single square attains
the same infimum. This is not a new general hierarchy.
[Lasserre, Section 4.1, equations (4.3)–(4.4)](https://arxiv.org/pdf/1009.0125#page=12)

Conditional half-box extraction has a direct precedent in integer
polynomial optimization: De Loera, Hemmecke, Köppe and Weismantel
retain a child with an improving power mean and reach a point after
a number of cuts proportional to dimension times logarithmic box
width. Their general-polytope result fixes the dimension. Here the
product grid supplies explicit moments in growing dimension.
[De Loera et al., proof of Lemma 3.3(ii)](https://arxiv.org/pdf/math/0410111#page=5)

The relevant specialization prices the binary-width integer grid,
excludes zero by oddness, and maintains exact signs to obtain an
integer-energy guarantee. The general eigenproblem and method of
conditional expectations are prior machinery.

## Exact pricing and the integer threshold

Let \(M\le\binom{D+k}{k}\) be the number of reduced odd monomials.
The moment matrix \(A\) is positive definite because polynomial
functions with each exponent less than the side length are independent
on the product grid. Reduction by the univariate grid polynomial
preserves parity and does not increase degree. Oddness gives \(p(0)=0\).

Every matrix entry is a sum of products of univariate moments.
Power sums on a binary-specified integer interval can be computed by
telescoping successive powers. The original matrix entries have bit
lengths polynomial in the input length, \(D\), and \(k\). The rational
direction obtained by elimination, and the later conditional sums,
have bit lengths polynomial also in the expanded dimension \(M\).
The number of points in the box is never enumerated.
For \(k=O(\log D)\), polynomial work in these expanded matrices costs
\[
                 D^{O(\log D)}\operatorname{poly}(\beta).
\]

Let \(\lambda_k\) be the least generalized eigenvalue of \((C,A)\).
The first integer \(U\) for which \(C-UA\) is not positive definite
is precisely \(\lceil\lambda_k\rceil\).
If \(\lambda_k\) is nonintegral, this matrix has a negative direction.
Exact rational symmetric elimination finds a rational vector \(c\)
with
\[
                         c^t(C-UA)c<0.
\]
If \(\lambda_k\) is integral, the matrix is positive semidefinite
and singular, and exact elimination finds a nonzero rational kernel
vector. Thus no algebraic eigenvector approximation or inverse
spectral-gap cost is needed.

The simpler extractor maintains, on each remaining integer box,
\[
        \sum p^2>0,\qquad
        \sum(q-U)p^2\le0,
\]
with strict inequality in the second condition if it held initially.
Split an interval into two halves. A zero-mass half contributes zero
to both sums. A positive-mass half with the required sign therefore
always exists. After \(D\,O(\log m)\) cuts there is one word \(x\)
with \(p(x)\ne0\), hence \(x\ne0\). For nonintegral \(\lambda_k\),
strictness gives \(q(x)<U\); for integral \(\lambda_k\), it gives
\(q(x)\le U\). In both cases
\[
                            q(x)\le\lfloor\lambda_k\rfloor.    \tag{1}
\]

This computes the optimal integer threshold and a word satisfying
(1). It need not compute an amplitude attaining \(\lambda_k\).
The alternative coordinate-ratio minimizer is also priced by rational
univariate root isolation. Its finite candidate set must include an
integer stationary root itself when the denominator is positive,
as well as neighboring integers and interval endpoints.

## The uniform Fourier-support bound checks

A function depending on at most \(j\) coordinates of
\((\mathbb Z/m)^D\) has Fourier support on at most
\(\sum_{i\le j}\binom Di(m-1)^i\) labels. Invertible modular
changes permute dual labels; translations only change phases.
For the full span over \(a_D\) such changes, Cauchy–Schwarz and
Parseval therefore bound every point probability by
\[
                \frac{a_D}{m^D}
                    \sum_{i\le j}\binom Di(m-1)^i.             \tag{2}
\]
The chosen changes may depend on the input Gram. Ordinary degree-\(j\)
amplitudes belong to this larger function space.

There is also a uniform bound on the number of lattice points through
squared radius \(T\mu\), including zero. Map each Euclidean point
vertically to the sphere of radius \(\sqrt{T\mu}\) in dimension
\(D+1\). Pairwise distances cannot decrease and are at least
\(\sqrt\mu\). Open spherical caps of angular radius
\(\theta=\arcsin(1/(2\sqrt T))\) are disjoint. Their relative area is
at least
\[
 \frac1\pi\int_0^\theta \sin^{D-1}(t)\cos(t)\,dt
                 =\frac{(\sin\theta)^D}{\pi D}.
\]
Thus there are at most \(\pi D(2\sqrt T)^D\) points.

For \(T=17/8\), \(j\le D/1000\), and \(a_D=\exp(o(D))\),
combine this count with (2). The largest odd-side bound is at
\(m=3\), since \((m-1)^{1/1000}/m\) decreases for \(m\ge3\).
The entropy estimate gives the primary's factor strictly below
\(0.99\). Consequently every amplitude in the specified span
puts only \(\exp(-\Omega(D))\) probability through \(T\mu\).
In particular its energy expectation exceeds \(2\mu\) for large
\(D\).

This bounds the variational guarantee and direct squared-amplitude
sampling, not all deterministic extraction. On \(G=I_D\), the native
incumbent gives side three and the degree-one value is
\[
                           \lambda_1=(2D+1)/3.
\]
Nevertheless the amplitude \(p=x_1\), followed by exact coordinate-ratio
minimization, returns a signed coordinate unit. This solves that input
despite a large expectation. The distinction is operational.

## Coordinate-greedy failures and their scope

For the primary's two-track block
\(\bigl(\begin{smallmatrix}64&-63\\-63&64\end{smallmatrix}\bigr)\),
the cube side is eleven, with moments \(s=10,t=178\).
The displayed conditional ratio has fractional numerator \(30192\).
Comparing consecutive squared coordinates shows that its first
minimizer has \(|x_1|=3\). The distinguished amplitude \(x_1+y_1\)
then returns a triple of a minimum, of energy 18 rather than 2.
**Coordinate gcd normalization repairs this example.**
It excludes a minimum in that first fixed fiber, but is not a
failure after this ordinary normalization.

The sheared block
\(\bigl(\begin{smallmatrix}68&65\\65&64\end{smallmatrix}\bigr)\)
has a unique lowest degree-one eigendirection in the four-dimensional
replay. A useful strengthening covers the actual rational threshold
step, not merely the exact algebraic eigenvector.
Its least eigenvalue is
\((15574-26\sqrt{62509})/5\in(1814.7,1814.8)\), its next is \(1839.2\),
and \(U=1815\). Normalize a real coefficient vector
\(c=(\alpha,\beta,\gamma,\delta)\) with Rayleigh quotient at most
\(U\), choosing its sign toward the lowest eigenvector. Its squared
mass orthogonal to that vector is less than \(1/80\), so its
distance from that vector is less than \(1/8\). It follows that
\[
 .56<\alpha<.85,\quad-\beta>.56,\quad
 \gamma^2+\delta^2<1/80.
\]
Put \(B=1-\alpha^2>.27\), \(H=10B/\alpha^2\in(3,22)\),
and \(K=4992B-25200\gamma\delta>4000B\).
Direct conditional expansion at \(x_1^2=z\) gives
\[
 F(z)=68z+\text{constant}+\frac{L}{z+H},\qquad
 L=\frac K{\alpha^2}-2600\frac{\beta}{\alpha}H.
\]
Here
\[
 \frac LH>2100>
              68\,\frac{(H+1)(H+4)}H.
\]
Therefore \(F(4)<F(0),F(1)\): every permitted rational negative
direction loses all literal minima at the first coordinate.
This still does not exclude recovery by gcd normalization of the
completed word; the distinguished optimizer is repaired that way.

The four-track addition avoids this repair for the **exact
degree-one minimizing-amplitude rule**. Let the two orthogonal
pairs have native site costs
\[
 h(x^2+y^2)+(a-h)(x-y)^2,\qquad
 z^2+w^2+(b-1)(z-w)^2,
 \quad a=8h,\ b=4h,\ h\ge2.
\]
Their respective minima are \(2h\) and two. On the signed integer
grid, \(t/s-3s=-(6s+1)/5\). The difference between the two
lowest linear-amplitude eigenvalues is
\[
 (t/s-3s)(a-b)+2s(h-1)
                   =-\frac{14sh+4h}{5}-2s<0.                  \tag{3}
\]
Every minimizing amplitude therefore ignores the second pair.
For any coordinate order, previously fixed coordinates of that
pair are zero by induction, and the next conditional cost is a
constant plus \(b j^2\). The algorithm sets it to zero as well.
The final nonzero word lies entirely in the first pair.

Gcd normalization, rotations, or exact optimization in its whole
ring-linear span cannot reduce the energy below \(2h\).
The written incumbent is \(4h\), so retaining it does not help.
The approximation ratio is at least \(h\), with \(h\) arbitrary.
This proof covers all ties among exact minimizing amplitudes and
all coordinate orders in that presentation. A two-column sum in
the second pair solves the input directly.

### An integer-eigenvalue subfamily defeats the actual threshold rule

The preceding qualification about exact minimizing amplitudes can be
removed on an infinite primitive-content subfamily. Choose \(h\)
to be a positive multiple of 15. The written Gram has content one,
since its second pair has entries \(4h\) and \(4h-1\).
There are \(n\) sites in each pair of tracks, so
\(\operatorname{tr}G=24nh\). The exact lowest Ritz eigenvalue is
\[
       \lambda_1=s h(24n+2)-\frac{8h}{5}(6s+1).                \tag{4}
\]
For any centered integer box, \(3s=R(R+1)\) is integral.
Both terms in (4) are therefore integers when \(15\mid h\).
The actual threshold algorithm consequently reaches a positive
semidefinite singular matrix at \(U=\lambda_1\), and **every**
permitted rational kernel vector is an exact minimizing amplitude.
By (3), it depends homogeneously only on the first pair of tracks.

This gives a support obstruction, independent of the extraction
rule. Every true minimum has zero first-pair component and hence
has amplitude zero. Any final word with positive \(p^2\)-mass
has a nonzero first-pair component and costs at least \(2h\).
This covers both prescribed extraction methods, every coordinate
order, every kernel tie, and direct sampling from the amplitude.
It is not necessary to show that bisection sets the second pair
to zero.

Coordinate gcd division and rotation preserve a nonzero first-pair
component. So does every nonzero scalar multiple in the returned
\(K\)-line, including any word obtained by exact optimization of
that line. Retaining the written incumbent \(4h\) does not help.
The final approximation ratio remains at least \(h\), arbitrarily
large even at fixed dyadic degree. No rescaling of the Gram is
needed to obtain the integer threshold.
The true minima have unit module content. The failure therefore
persists after primitive normalization of both the input Gram
and the returned word.

For coordinate-ratio extraction the second pair is actually zero,
giving the stronger span statement above. Bisection can retain
nonzero second-pair components: the argument about its single
returned line does not extend to the joint span of many outputs.
The obstruction also does not cover higher trial degree, adaptive
rebasing, alternative incumbents, or operations which leave the
support of the chosen amplitude.

## Failure in a presentation of every input

The [all-class construction](ALL_CLASS_RITZ_PRESENTATIONS.md) passes a
separate read-only audit. For every integral marked input of dimension
at least two and binary cap \(T\), polynomial-bit unimodular changes
preserve the lattice and all its intrinsic minima while defeating the
specified degree-one extractor. This includes nonprincipal and
high-normalized-minimum inputs. The audited primary's SHA-256 was
fb2f6de95a2c06b1ddf5727fd0a26578277fec91a5e33f5bdeccb78edd7759c5.
No numerical replay was duplicated.

The first shear \(I+bvt^t\), with \(t^tv=0\), makes all coordinates
of every affordable nonzero word nonzero. Bounds on the singular values
of scalar-orbit maps also make every nonzero integral ring multiple
of each resulting column longer than the cap. Irreducibility makes
those maps injective; traces of their positive Gram matrices and
inverses price the bounds in polynomial bit complexity.

The final planar block has columns \((a,1)\) and \((2a+1,2)\).
Its normalized linear moment pencil tends to the stated rank-two
limit, whose least eigenvalue is simple and has gap greater than two.
The perturbation includes integer-threshold rounding and controls
every permitted rational amplitude, uniformly after fixing nuisance
coordinates. Finite grid coupling and the coarse bisection endpoints
preserve the frozen table's strict signs. Later refinements keep the
first pin inside its certified interval, without accumulating an
error for every bit. Thus \(|x_1+2x_2|>R/8\).

The physical estimate explicitly survives gcd division. For prehidden
columns \(c_j\), multiplier \(z\ne0\), and coordinate gcd \(d\le R\),
the output length after both operations is at least
\[
 \frac{R}{d}
 \left[(a/8-1)s_{c_1}-(D+1)\max_j S_{c_j}\right]\|z\|_2
 >\sqrt T .
\]
The positive bracket absorbs all nuisance coordinates. The fallback
columns satisfy their own orbit bounds. Saturation to a full field-line
intersection is a different operation from these integral multiples.

The conclusion requires the implemented lower-half preference,
sequential completion of each coordinate, and the cheapest written
column as incumbent. It covers every coordinate permutation.
It does not cover interleaved active-coordinate bits, an independently
supplied short incumbent, higher degree, metric-aware rebasing, or
joint optimization of several outputs. This is a same-lattice failure
of an actual extraction rule, not a lower bound for unrestricted SVP.

## Adaptive rebasing: priced rounds, no stopping certificate

The [rebasing wrapper](PRICED_RITZ_REBASING.md) also passes audit.
After initial \(3/4\)-LLL, \(B_0\le2^{D-1}\mu\). Accept an extracted
primitive word only for a relative energy decrease of at least
\(\varepsilon\); complete it as the first column and run LLL again.
The first column never increases in length during LLL, so every
accepted improvement survives. This gives at most
\[
 1+\left\lfloor\frac{(D-1)\log2}{-\log(1-\varepsilon)}\right\rfloor
\]
extractor calls. Integral leading Gram determinants and the LLL
Gram–Schmidt inequalities bound every reduced column and the total
basis change in polynomially many bits of the original input.
Logarithmic trial degree and inverse-polynomial \(\varepsilon\)
therefore retain quasipolynomial total cost.

This wrapper tests actual vectors. Its failed acceptance test is
not a lower bound on lattice energies. Nor may one replace that
test by an unproved mean-improvement assertion: the
[degree-one incumbent bound](DEGREE_ONE_RITZ_INCUMBENT_BOUND.md)
shows that every such mean exceeds the cheapest column in dimension
at least six, in every basis. Conditional extraction can beat its
mean, so that bound does not prove failure of the wrapper.
Accepting every arbitrarily small strict improvement instead has
no polynomial iteration bound in these arguments.

## LLL preprocessing and transfer from an arbitrary source

The [reduced-cube construction](LLL_REDUCED_CUBE_RITZ.md) supplies
a frozen integral unimodular seed of dimension 128. Its Gram \(H\)
has minimum diagonal 163, maximum diagonal 453, first and last
Gram–Schmidt squared lengths 207 and \(1/218\), strict size
coefficients below \(1/2\), and adjacent Lovász ratios above
\(0.998788\). The seed was verified by the producing team.
This audit inspected the fraction-free verifier and its interpretation
of the size and Lovász tests; it did not repeat that finite computation.

There is also an arbitrary-source transfer. First reduce the source
Gram \(G_s\) at parameter \(0.99\). For \(N=128^k\), form
\[
                         G_c=G_s\otimes H^{\otimes k}.
\]
The source index must be the slow index and the seed indices the
fast indices. Inner steps obey the seed tests. At a source-index
carry the bare squared pivot ratio is at least
\[
                     (0.99-1/4)(207\cdot218)^k>1
\]
for \(k\ge1\). Intermediate seed carries have the same argument.
All size coefficients have absolute value at most \(1/2\).
Source coefficients equal to \(1/2\) can persist: the transfer has
strict Lovász gaps but need not have strict size gaps. To conclude
that preprocessing leaves it unchanged, use the standard tie-stable
rule that size-reduces only when the absolute coefficient exceeds
\(1/2\). The reverse tensor order has no such uniform carry proof.

This is scalar extension, not a same-lattice change of presentation.
Before the unimodular tensor seed, \(G_s\otimes I_N\) is an
orthogonal sum of \(N\) source copies. Thus its minimum is \(\mu_s\),
and every minimum has exactly one nonzero source block.
The extended marking shifts the fast extension index and applies
the original \(J_s\) at wraparound. It satisfies
\(J_{\mathrm{ext}}^N=J_s\otimes I_N\), so field degree multiplies
by \(N\) and ring rank stays fixed. The extension alone also
preserves squared determinant scale. The seed changes no intrinsic
metric invariant, but its cheapest column costs \(163^k B_s\).

Put \(M=\max\operatorname{diag}G_c\), choose integral \(h>M\), and
append two coefficient tracks with interleaved Gram pairs
\[
                       h\begin{pmatrix}20&9\\9&20\end{pmatrix}.
\]
They pass the LLL tests: size coefficient \(9/20\), pivots \(20h\)
and \(319h/20\), within-pair Lovász ratio one, and between-pair
bare ratio \(400/319\). The preceding cheap pivot is at most \(M\).
These tracks have true squared minimum \(20h\).

For \(s=R(R+1)/3\), their shifted moment eigenvalue is
\(-2h-4h/s\), strictly below the cheap block's lower bound
\(-3M/2\). Multiplying the whole Gram by 15 makes the least
variational value
\[
                15s\operatorname{tr}G-30hs-60h
\]
integral. Every admissible threshold amplitude therefore lies in
the antisymmetric expensive-track eigenspace. Positive-mass
extraction and gcd division leave a nonzero expensive component.
The implementation consequently retains its cheapest column,
of energy \(15\cdot163^k B_s\), against minimum \(15\mu_s\).

Thus the degree-one, fractional-improvement wrapper stops after
its first call on these reduced presentations. All coordinate
orders and threshold witnesses are covered. The transfer is
polynomial in its written output size and starts from arbitrary
source rank, class and metric. It does not establish hardness
of these outputs. Orthogonal decomposition exposes the source,
and the full marking can support other operations. In particular,
optimizing the saturated field line of the retained cheap column
is not excluded; in the unary cube that line already contains
a true minimum. No integral-multiple guarantee for that retained
column is being imported from the separate same-lattice construction.

## Logarithmic degree, and an explicit safe escape

The [source-transfer note](REDUCED_RITZ_SOURCE_TRANSFER.md) also
passes the parity and stationarity audit for \(1\le k\le10^{-7}N\).
One added track has \(m=N/4\) independent sites with Gram
\(F=3I+J_4+J_4^t\). For a normalized least even polynomial \(p\)
of degree \(d=k-1\), product orthogonal polynomials give
\(\sum_i\|(1-\Pi_i)p\|^2\le d\). Finite-grid reduction preserves
degree and parity. For a suitable site, \(q=\Pi_i p\ne0\), and
variational stationarity gives
\[
 \frac{\langle q,Hq\rangle}{\|q\|^2}-\lambda_e
 =-\frac{\langle q,h_i(p-q)\rangle}{\|q\|^2}
 \le20R^2\sqrt{\frac{d}{m-d}}.
\]
Other sites have zero cross pairing by independence. Multiplication
by the vacated site's linear form \((1,-1,0,1)\) flips parity and
lowers its energy by \(4s/15+3/5\ge4R^2/45\). The net decrease
exceeds \(R^2/16\) in the stated range.

Scale the added track by \(L=32(1+\sum_{ij}|C_{ij}|)\).
The expensive-even sector of the globally odd trial space has
conditional expensive degree at most \(k-1\). The pure
expensive-odd competitor beats its minimum by more than one,
including the cheap mean cost. Both moment matrices split by
expensive parity. At the integer ceiling the even block is
positive definite, so the implementation's parity-pure symmetric
elimination returns an expensive-odd witness. Positive-mass
extraction and gcd division cannot remove that component; the
program retains its cheap column incumbent. This covers
logarithmic degree and all extraction orders for that witness rule.
Arbitrary nonoptimal rational witnesses can mix parity sectors
and are not covered.

There is a simple, input-only repair of this particular padding.
Since \(F^{-1}\) has diagonal \(3/7\), every added coordinate has
\[
           B(G^{-1})_{ii}=\frac{3B}{7L}<1
\]
at the cheapest-column cap \(B\). Cauchy–Schwarz therefore forces
that coordinate to be zero for every affordable integer word.
Deleting the added coordinates retains the entire affordable ball.
The [marked kernel operation](CAP_SAFE_MARKED_KERNEL.md) intersects
these equations with their \(J\)-translates and computes the
saturated integer kernel, preserving the ring action as well.
This is a polynomial-bit operation and requires no supplied chart.
Taking all forced-zero rows can also remove further cheap
directions; it still retains every affordable word.

Thus the construction defeats the uniform-box implementation and
its LLL-only restart wrapper, but does not defeat this cap-safe
preprocessing. On an irreducible rank-one input with a nonempty
affordable ball there are no such zero coordinates: one affordable
scalar orbit already spans the entire rational space. The
remaining source optimization is unpriced. No numerical replay
was duplicated.

## The rectangular implementation with every radius positive

The [rectangular follow-up](RECTANGULAR_RITZ_SEARCH.md) checks for
the implemented per-axis repair as well. This is a new cubic family,
not a statement that the preceding zero-radius pruning was unsafe.
Its rank is two, field degree \(N=2^{24u+2}\), and \(u\ge20\).
It has true minimum one and column incumbent
\(b=163^{\lfloor u/10\rfloor}\). Both tracks have positive Cauchy
radii. The written expensive blocks must be ordered as
\(F\otimes H^{\otimes u}\), with seed indices fastest. The reversed
order does not inherit the asserted LLL bound; the primary now
uses the valid order.

For the quoted seed constants
\[
 P=25777903936,\qquad V=4378094713014499758384<9P^2,
\]
the worst quartet has equal radii and an odd-amplitude gain at
least \(bP^u/105\). Its tensor block has energy variance at most
\[
                         \frac{352}{49}b^2 V^u.
\]
This follows from independent centered uniform coordinates,
negative fourth cumulants, and \(\operatorname{tr}(F^2)=44\).
The weaker bound using a block's maximum energy would not
establish the claimed square-root degree range.

The standard-deviation substitution in the stationarity argument
is legitimate. If \(q\) is independent of the averaged block and
\(r=p-q\) has zero mean there, subtracting the block's energy mean
leaves the cross pairing unchanged, and
\[
 \|q(Y-\mathbb EY)\|_2=\|q\|_2\operatorname{sd}(Y).
\]
There are \(t=2^{17u}\) independent expensive blocks. For
\(k\le\sqrt N\), the resulting loss divided by \(bP^u\) is at most
\(6(3/\sqrt{32})^u<1/210\). The cheap uniform mean costs at most
\(bNP^{\lfloor u/10\rfloor}\), with
\(NP^{\lfloor u/10\rfloor-u}<4\,2^{-6u}\). Thus the parity gap
still exceeds the integer-threshold rounding error. The same
block-preserving witness and positive-mass argument forces the
rectangular implementation to retain \(b\), for every trial degree
in this range. In particular it covers logarithmic degrees.

This audit inspected the updated rectangle and monomial code,
the seed verifier, and the proof. It independently checked the
quoted integer inequality and the uniform parameter bounds; it
did not rerun the seed computation or the finite search controls.
The enormous asymptotic matrices were not generated.

No zero-radius coordinate or ordinary largest-index prefix
cutoff removes this new padding. Nevertheless its physical lattice
is an orthogonal sum of cubes and four-dimensional pieces.
The repository's decomposition and exact small-dimensional
algorithms solve it. This is a failure of the specified
LLL-plus-rectangular-Ritz pipeline and its witness selection,
not of arbitrary preprocessing or unrestricted marked SVP.

## Outcome

This is a fully priced classical operation on arbitrary input,
using established polynomial-density machinery. Its universal
expectation bound is insufficient for exact SVP. The degree-one
integer-threshold implementation has an explicit surviving failure,
including both extraction rules and the stated postprocessing.
The later parity construction also defeats the rectangular
implementation at logarithmic degree, with the precise witness
and preprocessing qualifications above.
The unrestricted problem still requires a minimum-acquisition
guarantee for the actual output operation, with all preparation,
precision and extraction costs included. Published manuscripts
are unchanged.
