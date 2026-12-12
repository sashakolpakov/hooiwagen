# A second conductor line from two native anchors

Two native vectors can determine a third conductor line by solving two linear equations over the field one level farther down the tower. The construction uses the input anchors and field arithmetic alone. On the degree-64 input with prime 70913, none of the 127 original anchor lines contains a shortest word. Exactly two ordered anchor pairs give a new line containing one. A separate eight-prime validation panel had six inputs with minimum four, and all six were solved on the full line of a single anchor. [Exact standalone replay](../code/experiments/two_anchor_subline_renewal.py) · [Original anchor search and first panel](NATIVE_INTERSECTION_FOLD.md)

## Construction

Let \(K/F/E\) be successive quadratic field extensions. Choose \(X\in K\setminus F\) with \(X^2=Y\in F\). In coordinates \(x=x_0+Xx_1\) define \([x,z]=x_0z_1-x_1z_0\in F\). For \(F\)-independent \(v,w\in K\), the nonzero vectors of \(Ev+Ew\) determine a projective \(E\)-subline of the projective line over \(F\). This means that its points are the actual \(F\)-lines \(Fv\) and \(F(tv+w)\) for \(t\in E\).

Use the two sublines given by \((v,w)\) and \((v,Xw)\). They share \(Fv\). To find any further common line, put

\[
 A=[v,Xw],\qquad B=[v,w],\qquad C=[w,Xw].
\]

Then \([tv+w,sv+Xw]=0\) is the equation \(tA-sB=-C\), with \(t,s\in E\). Write \(A=A_0+YA_1\) and similarly for \(B,C\), using an \(E\)-basis \(1,Y\) of \(F\). More generally one can use any written basis. Set

\[
 d=A_0B_1-A_1B_0,\qquad u=B_0C_1-B_1C_0.
\]

When \(d\ne0\), both sublines are defined by independent pairs and their unique second point is

\[
                      Fg,\qquad g=uv+dw.
\]

Indeed \(t=u/d\) is the unique solution for the first parameter. The equation also gives the second parameter \(s\). Since \([v,w]\ne0\), this new point differs from \(Fv\). The algorithm discards singular pairs. In particular, coincident sublines would supply no distinguished second point.

Given a pool of \(N\) anchors, testing its ordered pairs costs \(O(N^2)\) operations of polynomial bit complexity in the field presentation and anchor heights for this explicit tower. Each regular pair defines one input-computed \(F\)-line. On an original ideal \(P\), the child is the saturated lattice \(P\cap Fg\), computable by rational linear algebra and integer lattice intersection. Its metric is the restriction of the original metric. The scalar in \(Fg\) remains free. The array of lines is available before choosing a target energy. At a given cap, if a minimizing line belongs to both sublines of a regular pair, this construction includes its exact child, either as \(Fv\) or as \(Fg\). A full recursion still requires coverage and affordable child pricing at the ensuing levels.

## Pricing a sparse component at arbitrary height

Suppose a minimizing word on a listed mixed line has one field component supported on at most \(k\) power-basis coordinates. Its coefficients and squared energy may be arbitrarily large. Enumerate the support and the choice of component. For \(g_0g_1\ne0\), either coordinate projection is injective on \(Fg\). Therefore the intersection of \(P\cap Fg\) with the selected rational coordinate space has ordinary rank at most \(k\). Compute its basis by integer linear algebra. The same argument applies to any supplied rational component space of dimension \(k\). A pure line requires a constraint on its nonzero component.

In each positive-rank intersection, LLL followed by Gram–Schmidt enumeration gives its exact minimum. For an LLL basis with parameter \(3/4\), the \(i\)-th Gram–Schmidt length is at least \(2^{-(i-1)/2}\|b_1\|\). At radius \(\|b_1\|\), each backwards enumeration interval has at most \(1+2^{1+(i-1)/2}\) integer choices. The total is \(2^{O(k^2)}\), with polynomial bit complexity per node in the written basis and metric. Thus, across a pool of \(N\) anchors, the entire sparse-component branch costs

\[
 O(N^2+N)\,2^{O(k^2)}
 \left(\sum_{h=0}^k\binom{[F:\mathbb Q]}h\right)
 \operatorname{poly}(\text{input size}).
\]

This is quasipolynomial for quasipolynomial \(N\) and polylogarithmic \(k\), including when the energy is large. Its hypothesis concerns membership in an acquired line and support of one component. The finite replay below uses a faster lookup specialized to squared energy four.

## Degree-64 pricing

Here \(K=\mathbb Q(\zeta_{128})\), \(X=\zeta_{128}\), \(Y=X^2\), \(F=\mathbb Q(Y)\), and \(E=\mathbb Q(Y^2)\). The ideal \(P\) consists of integral words with \(f(\omega)=0\bmod p\). The squared norm is the sum of squared power-basis coefficients. The anchor pool is unchanged from the original search. It retains all native \(v=A(Y)+X(1-Y^d)\) with \(q(A)=4\) and \(1\le d\le16\). Each input requires 575,424 even words for this pass. Every retained anchor has squared norm six.

The replay first prices every \(Fv\) through squared norm four. If no such line succeeds, it tries every ordered anchor pair and prices every nonsingular \(Fg\) through the same cap. To price a line, a mixed word has one component of squared norm at most two. Multiplication of the **whole word** by a signed power of \(Y\) preserves the line, ideal and cost. It makes that component one of the 33 choices \(1\) or \(1\pm Y^j\) for \(1\le j\le16\). Both component orientations are tried. The complementary component has energy at most three. A shared dictionary contains its 41,728 nonzero signed words on one, two or three sites.

For the dictionary filter the replay evaluates at a primitive 64th root in the auxiliary field of order 2,013,265,921. A regular line requires at most 66 modular lookups. Every returned record within budget is checked for original membership. A native record must also pass exact line incidence in characteristic zero. If both coordinates of a line vanish in the auxiliary reading, the replay computes its exact field ratio for the affected orientations. The zero-determinant test for distinct anchors also has an exact fallback. A pure component is covered by a separate degree-32 scan through four, which reuses the grade-four pass and visits the 41,728 smaller words per input. Thus a line failure excludes every original word on that line through this particular cap. The finite pricing cost depends on the cap. The construction of the line itself applies with arbitrary cap.

An independent count fixes one unit digit at site zero, sums signed pairs on the preceding sites, and checks the remaining one or two sites in order. Signed rotations give the unnormalized counts. The replay separately counts words of squared norm five with a magnitude-two digit. This check uses the original 64 sites and takes place after the selector run.

## Results

The first eight primes were the validation panel for the earlier single-division experiment. This refinement was developed after those outcomes were known. The next eight primes were fixed before testing the refined rule. In both panels the rule is successive primes congruent to one modulo 128 and the least positive root of order 128.

| Panel | Prime | Minimum | Original anchors | Successful single lines, counted by anchor | Regular ordered pairs tried | Successful ordered pairs |
|---|---:|---:|---:|---:|---:|---:|
| Earlier | 68737 | 4 | 123 | 2 | 0 | 0 |
| Earlier | 68993 | 5 | 146 | 0 | 21166 | 0 |
| Earlier | 69761 | 5 | 120 | 0 | 14280 | 0 |
| Earlier | 70529 | 4 | 120 | 2 | 0 | 0 |
| Earlier | 70657 | 5 | 129 | 0 | 16510 | 0 |
| Earlier | 70913 | 4 | 127 | 0 | 16002 | 2 |
| Earlier | 71809 | 4 | 125 | 1 | 0 | 0 |
| Earlier | 72577 | 5 | 139 | 0 | 19174 | 0 |
| New | 75521 | 4 | 111 | 1 | 0 | 0 |
| New | 76289 | 5 | 128 | 0 | 16256 | 0 |
| New | 76673 | 5 | 128 | 0 | 16256 | 0 |
| New | 76801 | 4 | 116 | 1 | 0 | 0 |
| New | 77569 | 4 | 118 | 2 | 0 | 0 |
| New | 78593 | 4 | 123 | 1 | 0 | 0 |
| New | 78721 | 4 | 98 | 1 | 0 | 0 |
| New | 78977 | 4 | 130 | 1 | 0 | 0 |

At \((p,\omega)=(70913,376)\) the successful zero-based indices in the fixed anchor order are \((107,122)\) and \((122,107)\). Among all 16,129 ordered pairs, only the 127 diagonal pairs are singular. The single and pair stages together issue 1,062,732 auxiliary-key lookups and check 143 within-budget dictionary records on this input. Both successful pairs give

\[
                        f=1+X(Y^4-Y^{10}-Y^{16}).
\]

It has squared norm four, the replay verifies its original residue and line incidence, and the independent count excludes all smaller costs. At 70529 and 71809 the original division missed the entire first shell, although a saturated single line already contained a shortest word with two nonzero coefficients in each component. All ten inputs in the two panels with a word at energy four have 128 such words. The six eligible inputs in the new panel all succeeded at the first stage, so it supplies independent evidence only for the full single-line price. The uniform acquisition of enough covering lines on growing dense inputs remains open.

Run the replay from the repository root with `python3 experiments/two_anchor_subline_renewal.py` and python-flint installed. It prints the lookup and shortlist sizes for each input and asserts every table row.
