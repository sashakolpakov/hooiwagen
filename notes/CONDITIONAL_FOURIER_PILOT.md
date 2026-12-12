# Completing a tower block without measuring the shared residue

Let \(y\) denote the prepared coordinates and \(z\) the block still to be filled. A Fourier transform on that block enforces the original prime check. Every \(y\) gets a normalized conditional state, including values whose required residue is rare among short \(z\)'s.

## The conditional state

On an \(m\)-dimensional block write \(h\cdot z=s(y)\pmod p\), with \(h\ne0\bmod p\). Optionally impose \(z\bmod q\in a(y)+C^\perp\), where \(q\ne p\) is prime and \(C\subseteq\mathbb F_q^m\) is an input-given code of dimension \(r\). Take \(G=(\mathbb Z/N)^m\) with \(N\) a multiple of \(p\) and, when used, \(q\). Enlarge it to contain the affordable physical ball in centered coordinates. Use the subgroup

\[
 H=\{(N/p)t h+(N/q)c:t\in\mathbb F_p,\ c\in C\}\subseteq G .
\]

Omit the unused term when \(r=0\). Coprimality gives \(|H|=p q^r\). Choose a normalized, preparable offset state \(\psi\) supported on \(E\subseteq G\). Suppose \(u\in H,e\in E\) can be recovered uniquely from \(g=u+e\). Prepare uniform \(t,c\), apply the phase \(\exp(2\pi i(ts(y)/p+c\cdot a(y)/q))\), prepare the offsets and add in \(G\). Recover and erase the labels to leave \(g\) alongside the original \(y\). Apply the Fourier transform with negative exponent to \(g\). The conditional amplitude at \(z\) is

\[
 \sqrt{|H|}\,\widehat\psi(z)\,
 {\bf 1}\{h\cdot z=s(y)\bmod p,\ z\bmod q\in a(y)+C^\perp\},
\]

with Fourier normalization \(N^{-m/2}\). This follows by character orthogonality on \(H\). The state has norm one for each \(y\) since the translates of \(E\) are disjoint. A superposition \(\sum_y\alpha_y|y\rangle\) keeps its marginal probabilities, and the full state stays pure. Centering \(z\) mod \(N\) preserves the congruences. Budget the finite gate and decoding errors.

For lists of at most \(L\) preimages at every \(g\), convert the preimage into its index in a complete sorted list. Project the index onto its uniform state on \(L\) slots. On this flag the displayed amplitude is divided by \(\sqrt L\). Its norm can now depend on \(y\). Charge the list algorithm and the flag probability.

## A decodable cube from the input

For a complete lower conductor block, assume \(C\) is stable under signed rotation when used. Then \(M=\mathbb Z^m+H/N\) has determinant \(|H|^{-1}\) and minimum normalized determinant \(\delta=|H|^{-1/m}\) by rank-one semistability. Theorem B(a) with parameter three uniquely decodes offsets of Euclidean norm below \(N\delta/3\). Decode \(g/N\), recover the lattice point mod \(\mathbb Z^m\), and read its coprime \(H\) coordinates. Recheck the offset. Reversible amplification, copying the unique verified value and reversing the computation account for bounded decoding error. Any certified translation decoder for the chosen window can be used. [Rank-one semistability](HN_LINE_EXPOSURE.md) · [Theorem B(a)](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

Take a uniform cube \(E=[-l,l]^m\) of side \(b=2l+1\), with \(\sqrt m\,l<N\delta/3\). For a compatible word the conditional probability is

\[
 |H|(b/N)^m \prod_i
 \left(\frac{\sin(\pi b z_i/N)}{b\sin(\pi z_i/N)}\right)^2 .
\]

Use the limiting ratio one at a zero coordinate. If \(b\sqrt{B_I}/N\le 1/2\), all factors in the amplitude are positive for \(\|z\|^2\le B_I\). The inequalities \(\sin t/t\ge1-t^2/6\) and \(\prod(1-u_i)\ge1-\sum u_i\) give the common probability floor

\[
 \rho=|H|(b/N)^m
 \left(1-\frac{10 b^2 B_I}{6N^2}\right)^2 .
\]

For example put \(u=\min(\delta/(8\sqrt m),1/(8\sqrt{\max(1,B_I)}))\), enlarge \(N\) until \(uN\ge2\), and take \(l=\lfloor uN\rfloor\). The radius and positivity tests hold, and \(\rho\ge[c/\max(\sqrt m,\delta\sqrt{\max(1,B_I)})]^m\) for an absolute \(c>0\). This is inverse quasipolynomial for polylogarithmic \(m\) and polynomial \(B_I\).

On an affordable pair compute its amplitude and rotate a flag with amplitude \(\sqrt\rho\) divided by that positive value. Erase the arithmetic. Each flagged completion now has amplitude \(\sqrt\rho\,\alpha_y\), to the allocated synthesis accuracy. If \(M_y\) counts shortest compatible completions, the unconditional probability of a shortest word on this flag is \(\rho\sum_y|\alpha_y|^2 M_y\) in the ideal circuit. A uniform payload gives a uniform flagged state on all affordable pairs, even when the completion counts differ. Fixed-point amplification can raise the conditional success probability on every feasible payload whose flag weight exceeds a known bound. The initial mass of payloads admitting a completion still enters the total cost.

## Filling a complete fundamental region

The construction applies to any full-rank integer lattice \(L\subseteq\mathbb Z^m\), a requested coset \(z_0+L\) in \(\mathbb Z^m\), and a positive definite rational energy matrix \(G_0\). For a native block \(L\) is the kernel of its checks and the payload specifies its coset. For the full integral \((G,J)\) input one can take \(L=\mathbb Z^m,\ z_0=0,\ G_0=G\) in the supplied basis. This prepares the whole word with no exterior payload. An input-derived change of basis must also transform the energy and the checks.

Let \(M=L^*\) under the ordinary coordinate pairing, so \(H=M/\mathbb Z^m\) is finite. From a rational basis \(b_i\) of \(M\) compute its Gram–Schmidt vectors \(g_i\) in the metric \(G_0^{-1}\). Write \(b_i=\sum_{j\le i}\mu_{ij}g_j\), with \(\mu_{ii}=1\). Choose a positive integer \(W\) clearing every denominator of \(\mu\) and large enough that

\[
 W>2\max_i \sqrt{B\,g_i^\top G_0^{-1}g_i}
\]

for the input cap \(B\). Put \(L_0=\sum_i\mathbb Z\,g_i/W\). In these coordinates the basis of \(M\) is triangular with diagonal \(W\). Thus \(L_0/M\) has a unique representative \(e=\sum_i k_i g_i/W\), \(0\le k_i<W\). Back substitution recovers the representative and the element of \(H\) from their sum in \(L_0/\mathbb Z^m\). The group has \(|H|W^m\) elements. Its Smith coordinates, the generators, and \(W\) have polynomial bit length for a polynomial-bit basis. Arithmetic and the finite Fourier transform to specified precision use that bit length.

Prepare a uniform element \(u\in H\) with phase \(\exp(2\pi i\langle u,z_0\rangle)\) and an independent amplitude on the \(k_i\). Add and erase their labels by triangular division. Fourier transformation enforces \(z-z_0\in L\) on the dual grid \(\mathbb Z^m/L_0^*\). Every compatible payload gets a normalized completion. For \(z^\top G_0 z\le B\), the centered readings \(\beta_i=\langle g_i,z\rangle\bmod W\) equal the actual rational readings by Cauchy–Schwarz. Solving this linear system recovers the physical vector. Use the same centering convention on other classes and check the original energy and congruences. The choice of \(W\) prevents two affordable words from sharing a label.

With uniform \(k_i\), the conditional probability of a compatible class is the product of squared normalized geometric sums at its readings. There is no volume prefactor. A tilt removes the zeros of those factors. Give \(k_i\) amplitude proportional to \(\exp(\tau k_i/W)\), \(0<\tau\le1\). Each coordinate contributes squared magnitude

\[
 |A_\tau(\beta)|^2 =
 \frac{\left|\sum_{k=0}^{W-1}e^{(\tau-2\pi i\beta)k/W}\right|^2}
 {W\sum_{k=0}^{W-1}e^{2\tau k/W}} .
\]

Interval bisection using geometric sums prepares the one-dimensional amplitudes. Applying phase \(\exp(2\pi i\langle v,e\rangle)\) for a computable center \(v\) replaces \(\beta_i\) by \(\langle g_i,z-v\rangle\) in the factors.

For \(|\beta|\le1/4\), centering the phases of the geometric sum bounds its squared magnitude below by \(|A_\tau(0)|^2\cos^2(\pi\beta)\). Hoeffding's bound applied to \(k/W\) uniform on the grid gives \(|A_\tau(0)|^2\ge e^{-\tau^2/2}\). For any real \(\beta\), the numerator of the closed geometric sum has magnitude at least \(e^\tau-1\), while \(|e^{(\tau-2\pi i\beta)/W}-1|\le e^{\tau/W}(\tau+2\pi|\beta|)/W\). Hence

\[
 |A_\tau(\beta)|\ge e^{-2\tau}\frac{\tau}{\tau+2\pi|\beta|}.
\]

Write \(K=\sum_i\langle g_i,z-v\rangle^2\). At most \(16K\) factors have \(|\beta_i|>1/4\), and on those sites \(\sum\log(1+|\beta_i|)=O(K)\). With \(\tau=1/\sqrt m\), every particular compatible completion has conditional probability at least

\[
 \exp[-O(1+K\log(2m))].
\]

For the whole word at center zero, dual orthogonality gives \(K\le B\max_i(g_i^\top G_0^{-1}g_i)\), which is computable from the input. A stronger bound on a single minimum also suffices for hitting that minimum.

## Predicting the next reading inside the state

Triangularity also gives a sequential preparation. Given earlier centered readings \(\beta_1,\ldots,\beta_{i-1}\), the next reading modulo \(W\) belongs to the \(W\)-point shifted integer grid with fractional part

\[
 \alpha_i=\langle b_i,z_0\rangle-\sum_{j<i}\mu_{ij}\beta_j\bmod 1 .
\]

These equations say precisely \(z-z_0\in M^*=L\). Replacing an earlier reading by a multiple-\(W\) translate leaves the fractional part fixed. Each complete sequence on the shifted grids gives a unique physical class by linear solution. At step \(i\) a length-\(W\) transform of the tilted register, with phase ramp for \(\alpha_i-\widehat\beta_i\) and negative Fourier exponent, puts probability \(|A_\tau(\beta_i-\widehat\beta_i)|^2\) on each reading. Here \(\widehat\beta_i\) is any efficiently computable function of the prefix and the input. The local probabilities sum to one for every prefix by unitarity. Keeping the earlier readings as controls and uncomputing the predictable data gives the joint physical state. Budget the total synthesis error relative to the desired success probability.

For example, choose \(d\) polynomial-bit rational features of each prefix. Suppose along one minimum's path some unknown linear combination predicts the next centered reading exactly at all but \(s\) positions. Keep a basis of feature rows and their observed readings since the last restart. At an independent row predict zero and store the observation. At a dependent row predict by interpolation. Restart after a dependent mismatch. Each restart interval contains a distinct exception to the hidden rule. Hence at most \(s\) restarts occur and the number of prediction errors is at most \(d(s+1)+s\). Guesses may be clipped to the input bounds on affordable readings, with restart decisions made using the unclipped prediction. This caps each error magnitude by twice the corresponding bound. Rational interpolation has polynomial bit cost for features and readings of polynomial bit length.

With \(t\) errors of magnitude at most \(U\), the factor bounds at \(\tau=1/\sqrt m\) give negative log probability \(O(1+t\log(2m(1+U)))\). The argument charges errors once across the complete word. The preparation uses the observed prefix alone to form its predictions and decide when to restart. For \(t\) and \(\log(2+U)\) polylogarithmic in input size this gives inverse-quasipolynomial probability on a minimum. Evaluation of the original energy verifies any output below a trial cap. A uniform bound on prediction cost for at least one minimum, or a way to turn a failed prediction bound into preserving cuts of bounded total cost, remains open.

### Clipping the next coordinate to its exact energy window

There is also a direct state with an input-chosen window at every step. After a centered prefix, compute the residual budget \(R=B-\sum_{j<i}\beta_j^2/\ell_j^2\), where \(\ell_j^2=g_j^\top G_0^{-1}g_j\). The allowed next readings lie among the points of \(\alpha_i+\mathbb Z\) in \([-\ell_i\sqrt R,\ell_i\sqrt R]\). This entire interval is the exact projected real-energy test. Rational comparisons determine its integer endpoints. An empty interval produces a failure flag. A singleton is forced. For multiple points, let \(b\) be the point nearest the prefix prediction with a fixed tie rule.

For \(m\ge2\), put probability \(1-1/m\) on \(b\). Distribute the remaining probability over the other readings proportionally to \(1/(j(j+1))\), where \(j\) is their integer distance from \(b\). There are at most two points at any distance, and the sums on either side telescope. Thus prefix probabilities and reversible interval bisection need only arithmetic polynomial in the input bit length and requested precision. The \(m=1\) case is a single affine solve. This procedure has unit conditional norm on every nonempty interval. An unextendable sampled prefix can still fail later.

For one affordable word let \(I\) consist of the sites where its reading differs from \(b\) in a nonsingleton window, with integer distances \(j_i\). Its path probability is at least

\[
 \tfrac14\prod_{i\in I}\frac{1}{2m\,j_i(j_i+1)} .
\]

Indeed all the preferred decisions together contribute a factor of at least \((1-1/m)^m\ge1/4\), and the total unnormalized tail weight is at most two. This estimate applies also to a prefix handed to an exact leaf. Many nonzero or large physical coordinates may be forced by previous coordinates. Only deviations within the computed interval enter this product. For a rational forecast, nearest-point selection also allows errors strictly below half a grid step at no additional cost. This distribution and the Fourier distribution are separately normalized preparations.

For the zero forecast there is a polynomial-time input test of the **total** probability loss across the visited coordinates. In a nonempty symmetric energy window the preferred reading has magnitude at most \(1/2\). A deviation of integer distance \(2^k\le j<2^{k+1}\) consumes at least \(c_{ik}=(2^k-1/2)^2/\ell_i^2\) energy. Its negative binary log probability is at most \(v_k=\lceil\log_2(2m)\rceil+2(k+1)\). Include all \(k\ge0\) for which \(c_{ik}\le B\), and maximize

\[
 \sum_{i,k}v_k x_{ik},\qquad x_{ik}\ge0,\quad
 \sum_k x_{ik}\le1,\quad \sum_{i,k}c_{ik}x_{ik}\le B .
\]

The rational linear program has polynomially many variables in the bit length of the input. Each affordable path supplies a feasible zero-one point by recording its actual deviations. If the optimum is \(V\), every affordable prefix on those coordinates has probability at least \(2^{-V}/4\). A large Gram–Schmidt length now contributes only through the digit distances and budget actually allowed. The same budget covers all sampled levels.

For the unshifted original lattice, the scalar symmetry gives a test requiring only one good rotation. Take an input-chosen linear forecast \(a_i^\top z\) computable from preceding readings, with \(a_i\) in their rational span. Put \(u_i=g_i-a_i\) and form the exact rational matrices

\[
 D_i=\frac1{|\langle J\rangle|}\sum_{j=0}^{|\langle J\rangle|-1}
 (J^j)^\top u_i u_i^\top J^j.
\]

A deviation of distance \(j_i\) from the closest allowed reading to this forecast implies \(|u_i^\top z|\ge j_i-1/2\). Clipping at a window endpoint preserves this inequality. Choose nonnegative rational \(w_i\) with \(\sum_i w_iD_i\preceq G_0\) and check that matrix inequality exactly. For every orbit of an affordable \(z\), average its deviation indicators to obtain \(x_{ik}\) with
\(\sum_{ik}w_i(2^k-1/2)^2x_{ik}\le B\). Only include bins physically possible on the grid, up to \(j_i<W\). The energy constraint of the previous program can be used simultaneously for the zero forecast. Each additional verified weight vector supplies another valid inequality on the same averages. For instance, obtain an individual constraint for every nonzero row by rational bisection on \(D_i\preceq c_iG_0\), using a positive upper endpoint within a factor two of the least valid value, and take \(w_i=1/c_i\) on that row. All endpoints and comparisons require polynomial bit cost. The LP optimum bounds the **mean** negative log probability on the orbit up to the additive two bits. Consequently at least one rotation of any minimum has a prefix of probability \(\ge2^{-V}/4\). All basis choices, forecasts and matrix tests use the input. The scalar order is \(2n\) for the native action. This test gives an upper bound that can still be large on a particular input.

## Finishing a prefix by exact lattice search

Stop the sequential preparation after \(m-h\) readings. Impose their centered values as rational linear equalities on \(z_0+L\) and compute the integer fiber by normal form. It has rank \(h\) when nonempty. Minimize the original quadratic form on that fiber by exact closest-vector search after projecting the affine origin into the direction space. If the fiber contains zero and a nonzero word is required, solve its homogeneous shortest-vector problem instead. An empty nonzero set receives a failure flag. These exact [affine lattice solves](MULTIPLICATIVE_TOWER_CUTS.md) have cost \(2^{O(h^2)}\operatorname{poly}(S)\) at input bit size \(S\). They may be run after sampling the prefix. A reversible implementation keeps the prefix and returns a deterministically tie-broken minimizing completion.

Let \(\ell_i^2=g_i^\top G_0^{-1}g_i\). Dual orthogonality gives \(z^\top G_0z=\sum_i\beta_i^2/\ell_i^2\). For every affordable word the zero forecast with register tilt \(\tau=1/\sqrt m\) satisfies

\[
 \sum_{i\le m-h}\beta_i^2\le K_h,\qquad K_h=B\max_{i\le m-h}\ell_i^2 .
\]

Use \(K_m=0\) for the empty prefix. The prefix of any shortest word under the cap is sampled with probability at least \(\exp[-O(1+K_h\log(2m))]\). Its exact completion therefore returns a minimum. One can test every allowed cut depth on the ordered input basis and compute \(K_h\) before preparing the state. Polylogarithmic \(h\) and \(K_h\) give quasipolynomial total time for bounded-error recovery. This criterion places no bound on the sizes of individual affordable readings in the tail. The prediction-error bound gives a second sufficient condition when the energy estimate is large.

## Two native measurements

On \((n,p,\omega)=(8,3217,279)\), native basis reduction gives cap 12. Start uniformly on the 761 odd payloads through this cap. The independent physical audit finds 16 words at energy 11 and 16 at energy 12. Every minimum uses both halves. The uniform full tile gives unconditional minimum probability \(0.0155308628271\). The cube gives \(0.000254847596\). After flattening the full tile through cap 12 and excluding zero, its flag probability is \(0.01752815451\), and half of the flagged words have minimum energy. Exact nearest-plane completion attains \(16/761\) here.

On \((8,113,35)\), nearest-plane completion misses four of the 32 minima at their respective payloads. The full tile gives those four an unconditional probability of \(0.00752153796\) and gives all minima together \(0.11113671863\). Nearest-plane completion has the larger total, \(28/137\). Both numerical comparisons use the uniform full tile. The tilt and adaptive predictors have the separate bounds above. A direct adaptive transform on ten rational cosets in the metric with Gram rows (2,1) and (1,3) checks 2,880 output labels at width 12. All affordable test points through energy five are recovered. The largest squared-norm discrepancy is below 1.6×10⁻¹⁵. The large native grid is audited by the product formula. [Reproducible finite calculations](../code/experiments/conditional_fourier_pilot.py)
