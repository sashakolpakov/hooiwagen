# A priced lower-field certificate, and its coverage limit

Alexander Kolpakov

The [relative denominator descent test](RELATIVE_DENOMINATOR_DESCENT.md) passes independent mathematical and computational-complexity checks. It constructs its child from the input, retains a parent minimum on every accepted input, and does not enumerate the quotient. It does not prove that every input has a small accepted child.

## Computation and prior

For a chosen proper standard subfield, the actual written chart gives
\[
 U=L\cap K_m^r,\quad U_n=R_nU,\quad
 A=\operatorname{Ann}_{R_n}(L/U_n),\quad
 \beta=[K_n:K_m]^{-1}\operatorname{Tr}_{K_n/K_m}H.
\]
The intersection has full lower-field rank: an integer multiple of \(R_n^r\) lies in \(L\). Integer kernels and normal forms compute the intersection, extension and annihilator. The last calculation imposes \(aL\subseteq U_n\) on the \(n\) integer power-basis coordinates of \(a\in R_n\), with polynomially many exact linear membership conditions.

Put \(W=\log_2N(A)\). The parameter \(c\) is the minimum number of \(R_m\)-generators of \(R_n/A\). It equals the number of nonunit pseudo-Smith invariant ideals: these are nested, and one maximal ideal detects all their nonunit factors. The cited deterministic polynomial algorithms apply because the dyadic maximal order and multiplication table are explicitly available. This avoids factoring \(A\) or its norm; it does not prohibit polynomial factorization over auxiliary small finite fields used by the normal-form algorithm. [Biasse–Fieker–Hofmann, §7, Algorithm 6 and Proposition 43](https://arxiv.org/pdf/1612.09428#page=44)

For \(\delta=1/2\), the norm test is the exact comparison \(N(A)^{8rm}\le2^n\); for \(\delta=1\), it is \(N(A)^{4rm}\le2^n\). No logarithm precision oracle is required. At fixed \(r\), all principal minors of \(H-\delta\beta\) can be tested at all embeddings by exact algebraic signs, including zero. The proof-only quantity \(g\) is never computed. A Gram matrix and marked scalar action give a rational field chart by exact linear algebra, but the choice of chart affects acceptance.

The entropy and tower mechanism is prior repository work: [absolute denominator energy](../../SHARP_DENOMINATOR_ENERGY_GAP.md), [arbitrary-rank extension neighbors](../../ORTHOGONAL_EXTENSION_NEIGHBOR_INDEX.md), and the [supplied-coordinate metric corollary](../../SMALL_DENOMINATOR_SVP.md). The additional operation combines the input-computed child with inherited-metric normalization and the exact contraction parameter. It needs no supplied shortest word or cofactor.

## Proof checks

Let \(g\) be the least ordinary squared normalized determinant of a nonzero sublattice of \((U,\beta)\). Orthogonal extension preserves \(g\), by intersecting with one summand and projecting to the others. Ideal twisting scales it by \(N(B)^{2/j}\): uniqueness makes the first canonical filtration space scalar-stable, so one minimizes over the same field subspaces before and after the twist. This argument covers projective, nonprincipal modules and every ring rank.

For an outsider, write \(D\mid A\) for its relative denominator and \(W_j=\log_2N(D\cap R_j)\). The cyclic-support inequality gives
\[
 q_\beta(x)\ge g\frac n{W_n}\frac{W_j}{j}2^{-2W_j/j}.
\]
The contraction bound \(W_n\le cW_m\) is correct and sharp. At a lower prime, its contracted exponent is \(k=\max_{P\mid\mathfrak p}\lceil v_PD/e_P\rceil\), while
\[
 v_PD\le k\min(e_P,v_PA),\qquad
 c=\max_{\mathfrak p}\sum_{P\mid\mathfrak p}f_P\min(e_P,v_PA).
\]
The first ramification layer at a maximizing fiber attains the ratio.

If \(W_m/m\ge1/2\), tower crossing gives \(q_\beta(x)\ge gn/(4W)\). Otherwise it gives \(q_\beta(x)>gn/(2mc)\). The two numerical tests make \(\delta q_\beta(x)\ge rm g\ge\mu(U,\beta)\). Inside \(U_n\), two occupied base blocks cost at least \(2\mu(U,\beta)\) in the extended metric, while a single block has exactly its child energy in the original metric. Thus \(H\succeq\beta/2\) suffices, including equality. The \(A=R_n\) branch uses just this last argument and has no division by zero. No rank-one or principal-ideal hypothesis is hidden; \(m=1\) is also covered.

## Costs and the uncovered regime

There are \(O(\log n)\) proper standard degrees. Every failed test has polynomial cost and requires no SVP call. A passing child has generic exact-SVP cost
\[
 2^{O(rm)}\operatorname{poly}(\text{input bits}).
\]
Trying degrees in increasing order, or restricting them to a cost budget, therefore prices both successful and unsuccessful work. A small accepted child gives quasipolynomial time when \(rm=\operatorname{polylog}n\), and polynomial time when \(rm=O(\log n)\). Recursive use preserves the exact minimum, but acceptance or eventual reduction to such a degree is not established for arbitrary inputs.

The coverage has a quantitative ceiling. Let \(g_L\) be the full squared normalized determinant of the input. Since \([L:U_n]\le N(A)^r\) and \(H\succeq\delta\beta\),
\[
 g_L\ge\delta g\,2^{-2W/n},\qquad
 \frac{\mu(L,H)}{g_L}\le\delta^{-1}rm\,2^{2W/n}.
\]
For \(A\ne R_n\), one has \(c\ge1\); its test forces \(rm\le\sqrt{\delta rn/2}\). The accepted normalized minimum is consequently \(O(\sqrt{rn})\). The test cannot cover arbitrary fixed-rank inputs with normalized minimum of order \(n\), unless the chosen chart gives an exact extension. This is a limit of the sufficient test, not of all lower-field selection algorithms.

The metric factor one half is necessary uniformly already with trivial quotient. For any proper \(m<n\), take \(L=R_n^2\), \(\beta=I_2\), and
\[
 H=\begin{pmatrix}1&-t\zeta_{2n}\\-t\bar\zeta_{2n}&1\end{pmatrix},
 \qquad 1/2<t<1.
\]
Here \(A=R_n\), the relative average is \(I_2\), and \(H\succeq(1-t)I_2\). The child minimum is one, but \((\zeta_{2n},1)\) costs \(2(1-t)<1\). Clear denominators for integral Gram inputs. At \(t=1/2\) the mixed word is an additional tie, as permitted by the theorem. The child need only retain one minimum; it need not produce every parent tie.

Even \(\delta=1\) permits shortest ties outside the core. For \(r=m=1\) and \(n\ge4\), take \(L=(1-\zeta_{2n}^{n/4})^{-1}R_n\) with coefficient metric. Its rational intersection is \(\mathbb Z\), its core is \(R_n\), and \(W=c=n/4\). Both numerical tests pass. The fractional word
\[
 \frac{1+\zeta^{n/4}+\zeta^{n/2}+\zeta^{3n/4}}2
\]
lies outside the core and has squared length one, equal to the child minimum. The sharp denominator theorem certifies that no shorter word exists. Scaling the metric by two gives an integral Gram input and preserves the example. Thus retaining one child minimum, rather than claiming all parent minima lie in the core, is essential at the non-strict endpoint.

## Optimizing the entire core over all field charts

Let \(S=R_m\), \(R=R_n\), and write \([\det L]\) for the Steinitz class. The proposed chart optimization has the exact, metric-independent value
\[
 \min_{T\in\mathrm{GL}_r(K_n)}
 [TL:(TL\cap K_m^r)R]
 =\min\{N(D): D\subseteq R\text{ integral},\ [D\det L]\in\operatorname{im}(\mathrm{Cl}(S)\to\mathrm{Cl}(R))\}.
\tag{4}
\]
For necessity, put \(M=TL\), \(N=(M\cap K_m^r)R\). The integral ideal \(D=\det(N)\det(M)^{-1}\) has norm \([M:N]\), and \(\det(N)\) is extended from \(S\).

Conversely, choose a minimizing \(D\), write \(L\simeq R^{r-1}\oplus I\), and let \(ID=zJR\) for an \(S\)-ideal \(J\). In the chart \(R^{r-1}\oplus z^{-1}I\), the extended module \(R^{r-1}\oplus JR\) has index \(N(D)\). The actual intersection core can only enlarge it. Necessity and minimality of \(D\) then force equality of indices. Thus one need not incorrectly assert that every chosen extended submodule is already an intersection core. Equation (4) is an existence statement; it does not compute the minimizing ideal, a descent witness, or a polynomial-height attaining chart.

The existing [relative class count](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) makes this obstruction simultaneous over every chart and every proper standard degree. Let \(\sigma(\zeta)=-\zeta\), let \(j\) denote conjugation, and put
\[
 \mathcal H=(1-j)\mathrm{Cl}(R),\qquad
 \mathcal T=(1-\sigma)\mathcal H.
\]
Every proper standard field lies in the top half-field, so an admissible correction satisfies \((1-\sigma)[D]=-(1-\sigma)[\det L]\). The cited proof gives \(|\mathcal T|=n^{n/8}e^{O(n)}\) and at most \(Xe^{O(n)}\) integral ideals of norm at most \(X\) in the relevant range. The image classes are uniform when input classes are uniform in \(\mathrm{Cl}(R)\), \(\mathcal H\), or \(\mathcal T\). Hence there are constants \(a,b>0\) such that, outside a fraction \(e^{-bn}\), every index in (4) exceeds
\[
 X=n^{n/8}e^{-an}.
\]
The same exceptional set works for all smaller standard fields; no additional union bound is needed.

For the quotient annihilator, local Smith exponents give \([M:N]\le N(A)^r\). On these determinant classes every chart therefore has
\[
 \log_2N(A)>\frac{n}{8r}\log_2n-O(n/r),
\]
which eventually violates the descent test's \(W\le\delta n/(4rm)\) at every proper standard cut. Changing the whole field chart cannot repair this particular criterion.

This is not an obstruction to selecting a minimum-bearing proper submodule. Already \(L=R^{r-1}\oplus U\), with a unitary ideal \(U\) in one of the excluded classes and the canonical coefficient metric, has minimum one on its free summands when \(r\ge2\), while its full-core index still satisfies the obstruction. An acquisition algorithm need not normalize every component's Steinitz class. Nor would minimizing the right side of (4) itself optimize the inherited physical energy: the existing [193-versus-257 control](CLASS_CONDITIONED_READOUT.md) separates least ideal norm in the correct class from every shortest-vector cofactor. These are requirements on the actual joint selection operation, not a proof that one cannot exist.

## Independent replay

The existing three controls and separate decline control were replayed in isolation under a frozen 60-second cap. The program reproduced the archived output byte for byte in 10.605 seconds, with source and output hashes unchanged. It reconstructs the child by cutting the full input HNF at the specified standard-subfield positions and checks it against the planted child.

| Ring degree | Metric | Squared minimum | Signed ties | Least outsider squared energy |
|---:|---|---:|---:|---|
| 16 | Coefficient | 2 | 192 | 8 |
| 32 | Mixed Hermitian | 8 | 384 | strictly above 32, at most 94 |
| 256 | Coefficient | 2 | 3,072 | \(297920/7681\) |

The degree-256 replay prices all 7,680 nonzero quotient cosets; 512 attain the least outsider energy. This exhaustive finite certification is separate from the theorem's nonenumerative input test. The decline witness has metric-energy ratio \(8/18=4/9\), below the required one half. These are classical supplied-coordinate checks, not a test of uniform coverage under arbitrary hidden charts. [Independent record](../../../code/research-audits/dyadic-single-row/relative-descent-independent-replay.json) · [Original controls](../../experiments/relative_denominator_descent.md)

The result supplies a safe, priced acquisition operation. The unrestricted quasipolynomial target remains open.
