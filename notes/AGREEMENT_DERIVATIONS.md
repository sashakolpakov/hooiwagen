# Searching agreement cuts through arbitrarily long intermediate vectors

Start with a list of actual vectors in the supplied lattice. One operation takes two available words \(g,h\), chooses one of the twenty width-seven [agreement patterns](AGREEMENT_WINDOW_SEARCH.md), and makes **any** vector of its child available. An earlier output can be used by more than one later operation. We count operations on the entire derivation, including both branches of a join. The [minimum-only refresh](ADAPTIVE_AGREEMENT_SEARCH.md) can stay above the optimum forever on a regular generating pair. Allowing one longer vector escapes that example.

For \(t\le n\) operations and \(n^{O(1)}\) initial words, there is a deterministic list search on the rank-one prime input costing \(n^{O((t+1)^2)}\operatorname{poly}(S)\) for final squared energy \(B=n^{O(1)}\). No intermediate energy or coefficient-height bound is needed. For the original fixed ring rank \(s\), including nonfree modules and arbitrary invariant metrics, the total cost is \(T_{\rm pre}+n^{O_s((t+1)^2)}\operatorname{poly}(S)\). The quasipolynomial preprocessing supplies a cap containing a global minimum and the subsequent search is deterministic. Thus a derivation with polylogarithmically many operations suffices for the quasipolynomial goal. The procedure may additionally find valid original vectors outside these derivations. The bound concerns the characteristic-zero children. A modular comparison is covered when its endpoint belongs to such a child, as in the agreement theorem.

## Encoding a child with few rational parameters

Write \(K=\mathbb Q(\zeta_{2n})\), \(\sigma(\zeta)=\zeta^5\) and \(F=\mathbb Q(i)\). Use \(n\ge16\), handling smaller degrees directly. For offsets \(J=(0,j_1,j_2,j_3)\) write \(T_J(y)=(\sigma^j y)_{j\in J}\). The child consists of the integral original words \(y\) for which \(T_J(y)\) lies in the \(K\)-span of \(T_J(1),T_J(g),T_J(h)\). The corresponding rational space has dimension at most twelve. Indeed, a nonzero left relation gives a nonzero difference operator of order at most six over the cyclic extension \(K/F\). Its kernel has \(F\)-dimension at most six. For general ring rank use one pattern for each field component and retain the original lattice and metric when checking the endpoint. [Kernel dimension and nonfree coordinates](AGREEMENT_WINDOW_SEARCH.md)

Keep power-basis coordinates as polynomials in the parameters divided by one common rational-polynomial denominator per word. The automorphism is a signed coordinate permutation, so denominators are shared over every shift. Clear the three feature columns separately. Guess a maximal nonsingular minor of their four-by-three matrix at the sought parameter, of rank \(d\le3\). Take its \(d\) rows and columns and one additional row. The signed \(d\)-row cofactors give a nonzero relation at this specialization. Maximality ensures that it annihilates all feature columns there. The number of guesses is absolute. If the incoming coordinate degrees are at most \(D\), the cofactors have degree at most \(3D\).

Expand this one relation as a rational-coordinate \(n\)-by-\(n\) operator \(O\) on the prospective output, with polynomial entries. A true child point satisfies \(Oy=0\). At this specialization \(O\) has rank at least \(n-12\). Select \(n-12\) independent columns, indexed by \(I\), with complement \(E\). For the real matrix at that parameter the principal minor \(M_{II}\) of \(M=O^\top O\) is invertible. All candidates at this specialization occur among
\[
                y_E=z,\qquad y_I=-M_{II}^{-1}M_{IE}z,
                \qquad z\in\mathbb Q^{12}.
\]
Enumerate \(\binom n{12}\) choices of \(E\). Cramer's rule supplies a common denominator and degrees at most \(6nD+1\). The square system can contain extra points when the true nullity is smaller or there are further left relations. Singular parameter values on one chart are harmless because a true path has a nonsingular chart at every operation. Discard identically zero denominators. Including the inherited denominator factors, or requiring them separately, preserves a bound \(D_{\rm new}\le Cn(D+1)\). No symbolic field division by a \(K\)-valued pivot is necessary.

For \(s\) components these guesses and free coordinates repeat \(s\) times. A derivation of \(t\) operations uses at most \(12st\) free rational coordinates, with no height limit. There are \(n^{O_s(t+1)}\) choices of parents, patterns and minors when earlier words can be reused. Fixed lists of \(n^{O(1)}\) rational linear transformations of polynomial bit height, including root rotations, can also be tried at each operation. The degree after \(t\) operations is \(n^{O_s(t+1)}\). A stored result reused as a parent keeps its existing parameters. This is why the count uses the number of operations in a shared derivation.

On the native input use coefficient labels \(-\lfloor\sqrt B\rfloor,\ldots,\lfloor\sqrt B\rfloor\). Apply the [polynomial prefix-basis algorithm](ALGEBRAIC_CHART_SEARCH.md) over \(\mathbb Q\) to the endpoint. Each represented final word has an evaluation that distinguishes its prefix from every other prefix, so all such words survive. The monomial count is at most \(n^{O_s((t+1)^2)}\). The rational computations obey the same bit bound times \(\operatorname{poly}(S)\). For instance, at each gate the logarithm of the largest absolute coefficient after clearing common scalar denominators increases by at most \(O_s(n)\) times its old value plus \(O_s(n)\) times the logarithm of the current monomial count and \(n+2\). This follows by the determinant expansion and multiplication of coefficient \(\ell_1\) norms. Polynomial determinant tables can be constructed by evaluation and interpolation on a degree-bounded integer grid of the same stated size. Exact linear independence among original prefix columns can be tested by rational elimination with determinant bit bounds. Finally check nonzeroness, original membership and original energy. A returned extra word certifies its own energy. Emptiness excludes all actual derivations searched through the cap.

For a two-word state there is also a useful count on **changes of subspace**. At rank one put \(E=K^{\sigma^2}\), of rational degree four. The child for \((0,2,4,6)\) is precisely the integral part of \(U=E\operatorname{-span}(1,g,h)\). To see this, four consecutive \(\sigma^2\) evaluations of at most four \(E\)-independent words are independent columns over \(K\): a singular square matrix on the first \(k\) consecutive rows would give an operator of order \(<k\) killing \(k\) independent words. Thus the target column belongs to the column span precisely when the target word belongs to the \(E\)-span of the features. Any number of replacements confined to the current \(U\), without introducing a new external word or rotation, stay inside that first space. Two even-pattern children of the original state can supply both final partners of the stretch at once. Consequently \(e\) departures from the current \(E\)-span in a two-word chain, with one new word per departure, cost only \(O(e+1)\) operations in the unrestricted-intermediate search, independently of how long the intervening stretches last.

### Small final labels in an arbitrary input metric

Let \(D_0=sn\) be the integer dimension, with \(\lambda_j\) measured in length. Use the [released approximate independent-vector algorithm](PUBLISHED_BOUNDARY.md) on \(L\) and \(L^*\). In lattice coordinates the dual Gram is \(G^{-1}\) and its integral action is \(J^{-\top}\). Clear its metric denominator by a scalar and undo that uniform length scaling in the estimates. The primal run gives a nonzero \(a\) with \(\|a\|\le\Phi_{D_0}\lambda_1(L)\). Take \(B=q(a)\). The dual run gives independent integral covectors \(v_j\) with physical lengths at most \(\Phi_{D_0}\lambda_{D_0}(L^*)\). Euclidean transference gives \(\lambda_1(L)\lambda_{D_0}(L^*)\le D_0\). Hence every original word through the cap has integer labels
\[
                    |\langle v_j,x\rangle|\le D_0\Phi_{D_0}^2=O(D_0^3).
\]
The endpoint chart gives each label by rational linear substitution. Recover the unique rational lattice-coordinate vector from these independent labels, then check integrality and energy in the original Gram. The covectors need only span rationally. The two preprocessing calls have the released quasipolynomial cost and success guarantee. One may also directly check their actual norm product against a polynomial bound and repeat on a failed or unsuitable output. This accounts for the general metric without making runtime depend on its numerical minimum. [Released theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L426) · [Banaszczyk's transference theorem](https://doi.org/10.1007/BF01445125)

## Arbitrary length at bounded span dimension

There is a further bound independent of the number of operations, even when separate histories are joined. For a particular finite derivation let \(k\) be the \(E\)-dimension of the span of the constant word and all words actually used, including the input words it reads. For general fixed ring rank \(s\), take this span in \(K^s\) with the common \(E\)-scalar action and use the constant tuple of ones. A search with budget \(k\) covers every such endpoint in
\[
                     n^{O_s((k+1)^3)}\operatorname{poly}(S)
\]
after the same optional dual preprocessing. Only rational linear algebra and the final bounded alphabet are needed.

Order the operations and input reads chronologically. Retain an \(E\)-basis by adjoining just the first word that enlarges each successive span. There are at most \(k\) extensions. For each extension, the search chooses either an initial menu word or a child pattern on **two arbitrary \(E\)-linear combinations** of the previously retained words. The two combinations use at most \(8k\) new rational parameters because \([E:\mathbb Q]=4\). Expand each field coefficient in a fixed rational basis before applying \(\sigma\), which also acts on those basis elements. Use the kernel chart to adjoin the output. A dependent word required later can be supplied as such a combination at that later operation, even after many intervening steps and joins. The endpoint itself is an arbitrary \(E\)-combination of the last basis. Along the choices prescribed by a true derivation these expressions reproduce its actual parents and endpoint. Allowing further combinations can only enlarge the list before original membership and energy verification.

This construction uses \(O_s((k+1)^2)\) parameters and \(n^{O_s(k+1)}\) discrete choices. Combining up to \(k\) rational word expressions costs at most the sum of their degrees plus one by taking a common denominator. Hence each extension multiplies degree by at most \(O_s(nk)\), and the final degree remains \(n^{O_s(k+1)}\) since \(k=O_s(n)\). The monomial count and rational bit estimates give the displayed bound. A uniform polylogarithmic span bound for one derivation of a minimum would suffice even without a uniform bound on its length.

## Explicit dependence on the module rank

The preceding processing bounds can be made uniform in the module rank.
Write \(r\) for that rank, \(D=rn\), \(N_0\) for the number of written
starting words, and \(\beta\) for their charged input bit length together
with the original instance and acquired frame. Keep the same
polynomial-size menu of allowed linear transformations. For \(t\le n\)
total operations, a uniform upper bound after preprocessing is

\[
 (N_0+t+1)^{O(t+1)}\,
 D^{O(r(t+1)^2)}\operatorname{poly}(\beta).                 \tag{U1}
\]

Indeed there are \(O(rt)\) scalar parameters and \(D^{O(r)}\)
pattern/minor choices per operation. Combining the component denominators
into one denominator for a word multiplies the degree bound by \(O(r)\),
not by an exponent of the original bit length. Together with the kernel
charts, the degree recurrence is bounded by
\(\Delta_{\mathrm{new}}\le CD(\Delta+1)\) for an absolute constant
\(C\). Thus the final degree is \(D^{O(t+1)}\). The original endpoint
has \(D\) labels in an alphabet of polynomial numerical size in \(D\),
so its prefix monomial bound is \(D^{O(r(t+1)^2)}\). The first factor in
(U1) separately charges the starting-word and parent choices.

For arbitrary-length histories of total \(E\)-span dimension \(k\),
including all input reads, a uniform bound is

\[
 (N_0+1)^{O(k+1)}\,
 D^{O(k^3+rk^2+r+1)}\operatorname{poly}(\beta).             \tag{U2}
\]

Each of at most \(k\) span extensions uses \(O(k)\) parameters for
the two \(E\)-linear combinations and \(O(r)\) parameters for the
component kernels. The total is \(O(k^2+rk)\), with
\(D^{O(rk)}\) discrete kernel-chart choices. Combining \(k\) preceding
words multiplies degrees by at most \(O(k)\); the degree recurrence
per extension is therefore \(O(Dk)(\Delta+1)\). Since \(k=O(D)\),
the final degree is \(D^{O(k+1)}\), giving (U2). The starting-menu
factor is charged only on span-increasing reads; dependent reads are
already represented by the \(E\)-linear combinations.

If the polynomial-size transformation menu is used, a span extension
may instead apply one menu map to an \(E\)-linear combination of the
retained words. This adds \(O(k)\) parameters, polynomially many choices,
and at most a factor \(O(k)\) in the degree recurrence, so it fits (U2).
Every transformed word actually used belongs to the history counted by
\(k\); transformations leaving that span are not free.

The coefficient-height recurrences use determinant expansion and shared
denominators with factors polynomial in the dimensions, parameter counts
and monomial-table sizes. They multiply the original bit length by the
displayed dimension costs; they do not raise \(\beta\) to a rank- or
history-dependent exponent. Exact elimination and final original-word
verification therefore retain one fixed polynomial exponent on
\(\beta\).

Consequently the processing is quasipolynomial when \(r\) and \(t\),
or \(r\) and \(k\), are polylogarithmic in \(D\), provided the
starting menu and its construction also have quasipolynomial cost.
This removes a hidden-rank ambiguity in the processing estimate. It
does not prove the required small successful history: the globally
covering prepared pool still gives only a \(D^{O(r+1)}\) relevant-gate
bound. Its full dependence is recorded in
[relevant agreement closure](RELEVANT_AGREEMENT_CLOSURE.md).

## Exact reconstruction across two operations

There is a direct inverse test for a given endpoint \(f\). Let \(V\) be the first rational child, fix the other second-stage parent \(c\), and write \(U=\operatorname{span}_K(T_J(1),T_J(c))\) for the second pattern. If \(T_J(f)\in U\), any nonzero first child word suffices. Otherwise an admissible intermediate \(v\) exists exactly when
\[
       V\cap T_J^{-1}\big(U+K T_J(f)\big)
             \ \not\subseteq\ T_J^{-1}(U).
\]
Indeed the two nonzero column classes \(T_J(f),T_J(v)\) must generate the same line modulo \(U\). All preimages and intersections in this test are rational linear spaces. Gaussian elimination finds a rational point outside the smaller space when one exists. Clear denominators into the full original lattice; nonzero scalar multiplication preserves the two conditions. This reconstructs a feasible, potentially long intermediate with no search over its energy.

## A generating pair on which shortest replacements never escape

Take \(n=16,\ p=1889,\ \omega=1456\). In \(R=\mathbb Z[X]/(X^{16}+1)\) start with
\[
 a=-1-X-X^2+X^4-X^8+X^{12},\qquad
 h=-1-X-X^5+X^9-X^{10}+X^{11}-X^{14}.
\]
They have squared energies six and seven. Both vanish only at the prescribed root. Their absolute norms are 3778 and 666817 with gcd \(p\), so their generated ideal has index \(p\) and equals the original prime ideal. Let \(A\) consist of their 64 signed rotations. For every pair in \(A\), all shortest vectors of **every** child are again in \(A\). The check uses 136 unordered pairs modulo independent Gaussian unit rotations, which preserve the column span since \(\sigma(i)=i\). It enumerates all ties in each of 2,720 child lattices. Full original-lattice enumeration gives squared minimum five with 64 ties. Thus even retaining old parents, including rotations and pooling all shortest outputs across states forever leaves the best energy at six from this pair.

For \(J_1=(0,2,4,6)\) the first child also contains
\[
 v=2X^{15}-4X^{14}+5X^{12}-2X^{11}-4X^9+5X^8+2X^7-4X^6-4X^4+2X^2-5 .
\]
It has squared energy 155. The first-round lists supply \(c=-X^{12}+X^{10}+X^9+X^8+X^4-1\) of energy six. Using \(v,c\) with \(J_2=(0,1,4,5)\) reaches \(-X^{10}-X^5+X^4+X+1\) of energy five. A forward search retaining all first-child vectors through 26 times their own squared minimum therefore includes a successful path without knowing the endpoint. In fact 155 is the **least** possible intermediate energy when the other second-stage parent comes from \(\{a,h\}\) or from the minima of the twenty children of the unrotated pair \((a,h)\). The replay takes all 20 first patterns, all three such partner classes modulo Gaussian units, all 20 second patterns and all 16 target classes. For each it uses the inverse test above and exact rational sphere enumeration outside the core through energy 154. None qualify. Both second-stage parents moving uphill constitutes a different search. These anchors differ from the two HNF rows on which ordinary minimum replacement succeeds on this same lattice. [Exact plateau and escape replay](../code/experiments/agreement_plateau.gp) · [HNF starting pair](ADAPTIVE_AGREEMENT_SEARCH.md)

## A lower bound on derivation length for the HNF starting words

Across the native primes \(2^{n/4}\le p<2^{n/4+1}\), enlarge each HNF input word used in a derivation to \(X^j-u\) with a free rational scalar \(u\); allow the constant row \(p\) the same free scaling. Signed rotations and Galois actions may be selected independently. Every scalar, including the numerical lift of \(\omega^j\), can vary with the prime and the sought endpoint. A derivation of \(t\) binary operations reads at most \(2t+2\) such input words, even with output reuse. Now every chart is defined over \(\mathbb Q\) independently of \(p\). The extra scalar parameters and monomial choices leave the total list bound \(n^{O((t+1)^2)}\) unchanged. Use the coefficient alphabet at \(B=n\) and a prime-independent pivot order, before checking any congruence.

Every nonzero listed word through this cap has absolute norm at most \(n^{n/2}\) and can belong to a prime input only if \(p\) divides that norm. It accounts for \(O(\log n)\) primes in the interval. There are \(\gg2^{n/4}/n^2\) split primes there, each admitting a nonzero kernel word through \(n\) by a binary-word collision. Consequently, for a sufficiently small absolute \(c>0\), on almost all these primes **no derivation with \(t\le c\sqrt{n/\log n}\) operations from these starting words reaches any such word**. This includes every primitive root choice, arbitrary integer intermediates and adaptive earlier-output reuse. It applies to the characteristic-zero agreement children. Unlifted modular trajectories and genuinely prime-dependent coefficient vectors, such as centered lattice-basis remainders, are different inputs to the argument. [Prime count and norm bound](RAMIFIED_BLOCK_TRANSFER.md)

The span-dimension search strengthens this conclusion for arbitrarily long derivations. Only an input read that increases the span needs a new HNF row and scalar; every dependent read is already covered by an arbitrary combination. With no additional transformations between operations, all endpoints from HNF derivations of span dimension at most \(k\) therefore lie on a prime-independent list of size \(n^{O((k+1)^3)}\) through the cap. On almost all native primes every successful HNF derivation must span at least \(c'(n/\log n)^{1/3}\) dimensions over \(E\), for some absolute \(c'>0\), regardless of its length. Free changes of coordinates would have to be included in this count if their outputs left the span.

There is a simpler test when the minimum already belongs to the \(E\)-span of \(k\) starting words. Enumerate those subsets and solve exact SVP in the intersection of each such span with the original lattice, skipping zero intersections. The integer dimension is at most \(4k\). With \(N_0\) starting words, LLL and sphere enumeration through the first reduced basis length give total cost \(N_0^{O(k)}2^{O(k^2)}\operatorname{poly}(S)\), independently of the coefficients of the spanning combination. Agreement children can create directions outside those initial spans.

The critical unrestricted question is whether a genuinely input-dependent starting pool admits a small-span derivation of a minimum. Such a derivation can have long intermediate states and joins between separate histories. A finite generating-pool argument and the cost of materializing its output are given in [pair closure](RELEVANT_AGREEMENT_CLOSURE.md).
