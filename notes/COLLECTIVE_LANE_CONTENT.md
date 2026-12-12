# Jointly pricing lower-field content cuts on the native shell

Let \(K=\mathbb Q(X)\), \(X\) a primitive \(2n\)-th root of unity with \(n\) dyadic, and \(P\) the prime check \(y(\omega)=0\bmod p\) at a specified root of order \(2n\). For a dyadic divisor \(d<n\), put \(m=n/d,\ Y=X^m,\ F=\mathbb Q(Y)\). Decompose a physical word as \(y=\sum_{i=0}^{m-1}X^i b_i(Y)\) and put \(C_F(y)=\sum_i (b_i)\) in \(O_F\). For nonzero \(y\) its content is a nonzero integral ideal. In the coefficient metric \(q(y)=\sum_i q(b_i)\). Every extended prime-divisibility test and every class predicate on these lower contents can be applied simultaneously to the moments of a single physical shell. The resource bound is quasipolynomial for polynomial energy cap \(B\) and polylogarithmic \(d\) in the input length.

## The shared transfer

Fix a physical lag \(j\) and write \(r=(i+j)\bmod m,\ t=\lfloor(i+j)/m\rfloor\). Its directed contribution from lane \(i\) to lane \(r\) is
\[
   \sum_{k=0}^{d-1} b_{i,k}\,\widetilde b_{r,k+t},
   \qquad \widetilde b_{r,u+d}=-\widetilde b_{r,u}.
\]
The permutation on lanes is still a union of cycles, including self-loops. Traverse each cycle holding its first and most recent lane. Close its last edge once, then forget both boundary lanes. On each new lane \(b\) update the energy, integer lag sum, the centered native carry sum modulo the auxiliary \(M\), its raw power moments, and the current ideal by
\[
                       C\ \longleftarrow\ C+(b).
\]
Initialize \(C=(0)\) and compute ideal sums in integer Hermite form. The carry increment \(\sum_{k}c_{i+mk} b_k\), \(c_a=\operatorname{center}_p(\omega^a)\), is additive. Thus all carry powers update by the ordinary binomial theorem. A physical pin keeps only the compatible choices at its own lane. Each path is a unique physical word. With \(e=q(y)>0\), reconstruct the candidate quotient \(t_0\) from the residue of \(p^{-1}\sum c_a y_a\bmod M\) and its Cauchy bound, and take moments of the integer discrepancy \((\sum c_a y_a-pt_0)/M\). These operations are linear within a content bin. [Scalar discrepancy bounds and Christoffel test](CAPPED_NATIVE_NORM_LAGS.md)

There are at most \(A=(2\lfloor\sqrt B\rfloor+1)^d\) choices of a lane and at most \(A^2\) boundary pairs. Once a prefix has a nonzero lane \(b\), its content divides \((b)\). By trace AM–GM, \(N_F C\le|N_{F/\mathbb Q}b|\le B^{d/2}\). For a full word with \(s\) occupied lanes one can replace \(B\) by \(B/s\) using the cheapest occupied lane. The number of positive prefix ideals is at most
\[
     \sum_{N_F C\le B^{d/2}}1\le B^d\zeta_F(2)\le B^d\zeta(2)^d .
\]
The last bound follows rational prime by rational prime from the Euler product. The extra zero ideal accounts for the all-zero prefix. For all lags the transfer hence costs at most \(n^2 A^3(1+B^d\zeta(2)^d)\operatorname{poly}(B,M,k,d,\log p)\) bit operations through moment order \(2k\). The bounded HNF index of each nonzero integral ideal bounds its HNF entry bits, and the scalar moments have the bit-size bound of the physical-shell transfer. Intermediate lag sums have absolute value at most \(B\) by \(2|uv|\le u^2+v^2\). The estimate pays failed filters, all positive grades and all raw physical paths implicitly.

For every smaller conductor field \(E\subseteq F\), its lane content is determined by this same ideal. For each integral \(E\)-ideal \(D\),
\[
 D\mid C_E(y)\quad\Longleftrightarrow\quad y\in D O_K
 \quad\Longleftrightarrow\quad D O_F\mid C_F(y).
\]
In particular one may compute \(C_E(y)\) by expanding an integer basis of \(C_F(y)\) in the power basis over \(O_E\) and summing the ideals of the resulting entries. Odd Galois substitutions conjugate the ideal; signed rotations preserve it. Thus many successive masks from these field levels are Boolean predicates on one joint table. Charge the computation or testing of the masks themselves. In an unpinned chart a true nonzero norm still contributes its entire orbit of size \(2n\) to its *individual* retained content bin. A pinned bin has to use its actual guaranteed multiplicity, with one always sufficient. After choosing the allowed contents, aggregate their counts or apply the moment test to each separately and take the union of the norm lists. Growth of those lists remains a separate cost.

On the native hard interval \(p>B^{d/2}\) at the small degrees considered here, so every attainable content is coprime to the native prime. A global minimum with content \(C\) obeys \(N_F C\le\gamma_d^{d/2}\) by applying the Hermite inequality to its scalar multiples by \(C^{-1}\) in the original metric. All of these multiples still satisfy the native check. This gives a simultaneous necessary predicate on the entire attained table. In the Gaussian case nonunit content provides an immediate strict shortening by dividing by a generator of squared absolute value at least two. These conditions preserve the first shell. [Proof of the minimum-specific inequality](SMALL_FIELD_COFACTOR_CUTS.md)

There is an inclusion–exclusion alternative for a list of selected distinct prime ideals \(\mathfrak r_i\) extended from a common lower field. In a nonzero physical word through \(B\), the product of every \(\mathfrak r_i\) actually dividing all lanes has norm at most \(B^{d/2}\). Thus exact inclusion–exclusion stops after \(\lfloor d\log B/(2\min_i\log N\mathfrak r_i)\rfloor\) factors, independently of how many cuts have already been made. Each surviving product constrains every lane by one ideal membership. This version pays for the words or an independent transfer over each restricted lane alphabet, the subproducts it tries, and all masks. It can be useful when only a few factors can overlap, including at larger \(d\) if the restricted-lane transfer is independently affordable.

## What the simultaneous exclusion removes

For any finite set of odd rational primes of residue degree \(f>1\) in \(K\), imposing that an element of \(O_K\) be a unit at every prime ideal above all those rational primes removes at most \(O(1/n)\) of the uniform residues modulo their product. This also holds on \(P\) at coprime moduli by CRT. To see it, the exclusion fraction for a single prime ideal \(Q\) is \(1/NQ\). Write \(f=\operatorname{ord}_{2n}\ell=2^j\), \(j\ge1\). The identity
\[
 v_2(\ell^f-1)=v_2(\ell-1)+v_2(\ell+1)+j-1
\]
and the fact that one of the two adjacent even numbers has valuation one give \(\ell\equiv\pm1\bmod L,\ L=2n/f\ge4\) for \(n\ge4\). There are \(n/f\) ideals over \(\ell\). Summing even over composite representatives of the two progressions bounds their combined mass at each \(f\) by \(2(n/f)\zeta(f)/(L-1)^f\). The \(f=2\) term is \(O(1/n)\) and the \(f=4\) term is \(O(1/n^3)\). For \(8\le f\le\sqrt n\) use \(L-1\ge\sqrt n\) and sum the geometric bound from \(f=8\). Beyond \(\sqrt n\) use \(L-1\ge3\). This is a union bound on actual residue volume, uniform in the list size; it gives no short-shell probability without a separate distributional estimate.

There is also a limitation on the unconditioned physical fixed-weight ternary source. For \(k=\rho n\) with fixed \(0<\rho<1\), choose \(k\) uniformly random distinct sites and arbitrary signs. A lane with exactly one occupied site is a signed unit and forces \(C_F=O_F\). In the independent Bernoulli support model the probability that every lane misses this event is at most \(\exp[-\rho n(1-\rho)^{d-1}]\). Conditioning on total weight \(k\) increases this bound by \(O_\rho(\sqrt n)\), by the central binomial mass at its mean. Consequently all the small-field content predicates simultaneously see unit content on almost every word when \(d=o(\log n)\). This applies before conditioning on the native prime, the small carry, or a particular lag. It explains why charging a fixed fractional volume gain per excluded prime would require an additional argument about the conditioned source.

## An exact lower-grade decision changed by the content filter

In degree eight with \(p=193,\omega=64\), take Gaussian lanes, \(B=5,\ M=15\) and moment degree zero. The modulus was chosen after testing several small choices. At grade four the unconditional lag lists give 125 integer tuples, including \((-2,-1,-1)\) satisfying the full native norm row. Requiring primitive Gaussian content gives 100 tuples and none passes that row. Grades one through three also have no survivors. Grade five leaves two profiles; Gaussian Laurent lifting at paired width two recovers a physical word from one of them, with squared energy five. This proves the exact minimum with raw counts at the front end. Additional tests at \((n,p)=(8,337),(8,97)\) directly enumerate the physical ball and compute Gaussian content by independent trial divisibility. They verify every stored discrepancy moment at every lag, energy and attained content, both without pins and with two fixed physical digits. [Positive transfer and native replay](../code/experiments/collective_lane_content.py) · [Terminal norm lift](GAUSSIAN_BAND_NORM_LIFT.md)

## Congruence to a native reference span

Fix integral reference words \(a^{(s)}=\sum_iX^i a_i^{(s)}(Y)\), \(1\le s\le r\), with coefficient height at most \(H\ge1\). Along each lag cycle adjoin the column \((a_i^{(1)},\ldots,a_i^{(r)}, b_i)\) to a running \(O_F\)-module \(M\subseteq O_F^{r+1}\). Use HNF of the integer span of the columns and their first \(d-1\) multiples by powers of \(Y\). The traversal determines the reference projection \(U\subseteq O_F^r\) before any digits are chosen. Let \(D=\{z:(0,\ldots,0,z)\in M\}\) and \(k=\operatorname{rank}_F U\), interpreting rank after extending scalars.

If \(D=0\), the module is the graph of an \(F\)-linear map on the span of \(U\). Its values at \(k\) input-determined independent columns determine it, and these values are physical lanes. This accounts for at most \(A^k\) states. If \(D\ne0\), select \(k\) reference rows giving an injective projection of the reference span and select \(k+1\) columns independent after adjoining the payload row. Their nonzero determinant lies in \(D\) by cofactor expansion. The same linear combination vanishes in every omitted reference row. The absolute values of a reference entry and a physical entry under every embedding are at most \(dH\) and \(\sqrt{dB}\). Consequently
\[
  N D\le T=\big[(r+1)!(dH)^r\sqrt{dB}\big]^d
\]
for \(B\ge1\). For fixed \(D\) the module is determined by the induced homomorphism \(U\to O_F/D\). Its values on an integer basis of at most \(rd\) elements give at most \(T^{rd}\) choices. The ideal-count estimate above bounds the number of vertical ideals by \(T^2\zeta(2)^d\). Thus the mixed table has quasipolynomial state count for polylogarithmic \(d,r,\log(2H)\) and polynomial \(B\), with the same boundary, carry and moment factors as above. The HNF bit sizes, including those of nonsaturated modules, are polynomial in the bit sizes and dimensions of the original bounded generators by the minor bound.

At the root, to test whether every lane admits the *same* fit \(b_i=\sum_s u_s a_i^{(s)}\bmod I\), solve that linear system on generators of \(M\) over \(O_F/I\) by integer HNF. This tests an arbitrary input-named finite ideal. If \(U=O_F^r\), every divisor \(I\mid D\) admits a fit, including \(D\) itself when nonzero. In general the graph homomorphism on \(U\) has to extend to the ambient free module modulo \(I\). For \(D=0\) the input word belongs to the rational span of the \(F\)-multiples of the reference words. All of this prices conditional moments of a particular native source. The references must enter during the lag transfer, since separate marginal tables for the mixed module and lag do not give their joint counts. Applying the mixed-module predicate after that transfer requires only the aggregated records. Holding the references fixed can send different rotations of the same word to different module bins.

### A necessary bound on every fitted ideal at the first shell

Assume the reference words lie in \(P\). Let \(A_0=\sum_s O_F a^{(s)}\), let \(W\) be its real span, and let \(R_0\) bound the squared covering radius of \(A_0\) in \(W\). For example an integer basis and its Gram–Schmidt lengths give a certified bound by nearest-plane rounding. The case \(P\cap W\) has dimension at most \(rd\) and may be searched directly in the original metric. Suppose a minimum \(y\in P\) of squared length \(e\) lies outside \(W\), and some \(a\in A_0\) satisfies \(y-a\in I O_K\) for an integral ideal \(I\subset O_F\) coprime to \(p\). Then whenever \(R_0<e\),
\[
                 N I\le \left({\gamma_d e\over e-R_0}\right)^{d/2}.
\]

Indeed every \(t\in I^{-1}\) gives \(t(y-a)\in P\). Integrality follows from the fit and localization at the native prime preserves its check. Write \(y_\perp\) for the orthogonal projection to \(W^\perp\). Multiplication by \(F\) and its adjoints preserve \(W\), so this projection commutes with \(F\). It is rational since \(W\) is rational, and \(y_\perp\) is a nonzero field element. The form \(t\mapsto q(t y_\perp)\) is a positive weighted trace form on \(F\). The geometric mean of its weights is at most their arithmetic mean \(q(y_\perp)\) in the normalized coefficient metric. Hermite's inequality on \(I^{-1}\) with that metric gives \(0\ne t\) with \(q(t y_\perp)\le\gamma_d q(y_\perp)(N I)^{-2/d}\). Subtract from \(t(y-a)\) a nearest point of \(A_0\) to its parallel part. The resulting native point has nonzero perpendicular part, hence
\[
         e\le R_0+\gamma_d q(y_\perp)(NI)^{-2/d}
            \le R_0+\gamma_d e(NI)^{-2/d}.
\]
For Gaussian \(F\), use the inverse of a generator of \(I\) to replace \(\gamma_2\) by one. A single Gaussian reference has \(R_0=q(a^{(1)})/2\). Thus an acquired strictly nonminimum reference with \(e<q(a^{(1)})<2e\) gives a cut at the unknown minimum by trying each integral grade \(e\). With full \(U\), apply the inequality to the prime-to-\(p\) part of \(D\). If the scan at grade \(e\) has ruled out the rational reference span, every rotation of a minimum at that grade passes the inequality, so the aggregate passing bins can use the full orbit multiplicity. The individual mixed bins require their own justified threshold.

For the degree-eight input above, the lexicographically first native energy-six anchor with first Gaussian lane one is \((1,-1,1,1,0,-1,0,-1)\), acquired by an unseeded finite scan at grade six. Its Gaussian line has minimum six, since the first lane is a unit. At grade five the bound requires \(ND\le 5/(5-3)\), hence the integral norm is at most two. The first unit lane gives \(U=O_F\). All observed nonzero vertical ideals have norm at most \(5\cdot6<p\) by the two-column determinant bound using this lane. At lag one the native carry trial and energy five leave 396 records occupying nine different graph states. The mixed cut removes 16 records and retains all 16 native minimum words. The replay verifies all raw moments through order two at every lag, grade and graph state against a second calculation that enumerates physical words, forms the determinants \(b_i-a_i b_0\) and trial-divides them by Gaussian integers. It repeats this comparison with one physical digit pinned. This experiment establishes a preserving cut at the actual threshold. It gives no uniform estimate on how often an acquired reference has the required covering radius or how much of the surviving conditional source will be reduced. [Mixed-module replay](../code/experiments/collective_lane_content.py)

### Arbitrary reference radius and exact shortening in the saturated span

There is also a bound at **every** reference radius. Write \(k=\dim_F\operatorname{span}_F A_0\) and assume \(y\notin W\). For a common fit modulo \(I\) as above the sublattice
\[
                       A_0+I^{-1}(y-a)\subseteq P
\]
has rank \(D_0=d(k+1)\). Its orthogonal projection to \(W^\perp\) is \(I^{-1}y_\perp\) and its intersection with \(W\) is \(A_0\). The projected covolume is at most \(q(y_\perp)^{d/2}/NI\), by trace AM–GM and the orthonormal power basis of the unweighted field. Multiplying by \(\operatorname{covol}(A_0)\) gives an upper bound on the covolume of the full sum. Its nonzero vectors have squared length at least \(e\). Thus
\[
 NI\le \gamma_{D_0}^{D_0/2}
       {\operatorname{covol}(A_0)q(y_\perp)^{d/2}\over e^{D_0/2}}.
\]
In particular, for one Gaussian reference \(a\), the four-dimensional Hermite constant \(\sqrt2\) gives \(NI\le 2q(a)q(y_\perp)/e^2\le2q(a)/e\).

The entire small-dimensional shortening test can be evaluated per state. Use a field-independent subset of the references spanning their same rational field space. Carry with the module the relative inner products
\[
        G_{yy}=\sum_i b_i\bar b_i,\qquad G_{ys}=\sum_i b_i\overline{a_i^{(s)}}.
\]
At all prefixes their coefficient magnitudes are at most \(B\) and \(\sqrt{B q(a^{(s)})}\) by Cauchy. The extra state count is bounded by \((1+2B)^d\prod_s(1+2\lfloor\sqrt{Bq(a^{(s)})}\rfloor)^d\). Together with the known reference Gram, these readings determine the exact rational Euclidean metric on every coefficient multiplier by normalized trace. Assuming \(y\) lies outside the reference span, write \(l=k+1\) and take the dual of the mixed column module for the coordinate dot product over \(F\),
\[
          L'=\{v\in F^l:v\cdot M\subset O_F\}.
\]
It contains \(O_F^l\). In physical space it consists exactly of the multiplier combinations with integral output. Take the preimage \(L''\subseteq L'\) of the prime-to-\(p\) subgroup of \(L'/O_F^l\) by Smith reduction, requiring no factoring of an unrelated modulus. Every output from \(L''\) is native whenever \(y\) is native, by multiplying by an integer prime to \(p\) that clears the denominators. An exact SVP in this \(dl\)-dimensional lattice with its acquired Gram prunes the state whenever its minimum is less than \(e\). The word \(y\) itself has length squared \(e\) in this hypothetical native slice. All moment records leading to a pruned state can be discarded in the first-shell test, before their native syndromes are known. The per-state fixed-dimensional SVP costs \(2^{\operatorname{poly}(dl)}\) times polynomial bit arithmetic. The source-dependent early pass now carries the Gram readings as well as the HNF. These tests can be summed over all passing bins for the orbit threshold described above.

On the same \((8,193,64)\) source, the exact shortening test excludes 62 of the 396 carry-trial records through the specified lag at grade five. All 16 minima pass. The independent physical enumeration checks the Gram-augmented moment table and enumerates each minimum's rational two-word span in the physical ball to check its saturated minimum. Run the replay with python-flint installed using `python3 experiments/collective_lane_content.py`. This fixture measures the conditional first-shell reduction, and the fraction ultimately left across all hard inputs is open.

## What one foreign trial can contribute

Let \(a_1,\ldots,a_r\in P\) be independent over the lower field \(F\) of degree \(d\). Take a native \(f\) outside their \(F\)-span, with the same coefficient metric as above. If the enlarged \(F\)-span of \(a_1,\ldots,a_r,f\) contains any integral \(y\notin P\), then
\[
                  p\ \le\ \left(q(f)\prod_{s=1}^r q(a_s)\right)^{d/2}.
\]
Indeed \(S=O_F\{a_1,\ldots,a_r,f\}\) is native. Its integral saturation in the physical word lattice contains \(y\), and evaluation at \(\omega\) maps that saturation onto \(\mathbb F_p\). Therefore \(p\) divides its index over \(S\). A sublattice of the coefficient cube has covolume at least one in its span by the integral Gram determinant. Hadamard applied to the basis of \(S\) obtained by the \(d\) isometric power rotations of each generator now gives the inequality. This holds with no height bound on \(y\). Conversely, if a span of the \(a_s\) and one foreign \(y\) contains a new \(f\), it equals this enlarged span and the same inequality applies. Thus for polylogarithmic \(r,d\), polynomial generator and target energies, and \(p\asymp2^{n/4}\), a single foreign integral trial cannot supply any new short native direction for all sufficiently large \(n\).

A long native reference can have a saturation that already meets foreign words. In this case an anonymous mixed module and its relative Gram need not determine the native minimum of the trial plane. At \(n=8,p=193,\omega=64\), take the rational lower field, reference \(a=193\) and trials \(y=X\) or \(X^2\). In each case the two-row module of coordinate columns is \(193\mathbb Z\oplus\mathbb Z\), and the Gram matrix is \(\operatorname{diag}(193^2,1)\). The full integral plane consists of the words \(u+vX^j\), where native membership requires \(u+\omega^jv=0\bmod193\). Its squared minimum is 10 for \(j=1\) and 82 for \(j=2\). At a fixed \(v\) the centered residue is the optimal \(u\). The feasible words \(1+3X\) and \(-1+9X^2\) give the two upper bounds, so testing all \(|v|\le\sqrt{82}\) and the nonzero \(v=0\) case certifies them. This controls the proposed reuse of one trial representative's answer across a common bin. The first-shell exclusion by actual small-dimensional shortening above still applies. [Plane check in the replay](../code/experiments/collective_lane_content.py)


The ambiguity can occur at the global minimum. At \(n=8,p=257,\omega=2\), the reference \(257\) and the same trials again agree in both tables. Their native plane minima are five and seventeen, respectively. The word \(2-X\) attains five. At squared energy through four, a digit of magnitude two must be the only nonzero digit. For ternary digits the largest occupied power of two exceeds the sum of all lower powers, while the entire absolute sum is at most 255. Both cases exclude native membership for a nonzero word. Thus one of the two trials gives the global minimum, and the shared tables alone cannot say which.

Two input-generated trial words can supply a native direction even when every tested single view misses. A known residue ratio determines a candidate coefficient line, and two pivot lanes price simultaneous physical paths at arbitrary reference height. A separate construction combines partially correct affine predictions on different lanes. [Paired physical views](PAIRED_FOREIGN_VIEWS.md) · [Affine lane agreements](AFFINE_LANE_MAJORITY_CUTS.md)
