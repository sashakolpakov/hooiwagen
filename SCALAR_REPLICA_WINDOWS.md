# Join independent replicas on the discrepancy

Let \(\sigma\) be the original prime check and let \(B\) be the original coefficient-energy cap. A replica may be conditioned on its own physical chart. Its root splits an actual parent \(f_j=u_j+v_j\), and it passes two root-window tests at multiplier \(a_j\). The two written root representatives have difference \(d_j\equiv a_j\sigma(f_j)\pmod p\). If the two tests use the same consecutive interval of length \(M+1\), their difference lies in \([-M,M]\). Different offsets and asymmetric cells can be handled by keeping the two actual representative intervals.

## The equality needed at the root

The shared radix schedule applies to **independent physical parents with the same discrepancy**. Suppose \(a_{j+1}=k a_j\bmod p\), \((k+1)M<p\), and each parent has the same residue \(\delta=\sigma(f_j)\). Then \(k d_j-d_{j+1}\) is an integer multiple of \(p\) of magnitude strictly less than \(p\). Hence \(d_{j+1}=k d_j\) and
\[
                         |d_0|\le \left\lfloor M/k^{r-1}\right\rfloor
\]
across \(r\) replicas. At \(k^{r-1}>M\), every common discrepancy is zero. Each recovered physical parent is then a genuine native word. A shared represented minimum still gives coverage. More generally, the replicas may contain different native parents, and the same conclusion holds. Requiring identical physical parents would discard that case.

If each independent chart has a priced named-discrepancy query, the full schedule uses one query at zero per replica. For finding one word, any independently verified zero witness suffices. For a partial schedule, try the bounded list of common initial discrepancies, using value \(k^j d_0\) at arm \(j\). All local allocation consistency, physical words, and original energy checks are kept inside each query. The scalar reduction leaves the cost of an exact named-discrepancy query on a general chart open.

The same relaxation applies to disjoint light repairs. If two independently repaired words satisfy \(\sigma(f_L+d_L)=\sigma(f_R+d_R)=0\) and share the original checksum, the difference \(d_L-d_R\) is native. Under a strict low-energy bound on that difference it either gives a shorter word or physically identifies the repairs. This uses no hypothesis on equality of \(f_L,f_R\).

## Noncentered carries from the attained affine spans

Suppose the actual scaled discrepancy in replica \(j\) is known to lie in the cell
\[
 C_j=[L_j,U_j]\cap(o_j+g_j\mathbb Z),
\]
where stride zero denotes the single value \(o_j\). This may be an upper description of the attained scalar outputs. For a written additive path graph, an affine origin and gcd of differences can be propagated without listing the outputs. A translation shifts the origin. A union of summaries uses the gcd of all constituent strides and differences of origins, and keeps the minimum and maximum. A positive affine transition updates the same data. An actual interval guard must be included in the graph or independently priced to claim the exact attained span in that cell. An ancestor span clipped to the interval still gives a sound upper description.

For a multiplier ratio \(k_j>0\), a common discrepancy has a wrap integer \(m_j\) such that
\[
 k_jd_j-d_{j+1}=m_jp\in[k_jL_j-U_{j+1},\,k_jU_j-L_{j+1}].
\]
The two strides imply the additional equation
\[
 m_jp\equiv k_jo_j-o_{j+1}\pmod{\gcd(k_jg_j,g_{j+1})}.
\]
When both strides vanish, the equation is an ordinary exact equality. A linear congruence and interval clipping give all possible wrap integers as one arithmetic progression. No surviving wrap proves the cell empty. One surviving wrap gives the exact transport \(d_{j+1}=k_jd_j-m_jp\) on every possible hit. This reduction can select a unique carry even when several raw multiples of \(p\) fit the interval before the stride test. Several remaining carries call for a priced split, an explicit carry search, or a refusal.

Whenever the carries are determined, express every \(d_j=A_jd_0+b_j\). Pull the intervals back to \(d_0\) by division with the appropriate integer endpoints. Pull each congruence back by gcd and combine them by generalized CRT. The common-target shadow is one exact progression clipped to one interval. Actual occupancy is checked by the independent named queries. Numeric span and the number of parents may both be huge while the candidate progression has only a few possible labels. If a supplied query also prices occupancy along a progression interval, it can find the next occupied label by binary search. Advancing the common cursor to the largest independent successor skips whole certified empty ranges. The cost then depends on the number of such jumps and the paid interval queries. A large unresolved target set is an explicit remaining cost.

## A useful foreign match needs only a parity footprint

Suppose two distinct parents \(x,y\) through cap \(B\) have a common checksum and the same coordinatewise parities. Then \(g=(x-y)/2\) is an integral original native word because \(p\) is odd, and \(q(g)\le B\). If the checksum is foreign, equality in the bound would force \(x=-y\) at the two boundary radii and hence checksum zero. Thus the foreign overlap gives strictly smaller energy. At a certified first cap, each foreign checksum has at most one physical parent in any one parity chart. A native checksum allows at most an antipodal pair there. Below a completed radix schedule, the alternative can be useful even when neither input source has a native parent.

For a fixed parity chart and one named foreign discrepancy, let the two independent cohorts have masses \(m,n\), first moments \(u,v\), and energy sums \(E_L,E_R\). The total original squared discrepancy across their Cartesian product is
\[
                       nE_L+mE_R-2\langle u,v\rangle .
\]
It is positive exactly when some actual parent pair differs. The corresponding first and second moments of each coordinate give the contributions individually and supply an informative position. Obtain one representative on the right by its own prefix counts. If the left cohort has positive squared variation about that representative at the informative coordinate, find a left word with a different coordinate. Otherwise find a right word whose coordinate differs from the constant left value. This uses independently priced pins and yields the strict half-difference directly. When both cohorts are nonempty and all cross disparities vanish, they have the same single physical parent. Path multiplicities can be retained throughout the nonnegative sums. The witness and its half-difference are verified at the original cap.

Even before a common parity is named, separate moment prices can sometimes avoid full synchronization. Write \(H\) for the Hamming distance of the two binary parity footprints and \(D=q(x-y)\). An exactly priced signed sum of \((1-H)D P(H)^2\), for \(P(0)=1\), certifies an equal-parity distinct pair whenever it is positive. Every unequal-parity term is nonpositive. Fixing one parity position to the same bit on both sides discards only nonpositive terms. One of the two equal-bit branches therefore keeps a positive sum, and repeated independent conditioning reaches a true pair.

For the moment cost, if the two actual footprint sets have affine coordinate matrices \(U,V\), the bilinear cross matrix is \(U^{\mathsf T}V\). Factoring it at rank \(s\) expresses \(H\) as two one-sided functions plus \(s\) products of one-sided linear forms. Its degree-\(t\) power expands into at most \({s+t+1\choose t}\) products of separate moments. The physical \(D\) is another quadratic mark with its own factored cost. This gives a price when the rank, degree, and graph moments are affordable. A positive Hankel fit \(\sum H P(H)^2=0\) learns an exact parity indicator when only a few positive distances are attained. More generally \(U_0=\min_{P(0)=1}\sum P(H)^2\) is an upper bound on equal-parity pairs. With unit or larger integer path weights, \(U_0<1\) excludes the entire cell. Reusing a fixed minimizing polynomial on matching parity-prefixes makes the surviving upper masses additive, since discarded pairs only remove nonnegative terms. At any depth there are at most \(\lfloor U_0\rfloor\) live cells with upper mass at least one. Measured small \(U_0\) therefore pays all explored cells. None of these moment conditions is automatic for broad dense charts.

## Exact controls

Run `python3 experiments/scalar_replica_windows.py`. On \(n=16,p=1153,\omega=194\), the independent original audit gives 32 words at energy four and none below. Use \(M=96\), multiplier ratio 11, and tiled root windows of length 97. The replicas alternate opposite signs on physical site zero, and their reflected half excludes that site. Each has four actual native parents and their physical intersection is empty. The three-replica carry band contains just zero. Their independently named queries need 90 endpoint lookups and 36 compatible-pair tests after 480 physical half records and 1,350 placed half records. The separate all-discrepancies audit uses 3,161 tile pair tests on the same data.

At cap six, the first two replicas leave the centered band \([-8,8]\). Testing the first foreign target \(-8\) returns a parity-compatible pair with opposite signs on site zero. Its half-difference is \(1+X-X^6+X^{13}\), of energy four and checked in the original prime lattice. After 4,480 physical half records and 8,120 placements, the first-hit search uses 358 endpoint lookups and 1,175 candidate pair tests. An independent audit at the same input target computes moments on 75 left and 43 right parity footprints. It finds 22 equal-parity pairs with total squared disparity 352, using 32 matching-coordinate products after the marginal marks. The raw cross product would have 40,297 pairs. This finite control uses explicit half tapes. Their sizes and the cost of acquiring the named cells remain part of the general search problem.

The arithmetic replay also compares the affine-band solver with direct residue checks on 1,600 random clipped cells. It certifies 1,386 empty cells and 95 exact target bands, with 119 explicit carry fallbacks. A 127-bit example admits three raw carry multiples in its first interval. A stride comparison fixes one carry and the final progression contains one exact common score.

For adaptive allocation across shared prime windows, see [adaptive shared-prime windows](ADAPTIVE_SHARED_PRIME_WINDOWS.md).
