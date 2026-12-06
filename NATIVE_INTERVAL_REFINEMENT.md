# Exact refinement of a native target interval

Given integer weights \(c_i\), a modulus \(p\ge2\), and an interval \(I\) of \(\ell\) consecutive residues starting at \(r\), find a signed integer word of squared energy \(B\) with \(\sum c_ix_i\bmod p\in I\). The native minimum search uses \(c_i=\omega^i\), \(r=0\), \(\ell=1\). One computation handles both halves and all magnitude profiles. A completed empty search is an exact decision.

At cut \(i\) and prefix energy \(e\), let \(A_i(e)\) and \(C_i(B-e)\) be the distinct attainable residues of the prefix and suffix. Set
\[
 W=\max_i\sum_{e=0}^B\min\{|A_i(e)|,|C_i(B-e)|\}.
\]
The algorithm takes \(\operatorname{poly}(n,B,d,\log p,\log q)(1+W)\) bit operations for polynomial-cost linear digit updates on \(d\)-dimensional readings over the prime field of size \(q\), plus input reading and coefficient reduction. It returns actual words spanning the readings of all accepted words. Existence uses the constant reading. The sets defining \(W\) appear only in the running-time proof.

## Exact completion at increasing precision

Write \(h=\min(B,n)\). Handle zero energy directly. At scales \(Q=1,2,4,\ldots\), use the following rounded digit and signed error.
\[
 z_i=\left\lfloor Qc_ix_i/p+1/2\right\rfloor,\qquad E_i=Qc_ix_i-pz_i.
\]
A state records the layer, energy grade and \(t=\sum z_i\bmod Q\). A forward pass propagates the minimum and maximum attained sum of errors to each state. A nonzero digit contributes at most \(p/2\) in absolute error. At a terminal state of energy \(B\), the lifted integer residues lie between \((pt+E_{\min})/Q\) and \((pt+E_{\max})/Q\), modulo \(p\). Both endpoints are integers because each is attained. Retain the state if this range meets a translate of \(I\) by a multiple of \(p\). A backward pass keeps the reachable states leading to a retained terminal state. Call these states live.

At scale \(2Q\) admit a residue at the same layer and grade only within cyclic distance \(h\) of twice a previously live residue. The implementation uses \(\min(e,i)\) at prefix grade \(e\) and length \(i\). The difference between rounding \(2x\) and doubling its rounded value has magnitude at most one. Every path to a true target therefore passes every guard. An envelope intersection can be spurious, so the final test uses actual words.

Stop at the first \(Q\) with \(Q\ell\ge4hp\). Within a terminal state the lifted range has diameter at most \(hp/Q\le\ell/4\). Its intersection with the periodic target is empty, full, an initial or final segment, or both end segments. Indeed a strictly interior component with rejected integers on both sides would require a diameter of at least \(\ell+1\). For \(\ell=1\) all attainable integers in the cell coincide.

At the final scale retain priority-greedy bases in increasing and decreasing exact error order at each live state. A greedy basis spans all records through every cutoff in its order. Each fixed digit translates the error by a constant and updates the feature by a linear map. Extending the two bases and merging states consequently preserves the span for both one-sided cutoffs by induction. Filter the terminal representatives by their true labels and take a basis of their union. This also covers two disjoint end segments.

## Charging both children

Use the circle of circumference \(Q\). Each live state lies on a physically valid path of the current guarded graph. Let \(a,c\) be the actual prefix and suffix residues along this path. Its prefix state \(t\) lies within \(h/2\) of \(Qa/p\). The terminal state lies within \(h/2\) of the projection of \(I\) because its terminal envelope meets \(I\). Subtracting the rounded suffix incurs at most another \(h/2\). Thus \(t\) also lies in the projected interval translated by \(-Qc/p\), enlarged by \(h\) on each side. The actual word can miss the target while both estimates hold.

At all executed scales \(Q(\ell-1)/p<8h\) for \(h\ge1\). A prefix key accounts for at most \(h+1\) integer states of that grade. A suffix key accounts for at most \(10h+1\), improving to \(2h+1\) at a singleton. Taking the smaller count proves the bound \((10h+1)W\) on live states per layer. The next scale generates at most \(2h+1\) states per previously live state at that layer. The first scale uses at most \(B+1\). There are \(O(\log(2+hp/\ell))\) scales and \(2\lfloor\sqrt B\rfloor+1\) digits per transition. This accounts for discarded states, transitions, basis work and operand lengths.

If the physical shell has \(N\) words then \(W\le\sqrt{(B+1)N}\). The product of the two distinct label counts at each grade is bounded by the product of the two word counts. The latter products sum to \(N\). Apply Cauchy–Schwarz after bounding the smaller count by the square root of the product. This argument also allows prefix-cost constraints. The suffix starts at the specified layer and grade and must pass all remaining constraints.

The parameter has a first-shell limitation. Fix a shortest native word with support \(s\ge2\) and a cut splitting its supported sites into groups of sizes \(\lfloor s/2\rfloor,\lceil s/2\rceil\). Distinct sign assignments to either half's magnitudes give distinct half residues. A collision would give a nonzero integral native half-difference of energy strictly below the minimum. Thus \(W\ge2^{\lfloor s/2\rfloor}\), including under cost-only restrictions retaining that word. This is a lower bound on \(W\). The actual live width also depends on the common target.

## An orbit cut that preserves every shell

For a homogeneous native shell, process coefficients in cyclic order and keep words satisfying
\[
 n\sum_{i<k} x_i^2\le kB,\qquad 1\le k\le n.
\]
Start just after a maximum of the cyclic partial sums of \(n x_i^2-B\), including the starting sum. Their sum over a full period is zero. Every partial sum after this start is nonpositive. Multiplication by \(X\) rotates the energies, including the sign change at wraparound, and preserves the original native equation. At least one rotation passes, so emptiness in this restricted search certifies emptiness in the original shell. The test uses the existing layer and grade.

Two maximizing positions differ by a multiple of \(n/\gcd(n,B)\). Thus at most \(\gcd(n,B)\) of the \(n\) rotation indices qualify. Double-counting pairs of words and indices bounds the restricted domain by \(\gcd(n,B)N/n\), including for words with rotational stabilizers. When \(\gcd(n,B)=1\) there is exactly one qualifying index. For a rotation-invariant graph with several coefficient rows take the sum of their squared energies at each site and rotate the rows together. The cut still preserves an optimum. The scalar algorithm here prices a single congruence. A graph with several independent congruences requires a bound on their joint cost.

## Two-sided measurement tests

Require a written scalar mark \(uT_{1,x_1}\cdots T_{n,x_n}v\) to be nonzero over a finite field. At each geometrically live state compute the span of reachable prefix rows and the span of suffix columns leading to eligible terminals. Keep the state if their pairing is nonzero, and use these states for the next scale's guard. A prefix and suffix representative at a common state concatenate legally. Hence a nonzero pairing is equivalent to the existence of a marked path at this scale. The final search verifies both the mark and the residue.

Every nonzero native word can be rotated to have a nonzero last digit. A shortest native word of energy \(B<n\) at an odd prime has an odd digit, since an all-even word could be halved. It has a zero digit as well. Some adjacent cyclic parities differ, so a rotation places that change across the endpoints. Thus \(x_0+x_{n-1}\bmod2\) gives another minimum-preserving mark. Its two-dimensional digit updates are invertible. These two marks are used separately.

For an **unknown linear mark**, compute at each group \(g\) (one layer, grade and rounded residue) the space \(V_g\) of terminal features spanned by paths through it. In general propagate prefix feature vectors forward and suffix update matrices backward. Matrix space has dimension at most \(d^2\), and products of span bases generate \(V_g\). For additive binary digit readings the replay uses bilinear concatenation of homogenized prefix and suffix rows.

At a fixed layer, visit groups in a fixed order. Select a group whenever its space enlarges the span of the groups selected in this pass. Remove the selected groups from the pool and repeat for \(K\) passes. Keep their union, of size at most \(Kd\). Every group distinguished by a functional active on at most \(K\) groups is kept. Indeed, while any of its active groups remains, at least one active group must be selected in that pass to span the remaining pool.

Suppose a desired word has the following property at every layer and nonterminal scale of this procedure. Some functional is nonzero on its terminal feature and active on at most \(K\) groups in that layer. The functional may differ by layer and scale. Then the desired path survives by induction, without supplying any functional. After the first scale at most \((2h+1)Kd\) states per layer are generated. All work is polynomial in the explicit parameters and \(\log p\). An unsuccessful run that dropped groups returns **unknown**. Coverage of high-support minima by sufficiently selective measurements remains open.

## Restarting in a smaller feature space

There is a way to account for discarded groups without guessing the distinguishing functional. Use homogeneous features with constant coordinate one over a written finite field. The replay specializes to the binary field. Let \(H\) be a linear subspace of candidate terminal features, initially the entire feature space of dimension \(d\). An empty result in a recursive call will mean that **no desired word has its feature in \(H\)**. Any positive result must be a verified word for the original query. This asymmetric contract avoids carrying \(H\)-membership as an extra state.

At each layer of a nonterminal scale form \(U_g=V_g\cap H\).

* If \(U_g\) contains no vector with constant coordinate one, this group cannot contain the sought path in \(H\).
* If \(U_g\) contains such a vector and is proper in \(H\), record a recursive call on \(U_g\). Every sought path through this group is covered by that call. The call restarts from the original input, so subsequent deletions in the current graph do not affect its coverage.
* For the remaining groups \(H\subseteq V_g\). Keep up to \(K\) of them in the scale guard. Record a saturation event if more than \(K\) occur in this layer. The event can be checked by elimination on \(K+1\) distinct group spaces.

At the final singleton resolution any surviving physical path gives a verified answer, even if its feature lies outside \(H\). Otherwise finish the recorded proper-subspace calls. If none succeeds and neither this call nor an unresolved child saturated, then no sought word has feature in \(H\). To prove this assertion, track a hypothetical word. At the first discarded group on its path, its normalized feature belongs to \(U_g\), leaving either a recorded child or a saturation event. If it survives every scale the final search finds an answer. Induction on \(\dim H\) proves the contract. Duplicate subspaces can be merged.

After scale one, the \(K\)-group guard generates at most \((2h+1)K\) groups per layer. A call consequently spawns at most
\[
 J=O\big((n+1)[B+1+(2h+1)K]\log(2+hp)\big)
\]
proper-subspace calls. Since each restart lowers dimension, the entire computation, including unsuccessful branches, costs \((1+J)^{O(d)}\) times polynomial local work. This is quasipolynomial for polylogarithmic \(d\), quasipolynomial \(K\), and polynomial \(n,B,\log p\). It gives a verified word, an exact empty result, or an unresolved saturation event. The proof uses linear algebra, so its parameter dependence involves the bit length of the field size. For a small field and small dimension one can also enumerate the feature values and enforce each via a finite-state filter. In the saturation case the group spans can each contain all of \(H\) without containing a common *attained* feature. Converting that event into an additional exact cut or a native witness is the remaining obligation for this search.

When an affine child search has word energies at most \(R=\lceil B/2\rceil\), a sufficiently late saturation gives a **short homogeneous word** directly. This requires that two child words with the same actual residue have difference in the original lattice, as for a native coordinate block embedded by zeros. Choose an actual complete representative for each of \(K+1\) saturated groups in one layer by following a reachable prefix and an eligible suffix. The representatives are distinct and their keys lie within cyclic distance \(hp/Q\) of the named singleton, where \(h\) bounds the number of nonzero digits. If
\[
 K+1>2n\min\{p,2\lfloor hp/Q\rfloor+1\},
\]
one residue occurs more than \(2n\) times. A zero in that bucket already pairs with a short nonzero word. Otherwise two representatives have positive dot product. For pairwise nonpositive dot products, normalize the words to unit length. Their \(k\times k\) Gram matrix has squared Frobenius norm at least \(k^2/n\) by rank and trace, and at most \(2k\) since \(g_{ij}^2\le-g_{ij}\) off the diagonal and \(\sum g_{ij}\ge0\). Thus \(k\le2n\). An integral positive dot product is at least one, so the nonzero difference has energy at most \(2R-2\le B\). Exact pair comparisons recover it. At intermediate scales the number of nearby actual residues can still be exponential.

## One exposed child on a conductor path

A separate recursion keeps both extreme priority bases for each child's raw integer evaluation at each legal energy. At an affine node, try each child, every energy split, and each representative on that side. Subtract its actual residue and recur on the opposite child with the remaining energy. With at most \(L\) representatives per side and energy, the full binary-conductor search costs \((2(B+1)\max(1,L))^{\log_2 n}\) times polynomial local work. It returns an admissible word at the specified energy and residue if some witness has an exposed child at each split on a single oriented path of remaining calls. An unsuccessful search supplies no exclusion for unexposed words.

## Verified cases

| Native input and search | Minimum squared energy | Peak live states at the minimum |
| --- | ---: | ---: |
| \(n=32,64,\ p=(3^n+1)/2,\ \omega=3\), each degree in forward order | 10 | 29 |
| \(n=64,\ p=67073,\ \omega=1266\), forward order | 4 | 1,545 |
| Same input, nonzero last digit | 4 | 379 |
| Same input, differing endpoint parity | 4 | 580 |
| Same input, prefix-energy cut, forward / reverse order | 4 | 232 / 147 |

The unmarked run with a live cap of 1,000 reaches its cap at energy four. Raising the cap to 1,600 recovers \(-1-X^{18}-X^{41}+X^{44}\) in forward order. The reverse prefix-energy search recovers \(1-X^3-X^{23}-X^{41}\). These shell runs check every lower energy. The parity mark removed 47,232 layer-state visits by zero pairings despite invertible digit updates.

One pass of unknown-mark selection found minima on \(n=8,p=337\) and \(n=16,p=97\) after dropping groups. Up to four passes with the same coordinate-parity features returned unknown on the degree-64 example. On the degree-8 input, the two extreme child lists in the all-positive orthant had no matching pair at any split of energy six. Recursing on the opposite child recovered \(1+X^3+2X^7\). Independent unrestricted enumeration checked the lower shells.

On \(n=8,p=97,\omega=8\), the smaller-space recursion found \(X+X^3+X^6+X^7\) at energy four in 18 distinct subspace calls. Both the initial scan alone and one pass of the earlier selection rule returned unknown. Four retained full-space groups sufficed to certify all cheaper shells empty. The five-bit digit feature was selected in a small fixture search. Another audited query with one actual solution returns unknown and exhibits two distinct groups spanning the same one-dimensional feature space. This illustrates the outstanding saturation case.

The standard-library replays check rotation coverage and its tie bound on 6,642 signed words. They also cover 112 random shell/ball span comparisons, every live-state distance bound across 81 singleton runs including a composite modulus, and 96 fixed-mark systems at two multipliers.

~~~sh
python3 experiments/native_coarse_interval.py
python3 experiments/native_character_search.py
python3 experiments/native_coarse_svp.py
python3 experiments/native_coarse_svp.py --cycle-cut
python3 experiments/native_marked_refinement.py
python3 experiments/native_blind_windows.py
python3 experiments/native_rank_cuts.py
python3 experiments/native_endpoint_opposite.py
~~~

The conductor tree also admits a joint search over both children using exterior progressions and disjoint root rotations. [Exact target convolution](EXTERIOR_TARGET_CONVOLUTION.md)
