# Classical integral Gram-correction lists

Alexander Kolpakov — Advent 2026

**Working manuscript — Chapter \(15.*^{*}\) This chapter gives the complete classical list construction for the full quadratic Veronese and actual odd-row banks. The exact support blocks, elementary closed-ball enumeration and polynomial merge are proved below. The sharper general-rank bound separately cites exact CVP. A protecting reference and existence of a nearby positive completion remain distinct from this search; see the [general correction chapter](INTEGRAL_GRAM_COMPLETION_AND_ORIGINAL_READOUT.md).

## 1. The acquired problem and the classical conclusion

Let \(f:S\to \mathbb Z^{P}\) be a written tag in a specified basis of its ACTUAL value lattice, with \(\operatorname{span}_{\mathbb Z} f(S)=\mathbb Z^{P}\). Supply a rational polynomial \(p\) and its fully acquired coefficient system

\begin{align*}
 & T(H)=p  \iff   f(x)^{t} H f(x)=p(x) \text{ on } S, \\
 & H \in  \operatorname{Sym}_P(\mathbb Z). \tag{1}
\end{align*}

In the concrete cases below \(S=\mathbb Z^{N}\), so comparison of polynomial coefficients is exact. A compact description of an unexpanded identity system is not an input for free. The off-diagonal variable \(H_{ij}\) has coefficient \(2f_{i} f_{j}\). Supply any rational positive-definite reference \(H_{0}\); it need not satisfy (1).

Partition the unordered matrix coordinates \((i,j), i\le j\), into blocks such that each coefficient equation of (1) involves one block only. Distinct blocks are orthogonal for the Frobenius form

\begin{align*}
 & \langle A,B\rangle _{F}=\operatorname{tr}(AB)=\sum _{i} A_{ii} B_{ii}+2\sum _{i<j} A_{ij} B_{ij}. \tag{2}
\end{align*}

Integer normal forms either prove (1) has no integral solution or acquire its FULL solution set

\begin{align*}
 & H_{*}+K,    K=\bigoplus _{s} K_{s},    K_{s}=\ker _{Z} T_{s}. \tag{3}
\end{align*}

All coordinates and all equation right sides are retained. A desired coefficient outside the product span is an immediate inconsistency. Put \(m_{s}=\operatorname{rank} K_{s}, m=\sum _{s} m_{s}\) and \(b=\max _{s} m_{s}\). For \(m>0\) let \(g\) be the positive \(\operatorname{gcd}\) of all Frobenius pairings between an acquired integral basis of \(K\). For any rational squared radius \(R_{F}\) with \(0\le R_{F}\le g\), there is a deterministic classical algorithm listing EXACTLY all matrices

\begin{align*}
 & H \in  H_{*}+K,    \Vert H-H_{0}\Vert _{F}^{2}\le R_{F},    H>0. \tag{4}
\end{align*}

Its time is \(2^{O(b)}\) times a fixed polynomial in the explicit system size, \(P\) and its total written bit height. It includes all boundary ties. If \(m=0\), the unique \(H_{*}\) is tested directly, with no content convention needed.

For the full raw quadratic Veronese bank, \(b\le 2\). For the whole-source odd row bank in the canonical parity basis below, \(b\le 8\) at \(h=3\) and \(b\le 6\) at every odd \(h\ge 5\). Thus (4) is classically polynomial in the explicit data for both banks. This replaces the correction-list stage of the general processor. It does not acquire a protecting reference, prove that a positive completion lies in the searched ball, or replace a subsequent integral-unit algorithm.

## 2. A complete classical closed-unit list in small rank

Let \(K\) have a positive integral rank-\(b\) Gram and let \(t\) be rational in its real span. Enumerate the \(2^{b}\) classes of \(K/2K\). For each class \(a+2K\), solve exact CVP to \(t\), equivalently \(\mathrm{CVP} \in  2K\) at target \(t-a\), and let \(v\) be one nearest point in that class. Discard the class if \(\Vert v-t\Vert ^{2}>1\). Otherwise retain \(v\) and test the single additional candidate

\begin{align*}
 & w=2t-v. \tag{5}
\end{align*}

Retain \(w\) only if it belongs to \(a+2K\) and has squared distance at most one; deduplicate.

This gives the entire closed unit ball. Indeed distinct \(v,w\) in the same parity class differ by a nonzero vector of \(2K\), so \(\Vert v-w\Vert \ge 2\). If both lie in the closed unit ball about \(t\), the triangle inequality gives \(\Vert v-w\Vert \le 2\). Equality forces \(\Vert v-t\Vert =\Vert w-t\Vert =1\) and \(w=2t-v\). Hence each class has at most two such points, and if it has two, every nearest point supplied by CVP is one of this antipodal pair. A nearer third point is impossible by the same inequality. No tie-enumeration oracle is hidden in the CVP call.

The deterministic exact CVP contract is \(2^{O(b)}\) times a fixed polynomial in the rational Gram/target height. Micciancio–Voulgaris, Theorem 3.1 and Corollary 3.3, give the single-exponential dimension bound; their input-bit convention and the target-bit discussion explicitly keep polynomial height dependence. The rational-Gram interface uses exact rational inner products in that algorithm, as in the previously reviewed classical original-metric readout. Scaling to \(2K\) and translating \(t\)-a preserve polynomial heights. Thus the \(2^{b}\) calls, exact membership tests and (5) have the asserted cost. Rank zero has its sole point.

There is also a direct fallback sufficient for both constant-block bank theorems, without an exact-CVP call. Compute \(a 3/4-LLL\) basis \(v_{1},\ldots ,v_{b}\) of the normalized integral block, with size-reduced Gram–Schmidt coefficients. Its first vector has squared norm at least one. The Lovasz inequality and \(|\mu _{i+1,i}|\le 1/2\) give \(\Vert v_{i+1}^{*}\Vert ^{2}\ge \Vert v_{i}^{*}\Vert ^{2}/2\), hence every Gram–Schmidt length is at least \(2^{-(b-1)/2}\). Starting at coordinate \(b\) and working downward, enumerate integers in the interval allowed by the remaining squared-radius budget one. At each node its interval has length at most \(2/\Vert v_{i}^{*}\Vert \le 2^{(b+1)/2}\), independently of the numerical size of the rational target; its center is computed exactly from the already chosen coordinates. There are at most \((b+1)(1+2^{(b+1)/2})^{b}=2^{O(b^{2})}\) nodes. Exact rational squared comparisons include the endpoints, and the final test lists precisely the closed ball. LLL, the rational Gram–Schmidt data, integer interval bounds and every visited coordinate have polynomial written height; integer bounds are obtained by exact squared comparisons, without a numerical square-root oracle. Thus standard polynomial-time LLL plus this explicit triangular enumeration already gives a classical polynomial algorithm when \(b\le 8\). The sharper general \(2^{O(b)}\) bound uses the preceding sourced CVP route.

For later use, a separate dimension-polynomial bound holds for ANY integral rank-\(r\) lattice and ANY translated closed unit ball:

\begin{align*}
 & \text{ number } \text{ of } \text{ lattice } \text{ points } \le  \binom{r+5}{4}. \tag{6}
\end{align*}

For distinct listed points \(v,w, q(v-w)\) is an integer in {1,2,3,4}. In the \(r+1\) variables \((Y_{0},Y)\), the polynomials

\begin{align*}
 & F_{v}(Y_{0},Y)=\prod _{j=1}^{4} [Y_{0}-2b(v,Y)+q(v)-j]
\end{align*}

evaluate to 24 at \((q(v),v)\) and to zero at every other listed lift. They are linearly independent and have degree at most four, proving (6). This proof includes boundary points and arbitrary rational centers. The small-rank parity algorithm supplies enumeration; (6) will control merging, not serve as an enumeration oracle.

## 3. Projection, actual content and polynomial merging

Choose the blockwise integer kernel bases in (3), and let \(B_{s}\) be their Frobenius Grams. Cross-block entries vanish. The measured global content \(g\) divides EVERY entry of EVERY \(B_{s}\), so

\begin{align*}
 & Q_{s}=B_{s}/g
\end{align*}

is a positive integral Gram whenever \(m_{s}>0\). Using a larger separate block content without restoring a common physical scale would describe a different ball; we use only this one measured \(g\).

Write \(E=H_{0}-H_{*}\). Project \(E\) rationally onto the real span of \(K\), block by block. If \(t_{s}\) are its basis coordinates and \(E_{\perp}\) the remaining perpendicular part, put \(\delta ^{2}=\Vert E_{\perp}\Vert _{F}^{2}\). For all integer coefficient vectors \(z_{s}\),

\begin{align*}
 & \Vert H_{*}+\sum _{s} K_{s} z_{s}-H_{0}\Vert _{F}^{2} \\
 & =\delta ^{2}+\sum _{s} (z_{s}-t_{s})^{t} B_{s}(z_{s}-t_{s}). \tag{7}
\end{align*}

This retains offsets from inconsistent reference coefficients and from zero-dimensional blocks. If \(\delta ^{2}>R_{F}\), the answer is empty. Otherwise the remaining normalized budget is

\begin{align*}
 & R=(R_{F}-\delta ^{2})/g,    0\le R\le 1. \tag{8}
\end{align*}

For each nonzero block use Section 2 to list all \(z_{s}\) with \((z_{s}-t_{s})^{t} Q_{s}(z_{s}-t_{s})\le 1\). Merge these lists successively, retaining precisely the prefixes whose accumulated cost is at most \(R\). Costs are nonnegative, so every feasible complete tuple survives every prefix. Conversely every retained complete tuple obeys (7); after reconstructing \(H\), test \(H>0\) by exact rational elimination.

There is no exponentially large intermediate product. After any number of blocks, the retained prefixes lie in a translated closed unit ball in their integral orthogonal direct-sum lattice. If its rank is \(r\le m, (6)\) bounds that prefix list by \(\binom{r+5}{4}\le \binom{m+5}{4}\). Each next local list also has polynomial length by (6), so generating and filtering pairs costs a fixed polynomial in \(m\) and the number of blocks. All rational accumulated costs, projection coordinates and answers have polynomial written height: for example each listed coordinate satisfies \(|z_{i}-t_{i}|^{2}\le (Q_{s}^{-1})_{ii}\). Integer normal forms and rational inverses have polynomial output heights in the explicit input size. Together with the block CVP calls this proves Section 1, with no quantum call and no numerical-radius enumeration.

The original even-content observation still applies. For an integer identity \(C\), reduction of \(f(x)^{t} C f(x)=0\) modulo two gives \(\operatorname{diag}(C)\) dot \(f(x)=0\); actual \(f(S)\) spans \(\mathbb Z^{P}\), hence every \(C_{ii}\) is even. Thus \(\operatorname{tr}(CD)\) is even for all integer identities \(C,D\), and a nonzero correction lattice has \(g\) divisible by two. The algorithm measures \(g\) exactly; it does not silently replace a larger content by two or assume that this radius contains a completion.

## 4. Raw monomial banks and the full quadratic Veronese

Suppose \(f_{i}=x^{E_{i}}\) are distinct written monomials and their actual whole-source value lattice is \(\mathbb Z^{P}\) in this RAW basis. Group the unordered matrix entries by the exponent sum \(E_{i}+E_{j}\). Within such a group the one coefficient equation has weights one on a diagonal entry and two on an off-diagonal entry. Different groups use disjoint matrix coordinates. Thus (3) holds, and a group of \(M\) entries has kernel rank \(M-1\). The input cost includes acquiring or proving the raw actual-lattice premise; it is false for general high-degree monomial banks without that check.

Consequently, if each exponent sum has at most \(M\) factor pairs, (4) has cost \(2^{O(M)}\) times polynomial explicit size and height. Exponents are stored in binary; collecting pair sums does not require a dense expansion to the numerical degree. A desired \(p\) is compared with those collected coefficients, and any extra nonzero coefficient is rejected.

For \(\Phi _{2}(x)=(x_{i} x_{j})_{i\le j}\), the raw value lattice really is \(\mathbb Z^{P}, P=N(N+1)/2\): \(\Phi _{2}(e_{i})\) supplies each square coordinate, and \(\Phi _{2}(e_{i}+e_{j})-\Phi _{2}(e_{i})-\Phi _{2}(e_{j})\) supplies each mixed coordinate. Every degree-four monomial has at most three unordered factorizations into degree-two monomials. Indeed its four variable occurrences can be partitioned into two pairs in three ways; repetitions only identify choices. Hence all correction blocks have rank at most two, regardless of \(N\), the source Gram, reference or coefficient heights. The full Frobenius ball (4), including an off-family reference and all ties, is therefore deterministically polynomial-time enumerable for this entire bank.

## 5. The actual odd row bank and constant support blocks

Fix odd \(h\ge 3\) and \(\Psi _{h}(x)_{ij}=x_{i}^{h-1}x_{j}\), with \(P=N^{2}\). Its actual value lattice on \(\mathbb Z^{N}\) is

\begin{align*}
 & \Gamma =\{X \in  \operatorname{Mat}_{N}(Z): X_{ij}=X_{ji} \bmod 2 \text{ for } i<j\}. \tag{9}
\end{align*}

All values satisfy this parity. Conversely values at \(e_{i}\) and \(e_{i}\pm e_{j}\) supply \(E_{ii}\) and \(E_{ij}\pm E_{ji}\) by integer subtraction, so these are an acquired basis of the exact lattice. Use the canonical basis \(E_{ii}, E_{ij}+E_{ji}, E_{ij}-E_{ji}\). The feature COORDINATES in that basis are

\begin{align*}
 & f_{ii}=x_{i}^{h}, \\
 & f_{ij}^{+}=(x_{i}^{h-1}x_{j}+x_{j}^{h-1}x_{i})/2, \\
 & f_{ij}^{-}=(x_{i}^{h-1}x_{j}-x_{j}^{h-1}x_{i})/2. \tag{10}
\end{align*}

They take integer values and span \(\mathbb Z^{P}\). Although their written polynomial coefficients are rational, (1) is an integer-Gram problem in exactly this actual basis.

Every monomial of a feature in (10) has its exact variable support \(\{i\}\) or \(\{i,j\}\). Every nonzero monomial in a product \(f_{a} f_{b}\) therefore has exact support \(S=\operatorname{supp}(f_{a}) \cup \operatorname{supp}(f_{b})\), of size at most four. Coefficient cancellation cannot produce a smaller support. Partition matrix entries by this union \(S\). All polynomial equations split by \(S\), and Frobenius is orthogonal across these disjoint matrix-coordinate blocks. There are \(O(N^{4})\) blocks. A support \(S\) contains at most \(|S|^{2}\le 16\) feature coordinates, giving the immediate uniform bound of 136 matrix entries per block.

The sharper ranks are also elementary. Within each pair support, passing from the two raw oriented features to \(f^{+},f^{-}\) is invertible over \(Q\). This transformation preserves the union-support spaces of quadratic matrix coordinates, so their dimensions and polynomial-image ranks can be counted in raw coordinates. The counts are:

| exact support size | matrix entries | image rank, \(h=3\) | kernel rank, \(h=3\) | image rank, odd \(h\ge 5\) | kernel rank, odd \(h\ge 5\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 1 | 0 |
| 2 | 8 | 5 | 3 | 7 | 1 |
| 3 | 18 | 10 | 8 | 12 | 6 |
| 4 | 12 | 6 | 6 | 6 | 6 |

For support two, the four raw feature exponents in one coordinate are \(0,1,h-1,h\). Excluding the two support-one squares, their distinct pair sums are \(\{1,2,h-1,h,h+1,2h-2,2h-1\}\); these collapse to five when \(h=3\) and are seven otherwise. There are eight matrix entries. For support three, six entries pair a singleton with a disjoint oriented edge; twelve pair two intersecting oriented edges. Their exponent patterns are permutations of \((h,h-1,1), (2h-2,1,1)\) and \((2,h-1,h-1)\). These give respectively six, three and three different monomials for \(h\ge 5\); at \(h=3\) the last three coincide as (2,2,2). For support four, the three disjoint edge matchings give twelve oriented products; their monomials are specified by the six choices of the two variables with exponent \(h-1\), the other two having exponent one. Monomials are independent, proving every image rank in the table.

Thus \(b\le 8\) for \(h=3\) and \(b\le 6\) for every odd \(h\ge 5\). Each product in (10) has at most four monomials and denominator at most four. Exact exponent comparison automatically handles all coincidences. Constructing (1), its support blocks and their integer kernels costs polynomial work in \(N\), log \(h\) and the written coefficient heights; there is no \(N^{h}\) expansion. Section 3 now lists the COMPLETE Frobenius correction ball classically in that price. Evaluation of tags on large words and the later original-word reader retain their separately charged numerical-\(h\) height cost; this sparse identity-list theorem does not remove it.

## 6. Basis, metric and coverage boundaries

The row conclusion uses Frobenius in the canonical ACTUAL parity basis (10). The basis is acquired explicitly, not inferred from a saturation. Transporting a metric/reference into it is rational and exact. An arbitrary further integer rebasing generally changes Frobenius and may destroy its block orthogonality. Likewise the intrinsic form \(\operatorname{tr}(H_{0}^{-1} A H_{0}^{-1} B)\) generally couples support blocks. The same classical argument applies to another form only after its integral block-orthogonality and normalization have been verified. The general intrinsic correction processor retains its previous quantum guarantee.

Restrictions to congruence sources or other actual value sublattices can also change the feature basis and couple these blocks. They require their own acquired decomposition; the whole-source statements above do not silently pass to them. Polynomial identities modulo a source ideal must likewise be checked for support coupling rather than treated as unrestricted coefficient identities.

Every returned matrix is an actual positive integral metric with the prescribed pure function \(p\). If the separate source/readout hypotheses ensure that \(p\) takes value one at a retained original minimum, any admitted completion protects that tag and the existing unit-list/readout procedure applies. This note supplies an exact classical search of the measured neighborhood, including an honest empty answer. It asserts neither a universal nearby integral completion nor an all-input minimum-retention theorem.

The general correction lattice, exact perpendicular offset, even-content observation and degree-four list bound are developed in [INTEGRAL_GRAM_CORRECTION_LATTICES_AND_QUANTUM_METRIC_ACQUISITION.md](../research-audits/global-unconditional-audit-2026-12-06/INTEGRAL_GRAM_CORRECTION_LATTICES_AND_QUANTUM_METRIC_ACQUISITION.md) and the corresponding manuscript chapter. The exact odd-row arithmetic and projective reader are in [LARGE_ODD_ROW_TAGS_EXACT_PARITY_VALUES_AND_INTEGRAL_PRODUCT_METRICS.md](../research-audits/global-unconditional-audit-2026-12-06/LARGE_ODD_ROW_TAGS_EXACT_PARITY_VALUES_AND_INTEGRAL_PRODUCT_METRICS.md). This continuation replaces their Frobenius LIST operation on the two specified banks by the block construction above; it leaves their other scopes unchanged.

External algorithmic input: \(D\). Micciancio and \(P\). Voulgaris, [A deterministic single exponential time algorithm for most lattice problems based on Voronoi cell computations](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf), Theorem 3.1, Corollary 3.3 and the explicit basis/target bit-height clauses. The imported contract is exact deterministic CVP, not a reproduction of its internal proof; the constant-block conclusions also follow from the elementary enumeration proof above. The previously reviewed [CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md](../research-audits/global-unconditional-audit-2026-12-06/CLASSICAL_HOMOGENEOUS_BINARY_UNIT_TAG_READOUT.md) uses the same rational-Gram interface. All support counts, parity-list completeness, offset bookkeeping and polynomial merging above are proved directly.
