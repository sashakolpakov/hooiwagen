# Learning a native multiplier from surviving residues

On the degree-eight input \(p=401\), two rounded congruences leave 70 words on the first occupied grade. Fourteen observed foreign residues suffice to select a third multiplier. The three congruences retain exactly the 16 native words. An independent exhaustive check proves that every conjunction of rank at most two leaves at least 18 foreign words on this grade. [Executable replay](../code/experiments/native_progression_multiplier.py)

## The quantity being optimized

Let \(p,q\) be distinct odd primes, let \(h\) be the original row modulo \(p\), and let the physical domain satisfy \(\|x\|_1\le B<q/2\). A signed integer grade \(\|x\|_2^2=B\) has this digit-sum bound. Write \(s=h\cdot x\bmod p\), and let \(R(t)\) be the coordinatewise nearest-integer rounding of \(q\operatorname{center}_p(th)/p\), reduced modulo \(q\). The actual test accepts when \(2|\operatorname{center}_q(R(t)\cdot x)|\le B\). Every native word passes. An accepted word necessarily satisfies the wider condition
\[
                 |\operatorname{center}_p(ts)|\le R,\qquad
                 R=\lfloor pB/q\rfloor .
\]
Indeed, rounding contributes at most \(B/2\) to the dot product, and the accepted reading is within \(B/2\) of a multiple of \(q\). These two errors account for the full \(B\). [Rounded-row construction](NATIVE_CONGRUENCE_CUTS.md)

Start from a span \(V\subseteq\mathbb F_q^n\) and a conjunction of supplied tests in that span. A grade transfer keeps the exact word count at each auxiliary reading and representatives of up to two distinct original residues. A state with only one represented residue assigns it the entire count. A state with two represented residues assigns each weight one and leaves the rest unassigned. Translation through one digit preserves distinctness, so this summary certifies a homogeneous state and detects each state containing a foreign word. Summing over passing states gives lower weights \(w_s\) and unassigned mass \(U\). The numerical values of the original residues come from actual words. [Transfer implementation](../code/experiments/native_congruence_subsample.py)

Choose a multiplier by minimizing the observed foreign weight in its wider band,
\[
                  H(t)=\sum_{s\ne0} w_s\,\mathbf1
                        \{|\operatorname{center}_p(ts)|\le R\},
                        \qquad t\in\mathbb F_p^\times .
\]
At most \(H(t)+U\) foreign words can pass the additional **actual** test. Repricing the conjunction certifies the resulting population and a native witness whenever every surviving state is homogeneous of residue zero. Distinct scales with the same wider-band mask can have different actual populations.

## Learning and pricing a bounded progression

Suppose the \(m\) observed nonzero residues satisfy \(s=c_s\cdot g\bmod p\) for some unknown \(g\in\mathbb F_p^d\), with integer vectors \(c_s\in[-C,C]^d\). For fixed \(d\), the following deterministic search pays for the numerical height \(C\).

1. Try up to \(d\) observed labels as pivots and assign a vector in \([-C,C]^d\) to each. Solve the pivot equations for \(g\) over \(\mathbb F_p\), taking any solution when there are free coordinates. Test the fitted progression on every label by enumerating its bounded coefficient vectors.
2. To see completeness, take pivots whose true coefficient vectors span the other true coefficient vectors modulo \(p\). Every solution of those pivot equations has the correct dot product with each true coefficient. Enumerating at most \(\sum_{j=0}^d\binom{m}{j}(2C+1)^{dj}\) guesses thus finds a fit whenever one exists. Any verified fit suffices since \(H(t)\) depends only on the actual residues.
3. For a fitted \(g\), set \(z_j=tg_j\bmod p\) in \([0,p-1]\). In the \(d\)-dimensional box form the hyperplanes \(c_s\cdot z=kp\pm R\) for all relevant wraps. There are \(O(m(1+dC))\) hyperplanes. On every cell, including its lower-dimensional faces, \(H\) is constant. Test realizability by an integer program imposing the cell inequalities, \(1\le t<p\) and \(z_j=tg_j-pu_j\). These equations impose the same \(t\) in every coordinate. Clear strict facets by integrality. Fixed-dimensional arrangements and integer feasibility give a representative of every realizable cell in time polynomial in \(m,C,\log p\) and the written weights at fixed \(d\).

An affine progression with an unknown offset is handled by subtracting one observed residue \(s_0\) from all the others. The difference coefficients have height at most \(2C\). In the cell computation, include the known additional generator \(s_0\) with coefficient one in every original label. This also covers a single observed label.

In dimension one, choose a pivot \(s_0\ne0\) and try \(g^{-1}=j/s_0\bmod p\) for \(1\le j\le C<p/2\). The unknown sign of the pivot coefficient can be absorbed into \(g\). Check the centered coefficients of all observed labels. The replay tries every pivot and takes a minimum-height fit within the supplied cap. For \(z=tg\bmod p\), symmetry restricts the search to \(1\le z\le(p-1)/2\). For each absolute coefficient \(c=|c_s|\) and wrap \(k\), the accepted integer interval is the intersection of that half-period with
\[
        [\lceil(kp-R)/c\rceil,\lfloor(kp+R)/c\rfloor].
\]
Sweep its two endpoints with weights \(+w_s,-w_s\), placing the negative event one integer after the inclusive right endpoint. At most \(O(m(1+C))\) intervals are generated. Try one representative from each minimizing segment until an actual test certifies success or the segment list is exhausted. Failure of these representatives can leave other scales inside a segment untested. [Rank-one implementation](../code/experiments/native_progression_multiplier.py)

An optional sampling version uses independent uniform words from the current accepted domain when the same transfer provides exact prefix counts for unranking. Score a sample by one if it is foreign and passes the wider band, and zero otherwise. With \(N\ge\log(2(p-1)/\delta)/(2\epsilon^2)\) samples, Hoeffding's inequality and a union bound give simultaneous additive error \(\epsilon\) for the population fractions of all \(p-1\) scales with probability at least \(1-\delta\). An exact empirical minimizer is then within \(2\epsilon\) of the best wider-band fraction. This bound permits fitting the progression on that same sample. The fitting, sweep and sampling costs remain payable, and actual membership is checked by the original transfer. The replay uses the deterministic state summaries.

## Finite comparison

To lower-bound the **additional** rank from \(V\), the replay prices every rounded guard already available in \(V\). Put \(A=q\mathbb Z^n+\operatorname{span}_{\mathbb Z}(\widetilde V)\) using lifted basis rows. A multiplier with \(R(t)\in V\) gives a vector of squared norm at most \(np^2/4\) in \(pA+\mathbb Z qh\), by subtracting the rounded lift from \(tqh/p\) and multiplying by \(p\). Since \(h_0=1\), the first coordinate recovers \(t\bmod p\) after division by \(q\bmod p\). Complete exact sphere enumeration in degree eight and a rounded-row membership check give the whole old-span menu. A foreign witness surviving that menu proves that at least one additional rank is necessary. The enumeration cost depends on this lattice and radius.

| First occupied signed grade | \(p=401,\ \omega=268,\ q=29,\ B=5\) | \(p=881,\ \omega=767,\ q=31,\ B=7\) |
|---|---:|---:|
| Pilot multipliers | 326, 94 | 307, 138, 244 |
| Full old-span menu size / sphere nodes | 4 / 23 | 6 / 43 |
| Old passing population / observed foreign residues | 70 / 14 | 68 / 12 |
| Observed native weight / unassigned weight | 6 / 42 | 16 / 0 |
| Height cap / attained height / inverse generator | 64 / 35 / 94 | 128 / 90 / 138 |
| Pivot trials / swept cells | 896 / 136 | 1,536 / 288 |
| Best \(H(t)\) / best at an observed witness antipode | 2 / 3 | 2 / 12 |
| Tested representatives (scale, actual population) | (164, 16) | (650, 18), (406, 18), (249, 16) |
| Old rank / certified new rank | 2 / 3 | 3 / 4 |

The program first locates the first occupied grade with the witness-driven baseline, certifying all smaller signed grades empty. Across these grades through the first hit the baseline used 18 transfers and 28,176 transitions at \(p=401\), and 33 transfers and 112,081 transitions at \(p=881\). The renewal starts again on that grade with the listed pilot budget. It receives the grade but uses none of the baseline's final witness, count or later rows. The plane comparison at \(p=401\) was chosen after inspecting small primes and resolutions.

The renewal at \(p=401\) used 4,179 transitions for the observed weights and 10,545 other transfer transitions across four pilot and verification calls. At \(p=881\) the corresponding counts were 14,355 and 69,451 across seven other calls. Both verified 16 native words and returned an original witness. Exhaustive multiplier scans independently checked every optimum of \(H\) on these small primes. The \(p=401\) audit also grouped all 200 available nonzero row lines into planes, with 35,904 plane visits counting revisits from different lines. Even after applying **every** available guard in each tested rank-at-most-two span, the smallest remaining foreign count was 18. Moreover, every actual foreign-witness antipode added to the pilot closure left at least two foreign words. This proves global rank three for this grade and resolution. At \(p=881\), the lower bound certifies one extra rank from the specified pilot span.

The fixed-\(d\) price concerns optimization of \(H\) on acquired records. The number of auxiliary states, the cost of closing the old span, and the ability of a wider-band optimum to certify the physical grade remain input-dependent.
