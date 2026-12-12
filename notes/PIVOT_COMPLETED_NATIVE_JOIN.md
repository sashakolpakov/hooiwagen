# From a near collision to a native word using one exact pivot

Signed rotation permits [one fixed Gaussian pivot](FIXED_GAUSSIAN_PIVOT.md) on a native input. A [quotient-digit transfer](QUOTIENT_STENCIL_PIVOT_JOIN.md) bypasses both lists when its measured width fits.

Write \(\sigma(x)=\sum_i \omega^i x_i\bmod p\) for the native prime check and \(q(x)=\sum_i x_i^2\). A same-parent allocation difference is one way to produce a short native word. With disjoint whole-site choices every difference has coordinate energy bounded by its parent's energy at the same site. Two local dictionaries can already detect exact label coincidences. [Same-parent cuts](SAME_PARENT_HALF_SYNDROME_CUTS.md)

## A one-interval pigeonhole certificate is rigid at the first shell

Take \(s\ge2\) nonzero single-site columns \(v_i=b_iX^{j_i}\) on distinct sites, with \(\sum_i b_i^2\le\mu\), the true native minimum. Assume \(\sigma(v_i)\ne0\). Consider all \(2^s\) whole-site allocations for these columns. At any nonzero common gauge \(t\bmod p\), place each local pair \(\{0,t\sigma(v_i)\}\) on its shortest cyclic arc, of integer length \(a_i>0\). Orient the corresponding column so its scaled residue is \(a_i\), absorbing a known endpoint translation. The elementary image bound on all allocations is
\[
                 \min\bigl(p,1+\sum_i a_i\bigr).
\]
If this is strictly below \(2^s\), then the column energy equals \(\mu\). After sorting the \(a_i\), one necessarily has
\[
                        (a_1,\ldots,a_s)=(1,2,\ldots,2^{s-2},\,2^{s-1}-1).
\]
Here the entries before the final entry are the successive powers of two.

Indeed any repetition in the residue of a subset sum gives a nonzero native difference. It must use every occupied site to reach \(\mu\). Thus the two allocations are complements. All complement collisions occur at half the total residue. Two different pairs there would also give a collision between noncomplementary allocations, so there is at most one pair. There are at least \(2^s-1\) residues. A strictly smaller image upper bound must equal that number. The option \(p=2^s-1\) is impossible at a split odd prime \(p\equiv1\bmod4\). Consequently \(1+\sum a_i=2^s-1<p\), and reduction modulo \(p\) is injective on the containing integer interval. Every integer in that interval is attained. Sorted positive coefficients with this interval-completeness property satisfy \(a_1=1\) and \(a_j\le1+\sum_{i<j}a_i\). For \(j<s\) the strict inequality would give a repetition on a proper subcube. Equality for those \(j\) and the total sum give the displayed list.

Consecutive powers give nonzero native binomials \(2v_i-v_{i+1}\) in the oriented columns, for \(i\le s-2\). Hence each has squared energy \(4b_i^2+b_{i+1}^2\ge\mu\). Summing gives \((s-2)\mu<5\mu\), since the last site is excluded and has positive energy. Thus \(s\le6\) for arbitrary magnitudes. For unit magnitudes and \(s\ge3\) the first such binomial has energy five, so \(s=\mu\le5\). A smaller arc obtained after changing the common multiplier cannot evade this restriction. Restricting the allocation family or keeping separate interior holes changes the image bound and is outside this statement.

## Exact completion across two attained catalogues

Reserve an input site \(j\) with invertible native coefficient \(h_j=\omega^j\). Supply two catalogues of actual words \(u,v\) on disjoint sets away from \(j\), with their original squared energies. The missing digit is arbitrary integral. Divide all keys by \(h_j\). For a left word with key \(r\), set \(x=-r\bmod p\) in \([0,p-1]\). If the right word has key \(y\), the completion \(u+v+cX^j\) is native exactly when \(c\equiv x-y\bmod p\). The minimum obtainable energy from this left word is
\[
             q(u)+\min_{y}\bigl(q(v_y)+\operatorname{dist}(x-y,p\mathbb Z)^2\bigr),
\]
where \(v_y\) is a cheapest actual right word at its key. Keep separate queries for a nonzero left word or a nonzero right word to exclude the zero output. A pure pivot \(pX^j\) is also tried.

For each right key and energy \(e_y\), offer the parabolas \(e_y+(x-y-kp)^2\) for \(k=-1,0,1\). These shifts suffice for every physical query \(x\in[0,p-1]\). All parabolas have the same quadratic term. Sort their centers, compute their exact lower envelope by rational intersections, and binary-search it at each left query. Store the original word on each arc of the envelope. Its center \(y+kp\) gives the actual missing digit \(c=x-y-kp\). This is one use of the [sparse cyclic distance transform](JOINT_SYNDROME_SEARCH.md) where the query keys are supplied by the opposite physical half. The work after the lists are built is linear in their sizes up to sorting and binary-search factors, even for very large \(p\). It uses no scan of the right list at each query and no numerical \(p\)-table.

With an input ceiling \(B\), use every pivot \(j\) in one fixed physical order, and list both opposite sides through energy \(\lfloor B/2\rfloor\). Every nonzero word through \(B\) has some pivot where its accumulated energy first crosses half of its own total. At that pivot both side energies are at most \(\lfloor B/2\rfloor\). Thus a native minimum through the input ceiling is guaranteed to occur among these exact completion optimizers, including the pure-pivot case. The list construction is explicitly charged. It can still be large on dense inputs.

## Replays

At \(p=17,n=8,\omega=3\), the input row contains the three unoriented sites with lengths \(1,2,3\). Their eight subset sum paths occupy the seven consecutive integer scores \(0,\ldots,6\), with the central score repeated. Independent enumeration certifies native minimum three. This is a native example of the exact one-interval configuration.

The [exact pivot replay](../code/experiments/pivot_completed_native_join.py) builds the actual light lists from the input LLL ceiling. At \(p=47809,n=16\) it recovers energy eight from ceiling nine, checked by an independent half-ball audit. It pays 174,368 catalogue records, 478,284 parabola offers and 79,721 queries. The Cartesian join of the compressed residue lists would consider 10,397,988 pairs across the pivot menu.

At \(p=67073,n=64\) the replay recovers energy four from ceiling five, also certified independently by the [arithmetic join tree](TARGET_ARITHMETIC_JOIN_TREES.md). It pays 341,504 catalogue records, 1,002,756 parabola offers and 167,157 queries, against 131,765,164 possible compressed residue pairs. These are operation counts for different joins. The dense-input challenge includes acquiring the light lists or replacing them by a different paid source.
