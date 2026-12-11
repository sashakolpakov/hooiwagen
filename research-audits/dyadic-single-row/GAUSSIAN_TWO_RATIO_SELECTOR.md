# Two Gaussian ratios on a centered cyclic trajectory

Alexander Kolpakov

Let \(n=2m\) be dyadic and \(q>1\) odd. Units \(\xi,c_1,\ldots,c_r\bmod q\) with \(\xi^n=-1\bmod q\) specify coefficient words
\[
             y_{a,j}=[t c_a\xi^j]_q,\qquad 0\le j<n.
\]
Here \(t\bmod q\) is one common nonzero label, brackets give the centered integer residue, and the cost is the sum of all coefficient squares. For \(r\) fixed there is a **deterministic polynomial-bit search covering every unit label whose Gaussian trajectory on each track has at most two distinct successive ratios**. Their values, multiplicities, order and the winning label are all unknown. The two ratios may alternate at arbitrarily many positions. If a qualifying label attains the first nonzero-label grade, the algorithm returns a global minimizer. The ordinary first minimum also compares the nonzero zero-label axis of grade \(q^2\). For prime \(q\) every nonzero label is a unit. These include the fixed-rank prime reductions of arbitrary marked inputs, which do not guarantee the two-ratio property. [Cyclic reduction](SAME_RANK_CYCLIC_CUBE.md) · [Prime endpoint](PRIME_CANONICAL_FIRST_MINIMUM.md)

## The nearest Gaussian packet

Put \(s=\xi^m\bmod q\), \(S=\mathbb Z[i]\), \(\pi=\gcd_S(q,1+i s)\), and \(\rho=\bar\pi\). The ideal \((\pi)\) is the kernel of \(i\mapsto s\bmod q\). Indeed \(1+i s\) vanishes there and takes the unit value \(2\) at the opposite evaluation. The two linear factors of \(X^2+1\bmod q\) are coprime because \(q\) is odd. Thus \(\pi\rho=q\) and \(S/(\rho)\simeq\mathbb Z/q\). These computations use Gaussian Euclid and work without factoring \(q\). Write \(\gamma=(1+i s)/\pi\), a unit modulo \(\rho\).

On one track use the signed extension \(y_{j+n}=-y_j\) and normalized packets
\[
       z_j=(y_j+i y_{j+m})/\pi\in S,\qquad
       z_{j+m}=-i z_j,\qquad z_j=\gamma c_a\xi^j t\bmod\rho.
\]
A normalized packet is the **unique** Gaussian integer of smallest absolute value in its specified class modulo \(\rho\). Multiplying that class by \(\pi\) gives a translate of \(qS\), on which centering each ordinary coefficient gives a unique nearest lift because \(q\) is odd. In particular \(|z_j|\le\sqrt{q/2}\). All packets are nonzero on a nonzero label. At a unit label, every ratio \(z_{j+1}/z_j\) is a unit at the places of \((\rho)\) and has residue \(\xi\) at the full modulus.

## An odd stride with one exceptional step

Handle \(m\le2\) by ordinary fixed-dimensional SVP outside the zero-label subgroup. Suppose \(m\ge4\). A constant ratio would have \(m\)-th power \(-i\), impossible in \(\mathbb Q(i)\). Write \(A,B\) for the distinct ratios on a qualifying track and \(h,k>0\) for their multiplicities in one cycle. The identity \(A^h B^k=-i\) and \(h+k=m\) imply \(\gcd(h,k)=1\). A common divisor would be even, whereas \(-i\) has no square root in \(\mathbb Q(i)\). Thus \(h\) is odd.

Let \(u_j\) count the \(A\)-steps before position \(j\) starting at zero, and put \(D_j=m u_j-hj\). Then \(D_{j+m}=D_j\) and \(D_j\bmod m\) runs through every residue. For every finite Gaussian prime valuation \(v\),
\[
                v(z_j)=v(z_0)+D_j v(A)/k .
\]
Replacing \(z_j\) by \(z_j(A/B)^b\) replaces \(D_j\) by \(D'=D_j+bm\) in every valuation. Whenever \(D'\) lies between the observed minimum and maximum of \(D\), this replacement is integral because the valuations are affine functions and both endpoints are integral packets. At a unit label \(A/B\) is congruent to one modulo \(\rho\), so the replacement is a lift of the same individual Gaussian residue.

If the width of the observed \(D_j\)'s were at least \(m\), subtract \(m\) at the maximum when \(|A/B|\ge1\), and add \(m\) at the minimum otherwise. The resulting packet is distinct because \(A\ne B\), and has absolute value at most the original. This contradicts unique nearest lifting even when \(|A/B|=1\). There are \(m\) different residues, so the range is exactly \(m-1\), and the \(D_j\)'s comprise a consecutive interval of integers.

Choose an odd stride \(1\le l<m\) with \(h l=1\bmod m\). The difference \(D_{j+l}-D_j\) is \(-1\) except at one site where it equals \(m-1\). Hence the number \((D_{j+l}-D_j+hl)/m\) of \(A\)-steps in \(l\) successive transitions is constant except once. Multiplication commutes, so the \(l\)-step ratio \(z_{j+l}/z_j\) is constant except once as well. After relabeling the ordinary coefficients by \(j\mapsto lj\), the Gaussian packets are the extended packets at \(lj\) when \(l=1\bmod4\), and their conjugates when \(l=3\bmod4\), up to a common Gaussian unit from the normalizer. The same one-exception conclusion holds in the new coefficient order.

This structural statement also holds at a nonunit label. Divide \(q\) and the ordinary word by \(\gcd(t,q)\). The new label is a unit at its effective modulus, its integers are still centered, and the packet ratios are unchanged by the uniform scaling and the changed Gaussian normalizer.

## Searching the common physical lattice

Try the odd strides **independently on the \(r\) tracks**. In a qualifying stride on one track, \(m-1\ge3\) consecutive transitions have the same ratio. Acquire it from the rank-four Gaussian relation lattice by the projective height and determinant test with \(e=2\) and \(L=m-1\). If the size inequality fails, \(q\) is absolutely bounded and all labels are tested directly. This acquisition requires the full public residue of the ratio, as supplied by unit labels. At an arbitrary composite modulus, an additional option covers every supplied effective order by applying the same algorithm there and lifting its label by \(q/q'\). Include all divisor acquisition and per-divisor work. [Full acquisition proof, including composite precision](SUBFIELD_SPARSE_RATIO_TRAJECTORIES.md#acquiring-the-ratio)

For each stride tuple and one proposed exceptional site per track, impose the acquired exact linear ratio equations off those sites. Pull every equation back by its track's signed permutation and intersect by HNF with the **original** full lattice \(q\mathbb Z^{rn}+\mathbb Z u\), \(u_{a,j}=c_a\xi^j\bmod q\). The common label is enforced there throughout. Each nonzero Gaussian binomial in its track shift is invertible over \(\mathbb Q(i)\) because the shift has minimal polynomial \(T^m+i\). Thus the section has ordinary rank at most \(2r\). Exact CVP on its parity classes gives a least word outside \(q\mathbb Z^{rn}\), or proves there is none. Center and reprice its label in the original coordinates. An uncentered improvement still gives a valid label of at most the charged cost. [Subgroup exclusion and bit cost](CYCLIC_PIVOT_PREFIX_SEARCH.md)

All \(\le n^r m^r\) section attempts cost \(2^{O(r)}\operatorname{poly}(\beta)\) each, where \(\beta\) is the expanded binary input length. A qualifying winner occurs in an actual section because of the width proof. If a candidate is found on another input, it is a witnessed upper bound. If all sections are empty, the tested coverage class is empty. Independent small-support tests or a separate lower bound may certify optimality without a trajectory promise. [Support certificate using short track relations](SUBFIELD_SPARSE_RATIO_TRAJECTORIES.md#certifying-the-support-at-a-returned-incumbent)

## How many ratios can the first shell require?

Set \(P=2^{n^2}\). For almost all primes \(p\in[P,2P]\) with \(p=1\bmod 2n\), **every nonzero label on every track and every odd stride has at least \(\lceil\log_3 m\rceil\) distinct Gaussian ratios**. This holds simultaneously for every primitive root and every choice of unit track multipliers at that prime.

On any one track write the distinct ratios as \(\theta_1,\ldots,\theta_K\). Let \(v_j\in\mathbb Z^K\) count their occurrences before time \(j\), so that \(z_j=z_0\theta^{v_j}\). If \(3^K<m\), two of the first \(m\) sites, say \(i<j\), have equal count vectors modulo three. Consequently \(g=(v_j-v_i)/3\) is integral, \(u=(j-i)/3\) satisfies \(1\le u<m/3\), and
\[
       \sigma=\theta^g=\xi^u\bmod\rho,\qquad
       \sigma^3=z_j/z_i,\qquad H(\sigma)^3\le\sqrt{p/2}.
\]
Here \(H(b/a)=\max(|a|,|b|)\) for a reduced Gaussian fraction. The bound uses the two actual nearest packets. In reduced form the nonzero numerator and denominator of \(\sigma\) therefore have absolute values at most \(P^{1/6}\).

Set \(d=n/\gcd(n,u)\). The element \(\xi^u\bmod p\) has order \(2d>4\) and its \(d\)-th power is \(-1\). Thus \(p\) divides the rational integer \(N_{\mathbb Q(i)/\mathbb Q}(b^d+a^d)\). This integer is nonzero because \(d\ge4\) is dyadic and Gaussian roots of unity have order at most four. There are \(O(P^{2/3})\) Gaussian numerator-denominator pairs in the stated disks. Each pair has at most \(\log_2 n+1\) possible \(d\), and the integer norm has \(O(n\log P)\) bits, hence at most \(O(n)\) prime divisors in the band. The union has size \(O(P^{2/3}n\log(2n))\), compared to \(\gg P/(n\log P)\) split primes by Siegel–Walfisz. The divisor count already includes every choice of site and stride. [Split-prime count and source](../../RAMIFIED_BLOCK_TRANSFER.md) · [Earlier ordinary adjacent-ratio exclusion](SPARSE_ROTATED_QUOTIENT_TAPES.md)

For fixed \(r\) and sufficiently large \(n\), the fractional lattice \(\Lambda/p\) has covolume \(1/p\) and squared minimum at most \(rn\,p^{-2/(rn)}<1\) by Minkowski's cube bound. Every actual first word therefore has nonzero label and obeys the exclusion. The obstruction applies to fixed finite ratio alphabets even when their values are chosen after seeing the physical word.

## A subexponential search with three ratios

For fixed \(r\), a deterministic \(2^{O_r(m^{3/4}\log(2m))}\operatorname{poly}(\beta)\) search covers every unit label using at most three ratios on each track. The count vectors, color assignment and ratios all remain unknown. The same method covers any fixed \(K\) in \(m^{O_{r,K}(1+V)}\operatorname{poly}(\beta)\) when \(V\) witnesses per color suffice in the construction below.

Color times by the prefix counts modulo three. For \(q>16\), compute one possible ratio \(\sigma_u\) for each signed delay \(|u|\le m/3\) by ordinary SVP on the Gaussian lattice \(b=\xi^u a\bmod\rho\). If the fraction of height at most \((q/2)^{1/6}\) from a same-color pair exists, its reduced numerator and denominator give a vector of length at most \(\sqrt2(q/2)^{1/6}\). An independent shortest vector would give a Gaussian determinant in \((\rho)\) of absolute value at least \(\sqrt q\), while \(2(q/2)^{1/3}<\sqrt q\). Thus the shortest vector gives that fraction up to common scaling. Reduce it, then check nonvanishing, height, denominator invertibility and the prescribed residue. A failed check excludes this delay. At \(q\le16\) scan directly.

Guess an anchor time \(i\) for each nonempty color on each track, allowing absent colors. There are at most \(3^K\) per track. Time \(j\) has a possible multiplier \(b_{ji}=\sigma_{(j-i)/3}^3\) only if \(3\mid j-i\) and its delay passed. For each anchor guess at most \(V\) witness times with possible multipliers. Take the Gaussian ideal \(I_i=S\cap\bigcap_{j\ {\rm witness}} b_{ji}^{-1}S\). Admit option \(i\) at time \(j\) only when \(b_{ji}I_i\subset S\). These are exact Euclidean divisibility tests. Every admitted option produces an integral packet \(b_{ji}Z_i\) from every starter \(Z_i\in I_i\). The congruences \(Z_i=\gamma c_a\xi^i t\bmod\rho\), with one common label across all tracks and anchors, ensure the right physical residues. The choices need not trace a prefix-count path to give a valid word.

For \(K=3\), project the true count vectors of one track to the plane \(\mathbb R^3/\mathbb R h\), where \(h=v_m\) and \(\theta^h=-i\). Unused coordinates may be zero. Every finite valuation of \(\theta^{v_j-v_i}\) is an affine functional on this plane. Within a true color take one witness time per vertex of its projected convex hull. The true \(Z_i=z_i\) lies in \(I_i\). At every other time in this color and for every \(Z\in I_i\), the Gaussian prime valuations of \(b_{ji}Z\) are nonnegative by interpolation from the vertices. Thus all required options pass.

Such a hull has \(V\le1+4m^{3/4}\) vertices. In chronological order of their representative times, at least half the consecutive gaps are at most \(2m/(V-1)\). These projected increments have at most \((1+2m/(V-1))^3\) possible values by counting nonnegative integer triples, and none is zero. Any nonzero displacement occurs between at most two ordered vertex pairs of a convex polygon. Orient it horizontally. Each pair gives a horizontal section of the prescribed width. Width is concave in height, so a level has at most two isolated heights or a plateau at its maximum. On a plateau both boundary coordinates are affine, hence only its ends can give vertex pairs. Hence \((V-1)^4\le108m^3\) for \(V\ge3\), and the search uses the displayed bound also for degenerate hulls. For general fixed \(K\), one witness per distinct positive ray of the nonzero valuation vectors \((\operatorname{ord}_{\mathfrak p}\theta_j)_{j\le K}\) suffices in each true color by choosing a time minimizing that linear form. Guessing times uses neither the primes nor their factorizations.

Enumerate the cells comparing \(|b_{ji}|^2\omega_i\) over admitted anchors at each site in fixed dimension \(r3^K\). For \(\omega_i=|Z_i|^2\), this chooses a cheapest option at every site. At a boundary, any adjacent full-dimensional cell still selects minimizers there. Discard an attempt with an empty site. For each selection drop unused anchors, impose the starter ideals and common-label congruences by HNF, and solve ordinary SVP outside the zero-label subgroup by the preceding parity-class CVP argument. The diagonal objective \(q\sum_j |b_{ji}Z_i|^2\), summed over tracks, is positive definite in the selected starters. Solving on the entire lattice is valid since each point supplies the selected integral lifts regardless of its cell. Recenter each returned label. For a qualifying winner its true starters and cheapest options give a candidate of no greater cost. Other outputs are witnessed upper bounds.

There are \(m^{O_{r,K}(1+V)}\) anchor and witness choices, polynomially many arrangement cells per choice for fixed \(r,K\), and at most \(2r3^K\) ordinary starter coordinates. All bounds include unsuccessful branches. Each denominator has \(O(\log q)\) bits and their Gaussian least common multiple has at most their total bit length up to a constant. Energy weights, normal forms and fixed-dimensional lattice optimizations thus have polynomial bit cost per attempt. Effective orders for nonunit labels are handled as above.
