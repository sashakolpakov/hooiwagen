# Selecting an exact cyclic difference after AP closure overflows

Suppose the first failed raw histogram closure presents a written sum of weighted arithmetic progression terms. These are the actual imported terms, translated from already complete children. The new method finds an exact difference step from those terms. It optimizes over the whole native prime circle without listing the original scores or trying the prime number of possible shifts. Once the chosen difference is sufficiently sparse, the same step can carry the original physical count and readout through the digit graph. [Weighted AP closure](NATIVE_WEIGHTED_PROGRESSION_CLOSURE.md)

## Input and arithmetic price

Work in the acquired common raw grid \(a+g\mathbb Z\). When \(p\nmid g\), normalize its indices by subtracting \(a\) and dividing by \(g\). Adjust the named native goal to \((r-a)g^{-1}\bmod p\). Every normalized step is a power of two for the case proved here. Singletons can use stride one. When \(p\mid g\), all terms already share one native residue and the count follows from their total multiplicity.

Fold each finite AP term into \([0,p-1]\) by clipping at the actual wrap boundaries and translating each retained part by a multiple of \(p\). The number of visited raw wrap intervals is charged and may be capped before visiting them. Centered coefficient lifts and a polynomial energy cap give polynomially many such intervals per term. Uncentered lifts can also enter when the acquired grid and actual span make that count affordable. The folded terms preserve all multiplicities, including overlaps.

Let \(H\) be the resulting integer histogram on \(\mathbb F_p\). For shift \(h\) put \(T_h H(r)=H(r-h)\). Its squared difference energy is
\[
       \|H-T_hH\|_2^2=2\langle H,H\rangle-2\langle H,T_hH\rangle .
\]
The term \(\langle H,H\rangle\) is priced by exact pairwise AP intersections. The next procedure maximizes the correlation for \(1\le h<p\), or any written subinterval. It also works for two different histograms and for integer signed term weights.

## From AP overlaps to a small least-significant-bit graph

For each pair of folded terms write their integer intervals as \([a,b]\) and \([c,d]\) with strides \(D,E\). The second term's cyclic shift can be computed by its translated parts \(c+h+wp,\ldots,d+h+wp\) for \(w=0,-1\) and then intersecting the first term. Absorb \(wp\) into \(c,d\) and handle each part separately. An intersection requires
\[
                            h\equiv a-c\pmod {\min(D,E)} .
\]
On that congruence class the common progression has stride \(\max(D,E)\). Its origin is \(a\) if \(D\ge E\), or \(c+h\) if \(D<E\). The clipping interval is \([\max(a,c+h),\min(b,d+h)]\). Split the legal range of \(h\) at its written endpoint comparisons. Include an endpoint and the position just following it to handle equality. In each slab the order of both endpoints and the test for an empty interval are fixed. The overlap cardinality on a passing congruence is therefore a difference of two floors of the form
\[
                        \left\lfloor\frac{s h+c_0}{2^j}\right\rfloor,
                        \qquad s\in\{-1,0,1\}.
\]
Multiply by the two term weights.

The active congruences are tests on low binary prefixes. Insert their required residues into a least-significant-bit trie and partition the shift space into the leaves and missing sibling classes. Each class fixes the outcome of every congruence. Its number of specified low bits is the depth of that class. The number of classes is at most one plus the sum of the written congruence depths. Classes that miss the current endpoint slab are discarded by one congruence-range test.

For the remaining weighted floor sum, the identity
\[
       \left\lfloor\frac{-h+c_0}{2^j}\right\rfloor
          =-\left\lfloor\frac{h-c_0+2^j-1}{2^j}\right\rfloor
\]
eliminates negative slopes. Writing \(c_0=2^j q+t\), \(0\le t<2^j\), yields a constant \(q\), a linear weight on the bits above depth \(j\), and, when \(t>0\), the comparison
\[
                          1[h\bmod 2^j\ge 2^j-t].
\]
A comparison earns its weighted score when that low prefix is complete.

At bit depth \(i\) partition \([0,2^i-1]\) at every still-pending comparison threshold reduced modulo \(2^i\). Include the terminal slab boundaries as comparisons of full depth. The resulting number of states is at most one plus the number of thresholds. Appending a bit maps each state into a single next state. Indeed, a next threshold with that appended high bit has a lower portion equal to a current cut, and a threshold with the other high bit cannot split the image. Thus keeping one max-value prefix per state is exact. Break ties by least actual prefix, force the specified phase bits, and test the final slab bounds. Backtracking gives a maximizing shift. All score terms are integers, so there is no numerical precision dependency.

If there are \(m\) folded pair templates, there are \(O(m)\) endpoint slabs, \(O(mD_*)\) phase classes per slab, and \(O(m)\) comparator states per bit per class, where \(D_*\) is the written bit depth. Sorting partitions and evaluating their scores have polynomial bit cost in these parameters and the term heights. The loops may visit all slabs and phase classes, including missed ones. None visits \(p\) states. A nonnegative weighted sum of autocorrelations of several written windows in the **same normalized gauge** is handled by taking the union of their pair templates. This acquires one shift of minimum weighted difference energy for all supplied windows at once.

## Sparse readout, propagation and the overflow contract

For the chosen \(h\), compute \(D_h=H-T_hH\) as a signed sum of AP terms. Intersect term pairs to obtain its pointwise square as a signed AP sum. Interval totals of this square are nonnegative exact integers. A binary subdivision visits only intervals with positive squared mass and locates all nonzero atoms or reaches the next atom beyond a declared cap \(K\). The cost is \(O((K+1)\log p)\) squared-mass interval queries in addition to the pair intersections. A minimum squared energy at most \(K\) certifies at most \(K\) atoms because nonzero integers have squared magnitude at least one. Larger energy still permits a successful capped atom test. The optimum certifies failure of the tested squared-energy threshold when it exceeds that threshold.

Let \(A=\sum H\) and \(r\) be the named field label. For nonzero \(h\), sum the recurrence \(H(r+jh)-H(r+(j-1)h)=D_h(r+jh)\) around the prime cycle. It gives
\[
 H(r)=\frac1p\left(A-\sum_{z\ne r}\bigl(p-[h^{-1}(z-r)]_p\bigr)D_h(z)\right).
\]
This is an exact named count priced by the number of emitted atoms. The desired label is unused in learning the shift. Existing mixed-difference contractions can use the same acquired atoms for a joined child count. [Joint signed-difference contractions](JOINT_DYADIC_DIFFERENCE_MODELS.md)

One can also restart the actual graph with this fixed original-group step. At an accepting leaf store augmentation \(1\) and atoms \(\delta_0-\delta_h\). Translate each child's atoms by the edge score and sum, deleting zero weights after all cancellations at that vertex. The difference commutes with translation and addition. With support at most \(K\) throughout, this costs at most \(K\) atom contributions per written edge. Each named suffix count above then prices its physical branch for rank and unrank. Multiple paths encoding the same physical pair are counted according to the chosen presentation. This delivers an exact readout for every branch satisfying the measured jump cap.

This is a different closure language after the first actual AP descriptor overflow. The cost includes any prior failed AP closure, all preparation of the acquired terms, the all-shift optimization, and the charged propagation or numeric support failure. Descriptor overflow at a later vertex remains unresolved. There is no uniform bound forcing short differences on every dense native input.

## Select the order of the difference as well

For any written order \(k\ge1\), write \(C(v)=\langle H,T_v H\rangle\). Expanding the two binomial factors and combining equal shifts gives
\[
 \|(1-T_h)^k H\|_2^2
     =\binom{2k}{k}C(0)
       +2\sum_{j=1}^k(-1)^j\binom{2k}{k+j}C(jh).
\]
The constant term is priced as before. For \(C(jh)\), the needed wrap shifts range from \(-jp\) through zero. Interval comparisons now have slopes zero and \(j\), and crossing positions are integer floors of the rational endpoint comparisons. A congruence \(jh\equiv a\pmod{2^d}\) reduces by \(\gcd(j,2^d)\), after a divisibility check, to one low-prefix congruence on \(h\). For the positive-slope floor, write \(h=2^d q+r\), \(c_0=2^d a+b\), \(0\le r,b<2^d\). Then
\[
 \left\lfloor\frac{jh+c_0}{2^d}\right\rfloor
      = jq+a+\sum_{\ell=1}^{j}
            1\!\left[r\ge\left\lceil\frac{\ell2^d-b}{j}\right\rceil\right].
\]
Thresholds outside the attainable low-prefix range are omitted. A negative slope reduces by the same negation identity as at order one. Thus each floor creates at most \(j\) comparisons, and the same optimizer prices the exact minimum in polynomial work in \(k\), the imported representation sizes and the bit lengths. Trying every order through an affordable cap can use its actual tested atom width. The signed difference is obtained by the written binomial combination of shifted APs.

For this repeated step no multidimensional inversion is necessary. In unit-step coordinates \(i=0,\ldots,p-1\), define \(G_1(i)=((p-1)/2-i)/p\). For \(j\ge2\) set \(G_j(i)=c_j+\sum_{v=1}^{i}G_{j-1}(v)\), with \(c_j\) chosen for exact zero mean. Then \((1-T_1)G_1=\delta_0-1/p\) and \((1-T_1)G_j=G_{j-1}\), including at the wrap by zero mean. Each \(G_j\) is a polynomial of degree at most \(j\) on the written integer interval. In the binomial basis the usual finite-sum identity and Pascal's relation compute the whole recursion and its mean in polynomial bit work in \(j,\log p\). If \(D=(1-T_h)^kH\), recover
\[
             H(r)=\frac{A}{p}+
                    \sum_z D(z)G_k([h^{-1}(r-z)]_p).
\]
The leaf derivative for propagation is the binomial combination of the \(k+1\) shifts of \(\delta_0\). The second-order replay pays 1,980 comparator arcs, returns \(h=2\), and uses eight jump atoms to recover the same count of two.

## Native replays

For \(n=16,p=65537\) and \(n=64,p=67{,}280{,}421{,}310{,}721\), take \(\omega=2\) of order \(2n\) and actual native guide \(2-X\). Let \(s\) be 14 and 44 respectively. Pin \(f_0=-1,f_{s+1}=2\), leave \(f_1,\ldots,f_s\) signed units, and set the rest to zero. The original paired midpoint chart uses \(x_0=1\), \(x_1\in\{-1,0\}\), and \(x_i=0\) otherwise. Impose \(q(x)\le2\), \(q(x-f)\le s+8\), and the exact grade \(q(f)=s+5\). Every negative first sign has two choices of \(x_1\) and every positive first sign has one. These are actual paired records satisfying the displayed energy caps.

The raw score is \(2^{s+1}+1+4j\), \(0\le j<2^s\), with weights alternating two and one in \(j\). The two imported terms are exact and exceed the one-AP closure cap. The overflow closure acquires \(h=2\) in normalized indices by optimizing all nonzero shifts at the input prime. Squared energy is ten and the difference has four atoms. The one native score has exactly two physical pairs. The difference transfer in high-to-low sign order uses at most four atoms per suffix and unpacks both pairs. It verifies original membership, the guide's rounding choices and all energies.

| Degree | Exact grade | Original score width | Endpoint slabs | Phase cells | Comparator arcs | Physical propagation atom contributions |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 19 | \(2^{14}\) | 11 | 13 | 818 | 110 |
| 64 | 49 | \(2^{44}\) | 11 | 13 | 2,836 | 350 |

The degree-64 width consists of distinct original prime residues because its normalized interval is shorter than \(p\). These pinned exact grades exceed their global minima. A separate degree-eight control uses the actual first-shell chart at \(p=3217,\omega=279,q(f)=11\) after the previously priced AP edge cuts. All-shift selection returns \(h=345\) and exact energy 32. Propagation recovers both true chart words. Its additional optimization is more expensive than the already-available AP count on this small control. [Replay](../code/experiments/native_dyadic_difference_selection.py) · [First-shell audit](NATIVE_AP_EDGE_SEPARATORS.md)
