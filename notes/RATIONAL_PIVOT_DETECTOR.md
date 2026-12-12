# Rational moment tests for a missing native digit

Keep the \(n-1\) digits \(y\) of an ordinary punctured shell of positive energy \(e\). Its native pivot at site zero is \(d(y)=\operatorname{center}_p(-s(y))\), where \(s(y)=\sum_{i=1}^{n-1}y_i\omega^i\). Every physical output \((d(y),y)\) is nonzero and native. For an input trial \(b=e+a^2<p^2/4\), the output has energy \(b\) exactly when \(s(y)=\pm a\bmod p\). Negation covers negative prescribed pivots.

The tests below produce rational positive semidefinite matrices for training a source on that actual physical event. A polynomial which vanishes on every matched word and is strictly positive on every other word gives an exact nullspace test. Controlling its size over the whole complement also gives a quantitative overlap test when the nullspace is trivial. [Punctured-shell leverage state](PIVOT_LEVERAGE_STATE.md)

## A polynomial that preserves every integer zero

For \(|z|\le R\), \(R\ge1\), set
\[
 P_J(z)=z\prod_{j=1}^J(1-z^2/j^2),\qquad
 H_J(z)=\prod_{j>J}(1-z^2/j^2).
\]
Then \(P_JH_J=\sin(\pi z)/\pi\). For \(J\ge 2R\) the real tail lies between \(\exp(-2R^2/J)\) and one. This follows from \(-2t\le\log(1-t)\le0\) for the tail factors and \(\sum_{j>J}j^{-2}\le1/J\). Thus \(P_J\) alone achieves relative accuracy \(O(\epsilon)\) for \(J\ge 2R^2/\epsilon\). It evaluates to zero exactly at the integer arguments in the interval. [Euler's product, NIST DLMF 4.22.1](https://dlmf.nist.gov/4.22.E1)

A rational polynomial of degree \(O(R+\log(1/\epsilon))\) has the same zero set and relative error at most \(\epsilon\), for \(0<\epsilon\le1/4\). Take integer \(R\) by rounding the supplied bound up, set \(J=2R\), and expand \(H_J(Rw)\) at \(w=0\). On the complex circle \(|w|=2\) its absolute value is at most \(\exp(4R^2/J)\), by multiplying \(1+4R^2/j^2\) over the tail. Cauchy's coefficient estimate bounds the degree-\(D\) Taylor remainder on \(|w|\le1\) by \(2^{-D}\exp(4R^2/J)\). Choose \(D\) so that this is at most \(\epsilon\exp(-2R^2/J)/2\). Approximate each of the first \(D+1\) coefficients by a rational to absolute accuracy \(\epsilon\exp(-2R^2/J)/(2(D+1))\). The resulting \(A(w)\) obeys \(|A(w)/H_J(Rw)-1|\le\epsilon\) on the real interval. Use
\[
                          S(z)=P_J(z)A(z/R).
\]
It has the asserted accuracy away from the integers and the asserted exact zeros everywhere, since \(A\) is positive on the real interval.

To compute the coefficients, divide the Taylor series of \(\sin(\pi Rw)/(\pi Rw)\) by \(\prod_{j\le J}(1-R^2w^2/j^2)\) through degree \(D\). The denominator has constant term one. Its reciprocal coefficient at degree \(2k\le D\) has magnitude at most \(\binom{k+J-1}{J-1}R^{2k}\) by multiplying geometric series. These bounds and the factorial formula for the numerator give polynomial working bit precision in \(R,D,\log(1/\epsilon)\). Rational interval approximations of \(\pi\), followed by dyadic rounding of the final coefficients, suffice.

## One centered linear form per gauge

For a written nonzero multiplier \(u\bmod p\), form
\[
 V_u(y)=\sum_i \operatorname{center}_p(u\omega^i)y_i,\quad
 z=V_u(y)/p,\quad h=\operatorname{center}_p(ua)/p.
\]
Here \(|z|\le e/2\) since \(\sum_i|y_i|\le e\). A prescribed-sign test uses \(S(z+h)^2\). A two-sign test uses \(S(z-h)^2S(z+h)^2\). Choose \(R\) to cover both arguments. Each test uses only \(V_u\) as a variable. For every single \(u\), either test is exactly zero on its matched words and strictly positive on all other words.

Let \(\phi(y)\) be a rational feature vector for which the feature products admit ordinary prefix digit transfers. Weight each transfer by the rational test to form its Gram matrix \(L\), and let \(G\) be the unweighted Gram matrix. For a polynomial of degree \(D'\), augment each ordinary transfer with the moments \(V^k\), \(0\le k\le D'\). A digit of increment \(h_i x\) updates them by the binomial formula. Clear the written denominators before integer arithmetic. This costs \(O((D'+1)^2)\) times the ordinary feature-transfer cost per gauge, and polynomial bit lengths in the numerical cap, written coefficient lengths and \(\log p\). The same formula applies at a prefix by translating the moment variable by the prefix reading.

The quadratic form \(w^\mathsf T L w\) is a sum of nonnegative contributions over the complement. Its nullspace consists exactly of the filters supported on the matched event. If any such filter has \(w^\mathsf T G w>0\), rational linear algebra finds one, and its normalized squared amplitudes prepare an exact matched state. This works with a single calibrated row and a sufficient zero product. The norm bounds below also allow training when exact support is unavailable.

## A bounded complement weight

For a prescribed sign, let \(u=2^j\bmod p\) for \(0\le j<\lceil\log_2 p\rceil\). For a nonzero defect \(r=s(y)+a\), one of the centered phases \(2\pi 2^j r/p\) has absolute angle in \([\pi/2,\pi]\). The first such index is at most \(\lceil\log_2p\rceil-2\). At this index and the next, the sum of the two deficits \(1-\cos\theta\) is \(3-c-2c^2\ge2\), where \(c=\cos\theta\in[-1,0]\). The whole sum is at most \(2\lceil\log_2p\rceil\). Since \(S(z+h)^2\) approximates \(\sin^2(\pi(z+h))/\pi^2\) multiplicatively with exact zeros, a rational rescaling of the sum provides a certified weight between one and \(O(\log p)\) at every missed pivot.

For arbitrarily small relative error, suppose a multiset of gauges has
\[
 \left|\mathbb E_u \exp(2\pi i u r/p)\right|\le\delta\quad(r\ne0).
\]
Uniform independent gauges give this property simultaneously with probability at least \(1-\alpha\) using \(O(\delta^{-2}\log(p/\alpha))\) samples by bounded differences for the real and imaginary parts and a union bound. Zero gauges may be retained in this average. Taking the average of the one-sign test and scaling by a rational approximation of \(2\pi^2\) gives a rational detector within \(1\pm O(\delta+\epsilon)\) at each missed pivot. At a matched pivot it is exactly zero.

There is also a deterministic gauge list. Start with one copy of each signed power of two and enough zeros that at least half the list is zero and its size \(N\) is a power of two with \(N=O(\log p)\). The doubling bound above gives nontrivial Fourier biases in \([0,1-\Omega(1/\log p)]\). Label a current list \(g_i\) by \(i\in\mathbb F_2^k\), \(2^k=N\). Replace it by all \(g_i+g_{i+s}\) for shifts \(s\) from a bias-\(\eta\) list on the binary label group. If the current bias has modulus \(v\) at a frequency, the new modulus is at most \(v^2+\eta(1-v^2)\). To see this, subtract the mean from the character values at the labels. Averaging the second factor over shifts has operator norm at most \(\eta\) on this mean-zero space by its binary Fourier diagonalization. Cauchy–Schwarz bounds the residual product.

Explicitly, take all \(a,b\in\mathbb F_{2^m}\) and the \(k\)-bit shifts \(s_j=\operatorname{Tr}(ab^j)\), \(0\le j<k\), with \(2^m\ge k/\eta\). Averaging over \(a\) cancels except at roots of a nonzero polynomial of degree less than \(k\) in \(b\). This costs \(O((k/\eta)^2)\) shifts and preserves a power-of-two list size. One may construct the field by enumerating degree-\(m\) binary polynomials and testing irreducibility. With \(\eta=1/8\), while \(v\ge1/4\) the gap \(1-v\) grows by a factor at least \((7/8)(1+1/4)>1\) per round, and the range \(v\le1/4\) is invariant. Thus \(O(\log\log p)\) rounds attain \(v\le1/4\). Thereafter set \(\eta\) to the square of the current common upper bound \(v_0\), giving next bound \(2v_0^2\). After \(O(\log\log(2/\delta))\) more rounds all biases are at most \(\delta\). Each round increases \(\log N\) by \(O(\log\log(2N)+\log(1/\eta))\), giving total construction cost quasipolynomial in \(\log p\) and \(1/\delta\). This construction concerns the gauge count. The degree bound for each rational moment test is charged separately.

For both signs, average over the same \(u\) and integers \(1\le\lambda\le L_0<p/2\), using
\[
                   S(z-h)^2\, S(\lambda(z+h))^2 .
\]
This remains a univariate moment calculation. Increase the argument bound to \(R\ge L_0(e+1)/2\). At any \(s\ne\pm a\), both \(s-a\) and \(\lambda(s+a)\) are nonzero. Expanding the product of the squared sines into cosines gives mean \(1/4+O(\delta)\), except for \(\lambda\) satisfying \(s-a=\pm\lambda(s+a)\). At most two \(\lambda\)'s are exceptional, with a bounded nonnegative resonance contribution. Scaling the averaged rational product by a rational approximation of \(4\pi^4\) gives weight \(1\pm O(\delta+\epsilon+1/L_0)\) on all misses and zero on every match. For \(p\le 2L_0+2\) a direct modular transfer costs polynomial time in \(L_0\). Gauges, scales, polynomial degrees and input feature costs are all charged.

Suppose the computed rational matrix \(L\) represents a pointwise detector in \([1-\eta,1+\eta]\) on the complement, with \(\eta<1\). For any normalized filter the fraction of squared mass on misses is between \(w^\mathsf T Lw/((1+\eta)w^\mathsf T Gw)\) and \(w^\mathsf T Lw/((1-\eta)w^\mathsf T Gw)\). Minimize the observable quotient on the positive part of \(G\). The resulting miss mass is at most \((1+\eta)/(1-\eta)\) times that of the best filter in this supplied span, up to the paid optimization error. Exact rational Gram entries allow rational residual checks of the attained quotient. The existence of a span giving large physical first-shell probability on arbitrary input remains open.

## Exact prefix counts and native replays

For a prescribed sign and a scalar filter \(K\) with \(K(0)=1\), let \(U_v\) be its squared mass at prefix \(v\) and let \(E_v\) be its squared mass weighted by a detector that majorizes one off-target and vanishes on target. Then the true integer completion count belongs to \([U_v-E_v,U_v]\). Both mass bounds add over child prefixes. A uniquely determined integer supplies the exact count immediately. At any depth, every ambiguous prefix has \(E_v\ge1\) in exact arithmetic, so their number is at most \(E_{\varnothing}\). Outward interval enclosures with radii below \(1/32\) retain the same bound up to a constant factor. Recursing on those prefixes supplies exact rank and unrank, even when the target population itself is large. Prices across all tested energies and digits add. The implementation uses the exact trigonometric doubling deficit for this prefix calculation and tests the rational polynomial detector separately.

On \((n,p,\omega)=(4,17,2)\) the input incumbent gives \(b=5\), and the test uses \(a=2\), \(e=1\) and features \((1,y_1)\). The unweighted Gram diagonal is \((6,2)\). Normalized leverage yields physical energy five with probability \(2/3\). For \(u=1,J=2\) the two-sign polynomial has degree 20. Integer digit moments give a complement Gram with first diagonal entry positive and all other entries zero. Its trained filter \(y_1\) yields physical energy five with probability one. This tests the single-gauge nullspace case on this input.

The high-precision check constructs the degree-64 Taylor correction on \([-3,3]\) with \(J=6\). Outward interval arithmetic bounds the rounding of every coefficient to 80 binary fractional bits. The proved Taylor and coefficient bounds certify relative error below \(2^{-32}\) over the entire interval. The replay additionally checks 109 inputs, including integer zeros and points \(2^{-48}\) away from them.

The full-shell prefix replay chooses the missing digit by the original prime, certifies every smaller energy empty and prepares uniform ranks across signed pivot counts. The degree-eight \(p=3217\) run improves its input LLL energy from 12 to 11. Counts include three global rank round trips, before the independent full-ball comparison. [Executable replay](../code/experiments/pivot_overlap_training.py)

| Input | Minimum | Words in uniform state | Prefix bounds | Ambiguous expansions |
|---|---:|---:|---:|---:|
| \(8,337,191\) | 6 | 16 | 244 | 47 |
| \(8,3217,279\) | 11 | 16 | 3,752 | 830 |
| \(16,1153,194\) | 4 | 32 | 1,182 | 369 |

~~~sh
python3 experiments/pivot_overlap_training.py --leverage-check
python3 experiments/pivot_overlap_training.py --full-shell-state --source-only --input 8 3217 279
~~~
