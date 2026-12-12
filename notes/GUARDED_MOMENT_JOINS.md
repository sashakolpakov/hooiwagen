# Cut and join guarded score intervals by moments

Fix a raw target \(y\) and two physical child languages. The left raw key is \(x\), and the right key is reflected through \(y\), so identical keys give the original equality. Every path retains the original physical digits and energy. The procedures below use moments of the two child distributions separately. The joint numerical score table can be too wide to write. [Guarded carry tables](GUARDED_CARRY_EXTREMA.md) · [Arithmetic hull joins](NATIVE_AP_EDGE_SEPARATORS.md)

## Use the actual stride before imposing the common congruence

Compute both attained hulls, including the gcd of all differences, and intersect them by CRT and interval clipping. If the intersection is empty, there is no join. If it is a singleton, price the two named fibers. Otherwise write the intersection as
\[
                   x=x_0+g z,\qquad 0\le z<N.
\]
Obtain each child's moments on the entire common congruence class, including exterior positions \(z<0\) or \(z\ge N\). If one child's actual stride is \(d>0\), its new residue counter has effective modulus \(g/\gcd(g,d)\). To attain this bound on the actual transfer, let \(m(v)\) be the least suffix score at a live state. An arc \(u\to v\) of score \(a\) has increment \(a+m(v)-m(u)\). This is divisible by \(d\), since two accepting paths formed from a common prefix to \(u\) and the two relevant suffixes have that difference. Divide the increments by \(d\), use the effective residue counter and sum the ordinary score moments. The telescoping sum and known root offset recover the moments in \(z\). The work depends on the effective counter, rather than the numerical common stride or interval width.

## Cut whole score intervals at once

For a child with nonnegative integer multiplicities \(l(z)\), set \(v(z)=(1,z,\ldots,z^d)^{\mathsf T}\) and \(G=\sum_z l(z)v(z)v(z)^{\mathsf T}\). Every attained score satisfies
\[
                           G-v(z)v(z)^{\mathsf T}\succeq0 .
\]
If \(G\) is nonsingular, this implies \(v(z)^{\mathsf T}G^{-1}v(z)\le1\), by congruence with the inverse square root of \(G\). If \(G\) is singular, any nonzero vector in its kernel gives a polynomial vanishing at every attained score. The two tests use moments through order \(2d\). They impose whole univariate polynomial sublevel or zero sets on the common progression.

The surviving integer intervals can be found in polynomial bit work in the degree and the logarithm of the raw width. Recursively partition the integer domain by the sign of \(F(z+1)-F(z)\), whose degree is one smaller. On each resulting run the original \(F\) is monotone, and integer binary searches give its sign boundaries. The number of sign runs at each recursion level is bounded by twice the corresponding polynomial degree plus one, since changes or isolated zeros require real roots. The intersection of the two interval lists gives a measured bound on shared keys. An empty list excludes the chart, and a short list can be tried with the original named child pricers. The same test can delete an individual graph edge using guarded prefix and reflected suffix moments, with its score subtracted. This uses the old arithmetic-hull edge test with each progression clipped to its certified sublevel intervals. [Edge deletion and its count charge](NATIVE_AP_EDGE_SEPARATORS.md)

## Pick one shared key even if its interval stays wide

Suppose the two children have certified capacities \(C_L,C_R\), meaning that no key has more than \(C_L,C_R\) actual words. In a written orthant through a cap \(B\le\mu\), a child capped at \(\lceil B/2\rceil\) and required to be nonzero at one fixed site has capacity one. Two different words there with the same raw key differ by a nonzero native word. They share a signed nonzero site and have nonnegative products elsewhere, so their difference has energy at most \(2\lceil B/2\rceil-2<\mu\). Use a certified lower bound for \(\mu\) if the current grade has yet to be proved first.

Write
\[
 W(z)=(2z+1)(2N-1-2z),\qquad
 D(P)=\sum_z W(z)P(z)^2
       \left(\frac{l(z)}{C_L}+\frac{r(z)}{C_R}-\mathbf{1}_{0\le z<N}\right).
\]
Outside the common interval \(W<0\), so these records only penalize the test. Inside it, \(W>0\), and a key occupied by at most one side has nonpositive coefficient. Thus \(D(P)>0\) certifies a real shared key. The subtraction over the interval uses sums of powers in closed form, and the other two terms use independent child moments. No interval count on the physical words is required.

Write \(L(P)=\sum_z l(z)P(z)^2/C_L\). Since \(W\le N^2\) inside the interval and \(r(z)/C_R\le1\), every positive term is at most \(N^2 l(z)P(z)^2/C_L\). Draw an actual left word with weight \(P(z)^2\), using physical suffix moments to unrank the weighted distribution, and call the named right pricer on its key. Its success probability is at least \(D(P)/(N^2 L(P))\). For a specified threshold \(\eta>0\), exact rational linear algebra finds a degree-\(d\) polynomial certifying this ratio exceeds \(\eta\), if one exists. Test for a positive direction of the quadratic form \(D-\eta N^2 L\). Negative pivots can be eliminated by Schur complements. A positive diagonal entry, or a nonzero off-diagonal entry with zero diagonals, supplies a direction directly. A measured inverse-quasipolynomial \(\eta\) pays the trials, including the actual named right lifts. Positive \(D\) alone certifies existence if the ratio is too small for this readout.

The simpler union variant subtracts the indicator of the union of the two attained hulls and uses \(W=1\). Moments of that union use one CRT intersection and two progression sums. This variant can also find a positive weighted margin on a negative constant-weight margin.

## A native limit of moments even after physical pins

Fix a genuine shortest word \(f\) of squared norm \(\mu\), and partition some of its nonzero coordinates into disjoint sign switches, leaving at least one nonzero coordinate untouched. Each switch flips the signs of all digits in its block. Every switched word has the same energy and physical parity. Two different switch settings have different native residues, since equal residues would put their nonzero half-difference in the lattice at strictly smaller energy. Thus exactly one word on the cube, \(f\), satisfies the original native equation.

Suppose each switch changes the raw score by a nonzero multiple of a written guard modulus. Take \(r\) core switches and reserve \(b+1\) positive and \(b+1\) negative extra switches. Both languages contain every assignment with some extra switch on. With all extras off, one contains the even core assignments and the other the odd ones. They are physical DAGs of size \(O(n)\) by scanning the blocks in order and tracking one parity and an extra-switch flag. Their common part has no native word. Only the even language contains \(f\).

After any \(b\) literal physical coordinate pins, the two languages have the same raw extrema, actual difference gcd and every mixed moment through total degree \(<r-b\) in any written additive readings. An impossible pin kills both languages. Otherwise it fixes at most one switch. If an extra switch is pinned on, the surviving languages coincide. If none is pinned on, at least one positive and one negative extra switch remain free. Both extremes of the permitted cube are attained by settings in the common part. Its differences include every free increment, by holding a different free extra switch on while toggling the tested switch. Thus its extrema and gcd equal those of the full permitted cube. The moment sums differ only on free core bits with extras off. Their difference is an alternating parity sum. An additive reading is affine in these bits, and any monomial of total degree \(<r-b\) omits at least one free core bit, so its alternating sum vanishes. This holds also for adaptive choices of the pinned coordinates and additive marks within the stated budget.

On a dense shortest support with linear minimum energy, the uniform-multiplier estimate supplies linearly many positive and negative contributions \(a_i f_i\) at many centered scales. Apply the same Fejér smoothing and small-frequency moment argument to the sign indicator, with its two jump neighborhoods. In either sign pool, a block of at most \(M\) sites with a nonzero sum divisible by \(M\) follows by pigeonholing the \(M+1\) prefix residues of \(M\) sites. Repeat on disjoint groups and leave a nonzero coordinate untouched. For \(M=\operatorname{polylog}(n)\), this permits \(\Omega(n/M)\) switches. The indistinguishability statement concerns the specified summaries of written physical graphs, constructed using the shortest support. A solver can also inspect the chart or choose other summaries. [Uniform-scale moment transfer](GUARDED_CARRY_EXTREMA.md)

## Exact replays

The native charts are selected by diagnostic experiments. The moment and signed-weight computations operate on the written charts without a list of common keys. [Exact weighted replay](../code/experiments/weighted_guarded_capacity.py)

- At \(n=8,p=3217\) the common progression is \(-1029+91z\) for \(z=0,1,2\). The effective child residue counters are 1 and 13. The constant signed margin is \(-387\), while the acquired linear polynomial \(z-11\) gives margin 495. Its certified hit probability is \(55/221\). Two seeded rank draws, including one unsuccessful named lookup, find shared raw score \(-938\) and recover an energy-eleven word. Neither child's ordinary score endpoint is the shared value.
- At \(n=16,p=47809\) the common progression is \(-4750+17z\) for \(z=0,1,2\). Degree-two moment Grams on the separate children reject \(z=0\) on the left and \(z=2\) on the right. The sole remaining key \(-4733\) gives an energy-eight native word with 50 named suffix states. The same data also has a positive quadratic capacity certificate, learned by putting roots at the two exterior endpoints, with a measured hit bound above 0.49. The independent physical join confirms the minimum.
- A synthetic union of width \(2^{60}\) certifies a weighted hit probability above 0.62 despite a negative unweighted margin. A separate wide polynomial interval is cut exactly by integer sign bisection. Both use binary endpoints without expanding the interval.
- The conditioned-moment control at \(p=47809\) uses eight nonzero sites of an audited shortest word. It leaves one untouched and uses three core and four extra switches. The two languages each have 124 paths. The original raw hull, all quadratic root moments, and all 48 one-pin linear summaries agree. The even language contains the unique native word on the switch cube, and the odd language contains none.
