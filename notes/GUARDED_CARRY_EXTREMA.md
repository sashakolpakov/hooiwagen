# Guarded carry extrema and a limit on uniform multiplier repair

On a bounded physical chart, a small counter can prove a named raw carry impossible or return a word attaining it. This costs no raw-score table and has no parameter counting changes from an affine center. A separate Fourier argument below shows why sampling more uniform multipliers cannot in general make the earlier sparse repair cheap for a fixed dense shortest orbit. [Affine rounding and repair](AFFINE_ROUNDING_LANE_REPAIR.md)

## Price all carries from one bounded table

Let \(a\) be a centered native row, \(v=a x\) the actual integral score, \(B\) an ordinary coefficient energy cap, and \(D_i\) the allowed physical digits at position \(i\). For an integer modulus \(M\ge1\) and height \(T\ge0\), write
\[
          h_i=\operatorname{round}\!\left(Ta_i/\max_j|a_j|\right).
\]
An input graph may also supply \(h\) as any written bounded row. Use a forward digit transfer with key
\[
                (q(x),\,v\bmod M,\,h x).
\]
At each partial state keep the minimum and maximum **attained** raw scores and their physical witnesses, together with the gcd of all score differences. A path transition translates both endpoints by the actual raw contribution. To unite cells with representatives \(v_1,v_2\), take the gcd of their two strides and \(v_1-v_2\), and select the actual extreme witnesses. This computes the exact arithmetic hull of each attained state. [Raw arithmetic hull transfer](NATIVE_AP_EDGE_SEPARATORS.md)

At the terminal any positive grade at most \(B\) is eligible. For a named carry \(y=p k\), inspect only residue \(y\bmod M\). If no terminal progression contains \(y\), the chart is empty. If \(y\) equals an attained endpoint, the saved word passes the exact original prime and energy tests. Otherwise the result stays unresolved. All raw carries of the same digit language reuse the table. From \(\sum_i|x_i|\le q(x)\le B\), there are at most \((B+1)M(2TB+1)\) possible states per layer. The work is polynomial in this count, \(n\), the maximum local alphabet, and the bit sizes, including actual raw witnesses. A prescribed sequence of separate small tables can reject more carries without a joint product of their moduli.

## Test an interior carry by exact moments

One can extend the same transfer by moments of the raw score through order \(2d+2\). Translation updates a moment by the binomial formula. Within one terminal cell congruent to a target \(y\bmod M\), put \(z=(v-y)/M\), so each physical record has integral \(z\). The count is over physical paths, with their actual multiplicities. There are two rational tests.

- If \(\min_{P(0)=1,\ \deg P\le d}\sum P(z)^2<1\), the cell has no score \(y\). Every actual \(z=0\) would contribute one. Equivalently the moment Gram minus \(e_0e_0^{\mathsf T}\) fails the exact positive semidefiniteness test.
- If a polynomial \(P\) of degree at most \(d\) gives \(\sum (1-z^2)P(z)^2>0\), the cell has an actual score \(y\). This is a positive direction of the rational shifted moment Gram. With the direction fixed, use suffix tables to compare the exact signed sums at the children of a physical prefix. A positive parent has a positive child. Continue to one path and verify its score and energy.

The moment construction is polynomial in \(d\) and the bounded table sizes. Prefix tests translate the raw and small score readings by the exact prefix, with no larger counter. Both tests can settle the case where at most \(d\) distinct nonzero values occur in the cell, since a polynomial of degree at most \(d\) can vanish on all of them. That number need not be supplied. For arbitrary cells a failed pair of tests leaves an unresolved interior target. [Signed score certificates](SCORE_PATH_CERTIFICATES.md)

## What uniform multipliers can reveal about a dense word

Write \(\mu\) for the minimum squared norm at the original prime. Suppose \(c n\le\mu\le B\le Cn\) for fixed positive constants and let \(f\) be a fixed shortest word of support at least \(\rho n\), \(\rho>0\). Consider \(s=\operatorname{polylog}(n)\) independently uniform scales. They give rows
\[
 W_{ji}=\operatorname{center}_p(t_j\omega^i)/p,\qquad
                       k_j=W_jf\in\mathbb Z .
\]
Prescribe parity at any \(b=\operatorname{polylog}(n)\) physical coordinates in a chart containing \(f\). Use the affine equations \(Wx=k\) and the convex per-coordinate digit envelope for the coefficient metric. For a fixed signed orbit, with probability \(1-\exp[-\Omega(n^{3/4}\log n)]\) the following hold simultaneously for every such parity chart and every orientation of the word.

1. The convex optimum costs at most \(O(s n^{31/32}+s b)=o(n)\).
2. Every optimal extreme point, after any rounding of its mixed coordinates, differs from \(f\) in \(\Omega(n)\) settled digits.
3. For any optimal rational tilt whose integral combined row is a nonzero multiple of the native row modulo \(p\), the least-energy baseline among its coordinatewise minimizers also leaves \(\Omega(n)\) positive-cost edits outside any \(o(n)\) repair support. The same edit conclusion holds for the zero tilt.

In particular, a quasipolynomial uniform bank of scales fails to give a few-edit repair for this fixed dense orbit with high probability. This includes quasipolynomially many choices of tuples from the bank and allows any signed rotations of its rows. The conclusion concerns the fixed orbit and the stated convex charts. A scale chosen for its input arithmetic or a different, not predeclared shortest orbit can behave differently.

### Transfer high moments to independent digits

For an integer \(H\ge2\), consider real trigonometric polynomials \(\phi_i\) of the phase array \((t_j\omega^i/p)_j\), with frequencies of magnitude at most \(H\) in each row and values in \([0,1]\). For any set of at most \(k\) distinct sites, if \(kH^2<\mu\), their joint product mean equals the product of the separate Haar means \(m_i\). Expand in characters. A nonconstant character term in one multiplier row has a nonzero integer frequency vector of norm squared at most \(kH^2\). It cannot have zero native residue. Uniform averaging over that row kills it. Independent averaging over the rows kills every term with a nonconstant row.

This distinct-site identity controls ordinary high moments without multiplying the frequency bound by the moment order. Given the multipliers, independently draw a Bernoulli variable \(X_i\) of mean \(\phi_i\) at each site. The identity and inclusion-exclusion make the \(X_i\) exactly \(k\)-wise independent, of means \(m_i\). For any even \(k\) as above and weights \(w_i\), conditional Jensen followed by the independent Bernoulli moment bound gives
\[
   \mathbb E\left|\sum_iw_i(\phi_i-m_i)\right|^k
                      \le \left(C_0\sqrt{k\sum_iw_i^2}\right)^k .
\]
Indeed the centered \(k\)-th moment of \(\sum w_i X_i\) uses at most \(k\) distinct sites. For independent Bernoulli variables the exponential moment is bounded by \(\exp(u^2\sum_iw_i^2/8)\), since a tilted variable in an interval of length \(|w_i|\) has variance at most \(w_i^2/4\). Integrating the resulting tail proves the displayed moment bound. Averaging over all of \(\mathbb F_p\) makes the character identity exact. Conditioning all scales to be nonzero costs the reciprocal of \((1-1/p)^s\), bounded here since already \(p\ge2^{\Omega(n)}\) by collisions among short binary words.

### Carry and convex-hull bounds

Take \(H=\lceil n^{1/8}\rceil\), \(\delta=H^{-1/2}\), and \(k\) even of order \(n^{3/4}\) with \(4kH^2<\mu\). Smooth the centered sawtooth \(g\in[-1/2,1/2]\) by the normalized Fejér kernel of degree less than \(H\). Its mass outside \([-\delta,\delta]\) is \(O(1/(H\delta))=O(\delta)\), by the elementary bound \(F_H(u)\le1/(H\sin^2\pi u)\). The smoothed function \(g_H\) has mean zero, lies in the same range, and differs from \(g\) by \(O(\delta)\) away from the \(\delta\)-neighborhood of its jump. On that neighborhood the Fejér-smoothed indicator of the doubled interval is at least \(1/2\) for large \(n\). This dominating count has Haar mean \(O(\delta)\) and lies in \([0,1]\).

Apply the moment inequality at error \(n\delta\) to the neighborhood count, the weighted row sum \(\sum_i f_i g_H(t_j\omega^i/p)\), and each smooth Gram entry. Affinely rescale each local polynomial into \([0,1]\). Gram entries use frequency at most \(2H\) per row. The smooth diagonal mean tends to \(\int g^2=1/12\) and the off-diagonal means vanish. The squared weights sum to \(O(n)\) in each application. The ratio of the moment scale \(\sqrt{kn}\) to \(n\delta\) is \(O(n^{-1/16})\). A union over the row pairs and at most \(2n\) signed orientations still gives the stated failure bound.

On the resulting event, replacing a smooth row by its raw row has Euclidean error \(O(\sqrt{n\delta})\). Hence \(|W_j f|\le O(n\sqrt\delta)=O(n^{31/32})\), and every entry of the normalized raw row Gram differs from the smooth limiting diagonal by \(O(\sqrt\delta)\) plus the diagonal approximation error. Since \(s\) is polylogarithmic, the raw row Gram dominates \(c_0 n I\) for a constant \(c_0>0\). Removing any \(b\) columns decreases its smallest eigenvalue by at most \(sb/4=o(n)\).

The same high-probability bound holds for distinct signed rotations of one random row after removing proportional copies. The centered sawtooth and its smoothing are odd, so each rotation permutes the site phases with a known sign. For two different shifts up to sign, an off-diagonal inner product pairs sites \(i\) and \(i+j\bmod n\) for \(j\ne0\). These edges can be partitioned into at most three matchings, including the case of parallel edges. On a matching the product at a site pair is one bounded local function of two disjoint phases. Its joint means up to order \(k\) agree with independence by the same character argument, now on at most \(2k\) sites of frequency below \(H\). Its Haar mean is zero. The Bernoulli moment estimate on the matchings gives the same Gram error. Rows from different sampled scales use independent phase arrays, even after rotation. A union bound over all tested bases, rotation pairs, and signed shortest orientations proves the stated uniform-bank version.

Let \(J\) denote the unpinned sites. For any unit direction \(u\in\mathbb R^s\),
\[
             \|W_J^{\mathsf T}u\|_1
             \ge \frac{\|W_J^{\mathsf T}u\|_2^2}{\|W_J^{\mathsf T}u\|_\infty}
             \ge c_1 n/\sqrt s .
\]
This is the support function of \(W_J[-1,1]^J\), so that image contains a ball of the displayed radius. Put digits of size zero or one on the prescribed parity sites. The remaining vector of carries has length \(O(\sqrt s(n^{31/32}+b))\). It can be filled by unpinned fractional digits bounded in absolute value by \(O(s(n^{-1/32}+b/n))=o(1)\). Mix each such digit between zero and its signed unit endpoint. The convex cost is at most \(O(s n^{31/32}+s b)\), including the prescribed parity sites.

An optimal extreme point uses at most \(n+s\) positive digit weights, since there are \(n\) site sums and \(s\) affine rows. Thus at most \(s\) coordinates are mixed. There can be only \(o(n)\) settled nonzeros at cost \(o(n)\). This proves the settled-edit assertion. For an optimal tilt, complementary slackness ensures that taking the least-energy local minimizer at every site has energy at most the convex optimum. Thus its nonzero support also has size \(o(n)\). A tied pair \(d,d'\) requires the tilted reading at the site to equal \(d+d'\), with at most \(4\lfloor\sqrt B\rfloor+1\) possible values. If the combined row is nonzero modulo the native prime, those readings are distinct across sites, since distinct \(\omega^i\) are distinct modulo \(p\). At the zero tilt only the prescribed odd sites can tie. Outside the tied sites, the small baseline support, and the \(o(n)\) repair support, each nonzero coordinate of \(f\) is a positive edit.

## Finite native replays

Use multipliers 1 and 2, the first four physical parities and all their possible raw carries. The small-counter bank is fixed across the scanned charts. The replay builds the independent original-prime join after all decisions and checks both exclusions and physical words. [Exact selector and post-hoc audit](../code/experiments/guarded_carry_extrema.py)

| \(p\) | Cap | Empty charts certified | Charts with an endpoint witness | Charts left | Peak states |
|---:|---:|---:|---:|---:|---:|
| 1153 | 3 | 96 | 0 | 0 | 702 |
| 1153 | 4 | 124 | 35 | 1 | 3,586 |
| 47809 | 7 | 95 | 0 | 97 | 17,247 |
| 47809 | 8 | 64 | 6 | 122 | 22,686 |

The four runs pay 96,258, 775,873, 15,350,764 and 24,492,893 digit relaxations respectively. At \(p=1153\), the endpoint witnesses give 23 distinct shortest words. The remaining chart uses multiplier 2, parity \(1000\) and carry zero. Its only viable cell, at modulus 127 and coarse height 4, has attained interval \([-127,127]\), stride 127 and centered moments \((4,0,2)\) through order two. Its sum of \(1-z^2\) is exactly two, and positive prefix descent gives an actual integral lift. This resolves all 160 chart decisions at cap four and, together with the cap-three cuts, certifies the minimum of four. The endpoint and moment probes certify chart occupancy and some witnesses rather than counting the complete shortest shell. At \(p=47809\), the independent audit verifies the six energy-eight witnesses and the minimum, but the guarded bank leaves 97 potentially empty charts at cap seven before that audit. [Interior carry replay](../code/experiments/guarded_carry_moments.py)

A synthetic cell with scores \(\{-5,-1,1,5\}\) gives a separate two-sided moment check. Its arithmetic hull admits both 1 and 3 as strict interior candidates. Degree-four polynomials recover the word at 1 and prove that 3 is absent.

The frequency cutoff also has an exact finite diagnostic at \(n=16,p=47809\). Choose the lexicographically first audited minimum of squared norm eight and take its eight nonzero sites. With the degree-one atom \((1+\cos(2\pi u))/2\), the product on any seven of those sites averages to \(1/128\). On all eight it averages to \(129/32768\) from the two additional frequency terms corresponding to the signed minimum. These values follow by summing the weights \(2^{\#\{h_i=0\}}/4^j\) on zero-residue tone tuples \(h\in\{-1,0,1\}^j\). The diagnostic uses a supplied shortest support to check the threshold. It does not supply such a support on a fresh input.
