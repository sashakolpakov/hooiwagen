# Radial weights in the whole-ideal packing bound

Weight a lattice point at distance \(r\le1\) from the center of the translated unit ball by \(r^{-j}\), where \(j=3n/16\). Applying these weights to the same spherical polynomials as in the cumulative-packing calculation gives the following existence bounds in the original coefficient metric. Each bound is a squared length.

| Rank | Seed | Earlier radius used for the orbit count | Sharper existence bound |
|---:|---:|---:|---:|
| 256 | 0 | 31,238,506 | 31,224,415 |
| 512 | 0 | 59,577,660 | 59,563,979 |
| 512 | 1 | 59,536,639 | 59,522,967 |
| 1,024 | 0 | 115,516,807 | 115,503,388 |
| 1,024 | 1 | 115,507,961 | 115,494,543 |

The integers in the third column are the closed squared radii in the separately verified [orbit-count calculation](README.md). The radial calculation guarantees a word inside each smaller ball. It does not enumerate that ball.

## Reproduce

Run `python3 radial.py` in this directory with python-flint and assertions enabled. The script rebuilds the nonnegative harmonic expansion, checks the original cumulative integral at all critical points, regenerates all five organizer HNF digests, and certifies the new endpoint integrals and integer floors. The three dimension checks took 0.070, 0.628 and 5.311 CPU seconds on the recorded host. They cover the supplied rational parameters and include the predecessor checks. Searching for the angular and radial parameters is separate.

## Why the new endpoint suffices

Use the normalized spherical polynomial \(f\) from the [unweighted proof](README.md), with strictly positive constant Gegenbauer coefficient \(c_0\). Write \(w(t)=(1-t^2)^{(n-3)/2}/(1-t)^n\). Up to the previously certified angle \(H_0\), the cumulative integral of \(wf\) is nonpositive. Integration by parts against the positive decreasing factor \((1-t)^j\) gives the same inequality for \(w(t)(1-t)^jf(t)\) there. The exact coefficients of \(f(H_0+t)\) are nonnegative. The weighted cumulative integral is therefore increasing from \(H_0\) to the proposed \(H<1/2\), and it suffices to check that its endpoint remains negative. The verifier performs that test by directed incomplete-beta moments.

At a separation of at least \(\sqrt{2(1-H)}\), fix the ratio of the distances from the center to the two lattice points, and let \(a\ge1\) be the hyperbolic cosine of its logarithm. Relative to the equal-distance ray, the signed pair integral acquires, apart from a positive constant, the decreasing factor \(((1-t)/(a-t))^{n-j}\). Each ray ends at cosine at most \(H\), so integration by parts bounds every such off-diagonal term by zero. For the random sum of the radial weights, the positive harmonic coefficients bound the pair sum below by \(c_0\) times the square of the expected sum. The diagonal contributes \(f(1)\) times the expected sum of the squared weights. The first and second radial moments in the unit ball are its volume times \(n/(n-j)\) and \(n/(n-2j)\), respectively. They are finite because \(2j<n\). Rescaling to covolume \(P\) gives
\[
 \mu \le \frac{2(1-H)}{\pi}\left[
 P(n/2)!\frac{f(1)}{c_0}\frac{(n-j)^2}{n(n-2j)}
 \right]^{2/n}.
\]
The moment factor is \(169/160\). Each listed ceiling is the verified integer floor of this bound.

The [terminal lower-bound records](lower-terminals.json) describe separate whole-ideal exclusions. They identify the independent checks completed before the 13:24 UTC cutoff and distinguish the later consolidated manifest from those source receipts. Replaying the lower searches also requires their archived Fourier intervals, direction banks and prior class certificates.
