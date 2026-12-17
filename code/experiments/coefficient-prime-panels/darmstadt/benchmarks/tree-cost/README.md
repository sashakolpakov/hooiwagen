# Checking the cost of two complete rank-1,024 shortest-vector searches

These are the official Darmstadt conductor-2,048, rank-1,024, seed-zero and seed-one ideals in the ordinary coefficient norm. Each comparison uses the **same ordered full basis and the same fixed squared radius**. The radius is an independently certified upper bound on the squared minimum. The entries count the root and all integer suffixes admitted by the partial quadratic inequalities, including suffixes with no integral completion.

| Seed | Squared radius | Ordinary depth | Ordinary nodes at that depth, at least | Ordinary full-tree upper | Rotation-preserving full-tree upper | Guaranteed ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 115,478,643 | 576 | 2^8235 | <2^8313 | <2^8131 | >2^104 |
| 1 | 115,469,799 | 560 | 2^8321 | <2^8400 | <2^8212 | >2^109 |

The ratios compare admitted nodes. Setup costs, candidate proposals that fail a partial test, per-node costs and time to a first hit require separate measurements. Running these two high-rank trees through completion and obtaining the ambient shortest vectors remain open.

The tighter tree admits fewer than \(2^{8127}\) and \(2^{8207}\) nodes. It retains a signed rotation of every word \(z\) that is locally minimal for its finite multiplier set \(F\), including every globally shortest word. Here local minimality means \(q(bz)\ge q(z)\) for each \(b=1\pm X^k\) carrying positive weight in the certificate. Adding a nonnegative weighted sum of these inequalities to the mean rotation energy and bounding the result in each Fourier mode gives the tighter cutoff. The admitted-node ratios to the ordinary traversal exceed \(2^{108}\) and \(2^{114}\).

To recover the full closed ball, repeatedly multiply a nonlocal word by a member of \(F\) that strictly lowers its grade. Each product is a nonzero ideal word, and the positive integral grade makes the process terminate at a local minimum. Starting from the local orbits in the tree, try division by every \(b\in F\). Keep integral quotients in the original ideal whose grade strictly increases and stays within the cap. Process each recovered signed rotation orbit once. Multiplication commutes with signed rotations, so the reverse search reaches every original word. Add zero and expand the orbits for an explicit signed list.

There are 15 and 19 positive-weight multipliers. If \(L\) is the certified squared-minimum floor and \(U\) is the tabulated squared radius, open balls of radius \(\sqrt L/2\) about the original points are disjoint. They fit inside a ball of radius \(\sqrt U+\sqrt L/2\), so there are at most \((1+2\sqrt{U/L})^{1024}\) points. One division trial per multiplier per recovered orbit gives fewer than \(2^{4542}\) and \(2^{4543}\) trials in addition to the tree nodes. Both are operation counts. [Integer price checker](inverse_cost.py) · [Original squared-minimum floors](../whole-four/README.md)

## Reproduce the arithmetic

With Python 3 and python-flint (tested with 0.9.0), run `python verify.py` beside the two compressed geometry files. The reader uses 192-bit Arb balls and exact rational determinant arithmetic. It verifies both table rows and an additional intermediate choice of weights. For a single named fixture use `python verify.py --seed 1 --hnf PATH`; this also compares the literal input-file digest. On the reference host the two pricing replays together took 0.56 seconds wall time and 0.24 seconds user CPU. This excludes basis acquisition and geometry certification.

Run `python verify-first.py` alongside the same two geometry files to check the shortest-shell prices. It reads [the rational multiplier certificates](first-only.json.gz), checks both sets of Fourier inequalities with 224-bit Arb arithmetic, and recomputes the suffix bounds. It also prices a separate search using the final 512 Gram–Schmidt directions and the ordinary sphere, giving shortest-shell upper bounds below \(2^{8207}\) and \(2^{8288}\). Each search has its own surviving rotation. Both scripts accept `--seed` and `--hnf`.

## Why the search keeps the shortest vectors

Let \(e_i\) be the orthonormal Gram–Schmidt directions of the full basis, \(g_i\) its squared pivots, and \(R\) the integral negacyclic shift. For positive weights \(w_i\) constant on blocks of 64, set \(H=\sum_i w_i e_i e_i^*\). Averaging \(H\) over powers of \(R\) diagonalizes it in its unit Fourier basis. In mode \(j\) the eigenvalue is \(\sum_i w_i |\langle e_i,f_j\rangle|^2\). The geometry supplies upper bounds for the block sums of these squared projections. For the minimum block weight use the exact identity \(\sum_i |\langle e_i,f_j\rangle|^2=1\), and apply the supplied bounds to the excess weights. Let \(D\) be the largest resulting upper bound over the modes. Every original word of squared norm at most \(U\) has some rotation with \(H\)-energy at most \(UD\). Enumerating this ellipsoid, checking the Euclidean sphere and expanding signed rotation orbits recovers the whole original ball.

## Checking the upper and lower counts

For an integer suffix, the next cost is \(w_i g_i(k+c)^2/U\), where the real shift \(c\) depends on the suffix already chosen. Write \(\theta(x)=\sum_{k\in\mathbb Z}\exp(-xk^2)\). By Poisson summation the shifted sum is at most \(\theta(x)\) for every shift. With the inverse temperature absorbed into the weights, summing successively over the suffix gives the bound

\[
1+ e^D\sum_{m=1}^n \prod_{i=n-m+1}^n \theta(w_i g_i/U).
\]

Replacing each pivot by its certified lower bound gives an upper bound on this expression. The verifier recomputes the maximum Fourier charge, every suffix product and a strict comparison with the reported power of two.

For the ordinary lower bound fix the tabulated depth and write \(Z(t)\) for the sum of \(\exp(-t E)\) over every integer suffix, with ordinary energy \(E\) in units of \(U\). For \(0<a,\ell<1<b\), the number in the sphere is at least

\[
 e^{t\ell}\{Z(t)-e^{-(1-a)t}Z(at)-e^{(b-1)t\ell}Z(bt)\}.
\]

The subtractions bound the contributions with \(E\ge1\) and \(E\le\ell\). For the positive term the half-shift is a uniform lower bound for every shifted theta sum, by the Jacobi triple product. For the subtractions the zero-shift upper bounds apply. If the certified lower pivots are \(p_i\), the determinant identity \(\prod_i g_i=P^2\) gives \(p_i\le g_i\le p_i P^2/\prod_j p_j\). Thus the reader obtains both sides from the same dyadic pivot table and the determinant. It uses the four supplied rational parameters at the selected depth and rounds the final inequalities outwards.

## Geometry and provenance

The two compressed inputs contain the determinant, cap, lower pivots, block Fourier upper bounds scaled by \(2^{35}\), integer weights scaled by 4,096 and the four annulus parameters. Their digests are pinned in the script. Each also gives SHA-256 digests of the corresponding organizer HNF, full physical panel, original geometry, original pricing, independent physical replay, and packing input. The manifest repeats these identifiers and gives the paths relative to the archived research tree.

The distributed reader starts at the certified pivot and Fourier bounds. Independent authentication of those bounds used the full original files and the two physical panels. Each physical row passed the organizer evaluation and the full matrix had nonzero determinant modulo 65,537. Triangular integral row combinations gave pivot uppers whose product was strictly below \(4P^2\). Membership makes the determinant a multiple of \(P\), so the panel has determinant of absolute value \(P\). The excess above \(P^2\) also bounds the pivot errors and the angles to the Gram–Schmidt directions. A second reconstruction with a signed Walsh change of coordinates measured log determinant defects below \(3.75\times10^{-27}\) and independently enclosed all Fourier block sums. The two second reconstructions used 62.84 and 63.00 process CPU seconds after their earlier guarded attempts. Rebuilding the geometry requires those larger physical files. Reproducing the packing upper bound also requires its separate certificate.
