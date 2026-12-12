# A change of Gaussian pairing that selects a native minimum

The same modular pair-law search at degree eight can succeed or fail depending on which physical coordinates represent a Gaussian integer. On the input \((p,\omega)=(26449,5935)\), the canonical pairing returns no word. One of six other pairings returns two of the 16 shortest words. On a successful path two physical candidates survive all synthetic equations. The original prime selects the more expensive candidate.

## The seven charts

For \(h=1,\ldots,7\), pair the eight coefficient positions by \(i\leftrightarrow i\mathbin{\mathrm{xor}}h\). Write the lower-index coordinate as the real part and the other as the imaginary part. Each chart is an integral isometry onto four Gaussian coefficient blocks. The canonical case is \(h=4\). In every chart a block \(z=a+ib\) has squared length \(a^2+b^2\) and the auxiliary reading \(a+\omega^4 b\pmod p\). Reassemble the physical coefficients in their original positions before evaluating the native equation \(f(\omega)=0\). A noncanonical Gaussian scalar action need not preserve that equation. [Pair-law theorem and change of scalar action](NATIVE_PAIR_EDGE_TREES.md)

For two affordable block pairs satisfying the same law \(s_2=\alpha s_1+d\), their difference satisfies its homogeneous law. For any three pairs of squared length at most \(B\), the Gaussian determinant of two such differences vanishes at \(i\mapsto\omega^4\). Its complex modulus is at most \(4B\) by Cauchy–Schwarz, so its integer norm is at most \(16B^2\). If \(p>(9B)^2\), divisibility by \(p\) implies that the determinant is zero. The same evaluation is injective on each Gaussian disk of radius \(\sqrt B\) because the norm of a nonzero difference is at most \(4B<p\). With \(\alpha\ne0\), two distinct affordable pairs therefore determine a physical affine Gaussian line whose two coordinate projections are injective. These facts explain the finite pair lookup used by the replay.

Use the cheapest row of exact Gram LLL at \(\delta=0.75\) as the cap. Take the first five rows strictly above that cap, or all of them if fewer, and include both signs. For every ordered pair of blocks, let every pair of reference rows with different readings at both blocks propose the line through its two modular points. Deduplicate equal modular lines and price each on the physical Gaussian disk. Retain a law if it has at least two physical pairs of total cost at most the cap. Starting at block zero, test all six Hamilton paths in each chart and all their retained edge choices. Keep a partial path only if at least two distinct root values still admit a physical prefix within the cap. Require the same ambiguity at the completed path and apply the original native equation separately to its survivors. These pruning conditions deliberately test the case with unknown endpoints and can discard a unique winning continuation. The fixture was chosen after an exploratory scan of split primes.

## Original-prime selection

The input cap is 17. The four available longer rows have energies \(21,21,24,21\). Their eight signed versions generate all seven menus. The canonical chart tests 252 distinct two-block laws and 789 terminal candidates. It returns none. Across the seven charts the replay charges 2,352 reference-pair inspections, 2,180 distinct law prices, 124,260 disk lookups, 101,225 attempted joins, 441,753 lane lookups and 9,384 original checks on 3,348 completed paths. Only \(h=7\) succeeds.

In increasing order of the lower site, the \(h=7\) blocks are \((0,7),(1,6),(2,5),(3,4)\). One successful path visits blocks \((0,2,3,1)\). Its local laws have 21, 4 and 9 affordable block pairs respectively. In order, their modular slope and intercept pairs are \((21440,0),(3286,24888),(15728,0)\). The complete path has precisely these two physical survivors.

| Original coefficients | Squared length | Value at 5935 modulo 26449 |
|---|---:|---:|
| \((0,-1,-1,0,-2,1,3,1)\) | 17 | 0 |
| \((1,-2,2,1,-1,0,1,-1)\) | 13 | 12589 |

An independent audit enumerates 1,425 points through energy 17 in each four-dimensional physical half and checks all opposite syndromes with the true joint energy. The 16 nonzero native words found form the single signed rotation orbit of a cheapest LLL row. The constructive gain is coverage over the identical canonical law search. The input LLL incumbent already attained the minimum. The seven charts and the path ambiguity filter have no established coverage bound on arbitrary inputs. [Reproducible selector and independent audit](../code/experiments/synthetic_gaussian_pairing.py)
