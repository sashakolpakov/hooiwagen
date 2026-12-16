# Radial packing on the two saturated sections

The ordinary dimension is 256 in both cases. Evaluating the published dimension-256 radial packing inequality at the physical section covolume gives the following squared upper bounds.

| Official input, seed zero | Audited rotation-volume lower bound | Prior packing upper bound | Radial upper bound |
|---|---:|---:|---:|
| 512, matched two-track section | 64,848,207,788 | 46,308,784,666,159 | 46,248,329,274,152 |
| 1,024, twelfth section | 73,784,842,315,991,567,604,765 | 50,787,935,809,699,111,409,972,832 | 50,721,632,956,131,817,640,127,386 |

The new upper endpoints give existence within each section. Finding a physical word through either new ceiling and determining the twelfth section's exact minimum remain open. The independent check below reproduces the two upper endpoints. The lower values come from the separately verified conditional exterior-volume computations identified by their source digests in [sources.json](sources.json).

Write the official evaluation as X↦r modulo P. Put d=n/128, Y=Xᵈ, and take t=X−X¹⁴⁷ at n=512 or t=X²−X¹⁴⁷ at n=1,024. The section consists of all original words in the rational plane E+Et, with E=Q(Y). In any such integral physical word the head track is a, and the track at exponent 1 or 2 gives b itself. The remaining tail track is a signed shift of −b. Consequently a and b range over integral degree-128 packets. They obey the single congruence a(rᵈ)+(rᵘ−r¹⁴⁷)b(rᵈ)=0 modulo P, where u is 1 or 2. Its constant coefficient has unit weight, so the packet lattice has index P. It has an explicit integral basis consisting of P times the first unit vector and the other 255 unit vectors corrected in that first coordinate by their negative residues.

The original squared length is q(a)+2q(b). In ordinary Euclidean coordinates the equivalent vector is (a,(1+Y⁶⁴)b). Each pair bᵢ,bᵢ₊₆₄ maps to (bᵢ−bᵢ₊₆₄,bᵢ+bᵢ₊₆₄), of determinant two. With 64 pairs, the Euclidean covolume is exactly 2⁶⁴P. The checker constructs the entire basis and computes that determinant independently at both ranks. It also regenerates and authenticates the two literal organizer HNFs. In the recorded source audit it inverted the packet compression for every row of both lower-proof matrices and checked original membership, the induced physical metric, the complete determinants and each matrix's link to its lower-bound receipt. Membership together with the common covolume proves that these certified lower and upper bounds refer to the same saturated section.

The spherical polynomial and radial moments depend only on dimension. The verifier runs the published angular proof, substitutes the section covolume in its final expression, and obtains the same strict integer bracket at 320 and 640 bits. Only the final covolume differs from the public full-rank-256 calculation. The recorded run took 3.63 CPU seconds including both optional physical-matrix checks.

For offline replay, place this directory beside the repository's existing cumulative-packing directory and run the following command with python-flint installed.

```sh
python3 check.py ../cumulative-packing
```

The six public inputs are pinned by SHA-256 in [sources.json](sources.json). The offline command needs no private matrix, external site or word. If the two lower-proof matrices are available, pass `--bases /path/to/first-sweep` and install NumPy to repeat the additional 512-row audit. The stored [verification](verified.json) includes the angular signs, the interval around each squared threshold and the authenticated original input identifiers.
