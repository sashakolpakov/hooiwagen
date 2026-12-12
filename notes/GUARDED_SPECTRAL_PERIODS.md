# Learn Walsh periods and interaction width from paired paths

On a guarded physical chart let \(b(x)\in\mathbb F_2^d\) be literal local digit bits and \(w(x)\) an integer signed guard whose positive leaves verify the original target. A failed single-parity search can still leave a positive joint bin. Two structural tests acquire either the exact period quotient of the signed law or its interaction graph. Both use the same synchronized physical transfer and avoid a table of all masks. [Guarded parity selection](GUARDED_WALSH_SELECTION.md)

## Acquire the exact Walsh support span before listing its masks

Let \(F_j(z)=\sum_{b(x)=z}w_j(x)\) for a written bank of additive-mark weights. Write \(\widehat F_j(u)=\sum_z(-1)^{u\cdot z}F_j(z)\). A single signed guard is one bank choice. The raw score powers through order \(2k+2\) form a second choice. For any \(\lambda\in\mathbb F_2^d\) the doubled tape can price
\[
 C(\lambda)=\sum_z\sum_j F_j(z)F_j(z+\lambda).
\]
At each literal site impose the prescribed XOR of bits on the two physical records. Multiplication of the two weights uses their additive-mark moments. Orthogonality gives
\[
\sum_{u:\,u\cdot\lambda=1}\sum_j\widehat F_j(u)^2
                    =2^{d-1}\big(C(0)-C(\lambda)\big).
\]
Thus zero is a certificate that \(\lambda\) is a period shared by every \(F_j\). Positivity proves that the support leaves the hyperplane \(u\cdot\lambda=0\).

To acquire a support mask from that positive energy, fix a prefix \(v\) of \(h\) mask bits. Write \(C_\delta(v)\) for the doubled tape with prefix sign \((-1)^{v\cdot(b(x)+b(x'))_{\le h}}\) and suffix XOR \(\delta_{>h}\). If \(\lambda_{>h}\ne0\), the energy in this prefix with \(u\cdot\lambda=1\) is exactly
\[
 2^{d-h-1}\left(C_0(v)-(-1)^{v\cdot\lambda_{\le h}}C_\lambda(v)\right).
\]
If \(\lambda_{>h}=0\), either every mask in the prefix is eligible, or none is. Descend through positive child energy to an actual mask.

Maintain the binary span \(U\) of the masks already found. Test the basis normals of \(U\) using the displayed correlation gap. A positive normal gives a mask outside \(U\) and increases the rank. If all gaps are zero, the support span is exactly \(U\). For a measured rank \(r\), this uses \(O((1+r)d)\) doubled tape prices. A proposed rank cap can be rejected as soon as a positive normal shows an additional independent direction. The cost does not depend on the sizes of Walsh coefficients or on a threshold such as the previous spectral energy divided by the squared positivity threshold. An affine support hull can also be acquired by starting at one attained mask and testing the opposite affine value of each current normal.

## Use quotient bins and share the acquisition across score moments

Let \(H=U^\perp\). Inverse Fourier implies every \(F_j\) is constant on cosets of \(H\). Use a basis of \(U\) as \(r\) parity counters on the physical tape. This prices all \(2^r\) quotient-tag moment vectors. One positive aggregate bin of a signed weight suffices for physical prefix descent. If all quotient masses are nonpositive, no subdivision by further literal sign parities of this same signed law has positive mass. Cancellation between different physical words at one full bit label can still hide an original target.

For an integer raw defect \(z\), choosing \(w_j=z^j\) through \(2k+2\) prices the signed Gram of every quotient tag. Look for any positive direction of
\[
                     H_{i j}=\sum_{\text{paths in tag}}(1-z^2)z^{i+j},
                     \qquad 0\le i,j\le k.
\]
A positive direction proves that one path has \(z=0\). On literal physical prefixes, child Gram matrices sum to the parent, so retain a child with positive inertia and continue to one actual word. These tests can succeed even when \(w=1-z^2\) has nonpositive mass on every tag. They use the measured common support span of the entire moment bank, which can be larger than that of a single signed weight.

If the ordinary moment Gram at each tag supplies a nonzero annihilating polynomial of the attained defects, divide out its powers of \(z\). If the original annihilator vanishes at zero, the remaining polynomial divided by its value at zero is one there and zero at every attained nonzero defect. If the annihilator is nonzero at zero the tag has no target. Squared selector weights are therefore exact target indicators on the tag. The same polynomial is valid on every physical prefix, so sums of the priced conditional moments give exact counts and rank queries on this measured case.

For a signed law with a positive quotient tag, its period size \(2^{d-r}\) is at most the number of distinct original target words in the chart, provided the bits are functions of the physical words. Every member of that positive coset has positive mass and hence contains a target. In particular a broad literal-bit chart with few true words cannot rely on a small signed period rank alone.

## Interaction width can be small even at full rank

For two literal coordinates \(i,j\), the exact Walsh energy of masks that use both is
\[
 2^{d-2}\big[C(0)-C(e_i)-C(e_j)+C(e_i+e_j)\big].
\]
Place an edge \(ij\) when this is positive. Every supported mask of every law in the bank is a clique of this graph. This test uses \(1+d+\binom d2\) literal pair shifts and acquires the graph before asking for its individual coefficients. The same construction applies to any written invertible binary change of coordinates by using its corresponding literal shift vectors. An optimized full tag in the changed coordinates is translated back to original bits before imposing it on the physical tape.

For a fixed signed guard and an input-certified decomposition of width \(h\), every clique appears in a bag. List the masks contained in the bags and evaluate their signed coefficients by one physical transfer each. Inverse Fourier is a sum of factors whose scopes are contained in those bags. Standard elimination of a bit maximizes the sum by trying its two values for each setting of the remaining bag bits. Backtracking gives the maximizing tag. A positive maximum is followed by the original physical prefix readout. A nonpositive maximum certifies the same signed law has no positive full-tag bin. This algorithm costs polynomial prep plus \(2^{O(h)}\) per bag after the actual decomposition and coefficients have been found.

If the full bits encode paths injectively and the signed leaf guard is positive exactly at original targets, the nonpositive maximum certifies that the chart is empty at the target. For projected bits the certificate is only about the signed aggregates.

One input-only sufficient condition is graph treewidth \(h\). A width-\(h\) decomposition has a bag of size at most \(h+1\) separating the vertex set into components of size at most half. Assign each vertex to one of its bags and take a centroid of the resulting weighted tree. Edges outside the centroid bag cannot connect different tree components. Enumerating all sets of at most \(h+1\) vertices finds a suitable separator in \(d^{O(h+1)}\) work. Recurse on the components and retain the ancestors' separators in the bags. The resulting width is \(O((h+1)\log d)\), still quasipolynomial for polylogarithmic \(h\). The exact replay instead measures a simple greedily acquired elimination order.

One can also test a written sparse envelope on a graph with additional edges. Evaluate just the retained bag masks and optimize the clipped inverse transform \(F_{\mathrm{clip}}\). With the unnormalized coefficient convention above, the exact leakage is
\[
    R=C(0)-2^{-d}\!\!\sum_{\text{retained }u}\widehat F(u)^2
                 =\sum_z|F(z)-F_{\mathrm{clip}}(z)|^2
\]
for one signed law. A clipped maximum above \(\sqrt R\) proves a positive actual tag there; a maximum at most \(-\sqrt R\) proves all actual tags are nonpositive. Test those comparisons by rational arithmetic. Other results leave a measured unresolved envelope. This avoids requiring every discarded coefficient to vanish.

An input-selected envelope can use the measured pair energies as edge weights. If one retains all its clique masks, the omitted leakage is bounded by \(2^{-d}\) times the sum of the pair energies of omitted edges. Each omitted mask has at least one such pair. A maximum-weight forest minimizes this upper bound among forest envelopes and has width one. Before paying for its bag coefficients one can screen it using the resulting upper bound, and after pricing use the exact leakage above.

## Exact finite checks

At \(n=8,p=97,\omega=8\) the replay uses energy four and raw target zero. The guard moduli, bit coordinates and fixed-magnitude support below are diagnostic selections. It obtains the Walsh span, the quotient bin and the original word without being given any of them. Independent physical enumeration checks the minimum and the mask or degree boundaries. [Period and shared moment replay](../code/experiments/guarded_spectral_periods.py)

- With modulus 21 on the first three sign bits, all one- and two-parity bins are nonpositive. The acquired rank-three span gives one positive full tag and recovers \((-1,-1,0,1,0,1,0,0)\). The measured acquisition pays 13 correlation prices and 30,987 doubled arc updates.
- With modulus 2 on four fixed-magnitude sign sites, the actual literal bit hull has rank four and the Walsh span has rank three. It acquires the shared antipodal period and the same shortest word from eight quotient tags. The acquisition pays 21 correlation prices and 336 doubled arc updates.
- With modulus 9 the signed guard is nonpositive in every tag and the degree-one Gram test also fails everywhere. A shared rank-three moment bank gives one degree-two positive bin and recovers \((0,-1,-1,0,1,0,1,0)\), also at energy four. The acquisition pays 13 prices and 38,514 doubled arc updates.

The interaction replay learns a width-zero graph on 40 sign bits with full Walsh rank. It prices 41 distinct coefficients and finds the unique positive tag without a \(2^{40}\) table. A second synthetic control has one exact interaction and a positive certificate on a width-zero clipping with nonzero measured leakage. On the native modulus-21 chart the independent interaction route learns the three-vertex clique and reproduces the same energy-four word. [Interaction and leakage replay](../code/experiments/walsh_interaction_envelope.py)

The general native family still needs a source or geometry bound forcing a low support rank, an affordable interaction width, a useful measured leakage margin, or another valid cut.
