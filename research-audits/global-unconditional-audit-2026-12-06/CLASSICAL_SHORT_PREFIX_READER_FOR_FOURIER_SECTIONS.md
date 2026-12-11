# A classical short-prefix reader for Fourier sections

**Alexander Kolpakov — Advent 2026**

Analytical lemma · 11 December 2026

The [collective-primitivity refinement](FOURIER_CARRY_SAMPLING_WITH_JOINTLY_PRIMITIVE_COORDINATES.md) removes rough factoring from the all-input use of this lemma. With deterministic compilation, the stronger-height forward construction has bounded polynomial quantum cost, and conditional Fourier sampling is its only quantum operation. The lattice argument below is unchanged.

Let M be an actual R-lattice of ordinary dimension D=nm, with a positive rational invariant Gram and its written mark. Let B>0 be a rational squared cap. Exact3/4-LLL gives a size-reduced basis b_i with Gram--Schmidt squares h_i and h_(i+1)>=h_i/2. Let k be the last index with h_k<=B, or zero if none.

Every vector of squared norm at most B lies in span_Q(b_1,...,b_k): a nonzero last coefficient at j>k contributes at least h_j>B. For i<=k, h_j<=2^(k-j)B, and size reduction gives

    ||b_i||² <= h_i+(1/4)sum_(j<i)h_j
              <=2^(k-1)B<=2^(D-1)B.                    (1)

Take the K-span of these prefix vectors, closing under the written mark, and intersect it with the ORIGINAL M by HNF. This is a saturated section containing every B-short vector. If its K-rank were m, choose m K-independent vectors from the prefix basis. Their nm scalar rotations are an ordinary independent set in M, with squared norms bounded by(1). Hadamard and the sublattice index then imply

    nd(M)^2 <= 2^(D-1)B.                                (2)

Consequently any proved strict lower bound g(M)>2^(D-1)B forces the computed section to be proper. This argument uses neither an unproved LLL output gap nor canonicality of the section. It also handles a nonfree M. All LLL, field-rank, rotation, intersection and saturation operations are classical polynomial bit operations.

For the forward Fourier target M=qR^m+e_- A R with m=r+1, g(M)>=q^(2-2/(nm)). Thus the strengthened, exactly checkable gate

    2^(nm-1)B<q^(2-2/(nm))                              (3)

replaces the canonical call by this classical proper-section algorithm, preserving the same sampled first-tag event. The original error budget for a canonical call can be omitted. A safer factor2^(nm+1) is also valid. Compared with the existing polynomial-rank determinant gate, (3) increases logq by only O_r(n²); the rough cyclic compiler allows the corresponding interval start with polynomial written height and unchanged expected trial bound. The all-input fixed-rank procedure is therefore expected polynomial QUANTUM time under this stronger height choice: its quantum operations are verified rough-modulus factoring and the actual conditional Fourier samples. No uncharged first-bearing branch is used.

For the unary paired ideal L_c={(x,v) in V²:v-cx in R}, its ordinary dimension is2n and covolume1/q. If E bounds the captured pair's squared norm, the gate

    2^(2n-1)E<q^-1/n                                   (4)

gives a classical saturated K-line containing every E-short pair by the same proof. The deterministic unary cyclic compiler already gives a unit tap, so this variant needs no rough factoring merely for coordinate primitivity. It does not imply that every first label is a unit; the stronger exact-congruence claims about properness must retain their separate unit-label hypothesis.

Neither (3) nor (4) proves that the pulled-back original section or ideal is proper. Under the separately checked full-basis cap-linearization condition, the unary section can be the whole original image. The induced metric and measured ideal index still need an original-word progress argument. The derivation and review used no mathematical programs, numerical experiments, tests or builds.
