# Selecting a Gaussian target from the split-prime input

The inputs are the dyadic degree n≥4, the prime p, and an element ω of order 2n. The objective is the least positive squared coefficient norm of an integer word f with f(ω)=0 in F_p. The map to the terminal Gaussian target λ is integral and linear.

The original conductor fold recognizes an isometry of the input lattice and its metric and follows one certified child. The extension constructs an isometry on a symmetric ambient ideal and a closest-vector correction for each projection. The searches below select a target on the split-prime family. Their costs depend on the numerical prime or on the size of an integer ball. [Original fold](CONDUCTOR_FOLD.md) · [Symmetric extension](SYMMETRIC_EXTENSION_CORRECTION.md)

## The Gaussian target

Write n=2m, Y=X², f=a(Y)+Xb(Y), and choose the centered lift k of −ω/(1−ω²) modulo p. In S=Z[Y]/(Yᵐ+1) put t=k(1−Y), z=a−tb and w=1+t t̄=A−D(Y+Y⁻¹), with A=1+2k² and D=k². At each halving send e(Y²)+Yo(Y²) to A e+D(1+Y²)o, and replace (A,D) by (A²−2D²,D²). The last two integer coefficients give the Gaussian target λ. The map on the original word is linear.

This map preserves the input congruence. Initially z(ω²)=f(ω) and w(ω²)=0 modulo p. At a halving step with evaluation root θ, the new denominator is the product of w(Y) and w(−Y), so it vanishes at θ². The equality A=D(θ+θ⁻¹) modulo p shows that evaluation of the output at θ² multiplies evaluation of its input at θ by A. This factor is nonzero because D is a unit and θ has order at least eight at each performed step. Thus a label (h₀,h₁) represents words in P precisely when h₀+ωᵐh₁ vanishes modulo p.

To check the fiber price independently, lift λ backwards to an integral word z₀. At each step A is odd, gcd(A,D)=1 and 1+Y² divides 2 in the next ring. Thus one can solve for o modulo A before computing e by division. The one-step kernel consists of Yw c for lower-field words c. Setting the output to zero gives o=Ac and e=−D(1+Y²)c. The map sends w times a lower-field word to the next denominator times that word. Lifting the successive kernels therefore gives wV, where V consists of words with zeros at positions 0 and m/2.

Every original word with this target is uniquely of the form (a,b)=(z₀+tr+v,r−t̄v), with r an arbitrary word and v in V. Its energy is

    q(z₀+tr) + q(r) + q(v) + q(t̄v) + 2⟨z₀,v⟩.

The cross terms between r and v cancel. The first minimization is the signed-cycle problem. The second has the same nearest-neighbor quadratic with two pinned zeros. The coordinate error bound m/2 from the signed-cycle proof still applies because shifting a group of errors separated from zero leaves the pins fixed. For the zero target the ordinary price is zero and the least positive price is 1+2k². Indeed a nonzero signed first difference has even coefficient sum and thus squared length at least two. A coordinate unit for r attains the bound. [Signed-cycle proof](SYMMETRIC_EXTENSION_CORRECTION.md) · [Fiber implementation](../code/experiments/gaussian_terminal.py)

## Direct selection

For each prefix, squared energy e and residue s, store one Gaussian target of a word attaining (e,s). For the next coefficient c in position j, add c² to the energy, cωʲ to the residue, and cλ(Xʲ) to the target. Any representative suffices because the cost and residue of every suffix add independently. Double the cap from one until a positive zero-residue shell occurs. The smallest such energy is the exact minimum and its stored target is an optimum label. Up to the final cap B, this costs O(npB^(3/2)) dictionary operations and O(pB) labels of polynomial bit length. [Target-valued implementation](../code/experiments/native_target_selection.py)

## Selection without a table indexed by the prime

At threshold B enumerate two lists of nonzero words with squared energies at most floor(B/2) and ceil(B/2). Enumerating representatives with positive coefficient at position zero suffices because a signed rotation places any nonzero word there. Store each smaller-side word with residue r≠0 under r^(2n) mod p. Two residues have the same key precisely when their ratio is a power of ω. A lookup table of 2n roots gives the rotation. Align the words, subtract and check the resulting nonzero word and its energy. Check zero residues directly on the larger side.

Every feasible word has this split. At a coordinate with absolute coefficient at least two, split its magnitude into floor and ceiling halves, retaining its sign. Either square costs at most half the original square. Split the unit coordinates as evenly as possible. Both words then cost at most ceil(B/2), and their energies sum to at most B, so one costs at most floor(B/2). Negating one word gives the difference convention. Independent anchoring preserves a matching signed rotation, and a zero part is covered by the direct check.

For B≤μ (the true minimum), all words in one smaller-side residue lie in the ball of radius sqrt(μ/2) and are separated by at least sqrt(μ). Their pairwise inner products are nonpositive. There are at most 2n nonzero such words. After unit normalization, their Gram matrix G satisfies tr(G²)≤2r for r vectors, since off-diagonal squares are at most minus the corresponding entries and the sum of all Gram entries is nonnegative. Its rank at most n gives r≤2n. Each bucket has at most 2n residues and hence at most 4n² smaller words. Total time on the native interval 2^(n/4)≤p<2^(1+n/4) is polynomial in n and log p times the number of integer words of energy at most ceil(μ/2). This last factor can be exponential when μ grows linearly. [Orbit join](../code/experiments/native_target_selection.py)

## Independent checks

From the repository root, `python3 experiments/native_target_selection.py 64 67073 1266` runs the orbit selector and prints the Gaussian label and a witness. Add `--method table` to run the direct table selector. Run `python3 experiments/replay_native_targets.py` for the independent checks. The supplied modulus is assumed prime beyond the deterministic 64-bit primality test. [Replay](../code/experiments/replay_native_targets.py)

Both counts include all threshold passes. They measure enumerated words. Hashing, comparisons and the rotations of matched pairs also take work. Every selected Gaussian target was independently priced in the original lattice, and the resulting vector was checked against its prime congruence.

| n | p | ω | minimum squared length | smaller-side build words | larger-side query words | larger target coordinate (bits) |
|---|---|---|---:|---:|---:|---:|
| 8 | 97 | 8 | 4 | 17 | 20 | 16 |
| 64 | 65537 | 13987 | 3 | 2 | 14 | 368 |
| 64 | 67073 | 1266 | 4 | 129 | 135 | 462 |
| 128 | 4294968833 | 3579871529 | 6 | 32771 | 33154 | 1946 |

The degree-128 word was 1+X+X^65+X^78−X^110−X^114. All 140 admissible degree, prime and root triples in degrees 4, 8 and 16 with p≤257 were also checked using an independent exact residue bitset. [Independent pricing implementation](../code/experiments/gaussian_terminal.py)

## Detecting the true shell in one characteristic

For the native prime interval, the published signed Johnson bound gives μ≤0.067310n for sufficiently large n. Fix a shell of energy μ and one evaluation residue. For each point x in it, start an integer subword y at zero and move it one coefficient unit toward x at a time until q(x−y)≤μ/2. The last decrease is at most 2√μ. Because y and x−y have coordinatewise matching signs, q(y)≤μ/2+2√μ. Points attached to a common y are at distances at least √μ from each other and within √(μ/2) of y. The same obtuse-set argument gives at most 2n+1 points per center. Therefore every residue fiber of the shell, also after imposing coordinate restrictions, has cardinality at most (2n+1) times the integer ball count at μ/2+2√μ. At t=1/56 the theta bound gives binary exponential rate at most log₂(1+2t/(1−t³))+0.033655 log₂(56)<0.247. Thus the count is strictly below p≥2^(n/4) for all sufficiently large n. [Native minimum bound](SIGNED_JOHNSON_JOIN.md)

The zero-residue shell count modulo p equals the sum of 1−f(ω)^(p−1) over the shell. On the first feasible shell that count cannot vanish modulo p. Branching on the next coefficient retains a nonempty subset whenever its count is nonzero. An evaluator for that single Fermat moment on restricted shells would therefore select a winning word. The explicit direct methods here still incur a factor depending on p or on the size of a short-word list.
