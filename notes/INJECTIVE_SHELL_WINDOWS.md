# Preparing a shortest-word state from one modular window count

On the native coefficient lattice, at every positive trial energy through the first occupied shell, at most four crossing digits and four free prime residues identify an entire word. The crossing positions and residues are unknown. They can be included in a single integer key queried through one modular interval. If the tower prices the parity of that joint window and its one-bit physical moments, a state supported on shortest words can be prepared with constant success probability at the first occupied grade. The total parity can vanish and the number of shortest words can be exponential. There is also a reversible preparation of the uniform pure state to error ε at cost polynomial in log(1/ε).

A subsequent [single-residue construction](SINGLE_RESIDUE_STATE.md) reduces the native query to one shared prime residue and a crossing digit by allowing polynomial key multiplicity. It also handles general rational metrics through one quotient class. A separate [Gaussian trace construction](GAUSSIAN_TRACE_WINDOWS.md) gives linear field-valued windows directly in an invariant metric.

## A key at each trial grade

Write P for the kernel of the prime evaluation, μ for its least positive squared coefficient norm, and e for the trial grade. Use the depth-first leaf order of the actual conductor tree. Set t=floor((e−1)/4). Read the coefficients from left to right. Whenever adding a digit would make the current piece cost more than t, close that piece, record the position and value of the crossing digit, and start a fresh piece after it. The cost of the closed piece and its crossing digit is at least t+1. Thus there are at most floor(e/(t+1)) ≤ 4 crossing digits and at most five pieces, allowing empty pieces.

An arm specifies all crossing positions, their signed digits, and the exact energies of the pieces. Enumerate these choices, rejecting incompatible totals and inequalities. A piece of energy at most t never crosses internally because costs are nonnegative. The recorded crossing inequalities therefore characterize the arm exactly. The enumeration uses at most (n(e+1)) raised to an absolute constant, even on a failed grade. For a polynomial native cap this includes charging all grades from one. There is no advance choice of a winning arm.

Suppose e ≤ μ. If two different words in a piece had the same prime residue, their difference, extended by zero, would be a nonzero member of P of squared norm at most 4t < e. Hence each piece has at most one realization at its prescribed residue. The native root equality and the crossing digits determine the last piece residue from all the preceding ones. Consequently the arm and the canonical residues of its first at most four pieces are an injective key for the true physical words. The reasoning uses the minimum only in the proof. The algorithm constructs the key at every grade with e as its only energy input.

For example, pad unused residue slots with zeros and put the arm number above the four base-p digits. Choose W a power of two larger than the whole key range. Its bit length is O(log p + log(n(e+1))). This is a linear expression in the canonical piece residues for each arm, regardless of the number of possible keys.

## The parity query

For odd a modulo W, arbitrary b modulo W and power-of-two L ≤ W, count true words modulo two subject to the following window, optionally with one specified physical bit fixed to one.

$$
                (a \cdot \mathrm{key}(x)+b) \bmod W < L.
$$

At a fixed arm, open the paths to its crossing positions and expose the roots of the maximal subtrees of each piece. Each interval of leaves is a union of O(H+1) such subtrees for tree depth H. Assigning their grades and adding their original labels gives the piece grades and residues. Canonical residues use bounded integer wrap variables. The hash condition adds one more linear modular interval with polynomial-bit coefficients. A literal bit of a signed-digit encoding adds one physical site and its ancestor path. A complete physical prefix, if desired, fixes whole subtrees and at most one partially specified digit. Sum the original root-target prices over disjoint arms. This operation retains both complementary sides of the prime check.

One sufficient implementation is a [modular tower certificate](PRIME_POWER_TOWER_WINDOWS.md) that still holds after these boundary paths are opened. In particular, compact written reference tables that are exact modulo two at all free nodes have this property. With a certified antichain truncation, retain all its marked terms at their actual exposed labels, impose the joint interval before summing, and keep the complete slot multiplicities at its marked stops. For a nonnegative upper tree with the all-label local-product certificate, the surviving marked placements extend to the original tree. Unmarked frontier divisibilities specific to a single unrestricted root must be checked again after opening the boundary. This implementation needs access to the exposed labels before their sum is taken. When the marked contraction has polylogarithmic dimension and quasipolynomially many pieces, the constant number of additional boundaries at logarithmic tree depth preserves its quasipolynomial cost, including the grade enumeration. Other implementations can be charged directly for the same query.

## Finding a useful width before seeing a word

The isolation step uses the classical idea of hashing an unknown solution set until a singleton survives. Here the hash acts on a constant number of tower readings and its inverse on the offset is used for coherent erasure. [Valiant and Vazirani, 1986](https://doi.org/10.1016/0304-3975(86)90135-0)

Fix a trial grade with F true words and injective keys. Draw a uniformly random odd a and independent uniform b. Write α=L/W and λ=Fα. Each key enters the window with probability α. Conditional on the inclusion of a given key, the probability that another specified key enters is at most 2α. Indeed, for a nonzero key difference of 2-adic valuation v, multiplication by a ranges uniformly over the residues of valuation v modulo W. Two hits require cyclic distance strictly less than L. For L a power of two this event has probability zero if L ≤ 2^v and at most 2L/W otherwise. Conditioning on the first hit leaves a uniform because b supplies the translation.

For a bucket with odd parity, form the bitwise XOR of all its physical words in a fixed unique encoding, using one modular count with the corresponding bit fixed to one for each output bit. Decode and verify the candidate's original word, energy, prime equality, and hash-window membership. Accept only a successful verification. This deterministic rule always returns a singleton. On crowded buckets it can reject or return one genuine word. One can use any coefficient prime instead. Require total count equal to one modulo that prime, read the individual bit sums modulo the same prime, require each to be zero or one, and verify. Only singletons enter the lower bound. At L=1, every occupied bucket is a singleton. At other widths the verified-acceptance probability h satisfies

$$
       λ(1-2λ) ≤ h ≤ λ .
$$

The lower bound counts the disjoint singleton events and is used only at small λ. In particular this analysis allows arbitrary cancellations in crowded buckets.

Fix η=1/64. Scan L=1,2,4,…,W from small to large. Estimate h to absolute error η/4 and stop at the first estimate at least η. Independent verified trials give simultaneous accuracy with O(log((1+log W)/δ)) repetitions per width for these fixed constants and failure probability δ. Empty grades never pass verification. On an occupied grade the selected width either is one, with h ≥ 3η/4, or satisfies 3η/4 ≤ λ ≤ 4η. If the first width has λ ≥ 2η it passes exactly in expectation with the stated margin. Otherwise a doubling first enters [2η,4η] and must pass on the simultaneous-accuracy event. Scanning larger widths first would allow an arbitrary cancellation to determine the calibration.

If prefix parities are already priced, an alternative decoder for an odd bucket splits the physical bit prefix into its two children and takes the odd child at each step. Both decoders return actual words on every acceptance. The one-bit method suffices without prefix counts. Searching increasing grades recovers a shortest word with bounded error at the first occupied grade. A run of zero replies gives a statistical absence test. An exact absence certificate would require an additional deterministic argument. Above the true minimum, injectivity is no longer promised.

## A normalized pure state from the same root operation

Freeze a calibrated width. Start with uniform odd a and uniform b, compute the verified bucket decoder, and herald acceptance. The success probability is at least a fixed constant on a good calibration. Decode the physical word x, uncompute the decoding workspace, and replace b reversibly by the offset j=(a key(x)+b) mod W. On accepted branches j lies in [0,L). The triple (x,a,j) identifies its original input b. For a fixed x, let ρ_x be the fraction of the common rectangle (odd a, 0 ≤ j < L) that decodes to x when b=j−a key(x). Every singleton decodes to x, so ρ_x=1 at L=1 and otherwise 1−2λ ≤ ρ_x ≤ 1. This bound covers every word at once.

Project a,j onto their known uniform state. The resulting physical amplitudes are proportional to ρ_x. This projection succeeds with probability Σρ_x²/Σρ_x ≥ min ρ_x. In particular the state is already supported entirely on physical minima, with no winning residue supplied to preparation.

For uniform amplitudes to higher accuracy, run K independent reversible tests of recovery of x on fresh, uniformly prepared rectangle registers. Compute the number J that missed x. On each computational basis assignment use an additional register to accept with diagonal amplitude

$$
            c(J)=\min\left(1,\frac{K+1}{2(K-J+1)}\right).
$$

A uniform b-bit integer, a comparator, and projection of that integer back onto its uniform state implement the amplitude rounded down to a multiple of 2 to the power −b. Uncompute the test workspaces and project the K rectangle registers onto their initial states. This multiplies the amplitude of x by the expectation of c(J), where J has the binomial law with parameters K and q_x=1−ρ_x. In particular the coins are coherently erased. Both the exact multiplier and its dyadic rounding for b≥1 are at least one half. This additional projection and flag together therefore succeed with probability at least one quarter.

To check the precision, the binomial identity for the *unclipped* multiplier is

$$
  \mathbb E\frac{K+1}{K-J+1} = \frac{1-q_x^{K+1}}{1-q_x}.
$$

It follows by multiplying each binomial coefficient by (K+1)/(K−J+1). Clipping can intervene only for J>K/2. For q_x≤q=1/8, the exponential moment bound on this event is at most (4q(1−q)) raised to K/2. Thus twice the final unnormalized amplitude on x, with its common factor suppressed, differs from one by at most the following bound.

$$
             q^{K+1}+(K+1)[4q(1-q)]^{K/2}+2^{1-b}.
$$

If all such amplitudes lie in [1−d,1], the normalized pure state has trace distance at most d/(1−d) from uniform, by dividing their standard deviation by their root mean square. Taking K and b of order 1+log(1/ε) gives the desired accuracy. All comparisons run before projection and have a fixed worst-case cost. Calibration, reversible parity queries, and unsuccessful preparations are included in the price.

## Rational metrics and large numerical energies

For a full-rank lattice given in integer basis coordinates x with positive definite rational Gram matrix, use rational triangular diagonalization and clear denominators. This gives a nonsingular integer matrix M, positive integer weights d_i, and a positive scale s such that y=Mx and s q(x)=Σ d_i y_i². Rational elimination uses ratios of minors, so the matrices and a common denominator have polynomial bit length. The physical condition is y in Λ=M Zⁿ. Write μ for the scaled integral minimum in this paragraph.

Test nonzero physical words through caps 1,2,4,…, stopping at the first occupied cap and then binary-searching for the minimum. One can truncate the increasing list at the cost of any input basis vector. Provided earlier decisions were correct, every tested cap B is strictly below 2μ, including all bisection steps. The total number of decisions is polynomial in the written bit length. Allocate the error probability across those decisions, with polynomially many calls even at polynomial-bit numerical heights. Set t=floor(B/8). There are at most seven crossings since B/(t+1)<8. Two distinct words in a light piece at the same class modulo Λ would give a physical difference of cost at most 4t≤B/2<μ. This argument includes pairs of unequal individual energies.

The class has a scalar additive reading sufficient for injectivity. Obtain the quotient rows a_j and moduli m_j from Smith form, choosing coefficients in [0,m_j). For a piece let v_j=Σ a_ji y_i. Each absolute v_j is bounded by n·max(1,max_j m_j)·floor(√B). Choose an integer base larger than twice this bound. In a trivial quotient use the zero reading. The single signed integer obtained by packing the v_j in this base is a linear function of the physical y digits. Equality of two such readings forces all v_j to agree, by successive reduction modulo the base, hence the piece difference is in Λ. Alternatively use the rows of the adjugate of M modulo |det M|, since M inverse applied to y is integral precisely when these rows vanish. Trivial quotient factors can be omitted. All tags have polynomial bit length, including when many quotient rows contribute. This construction can keep more information than a canonical quotient class.

Enumerate only the at most seven crossing positions. Include the crossing-position arm number, the signed crossing values, and the at most eight scalar piece readings in the packed key. Shift each signed range by a written constant and use fixed disjoint place values across all arms. Impose the piece energy upper bounds and the strict crossing inequalities on the symbolic digits. These windows define disjoint arms even without guessing the exact energies. At a named set of positions all key components are affine integer readings, and a single multiply-and-shift interval suffices. The bit tested by the decoder can belong to the unique signed encoding of y. Membership, nonzeroness, energy, and recovery of x from y are exact rational operations. Binary arithmetic with uniquely specified work bits also encodes these tests in polynomial written size. The price of the modular count with these energy inequalities, the original lattice membership, and the one-bit readout remains part of the hypothesis. A polynomial circuit description alone gives no bound on that price.

## Replays and remaining bound

For n=8, p=881, ω=767 the [native window replay](../code/experiments/marked_window_state.py) searched from the input at grades one through seven. The first preselected multiplier at grade seven had an odd bucket at width W/4. The decoder recovered (0,1,−1,−1,1,−1,1,1). Across the grades it made seven batched root prices and eighteen physical-prefix queries, with 11,344 sparse tuple probes. An independent search of 21,417 nodes confirmed the minimum of seven and all sixteen signed rotations. In this fixture that orbit is the whole shell. The fixed-menu witness replay uses explicit sparse joins and prefix decoding. The separate amplitude audit below tests the coherent correction.

The [amplitude audit](../code/experiments/window_amplitude_audit.py) enumerates all 32,768 seeds of a separate finite eight-key example with full parity zero. The rectangle projection had trace error 0.00779 before correction. With twelve independent tests and rounded amplitudes the error was below 6.3·10⁻⁸, and the correction succeeded with probability above 0.26. This checks the normalized amplitudes by exact rational sums before the final square root.

A [rational Gram matrix check](../code/experiments/metric_window_key.py) reconstructs integral diagonal coordinates of quotient index 625 and checks the key and doubling/bisection thresholds against independent enumeration of the original basis coordinates. Its scaling factor is 37. This checks the large-energy reduction on a small physical search space.

The injective key bound applies at every native first shell, including minima with energy proportional to n. The missing all-input step is a quasipolynomial implementation of the joint parity query, or a preserving cut when it is too expensive. Even a single light piece can have many possible residues. At these energies each occupied residue of that piece has one realization, so its parity already encodes its full support. A cheap joint calculation could avoid constructing that individual support.
