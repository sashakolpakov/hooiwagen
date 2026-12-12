# Conditioning a binary sum at its original prime

Let independent bits have an affine reading in the prime field of odd order p. The score histogram counts actual assignments over the integers. Discard zero increments from the following analysis and restore those bits as independent uniform bits. Write m for the number of remaining bits. A complete signed doubling cycle in the input gives a direct preparation for any requested residue. There is also a guarantee from the existence of an r-step mixed difference of the unmarked histogram with at most K nonzero bins. All steps must be nonzero modulo p. The algorithm uses the original input weights and p.

For polylogarithmic K and r, each target fiber can be prepared uniformly in quasipolynomial bit cost, or reported empty. At a complete cycle the preparation is heralded with success at least one half on every nonempty fiber. It remains efficient for arbitrarily large K. A uniform superposition of integer ranks, and rotations used to synthesize it, are understood to the requested precision. The counting and rank maps below are exact integer operations.

## A complete cycle covers a residue with one possible exception

Group the input weights by their classes in G = (integers modulo p)×/{±1}. Doubling permutes G. Inspect the successor and predecessor of each occupied class using modular arithmetic. An incomplete orbit is a union of paths. A completely occupied orbit can be located after at most m successive visits. This needs neither a discrete logarithm nor enumeration of unoccupied classes.

Take one input bit from each of the L classes of a complete orbit. Flip individual bits and adjust the known affine offset so that their contribution is a z, where a is a unit and z ranges exactly once from 0 through 2^L−1. Since 2^L equals 1 or −1 modulo p, 2^L≥p−1. All remaining bits are called exterior bits.

Given the exterior bits, compute j in [0,p−1] by dividing the requested residual by a modulo p. The legal z are j+pu in the register range. If 2^L≥p, put q=floor(2^L/p). Prepare uniform exterior bits and a uniform u in [0,q]. Set a visible success flag exactly when j+pu<2^L. Each exterior assignment has q or q+1 successes. Every successful full assignment comes from exactly one pair. The success probability is at least q/(q+1). On the successful branch, the physical bits recover the exterior and z, and z recovers u and j. This erases the work registers while preserving the uniform conditional amplitudes. Repeating after a measured failure costs at most two trials in expectation; a declared repetition cap gives the usual bounded failure probability.

If 2^L=p−1 there is exactly one missing j, namely p−1. Use u=0. If any exterior increment is nonzero, pair exterior assignments by flipping that one bit. Their two required residues differ, hence at least one succeeds. If the exterior is empty or has only zero increments, its residual is known in advance. Test it once, declare emptiness when it is missing, and otherwise prepare its unique cycle register along with all independent exterior bits. If the whole input has zero increments, the offset alone decides feasibility. These checks cover all empty-fiber cases without a rare postselection or an unflagged default vector.

This operation preserves the entropy among all accepted assignments: for M accepted assignments the output measurement has entropy log₂M. In particular it does not merely return the first representative of each attainable residue.

## Few mixed differences force few chains at a fixed prime

In the absence of a complete cycle, let b_a count bits in signed class a. The minimal number of modular doubling chains is

    C = Σ_a (b_a − b_(a/2))_+.

Match as many occurrences as possible between successive classes on each path. The unmatched starts give this formula, and orienting the bits along each chain produces one interval register. If e_a counts the r difference steps in the same signed classes, put c_a=e_a+b_(a/2)−b_a. Its support size s is at most 2m+r, and C≤r+Σ c_a² by integrality. The following estimates bound that sum at the original prime. They do not require the physical weights to have a short integer lift.

Use normalized mean square on the nonzero p-grid. Put ζ=exp(2πi/p), and let N be the signed cyclic difference numerator. Its value at every nontrivial character is nonzero. The identity |1+z|=|1−z²|/|1−z| on these characters gives

    L(k) = log|N(ζ^k)| = Σ_(a∈G) c_a g(ak),       g(k)=log|1−ζ^k|.

The offset and the choice of signs only contribute unit-modulus factors. The grid mean of L equals r log(p)/(p−1), since the product of 1−ζ^k over the nonzero residues is p.

**Grid upper bound.** Write M=2+(m+r)(1+log p) and Q=ceil(128M²). If p>Q^K, apply simultaneous approximation to the K numerator frequencies after subtracting the first frequency. Among 0,…,Q^(K−1) multiples two fall in the same one of Q^(K−1) coordinate boxes, giving a nonzero dilation modulo p. After dilation and a monomial shift all frequencies fit in an interval of length d≤2p/Q. This dilation only proves an estimate. It need not be found, and it does not change the multiset of absolute values on the nonzero grid.

For the resulting trigonometric polynomial let S be its continuous supremum. The measurable Turán–Nazarov inequality on the unit circle gives continuous probability at most A exp(−u/(K−1)) for log(S/|N|)≥u, with absolute A. A constant polynomial is immediate. The sublevel set has at most 2d+1 arcs or isolated components by the trigonometric degree of |N|²−S²exp(−2u). Its nonzero-grid proportion is at most an absolute constant times the continuous bound plus O((d+1)/p). Also S≤2^(m+r) and all the original individual factors 1±ζ^(ak) have magnitude at least 1/p. Thus log(S/|N|)=O(M) on that grid. Integrating the upper tail against 2u gives a second moment O(K²+1). Subtract the grid mean to bound the variance of L by the same quantity. When p also exceeds a fixed polynomial in M, its squared mean is O(1). [Measurable Turán–Nazarov inequality, Theorem 2.1](https://arxiv.org/pdf/1206.1657)

**Recovering the integer coefficients from this bound.** The grid function g is approximated by

    g_T(k) = −Σ_(1≤j≤T) cos(2πjk/p)/j.

For 1≤T≤p/4 its nonzero-grid L² error is at most A₁(1+log p)/√T. Indeed, at distance x=||k/p||≤1/T use |g|+Σ1/j≤2+2log p. Else the Fourier expansion of log|1−exp(2πix)| and summation by parts bound the tail by O(1/(Tx)). The sum of the squared bounds over the two ranges, divided by p−1, proves the estimate.

Apply the operator D_U H(k)=Σ_(v≤U) μ(v) H(vk)/v, where μ is the Möbius function. Its operator norm on the nonzero grid is at most H_U=Σ_(v≤U)1/v. For T≥U, frequencies from 2 through U in D_U g_T cancel exactly. The coefficient at 1 is −1 and the remaining coefficients at j≤UT have absolute value ≤τ(j)/j, with τ the divisor count. If UT<p/2 the corresponding cosines are orthogonal on the full grid. Restriction to its nonzero points changes the upper bound for the norm by at most sqrt(p/(p−1)). The elementary bound τ(j)≤A₂ j^(1/4) implies that the L² norm of this remainder is O(U^(−1/4)). To see the divisor bound, use a+1≤l^(a/4) for primes l≥16 and take the product of the finite constants sup_a (a+1)/l^(a/4) at the smaller primes.

Take U of order (s+1)² and T of order max(U,(s+1)(1+log p)² H_U²), with sufficiently large absolute constants. Then D_U g differs from the negative frequency-one cosine by at most 1/(8√s) in grid norm. There is nothing to prove at s=0. Apply this to the s terms of L. All dilations commute, so replacing each atom by its cosine costs at most ||c||₁/(8√s)≤||c||₂/8. On the nonzero grid the squared norm of their cosine sum is

    (p||c||₂²/2 − (Σc_a)²)/(p−1),

where the signed classes give distinct cosines. For p≥4s this is at least ||c||₂²/4. Consequently ||c||₂≤4 H_U ||L||₂. Together the estimates give

    C ≤ r + O((K+1)² log²(2+m+r)).

Here p>Q^K, UT<p/2, p≥4s, and p sufficiently large compared with M were used. If any of these tests fails, p itself is at most (2+m+r+log p)^{O(K+1)}. Direct residue dynamic programming at the selected prime then has that same bound, including all suffix counts for uniform rank/unrank. Thus the small-prime alternative covers the full range of p.

To run the test, first look for a complete cycle. Otherwise form the chain registers directly by matching occupied classes. A fiber is a box of C interval registers with one affine congruence. Include one wrap variable and use bounded-dimensional lattice counts, also with a register prefix fixed, for exact uniform rank/unrank. The bound on the dimension gives quasipolynomial cost when K and r are polylogarithmic. The table algorithm can be chosen directly when p is small or run in parallel with the chain computation. No window directions or successful target witnesses are used by the state preparation. For larger K the measured input chain count or a complete cycle can still pay, independently of the analytic upper bound. [Explicit dimension cost for chain registers](DOUBLING_CHAIN_WINDOW_BOUND.md)

## Physical meaning and native replay

This is a statement about one additive Boolean score modulo the specified prime. A separate physical-shell or circuit construction is needed when energy and additional equalities are to be imposed. For fixed positive magnitudes d_i, choosing signs has increments 2d_iω^i after adding the known offset. Their energy is fixed. If the reservoir returns two native sign patterns f,f′ on those same magnitudes that differ on some but not all nonzero sites, (f−f′)/2 is a nonzero native word with strictly smaller squared norm. A rich reservoir can therefore exclude a proposed first-shell magnitude profile as well as prepare that profile's conditional state.

For n=64, p=65537, ω=13987, the 64 unit-magnitude sign slots form four complete signed doubling cycles of length 16. Each cycle takes every nonzero residue exactly once: it misses one residue and its distribution is symmetric under negation. One cycle alone suffices for the preparation while 48 exterior signs stay free. A full p-bin convolution used for independent verification counts 281,470,681,808,896 native sign words of energy 64. The success probability of the prescribed preparation is 281,470,681,808,896 / 281,474,976,710,656. The small-cycle checks compare 215 fibers with exhaustive enumeration, including 1,054 successful word inversions and 170 flagged failed reads with empty, zero-only, and nonconstant exterior slots. The native replay also checks a deliberately missing residue, fills it after one exterior sign flip, and extracts an original native subword of energy 31 from two different prepared words. This example refers to the fixed all-ones magnitude profile. It makes no minimum-shell claim. [Executable native cycle replay](../code/experiments/native_cycle_reservoir.py)

For bare unit-magnitude native weights, a complete signed doubling cycle requires 2 to belong to the group generated by ω. In particular p divides 2^(2n)−1. For fixed n, the number of distinct such primes with log₂p≥cn is at most 2/c, by taking their product. The cycle fixture is therefore arithmetically special among the exponentially large native primes. Input-dependent magnitudes and general Boolean weights give different lists of signed classes.
