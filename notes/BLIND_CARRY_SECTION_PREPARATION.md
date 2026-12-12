# Selecting carry residues from one root window

Suppose a measured raw binary score histogram consists of K constant-count integer progressions of a common positive step h. This includes a one-step cyclic histogram supported in an interval of width W at an auxiliary prime P>2W+1. Two consecutive occupied sites of a run differ by the same centered lift of the step. Reverse the runs if needed. When that lift exceeds W in magnitude, the runs are singletons. An empty bin fixes the zero background. [Window acquisition](NATIVE_JUMP_DIRECTION_SEARCH.md)

Flip negative increments and translate so the generating polynomial is F(X)=∏(1+X^w) for positive weights w. Free zero bits can be appended later. At a cut, q>0 divides every suffix increment. Put H(Z)=∏(1+Z^(w/q)) on the suffix, D=deg H, and C_r(Z)=Σ_{s≡r mod q} [X^s]F · Z^((s−r)/q), with r in [0,q). Then C_r=H L_r for the actual prefix carry polynomial L_r in that class.

## All residue profiles from the measured runs

Write g=gcd(h,q), v=h/g and q'=q/g. A run a+h[0,N) contributes only to r≡c=a mod g. Within that class label residues by θ=v⁻¹(r−c)/g mod q' and put t_a=v⁻¹(a−c)/g mod q'. For q'=1 both are zero. Admissible run indices start at j₀=(θ−t_a) mod q' and advance by q' while below N. As θ increases, a wrap or a change of count occurs only at t_a and t_a+(N mod q') modulo q'. Add endpoints 0 and q' in each represented class. There are O(K) intervals in total.

Within one interval, changing θ by u translates every contributing raw score by hu at unchanged multiplicity. Passing to quotient coordinates subtracts the change of r and divides by q, giving one common integer translation. Cancel H to see that the prefix carry profiles also agree up to translation. One representative per nonempty interval supplies every occupied profile shape with O(K²) binary-endpoint arithmetic operations. Its progressions in quotient coordinates have step v. Thus the [carry moment test](ROOT_CARRY_CALIBRATION.md) detects any existing narrow prefix profile without a scan of q.

## Signed combinations of wide sections

For each nonempty representative put N_i=(1−Z^v)C_r and translate its least exponent to zero. Let A be the union of their exponent supports, of size O(K²). These sparse columns share the divisor (1−Z^v)H over rational Laurent polynomials. Suppose a nonzero linear combination of at most t distinct integer translations of this whole normalized dictionary has exponent diameter ≤D+v+b. Its offsets and coefficients can all be unknown.

1. Connect two translated copies if their translated sets A intersect. Different components have disjoint supports. At least one component contributes a nonzero polynomial within the same short interval. Shift its first copy to zero.
2. Generate connected configurations of at most t copies by adjoining an existing translation plus an element of A−A. Every required component occurs regardless of its original offset heights.
3. For each configuration form its sparse coefficient matrix. For every possible first exponent e, cancel all rows outside [e,e+D+v+b] by rational linear algebra, requiring the coefficient at e to be nonzero. This finds an eligible combination if one exists. A minor bound gives polynomial bit lengths for the integer coefficients after clearing denominators.

Shift the result to start at zero. It equals N=(1−Z^v)HL with L(0)≠0 and ordinary degree ≤b, since least and greatest exponents add under products. Compute L by triangular division through degree b from the truncated suffix bit product. The common divisor has constant one, so L has integral coefficients. The divisor and degree arguments certify the entire identity. Acquisition costs (2+t|A|²)^O(t) poly(K,b,S) bit operations for written size S.

Pick a prime ℓ>max(2^m,|L(0)|,b+1), where m counts all bits. For a_j=[Z^j]1/L, a numerator term at exponent e contributes its coefficient times the sum of a_j for 0≤j≤s−e with j≡s−e modulo v to [Z^s]H. A powered companion matrix and a geometric matrix sum along this progression use polynomial bit cost in b, log ℓ and the written endpoints. For constant L only a₀ is nonzero. Lift the answer into [0,2^m]. Prime selection has expected polynomial bit cost.

If all cuts of a specified bit order pass, exact conditional probabilities and inverse rank at the requested score follow from these suffix counts. Each cut uses the original unconditioned root. Root interval sums first locate the minimum for a canonical physical-word encoding, so the operation can prepare the uniform minimum shell. Quasipolynomial K is affordable here for polylogarithmic t and quasipolynomial b. Independent offsets of different raw residue classes count toward the number of translations after normalization. Order acquisition beyond a written menu has a separate cost.

## What is guaranteed at the dyadic cuts?

For q=2^k put every weight of valuation less than k in the prefix and all others in the suffix. The unshifted L_r have gcd one over the rationals. A common nonzero complex root α forces the prefix product to vanish at every q-th root of α by its residue expansion. Each root of a prefix factor has order with 2-part between 2 and q. Its orbit under multiplication by q-th roots of unity contains an odd-order point, where none of the prefix factors can vanish. Zero cannot divide L₀ because its constant is positive. Thus Bézout combinations of the measured sections can always isolate H at these cuts, allowing Laurent translations. Coprimality gives no useful upper bound yet on the number of translations or the degree achieved by a cheap combination.

In the [exact carry replay](../code/experiments/blind_carry_sections.py), 47 measured root runs account for all 2^66 occupied residue classes. The algorithm finds two distinct section shapes. Each individual carry profile spans more than 2^75 positions. Using at most three shifts produces a multiplier of degree three and gives the correct suffix count at all 68 tested targets, including targets above 2^105. On 64 smaller random inputs, the replay compares 486 residue classes and 1,903 suffix counts with direct enumeration. These are tests of one cut at a time.

Coprimality can require exponentially many translations even for a bounded number of runs at an actual dyadic cut. Factoring a measured carry section into a few signed powers of binomials gives another exact suffix price on those examples. [Moment acquisition and translation bound](CARRY_EULER_CALIBRATION.md)
