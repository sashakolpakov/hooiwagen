# Preparing original words by matching two proxy residues

Let \(d_1,\ldots,d_t\) be written changes between two choices at serial diamonds, mapped into the rational physical space of the original lattice \(L\). Suppose the full cube \(x+\sum_i e_i d_i\), \(e_i\in\{0,1\}\), lies through original squared norm \(CB\) whenever the record is occupied. Its mean squared norm about its centroid is \(\tfrac14\sum_i q(d_i)\), so at every such record
\[
                         \sum_i q(d_i)\le4CB .
\]
Only this measured inequality is used below. A genuine common lift of the cube gives it without knowing \(x\). The label of a physical sum \(Z\) will be its **actual** class \(R=Z+L\). Compute these classes by integer normal form after clearing denominators. At the native prime on integral words, evaluation at the selected root modulo \(p\) supplies the class.

## The initial distribution and a success certificate

Choose independent binary digits and set \(Z=\sum_i e_i d_i\). Draw \(Z\) first. Given its attained class \(R\), draw a second record independently from the same digit law conditioned on \(R\), with physical sum \(Z'\). The result \(Z-Z'\) belongs to \(L\) on every trial. The procedure weights the classes by their actual proposal probabilities before a successful class has been selected. Write \(P_r=\Pr[R=r]\), \(p_z=\Pr[Z=z]\), and \(V=\mathbb E\|Z-\mathbb EZ\|^2\). Its exact nonzero mass and mean energy are
\[
 \delta=1-\sum_r\frac{\sum_{z\in r}p_z^2}{P_r},\qquad
 E=\mathbb E q(Z-Z')=2\,\mathbb E\operatorname{Var}_G(Z\mid R)\le2V .
\]
The sum uses attained classes. It accounts for several different formal records mapping to the same physical word. If the original energy is integral and \(B\) is an integer, the mass through the nonzero cap is at least \(\delta-E/(B+1)\). For another energy grid substitute its first value above \(B\). Without a grid, if \(\delta>0\) and \(E\le B\delta\), a nonzero original output through \(B\) exists. At \(B=\mu(L)\) these are initial probabilities on genuine shortest words.

More generally, consider any stationary update within a residue, started at the same product distribution. Both registers retain the prescribed marginal, giving \(E\le4V\) by squared triangle inequality about the mean. If the transition operator on that distribution is positive semidefinite, the centered cross-correlation is nonnegative in each metric coordinate and \(E\le2V\) still holds. An exact conditional resampling gives the displayed equality. Such an update may be used from a single observed class if its conditional implementation is separately priced; a mixing-time assumption is unnecessary. Its physical probability of moving still counts.

## A bound at high residue exponent

Take the \(s\) lowest-energy changes and independent fair bits. Their variance is at most \(CBs/t\). For an injective physical cube with \(H\) attained classes, \(\delta=1-H/2^s\). Consequently \(H\le(1-\delta_0)2^s\), \(\delta_0>0\), and \(t\ge 2Cs/\delta_0\) force a nonzero original difference through \(B\). Group the \(2^s\) physical subset sums and check pairs, costing at most \(4^s\) physical comparisons. Literal enumeration can be useful even when the surrounding quotient has large exponent.

For instance, suppose the readings of these changes lie in an unknown translated progression \(r_*+\sum_{j=1}^r a_j h_j\), \(|a_j|\le H_0\), in the actual quotient. Then the number of attained classes is at most \((s+1)(2sH_0+1)^r\). Taking \(s=O((r+1)\log(2+rH_0))\) with a sufficient absolute constant makes this at most \(2^{s-1}\). The algorithm needs no progression generators. This gives a checked alternative even if every nonzero reading generates an additive group of prime order \(p\).

Different input-priced transformations \(T_i\) may be applied to the selected changes before the match. When \(q(T_i d_i)\le k^2 q(d_i)\), the same bound uses \(Ck^2\) and the **measured** \(\delta\) of the transformed sums. At a native split one can rotate each reading into the least member of its multiplicative root orbit in \(2n\) trials. Equal-class physical differences can vanish after such separately chosen rotations or after a noninjective fractional inverse map. Count distinctness in the final physical coordinates and test genuine lattice membership there. A coarser check identifying unequal original residues does not establish the covariance guarantee.

## Pricing the conditional source

For a uniform cube, stream the attained residue keys with counts \(k_r\), vector sums \(m_r\), and sums of squared norms \(t_r\). Appending a digit uses the ordinary translation update for all three quantities. If there are \(W\) attained keys at the end, each earlier prefix or suffix has at most \(W\) keys because choosing zero on the complementary positions embeds its support into the full support. The mean energy is
\[
                 E=\frac{2}{2^s}\sum_r
                         \left(t_r-\frac{q(m_r)}{k_r}\right).
\]
Suffix counts rank and unrank the second binary word at the sampled actual residue. Rational independent digit probabilities use weighted versions of the same tables. Their bit lengths, including sums of reciprocals of attained weights, are polynomial in \(W\), the number of digits and the written input heights. Cap a table at \(W+1\) when only a bounded search is authorized; that overflow leaves the record unresolved.

An alternative deterministic witness uses a small physical checksum in each bucket. Pairs with equal actual residue and different checksum give nonzero native differences. Counts and first and second moments at \((r,h)\) yield the exact mean distance for every pair of different checksum classes at \(r\). When this mean is at most \(B\), sequential binary conditioning returns an actual pair through \(B\). Every conditioning step uses the same remaining-digit moment tables. To measure the possible loss from checksums, clear denominators in the physical sums so coordinate differences have at most \(b\) bits. Try \(4(b+1)\) distinct small primes larger than four times the dimension and all evaluations of the physical coefficient polynomial modulo each prime. For a fixed nonzero difference at most \(b\) primes divide a chosen nonzero coefficient. At the others the root bound loses at most one quarter of the evaluations. Some checksum therefore detects a constant fraction of all physically distinct pairs under the prescribed joint law. Its actual detected mass and energy can be read from its own tables.

For a witness on a chosen group of \(s\) changes, the integer combinations \(\sum_i u_i d_i\) that belong to the original lattice also form an explicitly computable lattice of rank at most \(s\). Use an integer kernel for membership and pass to the physical image to remove zero directions. Exact SVP there finds any guaranteed nonzero difference through the cap, in \(2^{\operatorname{poly}(s)}\) times polynomial bit complexity. A prescribed affine physical target gives an integer feasibility test followed by CVP in its nonempty affine coset. This provides another witness algorithm; it does not compute the weights of the difference state.

## Erasing the pair registers

When the physical changes used in the preparation are rationally linearly independent, the signed digit differences \(c_i=e_i-e'_i\) are recoverable by linear inversion of \(Z-Z'\). The nonzero positions of \(c\) fix both input digits. At each zero position the two digits equal a spare bit \(t_i\). For independent position laws \(p_i\), conditional on \(c\), their joint mass is proportional to
\[
       \frac{\prod_{i:c_i=0}p_i(t_i)^2}
            {P_{r_0+\sum_{i:c_i=0}t_i r_i}},\qquad
                  r_0=\sum_{i:c_i=1}r_i .
\]
Indeed the original pair probability is \(p(e)p(e')/P_{R(e)}\), and all factors at positions with \(c_i\ne0\) are constant on this fiber. An attained-key DP on zero positions with terminal weights \(1/P_r\) computes every conditional prefix probability of the spare bits. Its supports, after inserting the fixed digits, fit the same \(W\) bound. For a feasible \(c\) all queried full keys have positive weight. A reversible implementation can branch harmlessly on an infeasible \(c\) off the source support.

Inverting this conditional preparation erases the spare register, leaving the actual difference with amplitude equal to the positive square root of its physical probability. Compute and erase \(c\) by the physical linear inverse. The rational branch probabilities determine the ideal state exactly and coherent rotations approximate it to any specified precision with the charged bit costs. Filtering zero costs the measured factor \(1/\sqrt\delta\) by amplitude amplification when a state supported on nonzero words is wanted.

There is also a price for dependent changes. Let the physical matrix with columns \(d_i\) have rational nullity \(k\). Choose \(k\) coordinate functionals independent on its kernel. At a specified physical difference try their \(3^k\) ternary assignments on \(c\); each lifts by rational linear algebra to at most one complete ternary pattern. For every surviving pattern its mass follows from the same zero-position table, now multiplying back the known nonzero-position factors and requiring zero total original residue. After erasing the spare bits, invert one more preparation choosing among these patterns in proportion to their physical-source masses. This erases \(c\) in \(3^k\operatorname{poly}(S_{\rm in},W)\) time and retains all genuine physical collisions. For large nullity the pair-register measurement still obeys the covariance certificate.

## Native input check

At \(n=8,p=113,\omega=35\) take the eight ordinary coefficient-unit changes and all fair binary digits. Every individual residue has additive order 113. The native LLL incumbent is five. The exact moment DP took 452 offers and its attained widths were \(1,2,4,8,16,32,64,99,112\). It gives \(\delta=9/16\) and \(E=145/48\), certifying nonzero mass at least \(17/288\) through that input cap before any shell enumeration. [Executable replay](../code/experiments/native_residue_pair_state.py)

Unranking all 608 pair indices gives physical masses \(7/16,5/12,1/12,1/16\) at energies \(0,5,6,7\). There are 32 distinct energy-five outputs. The replay checks the spare-bit probability factorization on every pair index. A separate native-ball search took 181 nodes and verified all 32 shortest words. Thus the physical state conditioned on being nonzero has shortest-word probability \(20/27\) on this input. Native LLL already attained the minimum. The measured widths and masses are fixture results, with no uniform bound on a dense native prime.
