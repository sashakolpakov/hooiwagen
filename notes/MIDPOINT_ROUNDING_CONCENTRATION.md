# Concentration limits for rounding native guide midpoints

Let \(L\subseteq\mathbb Z^n\) be an integral lattice in the coefficient squared norm \(q(x)=\|x\|_2^2\), with positive minimum \(\mu\). In the native case \(L=\ker\sigma\) for the original prime evaluation. An anchor \(u\) exposes a particular minimum \(f\) in a complete opposite-fiber query through \(E\) exactly when \(q(f-u)\le E\). The point \(u-f\) is then an integral member of the queried fiber. The work of the query is a separate cost.

## A fully input-dependent center

Let every guide \(g_i\in L\) have \(q(g_i)\le U\), and fix a minimum \(f\) distinct from all the guides. The guides, their number, and all coefficients in the real center
\[
       c=\tfrac12\sum_i\lambda_i g_i,\qquad \lambda_i\ge0,\quad\sum_i\lambda_i=1
\]
can depend arbitrarily on the input. The guides may include signed rotations. Since \(q(f-g_i)\ge\mu\), one has \(2\langle f,g_i\rangle\le q(g_i)\). It follows that
\[
     \langle f,c\rangle\le U/4,\qquad
     \|f-c\|_2\ge (1-U/(4\mu))_+\sqrt\mu .
\]
If \(c=g/2\) for just one guide, the parallelogram identity improves the squared distance bound to \(\mu-q(g)/4\).

Conditioned on \(c\), independently round each \(c_i\) to its two adjacent integers, with mean \(c_i\), and call the integer output \(X\). For any \(v\), Hoeffding's inequality bounds the probability that \(\langle v,X-c\rangle\ge a>0\) by
\[
   \exp\!\left(-\frac{2a^2}{\sum_{i:c_i\notin\mathbb Z}v_i^2}\right).
\]
When the denominator vanishes the event is impossible. Taking \(v=f-c\) gives
\[
    \Pr[q(f-X)\le E\mid c]
          \le \exp\!\left(-2(\|f-c\|_2-\sqrt E)_+^2\right).
\]
Indeed \(\langle f-c,X-c\rangle\ge \|f-c\|(\|f-c\|-\sqrt E)\) on that event. More generally any conditionally centered rounding with
\(\mathbb E\exp(t\langle v,X-c\rangle)\le\exp(t^2s^2\|v\|^2/2)\) for every \(v,t\) gives the exponent \(-(\|f-c\|-\sqrt E)_+^2/(2s^2)\).

There is also an integral improvement. Write \(o(f)\) for the number of odd coordinates of \(f\). Any integer \(u\) has
\[
    q(u)+q(f-u)=\mu/2+2q(u-f/2)\ge (\mu+o(f))/2 .
\]
If the actual opposite lies through \(E\), then
\[
 \langle f,u\rangle\ge
 K(f,E):=\max\left\{(\mu-E)/2,\ (3\mu+o(f))/4-E\right\}.
\]
The first term uses \(q(u)\ge0\) and the second uses the displayed integer inequality. Consequently the same probability is at most
\[
    \exp\!\left(-\frac{2(K(f,E)-U/4)^2}
      {\sum_{i:c_i\notin\mathbb Z} f_i^2}\right)
\]
when the gap is positive. Use probability at most one if the gap is nonpositive. This bound permits a separate inference at each individual \(c\) from its fractional coordinate support.

At \(E=\mu/2+o(\mu)\), the continuous bound is exponential in \(\mu\) for a fixed \(U/\mu<4-2\sqrt 2\). The integral bound has that property whenever \(o(f)-(U-\mu)\ge\eta\mu\) for a positive constant \(\eta\). For example, on the hard native prime interval the independently proved generic first-shell parity bound \(o(f)>n/60\) allows \(U-\mu\le n/120\) and \(E=\mu/2+o(n)\), uniformly for each target. [Parity support bound](MIDPOINT_PARITY_FIBERS.md#a-linear-parity-support-bound-on-hard-primes)

Both bounds survive a randomized choice of center or adaptation to earlier exact opposite queries, by conditioning on the transcript before each fresh rounding. They also survive accepting only a chosen event of conditional probability at least \(1/W\), with a multiplicative loss at most \(W\). A final correction \(u\) to \(X\) with \(q(u-X)\le T\) is covered by using \((\sqrt E+\sqrt T)^2\) as the opposite cap for \(X\). There is no limit on the prime information used to select the center or the queries in these statements. For a prescribed orbit, union over its at most \(2n\) points. A bound for the entire shell incurs its actual cardinality.

## Polynomial reweighting of the same cube

The center, the independent rounding law, and a polynomial reweighting can all use the full input. If the physical rounding bits are fair, take any nonzero real polynomial \(F\) of degree at most \(d\) in the sign bits and reweight probability by \(F^2/\mathbb E F^2\). For an event \(A\), the new probability is at most \(3^d\sqrt{\Pr[A]}\). Indeed \(\|F\|_4^2\le 3^d\|F\|_2^2\), followed by Cauchy–Schwarz. To verify this norm inequality, split \(F=A_0+b A_1\) in its last fair sign \(b\), and write \(a_i=\mathbb E A_i^2\). The fourth moment is \(\mathbb E(A_0^4+6A_0^2A_1^2+A_1^4)\). Induction using degrees \(d,d-1\) bounds it by \(3^{2d}(a_0^2+2a_0a_1+a_1^2/9)\le 3^{2d}(\mathbb E F^2)^2\). A sum-of-squares weight is a mixture of the separately normalized squared weights and obeys the same bound.

There is a biased version with no lower bound on individual digit probabilities. For \(m\) fractional positions let \(P\) be the product rounding law and \(\psi_i=(X_i-c_i)/\sqrt{\operatorname{Var}_P X_i}\). Expand \(F=\sum_{|S|\le d}a_S\prod_{i\in S}\psi_i\) in the orthonormal multilinear basis. Pointwise Cauchy–Schwarz gives
\[
 \frac{F^2}{\mathbb E_P F^2}\le
   \sum_{|S|\le d}\prod_{i\in S}\psi_i^2 .
\]
Each term on the right is a normalized product law relative to \(P\). It changes the mean at at most \(d\) coordinates, by at most one each, and leaves the same adjacent integer choices. The new center for that term has distance at most \(\sqrt d\) from \(c\). Consequently the hit bound for the reweighted law is at most
\[
 \left(\sum_{j=0}^{\min(m,d)}\binom mj\right)
   \exp\!\left(-2(\|f-c\|-\sqrt E-\sqrt d)_+^2\right).
\]
One can instead use the integral projection gap \(K(f,E)-U/4-\sqrt{\mu d}\) in the biased bound, with denominator at most \(\mu\) when that gap is positive.

Both forms rule out even p-dependent positive semidefinite amplitude fitting in degree \(d=o(n)\) under the respective linear-gap hypotheses at a linear native minimum. This degree is in physical rounding bits. The result applies to affine or quadratic functions of unwrapped additive readings, for example. A nonlinear modular residue feature can have high degree after substitution in the bits, and the bound does not constrain such a feature merely because its outer expression has low degree.

## A correlated family at the same center

For a written rational center \(c\), let \(b=\lfloor c\rfloor\). For the fractional sites choose a written order \(i_1,\ldots,i_m\) and take the \(m+1\) anchors
\[
      u_j=b+\sum_{a\le j}e_{i_a}.
\]
No rounding probability needs to be estimated. The original keys update by adding \(\sigma(e_{i_{j+1}})\), so these are consecutive calls along a written additive path. Keep any original left cap as an independent check. The coverage test can be expressed by the target's rounding disagreements. If \(u^*\) is the coordinatewise closest allowed rounding to the integer \(f\), then
\[
 q(f-u_j)=q(f-u^*)+
     \sum_{i:(u_j)_i\ne u_i^*} 2|f_i-b_i-1/2|.
\]
This follows by comparing the two adjacent integer costs. Thus one prefix with sufficiently low weighted comparison error suffices, even if independent rounding almost never chooses that pattern. Multiple orderings and multiple physical charts can be tried explicitly. For \(c=g/2\), the fair distribution on the two endpoint anchors is an unbiased common-threshold rounding, with dependence across all odd sites.

For a signed cyclic native lattice, its full orbit of endpoint tests has a simple description. Rotate the guide, take floor or ceiling, then rotate back. Relative to the original coordinates, a sign change on wrap interchanges floor and ceiling. Therefore the tests are exactly rounding up on one prefix and down on its complement, or the reverse, observed up to global rotations. A deterministic sweep uses at most \(4n\) endpoint addresses per written guide and does not need the optimal orientation. The complete named fiber at \(r\) also gives every fiber at \(\omega^j r\) via the signed rotations of its physical lifts. Canonicalize each key in its orbit before paying any query and undo the rotation on readout.

## Native replay

In degree sixteen with \(p=4166689\) and \(\omega=3129791\), exact input LLL supplies an incumbent of squared length \(15\). Test only strict improvements through \(14\), left and opposite cap \(7\), and the signed rotations of LLL guides through squared length \(16\). Price both endpoint keys at every guide using exact split enumeration. Independently enumerate the whole native ball through \(14\) to certify the optimum and audit the independent rounding alternatives. This finite run charges the complete named queries and uses no certified optimum to select their arguments. [Replay](../code/experiments/midpoint_rounding_concentration.py)

The run tests 312 endpoint addresses after the left cap, covering 160 distinct original keys in 38 signed-rotation orbits, and finds four physical minima. Exactly 32 of the 160 guide orientations have any independently rounded anchor with two affordable halves. Each of those orientations has a single successful pattern out of 128. A uniform guide orientation and a fair endpoint therefore succeed with probability \(1/80\), versus \(1/640\) for the independent rounding with the same guide distribution and the same actual companion test.

On the degree-sixteen control with \(p=47809,\ \omega=3069\), the exact input LLL basis at \(\delta=.75\) has incumbent \(9\). The same input rule gives 416 guide orientations and 496 affordable endpoint addresses. All 72 distinct named fibers up to signed rotation miss through companion cap \(4\). The full independent-rounding support over those same guides contains anchors for all 32 independently verified minima at \(8\). Thus reaching the rounded cube does not imply reaching the signed-rotation endpoint family. Coverage by a more general correlated ordering on every dense native input remains open.

## Signed readings on the entire rounding cube

For a fixed guide, index its rounding cube by its \(m\) fractional bits \(b\). At one trial grade let \(c_b\) count actual native differences from that anchor with both half energies capped. The unmarked bucket and the \(m\) one-bit signed buckets are
\[
 N=\sum_b c_b,\qquad W_i=\sum_b(-1)^{b_i}c_b .
\]
For \(N>0\), the equality \(|W_i|=N\) certifies that bit on the whole occupied support. If it holds for every bit, their signs recover the unique occupied anchor, even when its opposite fiber contains multiple words. One complete opposite call at that anchor then suffices for a physical output. These tests use signed integer counts and the original prime, so cancellation has an exact interpretation.

A paired digit transfer computes these readings in one merge without a separate query at every anchor. A local edge chooses an anchor digit and an opposite digit. Store their two partial energies, the actual difference energy, and the original residue of the difference on each half of the spatial coordinates. The payload consists of the unmarked count and each one-bit marked count. Merge the two spatial halves at opposite native residues and the requested total grades. For each mark the two pieces contribute the marked count on its side times the unmarked count on the other. This is an exact price of all the readings if the two counter tables and the compatible merge are affordable. The native residue register can still have exponential occupied width.

An input-only replay schedules five guide orbit representatives on the same \(p=4166689\) input, using trial grade 14 from the incumbent 15. The first three guides have zero occupied buckets. The fourth has exactly one pair. Eight signed readings identify its seven fractional bits, and one named opposite query gives a verified energy-14 difference with both halves through seven. The winning transfer has 121,324 and 82,955 terminal states. Every earlier transfer is also charged. The transfer size, rather than the number of signed readings, is the cost still to bound on general dense inputs. [Exact signed-readout replay](../code/experiments/native_rounding_bucket_readout.py)

Prepare a smaller source by identifying all rounding choices with the same difference, or defer terminal digits until their exact matches are known. [Projected preparation](PROJECTED_MIDPOINT_PREPARATION.md) · [Deferred join](PAIRED_RESIDUE_INTERVAL_FILTERS.md) · [Explicit-width obstruction](ROUNDING_BUCKET_WIDTH.md)
