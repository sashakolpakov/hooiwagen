# Centered native fiber pricing

Let \(q(y)=\langle y,y\rangle\) be the coefficient energy, let \(\sigma:\mathbb Z^n\to\mathbb F_p\) be native evaluation, and let \(P=\ker\sigma\). Suppose \(\mu_0\) is a certified lower bound on the positive minimum of \(q\) on \(P\). For a named key \(g\) and cap \(E\), assume that distinct integral words \(a_1,\dots,a_s\) with \(\sigma(a_i)=g\) are available. They can have energies above \(E\). The results below price or exclude all *additional* lifts. Check the known words separately at the cap.

## Combine anchor exclusions before pricing

For any additional lift \(y\) through \(E\), each \(y-a_i\) is a nonzero native word. Hence
\[
  2\langle a_i,y\rangle\le E+q(a_i)-\mu_0.
\]
For any nonnegative rational multipliers \(\alpha_i\), define
\[
 A=\sum_i\alpha_i a_i,\qquad
 c=-A,\qquad
 R=E+\sum_i\alpha_i(E+q(a_i)-\mu_0)+q(A).
\]
Adding the inequalities to \(q(y)\le E\) gives \(q(y-c)\le R\). A negative \(R\) certifies the known list is complete. Any exact enumeration of this shifted ball can be filtered by the original cap, key, and extra word restrictions.

One anchor with \(\alpha=1\) gives the integer translate \(z=y+a_1\), with key \(2g\) and cap \(2E+2q(a_1)-\mu_0\). In particular, if \(E,q(a_1)\le\mu_0/4+u\), the new cap is at most \(4u\). A nonnegative integral coefficient cap \(C\) is enumerable by at most \((2n+1)^{C+1}\) signed unit-step sequences, since \(\|z\|_1\le q(z)\). Thus a known lift within the near-quarter regime with \(u=\operatorname{polylog}(n)\) gives an exact quasipolynomial named-fiber pricer.

A shifted ball can also be priced by Theorem B(a) when \(9R\le p^{2/n}\) for a rank-one native ideal in the standard coefficient metric. Decode \(c-a_1\) in \(P\) through radius \(\sqrt R\). The normalized determinant threshold is \(p^{1/n}\) by semistability of the rank-one native module. At this radius there is at most one lift in the ball. Use the theorem within its complete decoding radius and check all returned words against the original constraints. As usual for a bounded-error decoder, amplify to the error bound required by the total number of calls. [Theorem B(a) setup](SPLIT_PRIME_DESCENT.md)

## Integer vacancy and small slack

Let \(r_i\) be a nearest integer to \(c_i\), \(e_i=r_i-c_i\), \(m=\sum_i e_i^2\), and \(\Delta=R-m\). Negative \(\Delta\) certifies exact completeness even when \(R\) is nonnegative. Choose a rational \(0<\eta\le1\) and let \(k\) be the number of coordinates with \(1-2|e_i|<\eta\). For \(t_i=y_i-r_i\) the incremental cost is \(t_i^2+2e_it_i\). If \(|t_i|\ge2\), this is at least \(|t_i|\). For \(|t_i|=1\) it is at least \(\eta\) except possibly for the single step toward the alternative near-nearest integer in one of the \(k\) coordinates. Include both baseline choices at those coordinates. Every lift is now one of the \(2^k\) baselines followed by a correction of \(\ell_1\) norm at most \(\lfloor\Delta/\eta\rfloor\). Enumerating
\[
 2^k(2n+1)^{1+\lfloor\Delta/\eta\rfloor}
\]
candidates prices the fiber exactly. The bound depends on the slack above the nearest integral baseline, which can be much smaller than \(R\).

The best vacancy over an explicit rational box in multiplier space can be learned by linear programming with a separation oracle. In fact,
\[
 m-R=\min_{z\in\mathbb Z^n}
 \left(q(z)+2\langle z,A\rangle-
 E-\sum_i\alpha_i(E+q(a_i)-\mu_0)\right).
\]
The right-hand side is a concave piecewise-linear function of \(\alpha\). A separating affine piece comes from rounding \(-A\) coordinatewise. On a bounded multiplier box the minimizing \(z\) have a uniform polynomial bit-length bound, so rational optimization and verification use polynomial bit work. The same separation applies with any fixed relaxation of the feasible integer words for which nearest-point pricing is affordable.

### Keep one whole conductor lane unenumerated

Fix a dyadic divisor \(d\mid n\), a class \(j\bmod d\), and its lane \(W\) of size \(m=n/d\). Apply the small-slack enumeration only outside \(W\). The incremental costs on \(W\) are nonnegative, so all the true exterior corrections are covered by the same budget \(\lfloor\Delta/\eta\rfloor\). The factor \(2^k\) now counts only weak coordinates outside \(W\).

For each enumerated exterior word, subtract its centered squared cost from \(R\) to get \(R_W\). Subtract its actual syndrome from \(g\) and divide the result by \(\omega^j\). The remaining word, read at \(\omega^d\), lies in one named coset of the degree-\(m\) rank-one native ideal. Use Theorem B(a) on the center \(c_W\) translated by any integral point of this coset. The sufficient threshold is \(9R_W\le p^{2/m}\). Any negative \(R_W\) excludes the exterior word. Every returned full word is verified against the original constraints. A uniform sufficient test replaces \(R_W\) by \(R-\sum_{i\notin W}e_i^2\). The number of weak sites inside \(W\) does not occur in the search count. All dyadic lanes together form a menu of fewer than \(2n\) choices. [Degree-\(m\) native decoder setup](SPLIT_PRIME_DESCENT.md)

### Refine vacancy using raw carries

Use centered integer lifts \(w_i\equiv\omega^i\bmod p\) and write the original check as \(w\cdot y=g+hp\), where \(0\le g<p\). Through \(E\), the inequality \(|w\cdot y|\le\max_i|w_i|\min(E,\sqrt{nE})\) leaves at most \(2+\min(E,\sqrt{nE})\) candidate integers \(h\). For each \(h\) and small integer \(M>1\), relax the raw equality to \(w\cdot y=g+hp\bmod M\). Retain the coordinate bounds \(|y_i|\le\lfloor\sqrt E\rfloor\) and any supplied coordinate pins. A min-plus dynamic program with \(M\) states per layer gives the exact least shifted squared distance in this relaxation. Per coordinate and residue class, use the nearest allowed integer in that arithmetic progression. The result can be used in the vacancy linear program, even with different multipliers and moduli for different wraps.

At a fixed shifted cap, suffix min-plus costs also give a capped enumeration. Scan the allowed coordinate values in a prefix tree and retain a prefix only if its conditional relaxed distance is at most \(R\). Every retained prefix extends to a relaxed leaf. For alphabet size \(D=2\lfloor\sqrt E\rfloor+1\), listing up to \(J+1\) relaxed leaves or exhausting the tree uses \(O(nD(J+1))\) probes after the suffix costs are built. Verify the raw equality and original energy on each leaf. Overflow leaves the wrap unresolved. The polynomial-sized alphabet and wrap count here concern the native coefficient cap.

## Replays

- Degree \(4\), \(p=65537\), \(\omega=16\), cap \(65\), key \(8\). The certified native minimum is \(257\), since \(P=(16-X)R\) and \(q((16-X)z)=225q(z)+16q((1-X)z)\). For the known word \(8e_0\), the shifted cap is \(1\). The translated key \(16\) gives just \(e_1\) among zero and the eight signed units. The original fiber has precisely the two words \(8e_0\) and \(-8e_0+e_1\).
- Degree \(4\), \(p=673\), \(\omega=64\), cap \(13\). The known same-key words \((-1,-1,1,2)\) and \((2,2,-2,0)\) have squared lengths \(7\) and \(12\). Using the certified minimum \(31\), multipliers \((3/2,1)\) give \(R=1/4\) and nearest integral squared distance \(3/4\). Thus the two known words exhaust the fiber. The unconstrained continuous best \(R\) over nonnegative multipliers is \(0\), attained at \((7/4,9/8)\).
- On the same prime, cap \(6\) and the known word \((-2,-1,-1,0)\) give key \(549\). Use \(\alpha=1/4\), so \(R=13/8\) and the nearest ordinary squared distance is \(3/8\). One 29-state transfer across each of the four possible raw wraps bounds the relaxed squared distance below by \(27/8\), certifying the singleton.

- Degree \(8\), \(p=65537\), \(\omega=4\), cap \(8\), anchor \((2,0,1,0,1,0,1,0)\). The certified native minimum is \(17\). With multiplier \(1/2\), the shifted cap is \(35/4\). All three half ties lie in the even lane. The sufficient decoding threshold fails in degree eight and holds in degree four even at the maximum lane radius. The finite replay exhausts the degree-four lane in place of executing Theorem B(a). The complete named list consists of the anchor and \((-2,1,1,0,1,0,1,0)\).

The replay compares these certificates with exhaustive enumeration of the corresponding native fibers. This prices a named chart when the supplied anchors and lower bound produce a small residual region. Acquisition of such a chart on an arbitrary dense native input remains open. [Replay](../code/experiments/centered_native_fiber_pricing.py)
