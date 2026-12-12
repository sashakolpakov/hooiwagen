# Pricing low-mass residual profiles before sampling the graph state

The known rounding error in the systematic graph reduction lets one test whole sets of low-mass profiles with a single bounded-distance decoding call. For an input-chosen integer \(g\), either a tested set contains a shortest word or the remaining profiles give an input-computed lower bound on its ground orbit's mass. The profile alphabet and the decoding radius below are independent of the numerical coefficient height.

## A state on the free coordinates

Use the full coefficient instance \(L\subset R^r,\ R=\mathbb Z[X]/(X^n+1)\), Euclidean dimension \(d=rn\), and the graph reduction \(H=QU+aI+E\). Here \(x\in L\) iff \(Ux\in R^r\), \(\|E\|_{\rm op}\le C\), \(Q\) is dyadic, and all matrices commute with the signed rotation \(J\). Choose the graph parameters once using an input incumbent \(B_0\). Write \(\mu=\min_{x\in L\setminus0}\|x\|^2\). It suffices to return an original minimum, even if different original minima have slightly different lifted energies. [Systematic graph reduction](DYADIC_GRAPH_LIFT.md)

Try \(B=1,2,4,\ldots,2^{\lceil\log_2 B_0\rceil}\). At least one trial satisfies \(\mu\le B\le2\mu\). Choose an integer \(s\ge\max(256d,2C+2)\) and put
\[
              M=sI+E,\qquad A=H-(a-s)I=QU+M .
\]
Then \(s/2\le\sigma_{\min}(M)\le\|M\|_{\rm op}\le3s/2\). For every \(x\in L\), \(Mx\) is integral and \(Ax\equiv Mx\pmod Q\). The shift by \(sI\) gives this conditioning even when \(E\) is singular.

Take the nonzero free box \(\mathcal X_B=\{x\ne0:\|x\|_\infty\le\lfloor\sqrt B\rfloor\}\). Other priced domains containing the true minima work as well. Let \(F(y)=\sum_j\lambda_j\exp(2\pi i\langle k_j,y\rangle/Q)\) be a written character sum, and \(\mathcal T\) a finite weighted list or product box of integer residual trials with nonnegative weights \(\nu_t\) and priced character sums. Write
\[
 V(z)=\sum_{t\in\mathcal T}\nu_t|F(t-z)|^2,\quad W(x)=V(Ax),\quad
 Z=\sum_{x\in\mathcal X_B}W(x).
\]
Thus the trial graph error is \((a-s)x+t\). The state has amplitudes \(\sqrt{W(x)/Z}\) on \((x,\operatorname{center}_Q(Hx))\). Every measured free part can be checked directly in the original \(L\) and evaluated in the original norm.

The pairwise character expansion of \(V\) gives its coefficients by the trial sums at \(k_j-k_l\). Each prefix mass on \(\mathcal X_B\) then factors into one-dimensional geometric sums on integer digit intervals, with the zero term subtracted on prefixes that contain it. These sums give \(Z\) and coherent preparation to requested precision in polynomial bit cost for a polynomial-size dictionary and priced trial weights. An exact zero normalizer can be avoided by adding a small rational constant to the nonnegative weight \(V\). Alternatively use an input-certified positive lower bound on \(Z\) when computing the prefix amplitudes. Upper bounds on \(Z\) suffice for the ground certificate. [Prefix precision and centered completion](JOINT_ORTHANT_PREPARATION.md)

## Computing a local lower bound for one whole orbit

Require that all \(k_j\), after removing a common character from \(F\), use at most \(w\) consecutive circular slots across the \(r\) coefficients at each slot. Then \(V\) reads only those slots. A sum of nonnegative potentials can be used as long as the total orbit score is a sum of such local terms with a common bounded width.

Put \(\Delta=\lfloor s\sqrt B/(100d)\rfloor\ge2\). For the proof, round every coordinate of \(Mx/\Delta\) to its nearest integer, with an odd tie rule, obtaining bins \(b\). A rotation maps bins by \(J\). If \(\|x\|^2\le B\), every bin has absolute value at most \(1+\lceil3s\sqrt B/(2\Delta)\rceil=O(d)\). Thus \(b\) is a cyclic sequence of \(n\) symbols from a written alphabet of size \(O(d)^r\), independent of \(B\)'s bit height.

For each \(w\)-symbol block \(c\), compute a nonnegative rational \(\ell(c)\) below every \(V(z)\) with \(|z_j-\Delta c_j|\le\Delta/2\) on the read coordinates. Certified interval bounds suffice, and the value zero is always valid. For example, with total trial weight \(N\), the square root of \(V\) changes by at most
\[
 \sqrt N\sum_j |\lambda_j|\min(2,\pi\Delta\|k_j\|_1/Q)
\]
from its value at the bin center, by the triangle inequality on the vector of trial amplitudes. Use the positive part of the difference from a certified center lower bound and square it. Narrower exact bounds for particular trigonometric polynomials are possible. Frequencies \(k_j\) are integer lifts; a common character may first be removed since its modulus is one on every trial.

With \((\cdot)_{\rm win}\) denoting the \(w\) read slots, define
\[
              D(b)=\sum_{j=0}^{2n-1}\ell((J^jb)_{\rm win}).
\]
For every true minimum on the fitting trial,
\[
              \sum_{j=0}^{2n-1} W(J^jx)\ \ge\ D(b).
\]
This follows from \(AJ^jx\equiv J^jMx\pmod Q\). The \(2n\) free parts are distinct since nonzero scalar powers short of the full period cannot fix a nonzero element of this torsion-free module.

## Each decoding call prices a ball of full profiles

A bin profile \(b\) within squared Euclidean distance \(d\) of an integer center \(\beta\) satisfies
\[
 \left\|x-M^{-1}\Delta\beta\right\|
 \le {2\over s}\left(\tfrac12\Delta\sqrt d+\Delta\sqrt d\right)
 \le {3\over100}\sqrt{B/d}.
\]
Every rank-\(j\) sublattice of \(L\) has normalized determinant at least \(\sqrt{\mu/j}\), by Minkowski's first theorem and the cube in the Euclidean unit ball. Thus \({\rm nd}_{\min}(L)\ge\sqrt{\mu/d}\). On the fitting trial this entire ball of bins lies within the guaranteed list radius \({\rm nd}_{\min}(L)/3\) at the target \(M^{-1}\Delta\beta\). This target is rational with polynomial bit length. Apply the released fixed-ring-rank decoder for the original lattice, check returned words in \(L\), and retain their original energies. A true minimum in any of these bins is on a correct decoding list. Amplify the calls over the total written budget. [Released Theorem B(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414)

Select the next center by minimizing \(D(b)\) over all alphabet profiles outside the squared-radius-\(d\) balls tested so far. This optimization needs no test for whether an integral word occupies a bin. Read the profile in cyclic order, guessing its initial \(w-1\) symbols and closing it with the required signed wrap. The next \(n\) slots in the signed period are the negatives of the first \(n\); include their local terms when charging each window. For every previous center \(\beta\), store a counter capped at \(d+1\) for \(\sum_j\|b_j-\beta_j\|^2\). Keep the cheapest prefix and a predecessor at each transfer state. Require each counter to end at \(d+1\). This gives an actual minimizing profile or proves that there are none. With \(h\) earlier centers the cost is
\[
              (d+2)^h\,O(d)^{O(rw)}\operatorname{poly}(S),
\]
including failed states, where \(S\) charges the input, feature arithmetic and score bit lengths. One can round all local lower bounds down to a common binary grid of chosen precision. If \(w>n\), the whole alphabet enumeration is already within the stated width cost.

After \(g\) centers let \(\tau\) be the minimum outside their balls. If the outside is empty, the fitting trial's lists contain a minimum. Otherwise one of two conclusions holds on that trial: the lists contain a minimum, or the prepared state gives an original minimum with probability at least \(\tau/Z\). Indeed, any minimum omitted by all correct lists has an outside bin profile, and its entire orbit contributes at least that computed score. Checking measured \(x\in L\) and retaining the least verified energy across all trials gives a bounded-error algorithm when the alternative overlap is at least a specified \(\rho>0\). Ordinary \(O(\rho^{-1}\log(1/\epsilon))\) repetitions suffice, with preparation precision and list failure below the allocated error budget. Earlier and later height trials are charged and their candidates are physically verified. The returned value is exact on the success event.

In particular, suppose the profiles with \(D(b)<\tau_0\) fit in \(g\) Euclidean balls of radius \(\sqrt d/2\). The centers need not be supplied. All selected centers are at pairwise distances greater than \(\sqrt d\), so at most \(g\) can have score below \(\tau_0\). The number of low profiles in a selected ball need not be small. For fixed \(r\), polylogarithmic \(w,g\), quasipolynomial \(\rho^{-1}\), and affordable input features and local bounds, this is a quasipolynomial sufficient condition. Neither the covering number nor the remaining normalized score is bounded uniformly here.

## A Gaussian input with an occupied cut

The replay uses two Gaussian index-\(p\) lattices, a single-coordinate two-character filter, a singleton trial error and four greedily selected balls. It computes each cheapest outside profile by direct finite search in two dimensions, the special case of the transfer above. Its binary Gauss decoder also solves these two-dimensional SVPs on its own; the replay tests the new profile cut and the orbit certificate. The first prime was chosen from \(a^2+(a+1)^2\) to put a shortest direction near a diagonal. The second is the first prime congruent to one modulo four above two million. Filter parameters, the bins and all centers depend only on the displayed input and its scale. [Executable replay](../code/experiments/graph_orbit_profile_cuts.py)

For \(B=2^{21}\), \(s=512\), \(Q=2^{120}\), both runs have \(\Delta=3707\) and 605 symbols per site. They use \(F(t)=(1+\exp(2\pi i k t_1/Q))/2\). If \(v\) is the distance from \(2k\Delta b\) to \(Q+2Q\mathbb Z\), the integer expression \(\max(0,v-|k|\Delta)^2/Q^2\) bounds the local cost below throughout bin \(b\), by \(\sin(\pi t/2)\ge t\) for \(0\le t\le1\). In each run the four least profiles are \((\pm138,\pm138)\). Their balls exclude 36 whole profiles. The ordered Cartesian score search takes 47 queue removals through computing the next outside score.

| \(p,\omega\) | Ground words recovered by the four decoding cuts | Remaining orbit guarantee if all cuts miss | Ground probability of the state, from the independent shell check |
|---|---:|---:|---:|
| \(2002001,2001\) | All four signed rotations of \((1001,1000)\) | Inapplicable because of the hits | \(1.34\cdot10^{-11}\) |
| \(2000029,83547\) | 0 | \(>2.38\cdot10^{-11}\) | \(8.37\cdot10^{-8}\) |

Every positive native squared norm is divisible by \(p\) since \(\omega^2=-1\bmod p\). In both cases the separate shell check at \(p\) finds four words. The second row's pre-audit lower bound uses exact integer score arithmetic and the box cardinality as an upper bound on \(Z\). The last column is a floating evaluation of the physical shell and the two geometric sums for the normalizer.
