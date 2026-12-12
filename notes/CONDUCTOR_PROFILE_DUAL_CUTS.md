# Cut a conductor grade profile before selecting its lane residues

Let \(n\) be dyadic, \(p\) an odd split prime, and \(\omega\) of order \(2n\) modulo \(p\). Write \(n=dm\), \(Y=X^d\), \(\rho=\omega^d\), and decompose a word into its degree-\(m\) lanes. Fix a lane grade profile \((e_j)_j\) through the energy budget. Delete lanes with \(e_j=0\). If \(a>0\) lanes remain, their coefficient space is \(\mathbb Z^{D}\), \(D=am\), with the actual combined residue row \(b\) of the \(\omega\)-powers on those sites. The native lattice on the profile is \(L=\{x:b\cdot x=0\bmod p\}\). The construction uses the profile and the input prime alone. A cheap grade scan can precede the lane-shadow join and exclude entire profiles independent of their false-address cover. [Conductor lane join](CONDUCTOR_LANE_SHADOW_JOIN.md)

## Acquiring a carrier and testing it against an entire grade

The integral scaled dual on this coefficient space is
\[
                     pL^*=p\mathbb Z^D+\mathbb Zb.
\]
Take an input-computed carrier \(w\) in it, and verify its multiplier \(\lambda\) by \(w=\lambda b\bmod p\). In each lane an ordinary energy-indexed integer transfer computes the extrema of \(w_j\cdot x_j\) and the gcd of its attained score differences at grade \(e_j\). A digit adds its square to the grade and a translate to the score. Combining disjoint lane scores adds their bounds and takes the gcd of their difference strides. Thus the exact extremes and difference stride give an arithmetic progression containing all full raw scores. This remains safe if the progression fills gaps. If the carrier inputs are large, the score endpoints and stride still have polynomial bit length.

An actual native score is an element of this progression divisible by \(p\). Intersect the two progressions by one gcd and one inverse, using their endpoints. There is no numerical carry scan. If the intersection is empty the grade profile is empty. If it is just \(0\), all these candidate words satisfy \(w\cdot x=0\). In particular the sufficient test
\[
                    \sum_j\left\lfloor\sqrt{e_j\,q(w_j)}\right\rfloor<p
\]
already implies the exact zero equation. The exact extrema and gcd test can apply in further profiles. Separate proposals for the same profile can all be checked, with one ordinary transfer per tested carrier.

## One zero score gives a full field equation

Simultaneous negacyclic rotation of all degree-\(m\) lanes is multiplication by \(Y\). It preserves every written lane grade and the original homogeneous check. Consequently every shifted row \(Y^k w\), \(0\le k<m\), has the same forced zero score. They are rationally independent for a nonzero carrier, because a polynomial of degree below \(m\) applied to one nonzero lane of \(w\) cannot vanish in \(\mathbb Q[Y]/(Y^m+1)\). The common kernel is stable under multiplication by \(Y\), so this is a strict rank decrease over that field. Add all successful row orbits and compute their common integer kernel. If any used zero row has \(\lambda\ne0\), its physical equality already implies the original congruence on the integral section. Original membership and all grades can still be checked at readout.

The same construction handles a supplied *grouped* target \(c\) on several lanes while leaving their internal residues unknown. At shift \(k\) the raw score must lie in \(\lambda\rho^{-k}c+p\mathbb Z\), because the shifted carrier multiplier is \(\rho^{-k}\lambda\). The shifted carrier has the same independent grade hull. An empty intersection excludes the grouped target. If every shift has a unique score, their affine equations give a particular solution and an integral kernel by normal form. A nonzero multiplier makes the grouped congruence redundant on this section. The number of internal residue combinations does not enter either implication.

## Checkable short-vector scope

Equip the supported coefficient space with squared norm \(q_e(x)=\sum_j q(x_j)/e_j\). Its native lattice has normalized covolume \(p^{1/D}(\prod_j e_j)^{-1/(2a)}\). The dual metric is \(q_e^*(v)=\sum_j e_j q(v_j)\), giving the opposite covolume. The first-vector guarantee of Theorem B(b) applied to that dual supplies a nonzero \(v\) with
\[
 \sqrt{q_e^*(v)}\le 16D\,p^{-1/D}(\prod_j e_j)^{1/(2a)} .
\]
The lattice is a rank-\(a\) module over the degree-\(m\) lane field, and the metric is invariant under its rotation. One can equivalently scale to the integral lattice \(pL^*\) with its integer diagonal metric. Every point of the specified profile has \(q_e(x)=a\). Therefore
\[
                   16D\sqrt{a}\, (\prod_j e_j)^{1/(2a)}<p^{1/D}
\]
guarantees a valid zero-score cut from \(w=pv\) on a successful bounded-error oracle call. The bound also gives a nonzero multiplier, since a nonzero coefficient-integral row \(v\) would have \(q_e^*(v)\ge1\). The same pointwise tests can instead be run on classical weighted reductions, with no approximation guarantee needed for soundness. [Published approximate-vector guarantee](PUBLISHED_BOUNDARY.md)

There are at most \((1+B)^d\) profiles. Each attempt through a polynomial energy cap uses polynomial score-DP and normal-form work per carrier, plus at most a bounded-error quasipolynomial module call for polylogarithmic \(a\). This gives an unconditional rank cut for sufficiently few occupied lanes in the hard exponential prime interval, and a test that can succeed beyond that sufficient threshold. Zero residual rank excludes the positive profiles. Small ordinary residual rank allows exact recovery by bounding independent physical pivot coordinates by \(\sqrt{e_j}\), solving the rational equations and checking integrality. Caps on this step may leave a high-rank profile for the original lane join.

## Select a zero carry coset by signed score tests

For any checked carrier, form the integral carry word \(t_k=(Y^k w)\cdot x/p\) on a native candidate. Let \(s\mid m\) be dyadic. A certificate that some residue class of the positions modulo \(s\) has all its carries zero gives a preserving cut. Simultaneous lane rotations by \(Y\) move that class to zero while preserving the original homogeneous profile and target. Thus require
\[
               (Y^k w)\cdot x=0\qquad(k=0,s,\ldots,m-s).
\]
There are \(m/s\) independent equations. Their kernel is stable over \(\mathbb Q(Y^s)\). It removes one rank over this lower field, or is redundant with equations already present. For a restricted source, using a single rotated class requires the corresponding rotation invariance. Otherwise list all \(s\) classes, preserving each original physical word. In the rotation-invariant case one can restore the entire physical output by adjoining the signed orbit, or just keep the verified witness for a decision problem.

For one sufficient test let \(A\) be the rational carry linear map and \(G_e\) the matrix of \(q_e\). A certified \(A^{\mathsf T} A\preceq (C/a)G_e\) gives \(q(t)\le C\). If \(C<s\), fewer than \(s\) positions can carry a nonzero integer, so some class is empty. Summing the same bound over a menu of carriers gives a common empty class when the total upper bound is less than \(s\). These tests have exact rational positive-semidefinite certificates. A stronger small-\(C\) alternative lists the carry words by their at most \(\lfloor C\rfloor\) nonzero sites and bounded digits. Each fixed carry word then gives the full affine field equation. This list is quasipolynomial for polylogarithmic \(C\).

The following second test can work when the operator bound fails. For each choice \(k_i\equiv i\pmod s\), \(0\le i<s\), and signs \(\eta_i\in\{\pm1\}\), form the carrier \(w'=\sum_i\eta_iY^{k_i}w\). Use its grade progression intersected with \(p\mathbb Z\) to upper-bound its native carry. If every such upper bound is strictly less than \(s\), some class is empty for every eligible native word. In fact, a word with a nonzero in every class would select one such position in each class and choose its sign, producing native carry \(\sum_i|t_{k_i}|\ge s\). An empty allowable progression also excludes that possibility. On sign-symmetric profiles one may fix the first sign since all scores negate together. The complete cost is at most \((2m/s)^s\) ordinary signed-score tests per carrier. A bank of \(R\) carriers can likewise certify a common empty class by selecting a carrier as well as a position and sign in each class, at cost at most \((2Rm/s)^s\). All these costs are quasipolynomial at polylogarithmic \(s\).

Separately certified carriers also combine without a common-class hypothesis. If they are independent over \(\mathbb Q(Y)\) modulo already imposed full-field equations, list their independently chosen empty classes, orienting only the first carrier by a common rotation. At most \(s^{R-1}\) branches suffice. Each branch loses \(R\) ranks over \(\mathbb Q(Y^s)\), since each set of equations belongs to a distinct independent full-field line. The residual field rank, resolution of the resulting sections, and all unsuccessful mask tests remain charged.

## A single cut for neighboring grade profiles

The same carrier can certify an entire region of grade space. Given positive rational weights \(d_j\), write \(Q_j=q(w_j)\). Blockwise and weighted Cauchy–Schwarz give
\[
 |w\cdot x|\le \sum_j\sqrt{Q_j e_j}
                \le\sqrt{\Big(\sum_j Q_j/d_j\Big)\Big(\sum_j d_j e_j\Big)}.
\]
Thus the rational halfspace \(\sum_j d_j e_j < p^2/(\sum_jQ_j/d_j)\) certifies the same zero carry and its entire field kernel on every profile it contains. At any proposed positive grade vector, the infimum of this bound over the weights is the blockwise sum itself. Use \(d_j\) proportional to \(\sqrt{Q_j/e_j}\), with limits for zero terms. If the blockwise inequality is strict, rational interval approximation produces and verifies sufficient weights. The construction can use a trial profile or a region boundary and does not require an occupied point.

For the signed test at modulus \(s\), apply the same halfspace calculation to each written mask row with threshold \(sp\). Intersect the halfspaces to certify a common empty class across the entire covered region. Different masks may have different weights. The region is invariant under simultaneous physical rotation because it only depends on the lane energies. Its inequalities, including their complements, can be carried as integer grade cuts. This extends a single rank certificate over a family of grades. It does not certify that every profile has an admissible bank of carriers.

## Exact replays

Scan all profiles through the ordinary input LLL bound, or through its strict improvement when stated. Use an exact grade-weighted LLL dual row pool and its first basis-row pairs. For degree eight and \(p=337\), 181 of 209 positive profiles have an empty carry interval. The remaining 28 receive strict rank cuts. A total of 190 physical pivot choices recovers all 16 shortest words, each arising in a residual ordinary rank-two section. For degree sixteen and \(p=65537,\omega=2\), all 125 positive profiles receive rank cuts, 121 to rank zero. Just 116 pivot choices on the other four recover all 32 shortest words at energy five.

For degree sixteen, \(p=47809,\omega=21588\), the cap is eight, a strict improvement on the input LLL bound nine. Unshifted zero-score certificates cut 357 of the 494 positive profiles, while all four winning profiles retain rank 16. The signed extension restricts its bank to nonzero multipliers modulo \(p\), so each accepted zero condition uses the genuine prime relation. It tries banks of up to two independent carriers and pays 34,160 mixed score tests. It obtains further common-zero cuts on 180 profiles, including 153 modulo two and 27 modulo four, and lowers the maximum residual rank to 15. All four winning profiles drop from rank 16 to 14 by two nonzero-multiplier equations on a common carry position modulo four. Their 22 retained physical words expand to all 32 minima under lane rotation. The finite high-rank fallback shrinks from 180 to 137 profiles and from 102,256 to 82,848 pair visits, while low-rank pivot choices rise from 1,982 to 4,217. The signed score tests add separate preparation work. This verifies preserving rank cuts and a lower fallback count. It gives no end-to-end speedup guarantee. An independent contiguous-half join verifies the full minima and all lower unoccupied grades in each fixture. [Exact replay](../code/experiments/conductor_profile_dual_cut.py)

For the degree-128 two-lane control, scan 496 positive grade profiles through total grade 32 with one input-computed carrier. Its unweighted norm certificate excludes 55 profiles. Three verified rational grade halfspaces extend the same kernel certificate to 20 more, through total grade 17. The kernel's exact Gram–Schmidt lower bound exceeds 17, so all 75 profiles are empty. This check scans a finite candidate bank and does not require any lane label. [Coupled-row replay](CONDUCTOR_HULL_BOHR_OBSTRUCTION.md)

The inherited equations can be reused to compute new integral duals, condition score maximization and build affine branching flags. [Conditional renewal](CONDITIONAL_SECTION_CARRY_CUTS.md) · [Affine completion](AFFINE_RESIDUAL_CARRY_SEARCH.md)
