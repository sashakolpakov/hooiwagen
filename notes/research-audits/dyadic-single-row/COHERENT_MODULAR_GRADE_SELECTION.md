# Physical selection from exact modular-grade counts

Alexander Kolpakov

Exact modular-grade counts supply an efficient classical sampler and an efficient coherent uniform state, including prescribed affine readings. The arithmetic fiber-size bound below holds on every native scalar graph in its scope. At large modulus, it limits two specific physical selectors: nonnegative mixtures of low-rank reading weights, and repeated conditional uniform-state reflections. The latter permits readings chosen from the full multiplier, coherent control and adaptive changes of readings. It is a bound on these operations, not on general algorithms using the input.

## The operation supplied by exact counts

Let \(P\) be dyadic and let \(\mathcal F\) be a nonempty named affine coset in \((\mathbb Z/P)^D\), further restricted by one squared-norm residue modulo \(2P\). The affine modular transform computes \(C=|\mathcal F|\) and the count at every additional affine bit prefix in polynomial bit time. Process each coordinate's bits from low to high. Every prefix fixes a congruence and remains within the counting interface. Child counts give a ranking and unranking bijection between \(\mathcal F\) and \(\{0,\ldots,C-1\}\). Each direction uses \(O(D\log P)\) count calls; counts have at most \(D\log_2 P+1\) bits. [Exact affine modular transform](AFFINE_MODULAR_GRADE_TRANSFORM.md)

Drawing a uniform integer below \(C\) by rejection and unranking gives an exact classical sampler, with fewer than two index-drawing trials on average. For a reusable quantum operation, prepare the uniform interval state on \([0,C)\), reversibly unrank, and erase the index by recomputing rank. The interval state needs at most one partial-prefix controlled rotation at each binary depth; complete subtrees use Hadamards. Approximate these rotations over a fixed universal gate set to obtain a unitary \(U\) preparing
\[
 |\mathcal F\rangle=C^{-1/2}\sum_{x\in\mathcal F}|x\rangle
\]
to error \(\varepsilon\), with polynomial gate cost in the input size and \(\log(1/\varepsilon)\). Reversible arithmetic uses polynomial workspace and no table of the fiber. The reversed circuit is its actual adjoint. Measured Hadamard-and-range-test preparation is also possible, but its successful branch is not a reusable unitary inverse. This is the existing rank/unrank construction with the newly priced modular prefix counts. [Preparation precedent](../../JOINT_PRIME_CYCLE_PREPARATION.md)

The construction works coherently with prescribed reading values in a control register. It therefore prices reflection about the uniform state in each nonempty reading fiber, simultaneously. Computing a known word phase gives phase-twisted uniform states. No rare-grade postselection is required. Exact first-energy sums on affine prefixes additionally price weights \(U-E(x)\ge0\), or nonnegative sums of single-reading piecewise-polynomial weights covered by the one-window algorithm. Conditional rotations use their weighted prefix masses. This requires the proved prefix-sum interface, not just pointwise evaluation of a weight. [Physical first moments and one-window counts](PHYSICAL_INTERVALS_ON_A_MODULAR_GRADE.md)

## The shortest-label fraction in every allowed fiber

Let \(n,Q\ge16\) be powers of two, \(R=\mathbb Z[X]/(X^n+1)\), and \(H=1+2T\in R/QR\). The physical graph is
\[
 \Gamma_H(Q)=\{(x,y)\in R^2:y=Hx\pmod Q\}.
\]
Write \(\mu\) for its nonzero squared minimum and grant the correct modular grade \(g=\mu\bmod2Q\). On the input-label domain \(x\bmod Q\), put
\[
 F_g=\{x:\|x\|^2+\|Hx\|^2=g\pmod{2Q}\}.
\]
The modular norm is independent of representatives. Let \(W\subset F_g\) be the labels occurring in actual shortest physical words. No ordinary shortest lift is supplied with a label. The physical rank is \(2n\); its first shell injects into its quotient by \(3\Gamma_H(Q)\). Hence \(|W|\le3^{2n}-1=:K_n\). The rank here is not the number \(n\) of free residue-input coordinates.

Let \(B\) be any written integer matrix of ordinary rational rank \(r_0\le t\), with \(n-2t\ge9\). It may depend on every coefficient of \(H\). Partition \(F_g\) by \(Bx=c\bmod Q\). For every nonempty part the smooth-fiber theorem gives
\[
 |F_{B,c}|\ge(Q/16)^{n-r_0-1}\ge(Q/16)^{n-t-1}=:N_t.
\]
Indeed the normalized graph Gram \(A=(I+H^{\mathsf T}H)/2\) is invertible modulo two, and deleting the reading rows and columns leaves the required unit rank. The stronger unit-rank threshold five also suffices; nine is used here. The bound holds simultaneously over all \(B,c\), even values chosen with knowledge of a shortest word. Consequently
\[
 \frac{|W\cap F_{B,c}|}{|F_{B,c}|}
       \le\epsilon_t:=\min\{1,K_n/N_t\}.                 \tag{1}
\]
This counts minimum-bearing residues and needs no uniqueness of their ordinary lifts. [Smooth fiber size and physical-rank qualification](NATIVE_PROJECTED_MODULAR_GRADES.md#how-many-full-labels-lie-over-one-reading)

## Nonnegative mixtures retain the dilution

For any nonnegative \(f\), weighting the uniform law on \(F_g\) by \(f(Bx)\) makes the probability of \(W\) a weighted average of the conditional fractions in (1). It is at most \(\epsilon_t\), when the normalizer is positive. The same holds for
\[
       w(x)=\sum_a f_a(B_a x),\qquad f_a\ge0,
                       \quad\operatorname{rank}B_a\le t, \tag{2}
\]
with arbitrarily many terms and any full-input choice of readings and weights. Apply (1) to each summand and add its unnormalized mass. This probability bound grants acquisition and normalization of the weights for free.

For example, with centered physical coordinates \(z_1,\ldots,z_{2n}\),
\[
 U-E(x)=\sum_{j=1}^{2n}\big((Q/2)^2-z_j(x)^2\big),
                       \qquad U=2n(Q/2)^2.
\]
Every summand is nonnegative and depends on one linear reading modulo \(Q\). This exactly priced physical tilt still obeys (1). A globally nonnegative expression using cancellations of signed summands need not have form (2). Products of many reading weights, hard physical caps, and arbitrary joint nonlinear weights are outside the argument.

## The cost of conditional coherent updates

In the Hilbert space with basis \(F_g\), let \(\Pi=\sum_{x\in W}|x\rangle\langle x|\) and
\[
 |\psi_c\rangle=|F_{B,c}|^{-1/2}
       \sum_{x\in F_{B,c}}e^{i\theta_c(x)}|x\rangle,
       \qquad P_B=\sum_{c:F_{B,c}\ne\varnothing}|\psi_c\rangle\langle\psi_c|.
\]
These are flat states with arbitrary entrywise phases. Distinct fibers have disjoint supports. With \(p_c=|W\cap F_{B,c}|/|F_{B,c}|\),
\[
 \|\Pi P_B\|^2=\max_c p_c,\qquad
 \|\Pi(2P_B-I)(I-\Pi)\|
       =2\max_c\sqrt{p_c(1-p_c)}\le2\sqrt{\epsilon_t}.    \tag{3}
\]
Start in the uniform state of \(F_g\), or any state whose shortest-label amplitude is at most \(\sqrt{\epsilon_t}\). After \(s\) such reflections, interleaved with unitaries commuting with \(\Pi\) on the designated label register, success in measuring a label in \(W\) is at most
\[
                    \min\{1,(2s+1)^2\epsilon_t\}.          \tag{4}
\]
Each reflection increases \(\|\Pi\psi\|\) by at most (3); the interleavings preserve it. This includes arbitrary word-diagonal phases computed from the true centered energy. Choices of readings may be adaptive or coherently controlled: a controlled gate is a block direct sum with the same bound. Measurement histories can be purified into workspace, provided their dilations outside the counted updates also preserve \(\Pi\). Postselected success must include the probability of the selected history.

One may even grant arbitrary unitary mixing **within the span of the flat fiber states**, with a common scalar phase on its orthogonal complement. After removing that phase, \(U-I=P_B(U-I)P_B\), giving the same \(2\sqrt{\epsilon_t}\) leakage bound. This does not permit arbitrary unitary mixing of individual labels inside a fiber, which can concentrate on one word. If gate approximations have operator-norm errors totaling \(\delta\), the amplitude bound becomes \((2s+1)\sqrt{\epsilon_t}+\delta\).

At \(Q=n^6\), \(t\le(n-9)/2\),
\[
 \epsilon_t\le(3^{2n}-1)(16/n^6)^{n-t-1}
                     =\exp[-\Omega(n\log n)].
\]
Thus constant unconditioned success requires \(\exp[\Omega(n\log n)]\) uses, also for approximate circuits with total error \(\delta=o(1)\). Ordinary unphased conditional reflections have polynomial gate cost; efficiently computable phases and uniformly specified controls can also be implemented. The lower bound grants arbitrary phases and the wider span-mixing operations for free, without asserting efficient implementations for them. It holds for every such \(H\), without a high-minimum or random-input hypothesis.

The operator estimate uses the elementary amplitude-amplification geometry of the earlier conditional thermal analysis. The new arithmetic ingredient is (1), simultaneously for full-Gram-selected readings. Arbitrary Fourier transformations, unrelated preprocessing, decoders mapping nonminimum labels to minima, and unrestricted use of internal preparation gates are not included. Gates that change the initial marked-shell mass are not free interleavings. Easy multipliers can be solved directly outside this model. [Earlier conditional-reflection argument](TWO_LANE_THERMAL_PARITY.md#single-lane-updates)

## Audit record and remaining step

The three-coordinate Gauss reconstruction, its completion formula, and the fiber/reflection estimates were checked independently in the coefficient-fiber, practical and literature threads. State preparation combines existing counting and rank/unrank results. No numerical experiment was used for this note, and no published manuscript was changed.

Fix an integral scalar-convolution lift \(H\), and now let \(A=(I+H^{\mathsf T}H)/2\) be the positive rational matrix with its rational inverse, rather than a modular inverse. For a named integer carry \(z\) in \(y=Hx+Qz\), the exact completion identity is
\[
 \|x\|^2+\|Hx+Qz\|^2
 =2\left\|x+\frac Q2 A^{-1}H^{\mathsf T}z\right\|_A^2
       +\frac{Q^2}{2}z^{\mathsf T}A^{-1}z.
\]
Normality of scalar convolution \(H\) gives the second term. It is already computable from the input; integer completion of the first term is an \(n\)-dimensional CVP, and the inverse phase supplies no winning carry. The open step is joint physical-energy selection outside (2) and (4). [Exact sparse-count reconstruction](NATIVE_PROJECTED_MODULAR_GRADES.md#what-exact-counts-on-three-coordinates-reveal)
