# Preparing both children on the full coefficient input

After coefficient reduction, let L be the full lattice in dimension d=rn and let G be its entire finite quotient. Choose an integer threshold T and h=ceil(T/2). The squared length of a reduced-lattice basis vector gives a feasible T. There is no restriction on the invariant factors or the bit length of T beyond the input size. [Coefficient reduction](COEFFICIENT_REDUCTION.md)

In the 2d prefix-crossing charts let a,b be the nonnegative child magnitudes, i the crossing coordinate, and u,v the corresponding signed children. The physical test requires
\[
 a_i+b_i>0,\qquad q(a),q(b)\le h,\qquad E=q(a)+q(b)+2a_i b_i\le T .
\]
Every nonzero integer word through \(T\) occurs in these input-specified charts. For every admitted pair its sum is nonzero and \(q(u+v)=E-2\sum_{j\ne i}a_jb_j\le T\). At \(T=\mu(L)\), **every** pair satisfying \([u]=[-v]\) in the full quotient sums to a minimum. Each named child residue has at most \(2d+1\) lifts through \(h\). [Crossing lemma and exact checks](ORTHANT_TOWER_WINDOWS.md)

## Uniform joint preparation in the bit length of the threshold

Use cost \(c(x)=\lfloor Kx^2/h\rfloor\) for a nonnegative magnitude, with \(K=h\) for \(h\le64(2d+1)^3\) and \(K=4(d+1)^2\) otherwise. Each child proposal allows total cost at most \(K\). A cost \(c\) gives a single interval \(I_c\) with endpoints found by integer square roots. Suffix counts satisfy
\[
 C_j(b)=\sum_{c\le b}|I_c|C_{j-1}(b-c),\qquad C_0(b)=1 .
\]
They have \(O(d\log(2h))\) bits. Rank and unrank use division with remainder within each interval. Prepare two independent uniform ranks and reversibly flag the exact joint inequalities above. This physical flag has inverse-polynomial probability in \(d\), uniformly in \(T\).

For small height the proposal consists of the two exact child balls. Erase both pivot digits and reduce each remaining arm by one positive unit if it still costs \(h\). Put one unit at the left pivot. The resulting pair meets the tests since \(2h-1\le T\). Each output has at most \((1+\lfloor\sqrt h\rfloor)^2(d+1)^2\) preimages.

For large height let \(V\) be the volume of the product of two nonnegative real balls of radius \(\sqrt h\). Unit cubes based at proposal points fit in balls of radii \(\sqrt h(\sqrt{1+d/K}+\sqrt{d/h})\). The proposal count is at most a universal constant times \(V\), since the dilation is raised to power \(2d\). Put \(h'=(T/2)/(1+4/d)\). In each nonnegative real ball of squared radius \(h'\), at least three quarters of the volume has pivot square at most \(4h'/d\), by coordinate symmetry and Markov's inequality. The two restrictions imply \(E\le2h'+8h'/d=T\). This joint volume is at least \((3/4)^2(h'/h)^d V\ge cV\) for an absolute positive constant \(c\). Contract the set by \(1-1/\sqrt{T/2}\), floor each point, and add one unit at the left pivot. Monotonicity on nonnegative coordinates and the triangle inequality for the three length constraints (the third uses the coordinate \(a_i+b_i\)) ensure exact feasibility. Each integer output has preimage of volume at most one in the contracted set. The contraction retains a constant volume fraction. Thus acceptance at large heights is bounded below by a positive constant.

Heralding gives the uniform state on the joint physical domain of a chart chosen before any residue is known. For a coherent uniform chart register use controlled fixed-point amplification to the requested precision with the common lower bound. Equality in the original quotient is a separate flag. [Rank and sampling replay](../code/experiments/joint_orthant_state.py)

## A state with a computable lower bound on ground mass

Use the two independent envelopes above as the amplitude domain and retain the chart. Split every chart into two disjoint versions, according as \(a_i\ge1\), or \(a_i=0,\ b_i\ge1\). This removes all zero sums by unary constraints. For each version \(C\), choose \(J\) quotient characters and rational complex coefficients with \(\sum_j\lambda_{Cj}=1\). More generally, each character may depend on one recorded digit through a polynomial-size partition into intervals. Define
\[
 F_C(a,b)=\sum_j\lambda_{Cj}\chi_{Cj}([u+v]),\qquad
 Z=\sum_{C,a,b}|F_C(a,b)|^2 .
\]
Every native pair has amplitude one. The budgets defining the envelopes are imposed in this sum. The exact physical inequalities can be checked on output.

Compute the \(J\)-by-\(J\) Gram matrix on each chart before the original membership check. For one matrix entry, fix the two interval readings if necessary. Its character then factors over the digits of both arms. Replace each interval length in the suffix recurrence by the sum of a geometric progression of the appropriate character on that interval. The arm sums multiply. The same procedure works with any binary prefix of the two magnitude registers in coordinate order, by intersecting the current digit interval with the prefix interval. Thus all prefix masses, including the relative masses of the charts, can be evaluated without a table of quotient elements or a scan to \(\sqrt T\). Choosing each next bit with probabilities proportional to these masses prepares the state with amplitudes \(|F_C|/\sqrt Z\); an optional diagonal phase gives \(F_C/\sqrt Z\).

Smith normal form gives each character argument as a rational multiple of \(2\pi\). Binary doubling evaluates a geometric sum together with the endpoint power, including at character value one. Certified absolute precision costs polynomially many bits. The logarithms of the word count, maximum exponent, sum of absolute coefficient values and inverse requested error bound the guard bits in these finite sums and products. Each polynomial-time stage has polynomial logarithmic growth. To prepare coherently, take absolute prefix-mass error below the requested squared state error divided by the number of possible binary prefixes and the depth, with constant slack. The number of precision bits is polynomial in the input. Clipping approximants to nonnegative values and normalizing each sibling pair gives a levelwise variation bound by summing absolute errors divided by root mass. Feasible \(T\) gives root mass at least one.

For every feasible \(T\), each shortest coefficient word has a physically accepted representation. Its amplitude before normalization is exactly one. A signed scalar orbit has \(2n\) distinct words since the scalar acts as a primitive \(2n\)-th root on a torsion-free module. The probability of measuring a pair that passes both exact flags and decodes to a minimum is **at least \(2n/Z\)** before measuring any energy or choosing a winning chart. A rigorous upper enclosure for \(Z\) gives a certified numerical bound. Different charts may use different weights subject to their individual sum-one conditions.

There is also a deterministic use of the certificate. Visit only prefixes whose upper mass enclosure is at least one. With enclosure overhang at most \(1/4\), at any fixed depth there are at most \(4Z/3\) retained prefixes. Each native endpoint contributes one and survives. Check the full congruence and energy at endpoints and keep the least. At a feasible threshold this yields an exact optimum in \(O((1+Z)\operatorname{poly}(S,J))\) bit work for polynomial coefficient bit lengths. Unsuccessful branches are included. A uniform quasipolynomial bound on \(Z\), or an equally cheap cut at large \(Z\), remains open.

## Continuing the tower without enumerating digit magnitudes

After a named split, restrict each signed child to its coordinate blocks. At large coefficient heights, also bisect the binary places of its magnitudes. A high bit retains its actual power-of-two weight in the quotient. Recombination uses ordinary addition and the original group label on every edge. The leaves have alphabet zero or one signed power of two on one coordinate. All partial physical words have energy at most that of their child by coordinatewise monotonicity. Depth after the crossing is \(O(\log d+\log\log(2T))\); there are \(O(d\log(2T))\) leaves. With a quasipolynomial number of actual shared group labels per visited node at quasipolynomial local cost, recursion would give a quasipolynomial whole search, including failed paths. At the exact first shell the bounded physical fiber argument applies throughout. Acquiring these labels in an arbitrary large quotient is still a condition.

For a complementary implementation on a cyclic prime quotient, digit-dependent characters give a certified ground probability before learning the minimum. The transfer works there on a pivot-completed physical word. [Trained character state and audited measurements](COHERENT_LANDMARK_JOINS.md)

## A clean graph-word state for every original input

Use the systematic graph reduction \(\Gamma_H(Q)=\{(x,e):e=Hx\bmod Q\}\) on the original instance. Enlarge its dyadic \(Q\) before rounding \(H\) so that \(Q>2\sqrt{T_0}\), where \(T_0\) is the low-energy cutoff. Its lift of the supplied feasible coefficient word gives an input incumbent \(T<T_0\). Every graph minimum has \(x\ne0\), has \(e=\operatorname{center}_Q(Hx)\) coordinatewise, and decodes to an original minimizer. Its signed rotations have distinct free parts. [Systematic reduction](DYADIC_GRAPH_LIFT.md)

Apply the character-weighted envelopes to the graph's full physical coordinates. Let \(W(x)\) sum their squared weights over all charts, arm pairs and trial error coordinates with **free part of the actual signed sum equal to \(x\)**. Set \(Z_*=\sum_{x\ne0}W(x)\). The prepared state is
\[
      \sum_{x\ne0}\sqrt{W(x)/Z_*}\ |x,\operatorname{center}_Q(Hx)\rangle .
\]
This pure state consists entirely of graph words. There is no congruence postselection or inverse lookup of a short lift. Its ground probability is at least \(2n/Z_*\) at the supplied incumbent. Every graph minimum has a trial of squared weight one with exactly its free part. Both \(W\) prefix sums and \(Z_*\) are priced before any ground-energy audit.

In a binary prefix on the free coordinates, translate signed digits by a known box bound. The prefix then specifies an integer interval on the current coordinate and pins earlier ones. At each site take one bucket on each nonnegative arm, with any additional interval readings and pivot constraints. The number of pairs with signed sum \(s\) is the convolution of two integer-interval indicators after reflecting signs. It is affine in \(s\) on a constant number of consecutive runs. Intersect with the desired prefix interval. For fixed character choices in a Gram entry their quotient contributes \(\zeta^s\) for a known root of unity. The local transition sums runs of \((A+Bs)\zeta^s\). Binary doubling evaluates these in polynomial bit time to specified precision, including at \(\zeta=1\).

Carry the two rounded arm budgets in the DP and a bit for any nonzero free coordinate so far. For this bit, separate the contribution at \(s=0\). Error coordinates need no prefix restriction. The number of bucket and budget indices is polynomial in the physical dimension. The previous precision bounds apply since \(Z_*\ge2n\). Sequential rotations on the resulting prefix masses, uncomputation of their working registers, and reversible centered multiplication by \(H\) give the displayed state with neither charts nor trials retained. An upper enclosure for \(Z_*\) certifies the overlap. A uniform quasipolynomial overlap bound or cut when the enclosure is large remains open.

A separate pair-state replay at dimension four used the full noncyclic quotient \(\mathbb Z/17\times(\mathbb Z/2)^2\) and a suboptimal incumbent of 20. The computed normalization certified at least 0.2500 percent ground probability before evaluating the minimum. Direct enumeration found eight minima at energy 10 and 9.5018 percent mass. This replay tests the pair-state transfer above. [Full-quotient Gram check](../code/experiments/quotient_orthant_gram.py)

The clean-state replay uses \(n=2,\ Q=16,\ H=1+2X\), and a feasible incumbent of 12. Signed rectangle sums gave \(Z_*=4292\). Five free-coordinate prefix contractions, including the root, agreed exactly with summing every trial pair. Independent enumeration gave minimum 6 and measured ground probability \(298/1073\); the pre-audit guarantee was \(1/1073\). These are calculated state probabilities. [Clean graph marginal replay](../code/experiments/clean_graph_orthant.py)

## Choosing the two-child filter without a winning residue

The same clean-state contraction handles a written list of \(J\) products of characters on the individual arm labels \([u]\), \([-v]\). They may read different characters on the two arms. For a fixed signed sum \(s\) in one pair of digit intervals, one of the two digits ranges between endpoints that are affine in \(s\) on a constant number of runs. The relative character on that digit has ratio \(\xi\). If \(\xi=1\), its sum is the affine multiplicity above. Otherwise use the finite geometric-sum formula. The denominating \(1-\xi\) has inverse magnitude at most the group exponent for a nontrivial root. The remaining sum over \(s\) is a constant number of geometric sums. Thus prefixes of the actual free word still cost polynomial bit work for all \(J^2\) Gram entries.

For example one can fit a full matrix on the two character lists. The condition that its kernel equal one at every diagonal label is a linear constraint: collect coefficients by their product character on the diagonal, require coefficient one at the trivial character and zero at each other character. Character equality is decidable from Smith coordinates. This allows different weights for pairs having the same label difference. The preceding \(2n/Z_*\) certificate still applies.

There is also a choice requiring no diagonal constraints. Write \(\phi(t)\) for the feature column on a trial, sum \(G_0=\sum_t\phi(t)\phi(t)^*\) over the nonzero-free-part envelope, and let \(R\) be its rank. In exact arithmetic \(W(x)=\sum_{t\mapsto x}\phi(t)^*G_0^+\phi(t)\) sums to \(R\). For a ground set of free parts with Gram \(G_1\), the resulting clean state gives ground probability
\[
 \frac{\operatorname{tr}(G_0^+G_1)}R
 \ \ge\ \frac1R\sup_{v:\,v^*G_0v>0}\frac{v^*G_1v}{v^*G_0v}.
\]
This follows by taking the largest eigenvalue of the positive whitened matrix on the range of \(G_0\). No ground Gram is supplied to the preparation. Numerical inversion requires a certified spectral gap on the retained subspace. A bit-bounded alternative uses rational \(\delta>0\) and \(M=(G_0+\delta I)^{-1}\), with total mass \(\operatorname{tr}(MG_0)\le J\). Its clean state has ground probability at least \(J^{-1}\sup_v v^*G_1v/[v^*(G_0+\delta I)v]\). The inverse is bounded by \(1/\delta\); including a constant feature of unit magnitude and taking \(\delta\le1\) gives total mass at least \(1/2\). The cost is polynomial in the input, \(J\), and \(\log(1/\delta)\). This prices a whole space of input filters at once. A uniform lower bound on the best ground fraction in a space of affordable dimension and precision is still needed. [Earlier pivot-state comparison](PIVOT_LEVERAGE_STATE.md)
