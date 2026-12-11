# Recovering bounded split-prime allocations from their antipodal differences

For a prescribed Hermitian norm, the original ideal gives the target sum of the orientation classes. A phase-list call on that **actual target** recovers all small signed differences between the exponents at antipodal places. The equal parts of the exponents descend to the half-degree field; their required class is computed by an ideal norm and odd square-root extraction. At each level the cost depends on the total change of the realized allocations, allowing a large class subgroup on both sides of every proposed block join. A feasible orientation with many changes can fall outside the list.

This combines the earlier recursive sum and difference class algorithm with arbitrary-center phase decoding. The sparse-difference and full-generator results previously acquired one aligning scalar for a structured field chart. The recursion below works on a prescribed norm, permits unrelated completely split rational primes and unequal exponent bounds, and follows the exact class at every stage. [Antipodal class recursion](../../SPLIT_FIBER_CLASS_DECODING.md#decoding-the-successive-differences) · [Component and interval recursion](../../ALLOCATION_BRANCH_WIDTH.md#a-second-search-using-the-galois-action-on-valuations) · [Full-generator phase acquisition](ACQUIRING_AN_UNPINNED_SPLIT_WINDOW_BY_A_FULL_GENERATOR.md) · [The separate class-separator algorithm](CLASS_TREES_WITH_NORM_ONE_DECODING_AT_THE_LEAVES.md)

## The class problem

Work in \(K_N=\mathbf Q(\zeta_{2N})\), \(N\ge4\) dyadic, down the standard tower to \(\mathbf Q(i)\). At each odd rational prime \(p\) in the input assume complete splitting in the top field. Choose one of the two Gaussian primes over \(p\). Orient every pair \(P,\bar P\) above \(p\) by its representative \(P\) above that Gaussian prime. Complete the support over \(p\) with zero-width positions. The inputs at a node of degree \(N\) consist of upper bounds \(e_P\ge0\) and a unitary ideal \(U=L/\bar L\) representing the required class. The sought ideal
\[
   A(a)=\prod_P(P/\bar P)^{a_P},\qquad 0\le a_P\le e_P
\]
must have class \([U]\). Lower endpoints of integer intervals and changes of orientation are incorporated by translating the class.

For a supplied positive norm \(h\) on \(I\), factor \((h)/(I\bar I)\), check the fixed places, and form the endpoint ideal and charges as in the class-tree algorithm. If other primes have already been assigned, include their choices in the target. A finite class presentation rejects an impossible unbounded target or gives a signed integral product of the charges representing it. Reduce the product of the associated \(P\)'s by binary powering and ideal reduction before taking its quotient by its conjugate. This yields \(U\) at polynomial written height. Up to the initial presentation the following recursion needs only ideals, sign checks and the odd relative class exponent. [Initial target, reduction and conversion back to a norm generator](CLASS_TREES_WITH_NORM_ONE_DECODING_AT_THE_LEAVES.md#a-specified-class-on-a-block)

## One step

Let \(\tau\) fix the standard subfield \(F=K_{N/2}\). It interchanges \(P_1,P_2\) over each split lower place, preserving the chosen orientation. A true allocation gives the class \([U/\tau U]\) on its difference ideal \(D=A(a)/\tau A(a)\). This ideal has exponents \(\delta=a_{P_1}-a_{P_2}\) and \(-\delta\) on the pair and the opposite exponents on the two conjugate sites. Fix a rational \(1<T<\sqrt2\). The step covers all differences satisfying
\[
          4\sum_{\{P_1,P_2\}} |a_{P_1}-a_{P_2}|\log p
                       \ \le\ N\log T .                                      \tag{1}
\]
For \(V=(U/\tau U)^{-1}\) run the norm-one phase list about \(V\). In detail, a true \(D\) has \((v)=DV\) for some \(v\bar v=1\). The quotient ideal is principal and unitary; the real positive-unit square property gives this normalization. The absolute valuation discrepancy of \((v)\) from \(V\) is exactly the left side of (1). Thus the list contains each such difference ideal. For every returned phase compute \(D=(v)V^{-1}\), extract its signed valuations at the written primes, test the four orders on each pair, (1) and the original ideal equality, and deduplicate. The last check ensures there is no unreported support. The fixed-radius list includes polynomially many candidates in the degree with expected quasipolynomial cost, also when no difference survives. [Arbitrary-center phase decoder](ROUNDING_VALUATIONS_TO_LIST_NORM_ONE_PHASES.md)

For each retained difference set \(b_{P_1}=\max(\delta,0)\), \(b_{P_2}=\max(-\delta,0)\). The only lifts are \(a_{P_i}=b_{P_i}+z_{\mathfrak q}\), with
\[
 0\le z_{\mathfrak q}\le
       \min(e_{P_1}-b_{P_1},e_{P_2}-b_{P_2}),\qquad \mathfrak q=P_i\cap O_F .
\]
Reject any negative upper endpoint. In particular opposite binary bits determine both entries, and the residual lower bit is then pinned to zero. The remaining upper ideal is the extension of \(\prod_{\mathfrak q}(\mathfrak q/\bar{\mathfrak q})^{z_{\mathfrak q}}\). Its target is \([U_1]=[U/A(b)]\).

One can verify \(\tau[U_1]=[U_1]\) by the prescribed-generator test with absolute square one. Write \(h_F^-\) for the odd relative class number of \(F\). The lower target is represented by a unitary ideal in the class
\[
        [U_F]=[N_{K_N/F}U_1]^{(h_F^-+1)/2}.
\]
Indeed the norm is unitary and its class is annihilated by \(h_F^-\). The square of the extension of \([U_F]\) is \([U_1\tau U_1]=[U_1]^2\), so the two classes are equal by oddness. Extension on the lower unitary classes is injective by the norm after extension. Thus the lower target is both necessary and sufficient on this branch. Construct it with the reduced ordinary preclass followed by division by its conjugate and, if desired, verify \(U_F O_{K_N}/U_1\) by a norm-one generator. All operations use polynomial-height ideals. [Relative exponent and reduced odd powering](EXACT_PROFILES_FROM_INTRINSIC_DYADIC_ADDRESSES.md#the-intrinsic-address-and-its-cost)

## Coverage and cost

Repeat on the lower field, with (1) evaluated on the integer intervals and the actual lower exponents at that node. At degree two the Gaussian class group is trivial. One may take all lower digits zero for a single witness, or keep their independent intervals for counting and enumeration. A path gives a full orientation and is checked against the initial bounds and target. For a prescribed norm, the original ideal generator of absolute square \(h\) is computed and verified. The result includes every orientation satisfying (1) along its path. Each orientation has a unique sequence of signed differences, so counts from disjoint difference branches add and outputs can be expanded with their actual cost. Two different norms or assignments to primes outside the input charge list remain separate problems.

At each of \(O(\log n)\) levels only polynomially many distinct phase ideals branch. With \(n\) the original degree and \(\beta\) the original written length, this gives bounded-error expected \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\) bit time for feasibility or one word satisfying the recursive condition. Amplify the initial class presentation and any bounded-error phases for the full tree; the basic phase-list routine has zero-error expected time. Each node uses the reduced ideal \(L\) to represent \(L/\bar L\); after multiplying by the current explicitly bounded primes or taking the field norm, reduce the preclass again. The sum of the written exponents times the logarithms of the prime norms at a lower node never exceeds the initial weight. Norming a reduced preclass multiplies only its conjugates over this one quadratic step, and every power for the next target is taken with reduction. Thus the height of each new input is polynomial in the original data with fixed exponent, including a rejected branch. Tests of (1) use integer powering after clearing the fixed denominator of \(T\). The class computation, phase lists, and final generator checks charge their false trials.

One may certify coverage of every allocation by using \(\max(e_{P_1},e_{P_2})\) as a uniform upper bound for each absolute difference, at every reached node. A smaller observed encoder budget is a promise on the realized path. Finite ordinary class size or a bound on the total cofactor norm by itself gives no such promise. For example, when the upper bits are independent on a free interval of linear length, disjoint free antipodal pairs can yield linearly many disagreements at a single polynomial completely split prime. The phase budget there allows only \(O_T(n/\log p)\). The guarded split-prime first-shell examples admit such free choices while retaining the same minimizing profile. [Guarded family and source-neighbor comparisons](READING_GUARDED_SPLIT_ORIENTATIONS_BY_NEIGHBOR_MINIMA.md)
